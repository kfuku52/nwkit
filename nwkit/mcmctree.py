import math
import os
import re
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any

import requests

from nwkit.rooting_state import require_rooted
from nwkit.time_tree import (
    AGE_PROPERTY_NAMES,
    CALIBRATION_PROPERTY_NAMES,
    annotate_mcmctree_calibrations,
    node_age_estimates_and_ranges,
    parse_mcmctree_calibration,
    read_mcmctree_posterior,
    summarize_mcmctree_posterior,
)
from nwkit.util import (
    get_ete_ncbitaxa,
    get_species_group_records,
    get_subtree_leaf_name_sets,
    get_subtree_sci_name_sets,
    read_tree,
    validate_threads,
    warn_cleanup_failure,
    write_tree,
)

SEARCH_RANKS = [
    "species",
    "genus",
    "tribe",
    "family",
    "order",
    "class",
    "subphylum",
    "phylum",
    "kingdom",
    "superkingdom",
]
TIMETREE_RESPONSE_MAX_BYTES = 5 * 1024 * 1024
TIMETREE_REQUEST_ATTEMPTS = 3
_NO_CONSTRAINT = "NoName"


def _finite_number(
    value,
    label,
    minimum=None,
    maximum=None,
    minimum_inclusive=True,
    maximum_inclusive=True,
):
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("{} must be numeric.".format(label)) from exc
    if not math.isfinite(number):
        raise ValueError("{} must be finite.".format(label))
    if minimum is not None:
        invalid = number < minimum if minimum_inclusive else number <= minimum
        if invalid:
            operator = ">=" if minimum_inclusive else ">"
            raise ValueError("{} must be {} {}.".format(label, operator, minimum))
    if maximum is not None:
        invalid = number > maximum if maximum_inclusive else number >= maximum
        if invalid:
            operator = "<=" if maximum_inclusive else "<"
            raise ValueError("{} must be {} {}.".format(label, operator, maximum))
    return number


def _number_text(value):
    if isinstance(value, str):
        return value.strip()
    text = repr(float(value))
    return text[:-2] if text.endswith(".0") else text


def _validated_tail_probability(args, side):
    value = getattr(args, "{}_tail_prob".format(side), None)
    if value is None:
        value = getattr(args, "{}_tailProb".format(side), None)
    if value is None:
        value = 0.025
    number = _finite_number(
        value,
        "'--{}-tail-prob'".format(side),
        minimum=0,
        maximum=1,
        minimum_inclusive=False,
        maximum_inclusive=False,
    )
    return _number_text(number)


def _read_limited_response_text(response):
    iter_content = getattr(response, "iter_content", None)
    if not callable(iter_content):
        text = str(response.text)
        if len(text.encode("utf-8")) > TIMETREE_RESPONSE_MAX_BYTES:
            raise ValueError("TimeTree response exceeds the size limit.")
        return text
    chunks = []
    byte_count = 0
    encoding = getattr(response, "encoding", None) or "utf-8"
    for chunk in iter_content(chunk_size=64 * 1024):
        if not chunk:
            continue
        if isinstance(chunk, str):
            try:
                chunk = chunk.encode(encoding)
            except (LookupError, UnicodeError) as exc:
                raise ValueError(
                    "TimeTree response declared an invalid text encoding."
                ) from exc
        byte_count += len(chunk)
        if byte_count > TIMETREE_RESPONSE_MAX_BYTES:
            raise ValueError("TimeTree response exceeds the size limit.")
        chunks.append(chunk)
    try:
        return b"".join(chunks).decode(encoding, errors="replace")
    except (LookupError, UnicodeError) as exc:
        raise ValueError(
            "TimeTree response declared an invalid text encoding."
        ) from exc


def _fetch_timetree_url(request_url):
    start = time.time()
    last_error = None
    for attempt_index in range(TIMETREE_REQUEST_ATTEMPTS):
        response = None
        try:
            response = requests.get(url=request_url, timeout=30, stream=True)
            text = _read_limited_response_text(response)
            status_code = response.status_code
            should_retry_status = (
                isinstance(response, requests.Response)
                and status_code in (429, 500, 502, 503, 504)
                and attempt_index + 1 < TIMETREE_REQUEST_ATTEMPTS
            )
            if not should_retry_status:
                return {
                    "url": request_url,
                    "status_code": status_code,
                    "text": text,
                    "error": None,
                    "elapsed": int(time.time() - start),
                }
        except (requests.RequestException, ValueError) as exc:
            last_error = exc
            if attempt_index + 1 == TIMETREE_REQUEST_ATTEMPTS:
                break
        finally:
            close = getattr(response, "close", None)
            if callable(close):
                close()
        time.sleep(0.05 * (2**attempt_index))
    return {
        "url": request_url,
        "status_code": None,
        "text": "",
        "error": last_error,
        "elapsed": int(time.time() - start),
    }


def _fetch_timetree_url_cached(request_url, response_cache):
    if request_url not in response_cache:
        sys.stderr.write("Waiting for the REST API at timetree.org. ")
        response_cache[request_url] = _fetch_timetree_url(request_url)
        sys.stderr.write(
            "Elapsed {:,} sec\n".format(response_cache[request_url]["elapsed"])
        )
    return response_cache[request_url]


def _fetch_timetree_urls_parallel(request_urls, threads, response_cache):
    missing_urls = [
        request_url
        for request_url in dict.fromkeys(request_urls)
        if request_url not in response_cache
    ]
    if len(missing_urls) == 0:
        return {
            request_url: response_cache[request_url] for request_url in request_urls
        }
    max_workers = min(threads, len(missing_urls))
    if max_workers <= 1:
        for request_url in missing_urls:
            _fetch_timetree_url_cached(request_url, response_cache=response_cache)
        return {
            request_url: response_cache[request_url] for request_url in request_urls
        }
    sys.stderr.write(
        "Waiting for the REST API at timetree.org with {:,} parallel request(s).\n".format(
            len(missing_urls)
        )
    )
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        future_to_url = {
            executor.submit(_fetch_timetree_url, request_url): request_url
            for request_url in missing_urls
        }
        for future in as_completed(future_to_url):
            request_url = future_to_url[future]
            response_cache[request_url] = future.result()
            sys.stderr.write(
                "Elapsed {:,} sec for TimeTree request: {}\n".format(
                    response_cache[request_url]["elapsed"],
                    request_url,
                )
            )
    return {request_url: response_cache[request_url] for request_url in request_urls}


def _build_timetree_rank_attempt(
    context, search_rank, endpoint_url, subtree_species_label_sets
):
    lineage_taxids = context["lineage_taxids"]
    leaf_rank_pairs = context["leaf_rank_pairs"]
    taxids = [d[search_rank] for d in lineage_taxids if search_rank in d]
    ta_leaf_names = [
        leaf_name
        for leaf_name, rank_by_name in leaf_rank_pairs
        if search_rank in rank_by_name
    ]
    ta_leaf_name_set = set(ta_leaf_names)
    if not are_both_lineage_included(
        node=context["node"],
        leaf_names=ta_leaf_name_set,
        subtree_leaf_name_sets=subtree_species_label_sets,
    ):
        return None
    if not are_two_lineage_rank_differentiated(
        node=context["node"],
        taxids=taxids,
        ta_leaf_names=ta_leaf_names,
        subtree_leaf_name_sets=subtree_species_label_sets,
    ):
        return None
    if search_rank != "species":
        sys.stderr.write(
            "Searching higher taxonomic ranks to find MRCA at timetree.org: {}\n".format(
                search_rank
            )
        )
    request_url = "{}/mrca/id/{}".format(
        endpoint_url, "+".join([str(t) for t in taxids])
    )
    taxid_to_species_labels = defaultdict(set)
    for taxid, species_label in zip(taxids, ta_leaf_names, strict=True):
        taxid_to_species_labels[int(taxid)].add(species_label)
    return {
        "context": context,
        "request_url": request_url,
        "taxid_to_species_labels": taxid_to_species_labels,
    }


def _constraint_from_timetree_response(
    attempt, response_record, ncbi, subtree_species_label_sets, args
):
    context = attempt["context"]
    node = context["node"]
    leaf_names = context["leaf_names"]
    if response_record["error"] is not None:
        txt = "Skipping. Failed to retrieve data from timetree.org for the MRCA of {}\n"
        sys.stderr.write(txt.format(",".join(leaf_names)))
        return None
    if response_record["status_code"] != 200:
        txt = "Skipping. Failed to retrieve data from timetree.org for the MRCA of {}\n"
        sys.stderr.write(txt.format(",".join(leaf_names)))
        return None
    timetree_result = re.sub(".*;</script>", "", response_record["text"])
    if "MRCA node not found" in timetree_result:
        txt = "Skipping. No MRCA found at timetree.org for the node containing: {}\n"
        sys.stderr.write(txt.format(",".join(leaf_names)))
        return None
    if "No study info found for node" in timetree_result:
        txt = "Skipping. No study info found at timetree.org for the node containing: {}\n"
        sys.stderr.write(txt.format(",".join(leaf_names)))
        return None
    if "No TimeTree study info available for this MRCA" in timetree_result:
        txt = "Skipping. No TimeTree study info available for this MRCA for the node containing: {}\n"
        sys.stderr.write(txt.format(",".join(leaf_names)))
        return None
    if not is_mrca_clade_root(
        node,
        timetree_result,
        ncbi,
        subtree_leaf_name_sets=subtree_species_label_sets,
        taxid_to_species_labels=attempt["taxid_to_species_labels"],
    ):
        txt = "Skipping. Lack of timetree.org information for the MRCA of {}\n"
        sys.stderr.write(txt.format(",".join(leaf_names)))
        return None
    timetree_keys = re.sub("\r\n.*", "", re.sub("<br>.*", "", timetree_result)).split(
        ","
    )
    timetree_values = re.sub(".*\r\n", "", re.sub(".*<br>", "", timetree_result)).split(
        ","
    )
    timetree_dict = dict()
    for key, value in zip(timetree_keys, timetree_values, strict=True):
        timetree_dict[key] = value
    required_keys = ["precomputed_age", "precomputed_ci_low", "precomputed_ci_high"]
    if any(key not in timetree_dict for key in required_keys):
        txt = "Skipping. Unexpected response format from timetree.org for the node containing: {}\n"
        sys.stderr.write(txt.format(",".join(leaf_names)))
        return None
    try:
        age = _finite_number(
            timetree_dict["precomputed_age"], "TimeTree point age", minimum=0
        )
        ci_low = _finite_number(
            timetree_dict["precomputed_ci_low"], "TimeTree lower age", minimum=0
        )
        ci_high = _finite_number(
            timetree_dict["precomputed_ci_high"],
            "TimeTree upper age",
            minimum=0,
            minimum_inclusive=False,
        )
    except ValueError:
        txt = "Skipping. Non-numeric age estimate from timetree.org for the node containing: {}\n"
        sys.stderr.write(txt.format(",".join(leaf_names)))
        return None
    if ci_low > ci_high or age < ci_low or age > ci_high:
        txt = "Skipping. Inconsistent age estimates from timetree.org for the MRCA of {}\n"
        sys.stderr.write(txt.format(",".join(leaf_names)))
        return None
    if args.timetree == "point":
        constraint = "@" + _number_text(timetree_dict["precomputed_age"])
    elif args.timetree == "ci":
        constraint = (
            "B("
            + ", ".join(
                [
                    _number_text(timetree_dict["precomputed_ci_low"]),
                    _number_text(timetree_dict["precomputed_ci_high"]),
                    _tail_probability(args, "lower"),
                    _tail_probability(args, "upper"),
                ]
            )
            + ")"
        )
    else:
        return None
    return "'" + constraint + "'"


def _tail_probability(args, side):
    return _validated_tail_probability(args, side)


def _requested_species_tips(tree, left_species, right_species):
    # Internal labels, including the placeholder, can also be valid tip names.
    matches: dict[str, list] = {left_species: [], right_species: []}
    for tip in tree.leaves():
        if tip.name in matches:
            matches[tip.name].append(tip)
    missing_species = [name for name, tips in matches.items() if not tips]
    if missing_species:
        raise ValueError(
            "Species not found in the input tree: {}".format(", ".join(missing_species))
        )
    for name, tips in matches.items():
        if len(tips) > 1:
            raise ValueError(
                f"Ambiguous species name: {name} matches {len(tips)} tips in the input tree."
            )
    return [matches[left_species][0], matches[right_species][0]]


def add_common_anc_constraint(tree, args):
    if (args.left_species is None) or (args.right_species is None):
        raise ValueError(
            "'--left-species' and '--right-species' are required when '--timetree no'."
        )
    if args.left_species == args.right_species:
        raise ValueError(
            "'--left-species' and '--right-species' must be different species."
        )
    if (args.lower_bound is None) and (args.upper_bound is None):
        raise ValueError(
            "Specify at least one of '--lower-bound' or '--upper-bound' when '--timetree no'."
        )
    lower_bound = None
    upper_bound = None
    if args.lower_bound is not None:
        lower_bound = _finite_number(args.lower_bound, "'--lower-bound'", minimum=0)
    if args.upper_bound is not None:
        upper_bound = _finite_number(
            args.upper_bound,
            "'--upper-bound'",
            minimum=0,
            minimum_inclusive=False,
        )
    if (
        lower_bound is not None
        and upper_bound is not None
        and lower_bound > upper_bound
    ):
        raise ValueError("'--lower-bound' must be <= '--upper-bound'.")
    _finite_number(args.lower_offset, "'--lower-offset'", minimum=0)
    _finite_number(
        args.lower_scale,
        "'--lower-scale'",
        minimum=0,
        minimum_inclusive=False,
    )
    lower_tail_probability = _tail_probability(args, "lower")
    upper_tail_probability = _tail_probability(args, "upper")
    tips = _requested_species_tips(tree, args.left_species, args.right_species)
    common_anc = tree.common_ancestor(tips)
    is_point_bound = (
        lower_bound is not None
        and upper_bound is not None
        and abs(lower_bound - upper_bound) < 10**-12
    )
    if is_point_bound:
        constraint = "@" + _number_text(args.lower_bound)
    elif lower_bound is not None and upper_bound is not None:
        constraint = (
            "B("
            + ", ".join(
                [
                    _number_text(args.lower_bound),
                    _number_text(args.upper_bound),
                    lower_tail_probability,
                    upper_tail_probability,
                ]
            )
            + ")"
        )
    elif lower_bound is not None:
        constraint = (
            "L("
            + ", ".join(
                [
                    _number_text(args.lower_bound),
                    _number_text(args.lower_offset),
                    _number_text(args.lower_scale),
                    lower_tail_probability,
                ]
            )
            + ")"
        )
    elif upper_bound is not None:
        constraint = (
            "U("
            + ", ".join(
                [
                    _number_text(args.upper_bound),
                    upper_tail_probability,
                ]
            )
            + ")"
        )
    constraint = "'" + constraint + "'"
    common_anc.name = constraint
    return tree


def check_leaf_taxid_availability(species_names, ncbi):
    if isinstance(species_names, dict):
        species_label_to_taxonomy_query = species_names
    else:
        species_label_to_taxonomy_query = {
            species_name: str(species_name).replace("_", " ")
            for species_name in species_names
        }
    query_names = sorted(set(species_label_to_taxonomy_query.values()))
    name2taxid = ncbi.get_name_translator(query_names)
    taxid_keys = set(name2taxid.keys())
    for ln in query_names:
        if ln not in taxid_keys:
            txt = "NCBI Taxonomy ID was not found and thus not used as query to timetree.org: {}\n"
            sys.stderr.write(txt.format(ln))


def are_both_lineage_included(node, leaf_names, subtree_leaf_name_sets=None):
    if isinstance(leaf_names, set):
        leaf_name_set = leaf_names
    else:
        leaf_name_set = set(leaf_names)
    if len(leaf_name_set) == 0:
        return False
    for child in node.get_children():
        if subtree_leaf_name_sets is None:
            child_leaf_set = set(child.leaf_names())
        else:
            child_leaf_set = subtree_leaf_name_sets[child]
        if child_leaf_set.isdisjoint(leaf_name_set):
            return False
    return True


def is_mrca_clade_root(
    node,
    timetree_result,
    ncbi,
    subtree_leaf_name_sets=None,
    taxid_to_species_labels=None,
):
    if "missing_ids" not in timetree_result:
        return True
    missing_ids = timetree_result.replace('"', "").replace("'", "").replace("\n", "")
    missing_ids = re.sub(r".*missing_ids:\[", "", missing_ids)
    missing_ids = re.sub(r"\].*", "", missing_ids)
    if len(missing_ids) == 0:
        return True
    parsed_missing_ids = []
    for mid in missing_ids.split(","):
        mid = mid.strip()
        if mid == "":
            continue
        if mid.lower() == "null":
            continue
        try:
            parsed_missing_ids.append(int(mid))
        except ValueError:
            continue
    if len(parsed_missing_ids) == 0:
        return True
    missing_ids = parsed_missing_ids
    missing_leaf_names = list()
    if taxid_to_species_labels is not None:
        for missing_id in missing_ids:
            missing_leaf_names.extend(
                sorted(taxid_to_species_labels.get(int(missing_id), []))
            )
    else:
        taxid2name = ncbi.get_taxid_translator(missing_ids)
        missing_sci_names = list(taxid2name.values())
        missing_leaf_names = [sn.replace(" ", "_") for sn in missing_sci_names]
    return are_both_lineage_included(
        node=node,
        leaf_names=missing_leaf_names,
        subtree_leaf_name_sets=subtree_leaf_name_sets,
    )


def are_two_lineage_rank_differentiated(
    node, taxids, ta_leaf_names, subtree_leaf_name_sets=None
):
    children = node.get_children()
    if len(children) != 2:
        return False
    if subtree_leaf_name_sets is None:
        child0_leaf_set = set(children[0].leaf_names())
        child1_leaf_set = set(children[1].leaf_names())
    else:
        child0_leaf_set = subtree_leaf_name_sets[children[0]]
        child1_leaf_set = subtree_leaf_name_sets[children[1]]
    child0_taxids = set()
    child1_taxids = set()
    for taxid, leaf_name in zip(taxids, ta_leaf_names, strict=True):
        if leaf_name in child0_leaf_set:
            child0_taxids.add(taxid)
        elif leaf_name in child1_leaf_set:
            child1_taxids.add(taxid)
    if len(child0_taxids - child1_taxids) == 0:
        return False
    elif len(child1_taxids - child0_taxids) == 0:
        return False
    else:
        return True


def add_timetree_constraint(tree, args):
    endpoint_url = "https://timetree.org/api"
    search_ranks = SEARCH_RANKS if args.higher_rank_search else SEARCH_RANKS[:1]
    threads = validate_threads(getattr(args, "threads", 1))
    unnamed_leaves = [leaf for leaf in tree.leaves() if not leaf.name]
    if unnamed_leaves:
        raise ValueError(
            'All leaves must have non-empty names when using "--timetree point/ci".'
        )
    (
        leaf_name_to_species_label,
        species_to_leaf_names,
        species_label_to_taxonomy_query,
    ) = get_species_group_records(
        tree,
        option_name="--infile",
        context=' for "--timetree point/ci"',
        args=args,
    )
    ncbi = get_ete_ncbitaxa(args=args)
    try:
        check_leaf_taxid_availability(species_label_to_taxonomy_query, ncbi)
        for leaf in tree.leaves():
            species_label = leaf_name_to_species_label[leaf.name]
            leaf.add_props(
                species_label=species_label,
                taxonomy_query=species_label_to_taxonomy_query[species_label],
                sci_name=species_label,
            )
        subtree_leaf_name_sets = get_subtree_leaf_name_sets(tree)
        subtree_species_label_sets = get_subtree_sci_name_sets(tree)
        name_to_taxid_cache = dict()
        timetree_response_cache: dict[str, Any] = {}
        taxid_lineage_rank_dict_cache = dict()
        node_contexts = list()
        for node in tree.traverse():
            if node.is_leaf:
                continue
            node.name = _NO_CONSTRAINT
            leaf_names = sorted(subtree_leaf_name_sets[node])
            species_labels = sorted(subtree_species_label_sets[node])
            query_name_to_species_labels = defaultdict(list)
            for species_label in species_labels:
                taxonomy_query = species_label_to_taxonomy_query.get(species_label)
                if taxonomy_query in ["", None]:
                    continue
                query_name_to_species_labels[taxonomy_query].append(species_label)
            query_names_key = tuple(sorted(query_name_to_species_labels.keys()))
            if query_names_key not in name_to_taxid_cache:
                name_to_taxid_cache[query_names_key] = ncbi.get_name_translator(
                    list(query_names_key)
                )
            name2taxid = name_to_taxid_cache[query_names_key]
            taxid_assigned_species_labels = list()
            for (
                query_name,
                query_species_labels,
            ) in query_name_to_species_labels.items():
                if query_name not in name2taxid:
                    continue
                taxid_assigned_species_labels.extend(query_species_labels)
            if not are_both_lineage_included(
                node=node,
                leaf_names=set(taxid_assigned_species_labels),
                subtree_leaf_name_sets=subtree_species_label_sets,
            ):
                txt = "Skipping. Lack of NCBI Taxonomy information for the MRCA of {}\n"
                sys.stderr.write(txt.format(",".join(leaf_names)))
                continue
            species_taxid_pairs = list()
            for query_name, taxids in name2taxid.items():
                for species_label in query_name_to_species_labels.get(query_name, []):
                    for taxid in taxids:
                        species_taxid_pairs.append((species_label, int(taxid)))
            lineage_taxids = list()
            for _, sp_taxid in species_taxid_pairs:
                if sp_taxid not in taxid_lineage_rank_dict_cache:
                    lineages = ncbi.get_lineage(sp_taxid)
                    ranks = ncbi.get_rank(lineages)
                    lin_dict = dict()
                    for taxid in ranks.keys():
                        lin_dict[ranks[taxid]] = taxid
                    taxid_lineage_rank_dict_cache[sp_taxid] = lin_dict
                lineage_taxids.append(taxid_lineage_rank_dict_cache[sp_taxid])
            leaf_rank_pairs = list(
                zip(
                    [species_label for species_label, _ in species_taxid_pairs],
                    lineage_taxids,
                    strict=True,
                )
            )
            node_contexts.append(
                {
                    "node": node,
                    "leaf_names": leaf_names,
                    "lineage_taxids": lineage_taxids,
                    "leaf_rank_pairs": leaf_rank_pairs,
                }
            )
        pending_contexts = list(node_contexts)
        for search_rank in search_ranks:
            attempts = [
                attempt
                for attempt in (
                    _build_timetree_rank_attempt(
                        context=context,
                        search_rank=search_rank,
                        endpoint_url=endpoint_url,
                        subtree_species_label_sets=subtree_species_label_sets,
                    )
                    for context in pending_contexts
                )
                if attempt is not None
            ]
            if len(attempts) == 0:
                continue
            response_by_url = dict()
            if threads > 1:
                response_by_url = _fetch_timetree_urls_parallel(
                    request_urls=[attempt["request_url"] for attempt in attempts],
                    threads=threads,
                    response_cache=timetree_response_cache,
                )
            attempts_by_context_id = {
                id(attempt["context"]): attempt for attempt in attempts
            }
            next_pending_contexts = list()
            for context in pending_contexts:
                attempt = attempts_by_context_id.get(id(context))
                if attempt is None:
                    next_pending_contexts.append(context)
                    continue
                request_url = attempt["request_url"]
                response_record = response_by_url.get(request_url)
                if response_record is None:
                    response_record = _fetch_timetree_url_cached(
                        request_url=request_url,
                        response_cache=timetree_response_cache,
                    )
                constraint = _constraint_from_timetree_response(
                    attempt=attempt,
                    response_record=response_record,
                    ncbi=ncbi,
                    subtree_species_label_sets=subtree_species_label_sets,
                    args=args,
                )
                if constraint is None:
                    next_pending_contexts.append(context)
                    continue
                context["node"].name = constraint
            pending_contexts = next_pending_contexts
            if len(pending_contexts) == 0:
                break
        return tree
    finally:
        db = getattr(ncbi, "db", None)
        if db is not None:
            try:
                db.close()
            except Exception as exc:
                warn_cleanup_failure("NCBI taxonomy database handle", exc)


def _has_nonroot_constraint(node):
    return (
        not node.is_root
        and not node.is_leaf
        and bool(node.name)
        and node.name != _NO_CONSTRAINT
    )


def remove_constraint_equal_upper(tree):
    removed_constraint_count = 0
    for node in tree.traverse(strategy="postorder"):
        if _has_nonroot_constraint(node) and node.name == node.up.name:
            node.name = _NO_CONSTRAINT
            removed_constraint_count += 1
    txt = "Removed {:,} constraints that are equal to that of the parent node.\n"
    sys.stderr.write(txt.format(removed_constraint_count))
    return tree


def apply_min_clade_prop(tree, min_clade_prop):
    tree_size = len(list(tree.leaves()))
    min_clade_size = min_clade_prop * tree_size
    removed_constraint_count = 0
    subtree_leaf_name_sets = get_subtree_leaf_name_sets(tree)
    for node in tree.traverse():
        if not _has_nonroot_constraint(node):
            continue
        clade_size = len(subtree_leaf_name_sets[node])
        if clade_size < min_clade_size:
            node.name = _NO_CONSTRAINT
            removed_constraint_count += 1
    txt = "Removed {} constraints that are in clades smaller than {:,.1f}% ({:,} tips) of the tree size ({:,} tips).\n"
    sys.stderr.write(
        txt.format(
            removed_constraint_count, min_clade_prop * 100, min_clade_size, tree_size
        )
    )
    return tree


def _validate_angiocal_options(args, *, vertlife=False):
    enabled = getattr(args, "angiocal", "no") != "no"
    if enabled and vertlife:
        raise ValueError("'--angiocal' and '--vertlife-dataset' cannot be combined.")
    extra = any(
        getattr(args, key, None) not in (None, "")
        for key in ("angiocal_file", "calibration_map_tsv")
    ) or (not vertlife and getattr(args, "report", None) not in (None, ""))
    if not enabled:
        if (
            extra
            or getattr(args, "time_unit_ma", 1) != 1
            or not getattr(args, "angiocal_taxonomy", True)
        ):
            raise ValueError(
                "AngioCal input/report/unit options require '--angiocal v1.0'."
            )
        return False
    if getattr(args, "timetree", "no") != "no":
        raise ValueError("'--angiocal' and '--timetree' cannot be combined.")
    if getattr(args, "posterior", None) or any(
        getattr(args, key, None) is not None
        for key in ("left_species", "right_species", "lower_bound", "upper_bound")
    ):
        raise ValueError(
            "'--angiocal' cannot be combined with posterior or manual calibration selection."
        )
    if getattr(args, "report", None) == "-":
        raise ValueError("'--report' requires a file path.")
    if getattr(args, "angiocal_file", None) == "-":
        raise ValueError("'--angiocal-file' requires an XLS or TSV file path.")
    if getattr(args, "calibration_map_tsv", None) == "-" and any(
        getattr(args, key, None) == "-" for key in ("infile", "species_map_tsv")
    ):
        raise ValueError("Only one input may read from STDIN.")
    from nwkit.angiocal import positive_number

    positive_number(getattr(args, "time_unit_ma", 1), "'--time-unit-ma'")
    _finite_number(args.lower_offset, "'--lower-offset'", minimum=0)
    _finite_number(
        args.lower_scale, "'--lower-scale'", minimum=0, minimum_inclusive=False
    )
    return True


def _mcmctree_internal_name(name):
    calibration = parse_mcmctree_calibration(name)
    return "'" + calibration["raw"] + "'" if calibration else ""


def _serialize_mcmctree(tree, args):
    from ete4.parser import newick

    # Omit lengths and placeholder names structurally; preserve quoted tips.
    name = {"pname": "name", "read": newick.unquote, "write": newick.quote}
    empty = {"pname": "", "read": str, "write": lambda value: ""}
    parser = {
        "leaf": [name, empty],
        "internal": [{**name, "write": _mcmctree_internal_name}, empty],
    }
    nwk_text = tree.write(parser=parser, format_root_node=True)
    if args.add_header:
        nwk_text = "{:} 1\n{}".format(len(list(tree.leaves())), nwk_text)
    return nwk_text


def _angiocal_main(tree, args):
    from nwkit.angiocal import angiocal_protected_paths, load_angiocal
    from nwkit.angiocal_constraints import (
        add_angiocal_constraints,
        validate_angiocal_tree,
        write_angiocal_report,
    )
    from nwkit.file_paths import (
        validate_distinct_output_paths,
        validate_outputs_do_not_replace_inputs,
    )
    from nwkit.output_transaction import output_transaction, write_text_output

    args._nwkit_angiocal_source = None
    validate_angiocal_tree(tree)
    report_path = getattr(args, "report", None)
    outputs = [("--outfile", args.outfile), ("--report", report_path)]
    inputs = [
        ("--infile", args.infile),
        ("--angiocal-file", getattr(args, "angiocal_file", None)),
        ("--calibration-map-tsv", getattr(args, "calibration_map_tsv", None)),
        ("--species-map-tsv", getattr(args, "species_map_tsv", None)),
    ]
    inputs.extend(angiocal_protected_paths(args))
    validate_distinct_output_paths(outputs)
    validate_outputs_do_not_replace_inputs(inputs, outputs)
    dataset = load_angiocal(args)
    if not getattr(args, "angiocal_file", None):
        args._nwkit_angiocal_source = dataset.path
    validate_outputs_do_not_replace_inputs(
        [("AngioCal source/cache", dataset.path)], outputs
    )
    rows, node_count = add_angiocal_constraints(tree, dataset, args)
    if not node_count:
        if report_path:
            write_text_output(
                report_path, lambda handle: write_angiocal_report(handle, rows)
            )
        raise ValueError(
            "No AngioCal constraints could be placed. Inspect '--report'; "
            "use biological clade labels or '--calibration-map-tsv' for crown nodes."
        )
    for node in tree.traverse():
        if not node.is_leaf:
            calibration = parse_mcmctree_calibration(node.name)
            node.name = (
                "'" + calibration["raw"] + "'" if calibration else _NO_CONSTRAINT
            )
    nwk_text = _serialize_mcmctree(tree, args)
    paths = [path for _, path in outputs if path not in (None, "", "-")]
    with output_transaction(paths) as staged:
        if args.outfile != "-":
            staged.write_text(args.outfile, lambda handle: handle.write(nwk_text))
        if report_path:
            staged.write_text(
                report_path, lambda handle: write_angiocal_report(handle, rows)
            )
    if args.outfile == "-":
        print(nwk_text)


def _validate_vertlife_options(args):
    enabled = getattr(args, "vertlife_dataset", None) is not None
    if not enabled and getattr(args, "vertlife_file", None) is not None:
        raise ValueError("'--vertlife-file' requires '--vertlife-dataset'.")
    if not enabled:
        return False
    if getattr(args, "report", None) in (None, "", "-"):
        raise ValueError("'--vertlife-dataset' requires '--report' with a file path.")
    if (
        getattr(args, "timetree", "no") != "no"
        or getattr(args, "posterior", None)
        or getattr(args, "add_header", False)
        or getattr(args, "min_clade_prop", 0) != 0
        or any(
            getattr(args, key, None) is not None
            for key in ("left_species", "right_species", "lower_bound", "upper_bound")
        )
    ):
        raise ValueError(
            "VertLife age reports cannot be combined with posterior or calibration options."
        )
    return True


def _vertlife_age_rows(tree, reference):
    from nwkit.util import assign_branch_ids, get_subtree_leaf_index_extents

    # Reference clades occupy contiguous ranges in their own DFS tip order.
    # A target with the same bounds and tip count contains exactly that range,
    # because every tip label occurs once in each tree.
    tip_order = {name: i for i, name in enumerate(reference.leaf_names())}
    target_extents = get_subtree_leaf_index_extents(tree, tip_order)
    source_extents = get_subtree_leaf_index_extents(reference, tip_order)
    by_extent = {
        extent: node for node, extent in source_extents.items() if not node.is_leaf
    }
    ages, ranges = node_age_estimates_and_ranges(reference)
    for node, branch_id in assign_branch_ids(tree).items():
        if node.is_leaf:
            continue
        extent = target_extents[node]
        source = by_extent.get(extent)
        status = "clade_absent"
        low = high = age = None
        if source is not None:
            status = "child_clades_differ"
            if {target_extents[child] for child in node.children} == {
                source_extents[child] for child in source.children
            }:
                status = "matched"
                low, high = ranges[source]
                age = ages[source]
        yield branch_id, node.name, extent[2], status, age, low, high


def _mcmctree_vertlife_report(tree, args):
    import pandas as pd

    from nwkit.file_paths import (
        validate_distinct_output_paths,
        validate_outputs_do_not_replace_inputs,
    )
    from nwkit.tree_outputs import write_tree_with_tables
    from nwkit.util import (
        get_tree_property_names,
        validate_unique_named_leaves,
    )
    from nwkit.vertlife import (
        load_vertlife,
        match_species,
        precise_tree_copy_format,
        subset_reference,
    )

    outputs = [("--outfile", args.outfile), ("--report", args.report)]
    validate_distinct_output_paths(outputs)
    validate_outputs_do_not_replace_inputs(
        [
            ("--infile", args.infile),
            ("--species-map-tsv", getattr(args, "species_map_tsv", None)),
        ],
        outputs,
    )
    validate_unique_named_leaves(tree, option_name="--infile")
    labels = list(tree.leaf_names())
    if len(labels) < 2:
        raise ValueError("VertLife age reports require at least two species.")
    dataset, reference = load_vertlife(args)
    matches = match_species(reference, labels, args)
    unmatched = [label for label, _, name, _ in matches if name is None]
    if unmatched:
        raise ValueError("Unmatched VertLife labels: {}.".format(", ".join(unmatched)))
    label_counts = Counter(name for _, _, name, _ in matches)
    duplicates = sorted(name for name, count in label_counts.items() if count > 1)
    if duplicates:
        raise ValueError(
            "VertLife age reports require one tip per species: {}.".format(
                ", ".join(duplicates)
            )
        )
    reference = subset_reference(reference, label_counts)
    by_species = {name: label for label, _, name, _ in matches}
    for leaf in reference.leaves():
        leaf.name = by_species[leaf.name]
    report = pd.DataFrame(
        _vertlife_age_rows(tree, reference),
        columns=(
            "branch_id",
            "node_name",
            "num_tips",
            "status",
            "age_ma",
            "min_tip_path_myr",
            "max_tip_path_myr",
        ),
    ).assign(dataset=dataset.id, source_doi=dataset.doi, source_sha256=dataset.sha256)
    format, parser = precise_tree_copy_format(tree)
    write_tree_with_tables(
        tree,
        args,
        format=format,
        props=get_tree_property_names(tree) | {"dist", "support"},
        parser=parser,
        tables=[(args.report, report)],
    )


def mcmctree_main(args):
    vertlife_enabled = _validate_vertlife_options(args)
    angiocal_enabled = _validate_angiocal_options(args, vertlife=vertlife_enabled)
    tree = read_tree(
        args.infile,
        args.format,
        args.quoted_node_names,
        rooted=getattr(args, "input_rooted", "auto"),
    )
    if not vertlife_enabled and len(tree.get_children()) != 2:
        raise ValueError(
            "The input tree should be rooted with exactly two root children."
        )
    require_rooted(tree, "The input tree should be rooted.")
    if vertlife_enabled:
        _mcmctree_vertlife_report(tree, args)
        return
    posterior_path = getattr(args, "posterior", None)
    if posterior_path not in (None, ""):
        if posterior_path == "-" and args.infile == "-":
            raise ValueError(
                "'--infile' and '--posterior' cannot both read from STDIN."
            )
        if getattr(args, "add_header", False):
            raise ValueError("'--add-header' is not compatible with '--posterior'.")
        if getattr(args, "timetree", "no") != "no" or any(
            getattr(args, option, None) is not None
            for option in (
                "left_species",
                "right_species",
                "lower_bound",
                "upper_bound",
            )
        ):
            raise ValueError(
                "Calibration-selection options are not compatible with '--posterior'."
            )
        annotate_mcmctree_calibrations(tree)
        posterior = read_mcmctree_posterior(
            posterior_path,
            tree=tree,
            burnin=getattr(args, "posterior_burnin", 0),
            thin=getattr(args, "posterior_thin", 1),
        )
        summarize_mcmctree_posterior(
            tree,
            posterior=posterior,
            point=getattr(args, "posterior_point", "mean"),
            ci=getattr(args, "posterior_ci", "hpd"),
            level=getattr(args, "posterior_ci_level", 0.95),
        )
        write_tree(
            tree,
            args=args,
            format=1,
            props=AGE_PROPERTY_NAMES + CALIBRATION_PROPERTY_NAMES,
        )
        return
    args.min_clade_prop = _finite_number(
        args.min_clade_prop,
        "'--min-clade-prop'",
        minimum=0,
        maximum=1,
    )
    _tail_probability(args, "lower")
    _tail_probability(args, "upper")
    if angiocal_enabled:
        _angiocal_main(tree, args)
        return
    for node in tree.traverse():
        if not node.is_leaf:
            if parse_mcmctree_calibration(node.name) is not None:
                node.name = "'" + node.name + "'"
            else:
                node.name = _NO_CONSTRAINT
    if args.timetree == "no":
        if (args.left_species is None) or (args.right_species is None):
            raise ValueError(
                "'--left-species' and '--right-species' are required when '--timetree no'."
            )
        if (args.lower_bound is None) and (args.upper_bound is None):
            raise ValueError(
                "Specify at least one of '--lower-bound' or '--upper-bound' when '--timetree no'."
            )
        tree = add_common_anc_constraint(tree, args)
    elif args.timetree == "point":
        tree = add_timetree_constraint(tree, args)
    elif args.timetree == "ci":
        tree = add_timetree_constraint(tree, args)
    else:
        raise ValueError(
            "Unknown '--timetree' mode: {}. Choose from no/point/ci.".format(
                args.timetree
            )
        )
    tree = remove_constraint_equal_upper(tree)
    tree = apply_min_clade_prop(tree, min_clade_prop=args.min_clade_prop)
    nwk_text = _serialize_mcmctree(tree, args)
    if args.outfile == "-":
        print(nwk_text)
    else:
        from nwkit.output_transaction import write_text_output

        write_text_output(
            args.outfile,
            lambda handle: handle.write(nwk_text.replace("\n", os.linesep)),
        )
