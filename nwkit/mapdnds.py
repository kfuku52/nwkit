"""Fixed-topology codon ML, replay and transactional branch-map outputs."""

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from ete4 import Tree
from ete4.parser import newick

from nwkit.branch_features import ensure_branch_ids, get_node_label
from nwkit.file_paths import validate_outputs_do_not_replace_inputs
from nwkit.mapdnds_cli import MODELS
from nwkit.mapdnds_codon import prepare_likelihood
from nwkit.mapdnds_mapping import map_branches
from nwkit.output_transaction import output_transaction, validate_output_targets
from nwkit.radte_sequence_fit import fit_sequence_model
from nwkit.rooting_state import require_rooted
from nwkit.species_parser import parse_species_labels
from nwkit.util import (
    read_tree,
    read_tsv_frame,
    remove_singleton,
    validate_unique_named_leaves,
)

_SCHEMA = "nwkit.mapdnds.v1"
_NORMALIZATION = "neutral-omega-1-per-nucleotide"


def _outputs(args):
    if args.threads != "auto" and args.threads < 1:
        raise ValueError("--threads must be positive.")
    if args.fit_only and (
        not args.model_out
        or args.model_in
        or args.outfile != "-"
        or args.dn_tree_out
        or args.ds_tree_out
    ):
        raise ValueError(
            "--fit-only requires --model-out and excludes mapping outputs and --model-in."
        )
    if args.tree_values == "counts" and not (args.dn_tree_out or args.ds_tree_out):
        raise ValueError("--tree-values counts requires a tree output.")
    if args.model_in and (
        args.infile != "-"
        or args.model
        or args.sites
        or args.fixed_branches
        or args.genetic_code_tsv
        or args.remove_singleton
        or any(x is not None for x in (args.kappa, args.omega, args.gamma_shape))
        or args.input_rooted != "auto"
    ):
        raise ValueError(
            "--model-in supplies the tree and fitted parameters. Omit tree and fit options."
        )
    if args.species_map_tsv and not args.genetic_code_tsv:
        raise ValueError("--species-map-tsv requires --genetic-code-tsv.")
    paths = {}
    inputs = [("--infile", args.infile)]
    input_roles = ("alignment", "model_in", "genetic_code_tsv", "species_map_tsv")
    for role in (*input_roles, "outfile", "dn_tree_out", "ds_tree_out", "model_out"):
        path = getattr(args, role)
        if path is None or (role == "outfile" and path == "-"):
            continue
        option = "--" + role.replace("_", "-")
        if path in ("", "-"):
            raise ValueError(f"{option} requires a file path.")
        if role in input_roles:
            inputs.append((option, path))
        else:
            paths[role] = path
    validate_outputs_do_not_replace_inputs(inputs, list(paths.items()))
    validate_output_targets(paths.values())
    return paths


def _species_codes(path):
    with open(path, encoding="utf-8-sig") as handle:
        text = "".join(line for line in handle if not line.lstrip().startswith("#"))
    table = read_tsv_frame(text, dtype=str, option_name="--genetic-code-tsv")
    if not {"species", "genetic_code"}.issubset(table.columns):
        raise ValueError(
            "--genetic-code-tsv requires species and genetic_code columns."
        )
    codes = {}
    for label, value in zip(table.species, table.genetic_code, strict=True):
        name = label.strip().replace(" ", "_")
        if not name or not value.strip().isdecimal() or int(value) <= 0:
            raise ValueError(
                f"Invalid species or genetic_code entry: {label!r}, {value!r}."
            )
        if name in codes:
            raise ValueError(f"Duplicate species in --genetic-code-tsv: {name}")
        codes[name] = int(value)
    return codes


def _family_code(tree, args):
    default = 1 if args.genetic_code is None else args.genetic_code
    if not args.genetic_code_tsv:
        return default
    codes = _species_codes(args.genetic_code_tsv)
    labels = parse_species_labels(
        tree.leaf_names(),
        species_parser=args.species_parser,
        species_regex=args.species_regex,
        species_map_tsv=args.species_map_tsv,
    )
    if any(not label.species_label for label in labels):
        raise ValueError(
            "mapdnds could not resolve all species for genetic-code selection."
        )
    used = {codes.get(label.species_label, default) for label in labels}
    if len(used) != 1:
        raise ValueError(
            f"mapdnds requires one genetic code per family. Found {sorted(used)}."
        )
    return used.pop()


def _load_model(path, genetic_code):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    required = {
        "tree",
        "model",
        "sites",
        "genetic_code",
        "kappa",
        "omega",
        "gamma_shape",
        "alignment_sha256",
        "input_codons",
        "used_codons",
        "fit",
        "frequencies",
    }
    if (
        not isinstance(data, dict)
        or data.get("schema") != _SCHEMA
        or data.get("normalization") != _NORMALIZATION
        or not required.issubset(data)
        or not isinstance(data["fit"], dict)
        or not isinstance(data["frequencies"], dict)
    ):
        raise ValueError("Invalid or incomplete mapdnds model.")
    if genetic_code is not None and genetic_code != data["genetic_code"]:
        raise ValueError("Saved genetic code differs from --genetic-code.")
    if (
        not isinstance(data["tree"], str)
        or not data["tree"].startswith("(")
        or not data["tree"].endswith(";")
    ):
        raise ValueError("Expected an embedded Newick tree in the saved model.")
    return Tree(data["tree"], parser=1), data


def _settings(args):
    if args.model_in:
        tree, data = _load_model(args.model_in, args.genetic_code)
    else:
        tree = read_tree(
            args.infile, args.format, args.quoted_node_names, rooted=args.input_rooted
        )
        require_rooted(tree, "mapdnds needs a rooted tree.")
        data = dict(
            schema=_SCHEMA,
            model=args.model or MODELS[0],
            sites=args.sites or "all",
            genetic_code=_family_code(tree, args),
            kappa=args.kappa if args.kappa is not None else 2.0,
            omega=args.omega if args.omega is not None else 0.5,
            gamma_shape=args.gamma_shape if args.gamma_shape is not None else 1.0,
        )
    if (
        data["model"] not in MODELS
        or data["sites"] not in ("all", "complete")
        or type(data["genetic_code"]) is not int
    ):
        raise ValueError("Invalid model, sites or genetic code.")
    for key in ("kappa", "omega", "gamma_shape"):
        x = data[key]
        if type(x) not in (float, int) or not math.isfinite(x) or x <= 0:
            raise ValueError(f"{key} must be positive and finite.")
    gamma = data["model"].endswith("+G4")
    if not gamma and args.gamma_shape is not None:
        raise ValueError("--gamma-shape requires +G4.")
    if args.fixed_branches and (
        args.kappa is None or args.omega is None or (gamma and args.gamma_shape is None)
    ):
        raise ValueError(
            "--fixed-branches requires --kappa, --omega and, for +G4, --gamma-shape."
        )
    validate_unique_named_leaves(tree, "mapdnds")
    if any(
        node.dist is None or not math.isfinite(node.dist) or node.dist < 0
        for node in tree.descendants()
    ):
        raise ValueError("Every non-root branch must have a finite nonnegative length.")
    if args.remove_singleton:
        tree = remove_singleton(tree)
    if tree.is_leaf or any(
        len(node.children) != 2 for node in tree.traverse() if not node.is_leaf
    ):
        raise ValueError("mapdnds needs a strictly bifurcating tree.")
    return tree, data


def _newick(model, lengths):
    if not np.isfinite(lengths).all():
        raise ValueError(
            "Cannot write undefined distances to Newick. Inspect the TSV status without tree outputs."
        )
    for node, value in zip(model.edges, lengths, strict=True):
        node.dist = float(value)
    return model.chronology.gene.write(
        parser=newick.make_parser(1, dist="%.17g"), props=[]
    )


def _prepare(args):
    tree, data = _settings(args)
    model, total = prepare_likelihood(
        tree,
        args.alignment,
        code=data["genetic_code"],
        sites=data["sites"],
        empirical=data["model"].startswith("YN98"),
        kappa=data["kappa"],
        omega=data["omega"],
        gamma_shape=data["gamma_shape"],
        gamma_categories=4 if data["model"].endswith("+G4") else 1,
        sequence_threads=args.threads,
    )
    lengths = np.array([n.dist for n in model.edges])
    # Bind the saved tree's tip order to the exact encoded observations used by ML.
    digest = hashlib.sha256(
        np.ascontiguousarray(model.raw_matrix, dtype="<u8")
    ).hexdigest()
    used = model.raw_matrix.shape[1]
    if args.model_in:
        if (data["alignment_sha256"], data["input_codons"], data["used_codons"]) != (
            digest,
            total,
            used,
        ):
            raise ValueError("Alignment differs from the saved mapdnds fit.")
        frequencies = data["frequencies"]
        if set(frequencies) != set(model.states) or any(
            type(frequencies[c]) not in (float, int)
            or not math.isclose(frequencies[c], p, rel_tol=1e-12)
            for c, p in zip(model.states, model.pi, strict=True)
        ):
            raise ValueError("Codon frequencies differ from the saved mapdnds fit.")
        return model, lengths, data
    if args.fixed_branches:
        fit = {"status": "fixed"}
    else:
        # Zero estimates are allowed for replay. Start a free length inside
        # the log domain instead of pinning its gradient to zero.
        initial = np.where(lengths == 0, 1e-4, lengths)
        fit = fit_sequence_model(
            model,
            initial,
            fit_kappa=args.kappa is None,
            fit_omega=args.omega is None,
            fit_gamma=model.gamma_categories > 1 and args.gamma_shape is None,
        )
        lengths = model.initial_lengths
    data.update(
        tree=_newick(model, lengths),
        fit=fit,
        kappa=model.kappa,
        omega=model.omega,
        gamma_shape=model.gamma_shape,
        input_codons=total,
        used_codons=used,
        alignment_sha256=digest,
        normalization=_NORMALIZATION,
        frequencies=dict(zip(model.states, model.pi, strict=True)),
    )
    return model, lengths, data


def _mapped_outputs(args, model, lengths, data):
    values, ll = map_branches(model, lengths)
    data.update(log_likelihood=ll, tree_values=args.tree_values)
    ensure_branch_ids(model.chronology.gene)
    table = pd.DataFrame(
        dict(
            branch_id=[get_node_label(n) for n in model.edges],
            node_name=[n.name for n in model.edges],
            branch_length=lengths,
            **values,
        )
    )
    text = {
        "outfile": table.sort_values("branch_id").to_csv(
            sep="\t",
            index=False,
            na_rep="NA",
            float_format="%.17g",
            lineterminator="\n",
        )
    }
    for role, key in [("dn_tree_out", "n"), ("ds_tree_out", "s")]:
        if getattr(args, role):
            column = ("count_" if args.tree_values == "counts" else "d") + key
            text[role] = _newick(model, values[column]) + "\n"
    return text


def mapdnds_main(args):
    paths = _outputs(args)
    model, lengths, data = _prepare(args)
    text = {} if args.fit_only else _mapped_outputs(args, model, lengths, data)
    if args.model_out:
        text["model_out"] = json.dumps(data, indent=2, allow_nan=False) + "\n"
    with output_transaction(paths.values()) as staged:
        for role, path in paths.items():
            Path(staged[path]).write_text(text[role], encoding="utf-8")
    if not args.fit_only and args.outfile == "-":
        sys.stdout.write(text["outfile"])
    print(
        f"mapdnds {data['model']}, {data['used_codons']}/{data['input_codons']} codons, "
        f"kappa={model.kappa:.6g}, omega={model.omega:.6g}, {len(lengths)} branches.",
        file=sys.stderr,
    )
