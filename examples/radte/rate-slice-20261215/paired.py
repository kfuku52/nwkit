"""Reproduce the 10,000-tip rate-slice stress test in a fresh directory."""

import argparse
import json
import time
import tracemalloc
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from ete4 import Tree

from nwkit.cli import parser
from nwkit.radte_inputs import read_inputs
from nwkit.radte_model import DatingProblem
from nwkit.radte_rate_slice import rate_slice_intervals


def generate(out):
    out.mkdir()
    rng = np.random.default_rng(26640000)
    m = 5000
    sites = 126

    def build(a, b):
        if b - a == 1:
            tip = Tree()
            tip.name = "S" + str(a)
            return tip
        mid = (a + b) // 2
        tree = Tree()
        tree.name = "N" + str(a) + "_" + str(b)
        tree.add_child(build(a, mid))
        tree.add_child(build(mid, b))
        return tree

    species = build(0, m)
    # Integer species ages count edges on the longest descendant path.
    ages = {}
    for n in species.traverse("postorder"):
        ages[n.name] = max((ages[c.name] + 1 for c in n.children), default=0)
        for c in n.children:
            c.dist = ages[n.name] - ages[c.name]
    (out / "species.nwk").write_text(species.write(parser=1, format_root_node=True))
    gene = species.copy()
    with (out / "mapping.tsv").open("w") as f, (out / "truth.tsv").open("w") as t:
        print("leaf_name", "species_label", sep="\t", file=f)
        print("gene_name", "truth", sep="\t", file=t)
        for tip in list(gene.leaves()):
            name = tip.name
            tip.name = "D" + name[1:]
            ages[tip.name] = ages[tip.up.name] * rng.uniform(0.15, 0.85)
            print(tip.name, ages[tip.name], sep="\t", file=t)
            for i in (1, 2):
                child = tip.add_child(name=f"{name}_{i}")
                ages[child.name] = 0
                print(child.name, name, sep="\t", file=f)
    for n in gene.traverse():
        if not n.is_root:
            n.dist = (
                (ages[n.up.name] - ages[n.name]) * 0.06 * np.exp(rng.normal(0, 0.3))
            )
    (out / "gene.nwk").write_text(gene.write(parser=1, format_root_node=True))
    q = np.zeros((4, 4))
    q[np.triu_indices(4, 1)] = [1, 3, 0.75, 1.25, 2, 1]
    q += q.T
    np.fill_diagonal(q, -q.sum(axis=1))
    q /= -np.trace(q) / 4
    # Uniform equilibrium frequencies give a symmetric GTR generator.
    eig, v = np.linalg.eigh(q)
    rates = np.array([0.15, 0.5, 1.05, 2.3])
    cat = rng.integers(4, size=sites)
    states = {gene: rng.integers(4, size=sites)}
    for n in gene.traverse():
        if n.is_root:
            continue
        p = (v * np.exp(n.dist * rates[:, None, None] * eig)) @ v.T
        states[n] = (rng.random((sites, 1)) > p[cat, states[n.up]].cumsum(axis=1)).sum(
            axis=1
        )
    alphabet = np.array(list("ACGT"))
    (out / "dna.fa").write_text(
        "".join(
            f">{n.name}\n" + "".join(alphabet[states[n]]) + "\n" for n in gene.leaves()
        )
    )


def measure(directory):
    """Replay the fitted sequence point from the same TSV in both builds."""
    args = parser.parse_args(
        [
            "radte",
            "--gene-tree",
            str(directory / "gene.nwk"),
            "--species-tree",
            str(directory / "species.nwk"),
            "--reconcile",
            "lca",
            "--species-map-tsv",
            str(directory / "mapping.tsv"),
            "--max-age",
            "100",
            "--out-prefix",
            str(directory / "seq"),
        ]
    )
    chronology = read_inputs(args)
    problem = DatingProblem(chronology)
    truth = pd.read_csv(directory / "truth.tsv", sep="\t")
    for name in ["known", "estimated", "seq"]:
        table = pd.read_csv(directory / f"{name}.nodes.tsv", sep="\t")
        dup = table.merge(truth, on="gene_name", validate="one_to_one")
        assert len(dup) == 5000 and (dup.event_type == "duplication").all()
        print(
            name,
            "covered",
            dup.truth.between(dup.interval_lower, dup.interval_upper).sum(),
            "/",
            len(dup),
        )
    manifest = json.loads((directory / "seq.manifest.json").read_text())
    assert (chronology.events.gene_clade_id == table.gene_clade_id).all()
    assert chronology.edges == chronology.nodes[1:]
    ages = chronology.lower.copy()
    ages[chronology.group_by_node] = table.estimated_age / chronology.scale
    fit = SimpleNamespace(
        ages=ages,
        rates=table.estimated_rate.to_numpy()[1:],
        diagnostics=[],
        log_rate_sd=manifest["log_rate_sd"],
        log_rate_mean=manifest["log_rate_mean"],
    )

    def run():
        fit.diagnostics.clear()
        rate_slice_intervals(fit, problem)

    for _ in range(3):
        run()
    times = []
    for _ in range(31):
        start = time.perf_counter_ns()
        run()
        times.append((time.perf_counter_ns() - start) / 1e6)
    tracemalloc.start()
    run()
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    result = (
        np.array([fit.interval_lower, fit.interval_upper])[:, chronology.group_by_node]
        * chronology.scale
    )
    expected = table[["interval_lower", "interval_upper"]].to_numpy().T
    assert fit.interval_status == manifest["uncertainty"]
    np.testing.assert_allclose(result, expected, rtol=0, atol=1e-12)
    print("10th, 50th and 90th percentiles (ms)", np.percentile(times, [10, 50, 90]))
    print(
        "Peak traced bytes",
        peak,
        "Maximum endpoint difference",
        np.max(abs(result - expected)),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=["generate", "measure"])
    cli.add_argument("directory", type=Path)
    options = cli.parse_args()
    (generate if options.mode == "generate" else measure)(options.directory)
