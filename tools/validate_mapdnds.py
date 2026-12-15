"""Small standard-code recovery experiment for the mapdnds guide."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from ete4 import Tree
from scipy.linalg import expm
from scipy.special import gammainc, gammaincinv

from nwkit.mapdnds_codon import prepare_likelihood
from nwkit.mapdnds_mapping import map_branches
from nwkit.radte_codon import CODONS, TRANSLATION
from nwkit.radte_sequence_fit import fit_sequence_model

TREE = "((a:0.12,b:0.15):0.17,(c:0.13,d:0.11):0.18);"
SITES = 512


def transition_cdfs(omega, shape=0.8):
    """Direct single-base generator and equal-mass gamma bin means."""
    q = np.zeros((len(CODONS), len(CODONS)))
    for i, x in enumerate(CODONS):
        for j, y in enumerate(CODONS):
            change = [a + b for a, b in zip(x, y, strict=True) if a != b]
            if len(change) == 1:
                q[i, j] = 2 if change[0] in ("AG", "GA", "CT", "TC") else 1
                if TRANSLATION[x] != TRANSLATION[y]:
                    q[i, j] *= omega
    q /= q.sum(axis=1).mean()
    np.fill_diagonal(q, -q.sum(axis=1))
    cuts = gammaincinv(shape, np.linspace(0, 1, 5))
    rates = 4 * np.diff(gammainc(shape + 1, cuts))
    return {
        n.dist: np.array([expm(q * n.dist * r).cumsum(axis=1) for r in rates])
        for n in Tree(TREE).descendants()
    }


def simulate(rng, cdfs):
    rates = rng.integers(4, size=SITES)
    tree = Tree(TREE)
    states = {tree: rng.integers(len(CODONS), size=SITES)}
    for n in tree.descendants("preorder"):
        cdf = cdfs[n.dist][rates, states[n.up], :-1]
        states[n] = (rng.random((SITES, 1)) > cdf).sum(axis=1)
    return "".join(
        f">{n.name}\n{''.join(CODONS[i] for i in states[n])}\n" for n in tree.leaves()
    )


def main():
    rng = np.random.default_rng(20261215)
    print("omega\treplicate\tml\tbranch_mean\tbranch_rmse")
    with TemporaryDirectory() as folder:
        path = Path(folder) / "sites.fa"
        for omega in (0.2, 1.0, 2.0):
            cdfs = transition_cdfs(omega)
            for replicate in range(1, 21):
                path.write_text(simulate(rng, cdfs), encoding="ascii")
                model, _ = prepare_likelihood(
                    Tree(TREE), str(path), code=1, sites="all", empirical=False
                )
                lengths = np.array([edge.dist for edge in model.edges])
                fit_sequence_model(
                    model, lengths, fit_kappa=True, fit_omega=True, fit_gamma=True
                )
                result, _ = map_branches(model, model.initial_lengths)
                ratios = result["omega"]
                if not np.isfinite(ratios).all():
                    raise ValueError("Undefined simulated branch ratio.")
                print(
                    omega,
                    replicate,
                    model.omega,
                    ratios.mean(),
                    np.sqrt(np.mean((ratios - omega) ** 2)),
                    sep="\t",
                    flush=True,
                )


if __name__ == "__main__":
    main()
