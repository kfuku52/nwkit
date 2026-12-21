"""Sense codons, observed frequencies and event classes for branch mapping."""

from functools import lru_cache
from types import SimpleNamespace

import numpy as np

from nwkit.radte_codon import (
    TRANSLATION,
    encode_codons,
    gy94_edges,
    gy94_exchange,
    position_frequencies,
    state_counts,
)
from nwkit.radte_sequence import DNA_CODES, SequenceLikelihood, read_alignment_sequences

# Differences in internal translation relative to NCBI table 1 (TCAG order).
# https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
# Context-dependent stop/readthrough codes have no unique sense alphabet.
_CHANGES = {
    1: "",
    2: "TGAW ATAM AGA* AGG*",
    3: "TGAW CTTT CTCT CTAT CTGT ATAM",
    4: "TGAW",
    5: "TGAW ATAM AGAS AGGS",
    6: "TAAQ TAGQ",
    9: "TGAW AAAN AGAS AGGS",
    10: "TGAC",
    11: "",
    12: "CTGS",
    13: "TGAW ATAM AGAG AGGG",
    14: "TAAY TGAW AAAN AGAS AGGS",
    15: "TAGQ",
    16: "TAGL",
    21: "TGAW ATAM AAAN AGAS AGGS",
    22: "TCA* TAGL",
    23: "TTA*",
    24: "TGAW AGAS AGGK",
    25: "TGAG",
    26: "CTGA",
    29: "TAAY TAGY",
    30: "TAAE TAGE",
    32: "TAGW",
    33: "TAAY TGAW AGAS AGGK",
}


@lru_cache(maxsize=len(_CHANGES))
def alphabet(code):
    if code not in _CHANGES:
        raise ValueError(f"Unsupported or context-dependent genetic code: {code}")
    translation = TRANSLATION.copy()
    for change in _CHANGES[code].split():
        translation[change[:3]] = change[3]
    codons = tuple(c for c, aa in translation.items() if aa != "*")
    distances = np.array(
        [
            [sum(i != j for i, j in zip(a, b, strict=True)) for a in codons]
            for b in codons
        ]
    )
    return codons, gy94_edges(codons, translation, distances)


class CodonProfile:
    """Alignment-specific constants shared by the fit and neutral generator."""

    def __init__(self, code, matrix, empirical):
        self.code = code
        self.codons, self.edges = alphabet(code)
        weights = np.ones(matrix.shape[1], dtype=np.intp)
        if empirical:
            pi = state_counts(matrix, weights, len(self.codons))
        else:
            pi = position_frequencies(matrix, weights, self.codons, "f3x4")
        if pi.sum() == 0:
            raise ValueError("No observed codons for the frequency model.")
        self.pi = pi / pi.sum()

    def generator(self, kappa, omega):
        q = gy94_exchange(len(self.pi), self.edges, kappa, omega) * self.pi
        q[self.pi == 0, :] = 0
        scale = self.pi @ q.sum(axis=1)
        if scale <= 0:
            raise ValueError(
                "No possible substitutions with the observed codon frequencies."
            )
        q /= scale
        np.fill_diagonal(q, -q.sum(axis=1))
        return q


def prepare_likelihood(tree, alignment, *, code, sites, empirical, **parameters):
    names = list(tree.leaf_names())
    seqs = read_alignment_sequences(alignment, names)
    states, _ = alphabet(code)
    matrix, _ = encode_codons(
        seqs, names, DNA_CODES, states, mask_stops=sites == "complete"
    )
    total = matrix.shape[1]
    if sites == "complete":
        keep = ((matrix & (matrix - 1)) == 0).all(axis=0)
    else:
        keep = (matrix != (1 << len(states)) - 1).any(axis=0)
    if not keep.any():
        raise ValueError("No usable codon columns remain.")
    matrix = matrix[:, keep]
    if np.any((matrix == (1 << len(states)) - 1).all(axis=1)):
        raise ValueError("At least one sequence has no informative codons.")
    profile = CodonProfile(code, matrix, empirical)
    topology = SimpleNamespace(gene=tree, edges=list(tree.descendants()))
    model = SequenceLikelihood(
        topology,
        None,
        model="gy94",
        matrix=matrix,
        genetic_code=code,
        codon_profile=profile,
        **parameters,
    )
    return model, total
