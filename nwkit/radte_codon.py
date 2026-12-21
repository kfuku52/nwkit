"""Standard-code GY94 and Kosiol et al. (2007) empirical codon models."""

from functools import lru_cache
from importlib.resources import files
from itertools import product

import numpy as np

from nwkit._kernels import encode_codon_row, singleton_counts

# NCBI translation table 1, enumerated in T,C,A,G order.
_CODE = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
TRANSLATION = dict(zip(map("".join, product("TCAG", repeat=3)), _CODE, strict=True))
CODONS = tuple(c for c, aa in TRANSLATION.items() if aa != "*")
CODON_MODELS = {"gy94", "ecmk07", "ecmrest"}
DISTANCES = np.array(
    [[sum(x != y for x, y in zip(a, b, strict=True)) for b in CODONS] for a in CODONS]
)


def encode_codons(seqs, names, codes, codons=CODONS, *, mask_stops=False):
    length = len(seqs[names[0]])
    if length % 3:
        raise ValueError("Codon alignment length must be divisible by three.")
    matrix = np.empty((len(names), length // 3), dtype=np.uint64)
    ids = {c: i for i, c in enumerate(codons)}

    def decode(token, name, j):
        if "-" in token and token != "---":
            raise ValueError(f"Partial codon gap in {name} at codon {j + 1}: {token}")
        if any(c not in codes for c in token):
            raise ValueError(f"Unsupported codon in {name} at codon {j + 1}: {token}")
        possible = map("".join, product(*(codes[c] for c in token)))
        mask = sum(1 << ids[c] for c in possible if c in ids)
        if not mask and mask_stops:
            return (1 << len(ids)) - 1
        if not mask:
            raise ValueError(f"Stop codon in {name} at codon {j + 1}: {token}")
        return mask

    symbols = bytearray(128)
    alphabet = [code for code in codes if code.isascii()]
    for i, code in enumerate(alphabet, 1):
        symbols[ord(code)] = i
    cache = np.zeros((len(alphabet) + 1,) * 3, dtype=np.uint64)
    for i, name in enumerate(names):
        encode_codon_row(seqs[name], name, symbols, cache, matrix[i], decode)
    return matrix, codons


@lru_cache(maxsize=2)
def empirical_matrix(model):
    name = "ECMunrest" if model == "ecmk07" else "ECMrest"
    text = files("nwkit").joinpath(f"data_model/{name}.txt").read_text(encoding="utf-8")
    tokens = " ".join(
        line for line in text.splitlines() if not line.startswith("#")
    ).split()
    n = len(CODONS)
    end = n * (n - 1) // 2
    exchange = np.zeros((n, n))
    exchange[np.tril_indices(n, -1)] = np.asarray(tokens[:end], dtype=float)
    exchange += exchange.T
    frequencies = np.asarray(tokens[end : end + n], dtype=float)
    order = tokens[end + n : end + 2 * n]
    if set(order) != set(CODONS) or len(set(order)) != n:
        raise ValueError("Invalid packaged ECM codon order.")
    indices = [order.index(c) for c in CODONS]
    return exchange[np.ix_(indices, indices)], frequencies[indices] / frequencies.sum()


def state_counts(patterns, weights, states):
    # Site multiplicities from np.unique are integers. Preserve the original
    # reduction for callers supplying fractional weights or custom arrays.
    if (
        patterns.dtype in (np.uint32, np.uint64)
        and isinstance(weights, np.ndarray)
        and weights.dtype == np.intp
        and weights.shape == (patterns.shape[1],)
    ):
        return singleton_counts(patterns, weights, states).astype(float)
    return np.array(
        [np.sum(weights * np.sum(patterns == (1 << i), axis=0)) for i in range(states)],
        dtype=float,
    )


@lru_cache(maxsize=1)
def _gy94_edges():
    return gy94_edges(CODONS, TRANSLATION, DISTANCES)


def gy94_edges(codons, translation, distances):
    source, target = np.nonzero(distances == 1)
    transitions, nonsynonymous = [], []
    for i, j in zip(source, target, strict=True):
        a, b = codons[i], codons[j]
        x, y = next((x, y) for x, y in zip(a, b, strict=True) if x != y)
        transitions.append({x, y} in ({"A", "G"}, {"C", "T"}))
        nonsynonymous.append(translation[a] != translation[b])
    return source, target, np.asarray(transitions), np.asarray(nonsynonymous)


def codon_matrix(model, patterns, weights, kappa, omega, frequency):
    if frequency == "f":
        pi = state_counts(patterns, weights, len(CODONS)) + 0.5
    elif frequency in {"f1x4", "f3x4"}:
        pi = position_frequencies(patterns, weights, CODONS, frequency)
    elif frequency == "fq":
        pi = np.ones(len(CODONS))
    elif frequency == "model" and model != "gy94":
        pi = empirical_matrix(model)[1].copy()
    else:
        raise ValueError(
            "Invalid codon frequencies; GY94 requires f, f1x4, f3x4 or fq."
        )
    pi /= pi.sum()
    if model == "gy94":
        exchange = gy94_exchange(len(CODONS), _gy94_edges(), kappa, omega)
    else:
        exchange = empirical_matrix(model)[0]
    q = exchange * pi[None, :]
    np.fill_diagonal(q, 0)
    # Branch length = expected nucleotide changes per codon site. A multi-base
    # ECM transition contributes its Hamming distance, not one event.
    q /= np.sum(pi[:, None] * q * DISTANCES)
    np.fill_diagonal(q, -q.sum(axis=1))
    return q, pi


def gy94_exchange(size, edges, kappa, omega):
    if not np.isfinite([kappa, omega]).all() or min(kappa, omega) <= 0:
        raise ValueError("GY94 kappa and omega must be finite and positive.")
    exchange = np.zeros((size, size))
    source, target, transition, nonsynonymous = edges
    exchange[source, target] = np.where(transition, kappa, 1.0) * np.where(
        nonsynonymous, omega, 1.0
    )
    return exchange


def position_frequencies(patterns, weights, codons, frequency):
    # Count known bases even when another position in the codon is ambiguous.
    nt = np.full((3, 4), 0.5)
    for pos in range(3):
        for base_index, base in enumerate("ACGT"):
            mask = np.uint64(
                sum(1 << i for i, c in enumerate(codons) if c[pos] == base)
            )
            known = (patterns & mask) == patterns
            nt[pos, base_index] += np.sum(weights * np.sum(known, axis=0))
    if frequency == "f1x4":
        nt[:] = nt.sum(axis=0)
    nt /= nt.sum(axis=1, keepdims=True)
    return np.array(
        [np.prod([nt[p, "ACGT".index(b)] for p, b in enumerate(c)]) for c in codons]
    )
