"""Fixed-topology reversible sequence likelihood and analytic branch gradients.

The rooted pruning representation automatically treats the two root edges as
one identifiable unrooted length. No independent root-split observation enters
the sequence likelihood. Site patterns and weighted site-rate categories
are integrated exactly (conditional on the chosen substitution parameters).
"""

import gzip
from dataclasses import dataclass
from functools import cached_property
from importlib.resources import files
from typing import Any

import numpy as np
from scipy.optimize import minimize
from scipy.stats import gamma

from nwkit import radte_pruning
from nwkit._sequence import transition_tables
from nwkit.fasta import iter_fasta
from nwkit.radte_codon import (
    CODON_MODELS,
    CODONS,
    codon_matrix,
    encode_codons,
    state_counts,
)
from nwkit.site_rates import effective_mixture, fixed_mixture

DNA_STATES = "ACGT"
DNA_CODES = dict(zip(DNA_STATES, DNA_STATES, strict=True))
DNA_CODES.update(
    R="AG",
    Y="CT",
    S="CG",
    W="AT",
    K="GT",
    M="AC",
    B="CGT",
    D="AGT",
    H="ACT",
    V="ACG",
    N="ACGT",
    X="ACGT",
    **{"?": "ACGT", "-": "ACGT", "U": "T"},
)
AA_STATES = "ARNDCQEGHILKMFPSTWYV"
AA_CODES = {
    **dict(zip(AA_STATES, AA_STATES, strict=True)),
    "B": "DN",
    "Z": "EQ",
    "J": "IL",
    "X": AA_STATES,
    "?": AA_STATES,
    "-": AA_STATES,
}


def read_alignment_sequences(path, names):
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        seqs = {}
        for record in iter_fasta(handle):
            if record.name in seqs:
                raise ValueError(f"Duplicate alignment sequence: {record.name}")
            seqs[record.name] = (
                "".join(record.raw.splitlines()[1:])
                .replace(" ", "")
                .replace("\t", "")
                .upper()
            )
    if set(seqs) != set(names):
        raise ValueError("Alignment names must exactly match the gene-tree tips.")
    lengths = {len(s) for s in seqs.values()}
    if len(lengths) != 1 or not next(iter(lengths)):
        raise ValueError("Alignment must have a positive, equal sequence length.")
    return seqs


def read_alignment(path, names, alphabet="dna"):
    seqs = read_alignment_sequences(path, names)
    if alphabet == "codon":
        return encode_codons(seqs, names, DNA_CODES)
    states = DNA_STATES if alphabet == "dna" else AA_STATES
    codes = DNA_CODES if alphabet == "dna" else AA_CODES
    matrix = np.empty((len(names), len(next(iter(seqs.values())))), dtype=np.uint32)
    state_id = {s: i for i, s in enumerate(states)}
    lookup = np.zeros(128, dtype=matrix.dtype)
    for code, compatible_states in codes.items():
        lookup[ord(code)] = sum(1 << state_id[state] for state in compatible_states)
    for i, name in enumerate(names):
        sequence = seqs[name]
        if not sequence.isascii():
            invalid = next(code for code in sequence if code not in codes)
            raise ValueError(f"Unsupported {alphabet} alignment character: {invalid}")
        encoded = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
        row = lookup[encoded]
        invalid_positions = row == 0
        if invalid_positions.any():
            invalid = sequence[invalid_positions.argmax()]
            raise ValueError(f"Unsupported {alphabet} alignment character: {invalid}")
        matrix[i] = row
    return matrix, states


def gamma_rates(shape, categories):
    if categories < 1 or not np.isfinite(shape) or shape <= 0:
        raise ValueError("Gamma shape and category count must be positive.")
    if categories == 1:
        return np.ones(1)
    cutpoints = gamma.ppf(
        np.arange(categories + 1) / categories, a=shape, scale=1 / shape
    )
    moments = gamma.cdf(cutpoints, a=shape + 1, scale=1 / shape)
    rates = categories * np.diff(moments)
    if np.any(rates <= 0):
        raise ValueError("Gamma categories underflowed; increase gamma shape.")
    return rates / rates.mean()


def substitution_matrix(
    model, patterns, weights, states, kappa=2.0, exchangeabilities=None
):
    count = len(states)
    if model in {"jc69", "poisson"}:
        frequencies = np.full(count, 1 / count)
    elif model != "lg":
        frequencies = state_counts(patterns, weights, count) + 0.5
        frequencies /= frequencies.sum()
    exchange = np.ones((count, count))
    if model == "hky":
        if not np.isfinite(kappa) or kappa <= 0:
            raise ValueError("HKY kappa must be positive.")
        for a, b in [(0, 2), (1, 3)]:
            exchange[a, b] = exchange[b, a] = kappa
    if model == "gtr":
        exchangeabilities = (
            np.ones(6) if exchangeabilities is None else np.asarray(exchangeabilities)
        )
        if (
            exchangeabilities.shape != (6,)
            or not np.isfinite(exchangeabilities).all()
            or np.any(exchangeabilities <= 0)
        ):
            raise ValueError(
                "GTR requires six positive exchangeabilities in AC, AG, AT, CG, CT, GT order."
            )
        exchange[np.triu_indices(4, 1)] = exchangeabilities
        exchange[np.tril_indices(4, -1)] = exchange.T[np.tril_indices(4, -1)]
    if model in {"lg", "lg-f"}:
        text = files("nwkit").joinpath("data_model/lg.txt").read_text(encoding="utf-8")
        values = np.fromstring(
            " ".join(line for line in text.splitlines() if not line.startswith("#")),
            sep=" ",
        )
        if len(values) != 210:
            raise ValueError("Invalid packaged LG matrix.")
        exchange[np.tril_indices(20, -1)] = values[:190]
        exchange[np.triu_indices(20, 1)] = exchange.T[np.triu_indices(20, 1)]
        if model == "lg":
            frequencies = values[190:] / values[190:].sum()
    matrix = exchange * frequencies[None, :]
    np.fill_diagonal(matrix, 0)
    np.fill_diagonal(matrix, -matrix.sum(axis=1))
    matrix /= -(frequencies @ np.diag(matrix))
    return matrix, frequencies


def _site_patterns(matrix, states):
    if (
        states != DNA_STATES
        or type(matrix) is not np.ndarray
        or matrix.dtype != np.uint32
        or matrix.ndim != 2
        or not matrix.size
        or matrix.shape[1] < max(64, 4 * len(matrix))
        or matrix.max() > 15
    ):
        return np.unique(matrix, axis=1, return_counts=True)

    # Keep the first tip in each word in its most significant position.
    # Unsigned lexicographic order then matches the original tip columns.
    num_words = (len(matrix) + 15) // 16
    packed = np.empty((matrix.shape[1], num_words), dtype=np.uint64)
    word = np.empty(len(packed), dtype=np.uint64) if num_words > 1 else packed[:, 0]
    for index, first in enumerate(range(0, len(matrix), 16)):
        word[:] = matrix[first]
        for row in matrix[first + 1 : first + 16]:
            word <<= 4
            word |= row
        if num_words > 1:
            packed[:, index] = word
    del word
    if num_words == 1:
        keys, counts = np.unique(packed[:, 0], return_counts=True)
        keys = keys[:, None]
    else:
        keys, counts = np.unique(packed, axis=0, return_counts=True)
    del packed
    patterns = np.empty((len(matrix), len(counts)), dtype=matrix.dtype, order="F")
    for index in range(len(matrix) - 1, -1, -1):
        word = keys[:, index // 16]
        np.bitwise_and(word, 15, out=patterns[index], casting="unsafe")
        word >>= 4
    return patterns, counts


class SequenceLikelihood:
    def __init__(
        self,
        chronology,
        alignment,
        *,
        model="hky",
        kappa=2.0,
        gamma_shape=1.0,
        gamma_categories=4,
        rate_mixture="gamma",
        sequence_threads=1,
        free_rates=None,
        free_weights=None,
        invariant_fraction=None,
        matrix=None,
        exchangeabilities=None,
        omega=0.5,
        codon_frequencies=None,
        genetic_code=1,
        codon_profile=None,
    ):
        self.chronology = chronology
        self.fit_settings: dict[str, bool] = {}
        self.model = model
        if (
            model
            not in {"jc69", "hky", "gtr", "f81", "poisson", "lg", "lg-f"} | CODON_MODELS
        ):
            raise ValueError("Unsupported sequence substitution model.")
        self.omega = omega
        self.genetic_code = genetic_code
        self.codon_frequencies = codon_frequencies or (
            "f3x4" if model == "gy94" else "model"
        )
        self.codon_profile = codon_profile
        if codon_profile is not None:
            if model != "gy94" or matrix is None or genetic_code != codon_profile.code:
                raise ValueError("A codon profile requires matching encoded GY94 data.")
        elif model in CODON_MODELS and genetic_code != 1:
            raise ValueError("Codon models currently require standard genetic code 1.")
        self.names = [str(n.name) for n in chronology.gene.leaves()]
        alphabet = "protein" if model in {"poisson", "lg", "lg-f"} else "dna"
        if model in CODON_MODELS:
            alphabet = "codon"
        if matrix is None:
            matrix, self.states = read_alignment(alignment, self.names, alphabet)
        else:
            self.states = (
                (codon_profile.codons if codon_profile is not None else CODONS)
                if alphabet == "codon"
                else (AA_STATES if alphabet == "protein" else DNA_STATES)
            )
        self.raw_matrix = matrix
        self.patterns, self.counts = _site_patterns(matrix, self.states)
        if rate_mixture not in {"gamma", "free"}:
            raise ValueError("Choose gamma or free site rates.")
        if rate_mixture == "free" and gamma_categories < 2:
            raise ValueError("FreeRate requires at least two categories.")
        if (free_rates is None) != (free_weights is None):
            raise ValueError("Supply both FreeRate rates and weights.")
        self.rate_mixture = rate_mixture
        self.invariant_fraction = invariant_fraction
        self._gamma_settings = None
        self._matrix_settings = None
        if free_rates is not None:
            if rate_mixture != "free":
                raise ValueError("FreeRate vectors require a FreeRate model.")
            self.variable_rates, self.variable_weights = fixed_mixture(
                free_rates, free_weights, gamma_categories
            )
        elif rate_mixture == "free":
            self.variable_rates = gamma_rates(1.0, gamma_categories)
            self.variable_weights = np.full(gamma_categories, 1.0 / gamma_categories)
        self.kappa, self.gamma_shape, self.gamma_categories = (
            kappa,
            gamma_shape,
            gamma_categories,
        )
        self.exchangeabilities = (
            np.ones(6)
            if exchangeabilities is None
            else np.asarray(exchangeabilities, dtype=float).copy()
        )
        self.update_parameters()
        self.edges = chronology.edges
        self.edge_id = {n: i for i, n in enumerate(self.edges)}
        self.postorder = list(chronology.gene.traverse(strategy="postorder"))
        self.preorder = list(chronology.gene.traverse())
        self.sequence_threads = sequence_threads

    @property
    def sequence_threads(self):
        return self._sequence_threads

    @sequence_threads.setter
    def sequence_threads(self, value):
        if value != "auto" and (type(value) is not int or value < 1):
            raise ValueError("--sequence-threads must be a positive integer or auto.")
        self._sequence_threads = value
        self.__dict__.pop("workers", None)
        self.__dict__.pop("blocks", None)

    @cached_property
    def workers(self):
        return radte_pruning.Workers(self)

    @cached_property
    def blocks(self):
        return radte_pruning.pattern_blocks(self)

    def __getstate__(self):
        # A bootstrap process builds its own immutable C++ topology.
        state = self.__dict__.copy()
        state.pop("blocks", None)
        state.pop("workers", None)
        return state

    def update_parameters(self):
        settings = (self.gamma_shape, self.gamma_categories)
        if self.rate_mixture == "gamma" and self._gamma_settings != settings:
            self.variable_rates = gamma_rates(*settings)
            self.variable_weights = np.full(
                self.gamma_categories, 1.0 / self.gamma_categories
            )
            self._gamma_settings = settings
        self.rates, self.weights = effective_mixture(
            self.variable_rates, self.variable_weights, self.invariant_fraction
        )
        matrix_settings = (
            self.model,
            self.kappa,
            self.omega,
            self.codon_frequencies,
            tuple(self.exchangeabilities),
        )
        if self._matrix_settings == matrix_settings:
            return
        if self.codon_profile is not None:
            self.q = self.codon_profile.generator(self.kappa, self.omega)
            self.pi = self.codon_profile.pi
        elif self.model in CODON_MODELS:
            self.q, self.pi = codon_matrix(
                self.model,
                self.patterns,
                self.counts,
                self.kappa,
                self.omega,
                self.codon_frequencies,
            )
        else:
            self.q, self.pi = substitution_matrix(
                self.model,
                self.patterns,
                self.counts,
                self.states,
                self.kappa,
                self.exchangeabilities,
            )
        rootpi = np.sqrt(self.pi)
        # Empirical profiles can have unobserved codons. Their rows and
        # columns are isolated, with no probability mass at the root.
        rootpi[rootpi == 0] = 1.0
        symmetric = rootpi[:, None] * self.q / rootpi[None, :]
        self.eigenvalues, eigenvectors = np.linalg.eigh(symmetric)
        self.eigenvalues = np.minimum(self.eigenvalues, 0.0)
        # Every irreducible rate generator has an exact stationary eigenvalue.
        # A tiny negative eigensolver residual otherwise destroys probability
        # mass on long branches, including valid optimizer trial parameters.
        self.eigenvalues[-1] = 0.0
        self.left = eigenvectors / rootpi[:, None]
        self.right = np.ascontiguousarray(eigenvectors.T * rootpi[None, :])
        self._matrix_settings = matrix_settings

    def transition(self, length, rate):
        lengths = np.array([length])
        return (
            self._transition_tables(lengths, rate, False)[0].T,
            self._transition_tables(lengths, rate, True)[0].T,
        )

    def _transition_tables(self, lengths, rate, derivative, team=None):
        # Preserve small probabilities on short edges with expm1. On long
        # edges exp still resolves derivatives after expm1 has rounded to -1.
        exponent = self.eigenvalues * lengths[:, None] * rate
        if derivative:
            factors = np.exp(exponent) * self.eigenvalues * rate
        else:
            factors = np.expm1(exponent)
        return transition_tables(self.left, self.right, factors, derivative, team)

    def _evaluate(self, lengths, derivatives):
        return radte_pruning.evaluate(self, lengths, derivatives)

    def site_parameters(self):
        return dict(
            rate_mixture=self.rate_mixture,
            sequence_threads=self.sequence_threads,
            invariant_fraction=self.invariant_fraction,
            free_rates=self.variable_rates if self.rate_mixture == "free" else None,
            free_weights=self.variable_weights if self.rate_mixture == "free" else None,
        )

    def negative_log_likelihood(self, lengths):
        """Evaluate nuisance-parameter trials without branch derivatives."""
        return self._evaluate(lengths, False)[0]

    def value_gradient(self, lengths):
        return self._evaluate(lengths, True)[:2]

    def bootstrap(self, rng):
        count, fit = self.bootstrap_sampler()
        return fit(rng.integers(0, count, count))

    def bootstrap_sampler(self):
        return self.raw_matrix.shape[1], self._bootstrap_sites

    def _bootstrap_sites(self, columns):
        result = SequenceLikelihood(
            self.chronology,
            None,
            model=self.model,
            omega=self.omega,
            codon_frequencies=self.codon_frequencies,
            genetic_code=self.genetic_code,
            codon_profile=self.codon_profile,
            kappa=self.kappa,
            gamma_shape=self.gamma_shape,
            gamma_categories=self.gamma_categories,
            matrix=self.raw_matrix[:, columns],
            **self.site_parameters(),
            exchangeabilities=self.exchangeabilities,
        )
        result.fit_settings = getattr(self, "fit_settings", {})
        return result


@dataclass
class QuadraticLikelihood:
    """Taylor likelihood in identifiable log unrooted lengths.

    The root pair is added before taking logs. This is essential: a rooted
    branch Hessian has an unidentifiable root-split direction.
    """

    center: np.ndarray
    gradient: np.ndarray
    hessian: np.ndarray
    nll: float
    mapping: np.ndarray
    exact: Any = None

    def value_gradient(self, lengths):
        combined = np.bincount(
            self.mapping, weights=lengths, minlength=len(self.center)
        )
        difference = np.log(combined) - self.center
        gradient = self.gradient + self.hessian @ difference
        value = (
            self.nll
            + self.gradient @ difference
            + 0.5 * difference @ self.hessian @ difference
        )
        return float(value), (gradient / combined)[self.mapping]

    @cached_property
    def covariance(self):
        return np.linalg.inv(self.hessian)

    def check(self, lengths, tolerance=0.1):
        approx_value, approx_gradient = self.value_gradient(lengths)
        exact_value, exact_gradient = self.exact.value_gradient(lengths)
        error = abs(approx_value - exact_value)
        score = np.bincount(
            self.mapping, weights=(approx_gradient - exact_gradient) * lengths
        )
        # Score error in one-standard-error likelihood coordinates. Raw score
        # differences depend on alignment length and do not measure local fit.
        gradient_error = float(np.sqrt(max(0, score @ self.covariance @ score)))
        return (
            error <= tolerance and gradient_error <= tolerance,
            float(error),
            gradient_error,
        )


def build_quadratic(likelihood, initial_lengths, maxiter=1000):
    count = len(initial_lengths)
    if count > 600:
        raise ValueError(
            "Quadratic likelihood exceeds the 600-edge dense Hessian limit."
        )
    root_children = likelihood.chronology.gene.children
    root_ids = [likelihood.edge_id[n] for n in root_children]
    mapping = []
    next_id = 1
    for i in range(count):
        if i in root_ids:
            mapping.append(0)
        else:
            mapping.append(next_id)
            next_id += 1
    mapping = np.array(mapping)
    combined = np.bincount(mapping, weights=initial_lengths)
    fractions = np.ones(count)
    fractions[root_ids] = initial_lengths[root_ids] / combined[0]

    def objective(x):
        lengths = np.exp(x[mapping]) * fractions
        nll, gradient = likelihood.value_gradient(lengths)
        return nll, np.bincount(mapping, weights=gradient * lengths)

    result = minimize(
        objective,
        np.log(combined),
        jac=True,
        method="L-BFGS-B",
        bounds=[(-18.0, 4.0)] * len(combined),
        options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-5},
    )
    if not result.success or np.max(np.abs(result.jac)) > 0.01:
        raise ValueError(
            "Unclocked branch likelihood did not converge to an interior optimum."
        )
    if np.any(result.x < -17.9) or np.any(result.x > 3.9):
        raise ValueError(
            "Branch likelihood lies on a numerical bound; use exact likelihood."
        )
    hessian = np.empty((len(combined), len(combined)))
    for j in range(len(combined)):
        step = np.zeros(len(combined))
        step[j] = 1e-4
        hessian[:, j] = (
            objective(result.x + step)[1] - objective(result.x - step)[1]
        ) / 2e-4
    hessian = (hessian + hessian.T) / 2
    eigen = np.linalg.eigvalsh(hessian)
    if eigen[0] <= max(1e-8, eigen[-1] * 1e-10):
        raise ValueError(
            "Branch likelihood Hessian is singular/nonpositive; use exact likelihood."
        )
    return QuadraticLikelihood(
        result.x, result.jac, hessian, float(result.fun), mapping, likelihood
    )
