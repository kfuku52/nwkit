import math
import sys
from collections import defaultdict
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from copy import copy
from functools import partial
from typing import Any

import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.optimize import OptimizeResult, minimize
from scipy.sparse.csgraph import connected_components
from scipy.special import gammainc, gammaincinv, gammaln, logsumexp
from scipy.stats import poisson

from nwkit._kernels import (
    mk_er_transitions,
    mk_inside,
    mk_outside,
    mk_parent,
    mk_small_transition,
)
from nwkit.asr_input import (
    AsrSettings,
    asr_standard_error_columns,
    asr_trait_columns,
    continuous_tip_values,
    continuous_tip_vector_errors,
    continuous_tip_vectors,
    effective_asr_args,
    read_asr_table,
    resolve_trait_type,
)
from nwkit.asr_models import model_names
from nwkit.asr_output import (
    EnsembleTable,
    effective_output_args,
    run_ensemble_transaction,
    staged_tree_outputs,
    use_independent_outputs,
)
from nwkit.compiled_tree import CompiledTree, pack_children
from nwkit.discrete_asr_models import (
    FREQUENCY_RATIO_BOUNDS,
    model_equivalence_family,
    read_rate_design,
    read_rate_matrix,
    read_transition_graph,
    stationary_distribution,
    validate_rate_matrix,
)
from nwkit.discrete_asr_models import build_rate_matrix as _build_structured_rate_matrix
from nwkit.discrete_asr_models import initial_parameters as _initial_model_parameters
from nwkit.discrete_asr_models import parameter_kinds as _structured_parameter_kinds
from nwkit.discrete_asr_models import parameter_labels as _structured_parameter_labels
from nwkit.optimization import deterministic_multistart
from nwkit.rooting_state import require_rooted
from nwkit.site_rates import normalized_log_mixture
from nwkit.table_output import write_table_output
from nwkit.util import (
    assign_branch_ids,
    get_node_class,
    is_missing_table_value,
    parse_table_missing_values,
    read_tree,
    validate_distinct_output_paths,
    validate_unique_named_leaves,
    write_tree,
)
from nwkit.util import (
    get_process_pool_context as _get_process_pool_context,
)

DEFAULT_RATE_BOUNDS = (10**-9, 10**3)
DEFAULT_AMBIGUOUS_SEPARATOR = "|"
DEFAULT_TARGET = "all"
SUPPORTED_MODELS = model_names("discrete")
_MAX_UNIFORMIZATION_TERMS = 2_000_000
_MAX_STOCHASTIC_MAP_WORK = 2_000_000
_MAX_CACHED_BACKWARD_BYTES = 256 * 1024
_MAX_BACKWARD_BYTES = 256 * 1024 * 1024
_MAX_DIRECT_EXPONENT_NORM = 32.0
_MAX_HIDDEN_EXPANDED_STATES = 64
_MAX_COVARION_LOG_SPREAD = math.log(1e4)
_MAX_FREE_TRANSITION_PARAMETERS = 256
# A direct, stable reduction avoids SciPy's setup cost for small state spaces.
_MAX_DIRECT_LOG_SUM_STATES = 16
_MAX_MIXTURE_EDGE_VALUES = 262_144


def _parse_comma_list(value, option_name):
    if value in ["", None]:
        return list()
    items = [item.strip() for item in str(value).split(",")]
    if any(item == "" for item in items):
        raise ValueError("'{}' contains an empty item.".format(option_name))
    return items


def _integer_option(value, option_name):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{option_name} must be an integer.")
    try:
        number = float(value)
        integer = int(number)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{option_name} must be an integer.") from exc
    if not math.isfinite(number) or integer != number:
        raise ValueError(f"{option_name} must be an integer.")
    return integer


def _parse_missing_values(value):
    return parse_table_missing_values(value)


def _validate_states(states):
    if len(states) != len(set(states)):
        raise ValueError("'--states' contains duplicated states.")
    return states


def _require_multiple_discrete_states(states):
    if len(states) < 2:
        raise ValueError(
            "Discrete ASR requires at least two states; provide an explicit "
            "multi-state space with --states when only one state is observed."
        )


def _parse_states(value):
    return _validate_states(_parse_comma_list(value, "--states"))


def _parse_state_argument(value):
    if isinstance(value, (list, tuple)):
        return _validate_states([str(state) for state in value])
    return _parse_states(value)


def _parse_rate_bounds(value):
    if value in ["", None]:
        return DEFAULT_RATE_BOUNDS
    items = _parse_comma_list(value, "--rate-bounds")
    if len(items) != 2:
        raise ValueError(
            "'--rate-bounds' must contain exactly two comma-separated values."
        )
    try:
        lower = float(items[0])
        upper = float(items[1])
    except ValueError as exc:
        raise ValueError("'--rate-bounds' values must be numeric.") from exc
    if (
        (not math.isfinite(lower))
        or (not math.isfinite(upper))
        or lower <= 0.0
        or upper <= 0.0
    ):
        raise ValueError("'--rate-bounds' values must be positive finite numbers.")
    if lower >= upper:
        raise ValueError(
            "'--rate-bounds' lower bound must be smaller than the upper bound."
        )
    return lower, upper


def _parse_targets(value):
    if value in ["", None]:
        value = DEFAULT_TARGET
    targets = set()
    aliases = {
        "tip": "leaf",
        "tips": "leaf",
        "leaves": "leaf",
        "missing_tip": "missing-leaf",
        "missing-tip": "missing-leaf",
        "missing_leaf": "missing-leaf",
    }
    valid_targets = {"all", "intnode", "leaf", "missing-leaf"}
    for raw_target in _parse_comma_list(value, "--target"):
        target = aliases.get(raw_target, raw_target)
        if target not in valid_targets:
            raise ValueError("Unknown '--target': {}".format(raw_target))
        targets.add(target)
    if "all" in targets:
        return {"all"}
    return targets


def _is_missing_trait_value(value, missing_values):
    return is_missing_table_value(value, missing_values)


def _split_state_value(value, ambiguous_separator):
    state_text = str(value).strip()
    if ambiguous_separator in ["", None]:
        return [state_text]
    states = [state.strip() for state in state_text.split(ambiguous_separator)]
    if any(state == "" for state in states):
        raise ValueError(
            "Ambiguous state value contains an empty state: {}".format(state_text)
        )
    if len(states) != len(set(states)):
        raise ValueError(
            "Ambiguous state value contains duplicated states: {}".format(state_text)
        )
    return states


def _read_tip_states(
    trait_path,
    state_column,
    tree_leaf_names,
    states_arg=None,
    missing_values_arg=None,
    ambiguous_separator=DEFAULT_AMBIGUOUS_SEPARATOR,
    unmatched="warn",
    *,
    trait_df=None,
    state_source="--states",
):
    if trait_df is None:
        trait_df = read_asr_table(
            trait_path,
            state_column,
            tree_leaf_names,
            unmatched=unmatched,
            missing_values=missing_values_arg,
        )

    missing_values = _parse_missing_values(missing_values_arg)
    observed_state_by_leaf_input: dict[str, str | None] = {}
    state_set_by_leaf: dict[str, tuple[str, ...] | None] = {}
    observed_state_sets: list[list[str]] = []
    separator = "" if ambiguous_separator in ["", None] else str(ambiguous_separator)
    for leaf_name, raw_state in zip(
        trait_df["leaf_name"], trait_df[state_column], strict=True
    ):
        leaf_name = str(leaf_name)
        if _is_missing_trait_value(raw_state, missing_values):
            observed_state_by_leaf_input[leaf_name] = None
            state_set_by_leaf[leaf_name] = None
            continue
        state_set = _split_state_value(raw_state, ambiguous_separator)
        state_set_by_leaf[leaf_name] = tuple(state_set)
        observed_state_by_leaf_input[leaf_name] = separator.join(state_set)
        observed_state_sets.append(state_set)

    states = _parse_state_argument(states_arg)
    observed_states = [
        state for state_set in observed_state_sets for state in state_set
    ]
    if states:
        unknown_states = sorted(set(observed_states) - set(states))
        if unknown_states:
            raise ValueError(
                "State(s) in '--trait' are absent from the state space defined by "
                "'{}': {}".format(state_source, ", ".join(unknown_states))
            )
    else:
        seen_states = set()
        for state in observed_states:
            if state not in seen_states:
                states.append(state)
                seen_states.add(state)
    if len(states) == 0:
        raise ValueError(
            "At least one observed or explicitly listed state is required."
        )
    _require_multiple_discrete_states(states)

    state_to_index = {state: index for index, state in enumerate(states)}
    observed_state_by_leaf = {
        leaf_name: observed_state_by_leaf_input.get(leaf_name)
        for leaf_name in tree_leaf_names
    }
    likelihood_by_leaf = dict()
    for leaf_name in tree_leaf_names:
        state_set = state_set_by_leaf.get(leaf_name)
        likelihood = np.ones(len(states), dtype=float)
        if state_set is not None:
            likelihood = np.zeros(len(states), dtype=float)
            for state in state_set:
                likelihood[state_to_index[state]] = 1.0
        likelihood_by_leaf[leaf_name] = likelihood
    return states, observed_state_by_leaf, likelihood_by_leaf


def _validate_tree_for_asr(tree):
    validate_unique_named_leaves(tree, option_name="--infile", context=" for 'asr'")
    require_rooted(tree, "ASR requires a rooted tree.")
    for node in tree.traverse():
        if node.is_root:
            continue
        if node.dist is None:
            raise ValueError("ASR requires branch lengths for all non-root nodes.")
        try:
            dist = float(node.dist)
        except (TypeError, ValueError) as exc:
            raise ValueError("Branch lengths must be numeric.") from exc
        if (not math.isfinite(dist)) or dist < 0.0:
            raise ValueError("Branch lengths must be non-negative finite numbers.")


def _er_transition_matrix(branch_length, rate, num_states):
    if num_states == 1:
        return np.ones((1, 1), dtype=float)
    if rate < 0.0:
        raise ValueError("Mk transition rate must be non-negative.")
    return _er_transition_from_elapsed_rate(
        float(rate) * float(branch_length), num_states
    )


def _er_transition_from_elapsed_rate(elapsed_rate, num_states):
    exponent = -float(num_states) * elapsed_rate
    decay = math.exp(exponent)
    # expm1 preserves tiny positive transitions when exp rounds to one.
    off_diagonal = -math.expm1(exponent) / float(num_states)
    matrix = np.full((num_states, num_states), off_diagonal, dtype=float)
    diagonal = off_diagonal + decay
    np.fill_diagonal(matrix, diagonal)
    return matrix


def _get_root_prior(root_prior, states, observed_state_by_leaf, likelihood_by_leaf):
    num_states = len(states)
    if root_prior == "equal":
        return np.full(num_states, 1.0 / float(num_states), dtype=float)
    if root_prior == "empirical":
        counts = _empirical_state_counts(
            num_states, observed_state_by_leaf, likelihood_by_leaf
        )
        if counts.sum() == 0.0:
            return np.full(num_states, 1.0 / float(num_states), dtype=float)
        return counts / counts.sum()
    raise ValueError("Unsupported '--root-prior': {}".format(root_prior))


def _empirical_state_counts(num_states, observed, likelihoods):
    counts = np.zeros(num_states, dtype=float)
    for name, state in observed.items():
        likelihood = likelihoods[name]
        if state is not None or _is_informative_tip_likelihood(likelihood):
            counts += likelihood / likelihood.sum()
    return counts


def _root_prior_for_matrix(
    root_prior, states, observed_state_by_leaf, likelihood_by_leaf, rate_matrix
):
    if root_prior == "stationary":
        return stationary_distribution(rate_matrix)
    return _get_root_prior(
        root_prior, states, observed_state_by_leaf, likelihood_by_leaf
    )


def _num_rate_parameters(model, num_states, transition_graph=None, rate_design=None):
    states = [str(index) for index in range(num_states)]
    if model == "MK-DESIGN":
        if rate_design is None:
            raise ValueError("--model MK-DESIGN requires --rate-design.")
        return len(rate_design.class_names)
    return len(_structured_parameter_labels(model, states, transition_graph))


def _rate_parameter_labels(model, states, transition_graph=None, rate_design=None):
    return _structured_parameter_labels(
        model, states, transition_graph, rate_design=rate_design
    )


def _build_rate_matrix(model, states, rates, transition_graph=None, rate_design=None):
    return _build_structured_rate_matrix(
        model, states, rates, transition_graph, rate_design=rate_design
    )


def _transition_matrix(rate_matrix, branch_length):
    branch_length = _validated_branch_length(branch_length)
    if branch_length == 0.0:
        return np.eye(rate_matrix.shape[0], dtype=float)
    return _mk_transition_evaluator(rate_matrix)(branch_length)


def _validated_branch_length(branch_length):
    try:
        value = float(branch_length)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("Mk branch lengths must be non-negative and finite.") from exc
    if not math.isfinite(value) or value < 0.0:
        raise ValueError("Mk branch lengths must be non-negative and finite.")
    return value


def _prepare_generator_exponential(rate_matrix):
    absolute_rates = np.abs(rate_matrix)
    rate_scale = float(np.max(absolute_rates))
    if rate_scale == 0.0:
        return None
    scaled_rate_norm = float(np.max(np.sum(absolute_rates / rate_scale, axis=1)))
    log2_rate_norm = math.log2(rate_scale) + math.log2(scaled_rate_norm)
    # Use a nonnegative Poisson series for sparse state graphs. Padé
    # approximants can give large relative errors for endpoints that require
    # many jumps, even while their absolute error meets the expm tolerance.
    sparse_rates = np.count_nonzero(rate_matrix) < rate_matrix.size
    direct_norm = 2.0 if sparse_rates else _MAX_DIRECT_EXPONENT_NORM
    return log2_rate_norm, sparse_rates, direct_norm


def _transition_from_generator(
    rate_matrix, branch_length, prepared, time_multiplier=1.0
):
    if prepared is None:
        return np.eye(rate_matrix.shape[0], dtype=float)
    log2_rate_norm, sparse_rates, direct_norm = prepared
    if time_multiplier == 1.0:
        log2_time = math.log2(branch_length)
    else:
        time_mantissa, time_exponent = _mk_scaled_time(branch_length, time_multiplier)
        log2_time = math.log2(time_mantissa) + time_exponent
    log2_exponent_norm = log2_rate_norm + log2_time
    log2_direct_norm = math.log2(direct_norm)
    if log2_exponent_norm <= log2_direct_norm:
        exponent_norm = 2.0**log2_exponent_norm
        exponent = (
            rate_matrix * branch_length
            if time_multiplier == 1.0
            else _mk_timed_generator(rate_matrix, time_mantissa, time_exponent)
        )
        return _validated_transition_matrix(
            _exponentiate_generator(exponent, sparse_rates), exponent_norm
        )

    # scipy.linalg.expm is backward stable, but on very long CTMC branches its
    # generic scaling-and-squaring path can accumulate row-sum error large
    # enough to destroy stochasticity.  Exponentiate a moderate time interval,
    # then use the Markov semigroup while projecting only roundoff-sized row
    # errors after every square.  Computing the scale in log space also avoids
    # overflowing rate_norm * branch_length for finite inputs.
    squarings = max(
        1,
        int(math.ceil(log2_exponent_norm - log2_direct_norm)),
    )
    scaled_norm = 2.0 ** (log2_exponent_norm - squarings)
    if time_multiplier == 1.0:
        time_mantissa, time_exponent = math.frexp(branch_length)
    exponent = _mk_timed_generator(
        rate_matrix, time_mantissa, time_exponent - squarings
    )
    if np.any((rate_matrix > 0.0) & (exponent < np.finfo(float).tiny)):
        extra_squarings = int(math.ceil(math.log2(direct_norm / 2.0)))
        return _log_space_transition_matrix(
            rate_matrix,
            time_mantissa,
            time_exponent - squarings - extra_squarings,
            squarings + extra_squarings,
        )
    matrix = _validated_transition_matrix(
        _exponentiate_generator(exponent, sparse_rates), scaled_norm
    )
    exponent_norm = 2.0**log2_exponent_norm if log2_exponent_norm < 1023.0 else math.inf
    return _square_markov_matrix(matrix, squarings, exponent_norm)


def _mk_scaled_time(branch_length, multiplier):
    length, length_exponent = math.frexp(branch_length)
    scale, scale_exponent = math.frexp(multiplier)
    time, adjustment = math.frexp(length * scale)
    return time, length_exponent + scale_exponent + adjustment


def _mk_timed_generator(matrix, time_mantissa, time_exponent):
    if -1021 <= time_exponent <= 1024:
        return matrix * math.ldexp(time_mantissa, time_exponent)
    mantissas, exponents = np.frexp(matrix)
    with np.errstate(under="ignore"):
        return np.ldexp(mantissas * time_mantissa, exponents + time_exponent)


def _square_markov_matrix(matrix, squarings, exponent_norm):
    for _ in range(squarings):
        previous = matrix
        matrix = _validated_transition_matrix(matrix @ matrix, exponent_norm)
        # Once a finite-state CTMC has reached its idempotent long-time limit,
        # further squaring cannot change the result beyond floating-point
        # roundoff.  This also bounds work for extreme finite rate-time scales.
        if np.array_equal(matrix, previous):
            break
    return matrix


def _log_matrix_product(first, second):
    """Multiply nonnegative matrices represented by elementwise logarithms."""

    result = np.full((len(first), len(second)), -math.inf)
    for index in range(len(second)):
        np.logaddexp(result, first[:, index, None] + second[index, None, :], out=result)
    return result


def _log_space_transition_matrix(rate_matrix, time_mantissa, time_exponent, squarings):
    """Preserve positive rates too small to represent before squaring."""

    num_states = len(rate_matrix)
    diagonal = np.diag_indices(num_states)
    intensity = float(np.max(-rate_matrix[diagonal]))
    intensity_mantissa, intensity_exponent = math.frexp(intensity)
    scaled_intensity = math.ldexp(
        intensity_mantissa * time_mantissa,
        intensity_exponent + time_exponent,
    )
    # Form λI + Qt in log space. Combine binary exponents before converting
    # to logs so the common shift cannot cancel large log magnitudes.
    jump_rates = rate_matrix.copy()
    jump_rates[diagonal] += intensity
    mantissas, exponents = np.frexp(jump_rates)
    jump = _log_probabilities(mantissas * time_mantissa) + (
        exponents.astype(int) + time_exponent
    ) * math.log(2.0)
    term = np.full_like(jump, -math.inf)
    term[diagonal] = 0.0
    result = term.copy()
    for count in range(1, num_states + 32):
        term = _log_matrix_product(term, jump) - math.log(count)
        updated = np.logaddexp(result, term)
        if count >= num_states and np.array_equal(updated, result):
            break
        result = updated
    result -= scaled_intensity
    log_minimum = math.log(np.finfo(float).tiny)
    for step in range(squarings):
        if float(np.min(result[result != -math.inf])) >= log_minimum:
            # Once all positive entries are representable, finish with ordinary
            # products to avoid accumulating log rounding at extreme exponents.
            return _square_markov_matrix(np.exp(result), squarings - step, math.inf)
        updated = _log_matrix_product(result, result)
        updated -= logsumexp(updated, axis=1, keepdims=True)
        if np.array_equal(result, updated):
            break
        result = updated
    return _validated_transition_matrix(np.exp(result), math.inf)


def _exponentiate_generator(exponent, sparse_rates):
    if not sparse_rates:
        return expm(exponent)
    # Uniformization with λ <= 1. Use λI + Qt directly so that forming
    # a stochastic jump matrix cannot underflow tiny off-diagonal rates.
    num_states = exponent.shape[0]
    diagonal = np.diag_indices(num_states)
    intensity = float(np.max(-exponent[diagonal]))
    exponent[diagonal] += intensity
    term = np.eye(num_states)
    result = term.copy()
    # Every reachable pair has a path with at most k - 1 jumps. Include
    # these terms before applying an elementwise relative convergence test.
    for count in range(1, num_states + 32):
        term = (term @ exponent) / count
        updated = result + term
        if count >= num_states and np.array_equal(updated, result):
            break
        result = updated
    return result * math.exp(-intensity)


def _validated_transition_matrix(matrix, exponent_norm):
    tolerance = min(
        1e-8,
        max(
            1e-12,
            512.0 * np.finfo(float).eps * max(1.0, exponent_norm),
        ),
    )
    # NumPy switches to a pairwise summation starting at eight elements.
    if matrix.shape[1] < 8 and matrix.dtype == np.float64:
        return mk_small_transition(matrix, tolerance)
    if np.any(~np.isfinite(matrix)):
        raise ValueError("Failed to calculate a finite Mk transition matrix.")
    if float(np.min(matrix)) < -tolerance:
        raise ValueError(
            "Mk matrix exponentiation produced materially negative probabilities."
        )
    row_sums = matrix.sum(axis=1)
    if np.any(row_sums <= 0.0) or np.any(np.abs(row_sums - 1.0) > tolerance):
        raise ValueError(
            "Mk matrix exponentiation produced invalid transition-probability rows."
        )
    matrix = np.maximum(matrix, 0.0)
    matrix /= matrix.sum(axis=1, keepdims=True)
    return matrix


def _get_er_rate_from_matrix(rate_matrix):
    num_states = rate_matrix.shape[0]
    if num_states <= 1:
        return 0.0
    off_diagonal_mask = ~np.eye(num_states, dtype=bool)
    off_diagonal_rates = rate_matrix[off_diagonal_mask]
    if len(off_diagonal_rates) == 0:
        return 0.0
    rate = float(off_diagonal_rates[0])
    if rate < 0.0:
        return None
    # The relative error threshold can itself be subnormal for tiny rates.
    with np.errstate(under="ignore"):
        if not np.allclose(off_diagonal_rates, rate, rtol=10**-12, atol=0.0):
            return None
        expected_diagonal = -rate * float(num_states - 1)
        if not np.allclose(
            np.diag(rate_matrix), expected_diagonal, rtol=10**-12, atol=0.0
        ):
            return None
    return rate


def _log_probabilities(values):
    with np.errstate(divide="ignore"):
        return np.log(values)


def _edge_logsumexp(values):
    if values.shape[-1] <= _MAX_DIRECT_LOG_SUM_STATES:
        return np.logaddexp.reduce(values, axis=-1)
    return logsumexp(values, axis=-1)


def _probabilities_from_logs(values):
    normalizer = float(_edge_logsumexp(values))
    if not math.isfinite(normalizer):
        raise ValueError("Failed to calculate posterior state probabilities.")
    return np.exp(values - normalizer)


def _compute_inside_likelihoods(
    tree,
    likelihood_by_leaf,
    rate_matrix,
    *,
    log_space=False,
    fixed_transition_matrices=None,
    _structured_er=False,
):
    inside, log_scales, child_terms, matrices = _compute_log_inside_likelihoods(
        tree,
        likelihood_by_leaf,
        rate_matrix,
        fixed_transition_matrices=fixed_transition_matrices,
        _structured_er=_structured_er,
    )
    if not log_space:
        inside = {node: np.exp(values) for node, values in inside.items()}
        child_terms = {
            node: {child: np.exp(values) for child, values in terms.items()}
            for node, terms in child_terms.items()
        }
    return inside, log_scales, child_terms, matrices


def _er_log_transition_description(matrix):
    """Recognize an exact diagonal-plus-constant transition, without rounding."""
    diagonal = np.diag(matrix)
    a, b = float(diagonal[0]), float(matrix[0, 1])
    if (
        math.isfinite(a)
        and math.isfinite(b)
        and 0 <= b <= a
        and np.all(diagonal == a)
        and np.count_nonzero(matrix != b) == (0 if a == b else len(matrix))
    ):
        delta = a - b
        return (
            -math.inf if delta == 0 else math.log(delta),
            -math.inf if b == 0 else math.log(b),
        )
    return None


def _compute_log_inside_likelihoods(
    tree,
    likelihood_by_leaf,
    rate_matrix,
    *,
    fixed_transition_matrices=None,
    retain_messages=True,
    _structured_er=False,
    prepared_leaves=None,
    prepared_branches=None,
):
    if isinstance(rate_matrix, dict):
        sample_matrix = next(iter(rate_matrix.values()))
    else:
        sample_matrix = rate_matrix
        if fixed_transition_matrices is None:
            fixed_transition_matrices = _transition_matrices_for_tree(
                tree, rate_matrix, prepared_branches=prepared_branches
            )
    num_states = sample_matrix.shape[0]
    inside: dict[Any, np.ndarray] = {}
    log_scales = dict()
    child_terms: dict[Any, Any] = {}
    transition_matrices = dict()
    prepared_generators: dict[int, tuple[Callable, dict]] = {}
    er_descriptions = {}
    # During fitting the child messages can be consumed immediately. Keep
    # just the last log matrix for consecutive branches of equal length.
    native_score = not retain_messages and num_states <= _MAX_DIRECT_LOG_SUM_STATES
    previous_matrix = previous_log = None

    def score_terms(children):
        nonlocal previous_matrix, previous_log
        for child in children:
            if fixed_transition_matrices is None:
                _, log_matrix = _mk_regime_edge_transition(
                    rate_matrix[child], child.dist, prepared_generators
                )
            else:
                matrix = fixed_transition_matrices[child]
                if matrix is not previous_matrix:
                    previous_log = np.asarray(_log_probabilities(matrix), dtype=float)
                    previous_matrix = matrix
                log_matrix = previous_log
            yield log_matrix, inside.pop(child)[None, :]

    structured = _structured_er and num_states >= 32
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            inside[node] = (
                _log_probabilities(likelihood_by_leaf[node.name].astype(float))
                if prepared_leaves is None
                else prepared_leaves[node]
            )
            log_scales[node] = 0.0
            continue

        children = node.get_children()
        log_scale = 0.0
        if native_score:
            for child in children:
                log_scale += log_scales.pop(child)
            normalized, scales = mk_parent(score_terms(children), 1, num_states)
            inside[node] = normalized[0]
            log_scales[node] = log_scale + float(scales[0])
            continue

        likelihood = np.zeros(num_states, dtype=float)
        if retain_messages:
            child_terms[node] = dict()
        for child in children:
            if fixed_transition_matrices is not None:
                matrix = fixed_transition_matrices[child]
                if not structured:
                    log_matrix = _log_probabilities(matrix)
            else:
                matrix, log_matrix = _mk_regime_edge_transition(
                    rate_matrix[child], child.dist, prepared_generators
                )
            description = None
            if structured:
                key = id(matrix)
                if key not in er_descriptions:
                    # Retain each array so its identity cannot be recycled.
                    er_descriptions[key] = (
                        matrix,
                        _er_log_transition_description(matrix),
                    )
                description = er_descriptions[key][1]
            if description is None:
                if structured and fixed_transition_matrices is not None:
                    log_matrix = _log_probabilities(matrix)
                term = _edge_logsumexp(log_matrix + inside[child][None, :])
            else:
                log_delta, log_b = description
                term = np.logaddexp(
                    log_delta + inside[child], log_b + logsumexp(inside[child])
                )
            likelihood += term
            log_scale += log_scales[child]
            if retain_messages:
                child_terms[node][child] = term
                transition_matrices[child] = matrix
            else:
                del inside[child]
                del log_scales[child]
        scale = float(np.max(likelihood))
        if not math.isfinite(scale):
            inside[node] = likelihood
            log_scales[node] = -math.inf
            continue
        inside[node] = likelihood - scale
        log_scales[node] = log_scale + scale
    return inside, log_scales, child_terms, transition_matrices


def _mk_regime_edge_transition(matrix, edge_length, prepared_generators):
    key = id(matrix)
    if key not in prepared_generators:
        prepared_generators[key] = (_mk_transition_evaluator(matrix), {})
    transition_for_length, transitions = prepared_generators[key]
    length = _validated_branch_length(edge_length)
    if length not in transitions:
        transition = (
            np.eye(matrix.shape[0]) if length == 0.0 else transition_for_length(length)
        )
        transitions[length] = (transition, _log_probabilities(transition))
    return transitions[length]


def _log_likelihood(
    tree,
    likelihood_by_leaf,
    root_prior,
    rate_matrix,
    *,
    fixed_transition_matrices=None,
    prepared_leaves=None,
    prepared_branches=None,
):
    inside, log_scales, _, _ = _compute_log_inside_likelihoods(
        tree=tree,
        likelihood_by_leaf=likelihood_by_leaf,
        rate_matrix=rate_matrix,
        fixed_transition_matrices=fixed_transition_matrices,
        retain_messages=False,
        prepared_leaves=prepared_leaves,
        prepared_branches=prepared_branches,
    )
    return _mk_root_log_likelihood(root_prior, inside[tree], log_scales[tree])


def _mk_log_tip_probabilities(tree, likelihood_by_leaf):
    return {
        node: _log_probabilities(likelihood_by_leaf[node.name].astype(float))
        for node in tree.leaves()
    }


def _mk_root_log_likelihood(root_prior, inside, log_scale):
    root_term = float(_edge_logsumexp(_log_probabilities(root_prior) + inside))
    return log_scale + root_term


class _MkPruning:
    """One fixed topology and tip observation matrix per homogeneous Mk fit."""

    def __init__(self, tree, likelihoods, states):
        compiled = CompiledTree.from_tree(tree)
        self.compiled = compiled
        self.children = pack_children(compiled.children)
        self.tips = np.zeros((len(compiled.nodes), states))
        leaves = list(compiled.leaf_indices)
        self.tips[leaves] = _log_probabilities(
            np.asarray(
                [likelihoods[compiled.nodes[i].name] for i in leaves], dtype=float
            )
        )
        # Slot zero is the identity, also used by any zero-length edges.
        positions = {0.0: 0}
        self.indices = np.zeros(len(compiled.nodes), dtype=np.intp)
        for i, node in enumerate(compiled.nodes[1:], 1):
            length = _validated_branch_length(node.dist)
            self.indices[i] = positions.setdefault(length, len(positions))
        self.lengths = np.fromiter(positions, dtype=float)

    def _transitions(self, matrix):
        states = len(matrix)
        rate = _get_er_rate_from_matrix(matrix)
        if rate is not None:
            return mk_er_transitions(self.lengths, rate, states)
        prepared = _prepare_generator_exponential(matrix)
        transitions = np.empty((len(self.lengths), states, states))
        transitions[0] = np.eye(states)
        for i, length in enumerate(self.lengths[1:], 1):
            transitions[i] = _transition_from_generator(matrix, float(length), prepared)
        return transitions

    def __call__(self, prior, matrix, *, retain=None):
        transitions = self._transitions(matrix)
        inside = self.tips.copy()
        if retain is None:
            with np.errstate(divide="ignore"):
                np.log(transitions, out=transitions)
            scale = mk_inside(*self.children, self.indices, transitions, inside)
            return _mk_root_log_likelihood(prior, inside[0], scale)

        log_matrices = _log_probabilities(transitions)
        terms = np.empty_like(inside)
        outside = np.empty_like(inside)
        scale = mk_inside(
            *self.children, self.indices, log_matrices, inside, terms, outside
        )
        score = _mk_root_log_likelihood(prior, inside[0], scale)
        if math.isfinite(score):
            outside[0] = _log_probabilities(prior)
            mk_outside(*self.children, self.indices, log_matrices, terms, outside)
            retain["_packed_messages"] = (self, transitions, inside, outside)
        return score

    def store_marginals(self, fit, transitions, inside, outside):
        outside += inside
        normalizers = _edge_logsumexp(outside)
        if not np.isfinite(normalizers).all():
            raise ValueError("Failed to calculate posterior state probabilities.")
        outside -= normalizers[:, None]
        posterior = np.exp(outside, out=outside)
        index = self.compiled.index_by_node
        postorder = list(self.compiled.tree.traverse(strategy="postorder"))
        probabilities = np.exp(inside)
        matrices = list(transitions)
        fit["inside"] = {n: probabilities[index[n]] for n in postorder}
        fit["log_inside"] = {n: inside[index[n]] for n in postorder}
        fit["transition_matrices"] = {
            child: matrices[self.indices[index[child]]]
            for node in postorder
            for child in node.children
        }
        fit["posterior_by_node"] = {
            n: posterior[index[n]] for n in self.compiled.tree.traverse()
        }


def _mk_scorer(tree, likelihoods, states):
    if states <= _MAX_DIRECT_LOG_SUM_STATES:
        return _MkPruning(tree, likelihoods, states)
    return partial(
        _log_likelihood,
        tree,
        likelihoods,
        prepared_leaves=_mk_log_tip_probabilities(tree, likelihoods),
        prepared_branches=_mk_branch_lengths(tree),
    )


def _is_informative_tip_likelihood(likelihood):
    """Return whether a tip likelihood distinguishes at least two states."""

    values = np.asarray(likelihood, dtype=float)
    return values.ndim == 1 and len(values) > 1 and bool(np.any(values != values[0]))


def _has_informative_tip_likelihood(likelihood_by_leaf):
    return any(
        _is_informative_tip_likelihood(likelihood)
        for likelihood in likelihood_by_leaf.values()
    )


def _informative_tip_likelihood_count(likelihood_by_leaf):
    return sum(
        _is_informative_tip_likelihood(likelihood)
        for likelihood in likelihood_by_leaf.values()
    )


def _informative_descendants(tree, likelihood_by_leaf):
    informative = {}
    for node in tree.traverse(strategy="postorder"):
        if node.is_leaf:
            informative[node] = _is_informative_tip_likelihood(
                likelihood_by_leaf[node.name]
            )
        else:
            informative[node] = any(informative[child] for child in node.children)
    return informative


def _has_informative_mk_branch(tree, likelihood_by_leaf):
    informative = _informative_descendants(tree, likelihood_by_leaf)
    return any(
        not node.is_root and informative[node] and float(node.dist) > 0.0
        for node in informative
    )


def _initial_rate_value(tree, rate, rate_bounds):
    if rate is not None:
        value = float(rate)
    else:
        branch_lengths = [
            float(node.dist)
            for node in tree.traverse()
            if (not node.is_root) and node.dist is not None and float(node.dist) > 0.0
        ]
        if branch_lengths:
            scale = max(branch_lengths)
            mean_branch_length = scale * (
                math.fsum(branch_length / scale for branch_length in branch_lengths)
                / len(branch_lengths)
            )
        else:
            mean_branch_length = 1.0
        value = 1.0 / max(mean_branch_length, 1.0)
    lower, upper = rate_bounds
    return min(max(value, lower), upper)


def _fit_custom_rate_matrix(
    tree,
    states,
    likelihood_by_leaf,
    rate_bounds,
    fixed_rate_matrix,
    prior_for,
    *,
    retain_inside=False,
):
    if fixed_rate_matrix is None:
        raise ValueError("--model CUSTOM requires --rate-matrix.")
    rate_matrix = validate_rate_matrix(fixed_rate_matrix, num_states=len(states))
    final_prior = prior_for(rate_matrix)
    fit = {
        "model": "CUSTOM",
        "rates": np.array([], dtype=float),
        "rate_matrix": rate_matrix,
        "rate_estimated": False,
        "rate_bounds": rate_bounds,
        "root_prior": final_prior,
        "fit_status": "fixed",
    }
    return _fit_mk_likelihood(tree, likelihood_by_leaf, fit, retain_inside)


def _rate_root_prior(root_prior, root_prior_factory, matrix):
    return root_prior if root_prior_factory is None else root_prior_factory(matrix)


def _fixed_parametric_rate_fit(
    tree,
    model,
    states,
    likelihood_by_leaf,
    rates,
    rate_bounds,
    transition_graph,
    rate_design,
    prior_for,
    *,
    retain_inside=False,
):
    rate_matrix = _build_rate_matrix(
        model, states, rates, transition_graph, rate_design
    )
    final_prior = prior_for(rate_matrix)
    fit = {
        "model": model,
        "rates": np.asarray(rates, dtype=float),
        "rate_matrix": rate_matrix,
        "rate_estimated": False,
        "rate_bounds": rate_bounds,
        "root_prior": final_prior,
        "fit_status": "fixed",
    }
    return _fit_mk_likelihood(tree, likelihood_by_leaf, fit, retain_inside)


def _fit_mk_likelihood(tree, likelihood_by_leaf, fit, retain_inside, scorer=None):
    rate_matrix = fit.get("rate_matrix_by_node", fit["rate_matrix"])
    root_prior = fit["root_prior"]
    if (
        not isinstance(rate_matrix, dict)
        and len(rate_matrix) <= _MAX_DIRECT_LOG_SUM_STATES
    ):
        if scorer is None:
            scorer = _MkPruning(tree, likelihood_by_leaf, len(rate_matrix))
        fit["log_likelihood"] = scorer(
            root_prior, rate_matrix, retain=fit if retain_inside else None
        )
        return fit
    if retain_inside:
        inside, scales, child_terms, matrices = _compute_inside_likelihoods(
            tree,
            likelihood_by_leaf,
            rate_matrix,
            log_space=True,
            _structured_er=fit.get("model") == "ER" and not fit.get("rate_estimated"),
        )
        fit["log_likelihood"] = _mk_root_log_likelihood(
            root_prior, inside[tree], scales[tree]
        )
        fit["_inside_messages"] = (inside, child_terms, matrices)
    else:
        fit["log_likelihood"] = _log_likelihood(
            tree, likelihood_by_leaf, root_prior, rate_matrix
        )
    return fit


def _validate_initial_rate_likelihood(
    scorer,
    states,
    model,
    values,
    transition_graph,
    rate_design,
    prior_for,
):
    matrix = _build_rate_matrix(model, states, values, transition_graph, rate_design)
    try:
        value = scorer(prior_for(matrix), matrix)
    except (ValueError, ArithmeticError):
        return
    if not math.isfinite(value):
        raise ValueError(
            "Observed states have zero likelihood under the selected transition "
            "graph and root prior."
        )


def _parametric_rate_starts(lower_logs, upper_logs, initial_logs):
    num_params = len(initial_logs)
    starts = [
        lower_logs + fraction * (upper_logs - lower_logs)
        for fraction in np.linspace(0.0, 1.0, 7)
    ]
    if num_params <= 1:
        return starts
    lower_quartiles = lower_logs + 0.25 * (upper_logs - lower_logs)
    upper_quartiles = lower_logs + 0.75 * (upper_logs - lower_logs)
    starts.extend(
        [
            np.where(np.arange(num_params) % 2 == 0, lower_quartiles, upper_quartiles),
            np.where(np.arange(num_params) % 2 == 0, upper_quartiles, lower_quartiles),
            lower_quartiles
            + np.linspace(0.0, 1.0, num_params) * (upper_quartiles - lower_quartiles),
            upper_quartiles
            - np.linspace(0.0, 1.0, num_params) * (upper_quartiles - lower_quartiles),
        ]
    )
    if num_params <= 4:
        for index in range(num_params):
            for value in (lower_quartiles[index], upper_quartiles[index]):
                start = initial_logs.copy()
                start[index] = value
                starts.append(start)
    return starts


def _parameter_boundary_summary(parameters, parameter_kinds, parameter_bounds):
    tolerance = 1e-5
    values = np.asarray(parameters, dtype=float)
    lower = np.asarray([item[0] for item in parameter_bounds], dtype=float)
    upper = np.asarray([item[1] for item in parameter_bounds], dtype=float)
    rate_mask = np.asarray([kind == "rate" for kind in parameter_kinds], dtype=bool)
    frequency_mask = ~rate_mask
    lower_hits = values <= lower * (1.0 + tolerance)
    upper_hits = values >= upper * (1.0 - tolerance)
    counts: dict[str, int | str] = {
        "num_rates_at_lower_bound": int(np.sum(rate_mask & lower_hits)),
        "num_rates_at_upper_bound": int(np.sum(rate_mask & upper_hits)),
        "num_frequencies_at_lower_bound": int(np.sum(frequency_mask & lower_hits)),
        "num_frequencies_at_upper_bound": int(np.sum(frequency_mask & upper_hits)),
    }
    status_labels = (
        ("num_rates_at_lower_bound", "rate_lower_boundary"),
        ("num_rates_at_upper_bound", "rate_upper_boundary"),
        ("num_frequencies_at_lower_bound", "frequency_lower_boundary"),
        ("num_frequencies_at_upper_bound", "frequency_upper_boundary"),
    )
    statuses = [label for name, label in status_labels if counts[name]]
    counts["fit_status"] = "+".join(statuses) if statuses else "ok"
    return counts


def _minimize_mk(*args, **kwargs):
    try:
        return minimize(*args, **kwargs)
    except ValueError as exc:
        # SciPy 1.17.1 can move one ULP beyond a bound and reject its own
        # finite-difference point. Let the shared bounded Powell fallback run.
        # Remove when supported SciPy versions clip these iterates.
        if (
            kwargs.get("method") != "L-BFGS-B"
            or str(exc) != "`x0` violates bound constraints."
        ):
            raise
        return OptimizeResult(success=False, message=str(exc))


def _fit_parametric_rate_matrix(
    tree,
    model,
    states,
    likelihood_by_leaf,
    root_prior,
    rate=None,
    rate_bounds=None,
    transition_graph=None,
    rate_design=None,
    root_prior_factory=None,
    retain_inside=False,
):
    def prior_for(matrix):
        return _rate_root_prior(root_prior, root_prior_factory, matrix)

    num_params = _num_rate_parameters(model, len(states), transition_graph, rate_design)
    if num_params > _MAX_FREE_TRANSITION_PARAMETERS:
        raise ValueError(
            f"{model} would require more than {_MAX_FREE_TRANSITION_PARAMETERS} "
            "free transition parameters; reduce the state space or constrain "
            "the transition graph."
        )
    if num_params == 0:
        return _fixed_parametric_rate_fit(
            tree,
            model,
            states,
            likelihood_by_leaf,
            [],
            rate_bounds,
            transition_graph,
            rate_design,
            prior_for,
            retain_inside=retain_inside,
        )

    if model == "ER" and rate is not None:
        fixed_rate = float(rate)
        if (not math.isfinite(fixed_rate)) or fixed_rate < 0.0:
            raise ValueError("'--rate' must be a non-negative finite number.")
        return _fixed_parametric_rate_fit(
            tree,
            model,
            states,
            likelihood_by_leaf,
            [fixed_rate],
            rate_bounds,
            transition_graph,
            rate_design,
            prior_for,
            retain_inside=retain_inside,
        )

    initial_rate = _initial_rate_value(tree, rate, rate_bounds)
    parameter_kinds = _structured_parameter_kinds(
        model, states, transition_graph, rate_design=rate_design
    )
    parameter_bounds = [
        FREQUENCY_RATIO_BOUNDS if kind == "frequency_ratio" else rate_bounds
        for kind in parameter_kinds
    ]
    lower_logs = np.log([bounds[0] for bounds in parameter_bounds])
    upper_logs = np.log([bounds[1] for bounds in parameter_bounds])
    initial_values = _initial_model_parameters(
        model, states, initial_rate, transition_graph, rate_design=rate_design
    )
    initial_logs = np.log(initial_values)

    scorer = _mk_scorer(tree, likelihood_by_leaf, len(states))
    _validate_initial_rate_likelihood(
        scorer,
        states,
        model,
        initial_values,
        transition_graph,
        rate_design,
        prior_for,
    )

    def objective(log_rates):
        try:
            rates = np.exp(log_rates)
            rate_matrix = _build_rate_matrix(
                model, states, rates, transition_graph, rate_design
            )
            current_prior = prior_for(rate_matrix)
            log_likelihood = scorer(current_prior, rate_matrix)
        except (ValueError, ArithmeticError):
            return 1e100
        if not math.isfinite(log_likelihood):
            return 1e100
        return -log_likelihood

    is_pagel_design = rate_design is not None and rate_design.source.startswith(
        "PAGEL-"
    )
    try:
        optimized = deterministic_multistart(
            objective,
            initial_logs,
            list(zip(lower_logs, upper_logs, strict=True)),
            maxiter=500,
            minimizer=_minimize_mk,
            ftol=None,
            additional_starts=(
                ()
                if is_pagel_design
                else _parametric_rate_starts(lower_logs, upper_logs, initial_logs)
            ),
            fractions=(0.2, 0.5, 0.8)
            if is_pagel_design
            else (0.1, 0.25, 0.5, 0.75, 0.9),
        )
    except ValueError as exc:
        raise ValueError(f"Failed to estimate Mk model parameters: {exc}") from exc
    rates = np.exp(optimized.x)
    rate_matrix = _build_rate_matrix(
        model, states, rates, transition_graph, rate_design
    )
    final_prior = prior_for(rate_matrix)
    result = {
        "model": model,
        "rates": rates,
        "rate_matrix": rate_matrix,
        "rate_estimated": True,
        "rate_bounds": rate_bounds,
        "optimizer_success": optimized.success,
        "optimizer_message": optimized.message,
        "optimizer_starts": optimized.starts,
        "optimizer_converged_starts": optimized.converged_starts,
        "optimizer_failed_starts": optimized.failed_starts,
        "root_prior": final_prior,
    }
    result.update(_parameter_boundary_summary(rates, parameter_kinds, parameter_bounds))
    return _fit_mk_likelihood(tree, likelihood_by_leaf, result, retain_inside, scorer)


def _fit_rate_matrix(
    tree,
    model,
    states,
    likelihood_by_leaf,
    root_prior,
    rate=None,
    rate_bounds=None,
    transition_graph=None,
    rate_design=None,
    fixed_rate_matrix=None,
    root_prior_factory=None,
    regime_assignment=None,
    regime_model="ER",
    retain_inside=False,
):
    if model not in SUPPORTED_MODELS:
        raise ValueError("Unsupported '--model': {}".format(model))
    rate_bounds = DEFAULT_RATE_BOUNDS if rate_bounds is None else rate_bounds

    def prior_for(matrix):
        if root_prior_factory is None:
            return root_prior
        return root_prior_factory(matrix)

    if model == "CUSTOM":
        return _fit_custom_rate_matrix(
            tree,
            states,
            likelihood_by_leaf,
            rate_bounds,
            fixed_rate_matrix,
            prior_for,
            retain_inside=retain_inside,
        )
    num_parameters = (
        1
        if model == "MK-REGIME"
        else _num_rate_parameters(model, len(states), transition_graph, rate_design)
    )
    fully_fixed = num_parameters == 0 or (model == "ER" and rate is not None)
    if not _has_informative_tip_likelihood(likelihood_by_leaf) and not fully_fixed:
        raise ValueError(
            "Prior-only discrete ASR requires a fully fixed transition process; "
            "use ER with --rate or CUSTOM with --rate-matrix."
        )
    if model == "MK-REGIME":
        return _fit_regime_rate_matrices(
            tree=tree,
            states=states,
            likelihood_by_leaf=likelihood_by_leaf,
            root_prior=root_prior,
            rate=rate,
            rate_bounds=rate_bounds,
            transition_graph=transition_graph,
            root_prior_factory=root_prior_factory,
            regime_assignment=regime_assignment,
            regime_model=regime_model,
            retain_inside=retain_inside,
        )
    return _fit_parametric_rate_matrix(
        tree=tree,
        model=model,
        states=states,
        likelihood_by_leaf=likelihood_by_leaf,
        root_prior=root_prior,
        rate=rate,
        rate_bounds=rate_bounds,
        transition_graph=transition_graph,
        rate_design=rate_design,
        root_prior_factory=root_prior_factory,
        retain_inside=retain_inside,
    )


def _validate_informative_regimes(tree, likelihood_by_leaf, regime_assignment):
    informative_descendant = _informative_descendants(tree, likelihood_by_leaf)
    represented_edges = {
        regime_assignment.by_node[node]
        for node in tree.traverse()
        if not node.is_root and float(node.dist) > 0.0 and informative_descendant[node]
    }
    uninformative = sorted(set(regime_assignment.regimes) - represented_edges)
    if uninformative:
        raise ValueError(
            "Every estimated regime must label at least one positive-length "
            "branch ancestral to an informative observation; uninformative "
            "regime(s): " + ", ".join(uninformative)
        )


def _regime_rate_starts(initial_logs, lower_logs, upper_logs, num_regimes, per_regime):
    starts = [
        lower_logs + fraction * (upper_logs - lower_logs)
        for fraction in np.linspace(0.0, 1.0, 7)
    ]
    if num_regimes <= 1:
        return starts
    for fraction in (0.25, 0.75):
        start = initial_logs.copy()
        for regime_index in range(num_regimes):
            if regime_index % 2:
                left = regime_index * per_regime
                right = left + per_regime
                start[left:right] = lower_logs[left:right] + fraction * (
                    upper_logs[left:right] - lower_logs[left:right]
                )
        starts.append(start)
    return starts


def _fit_regime_rate_matrices(
    tree,
    states,
    likelihood_by_leaf,
    root_prior,
    rate,
    rate_bounds,
    transition_graph,
    root_prior_factory,
    regime_assignment,
    regime_model,
    *,
    retain_inside=False,
):
    if regime_assignment is None:
        raise ValueError("--model MK-REGIME requires --regime-map.")
    if regime_model not in {"ER", "SYM", "ARD", "F81", "GTR"}:
        raise ValueError("--regime-model must be one of ER, SYM, ARD, F81, or GTR.")
    regimes = regime_assignment.regimes
    _validate_informative_regimes(tree, likelihood_by_leaf, regime_assignment)
    labels = _rate_parameter_labels(regime_model, states, transition_graph)
    if not labels:
        raise ValueError("MK-REGIME requires at least one rate per regime.")
    kinds = _structured_parameter_kinds(regime_model, states, transition_graph)
    per_regime = len(labels)
    total_parameters = per_regime * len(regimes)
    if total_parameters > _MAX_FREE_TRANSITION_PARAMETERS:
        raise ValueError(
            "MK-REGIME would require more than "
            f"{_MAX_FREE_TRANSITION_PARAMETERS} free transition parameters; reduce "
            "the state space, number of regimes, or transition graph."
        )
    initial_rate = _initial_rate_value(tree, rate, rate_bounds)
    base_initial = _initial_model_parameters(
        regime_model, states, initial_rate, transition_graph
    )
    initial_values = np.tile(base_initial, len(regimes))
    all_kinds = kinds * len(regimes)
    bounds = [
        FREQUENCY_RATIO_BOUNDS if kind == "frequency_ratio" else rate_bounds
        for kind in all_kinds
    ]
    lower_logs = np.log([item[0] for item in bounds])
    upper_logs = np.log([item[1] for item in bounds])
    prepared_leaves = _mk_log_tip_probabilities(tree, likelihood_by_leaf)
    edge_regimes = tuple(
        (node, regime_assignment.by_node[node])
        for node in tree.traverse()
        if not node.is_root
    )

    def matrices_for(parameters):
        by_regime = {}
        for regime_index, regime in enumerate(regimes):
            start = regime_index * per_regime
            by_regime[regime] = _build_rate_matrix(
                regime_model,
                states,
                parameters[start : start + per_regime],
                transition_graph,
            )
        by_node = {node: by_regime[regime] for node, regime in edge_regimes}
        return by_regime, by_node

    def prior_for(by_regime):
        root_matrix = by_regime[regime_assignment.root_regime]
        return (
            root_prior
            if root_prior_factory is None
            else root_prior_factory(root_matrix)
        )

    def objective(log_parameters):
        try:
            parameters = np.exp(log_parameters)
            by_regime, by_node = matrices_for(parameters)
            current_prior = prior_for(by_regime)
            likelihood = _log_likelihood(
                tree,
                likelihood_by_leaf,
                current_prior,
                by_node,
                prepared_leaves=prepared_leaves,
            )
        except (ValueError, ArithmeticError):
            return 1e100
        return -likelihood if math.isfinite(likelihood) else 1e100

    initial_logs = np.log(initial_values)
    optimizer_bounds = list(zip(lower_logs, upper_logs, strict=True))
    try:
        optimized = deterministic_multistart(
            objective,
            initial_logs,
            optimizer_bounds,
            maxiter=800,
            minimizer=_minimize_mk,
            ftol=None,
            additional_starts=_regime_rate_starts(
                initial_logs,
                lower_logs,
                upper_logs,
                len(regimes),
                per_regime,
            ),
        )
    except ValueError as exc:
        raise ValueError(f"Failed to estimate MK-REGIME parameters: {exc}") from exc
    parameters = np.exp(optimized.x)
    by_regime, by_node = matrices_for(parameters)
    final_prior = prior_for(by_regime)
    rates_by_regime = {
        regime: parameters[index * per_regime : (index + 1) * per_regime]
        for index, regime in enumerate(regimes)
    }
    result = {
        "model": "MK-REGIME",
        "regime_model": regime_model,
        "regimes": regimes,
        "rates": parameters,
        "rates_by_regime": rates_by_regime,
        "rate_matrix": by_regime[regime_assignment.root_regime],
        "rate_matrices_by_regime": by_regime,
        "rate_matrix_by_node": by_node,
        "regime_by_node": regime_assignment.by_node,
        "regime_map_source": regime_assignment.source,
        "root_regime": regime_assignment.root_regime,
        "rate_estimated": True,
        "rate_bounds": rate_bounds,
        "optimizer_success": optimized.success,
        "optimizer_message": optimized.message,
        "optimizer_starts": optimized.starts,
        "optimizer_converged_starts": optimized.converged_starts,
        "optimizer_failed_starts": optimized.failed_starts,
        "root_prior": final_prior,
    }
    result.update(_parameter_boundary_summary(parameters, all_kinds, bounds))
    return _fit_mk_likelihood(tree, likelihood_by_leaf, result, retain_inside)


def _compute_outside_likelihoods(
    tree, child_terms, transition_matrices, root_prior, *, log_space=False
):
    if not log_space:
        child_terms = {
            node: {child: _log_probabilities(term) for child, term in terms.items()}
            for node, terms in child_terms.items()
        }
    outside = _compute_log_outside_likelihoods(
        tree, child_terms, transition_matrices, root_prior
    )
    return (
        outside
        if log_space
        else {node: np.exp(values) for node, values in outside.items()}
    )


def _compute_log_outside_likelihoods(
    tree, child_terms, transition_matrices, root_prior
):
    outside = {tree: _log_probabilities(root_prior)}
    for node in tree.traverse(strategy="preorder"):
        children = list(node.get_children())
        if len(children) == 0:
            continue
        terms = [child_terms[node][child] for child in children]
        prefix_log_sums = [np.zeros_like(outside[node], dtype=float)]
        for term in terms:
            prefix_log_sums.append(prefix_log_sums[-1] + term)
        suffix_log_sum = np.zeros_like(outside[node], dtype=float)
        for child_index in range(len(children) - 1, -1, -1):
            child = children[child_index]
            sibling_log_sum = prefix_log_sums[child_index] + suffix_log_sum
            parent_log_weight = outside[node] + sibling_log_sum
            matrix = _log_probabilities(transition_matrices[child])
            outside[child] = _edge_logsumexp(matrix.T + parent_log_weight[None, :])
            total = float(_edge_logsumexp(outside[child]))
            if math.isfinite(total):
                outside[child] -= total
            suffix_log_sum = suffix_log_sum + terms[child_index]
    return outside


def _root_prior_configuration(
    root_prior_mode, states, observed_state_by_leaf, likelihood_by_leaf
):
    if root_prior_mode != "stationary":
        return (
            _get_root_prior(
                root_prior_mode,
                states,
                observed_state_by_leaf,
                likelihood_by_leaf,
            ),
            None,
        )
    root_prior = np.full(len(states), 1.0 / float(len(states)), dtype=float)

    def root_prior_factory(matrix):
        return _root_prior_for_matrix(
            root_prior_mode,
            states,
            observed_state_by_leaf,
            likelihood_by_leaf,
            matrix,
        )

    return root_prior, root_prior_factory


def _add_rate_design_fit_metadata(fit, rate_design):
    if rate_design is not None:
        fit.update(
            {
                "rate_class_names": rate_design.class_names,
                "rate_design_source": rate_design.source,
            }
        )


def compute_mk_marginals(
    tree,
    states,
    observed_state_by_leaf,
    likelihood_by_leaf,
    model="ER",
    rate=None,
    root_prior_mode="equal",
    rate_bounds=None,
    transition_graph=None,
    rate_design=None,
    fixed_rate_matrix=None,
    regime_assignment=None,
    regime_model="ER",
    *,
    _compute_posterior=True,
):
    _require_multiple_discrete_states(states)
    root_prior, root_prior_factory = _root_prior_configuration(
        root_prior_mode, states, observed_state_by_leaf, likelihood_by_leaf
    )
    fit = _fit_rate_matrix(
        tree=tree,
        model=model,
        states=states,
        likelihood_by_leaf=likelihood_by_leaf,
        root_prior=root_prior,
        rate=rate,
        rate_bounds=DEFAULT_RATE_BOUNDS if rate_bounds is None else rate_bounds,
        transition_graph=transition_graph,
        rate_design=rate_design,
        fixed_rate_matrix=fixed_rate_matrix,
        root_prior_factory=root_prior_factory,
        regime_assignment=regime_assignment,
        regime_model=regime_model,
        retain_inside=_compute_posterior,
    )
    root_prior = fit.get("root_prior", root_prior)
    if not math.isfinite(fit["log_likelihood"]):
        raise ValueError(
            "The observed tip states have zero likelihood under the Mk model."
        )
    fit["root_prior"] = root_prior
    fit["sample_size"] = _informative_tip_likelihood_count(likelihood_by_leaf)
    _add_rate_design_fit_metadata(fit, rate_design)
    if not _compute_posterior:
        return {}, fit
    return _mk_marginals_from_fit(tree, likelihood_by_leaf, fit), fit


def _mk_marginals_from_fit(tree, likelihood_by_leaf, fit):
    if "_packed_messages" in fit:
        scorer, matrices, inside, outside = fit.pop("_packed_messages")
        scorer.store_marginals(fit, matrices, inside, outside)
        return fit["posterior_by_node"]
    messages = fit.pop("_inside_messages", None)
    if messages is None:
        inside, _, child_terms, transition_matrices = _compute_inside_likelihoods(
            tree,
            likelihood_by_leaf,
            fit.get("rate_matrix_by_node", fit["rate_matrix"]),
            log_space=True,
            _structured_er=fit.get("model") == "ER" and not fit.get("rate_estimated"),
        )
    else:
        inside, child_terms, transition_matrices = messages
    outside = _compute_outside_likelihoods(
        tree=tree,
        child_terms=child_terms,
        transition_matrices=transition_matrices,
        root_prior=fit["root_prior"],
        log_space=True,
    )
    posterior_by_node = {
        node: _probabilities_from_logs(inside[node] + outside[node])
        for node in tree.traverse()
    }
    fit.update(
        {
            "inside": {node: np.exp(values) for node, values in inside.items()},
            "log_inside": inside,
            "transition_matrices": transition_matrices,
            "posterior_by_node": posterior_by_node,
        }
    )
    return posterior_by_node


def _mk_branch_lengths(tree):
    return tuple(
        (node, _validated_branch_length(node.dist))
        for node in tree.traverse(strategy="preorder")
        if not node.is_root
    )


def _transition_matrices_for_tree(
    tree, rate_matrix, *, prepared_branches=None, time_multiplier=1.0
):
    """Build each unique branch-length transition once for one generator."""

    transition_for_length = _mk_transition_evaluator(rate_matrix, time_multiplier)
    branches = (
        _mk_branch_lengths(tree) if prepared_branches is None else prepared_branches
    )
    by_length = {0.0: np.eye(rate_matrix.shape[0], dtype=float)}
    by_node = {}
    for node, length in branches:
        if length not in by_length:
            by_length[length] = transition_for_length(length)
        by_node[node] = by_length[length]
    return by_node


def _symmetric_generator_spectrum(matrix):
    """Diagonalize disconnected components at their own numerical scales."""
    count, labels = connected_components(matrix > 0, directed=False)
    eigenvalues = np.empty(len(matrix))
    eigenvectors = np.zeros_like(matrix)
    stationary = []
    for component in range(count):
        indices = np.flatnonzero(labels == component)
        values, vectors = np.linalg.eigh(matrix[np.ix_(indices, indices)])
        eigenvalues[indices] = values
        eigenvectors[np.ix_(indices, indices)] = vectors
        stationary.append(indices[-1])
    return eigenvalues, eigenvectors, stationary


def _symmetric_transition_matrices(rate_matrix, lengths):
    """Exponentiate an exactly reversible symmetric generator once per Q."""

    matrix = np.asarray(rate_matrix, dtype=float)
    scale = float(np.max(np.abs(matrix), initial=0.0))
    tolerance = np.finfo(float).eps * max(1.0, scale) * max(100, len(matrix))
    if not np.allclose(matrix, matrix.T, rtol=0.0, atol=tolerance):
        return None
    eigenvalues, eigenvectors, stationary = _symmetric_generator_spectrum(
        (matrix + matrix.T) / 2.0
    )
    if float(np.max(eigenvalues)) > tolerance:
        return None
    eigenvalues = np.minimum(eigenvalues, 0.0)
    # A symmetric generator has one exact stationary mode per connected
    # component. Negative roundoff in these zero modes otherwise leaks mass
    # as branch lengths grow, including for disconnected transition graphs.
    eigenvalues[stationary] = 0.0
    row_norm = float(np.max(np.sum(np.abs(matrix), axis=1), initial=0.0))
    result = {}
    for raw_length in lengths:
        length = _validated_branch_length(raw_length)
        if length == 0.0:
            result[length] = np.eye(len(matrix), dtype=float)
            continue
        with np.errstate(over="ignore", under="ignore"):
            transition = (eigenvectors * np.exp(eigenvalues * length)) @ eigenvectors.T
        if row_norm == 0.0:
            exponent_norm = 0.0
        else:
            log_exponent_norm = math.log(row_norm) + math.log(length)
            exponent_norm = (
                math.exp(log_exponent_norm)
                if log_exponent_norm <= math.log(np.finfo(float).max)
                else math.inf
            )
        result[length] = _validated_transition_matrix(transition, exponent_norm)
    return result


def _discrete_gamma_category_rates(shape, categories):
    """Return Yang's equal-probability, conditional-mean gamma categories."""

    # Both moments use the unit-scale gamma argument, so the mean-one
    # scale cancels without constructing distribution or endpoint arrays.
    boundaries = gammaincinv(shape, np.arange(1, categories, dtype=float) / categories)
    # For X ~ Gamma(shape, scale=1/shape), the partial first moment through x
    # is the CDF of Gamma(shape + 1, scale=1/shape), because E[X] = 1.
    first_moments = np.empty(categories + 1, dtype=float)
    first_moments[0], first_moments[-1] = 0.0, 1.0
    first_moments[1:-1] = gammainc(shape + 1.0, boundaries)
    rates = categories * np.diff(first_moments)
    rates /= float(np.mean(rates))
    return rates


def _mixture_log_tip_likelihoods(compiled, likelihoods_by_character):
    leaves = compiled.leaf_indices
    names = tuple(compiled.nodes[index].name for index in leaves)
    characters = likelihoods_by_character.values()
    first = next(iter(characters))
    state_shape = np.shape(first[names[0]])
    values = np.empty((len(leaves), len(characters), *state_shape), dtype=float)
    for column, likelihood in enumerate(characters):
        values[:, column] = [likelihood[name] for name in names]
    with np.errstate(divide="ignore"):
        # These are owned buffers, and every category reads the same view.
        np.log(values, out=values)
    return dict(zip(leaves, values, strict=True))


def _mixture_character_batches(likelihoods_by_character, num_states):
    batch_size = max(1, _MAX_MIXTURE_EDGE_VALUES // (num_states * num_states))
    items = tuple(likelihoods_by_character.items())
    return [
        dict(items[start : start + batch_size])
        for start in range(0, len(items), batch_size)
    ]


def _mixture_log_transitions(compiled, transitions):
    # A single pass per category serves all character batches. Keep the
    # log matrices only while evaluating that category.
    by_matrix = {}
    by_index = [None] * len(compiled.nodes)
    with np.errstate(divide="ignore"):
        for index, node in enumerate(compiled.nodes[1:], start=1):
            matrix = transitions[node]
            key = id(matrix)
            if key not in by_matrix:
                by_matrix[key] = np.log(matrix)
            by_index[index] = by_matrix[key]
    return by_index


def _mixture_log_likelihoods(compiled, tips, log_prior, log_transitions):
    """Prune one rate category for all characters together."""

    inside = tips.copy()
    log_scales = np.zeros(len(next(iter(tips.values()))))
    for index in compiled.postorder:
        children = compiled.children[index]
        if not children:
            continue
        if len(log_prior) <= _MAX_DIRECT_LOG_SUM_STATES:
            terms = ((log_transitions[child], inside.pop(child)) for child in children)
            inside[index], scale = mk_parent(terms, len(log_scales), len(log_prior))
            log_scales += scale
            continue
        likelihood = np.zeros((len(log_scales), len(log_prior)))
        for child in children:
            matrix = log_transitions[child]
            likelihood += _edge_logsumexp(matrix[None] + inside.pop(child)[:, None, :])
        scale = np.max(likelihood, axis=1)
        inside[index] = likelihood - np.where(np.isfinite(scale), scale, 0.0)[:, None]
        log_scales += scale
    return log_scales + logsumexp(log_prior + inside[0], axis=1)


def _mixture_posterior_batch(compiled, tips, log_prior, log_transitions):
    inside = tips.copy()
    child_terms = [None] * len(compiled.nodes)
    tip_shape = next(iter(tips.values())).shape
    for index in compiled.postorder:
        children = compiled.children[index]
        if not children:
            continue
        likelihood = np.zeros(tip_shape)
        for child in children:
            term = _edge_logsumexp(
                log_transitions[child][None] + inside[child][:, None, :]
            )
            child_terms[child] = term
            likelihood += term
        inside[index] = _normalize_mk_log_rows(likelihood, by_sum=False)

    outside = {0: log_prior[None]}
    for index, children in enumerate(compiled.children):
        if children:
            _mixture_outside_children(
                outside, index, children, child_terms, log_transitions
            )
        inside[index] = inside[index] + outside.pop(index)
    return inside


def _normalize_mk_log_rows(values, *, by_sum):
    scales = _edge_logsumexp(values) if by_sum else np.max(values, axis=1)
    return values - np.where(np.isfinite(scales), scales, 0.0)[:, None]


def _mixture_outside_children(outside, index, children, child_terms, log_transitions):
    prefix = [np.zeros_like(outside[index])]
    for child in children:
        prefix.append(prefix[-1] + child_terms[child])
    suffix = np.zeros_like(outside[index])
    for position in range(len(children) - 1, -1, -1):
        child = children[position]
        parent = outside[index] + (prefix[position] + suffix)
        next_outside = _edge_logsumexp(
            log_transitions[child].T[None] + parent[:, None, :]
        )
        outside[child] = _normalize_mk_log_rows(next_outside, by_sum=True)
        suffix = suffix + child_terms[child]


def _mixture_posteriors(compiled, tip_batches, log_prior, transitions, probabilities):
    nodes = compiled.nodes
    result = np.zeros((len(probabilities), len(nodes), len(log_prior)))
    for category, transition in enumerate(transitions):
        weights = probabilities[:, category]
        log_transitions = _mixture_log_transitions(compiled, transition)
        start = 0
        for tips in tip_batches:
            count = len(next(iter(tips.values())))
            batch_weights = weights[start : start + count]
            active = np.flatnonzero(batch_weights > 0.0)
            if len(active):
                selected = (
                    tips
                    if len(active) == count
                    else {index: values[active] for index, values in tips.items()}
                )
                log_posterior = _mixture_posterior_batch(
                    compiled, selected, log_prior, log_transitions
                )
                for index, values in log_posterior.items():
                    result[start + active, index] += batch_weights[
                        active, None
                    ] * np.exp(_normalize_mk_log_rows(values, by_sum=True))
            start += count
    return result


def _mixture_root_prior(mode, states, observed_by_character, likelihoods_by_character):
    equal = np.full(len(states), 1.0 / len(states))
    if mode in {"equal", "stationary"}:
        return equal
    if mode != "empirical":
        raise ValueError(f"Unsupported MK-MIXTURE root prior: {mode}.")
    counts = np.zeros(len(states), dtype=float)
    for character, likelihood_by_leaf in likelihoods_by_character.items():
        for leaf_name, value in observed_by_character[character].items():
            if value is None:
                continue
            likelihood = likelihood_by_leaf[leaf_name]
            counts += likelihood / likelihood.sum()
    return counts / counts.sum() if counts.sum() > 0.0 else equal


def compute_mk_mixture_marginals(
    tree,
    states,
    observed_by_character,
    likelihoods_by_character,
    *,
    base_model="ER",
    mixture="gamma",
    categories=4,
    rate=None,
    root_prior_mode="equal",
    rate_bounds=None,
    transition_graph=None,
    _compute_posterior=True,
):
    """Jointly fit several Mk characters with gamma or ordered free rates."""

    _require_multiple_discrete_states(states)
    if base_model not in {"ER", "SYM", "ARD", "F81", "GTR"}:
        raise ValueError("MK-MIXTURE base model must be ER, SYM, ARD, F81, or GTR.")
    if mixture not in {"gamma", "free"}:
        raise ValueError("MK-MIXTURE rate mixture must be gamma or free.")
    categories = _integer_option(categories, "--rate-categories")
    if not 2 <= categories <= 8:
        raise ValueError("--rate-categories must be between 2 and 8.")
    if len(likelihoods_by_character) < 2:
        raise ValueError("MK-MIXTURE requires at least two character columns.")
    if not any(
        _has_informative_mk_branch(tree, likelihood_by_leaf)
        for likelihood_by_leaf in likelihoods_by_character.values()
    ):
        raise ValueError(
            "MK-MIXTURE requires a positive-length branch ancestral to an "
            "informative tip observation."
        )
    rate_bounds = DEFAULT_RATE_BOUNDS if rate_bounds is None else rate_bounds
    labels = _rate_parameter_labels(base_model, states, transition_graph)
    if len(labels) > _MAX_FREE_TRANSITION_PARAMETERS:
        raise ValueError(
            f"MK-MIXTURE {base_model} would require more than "
            f"{_MAX_FREE_TRANSITION_PARAMETERS} free transition parameters; reduce "
            "the state space or constrain the transition graph."
        )
    kinds = _structured_parameter_kinds(base_model, states, transition_graph)
    if not labels:
        raise ValueError("MK-MIXTURE requires at least one base-rate parameter.")
    fixed_base = None
    if base_model == "ER" and rate is not None:
        fixed_rate = float(rate)
        if not math.isfinite(fixed_rate) or fixed_rate <= 0.0:
            raise ValueError(
                "'--rate' must be positive for MK-MIXTURE because a zero base "
                "rate makes the mixture distribution unidentifiable."
            )
        fixed_base = np.asarray([fixed_rate], dtype=float)
    fixed_matrix = (
        _build_rate_matrix(base_model, states, fixed_base, transition_graph)
        if fixed_base is not None
        else None
    )

    initial_rate = _initial_rate_value(tree, rate, rate_bounds)
    initial_base = _initial_model_parameters(
        base_model, states, initial_rate, transition_graph
    )
    initial: list[float] = []
    bounds: list[tuple[float | None, float | None]] = []
    if fixed_base is None:
        initial.extend(np.log(initial_base))
        bounds.extend(
            (
                math.log(
                    FREQUENCY_RATIO_BOUNDS[0]
                    if kind == "frequency_ratio"
                    else rate_bounds[0]
                ),
                math.log(
                    FREQUENCY_RATIO_BOUNDS[1]
                    if kind == "frequency_ratio"
                    else rate_bounds[1]
                ),
            )
            for kind in kinds
        )
    if mixture == "gamma":
        mixture_offset = len(initial)
        initial.append(0.0)
        bounds.append((math.log(0.05), math.log(50.0)))
    else:
        mixture_offset = len(initial)
        initial_gap = math.log(2.0 / float(categories - 1))
        initial.extend([initial_gap] * (categories - 1))
        bounds.extend([(-5.0, 2.0)] * (categories - 1))
        initial.extend([0.0] * (categories - 1))
        bounds.extend([(-8.0, 8.0)] * (categories - 1))

    def mixture_parameters(parameters):
        if mixture == "gamma":
            shape = math.exp(float(parameters[mixture_offset]))
            category_rates = _discrete_gamma_category_rates(shape, categories)
            weights = np.full(categories, 1.0 / categories, dtype=float)
            return category_rates, weights, shape
        gap_parameters = np.asarray(
            parameters[mixture_offset : mixture_offset + categories - 1],
            dtype=float,
        )
        weight_logits = np.concatenate(
            (
                np.asarray(
                    parameters[
                        mixture_offset + categories - 1 : mixture_offset
                        + 2 * (categories - 1)
                    ],
                    dtype=float,
                ),
                np.zeros(1),
            )
        )
        log_rates = np.concatenate((np.zeros(1), np.cumsum(np.exp(gap_parameters))))
        category_rates, weights = normalized_log_mixture(log_rates, weight_logits)
        return category_rates, weights, None

    def unpack(parameters):
        base = (
            fixed_base
            if fixed_base is not None
            else np.exp(np.asarray(parameters[: len(labels)], dtype=float))
        )
        matrix = (
            fixed_matrix
            if fixed_matrix is not None
            else _build_rate_matrix(base_model, states, base, transition_graph)
        )
        category_rates, weights, shape = mixture_parameters(parameters)
        return base, matrix, category_rates, weights, shape

    compiled = CompiledTree.from_tree(tree)
    prepared_branches = _mk_branch_lengths(tree)
    log_tip_batches = [
        _mixture_log_tip_likelihoods(compiled, batch)
        for batch in _mixture_character_batches(likelihoods_by_character, len(states))
    ]
    fixed_prior = _mixture_root_prior(
        root_prior_mode, states, observed_by_character, likelihoods_by_character
    )
    if root_prior_mode == "stationary" and fixed_matrix is not None:
        fixed_prior = stationary_distribution(fixed_matrix)

    def prior_for(matrix):
        return (
            stationary_distribution(matrix)
            if root_prior_mode == "stationary" and fixed_matrix is None
            else fixed_prior
        )

    def character_scores(matrix, category_rates, weights, root_prior, *, retain=False):
        log_prior = _log_probabilities(root_prior)
        transitions = []
        columns = []
        for rate, weight in zip(category_rates, weights, strict=True):
            transition = _mixture_category_transitions(
                tree, matrix, rate, prepared_branches
            )
            if retain:
                transitions.append(transition)
            log_transitions = _mixture_log_transitions(compiled, transition)
            columns.append(
                math.log(weight)
                + np.concatenate(
                    [
                        _mixture_log_likelihoods(
                            compiled, tips, log_prior, log_transitions
                        )
                        for tips in log_tip_batches
                    ]
                )
            )
        scores = np.column_stack(columns)
        return sum(map(float, logsumexp(scores, axis=1))), scores, transitions

    def objective(parameters):
        try:
            _, matrix, category_rates, weights, _ = unpack(parameters)
            likelihood, _, _ = character_scores(
                matrix, category_rates, weights, prior_for(matrix)
            )
        except (ValueError, ArithmeticError, OverflowError):
            return 1e100
        return -likelihood if math.isfinite(likelihood) else 1e100

    optimized = deterministic_multistart(
        objective, initial, bounds, maxiter=1500, minimizer=_minimize_mk
    )
    base, matrix, category_rates, weights, shape = unpack(optimized.x)
    root_prior = prior_for(matrix)
    log_likelihood, scores, transition_matrices_by_category = character_scores(
        matrix, category_rates, weights, root_prior, retain=_compute_posterior
    )
    if not math.isfinite(log_likelihood):
        raise ValueError(
            "The observed characters have zero likelihood under MK-MIXTURE."
        )
    category_probabilities = np.exp(scores - logsumexp(scores, axis=1)[:, None])
    category_posterior_by_character = dict(
        zip(likelihoods_by_character, category_probabilities, strict=True)
    )
    posterior_by_character = (
        _batched_mixture_marginals(
            tree,
            compiled,
            likelihoods_by_character,
            log_tip_batches,
            root_prior,
            transition_matrices_by_category,
            category_probabilities,
        )
        if _compute_posterior
        else {}
    )

    tolerance = 1e-5
    statuses = []
    base_boundary = {}
    if fixed_base is None:
        base_bounds = [
            FREQUENCY_RATIO_BOUNDS if kind == "frequency_ratio" else rate_bounds
            for kind in kinds
        ]
        base_boundary = _parameter_boundary_summary(base, kinds, base_bounds)
        base_status = str(base_boundary.pop("fit_status"))
        if base_status != "ok":
            statuses.extend(base_status.split("+"))
    if mixture == "gamma" and shape is not None:
        if shape <= 0.05 * (1.0 + tolerance):
            statuses.append("gamma_shape_lower_boundary")
        elif shape >= 50.0 * (1.0 - tolerance):
            statuses.append("gamma_shape_upper_boundary")
    elif mixture == "free":
        gap_values = np.asarray(
            optimized.x[mixture_offset : mixture_offset + categories - 1]
        )
        weight_values = np.asarray(
            optimized.x[
                mixture_offset + categories - 1 : mixture_offset + 2 * (categories - 1)
            ]
        )
        if np.any(gap_values <= -5.0 + 7.0 * tolerance) or np.any(
            gap_values >= 2.0 - 7.0 * tolerance
        ):
            statuses.append("free_rate_gap_boundary")
        if np.any(weight_values <= -8.0 + 16.0 * tolerance) or np.any(
            weight_values >= 8.0 - 16.0 * tolerance
        ):
            statuses.append("mixture_weight_boundary")
    fit = {
        "model": "MK-MIXTURE",
        "mixture_model": base_model,
        "rate_mixture": mixture,
        "rate_categories": categories,
        "rates": base,
        "rate_matrix": matrix,
        "rate_estimated": True,
        "base_rate_estimated": fixed_base is None,
        "rate_bounds": rate_bounds,
        "mixture_category_rates": category_rates,
        "mixture_weights": weights,
        "gamma_shape": shape,
        "log_likelihood": log_likelihood,
        "sample_size": sum(
            _informative_tip_likelihood_count(likelihood_by_leaf)
            for likelihood_by_leaf in likelihoods_by_character.values()
        ),
        "root_prior": root_prior,
        "posterior_by_character": posterior_by_character,
        "category_posterior_by_character": category_posterior_by_character,
        "optimizer_success": optimized.success,
        "optimizer_message": optimized.message,
        "optimizer_starts": optimized.starts,
        "optimizer_converged_starts": optimized.converged_starts,
        "optimizer_failed_starts": optimized.failed_starts,
        "fit_status": "+".join(statuses) if statuses else "ok",
    }
    fit.update(base_boundary)
    return posterior_by_character, fit


def _batched_mixture_marginals(
    tree, compiled, likelihoods, tips, prior, transitions, probabilities
):
    marginals = _mixture_posteriors(
        compiled, tips, _log_probabilities(prior), transitions, probabilities
    )
    order = tuple((node, compiled.index_by_node[node]) for node in tree.traverse())
    return {
        character: {node: values[index] for node, index in order}
        for character, values in zip(likelihoods, marginals, strict=True)
    }


def compute_hrm_marginals(
    tree,
    states,
    observed_state_by_leaf,
    likelihood_by_leaf,
    *,
    hidden_categories=2,
    rate=None,
    root_prior_mode="equal",
    rate_bounds=None,
    transition_graph=None,
    _compute_posterior=True,
):
    """Fit a fully parameterized hidden-rates CTMC and marginalize classes."""

    from nwkit.hidden_rate_asr import (
        aggregate_probabilities,
        expand_tip_likelihoods,
        expanded_state_labels,
        expanded_transition_graph,
        state_projection,
    )

    _require_multiple_discrete_states(states)
    hidden_categories = _integer_option(hidden_categories, "--hidden-categories")
    if hidden_categories < 2:
        raise ValueError("--hidden-categories must be at least 2 for HRM.")
    observed_graph = (
        np.ones((len(states), len(states)), dtype=bool)
        if transition_graph is None
        else np.array(transition_graph, dtype=bool, copy=True)
    )
    np.fill_diagonal(observed_graph, False)
    num_parameters = hidden_categories * int(np.sum(observed_graph)) + len(
        states
    ) * hidden_categories * (hidden_categories - 1)
    if num_parameters > _MAX_FREE_TRANSITION_PARAMETERS:
        raise ValueError(
            "HRM would require more than "
            f"{_MAX_FREE_TRANSITION_PARAMETERS} free transition rates; reduce the "
            "observed state space or --hidden-categories."
        )
    expanded_size = len(states) * hidden_categories
    if expanded_size > _MAX_HIDDEN_EXPANDED_STATES:
        raise ValueError(
            "HRM would require more than "
            f"{_MAX_HIDDEN_EXPANDED_STATES} expanded states; reduce the observed "
            "state space or --hidden-categories."
        )
    expanded_states = expanded_state_labels(states, hidden_categories)
    expanded_graph = expanded_transition_graph(observed_graph, hidden_categories)
    expanded_likelihoods = expand_tip_likelihoods(likelihood_by_leaf, hidden_categories)
    expanded_posterior, fit = compute_mk_marginals(
        tree,
        expanded_states,
        observed_state_by_leaf,
        expanded_likelihoods,
        model="ARD",
        rate=rate,
        root_prior_mode=root_prior_mode,
        rate_bounds=rate_bounds,
        transition_graph=expanded_graph,
        _compute_posterior=_compute_posterior,
    )
    projection = state_projection(len(states), hidden_categories)
    posterior = {
        node: aggregate_probabilities(probabilities, len(states), hidden_categories)
        for node, probabilities in expanded_posterior.items()
    }
    expanded_root_prior = fit["root_prior"]
    fit.update(
        {
            "model": "HRM",
            "hidden_categories": hidden_categories,
            "expanded_states": expanded_states,
            "state_projection": projection,
            "expanded_root_prior": expanded_root_prior,
            "root_prior": aggregate_probabilities(
                expanded_root_prior, len(states), hidden_categories
            ),
            "expanded_posterior_by_node": expanded_posterior,
            # Sampling must retain the hidden-class posterior.
            "posterior_by_node": expanded_posterior,
            "observed_transition_graph": observed_graph,
        }
    )
    return posterior, fit


def _covarion_parameter_setup(rate_bounds, initial_rate, fixed_rate):
    lower, upper = (float(value) for value in rate_bounds)
    if (
        not math.isfinite(lower)
        or not math.isfinite(upper)
        or lower <= 0.0
        or lower >= upper
    ):
        raise ValueError("COVARION rate bounds must be positive and increasing.")
    if fixed_rate is not None and not lower < fixed_rate < upper:
        raise ValueError(
            "A fixed COVARION --rate must lie strictly inside --rate-bounds so "
            "hidden-class rate spread remains identifiable."
        )
    log_bounds = math.log(lower), math.log(upper)
    if not log_bounds[0] < log_bounds[1]:
        raise ValueError(
            "COVARION rate bounds must be distinguishable on the fitted log scale."
        )
    center = math.log(fixed_rate if fixed_rate is not None else initial_rate)
    spread_limit = min(
        _MAX_COVARION_LOG_SPREAD,
        center - log_bounds[0],
        log_bounds[1] - center,
    )
    if spread_limit <= 0.0:
        center = (log_bounds[0] + log_bounds[1]) / 2.0
        spread_limit = min(
            _MAX_COVARION_LOG_SPREAD,
            center - log_bounds[0],
            log_bounds[1] - center,
        )
    spread_fraction = min(0.9, math.log(2.0) / spread_limit)
    names = []
    initial = []
    bounds = []
    if fixed_rate is None:
        names.append("log_base_rate")
        initial.append(center)
        bounds.append(log_bounds)
    names.extend(("spread_fraction", "log_switching_rate"))
    initial.extend((spread_fraction, math.log(initial_rate)))
    bounds.extend(((0.0, 1.0), log_bounds))
    return names, initial, bounds, log_bounds


def _unpack_covarion_parameters(parameters, names, fixed_rate, log_bounds):
    supplied = dict(zip(names, parameters, strict=True))
    base_log = (
        math.log(fixed_rate)
        if fixed_rate is not None
        else float(supplied["log_base_rate"])
    )
    spread_limit = max(
        0.0,
        min(
            _MAX_COVARION_LOG_SPREAD,
            base_log - log_bounds[0],
            log_bounds[1] - base_log,
        ),
    )
    spread_fraction = float(supplied["spread_fraction"])
    return (
        math.exp(base_log),
        spread_fraction * spread_limit,
        math.exp(float(supplied["log_switching_rate"])),
        spread_fraction,
    )


def compute_covarion_marginals(
    tree,
    states,
    observed_state_by_leaf,
    likelihood_by_leaf,
    *,
    hidden_categories=2,
    rate=None,
    root_prior_mode="equal",
    rate_bounds=None,
    transition_graph=None,
    _compute_posterior=True,
):
    """Fit a parsimonious ordered hidden-rate covarion CTMC."""

    from nwkit.hidden_rate_asr import (
        aggregate_probabilities,
        covarion_rate_matrix,
        expand_tip_likelihoods,
        expanded_state_labels,
        state_projection,
    )

    _require_multiple_discrete_states(states)
    hidden_categories = _integer_option(hidden_categories, "--hidden-categories")
    if hidden_categories < 2:
        raise ValueError("--hidden-categories must be at least 2 for COVARION.")
    expanded_size = len(states) * hidden_categories
    if expanded_size > _MAX_HIDDEN_EXPANDED_STATES:
        raise ValueError(
            "COVARION would require more than "
            f"{_MAX_HIDDEN_EXPANDED_STATES} expanded states; reduce the observed "
            "state space or --hidden-categories."
        )
    observed_graph = (
        np.ones((len(states), len(states)), dtype=bool)
        if transition_graph is None
        else np.array(transition_graph, dtype=bool, copy=True)
    )
    np.fill_diagonal(observed_graph, False)
    if not np.any(observed_graph):
        raise ValueError("COVARION requires at least one observed-state transition.")
    if not _has_informative_mk_branch(tree, likelihood_by_leaf):
        raise ValueError(
            "COVARION requires a positive-length branch ancestral to an "
            "informative tip observation."
        )
    rate_bounds = DEFAULT_RATE_BOUNDS if rate_bounds is None else rate_bounds
    initial_rate = _initial_rate_value(tree, rate, rate_bounds)
    fixed_rate = None
    if rate is not None:
        try:
            fixed_rate = float(rate)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError("'--rate' must be a non-negative finite number.") from exc
        if not math.isfinite(fixed_rate) or fixed_rate <= 0.0:
            raise ValueError(
                "'--rate' must be positive for COVARION because a zero base "
                "rate makes hidden-rate spread unidentifiable."
            )

    expanded_states = expanded_state_labels(states, hidden_categories)
    expanded_likelihoods = expand_tip_likelihoods(likelihood_by_leaf, hidden_categories)
    root_prior, root_prior_factory = _root_prior_configuration(
        root_prior_mode,
        expanded_states,
        observed_state_by_leaf,
        expanded_likelihoods,
    )
    names, initial, bounds, log_bounds = _covarion_parameter_setup(
        rate_bounds, initial_rate, fixed_rate
    )

    def unpack(parameters):
        return _unpack_covarion_parameters(parameters, names, fixed_rate, log_bounds)

    def matrix_for(parameters):
        return covarion_rate_matrix(
            observed_graph,
            hidden_categories,
            *unpack(parameters)[:3],
            effective_rate_bounds=rate_bounds,
        )

    scorer = _mk_scorer(tree, expanded_likelihoods, len(root_prior))

    def objective(parameters):
        try:
            matrix, _ = matrix_for(parameters)
            prior = (
                root_prior if root_prior_factory is None else root_prior_factory(matrix)
            )
            likelihood = scorer(prior, matrix)
        except (ValueError, ArithmeticError, OverflowError):
            return 1e100
        return -likelihood if math.isfinite(likelihood) else 1e100

    optimized = deterministic_multistart(
        objective, initial, bounds, maxiter=1200, minimizer=_minimize_mk
    )
    matrix, multipliers = matrix_for(optimized.x)
    base_rate, spread, switching_rate, spread_fraction = unpack(optimized.x)
    effective_rates = base_rate * multipliers
    expanded_posterior, fit = compute_mk_marginals(
        tree,
        expanded_states,
        observed_state_by_leaf,
        expanded_likelihoods,
        model="CUSTOM",
        root_prior_mode=root_prior_mode,
        fixed_rate_matrix=matrix,
        _compute_posterior=_compute_posterior,
    )
    posterior = {
        node: aggregate_probabilities(probabilities, len(states), hidden_categories)
        for node, probabilities in expanded_posterior.items()
    }
    tolerance = 1e-5
    statuses = []
    if spread <= tolerance:
        statuses.append("hidden_rate_homogeneous_boundary")
    elif spread_fraction >= 1.0 - tolerance:
        statuses.append("hidden_rate_spread_upper_boundary")
    if fixed_rate is None:
        if base_rate <= rate_bounds[0] * (1.0 + tolerance):
            statuses.append("base_rate_lower_boundary")
        elif base_rate >= rate_bounds[1] * (1.0 - tolerance):
            statuses.append("base_rate_upper_boundary")
    if switching_rate <= rate_bounds[0] * (1.0 + tolerance):
        statuses.append("switching_rate_lower_boundary")
    elif switching_rate >= rate_bounds[1] * (1.0 - tolerance):
        statuses.append("switching_rate_upper_boundary")
    if effective_rates[0] <= rate_bounds[0] * (1.0 + tolerance):
        statuses.append("effective_rate_lower_boundary")
    if effective_rates[-1] >= rate_bounds[1] * (1.0 - tolerance):
        statuses.append("effective_rate_upper_boundary")
    projection = state_projection(len(states), hidden_categories)
    expanded_root_prior = fit["root_prior"]
    fit.update(
        {
            "model": "COVARION",
            "rates": np.asarray([base_rate, spread, switching_rate]),
            "rate_estimated": True,
            "rate_bounds": rate_bounds,
            "base_rate": base_rate,
            "base_rate_estimated": fixed_rate is None,
            "log_rate_spread": spread,
            "hidden_rate_multipliers": multipliers,
            "hidden_rate_effective_rates": effective_rates,
            "switching_rate": switching_rate,
            "hidden_categories": hidden_categories,
            "expanded_states": expanded_states,
            "state_projection": projection,
            "expanded_root_prior": expanded_root_prior,
            "root_prior": aggregate_probabilities(
                expanded_root_prior, len(states), hidden_categories
            ),
            "expanded_posterior_by_node": expanded_posterior,
            "posterior_by_node": expanded_posterior,
            "observed_transition_graph": observed_graph,
            "optimizer_success": optimized.success,
            "optimizer_message": optimized.message,
            "optimizer_starts": optimized.starts,
            "optimizer_converged_starts": optimized.converged_starts,
            "optimizer_failed_starts": optimized.failed_starts,
            "fit_status": "+".join(statuses) if statuses else "ok",
        }
    )
    return posterior, fit


def _is_missing_tip(node, observed_state_by_leaf):
    return node.is_leaf and _is_missing_observation(
        observed_state_by_leaf.get(node.name)
    )


def _is_missing_observation(value):
    if value is None:
        return True
    if bool(getattr(value, "is_partial_missing", False)):
        return True
    return isinstance(value, (tuple, list)) and any(item is None for item in value)


def _should_output_node(node, observed_state_by_leaf, targets):
    if "all" in targets:
        return True
    if (not node.is_leaf) and ("intnode" in targets):
        return True
    if node.is_leaf and ("leaf" in targets):
        return True
    if _is_missing_tip(node, observed_state_by_leaf) and ("missing-leaf" in targets):
        return True
    return False


def _discrete_output_node_columns(nodes, observed_state_by_leaf, node_to_branch_id):
    observed = [
        observed_state_by_leaf.get(node.name) if node.is_leaf else None
        for node in nodes
    ]
    return {
        "branch_id": [node_to_branch_id[node] for node in nodes],
        "parent": [
            -1 if node.is_root else node_to_branch_id[node.up] for node in nodes
        ],
        "node_class": [get_node_class(node) for node in nodes],
        "name": ["" if node.name in (None, "") else str(node.name) for node in nodes],
        "observed_state": ["" if value is None else value for value in observed],
        "is_imputed": [
            node.is_leaf and _is_missing_observation(value)
            for node, value in zip(nodes, observed, strict=True)
        ],
    }


def _build_output_table(
    tree, states, observed_state_by_leaf, posterior_by_node, targets, output_mode
):
    node_to_branch_id = assign_branch_ids(tree)
    nodes = [
        node
        for node in tree.traverse()
        if _should_output_node(node, observed_state_by_leaf, targets)
    ]
    columns = _discrete_output_node_columns(
        nodes, observed_state_by_leaf, node_to_branch_id
    )
    probabilities = np.empty((len(nodes), len(states)), dtype=float)
    for index, node in enumerate(nodes):
        probabilities[index] = posterior_by_node[node]
    selected = np.argmax(probabilities, axis=1)
    labels = [states[index] for index in selected]
    maximum = probabilities[np.arange(len(nodes)), selected]
    if output_mode == "probabilities":
        columns.update(map_state=labels, map_probability=maximum)
        columns.update(
            (f"p_{_safe_column_state(state)}", probabilities[:, index])
            for index, state in enumerate(states)
        )
    elif output_mode == "map":
        columns.update(state=labels, probability=maximum)
    else:
        raise ValueError("Unsupported '--output': {}".format(output_mode))
    return pd.DataFrame(columns)


def _safe_column_state(state):
    state_text = str(state)
    escape_prefix = "state_"
    is_legacy_safe = bool(state_text) and all(
        char.isalnum() or char == "_" for char in state_text
    )
    if is_legacy_safe and not state_text.startswith(escape_prefix):
        return state_text
    return "{}{}".format(escape_prefix, state_text.encode("utf-8").hex())


def _model_rate_bounds_text(fit):
    if fit["model"] == "CUSTOM":
        return ""
    return "{},{}".format(fit["rate_bounds"][0], fit["rate_bounds"][1])


def _threshold_model_row(states, root_prior_mode, fit):
    from nwkit.mcmc_diagnostics import DIAGNOSTIC_VERSION

    threshold_fit = fit["threshold_fit"]
    return {
        "trait_type": "discrete",
        "trait_type_requested": fit.get("trait_type_requested", "discrete"),
        "model": "THRESHOLD",
        "num_states": len(states),
        "states": ",".join(states),
        "root_prior": root_prior_mode,
        "liability_process": "standardized_brownian",
        "liability_root_mean": 0.0,
        "liability_root_variance": 1.0,
        "liability_sigma2": 1.0,
        "thresholds": ",".join(str(value) for value in threshold_fit.thresholds),
        "thresholds_estimated": threshold_fit.thresholds_estimated,
        "estimation_method": "data_augmentation_mcmc",
        "likelihood_kind": "posterior_sampling_no_marginal_likelihood",
        "mcmc_samples_per_chain": threshold_fit.num_samples,
        "mcmc_burnin": threshold_fit.burnin,
        "mcmc_thin": threshold_fit.thin,
        "mcmc_chains": threshold_fit.chains,
        "mcmc_seed": "" if threshold_fit.seed is None else threshold_fit.seed,
        "mcmc_rhat_max": threshold_fit.rhat_max,
        "mcmc_ess_min": threshold_fit.ess_min,
        "mcmc_diagnostic_version": DIAGNOSTIC_VERSION,
        "mcmc_ess_bulk_min": threshold_fit.ess_bulk_min,
        "mcmc_ess_tail_min": threshold_fit.ess_tail_min,
        "mcmc_probability_mcse_max": threshold_fit.probability_mcse_max,
        "mcmc_monitored_variables": int(
            (threshold_fit.diagnostics.status != "structural_constant").sum()
        ),
        "mcmc_unavailable_variables": int(
            (
                (threshold_fit.diagnostics.status != "structural_constant")
                & threshold_fit.diagnostics.status.str.contains(
                    "unavailable|constant_trace|insufficient_draws|unresolved_rare_category|nonfinite_trace"
                )
            ).sum()
        ),
        "mcmc_problem_variables": ";".join(
            f"{row.branch_id}:{row.variable}:{row.state_or_threshold}"
            for row in threshold_fit.diagnostics.itertuples()
            if row.status not in ("ok", "structural_constant")
        ),
        "fit_status": threshold_fit.fit_status,
    }


def _base_discrete_model_row(states, root_prior_mode, fit):
    frequency_model = (
        fit["model"] == "GTR"
        or (fit["model"] == "MK-REGIME" and fit.get("regime_model") == "GTR")
        or (fit["model"] == "MK-MIXTURE" and fit.get("mixture_model") == "GTR")
    )
    return {
        "trait_type": "discrete",
        "trait_type_requested": fit.get("trait_type_requested", "discrete"),
        "model": fit["model"],
        "num_states": len(states),
        "states": ",".join(states),
        "root_prior": root_prior_mode,
        "root_prior_values": ",".join(str(float(value)) for value in fit["root_prior"]),
        "rate_estimated": bool(fit["rate_estimated"]),
        "log_likelihood": float(fit["log_likelihood"]),
        "likelihood_kind": fit.get("likelihood_kind", "discrete_ml"),
        "rate_bounds": _model_rate_bounds_text(fit),
        "transition_graph": fit.get("transition_graph", "complete"),
        "regime_model": fit.get("regime_model", ""),
        "regimes": ",".join(fit.get("regimes", ())),
        "root_regime": fit.get("root_regime", ""),
        "regime_map": fit.get("regime_map_source", ""),
        "hidden_categories": fit.get("hidden_categories", ""),
        "q_source": fit.get("rate_matrix_source", "estimated"),
        "fit_status": fit.get("fit_status", ""),
        "optimizer_success": fit.get("optimizer_success", ""),
        "optimizer_message": fit.get("optimizer_message", ""),
        "optimizer_starts": fit.get("optimizer_starts", ""),
        "optimizer_converged_starts": fit.get("optimizer_converged_starts", ""),
        "optimizer_failed_starts": fit.get("optimizer_failed_starts", ""),
        "num_rates_at_lower_bound": fit.get("num_rates_at_lower_bound", 0),
        "num_rates_at_upper_bound": fit.get("num_rates_at_upper_bound", 0),
        "frequency_ratio_bounds": f"{FREQUENCY_RATIO_BOUNDS[0]},{FREQUENCY_RATIO_BOUNDS[1]}"
        if frequency_model
        else "",
        "num_frequencies_at_lower_bound": fit.get("num_frequencies_at_lower_bound", 0),
        "num_frequencies_at_upper_bound": fit.get("num_frequencies_at_upper_bound", 0),
    }


def _add_matrix_rates(row, matrix, state_ids, prefix=""):
    for from_index, from_state_id in enumerate(state_ids):
        for to_index, to_state_id in enumerate(state_ids):
            if from_index != to_index:
                row[f"rate_{prefix}{from_state_id}_to_{to_state_id}"] = float(
                    matrix[from_index, to_index]
                )


def _add_mixture_metadata(row, fit):
    row["mixture_model"] = fit["mixture_model"]
    row["rate_mixture"] = fit["rate_mixture"]
    row["rate_categories"] = fit["rate_categories"]
    row["mixture_category_rates"] = ",".join(
        str(float(value)) for value in fit["mixture_category_rates"]
    )
    row["mixture_weights"] = ",".join(
        str(float(value)) for value in fit["mixture_weights"]
    )
    row["gamma_shape"] = "" if fit["gamma_shape"] is None else fit["gamma_shape"]
    row["base_rate_estimated"] = fit["base_rate_estimated"]


def _add_regime_matrix_metadata(row, fit, state_ids):
    for regime, matrix in fit["rate_matrices_by_regime"].items():
        regime_id = _safe_column_state(regime)
        if fit.get("regime_model") in {"F81", "GTR"}:
            equilibrium = stationary_distribution(matrix)
            for state_id, probability in zip(state_ids, equilibrium, strict=True):
                row[f"equilibrium_{regime_id}_{state_id}"] = float(probability)
        _add_matrix_rates(row, matrix, state_ids, prefix=f"{regime_id}_")


def _add_hidden_model_metadata(row, fit):
    expanded_ids = [_safe_column_state(state) for state in fit["expanded_states"]]
    row["num_expanded_states"] = len(fit["expanded_states"])
    row["expanded_states"] = ",".join(fit["expanded_states"])
    if fit["model"] == "COVARION":
        row["base_rate"] = fit["base_rate"]
        row["base_rate_estimated"] = fit["base_rate_estimated"]
        row["hidden_rate_multipliers"] = ",".join(
            str(float(value)) for value in fit["hidden_rate_multipliers"]
        )
        row["hidden_rate_effective_rates"] = ",".join(
            str(float(value)) for value in fit["hidden_rate_effective_rates"]
        )
        row["switching_rate"] = fit["switching_rate"]
    _add_matrix_rates(row, fit["rate_matrix"], expanded_ids)


def _augment_discrete_model_row(row, fit, state_ids):
    if fit["model"] == "ER" and len(fit["rates"]) == 1:
        row["rate"] = float(fit["rates"][0])
    if fit["model"] in {"F81", "GTR"} or (
        fit["model"] == "MK-MIXTURE" and fit.get("mixture_model") in {"F81", "GTR"}
    ):
        equilibrium = stationary_distribution(fit["rate_matrix"])
        for state_id, probability in zip(state_ids, equilibrium, strict=True):
            row[f"equilibrium_{state_id}"] = float(probability)
    if fit["model"] == "MK-MIXTURE":
        _add_mixture_metadata(row, fit)
    if fit.get("rate_class_names") is not None:
        class_names = tuple(fit["rate_class_names"])
        row["rate_design"] = fit.get("rate_design_source", "")
        row["rate_classes"] = ",".join(class_names)
        for class_name, rate in zip(class_names, fit["rates"], strict=True):
            row[f"rate_class_{_safe_column_state(class_name)}"] = float(rate)
    if fit.get("pagel_trait_columns") is not None:
        row["pagel_trait_columns"] = ",".join(fit["pagel_trait_columns"])
        row["pagel_trait1_states"] = ",".join(fit["pagel_trait_states"][0])
        row["pagel_trait2_states"] = ",".join(fit["pagel_trait_states"][1])
        row["pagel_joint_states"] = fit["pagel_joint_states_json"]
    if fit["model"] == "MK-REGIME":
        _add_regime_matrix_metadata(row, fit, state_ids)
    if fit["model"] in {"HRM", "COVARION"}:
        _add_hidden_model_metadata(row, fit)
    elif fit["model"] != "MK-REGIME":
        _add_matrix_rates(row, fit["rate_matrix"], state_ids)


def _build_model_table(states, root_prior_mode, fit):
    if fit["model"] == "THRESHOLD":
        return pd.DataFrame([_threshold_model_row(states, root_prior_mode, fit)])
    state_ids = [_safe_column_state(state) for state in states]
    row = _base_discrete_model_row(states, root_prior_mode, fit)
    _augment_discrete_model_row(row, fit, state_ids)
    return pd.DataFrame([row])


def _write_table(table, outfile):
    if isinstance(outfile, EnsembleTable):
        write_table_output(table, outfile, compression_path=outfile.requested)
    elif outfile == "-":
        print(table.to_csv(sep="\t", index=False), end="")
    else:
        table.to_csv(outfile, sep="\t", index=False)


def _write_model_table(states, root_prior_mode, fit, outfile):
    if outfile in ["", None]:
        return
    table = _build_model_table(states, root_prior_mode, fit)
    _write_table(table, outfile)


def _annotate_tree(tree, states, posterior_by_node, observed_state_by_leaf):
    state_ids = [_safe_column_state(state) for state in states]
    for node in tree.traverse():
        posterior = posterior_by_node[node]
        map_index = int(np.argmax(posterior))
        node.add_props(
            asr_state=states[map_index],
            asr_probability=float(posterior[map_index]),
        )
        if node.is_leaf:
            observed_state = observed_state_by_leaf.get(node.name)
            node.add_props(
                asr_observed_state="" if observed_state is None else observed_state
            )
        for state_id, probability in zip(state_ids, posterior, strict=True):
            node.add_props(**{"asr_p_{}".format(state_id): float(probability)})


def _write_annotated_tree(
    tree, states, posterior_by_node, observed_state_by_leaf, args
):
    tree_out = getattr(args, "tree_out", None)
    if tree_out in ["", None]:
        return
    _annotate_tree(tree, states, posterior_by_node, observed_state_by_leaf)
    tree_annotation = getattr(args, "tree_annotation", "map")
    if tree_annotation == "state":
        props = ["asr_state"]
    elif tree_annotation == "probability":
        props = ["asr_probability"]
    elif tree_annotation == "map":
        props = ["asr_state", "asr_probability"]
    elif tree_annotation == "all":
        props = ["asr_state", "asr_probability"]
        props += ["asr_observed_state"] + [
            "asr_p_{}".format(_safe_column_state(state)) for state in states
        ]
    else:
        raise ValueError("Unsupported '--tree-annotation': {}".format(tree_annotation))
    output_args = copy(args)
    output_args.outfile = tree_out
    write_tree(
        tree,
        output_args,
        format=getattr(args, "tree_outformat", "auto"),
        quiet=True,
        props=props,
    )


def _normalize_probability_vector(weights):
    weights = np.asarray(weights, dtype=float)
    weights = np.maximum(weights, 0.0)
    total = float(weights.sum())
    if total <= 0.0:
        return np.full(len(weights), 1.0 / float(len(weights)), dtype=float)
    return weights / total


def _uniformization_parameters(rate_matrix, branch_length):
    branch_length = float(branch_length)
    num_states = rate_matrix.shape[0]
    if branch_length == 0.0 or not np.any(rate_matrix):
        return 0.0, 0.0, 0
    omega = float(np.max(-np.diag(rate_matrix)))
    if omega <= 0.0:
        return 0.0, 0.0, 0
    lam = omega * branch_length
    if not 0.0 <= lam < math.inf:
        raise ValueError(
            "Stochastic mapping requires a finite non-negative rate × time."
        )
    poisson_limit = float(poisson.ppf(1.0 - 10**-12, lam))
    if not math.isfinite(poisson_limit):
        raise ValueError(
            "Stochastic mapping requires too many uniformization terms for "
            "floating-point indexing."
        )
    max_n = int(max(10, num_states - 1, poisson_limit))
    if max_n <= _MAX_UNIFORMIZATION_TERMS and lam > 0:
        # An unconditional Poisson tail is not a conditional bridge error bound:
        # rare endpoints can put substantial conditional mass beyond that cutoff.
        # Bound the omitted mass relative to every representable endpoint in P(t).
        transition = _transition_matrix(rate_matrix, branch_length)
        minimum = float(np.min(transition[transition > 0]))
        log_target = math.log(minimum) + math.log(1e-12)
        while _poisson_log_tail_bound(lam, max_n) > log_target:
            max_n += max(8, max_n // 10)
            if max_n > _MAX_UNIFORMIZATION_TERMS:
                break
    if max_n > _MAX_UNIFORMIZATION_TERMS:
        raise ValueError(
            "Stochastic mapping would require more than "
            f"{_MAX_UNIFORMIZATION_TERMS:,} potential events on one branch; "
            "reduce the rate/time scale or fitted rate bounds."
        )
    return omega, lam, max_n


def _poisson_log_tail_bound(lam, max_n):
    # Chernoff bound for Pr[N >= max_n + 1], evaluated without tail underflow.
    first_omitted = max_n + 1
    if first_omitted <= lam:
        return 0.0
    return -lam + first_omitted * (1.0 + math.log(lam) - math.log(first_omitted))


def _build_uniformization_context(rate_matrix, branch_length, *, _parameters=None):
    num_states = rate_matrix.shape[0]
    omega, lam, max_n = (
        _uniformization_parameters(rate_matrix, branch_length)
        if _parameters is None
        else _parameters
    )
    if max_n == 0:
        return {"no_events": True}
    backward_bytes = (max_n + 1) * num_states * np.dtype(float).itemsize
    if backward_bytes > _MAX_BACKWARD_BYTES:
        raise ValueError(
            "Stochastic mapping would require more than 256 MiB for one "
            "endpoint-specific bridge history; reduce the state space or "
            "rate/time scale."
        )
    r_matrix = np.eye(num_states, dtype=float) + (rate_matrix / omega)
    r_matrix = np.maximum(r_matrix, 0.0)
    r_matrix = r_matrix / r_matrix.sum(axis=1, keepdims=True)
    event_counts = np.arange(max_n + 1, dtype=np.int64)
    log_poisson = _uniformization_log_event_weights(
        event_counts, omega, branch_length, lam
    )
    full_cache_bytes = 2 * (max_n + 1) * num_states * num_states * 8
    cache_small_context = full_cache_bytes <= _MAX_CACHED_BACKWARD_BYTES
    return {
        "no_events": False,
        "max_n": max_n,
        "r_matrix": r_matrix,
        "rate_matrix": rate_matrix,
        "omega": omega,
        "event_counts": event_counts,
        "log_poisson": log_poisson,
        "backward_by_end": {} if cache_small_context else None,
        "bridge_probability_cache": {} if cache_small_context else None,
    }


def _uniformization_log_event_weights(counts, omega, branch_length, intensity):
    if intensity >= np.finfo(float).tiny:
        return poisson.logpmf(counts, intensity)
    log_intensity = math.log(omega) + math.log(branch_length)
    return counts * log_intensity - gammaln(counts + 1.0) - intensity


def _uniformization_log_jump_matrix(rate_matrix, omega, jump_matrix):
    log_jump = _log_probabilities(jump_matrix)
    tiny = (rate_matrix > 0.0) & (jump_matrix < np.finfo(float).tiny)
    log_jump[tiny] = np.log(rate_matrix[tiny]) - math.log(omega)
    return log_jump


def _build_uniformization_contexts(rate_matrix, branch_lengths, *, _parameters=None):
    contexts = dict()
    for branch_length in sorted(set(float(length) for length in branch_lengths)):
        contexts[branch_length] = _build_uniformization_context(
            rate_matrix,
            branch_length,
            _parameters=None
            if _parameters is None
            else _parameters[(id(rate_matrix), branch_length)],
        )
    return contexts


def _sample_bridge_event_count(
    start_state,
    end_state,
    branch_length,
    rate_matrix,
    rng,
    uniformization_contexts=None,
):
    branch_length = float(branch_length)
    if uniformization_contexts is None:
        context = _build_uniformization_context(rate_matrix, branch_length)
    else:
        context = uniformization_contexts[branch_length]
    event_count, _ = _draw_bridge_event_count(start_state, end_state, context, rng)
    return event_count


def _constant_bridge_event_count(start_state, end_state):
    if start_state != end_state:
        raise ValueError("A zero-rate or zero-length branch cannot change state.")
    return 0


def _bridge_probabilities(weights):
    if not np.any(weights > 0.0):
        raise ValueError("Stochastic bridge has no feasible next state.")
    return _normalize_probability_vector(weights)


def _bridge_message_cache(context, end_state):
    cache = context.get("backward_by_end")
    if cache is not None and end_state in cache:
        return cache[end_state]
    backward = _backward_bridge_messages(context, end_state)
    if cache is not None:
        cache[end_state] = (backward, False)
    return backward, False


def _backward_bridge_messages(context, end_state):
    r_matrix = context["r_matrix"]
    num_states = r_matrix.shape[0]
    max_n = len(context["event_counts"]) - 1
    backward = np.empty((max_n + 1, num_states), dtype=float)
    backward[0, :] = 0.0
    backward[0, end_state] = 1.0
    for event_count in range(max_n):
        backward[event_count + 1, :] = r_matrix.dot(backward[event_count, :])
    return backward


def _log_backward_bridge_messages(context, end_state):
    log_r = context.get("log_r_matrix")
    if log_r is None:
        log_r = _uniformization_log_jump_matrix(
            context["rate_matrix"], context["omega"], context["r_matrix"]
        )
        context["log_r_matrix"] = log_r
    history = np.full((len(context["event_counts"]), len(log_r)), -math.inf)
    history[0, end_state] = 0.0
    for index in range(1, len(history)):
        history[index] = _edge_logsumexp(log_r + history[index - 1][None, :])
    cache = context.get("backward_by_end")
    if cache is not None:
        cache[end_state] = (history, True)
    return history


def _bridge_log_weights(start_state, end_state, context, backward, logged):
    if not logged:
        probabilities = backward[:, start_state]
        log_weights = context["log_poisson"] + _log_probabilities(probabilities)
        maximum_weight = float(np.max(log_weights))
        small = probabilities < np.finfo(float).tiny
        # A lost bridge term is bounded by the Poisson weight times the
        # smallest normal float. Recompute only when it could matter.
        small_upper_bound = np.max(context["log_poisson"][small], initial=-math.inf)
        small_upper_bound += math.log(np.finfo(float).tiny)
        if math.isfinite(maximum_weight) and small_upper_bound < maximum_weight - 36.0:
            return log_weights, backward, False
        del probabilities, log_weights, backward
        cache = context.get("backward_by_end")
        if cache is not None:
            cache.pop(end_state, None)
        backward = _log_backward_bridge_messages(context, end_state)
    return context["log_poisson"] + backward[:, start_state], backward, True


def _draw_bridge_event_count(start_state, end_state, context, rng):
    if context.get("no_events"):
        return _constant_bridge_event_count(start_state, end_state), None
    cache = context.get("bridge_probability_cache")
    cache_key = (start_state, end_state)
    probabilities = None if cache is None else cache.get(cache_key)
    backward, logged = _bridge_message_cache(context, end_state)
    if probabilities is None:
        log_weights, backward, logged = _bridge_log_weights(
            start_state, end_state, context, backward, logged
        )
        normalizer = float(logsumexp(log_weights))
        if not math.isfinite(normalizer):
            raise ValueError(
                "No feasible stochastic bridge connects the requested states."
            )
        probabilities = _normalize_probability_vector(np.exp(log_weights - normalizer))
        if cache is not None:
            cache[cache_key] = probabilities
    event_count = int(rng.choice(context["event_counts"], p=probabilities))
    return event_count, (backward, logged)


def _sample_bridge_transition_counts(
    start_state,
    end_state,
    branch_length,
    rate_matrix,
    rng,
    uniformization_contexts=None,
    uniformization_context=None,
    history=None,
):
    context = _resolve_uniformization_context(
        rate_matrix,
        float(branch_length),
        uniformization_contexts,
        uniformization_context,
    )
    return _draw_bridge_transition_counts(
        start_state, end_state, context, rng, history=history
    )


def _draw_bridge_transition_counts(
    start_state, end_state, context, rng, *, history=None
):
    event_count, messages = _draw_bridge_event_count(
        start_state, end_state, context, rng
    )
    counts: defaultdict[Any, int] = defaultdict(int)
    if event_count == 0:
        return counts
    backward, logged = messages
    num_states = len(context["r_matrix"])
    current_state = start_state
    for step_index in range(event_count):
        remaining = event_count - step_index - 1
        probabilities = _bridge_step_probabilities(
            context, backward[remaining], current_state, logged
        )
        next_state = int(rng.choice(num_states, p=probabilities))
        if next_state != current_state:
            counts[(current_state, next_state)] += 1
        current_state = next_state
        if history is not None:
            history.append(current_state)
    return counts


def _bridge_step_probabilities(context, backward, state, logged):
    if logged:
        return _probabilities_from_logs(context["log_r_matrix"][state] + backward)
    return _bridge_probabilities(context["r_matrix"][state] * backward)


def _conditional_node_state_probabilities(fit, child, parent_state):
    transition_matrix = fit["transition_matrices"][child]
    weights = (
        _log_probabilities(transition_matrix[parent_state, :])
        + fit["log_inside"][child]
    )
    return _probabilities_from_logs(weights)


def _sample_node_states(tree, states, fit, rng, *, conditional_probabilities=None):
    if conditional_probabilities is None:
        conditional_probabilities = partial(_conditional_node_state_probabilities, fit)
    sampled_states = dict()
    num_states = len(fit["posterior_by_node"][tree])
    state_indices = np.arange(num_states)
    sampled_states[tree] = int(
        rng.choice(state_indices, p=fit["posterior_by_node"][tree])
    )
    for node in tree.traverse(strategy="preorder"):
        for child in node.get_children():
            parent_state = sampled_states[node]
            probabilities = conditional_probabilities(child, parent_state)
            sampled_states[child] = int(rng.choice(state_indices, p=probabilities))
    return sampled_states


def _simulation_seed_sequence(seed, num_simulations):
    if seed is None:
        seed_sequence = np.random.SeedSequence()
    else:
        seed_sequence = np.random.SeedSequence(int(seed))
    return seed_sequence.spawn(num_simulations)


def _build_stochastic_map_spec(
    tree, fit, node_to_branch_id, uniformization_contexts, *, prepare_probabilities=True
):
    nodes = list(tree.traverse(strategy="preorder"))
    node_to_index = {node: index for index, node in enumerate(nodes)}
    children_by_index: list[list[int]] = [[] for _ in nodes]
    parent_indices = [-1] * len(nodes)
    branch_ids = [-1] * len(nodes)
    branch_lengths = [0.0] * len(nodes)
    rate_matrix = fit["rate_matrix"]
    num_states = rate_matrix.shape[0]
    node_weights = np.full((len(nodes), num_states, num_states), np.nan)
    rate_matrices = [rate_matrix] * len(nodes)
    rate_by_node = fit.get("rate_matrix_by_node", {})
    contexts = [None] * len(nodes)
    for node, node_index in node_to_index.items():
        if node.is_root:
            continue
        parent_index = node_to_index[node.up]
        parent_indices[node_index] = parent_index
        children_by_index[parent_index].append(node_index)
        branch_ids[node_index] = node_to_branch_id[node]
        branch_lengths[node_index] = float(node.dist)
        log_weights = _log_probabilities(
            np.asarray(fit["transition_matrices"][node], dtype=float)
        )
        log_weights += np.asarray(fit["log_inside"][node], dtype=float)
        if prepare_probabilities:
            normalizers = logsumexp(log_weights, axis=1)
            valid = np.isfinite(normalizers)
            # Impossible parent states are never used by a valid draw.
            node_weights[node_index, valid] = np.exp(
                log_weights[valid] - normalizers[valid, None]
            )
        else:
            node_weights[node_index] = log_weights
        rate_matrices[node_index] = rate_by_node.get(node, rate_matrix)
        contexts[node_index] = _stochastic_map_context(uniformization_contexts, node)
    return {
        "children_by_index": children_by_index,
        "parent_indices": parent_indices,
        "branch_ids": branch_ids,
        "branch_lengths": branch_lengths,
        "node_weights": node_weights,
        "probabilities_prepared": prepare_probabilities,
        "state_indices": np.arange(num_states),
        "rate_matrix": rate_matrix,
        "rate_matrices": rate_matrices,
        "root_posterior": fit["posterior_by_node"][tree],
        "uniformization_contexts": contexts,
        "num_states": num_states,
        "state_projection": fit.get("state_projection"),
    }


def _stochastic_map_context(uniformization_contexts, node):
    if node in uniformization_contexts:
        return uniformization_contexts[node]
    return uniformization_contexts[float(node.dist)]


def _sample_node_states_from_spec(spec, rng):
    sampled_states = np.zeros(len(spec["parent_indices"]), dtype=int)
    state_indices = spec["state_indices"]
    node_weights = spec["node_weights"]
    probabilities_prepared = spec["probabilities_prepared"]
    sampled_states[0] = int(rng.choice(state_indices, p=spec["root_posterior"]))
    for parent_index, child_indices in enumerate(spec["children_by_index"]):
        parent_state = sampled_states[parent_index]
        for child_index in child_indices:
            probabilities = node_weights[child_index, parent_state]
            if not probabilities_prepared:
                probabilities = _probabilities_from_logs(probabilities)
            elif not math.isfinite(probabilities[0]):
                raise ValueError("Failed to calculate posterior state probabilities.")
            sampled_states[child_index] = int(
                rng.choice(state_indices, p=probabilities)
            )
    return sampled_states


def _simulate_stochastic_map_once(spec, seed_sequence):
    rng = np.random.default_rng(seed_sequence)
    sampled_states = _sample_node_states_from_spec(spec, rng)
    simulation_counts: defaultdict[Any, int] = defaultdict(int)
    for node_index, parent_index in enumerate(spec["parent_indices"]):
        if parent_index < 0:
            continue
        branch_counts = _draw_bridge_transition_counts(
            int(sampled_states[parent_index]),
            int(sampled_states[node_index]),
            spec["uniformization_contexts"][node_index],
            rng,
        )
        _merge_projected_branch_counts(
            simulation_counts,
            branch_counts,
            spec["branch_ids"][node_index],
            spec.get("state_projection"),
        )
    return simulation_counts


def _merge_projected_branch_counts(
    simulation_counts, branch_counts, branch_id, projection
):
    for (from_state, to_state), count in branch_counts.items():
        if projection is not None:
            from_state = int(projection[from_state])
            to_state = int(projection[to_state])
        if from_state != to_state:
            simulation_counts[(branch_id, from_state, to_state)] += count


def _simulate_stochastic_map_chunk_worker(payload):
    spec, seed_sequences = payload
    return _merge_simulation_counts(
        _simulate_stochastic_map_once(spec, seed_sequence)
        for seed_sequence in seed_sequences
    )


def _merge_simulation_counts(simulation_counts_list):
    total_counts: defaultdict[Any, int] = defaultdict(int)
    any_counts: defaultdict[Any, int] = defaultdict(int)
    for simulation_counts in simulation_counts_list:
        for key, count in simulation_counts.items():
            total_counts[key] += count
            any_counts[key] += 1
    return total_counts, any_counts


def _merge_count_summaries(count_summaries):
    total_counts: defaultdict[Any, int] = defaultdict(int)
    any_counts: defaultdict[Any, int] = defaultdict(int)
    for chunk_total_counts, chunk_any_counts in count_summaries:
        for key, count in chunk_total_counts.items():
            total_counts[key] += count
        for key, count in chunk_any_counts.items():
            any_counts[key] += count
    return total_counts, any_counts


def _validated_simulation_threads(num_simulations, threads):
    num_simulations = _integer_option(num_simulations, "'--n-sim'")
    if num_simulations <= 0:
        raise ValueError(
            "'--n-sim' must be positive when '--stochastic-map-out' is specified."
        )
    threads = _integer_option(threads, "'--threads'")
    if threads <= 0:
        raise ValueError("'--threads' must be positive.")
    return num_simulations, threads


def _stochastic_uniformization_contexts(fit, branches, *, _parameters=None):
    if "rate_matrix_by_node" in fit:
        uniformization_contexts = {}
        cache = {}
        for node in branches:
            matrix = fit["rate_matrix_by_node"][node]
            key = (id(matrix), float(node.dist))
            if key not in cache:
                cache[key] = _build_uniformization_context(
                    matrix,
                    node.dist,
                    _parameters=None if _parameters is None else _parameters[key],
                )
            uniformization_contexts[node] = cache[key]
        return uniformization_contexts
    return _build_uniformization_contexts(
        fit["rate_matrix"],
        [float(node.dist) for node in branches],
        _parameters=_parameters,
    )


def _validate_stochastic_map_work(
    fit, branches, num_simulations, *, _return_parameters=False
):
    """Reject uniformization jobs whose bounded loop count is impractical."""

    by_node = fit.get("rate_matrix_by_node", {})
    cached_terms = {}
    parameters = {}
    per_simulation = 0
    preparation = 0
    for node in branches:
        matrix = by_node.get(node, fit["rate_matrix"])
        key = (id(matrix), float(node.dist))
        if key not in cached_terms:
            parameters[key] = _uniformization_parameters(matrix, node.dist)
            max_n = parameters[key][2]
            cached_terms[key] = max_n
            preparation += max_n * min(matrix.shape[0], num_simulations)
        per_simulation += cached_terms[key]
    work = preparation + num_simulations * per_simulation
    if work > _MAX_STOCHASTIC_MAP_WORK:
        raise ValueError(
            "Stochastic mapping would require more than "
            f"{_MAX_STOCHASTIC_MAP_WORK:,} bounded uniformization steps; reduce "
            "--n-sim, the rate/time scale, or fitted rate bounds."
        )
    if _return_parameters:
        return parameters


def _run_stochastic_simulations(spec, seed_sequences, threads):
    num_simulations = len(seed_sequences)
    if threads == 1 or num_simulations == 1:
        return _merge_simulation_counts(
            _simulate_stochastic_map_once(spec, seed_sequence)
            for seed_sequence in seed_sequences
        )
    max_workers = min(threads, num_simulations)
    chunks = [
        seed_sequences[worker_index::max_workers] for worker_index in range(max_workers)
    ]
    context = _get_process_pool_context()
    executor_kwargs = {"max_workers": max_workers}
    if context is not None:
        executor_kwargs["mp_context"] = context
    with ProcessPoolExecutor(**executor_kwargs) as executor:
        return _merge_count_summaries(
            executor.map(
                _simulate_stochastic_map_chunk_worker,
                ((spec, chunk) for chunk in chunks),
            )
        )


def _stochastic_map_table(
    tree, states, node_to_branch_id, total_counts, any_counts, num_simulations
):
    nodes = [node for node in tree.traverse() if not node.is_root]
    branch_ids = [node_to_branch_id[node] for node in nodes]
    pairs = [
        (first, second)
        for first in range(len(states))
        for second in range(len(states))
        if first != second
    ]
    row_count = len(nodes) * len(pairs)
    total = _stochastic_map_count_column(total_counts, branch_ids, pairs, row_count)
    any_count = _stochastic_map_count_column(any_counts, branch_ids, pairs, row_count)
    return pd.DataFrame(
        {
            "branch_id": np.repeat(np.asarray(branch_ids, dtype=np.int64), len(pairs)),
            "parent": np.repeat(
                np.asarray(
                    [node_to_branch_id[node.up] for node in nodes], dtype=np.int64
                ),
                len(pairs),
            ),
            "node_class": np.repeat(
                np.asarray([get_node_class(node) for node in nodes], dtype=object),
                len(pairs),
            ),
            "name": np.repeat(
                np.asarray(
                    [
                        "" if node.name in (None, "") else str(node.name)
                        for node in nodes
                    ],
                    dtype=object,
                ),
                len(pairs),
            ),
            "from_state": np.tile(
                np.asarray([states[first] for first, _ in pairs], dtype=object),
                len(nodes),
            ),
            "to_state": np.tile(
                np.asarray([states[second] for _, second in pairs], dtype=object),
                len(nodes),
            ),
            "total_count": total,
            "mean_count": total / float(num_simulations),
            "posterior_frequency": any_count / float(num_simulations),
            "num_simulations": num_simulations,
        }
    )


def _stochastic_map_count_column(counts, branch_ids, pairs, row_count):
    return np.fromiter(
        (
            counts.get((branch_id, first, second), 0)
            for branch_id in branch_ids
            for first, second in pairs
        ),
        dtype=np.int64,
        count=row_count,
    )


def _simulate_stochastic_maps(tree, states, fit, num_simulations, seed=None, threads=1):
    num_simulations, threads = _validated_simulation_threads(num_simulations, threads)
    node_to_branch_id = assign_branch_ids(tree)
    branches = [node for node in tree.traverse() if not node.is_root]
    parameters = _validate_stochastic_map_work(
        fit, branches, num_simulations, _return_parameters=True
    )
    contexts = _stochastic_uniformization_contexts(
        fit, branches, _parameters=parameters
    )
    del parameters
    spec = _build_stochastic_map_spec(
        tree,
        fit,
        node_to_branch_id,
        contexts,
        prepare_probabilities=num_simulations > 1,
    )
    seed_sequences = _simulation_seed_sequence(seed, num_simulations)
    total_counts, any_counts = _run_stochastic_simulations(
        spec, seed_sequences, threads
    )
    return _stochastic_map_table(
        tree,
        states,
        node_to_branch_id,
        total_counts,
        any_counts,
        num_simulations,
    )


def _write_stochastic_map(tree, states, fit, args):
    from nwkit.stochastic_map_io import extended_maps_requested, write_extended_maps

    if extended_maps_requested(args):
        return write_extended_maps(tree, states, fit, args)
    stochastic_map_out = getattr(args, "stochastic_map_out", None)
    if stochastic_map_out in ["", None]:
        return
    table = _simulate_stochastic_maps(
        tree=tree,
        states=states,
        fit=fit,
        num_simulations=getattr(args, "n_sim", 100),
        seed=getattr(args, "seed", None),
        threads=getattr(args, "threads", 1),
    )
    _write_table(table, stochastic_map_out)


def _validate_asr_output_paths(args):
    from nwkit.asr_figure import validate_figure_options
    from nwkit.asr_tree_ensemble import validate_tree_ensemble_options
    from nwkit.stochastic_map_io import MAP_OUTPUTS, validate_map_options
    from nwkit.util import validate_outputs_do_not_replace_inputs

    args = effective_output_args(args)
    validate_map_options(args)
    validate_figure_options(args)
    validate_tree_ensemble_options(args)
    auxiliary_outputs = {
        "--process-out": getattr(args, "process_out", None),
        "--branch-models-out": getattr(args, "branch_models_out", None),
        "--individual-out": getattr(args, "individual_out", None),
        "--latent-history-out": getattr(args, "latent_history_out", None),
        "--tree-ensemble-out": getattr(args, "tree_ensemble_out", None),
        "--figure-out": getattr(args, "figure_out", None),
        "--model-out": getattr(args, "model_out", None),
        "--tree-out": getattr(args, "tree_out", None),
        "--stochastic-map-out": getattr(args, "stochastic_map_out", None),
        "--covariance-out": getattr(args, "covariance_out", None),
        "--liability-out": getattr(args, "liability_out", None),
        "--liability-diagnostics-out": getattr(args, "liability_diagnostics_out", None),
        "--posterior-samples-out": getattr(args, "posterior_samples_out", None),
        "--posterior-predictive-out": getattr(args, "posterior_predictive_out", None),
        "--bootstrap-out": getattr(args, "bootstrap_out", None),
        "--cross-validation-out": getattr(args, "cross_validation_out", None),
        "--bootstrap-intervals-out": getattr(args, "bootstrap_intervals_out", None),
        "--model-comparison-out": getattr(args, "model_comparison_out", None),
    }
    auxiliary_outputs.update(
        {
            "--" + name.replace("_", "-"): getattr(args, name, None)
            for name in MAP_OUTPUTS
        }
    )
    stdout_auxiliary_outputs = [
        option_name for option_name, path in auxiliary_outputs.items() if path == "-"
    ]
    validate_outputs_do_not_replace_inputs(
        [
            ("--" + name.replace("_", "-"), getattr(args, name, None))
            for name in (
                "trait",
                "infile",
                "rate_matrix",
                "rate_design",
                "regime_map",
                "regime_parameters",
                "transition_graph",
                "tree_ensemble",
                "measurement_covariance",
                "replicate_observations",
                "tip_likelihoods",
                "misclassification_matrix",
                "latent_regime_config",
                "species_map_tsv",
                "branch_fit",
                "branch_models",
                "branch_regimes",
                "regime_models",
            )
        ],
        [("--outfile", getattr(args, "outfile", None)), *auxiliary_outputs.items()],
        label="ASR output",
    )
    if stdout_auxiliary_outputs:
        raise ValueError(
            "Auxiliary outputs require file paths, not STDOUT: {}".format(
                ", ".join(stdout_auxiliary_outputs)
            )
        )
    validate_distinct_output_paths(
        [
            ("--" + name.replace("_", "-"), getattr(args, name, None))
            for name in MAP_OUTPUTS
        ]
        + [
            ("--process-out", getattr(args, "process_out", None)),
            ("--branch-models-out", getattr(args, "branch_models_out", None)),
            ("--individual-out", getattr(args, "individual_out", None)),
            ("--latent-history-out", getattr(args, "latent_history_out", None)),
            ("--tree-ensemble-out", getattr(args, "tree_ensemble_out", None)),
            ("--figure-out", getattr(args, "figure_out", None)),
            ("--outfile", getattr(args, "outfile", None)),
            ("--model-out", getattr(args, "model_out", None)),
            ("--tree-out", getattr(args, "tree_out", None)),
            ("--stochastic-map-out", getattr(args, "stochastic_map_out", None)),
            ("--covariance-out", getattr(args, "covariance_out", None)),
            ("--liability-out", getattr(args, "liability_out", None)),
            (
                "--liability-diagnostics-out",
                getattr(args, "liability_diagnostics_out", None),
            ),
            (
                "--posterior-samples-out",
                getattr(args, "posterior_samples_out", None),
            ),
            (
                "--posterior-predictive-out",
                getattr(args, "posterior_predictive_out", None),
            ),
            ("--bootstrap-out", getattr(args, "bootstrap_out", None)),
            ("--cross-validation-out", getattr(args, "cross_validation_out", None)),
            (
                "--bootstrap-intervals-out",
                getattr(args, "bootstrap_intervals_out", None),
            ),
            (
                "--model-comparison-out",
                getattr(args, "model_comparison_out", None),
            ),
        ]
    )
    compare_models = getattr(args, "compare_models", None)
    comparison_out = getattr(args, "model_comparison_out", None)
    if compare_models not in (None, "") and comparison_out in (None, ""):
        raise ValueError("--compare-models requires --model-comparison-out.")
    if comparison_out not in (None, "") and compare_models in (None, ""):
        raise ValueError("--model-comparison-out requires --compare-models.")


def asr_main(args):
    if getattr(args, "tree_ensemble", None) and not getattr(
        args, "_ensemble_output_staged", False
    ):
        return run_ensemble_transaction(args, asr_main)
    if getattr(args, "model", None) == "BRANCH-GAUSSIAN" and not getattr(
        args, "_branch_output_staged", False
    ):
        from nwkit.branch_gaussian_output import run_branch_transaction

        use_independent_outputs(args)
        return run_branch_transaction(args, asr_main)
    from nwkit.stochastic_map_io import extended_maps_requested, run_map_transaction

    if extended_maps_requested(args) and not getattr(args, "_map_output_staged", False):
        return run_map_transaction(args, asr_main)
    return _asr_main_impl(args)


def _asr_main_impl(args):
    from nwkit.asr_figure import validate_figure_trait
    from nwkit.asr_latent import regime_input_columns
    from nwkit.asr_paths import validate_path_model
    from nwkit.asr_tree_ensemble import (
        validate_tree_ensemble_options,
        write_tree_ensemble,
    )
    from nwkit.individual_asr import run_individual_asr, validate_individual_options
    from nwkit.observation_tsv import with_observation_stdin

    individual_settings = validate_individual_options(args)
    _validate_asr_output_paths(args)
    tree = read_tree(
        args.infile,
        args.format,
        args.quoted_node_names,
        rooted=getattr(args, "input_rooted", "auto"),
    )
    _validate_tree_for_asr(tree)
    if individual_settings is not None:
        use_independent_outputs(args)
        return run_individual_asr(tree, args, individual_settings)
    model = getattr(args, "model", None)
    if model == "BRANCH-GAUSSIAN" and getattr(args, "output", None) == "prior-samples":
        from nwkit.branch_gaussian_output import run_branch_prior

        return run_branch_prior(tree, args)
    if getattr(args, "trait", None) in (None, "") or getattr(
        args, "state_column", None
    ) in (None, ""):
        raise ValueError(
            "--trait and --state-column are required except for BRANCH-GAUSSIAN prior-samples."
        )
    trait_columns = asr_trait_columns(args.state_column, model)
    standard_error_columns = asr_standard_error_columns(
        getattr(args, "standard_error_column", None), model, trait_columns
    )
    multi_column_models = {
        "MV-BM",
        "MV-OU",
        "MV-OU-DIAG",
        "MV-OU-FULL",
        "MK-MIXTURE",
        "PAGEL-INDEPENDENT",
        "PAGEL-DEPENDENT",
    }
    state_column_input = (
        trait_columns if model in multi_column_models else args.state_column
    )
    trait_df = read_asr_table(
        args.trait,
        state_column_input,
        list(tree.leaf_names()),
        missing_values=getattr(args, "missing_values", None),
        unmatched=getattr(args, "unmatched", "warn"),
        standard_error_column=standard_error_columns,
        additional_columns=regime_input_columns(args, model),
    )
    requested_type = getattr(args, "trait_type", "auto")
    trait_type = resolve_trait_type(requested_type, trait_df, state_column_input)
    validate_figure_trait(args, trait_type)
    settings = AsrSettings.from_args(args, trait_type)
    validate_path_model(args, settings.model)
    validate_tree_ensemble_options(args, settings)
    effective = with_observation_stdin(effective_asr_args(args, settings))
    sys.stderr.write(f"ASR trait type: {trait_type} ({requested_type}).\n")
    if requested_type == "auto" and trait_type == "continuous":
        sys.stderr.write(
            "ASR auto-detection treats numeric columns as continuous; use "
            "--trait-type discrete for numeric category codes.\n"
        )
    targets = _parse_targets(getattr(args, "target", DEFAULT_TARGET))
    handlers = {"discrete": _run_discrete_asr, "continuous": _run_continuous_asr}
    handlers[trait_type](tree, trait_df, effective, settings, targets)
    write_tree_ensemble(tree, trait_df, effective, settings)


def _warn_discrete_rate_fit(fit):
    if fit["rate_estimated"] and (
        fit.get("fit_status") != "ok" or fit.get("optimizer_failed_starts", 0)
    ):
        sys.stderr.write(
            "Discrete ASR: Mk fit status={}; {}/{} optimizer starts converged.\n".format(
                fit.get("fit_status", "unknown"),
                fit.get("optimizer_converged_starts", 0),
                fit.get("optimizer_starts", 0),
            )
        )


def _run_discrete_asr(tree, trait_df, args, settings, targets):
    from nwkit.asr_regimes import read_regime_map

    if settings.model == "MK-MIXTURE":
        use_independent_outputs(args)
        return _run_discrete_mixture_asr(tree, trait_df, args, settings, targets)
    if settings.model in {"PAGEL-INDEPENDENT", "PAGEL-DEPENDENT"}:
        use_independent_outputs(args)
        return _run_pagel_asr(tree, trait_df, args, settings, targets)
    leaf_names = list(tree.leaf_names())
    fixed_rate_matrix = None
    states_arg = getattr(args, "states", None)
    rate_matrix_source = (
        "fixed:--rate"
        if settings.model == "ER" and getattr(args, "rate", None) is not None
        else "estimated"
    )
    if settings.model == "CUSTOM":
        matrix_states, fixed_rate_matrix = read_rate_matrix(args.rate_matrix)
        if (
            states_arg not in (None, "")
            and _parse_state_argument(states_arg) != matrix_states
        ):
            raise ValueError(
                "--states must exactly match the state order in --rate-matrix."
            )
        states_arg = matrix_states
        rate_matrix_source = f"fixed:{args.rate_matrix}"
    states, observed_state_by_leaf, likelihood_by_leaf = _read_tip_states(
        trait_path=args.trait,
        state_column=args.state_column,
        tree_leaf_names=leaf_names,
        states_arg=states_arg,
        missing_values_arg=getattr(args, "missing_values", None),
        ambiguous_separator=getattr(
            args, "ambiguous_separator", DEFAULT_AMBIGUOUS_SEPARATOR
        ),
        unmatched=getattr(args, "unmatched", "warn"),
        trait_df=trait_df,
        state_source="--rate-matrix" if settings.model == "CUSTOM" else "--states",
    )
    from nwkit.discrete_observation import apply_discrete_observation_model

    likelihood_by_leaf = apply_discrete_observation_model(
        states, likelihood_by_leaf, args
    )
    if settings.model == "THRESHOLD":
        use_independent_outputs(args)
        from nwkit.threshold_asr import (
            compute_threshold_marginals,
            threshold_liability_table,
        )

        posterior_by_node, threshold_fit = compute_threshold_marginals(
            tree,
            states,
            observed_state_by_leaf,
            likelihood_by_leaf,
            thresholds=getattr(args, "thresholds", None),
            num_samples=getattr(args, "liability_samples", 1000),
            burnin=getattr(args, "liability_burnin", 500),
            thin=getattr(args, "liability_thin", 1),
            chains=getattr(args, "liability_chains", 4),
            seed=getattr(args, "seed", None),
            _tree_validated=True,
        )
        fit = {
            "model": "THRESHOLD",
            "trait_type_requested": getattr(args, "trait_type", "auto"),
            "threshold_fit": threshold_fit,
        }
        table = _build_output_table(
            tree,
            states,
            observed_state_by_leaf,
            posterior_by_node,
            targets,
            settings.output,
        )
        _write_table(table, args.outfile)
        _write_model_table(states, settings.root_prior, fit, args.model_out)
        _write_annotated_tree(
            tree, states, posterior_by_node, observed_state_by_leaf, args
        )
        if getattr(args, "liability_out", None) not in (None, ""):
            _write_table(
                threshold_liability_table(tree, threshold_fit), args.liability_out
            )
        if getattr(args, "liability_diagnostics_out", None) not in (None, ""):
            _write_table(threshold_fit.diagnostics, args.liability_diagnostics_out)
        if threshold_fit.fit_status != "ok":
            sys.stderr.write(
                "Threshold ASR MCMC diagnostics: "
                f"status={threshold_fit.fit_status}, "
                f"max R-hat={threshold_fit.rhat_max:.4g}, "
                f"min ESS={threshold_fit.ess_min:.4g}.\n"
            )
        return
    rate_design = None
    if settings.model == "CUSTOM":
        transition_graph = None
        transition_graph_source = "fixed-Q"
    elif settings.model == "MK-DESIGN":
        rate_design = read_rate_design(args.rate_design, states)
        transition_graph = None
        transition_graph_source = f"rate-design:{rate_design.source}"
    else:
        transition_graph, transition_graph_source = read_transition_graph(
            getattr(args, "transition_graph", None),
            states,
            state_source="--states" if states_arg not in (None, "") else "--trait",
        )
    regime_assignment = (
        read_regime_map(getattr(args, "regime_map", None), tree)
        if settings.model == "MK-REGIME"
        else None
    )
    rate_bounds = _parse_rate_bounds(getattr(args, "rate_bounds", None))
    common_options = {
        "tree": tree,
        "states": states,
        "observed_state_by_leaf": observed_state_by_leaf,
        "likelihood_by_leaf": likelihood_by_leaf,
        "rate": getattr(args, "rate", None),
        "root_prior_mode": settings.root_prior,
        "rate_bounds": rate_bounds,
        "transition_graph": transition_graph,
    }
    if settings.model == "HRM":
        posterior_by_node, fit = compute_hrm_marginals(
            **common_options,
            hidden_categories=getattr(args, "hidden_categories", 2),
        )
    elif settings.model == "COVARION":
        posterior_by_node, fit = compute_covarion_marginals(
            **common_options,
            hidden_categories=getattr(args, "hidden_categories", 2),
        )
    else:
        posterior_by_node, fit = compute_mk_marginals(
            **common_options,
            model=settings.model,
            rate_design=rate_design,
            fixed_rate_matrix=fixed_rate_matrix,
            regime_assignment=regime_assignment,
            regime_model=getattr(args, "regime_model", None) or "ER",
        )
    fit["transition_graph"] = transition_graph_source
    fit["rate_matrix_source"] = rate_matrix_source
    fit["trait_type_requested"] = getattr(args, "trait_type", "auto")
    _warn_discrete_rate_fit(fit)
    _write_discrete_model_comparison(
        tree,
        states,
        observed_state_by_leaf,
        likelihood_by_leaf,
        transition_graph,
        rate_design,
        args,
        settings,
        fit,
    )
    table = _build_output_table(
        tree=tree,
        states=states,
        observed_state_by_leaf=observed_state_by_leaf,
        posterior_by_node=posterior_by_node,
        targets=targets,
        output_mode=settings.output,
    )
    with staged_tree_outputs(args) as outputs:
        _write_table(table, outputs.outfile)
        _write_model_table(
            states,
            settings.root_prior,
            fit,
            getattr(outputs, "model_out", None),
        )
        _write_annotated_tree(
            tree, states, posterior_by_node, observed_state_by_leaf, outputs
        )
    _write_stochastic_map(tree, states, fit, args)

    from nwkit.asr_discrete_cross_validation import write_discrete_cross_validation

    write_discrete_cross_validation(
        tree,
        trait_df,
        states,
        observed_state_by_leaf,
        likelihood_by_leaf,
        args,
        settings,
        fixed_rate_matrix,
    )


def _comparison_model_names(value):
    names = tuple(item.strip().upper() for item in str(value).split(","))
    if len(names) < 2 or any(not item for item in names):
        raise ValueError("--compare-models requires at least two model names.")
    if len(names) != len(set(names)):
        raise ValueError("--compare-models contains duplicated model names.")
    return names


def _write_discrete_model_comparison(
    tree,
    states,
    observed_state_by_leaf,
    likelihood_by_leaf,
    transition_graph,
    rate_design,
    args,
    settings,
    primary_fit,
):
    value = getattr(args, "compare_models", None)
    if value in (None, ""):
        return
    from nwkit.asr_comparison import model_comparison_table, summarize_fit

    supported = {"ER", "SYM", "ARD", "F81", "GTR", "MK-DESIGN", "COVARION"}
    models = _comparison_model_names(value)
    unsupported = [model for model in models if model not in supported]
    if unsupported:
        raise ValueError(
            "Discrete ASR comparison currently supports ER, SYM, ARD, F81, "
            "GTR, MK-DESIGN, and COVARION; unsupported: " + ", ".join(unsupported)
        )
    comparison_graph = (
        rate_design.graph if rate_design is not None else transition_graph
    )
    summaries = []
    representatives: dict[tuple[Any, ...], tuple[str, dict[str, Any]]] = {}
    has_equivalent_alias = False
    for model in models:
        equivalence_key = None
        if model != "COVARION" and not (
            model == "ER" and getattr(args, "rate", None) is not None
        ):
            candidate_design = rate_design if model == "MK-DESIGN" else None
            candidate_graph = None if candidate_design is not None else comparison_graph
            family = model_equivalence_family(
                model,
                states,
                candidate_graph,
                rate_design=candidate_design,
            )
            equivalence_key = (
                family,
                settings.root_prior,
            )
        if equivalence_key is not None and equivalence_key in representatives:
            representative_model, fit = representatives[equivalence_key]
            summary = summarize_fit(model, fit, trait_type="discrete")
            summary.update(
                {
                    "status": "equivalent",
                    "rankable": "no",
                    "equivalent_to": representative_model,
                    "message": (
                        f"Statistically equivalent to {representative_model} for "
                        "the same binary transition/root contract; excluded from "
                        "duplicate IC weighting."
                    ),
                }
            )
            summaries.append(summary)
            has_equivalent_alias = True
            continue
        if model == settings.model:
            fit = primary_fit
        elif model == "COVARION":
            hidden_categories = getattr(args, "hidden_categories", None)
            _, fit = compute_covarion_marginals(
                tree,
                states,
                observed_state_by_leaf,
                likelihood_by_leaf,
                hidden_categories=(
                    2 if hidden_categories is None else hidden_categories
                ),
                rate=getattr(args, "rate", None),
                root_prior_mode=settings.root_prior,
                rate_bounds=_parse_rate_bounds(getattr(args, "rate_bounds", None)),
                transition_graph=comparison_graph,
            )
        else:
            candidate_design = rate_design if model == "MK-DESIGN" else None
            _, fit = compute_mk_marginals(
                tree,
                states,
                observed_state_by_leaf,
                likelihood_by_leaf,
                model=model,
                rate=getattr(args, "rate", None),
                root_prior_mode=settings.root_prior,
                rate_bounds=_parse_rate_bounds(getattr(args, "rate_bounds", None)),
                transition_graph=(
                    None if candidate_design is not None else comparison_graph
                ),
                rate_design=candidate_design,
            )
        if equivalence_key is not None:
            representatives[equivalence_key] = (model, fit)
        summary = summarize_fit(model, fit, trait_type="discrete")
        summary.update(
            {"status": "ok", "rankable": "yes", "equivalent_to": "", "message": ""}
        )
        summaries.append(summary)
    if not has_equivalent_alias:
        for summary in summaries:
            for column in ("status", "rankable", "equivalent_to", "message"):
                summary.pop(column, None)
    _write_table(
        model_comparison_table(summaries),
        args.model_comparison_out,
    )


def _write_mixture_tree(
    tree,
    states,
    observed_by_character,
    posterior_by_character,
    args,
):
    tree_out = getattr(args, "tree_out", None)
    if tree_out in (None, ""):
        return
    props = ["asr_model"]
    for character, posterior_by_node in posterior_by_character.items():
        character_id = str(character).encode("utf-8").hex()
        state_property = f"asr_state_{character_id}"
        probability_property = f"asr_probability_{character_id}"
        props.extend((state_property, probability_property))
        for node in tree.traverse():
            posterior = posterior_by_node[node]
            map_index = int(np.argmax(posterior))
            node.add_props(
                asr_model="MK-MIXTURE",
                **{
                    state_property: states[map_index],
                    probability_property: float(posterior[map_index]),
                },
            )
            if args.tree_annotation == "all":
                observed_property = f"asr_observed_state_{character_id}"
                node.add_props(
                    **{
                        observed_property: ""
                        if not node.is_leaf
                        or observed_by_character[character].get(str(node.name)) is None
                        else observed_by_character[character][str(node.name)]
                    }
                )
                if observed_property not in props:
                    props.append(observed_property)
                for state_index, state in enumerate(states):
                    state_id = _safe_column_state(state)
                    probability_prop = f"asr_p_{character_id}_{state_id}"
                    node.add_props(**{probability_prop: float(posterior[state_index])})
                    if probability_prop not in props:
                        props.append(probability_prop)
    if args.tree_annotation == "state":
        props = [prop for prop in props if "state_" in prop or prop == "asr_model"]
    elif args.tree_annotation == "probability":
        props = [
            prop for prop in props if "probability_" in prop or prop == "asr_model"
        ]
    output_args = copy(args)
    output_args.outfile = tree_out
    write_tree(
        tree,
        output_args,
        format=getattr(args, "tree_outformat", "auto"),
        quiet=True,
        props=props,
    )


def _write_pagel_model_comparison(tree, data, args, settings, primary_fit):
    value = getattr(args, "compare_models", None)
    if value in (None, ""):
        return
    from nwkit.asr_comparison import model_comparison_table, summarize_fit
    from nwkit.pagel_asr import PAGEL_MODELS, compute_pagel_marginals

    models = _comparison_model_names(value)
    unsupported = [model for model in models if model not in PAGEL_MODELS]
    if unsupported:
        raise ValueError(
            "Pagel ASR comparison supports PAGEL-INDEPENDENT and "
            "PAGEL-DEPENDENT only; unsupported: " + ", ".join(unsupported)
        )
    summaries = []
    for model in models:
        if model == settings.model:
            fit = primary_fit
        else:
            _, fit = compute_pagel_marginals(
                tree,
                data,
                model=model,
                rate=getattr(args, "rate", None),
                root_prior_mode=settings.root_prior,
                rate_bounds=_parse_rate_bounds(getattr(args, "rate_bounds", None)),
            )
        summaries.append(summarize_fit(model, fit, trait_type="discrete"))
    _write_table(model_comparison_table(summaries), args.model_comparison_out)


def _run_pagel_asr(tree, trait_df, args, settings, targets):
    from nwkit.pagel_asr import compute_pagel_marginals, prepare_pagel_data

    trait_columns = asr_trait_columns(args.state_column, settings.model)
    data = prepare_pagel_data(
        args.trait,
        trait_columns,
        list(tree.leaf_names()),
        states_arg=getattr(args, "states", None),
        missing_values_arg=getattr(args, "missing_values", None),
        ambiguous_separator=getattr(
            args, "ambiguous_separator", DEFAULT_AMBIGUOUS_SEPARATOR
        ),
        unmatched=getattr(args, "unmatched", "warn"),
        trait_df=trait_df,
    )
    posterior_by_node, fit = compute_pagel_marginals(
        tree,
        data,
        model=settings.model,
        rate=getattr(args, "rate", None),
        root_prior_mode=settings.root_prior,
        rate_bounds=_parse_rate_bounds(getattr(args, "rate_bounds", None)),
    )
    fit.update(
        {
            "transition_graph": "pagel-single-trait-changes",
            "rate_matrix_source": "estimated",
            "trait_type_requested": getattr(args, "trait_type", "auto"),
        }
    )
    _warn_discrete_rate_fit(fit)
    _write_pagel_model_comparison(tree, data, args, settings, fit)
    table = _build_output_table(
        tree,
        data.joint_states,
        data.observed_state_by_leaf,
        posterior_by_node,
        targets,
        settings.output,
    )
    _write_table(table, args.outfile)
    _write_model_table(
        data.joint_states,
        settings.root_prior,
        fit,
        getattr(args, "model_out", None),
    )
    _write_annotated_tree(
        tree,
        data.joint_states,
        posterior_by_node,
        data.observed_state_by_leaf,
        args,
    )
    _write_stochastic_map(tree, data.joint_states, fit, args)


def _run_discrete_mixture_asr(tree, trait_df, args, settings, targets):
    leaf_names = list(tree.leaf_names())
    characters = asr_trait_columns(args.state_column, settings.model)
    states_arg = getattr(args, "states", None)
    if states_arg in (None, ""):
        states = []
        seen = set()
        for character in characters:
            character_states, _, _ = _read_tip_states(
                args.trait,
                character,
                leaf_names,
                missing_values_arg=getattr(args, "missing_values", None),
                ambiguous_separator=getattr(
                    args, "ambiguous_separator", DEFAULT_AMBIGUOUS_SEPARATOR
                ),
                unmatched=getattr(args, "unmatched", "warn"),
                trait_df=trait_df,
            )
            for state in character_states:
                if state not in seen:
                    states.append(state)
                    seen.add(state)
    else:
        states = _parse_state_argument(states_arg)
    observed_by_character = {}
    likelihoods_by_character = {}
    for character in characters:
        _, observed, likelihoods = _read_tip_states(
            args.trait,
            character,
            leaf_names,
            states_arg=states,
            missing_values_arg=getattr(args, "missing_values", None),
            ambiguous_separator=getattr(
                args, "ambiguous_separator", DEFAULT_AMBIGUOUS_SEPARATOR
            ),
            unmatched=getattr(args, "unmatched", "warn"),
            trait_df=trait_df,
            state_source="--states"
            if states_arg not in (None, "")
            else "joint characters",
        )
        observed_by_character[character] = observed
        likelihoods_by_character[character] = likelihoods
    transition_graph, transition_graph_source = read_transition_graph(
        getattr(args, "transition_graph", None),
        states,
        state_source="--states" if states_arg not in (None, "") else "joint characters",
    )
    posterior_by_character, fit = compute_mk_mixture_marginals(
        tree,
        states,
        observed_by_character,
        likelihoods_by_character,
        base_model=getattr(args, "mixture_model", None) or "ER",
        mixture=getattr(args, "rate_mixture", None) or "gamma",
        categories=(
            4
            if getattr(args, "rate_categories", None) is None
            else args.rate_categories
        ),
        rate=getattr(args, "rate", None),
        root_prior_mode=settings.root_prior,
        rate_bounds=_parse_rate_bounds(getattr(args, "rate_bounds", None)),
        transition_graph=transition_graph,
    )
    fit["transition_graph"] = transition_graph_source
    fit["rate_matrix_source"] = "estimated"
    fit["trait_type_requested"] = getattr(args, "trait_type", "auto")
    tables = []
    for character in characters:
        table = _build_output_table(
            tree,
            states,
            observed_by_character[character],
            posterior_by_character[character],
            targets,
            settings.output,
        )
        table.insert(4, "trait", character)
        tables.append(table)
    _write_table(pd.concat(tables, ignore_index=True), args.outfile)
    _write_model_table(
        states, settings.root_prior, fit, getattr(args, "model_out", None)
    )
    _write_mixture_tree(
        tree,
        states,
        observed_by_character,
        posterior_by_character,
        args,
    )


def _continuous_observations(tree, trait_df, args, settings):
    from nwkit.continuous_observation import apply_replicate_observations

    if settings.model in {"MV-BM", "MV-OU", "MV-OU-DIAG", "MV-OU-FULL"}:
        trait_columns = asr_trait_columns(args.state_column, settings.model)
        observed = continuous_tip_vectors(
            trait_df, trait_columns, list(tree.leaf_names())
        )
        error_columns = asr_standard_error_columns(
            getattr(args, "standard_error_column", None),
            settings.model,
            trait_columns,
        )
        errors = continuous_tip_vector_errors(
            trait_df,
            error_columns,
            trait_columns,
            list(tree.leaf_names()),
        )
        observed, errors = apply_replicate_observations(
            observed, errors, trait_columns, args
        )
        return trait_columns, observed, errors
    observed, errors = continuous_tip_values(
        trait_df,
        args.state_column,
        list(tree.leaf_names()),
        getattr(args, "standard_error_column", None),
    )
    observed, errors = apply_replicate_observations(
        observed, errors, (args.state_column,), args
    )
    return (args.state_column,), observed, errors


def _continuous_regime_assignment(tree, args, model):
    if model not in {"BMS", "BMS-DRIFT", "OUM", "OUMA", "OUMV", "OUMVA"}:
        return None
    from nwkit.asr_regimes import read_regime_map

    return read_regime_map(getattr(args, "regime_map", None), tree)


def _fit_correlated_measurement_model(
    tree, observed, errors, trait_columns, args, settings, compute_posterior
):
    from nwkit.continuous_observation import read_measurement_covariances
    from nwkit.ou_asr import parse_alpha_bounds
    from nwkit.vector_fit import fit_pruning_mvbm
    from nwkit.vector_ou_fit import fit_pruning_mvou

    if settings.model not in {"MV-BM", "MV-OU", "MV-OU-DIAG", "MV-OU-FULL"}:
        raise ValueError("--measurement-covariance requires a multivariate model.")
    covariance = read_measurement_covariances(
        args.measurement_covariance,
        observed,
        trait_columns,
        stdin_text=getattr(args, "_nwkit_observation_stdin", None),
    )
    options = dict(
        standard_errors=errors,
        measurement_covariances=covariance,
        compute_posterior=compute_posterior,
    )
    if settings.model == "MV-BM":
        return fit_pruning_mvbm(tree, observed, trait_columns, **options)
    if settings.model == "MV-OU-FULL":
        return _fit_full_ou_model(tree, observed, trait_columns, args, **options)
    return fit_pruning_mvou(
        tree,
        observed,
        trait_columns,
        alpha=getattr(args, "alpha", None),
        alpha_by_trait=getattr(args, "alpha_by_trait", None),
        alpha_bounds=parse_alpha_bounds(args.alpha_bounds, tree)
        if getattr(args, "alpha_bounds", None) not in (None, "")
        else None,
        diagonal=settings.model == "MV-OU-DIAG",
        **options,
    )


def _fit_full_ou_model(tree, observed, traits, args, **options):
    from nwkit.full_ou import parse_full_ou_matrix
    from nwkit.full_ou_fit import fit_full_mvou

    return fit_full_mvou(
        tree,
        observed,
        traits,
        attraction=parse_full_ou_matrix(
            getattr(args, "attraction_matrix", None), len(traits), "--attraction-matrix"
        ),
        diffusion=parse_full_ou_matrix(
            getattr(args, "diffusion_matrix", None), len(traits), "--diffusion-matrix"
        ),
        **options,
    )


def _fit_continuous_model(
    tree,
    observed,
    errors,
    trait_columns,
    args,
    settings,
    regime_assignment,
    *,
    compute_posterior=True,
    geometry_cache=None,
):
    from nwkit.continuous_observation import restore_replicate_likelihood

    posterior, fit = _fit_continuous_model_impl(
        tree,
        observed,
        errors,
        trait_columns,
        args,
        settings,
        regime_assignment,
        compute_posterior=compute_posterior,
        geometry_cache=geometry_cache,
    )
    return posterior, restore_replicate_likelihood(fit, args)


def _fit_continuous_model_impl(
    tree,
    observed,
    errors,
    trait_columns,
    args,
    settings,
    regime_assignment,
    *,
    compute_posterior=True,
    geometry_cache=None,
):
    from nwkit.asr_regimes import read_regime_parameters
    from nwkit.continuous_asr import compute_bm_marginals

    model = settings.model
    if model == "BRANCH-GAUSSIAN":
        from nwkit.branch_gaussian_asr import compute_branch_marginals

        return compute_branch_marginals(
            tree, observed, errors, args=args, compute_posterior=compute_posterior
        )
    if getattr(args, "measurement_covariance", None) not in (None, ""):
        return _fit_correlated_measurement_model(
            tree, observed, errors, trait_columns, args, settings, compute_posterior
        )
    if model == "BM":
        return compute_bm_marginals(
            tree,
            observed,
            sigma2=getattr(args, "sigma2", None),
            standard_errors=errors,
            _tree_validated=True,
            _compute_posterior=compute_posterior,
        )
    if model == "BMS":
        from nwkit.regime_continuous_asr import compute_bms_marginals

        assert regime_assignment is not None
        fixed = read_regime_parameters(
            getattr(args, "regime_parameters", None),
            regime_assignment.regimes,
            ("sigma2",),
        )
        values = None if fixed is None else fixed[0]
        return compute_bms_marginals(
            tree,
            observed,
            regime_assignment,
            sigma2=getattr(args, "sigma2", None),
            sigma2_by_regime=None
            if values is None
            else {regime: item["sigma2"] for regime, item in values.items()},
            regime_parameters_source=None if fixed is None else fixed[1],
            standard_errors=errors,
            _tree_validated=True,
            _compute_posterior=compute_posterior,
        )
    if model == "BMS-DRIFT":
        from nwkit.regime_drift_asr import compute_regime_drift_marginals

        assert regime_assignment is not None
        fixed = read_regime_parameters(
            getattr(args, "regime_parameters", None),
            regime_assignment.regimes,
            ("sigma2", "drift"),
        )
        return compute_regime_drift_marginals(
            tree,
            observed,
            regime_assignment,
            sigma2=getattr(args, "sigma2", None),
            drift=getattr(args, "drift", None),
            regime_parameters=None if fixed is None else fixed[0],
            regime_parameters_source=None if fixed is None else fixed[1],
            standard_errors=errors,
            _tree_validated=True,
            _compute_posterior=compute_posterior,
        )
    if model == "OU":
        return _fit_ou_model(
            tree, observed, errors, args, settings, compute_posterior=compute_posterior
        )
    if model in {"OUM", "OUMA", "OUMV", "OUMVA"}:
        return _fit_regime_ou_model(
            tree,
            observed,
            errors,
            args,
            model,
            regime_assignment,
            compute_posterior=compute_posterior,
        )
    if model in {"LAMBDA", "KAPPA", "DELTA", "EB", "ACDC"}:
        return _fit_transformed_continuous_model(
            tree, observed, errors, args, model, compute_posterior=compute_posterior
        )
    if model == "BM-DRIFT":
        from nwkit.nonstationary_continuous_asr import compute_bm_drift_marginals

        return compute_bm_drift_marginals(
            tree,
            observed,
            sigma2=getattr(args, "sigma2", None),
            drift=getattr(args, "drift", None),
            standard_errors=errors,
            _tree_validated=True,
            _compute_posterior=compute_posterior,
        )
    if model == "MV-BM":
        from nwkit.multivariate_asr import compute_mvbm_marginals

        return compute_mvbm_marginals(
            tree,
            observed,
            trait_columns,
            standard_errors=errors,
            _tree_validated=True,
            compute_posterior=compute_posterior,
            _geometry_cache=geometry_cache,
        )
    if model == "MV-OU-FULL":
        return _fit_full_ou_model(
            tree,
            observed,
            trait_columns,
            args,
            standard_errors=errors,
            compute_posterior=compute_posterior,
        )
    if model == "MV-OU":
        from nwkit.multivariate_gaussian_asr import fit_dense_mvou
        from nwkit.ou_asr import parse_alpha_bounds

        return fit_dense_mvou(
            tree,
            observed,
            trait_columns,
            alpha=getattr(args, "alpha", None),
            alpha_bounds=(
                parse_alpha_bounds(args.alpha_bounds, tree)
                if getattr(args, "alpha_bounds", None) not in (None, "")
                else None
            ),
            standard_errors=errors,
            compute_posterior=compute_posterior,
            _geometry_cache=geometry_cache,
        )
    if model == "MV-OU-DIAG":
        from nwkit.multivariate_gaussian_asr import fit_dense_mvou_diag
        from nwkit.ou_asr import parse_alpha_bounds

        return fit_dense_mvou_diag(
            tree,
            observed,
            trait_columns,
            alpha=getattr(args, "alpha", None),
            alpha_by_trait=getattr(args, "alpha_by_trait", None),
            alpha_bounds=(
                parse_alpha_bounds(args.alpha_bounds, tree)
                if getattr(args, "alpha_bounds", None) not in (None, "")
                else None
            ),
            standard_errors=errors,
            compute_posterior=compute_posterior,
            _geometry_cache=geometry_cache,
        )
    raise ValueError(f"Unsupported continuous ASR model: {model}.")


def _fit_ou_model(tree, observed, errors, args, settings, *, compute_posterior):
    from nwkit.ou_asr import compute_ou_marginals, parse_alpha_bounds

    alpha_bounds = parse_alpha_bounds(getattr(args, "alpha_bounds", None), tree)
    if settings.root_prior == "stationary":
        return compute_ou_marginals(
            tree,
            observed,
            alpha=getattr(args, "alpha", None),
            sigma2=getattr(args, "sigma2", None),
            theta=getattr(args, "theta", None),
            alpha_bounds=alpha_bounds,
            standard_errors=errors,
            _tree_validated=True,
            _compute_posterior=compute_posterior,
        )
    from nwkit.general_ou_asr import compute_general_ou_marginals

    return compute_general_ou_marginals(
        tree,
        observed,
        root_prior=settings.root_prior,
        root_mean=getattr(args, "root_mean", None),
        root_variance=getattr(args, "root_variance", None),
        alpha=getattr(args, "alpha", None),
        sigma2=getattr(args, "sigma2", None),
        theta=getattr(args, "theta", None),
        alpha_bounds=alpha_bounds,
        standard_errors=errors,
        _compute_posterior=compute_posterior,
    )


def _fit_regime_ou_model(
    tree, observed, errors, args, model, regime_assignment, *, compute_posterior
):
    from nwkit.asr_regimes import read_regime_parameters
    from nwkit.ou_asr import parse_alpha_bounds
    from nwkit.regime_gaussian_asr import (
        compute_regime_ou_marginals,
        regime_parameter_columns,
    )

    assert regime_assignment is not None
    fixed = read_regime_parameters(
        getattr(args, "regime_parameters", None),
        regime_assignment.regimes,
        regime_parameter_columns(model),
    )
    return compute_regime_ou_marginals(
        tree,
        observed,
        regime_assignment,
        model=model,
        alpha=getattr(args, "alpha", None),
        sigma2=getattr(args, "sigma2", None),
        theta=getattr(args, "theta", None),
        regime_parameters=None if fixed is None else fixed[0],
        regime_parameters_source=None if fixed is None else fixed[1],
        alpha_bounds=parse_alpha_bounds(getattr(args, "alpha_bounds", None), tree),
        standard_errors=errors,
        _tree_validated=True,
        _compute_posterior=compute_posterior,
    )


def _fit_transformed_continuous_model(
    tree, observed, errors, args, model, *, compute_posterior
):
    from nwkit.transformed_continuous_asr import (
        compute_transformed_bm_marginals,
        parse_parameter_bounds,
    )

    parameter = getattr(args, "evolution_parameter", None)
    parameter_bounds = getattr(args, "evolution_parameter_bounds", None)
    if model in {"EB", "ACDC"}:
        parameter = (
            parameter if parameter is not None else getattr(args, "eb_rate", None)
        )
        parameter_bounds = (
            parameter_bounds
            if parameter_bounds is not None
            else getattr(args, "eb_rate_bounds", None)
        )
    process_model = model.lower()
    return compute_transformed_bm_marginals(
        tree,
        observed,
        model=process_model,
        sigma2=getattr(args, "sigma2", None),
        evolution_parameter=parameter,
        evolution_parameter_bounds=parse_parameter_bounds(
            parameter_bounds, tree, process_model
        ),
        profile_ci_level=getattr(args, "profile_ci_level", None),
        standard_errors=errors,
        _tree_validated=True,
        _compute_posterior=compute_posterior,
    )


def _multivariate_fit_status_message(model, fit):
    likelihood_available = any(
        value is not None and math.isfinite(float(value))
        for value in (
            getattr(fit, "log_likelihood", None),
            getattr(fit, "restricted_log_likelihood", None),
        )
    )
    if likelihood_available:
        return (
            f"Continuous ASR: {model} fit status={fit.fit_status}; intervals "
            "condition on fitted parameters and exclude parameter-estimation "
            "uncertainty.\n"
        )
    return (
        f"Continuous ASR: {model} fit status={fit.fit_status}; marginal "
        "reconstruction is available, but the ordinary multivariate likelihood "
        "is not.\n"
    )


def _run_continuous_asr(tree, trait_df, args, settings, targets):
    from nwkit.continuous_asr_io import (
        continuous_model_table,
        continuous_output_table,
        write_continuous_tree,
    )

    trait_columns, observed, errors = _continuous_observations(
        tree, trait_df, args, settings
    )
    from nwkit.asr_latent import LATENT_MODELS, run_latent_asr

    if settings.model in LATENT_MODELS:
        use_independent_outputs(args)
        return run_latent_asr(tree, trait_df, observed, errors, args, settings, targets)
    regime_assignment = _continuous_regime_assignment(tree, args, settings.model)
    posterior, fit = _fit_continuous_model(
        tree,
        observed,
        errors,
        trait_columns,
        args,
        settings,
        regime_assignment,
        compute_posterior=settings.output != "likelihood",
    )
    if settings.model == "BRANCH-GAUSSIAN":
        from nwkit.branch_gaussian_output import write_branch_outputs

        write_branch_outputs(tree, observed, errors, fit, args, settings)
        regime_assignment = fit.display_assignment
        if settings.output == "likelihood":
            table = continuous_model_table(fit, args, settings.ci_level)
            _write_table(table, args.outfile)
            if getattr(args, "model_out", None):
                _write_table(table, args.model_out)
            return
    _write_continuous_model_comparison(tree, observed, errors, args, settings, fit)
    from nwkit.asr_figure import write_continuous_asr_figure

    write_continuous_asr_figure(
        tree,
        observed,
        errors,
        posterior,
        trait_columns,
        args,
        settings,
        fit,
        regime_assignment,
    )
    from nwkit.asr_continuous_diagnostics import write_continuous_diagnostics

    write_continuous_diagnostics(
        tree,
        observed,
        errors,
        args,
        settings,
        fit,
        regime_assignment,
    )
    selected = [
        node for node in tree.traverse() if _should_output_node(node, observed, targets)
    ]
    if settings.model in {"MV-BM", "MV-OU", "MV-OU-DIAG", "MV-OU-FULL"}:
        from nwkit.multivariate_asr import (
            multivariate_covariance_table,
            multivariate_model_table,
            multivariate_output_table,
            write_multivariate_tree,
        )

        table = multivariate_output_table(
            tree,
            selected,
            observed,
            posterior,
            trait_columns,
            settings.ci_level,
            errors=errors,
        )
    else:
        table = continuous_output_table(
            tree,
            selected,
            observed,
            errors,
            posterior,
            trait=args.state_column,
            ci_level=settings.ci_level,
        )
    if settings.model == "BM" and fit.sigma2_estimated and fit.fit_status != "ok":
        sys.stderr.write(
            f"Continuous ASR: sigma2=0 ({fit.fit_status}); intervals condition on this rate "
            "and exclude rate-estimation uncertainty.\n"
        )
    elif (
        settings.model in {"MV-BM", "MV-OU", "MV-OU-DIAG", "MV-OU-FULL"}
        and fit.fit_status != "ok"
    ):
        sys.stderr.write(_multivariate_fit_status_message(settings.model, fit))
    elif settings.model in {
        "BMS",
        "BMS-DRIFT",
        "LAMBDA",
        "KAPPA",
        "DELTA",
        "OU",
        "OUM",
        "OUMA",
        "OUMV",
        "OUMVA",
        "EB",
        "ACDC",
        "BM-DRIFT",
    } and (fit.fit_status != "ok" or not fit.optimizer_success):
        sys.stderr.write(
            f"Continuous ASR: {settings.model} fit status={fit.fit_status}; intervals condition "
            "on fitted parameters and exclude parameter-estimation uncertainty.\n"
        )
    with staged_tree_outputs(args) as outputs:
        _write_table(table, outputs.outfile)
        if settings.model in {"MV-BM", "MV-OU", "MV-OU-DIAG", "MV-OU-FULL"} and getattr(
            args, "covariance_out", None
        ) not in (None, ""):
            _write_table(
                multivariate_covariance_table(tree, selected, posterior, trait_columns),
                args.covariance_out,
            )
        if getattr(args, "model_out", None) not in (None, ""):
            model_table = (
                multivariate_model_table(fit, args, settings.ci_level)
                if settings.model in {"MV-BM", "MV-OU", "MV-OU-DIAG", "MV-OU-FULL"}
                else continuous_model_table(fit, args, settings.ci_level)
            )
            if getattr(args, "replicate_observations", None):
                model_table["replicate_observations"] = args.replicate_observations
                model_table["replicate_log_constant"] = args._replicate_log_constant
            _write_table(model_table, outputs.model_out)
        if settings.model in {"MV-BM", "MV-OU", "MV-OU-DIAG", "MV-OU-FULL"}:
            write_multivariate_tree(
                tree,
                observed,
                posterior,
                trait_columns,
                outputs,
                settings.ci_level,
                errors=errors,
            )
        else:
            write_continuous_tree(
                tree, observed, errors, posterior, outputs, settings.ci_level
            )


def _write_continuous_model_comparison(
    tree, observed, errors, args, settings, primary_fit
):
    value = getattr(args, "compare_models", None)
    if value in (None, ""):
        return
    from nwkit.asr_comparison import model_comparison_table, summarize_fit
    from nwkit.continuous_asr import compute_bm_marginals
    from nwkit.nonstationary_continuous_asr import compute_bm_drift_marginals
    from nwkit.transformed_continuous_asr import compute_transformed_bm_marginals

    supported = {"BM", "LAMBDA", "KAPPA", "DELTA", "EB", "ACDC", "BM-DRIFT"}
    models = _comparison_model_names(value)
    unsupported = [model for model in models if model not in supported]
    if unsupported:
        raise ValueError(
            "Continuous flat-root ASR comparison currently supports BM, LAMBDA, "
            "KAPPA, DELTA, EB, ACDC, and BM-DRIFT; unsupported: "
            + ", ".join(unsupported)
        )
    if settings.root_prior != "flat":
        raise ValueError(
            "The requested ASR comparison uses flat-root integrated likelihoods; "
            "select a flat-root primary model."
        )
    summaries = []
    for model in models:
        if model == settings.model:
            candidate_fit = primary_fit
        elif model == "BM":
            _, candidate_fit = compute_bm_marginals(
                tree,
                observed,
                sigma2=getattr(args, "sigma2", None),
                standard_errors=errors,
                _tree_validated=True,
            )
        elif model == "BM-DRIFT":
            _, candidate_fit = compute_bm_drift_marginals(
                tree,
                observed,
                sigma2=getattr(args, "sigma2", None),
                standard_errors=errors,
                _tree_validated=True,
            )
        else:
            _, candidate_fit = compute_transformed_bm_marginals(
                tree,
                observed,
                model=model.lower(),
                sigma2=getattr(args, "sigma2", None),
                standard_errors=errors,
                _tree_validated=True,
            )
        if model != settings.model:
            from nwkit.continuous_observation import restore_replicate_likelihood

            candidate_fit = restore_replicate_likelihood(candidate_fit, args)
        summaries.append(summarize_fit(model, candidate_fit, trait_type="continuous"))
    _write_table(
        model_comparison_table(summaries),
        args.model_comparison_out,
    )


def _resolve_uniformization_context(
    rate_matrix, branch_length, contexts, explicit_context
):
    if explicit_context is not None:
        return explicit_context
    if contexts is not None:
        return contexts[branch_length]
    return _build_uniformization_context(rate_matrix, branch_length)


def _mk_transition_evaluator(matrix, time_multiplier=1.0):
    num_states = matrix.shape[0]
    er_rate = _get_er_rate_from_matrix(matrix)
    if er_rate is None:
        prepared = _prepare_generator_exponential(matrix)

        def transition(length):
            return _transition_from_generator(matrix, length, prepared, time_multiplier)

        return transition
    if time_multiplier == 1.0:
        return lambda length: _er_transition_matrix(length, er_rate, num_states)

    rate, rate_exponent = math.frexp(er_rate)

    def scaled_transition(length):
        time, time_exponent = _mk_scaled_time(length, time_multiplier)
        try:
            elapsed_rate = math.ldexp(time * rate, time_exponent + rate_exponent)
        except OverflowError:
            elapsed_rate = math.inf
        return _er_transition_from_elapsed_rate(elapsed_rate, num_states)

    return scaled_transition


def _mixture_category_transitions(tree, matrix, rate, branches):
    with np.errstate(over="ignore", under="ignore"):
        scaled = matrix * rate
    # Keep the time multiplier in binary components if scaling the generator
    # would round a positive rate to a subnormal value or to infinity.
    if np.isfinite(scaled).all() and not np.any(
        (matrix > 0.0) & (scaled < np.finfo(float).tiny)
    ):
        return _transition_matrices_for_tree(tree, scaled, prepared_branches=branches)
    return _transition_matrices_for_tree(
        tree, matrix, prepared_branches=branches, time_multiplier=float(rate)
    )
