"""Evolutionary covariance models shared by PGLS and contrast workflows."""

import math
from dataclasses import dataclass
from typing import Any, Callable

import numpy as np
import pandas as pd

from nwkit._kernels import propagate_affine
from nwkit.clade_index import preorder_lca_table
from nwkit.compiled_tree import CompiledTree
from nwkit.gaussian_tree import (
    GaussianRootPrior,
    GaussianTreeProcess,
    _fill_shared_covariance,
    brownian_transition,
    exponential_rate_edge_variance,
    ou_branch_transition,
    ou_stationary_variance,
)
from nwkit.model_specs import (
    CONTRAST_EVOLUTION_MODELS as CONTRAST_EVOLUTION_MODELS,
)
from nwkit.model_specs import (
    EVOLUTION_MODEL_SPECS as EVOLUTION_MODEL_SPECS,
)
from nwkit.model_specs import (
    EVOLUTION_MODELS as EVOLUTION_MODELS,
)
from nwkit.model_specs import (
    PARAMETERIZED_EVOLUTION_MODELS as PARAMETERIZED_EVOLUTION_MODELS,
)
from nwkit.model_specs import (
    EvolutionModelSpec as EvolutionModelSpec,
)
from nwkit.model_specs import (
    evolution_model_spec as evolution_model_spec,
)
from nwkit.sparse_laplace import SparseCovarianceModel
from nwkit.util import read_input_text, read_tsv_frame


@dataclass(frozen=True)
class EvolutionaryCovarianceFactory:
    """Dense and sparse views of one tree-based evolutionary covariance."""

    tree: Any
    leaf_names: tuple[str, ...]
    model: str = "brownian"
    branch_length: str = "original"
    custom_covariance: Any = None

    def __call__(self, parameter: float | None) -> np.ndarray:
        return build_evolutionary_covariance(
            self.tree,
            self.leaf_names,
            model=self.model,
            parameter=parameter,
            branch_length=self.branch_length,
            custom_covariance=self.custom_covariance,
        )

    def sparse_model(self, parameter: float | None) -> SparseCovarianceModel | None:
        if self.model == "custom":
            return None
        return build_sparse_evolutionary_model(
            self.tree,
            self.leaf_names,
            model=self.model,
            parameter=parameter,
            branch_length=self.branch_length,
        )

    def process(
        self,
        parameter: float | None,
        *,
        root_mode: str = "fixed",
        root_mean: float = 0.0,
        root_variance: float | None = None,
    ) -> GaussianTreeProcess:
        """Return the shared branch-process representation behind this factory."""

        if self.model == "custom":
            raise ValueError("Custom covariance has no tree-process representation.")
        return build_evolutionary_process(
            self.tree,
            model=self.model,
            parameter=parameter,
            branch_length=self.branch_length,
            root_mode=root_mode,
            root_mean=root_mean,
            root_variance=root_variance,
        )


def _base_edge_lengths(
    tree, branch_length: str, *, allow_zero: bool = False
) -> dict[Any, float]:
    if branch_length not in {"original", "unit"}:
        raise ValueError("Unsupported branch-length mode: {}.".format(branch_length))
    return {
        node: _base_edge_length(node, branch_length, allow_zero)
        for node in tree.traverse()
    }


def _base_edge_length(node, branch_length, allow_zero):
    if node.is_root:
        return 0.0
    if branch_length == "unit":
        return 1.0
    try:
        value = float(node.dist)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("Tree branch lengths must be numeric.") from exc
    invalid = not math.isfinite(value) or value < 0.0
    if invalid or (value == 0.0 and not allow_zero):
        raise ValueError(
            "Evolutionary models require {} finite non-root branch lengths; "
            "use unit branch lengths to ignore input lengths.".format(
                "non-negative" if allow_zero else "positive"
            )
        )
    return value


def _depths_from_edges(tree, edge_lengths: dict[Any, float]) -> dict[Any, float]:
    depths: dict[Any, float] = {}
    for node in tree.traverse(strategy="preorder"):
        if node.is_root:
            depths[node] = 0.0
        else:
            depths[node] = depths[node.up] + edge_lengths[node]
    return depths


def tree_depths(
    tree, branch_length: str = "original", *, allow_zero: bool = False
) -> dict[Any, float]:
    """Return root-to-node depths under original or unit branch lengths."""
    return _depths_from_edges(
        tree, _base_edge_lengths(tree, branch_length, allow_zero=allow_zero)
    )


def _tree_height(tree, depths: dict[Any, float]) -> float:
    return _positive_tree_height(max(depths[leaf] for leaf in tree.leaves()))


def _positive_tree_height(height: float) -> float:
    if not math.isfinite(height) or height <= 0.0:
        raise ValueError("The evolutionary-model tree must have positive depth.")
    return float(height)


def _require_ultrametric(tree, depths: dict[Any, float], model: str) -> float:
    tip_depths = np.asarray([depths[leaf] for leaf in tree.leaves()], dtype=float)
    height = _positive_tree_height(float(tip_depths.max()))
    tolerance = max(1e-8, np.finfo(float).eps * max(100, len(tip_depths)))
    if (height - float(tip_depths.min())) / height > tolerance:
        raise ValueError(
            "Evolutionary model '{}' requires an ultrametric tree.".format(model)
        )
    return height


def validate_evolution_parameter(model: str, parameter: float | None) -> float | None:
    spec = evolution_model_spec(model)
    if spec.parameter_name is None:
        if parameter is not None:
            raise ValueError(
                "Evolutionary model '{}' does not take a parameter.".format(model)
            )
        return None
    if parameter is None:
        raise ValueError(
            "Evolutionary model '{}' requires parameter '{}'.".format(
                model, spec.parameter_name
            )
        )
    if isinstance(parameter, (bool, np.bool_)):
        raise ValueError("Evolutionary-model parameters must be numeric, not boolean.")
    try:
        value = float(parameter)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("Evolutionary-model parameters must be numeric.") from exc
    if not math.isfinite(value):
        raise ValueError("Evolutionary-model parameters must be finite.")
    if model == "lambda" and not 0.0 <= value <= 1.0:
        raise ValueError("Pagel's lambda must be between zero and one.")
    if model == "ou" and value <= 0.0:
        raise ValueError("OU alpha must be positive.")
    if model == "kappa" and value < 0.0:
        raise ValueError("Pagel's kappa must be non-negative.")
    if model == "delta" and value <= 0.0:
        raise ValueError("Pagel's delta must be positive.")
    if model == "eb" and value > 0.0:
        raise ValueError(
            "Early-burst rate change must be non-positive; use ACDC for acceleration."
        )
    return value


def _ou_contrast_variance(length, remaining_time, alpha):
    if length == 0.0:
        return 0.0
    exponent = 2.0 * (alpha * length)
    if exponent == 0.0:
        innovation = length
    elif exponent < 1.0:
        innovation = length * (-math.expm1(-exponent) / exponent)
    else:
        innovation = ou_stationary_variance(alpha, 1.0) * -math.expm1(-exponent)
    attenuation = 2.0 * (alpha * remaining_time)
    if attenuation > 700.0 and innovation > 0.0:
        return math.exp(math.log(innovation) - attenuation)
    return innovation * math.exp(-attenuation)


def transformed_edge_variances(
    tree,
    *,
    model: str = "brownian",
    parameter: float | None = None,
    branch_length: str = "original",
    allow_zero: bool = False,
) -> dict[Any, float]:
    """Return Brownian edge variances equivalent to a supported model."""
    if branch_length not in {"original", "unit"}:
        raise ValueError("Unsupported branch-length mode: {}.".format(branch_length))
    spec = evolution_model_spec(model)
    if not spec.contrast_supported:
        raise ValueError(
            "Evolutionary model '{}' cannot be represented by local contrasts.".format(
                model
            )
        )
    parameter = validate_evolution_parameter(model, parameter)
    if model == "independent":
        return {
            node: 0.0 if node.is_root or not node.is_leaf else 1.0
            for node in tree.traverse()
        }
    transform = _prepare_edge_variance_transform(
        tree, model, branch_length=branch_length, allow_zero=allow_zero
    )
    return transform(parameter)


def _prepare_edge_variance_transform(
    tree, model, *, branch_length="original", allow_zero=False
):
    """Prepare the geometry shared by valid candidates of one time transform."""
    base_edges = _base_edge_lengths(tree, branch_length, allow_zero=allow_zero)
    if model == "brownian":
        return lambda parameter: base_edges
    if model == "kappa":
        return lambda parameter: _kappa_edge_variances(base_edges, parameter)
    base_depths = _depths_from_edges(tree, base_edges)
    if model == "lambda":
        return lambda parameter: _lambda_edge_variances(
            base_edges, base_depths, parameter
        )
    if model in {"eb", "acdc"}:
        return lambda parameter: _exponential_edge_variances(
            base_edges, base_depths, parameter
        )
    height = _require_ultrametric(tree, base_depths, model)
    if model == "ou":
        # Project each branch innovation to the common sampling time.
        return lambda parameter: {
            node: _ou_contrast_variance(length, height - base_depths[node], parameter)
            for node, length in base_edges.items()
        }
    return lambda parameter: _delta_edge_variances(
        parameter, base_depths, base_edges, height
    )


def _exponential_edge_variances(base_edges, base_depths, parameter):
    return {
        node: 0.0
        if node.is_root
        else exponential_rate_edge_variance(base_depths[node.up], length, parameter)
        for node, length in base_edges.items()
    }


def _kappa_edge_variances(base_edges, parameter):
    try:
        edges = {
            node: 0.0 if length == 0.0 else length**parameter
            for node, length in base_edges.items()
        }
    except OverflowError as exc:
        raise ValueError(
            "Pagel's kappa produces non-finite transformed branches."
        ) from exc
    if not all(math.isfinite(value) for value in edges.values()):
        raise ValueError("Pagel's kappa produces non-finite transformed branches.")
    return edges


def _lambda_edge_variances(base_edges, base_depths, parameter):
    transformed = {}
    for node, length in base_edges.items():
        if node.is_root:
            transformed[node] = 0.0
        elif node.is_leaf:
            transformed[node] = length + (1.0 - parameter) * base_depths[node.up]
        else:
            transformed[node] = parameter * length
    return transformed


def _delta_edge_variance(parent_depth, length, height, parameter):
    if length == 0.0 or parameter == 1.0:
        return length
    child_depth = parent_depth + length
    separation = math.inf
    if parent_depth == 0.0:
        fraction = 1.0
    else:
        relative_length = length / parent_depth
        if relative_length == 0.0:
            # The derivative is accurate to floating-point precision here.
            return math.exp(
                math.log(length)
                + math.log(parameter)
                + (parameter - 1.0) * (math.log(parent_depth) - math.log(height))
            )
        separation = (
            math.log1p(relative_length)
            if math.isfinite(relative_length)
            else math.log(child_depth) - math.log(parent_depth)
        )
        fraction = -math.expm1(-parameter * separation)
    ratio = child_depth / height
    if ratio > 0.0 and fraction > 0.0:
        powered = ratio**parameter
        if powered >= 2.0**-1022:
            return height * powered * fraction
    log_fraction = (
        math.log(fraction)
        if fraction > 0.0
        else math.log(parameter) + math.log(separation)
    )
    return math.exp(
        math.log(height)
        + parameter * (math.log(child_depth) - math.log(height))
        + log_fraction
    )


def _scaled_delta_relative_length(length, depth, parameter):
    fraction = length / depth
    if fraction >= 2.0**-1022:
        separation = (
            math.log1p(fraction)
            if math.isfinite(fraction)
            else math.log(length) - math.log(depth)
        )
        return parameter * separation
    # log1p(x) is x to relative precision here. Retain its product with
    # delta before the relative branch length is rounded to a subnormal.
    mantissa, exponent = math.frexp(length)
    scale, scale_exponent = math.frexp(parameter)
    base, base_exponent = math.frexp(depth)
    return math.ldexp(
        mantissa * scale / base, exponent + scale_exponent - base_exponent
    )


def _large_delta_edge_variance(parent, length, height, parameter):
    child = parent + length
    if not math.isfinite(child):
        raise ValueError("A delta branch depth exceeds floating-point range.")
    if child >= 0.5 * height:
        # Subtract the parent before the branch length. This preserves a
        # difference below one ULP of the child depth before multiplying by delta.
        depth_offset = (parent - height) + length
        power = (
            -_scaled_delta_relative_length(-depth_offset, child, parameter)
            if depth_offset < 0.0
            else _scaled_delta_relative_length(depth_offset, height, parameter)
        )
    else:
        ratio = child / height
        power = parameter * (
            math.log(ratio) if ratio > 0.0 else math.log(child) - math.log(height)
        )
    scaled_separation = (
        math.inf
        if parent == 0.0
        else _scaled_delta_relative_length(length, parent, parameter)
    )
    fraction = -math.expm1(-scaled_separation)
    if fraction == 0.0:
        log_fraction = math.log(length) + math.log(parameter) - math.log(parent)
        return math.exp(math.log(height) + power + log_fraction)
    if abs(power) <= 700.0 and fraction >= 2.0**-1022:
        transformed_depth = height * math.exp(power)
        if math.isfinite(transformed_depth):
            return transformed_depth * fraction
    return math.exp(math.log(height) + power + math.log(fraction))


def _delta_edge_variances(parameter, base_depths, base_edges, height):
    # Above this scale a single ULP of depth changes the exponent by more
    # than roughly 2e-10. Keep the short edge in the calculation explicitly.
    edge_variance = (
        _large_delta_edge_variance if parameter > 2.0**20 else _delta_edge_variance
    )
    return {
        node: 0.0
        if node.is_root or length == 0.0
        else edge_variance(base_depths[node.up], length, height, parameter)
        for node, length in base_edges.items()
    }


def validate_custom_covariance(matrix, leaf_names) -> np.ndarray:
    leaf_names = [str(name) for name in leaf_names]
    if isinstance(matrix, pd.DataFrame):
        matrix = matrix.copy()
        matrix.index = matrix.index.map(str)
        matrix.columns = matrix.columns.map(str)
        if matrix.index.duplicated().any() or matrix.columns.duplicated().any():
            raise ValueError("Custom covariance contains duplicated species names.")
        missing_rows = sorted(set(leaf_names) - set(matrix.index))
        missing_columns = sorted(set(leaf_names) - set(matrix.columns))
        extra_rows = sorted(set(matrix.index) - set(leaf_names))
        extra_columns = sorted(set(matrix.columns) - set(leaf_names))
        if missing_rows or missing_columns or extra_rows or extra_columns:
            raise ValueError(
                "Custom covariance species must exactly match tree tips "
                "(missing rows={}; missing columns={}; extra rows={}; extra columns={}).".format(
                    ",".join(missing_rows),
                    ",".join(missing_columns),
                    ",".join(extra_rows),
                    ",".join(extra_columns),
                )
            )
        matrix = matrix.loc[leaf_names, leaf_names]
    try:
        values = (
            matrix.to_numpy(dtype=float)
            if isinstance(matrix, pd.DataFrame)
            else np.asarray(matrix, dtype=float)
        )
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("Custom covariance must contain numeric values.") from exc
    if values.shape != (len(leaf_names), len(leaf_names)):
        raise ValueError("Custom covariance has the wrong dimensions.")
    if not np.isfinite(values).all():
        raise ValueError("Custom covariance must contain finite values.")
    _, exponent = math.frexp(float(np.max(np.abs(values))))
    normalized = np.ldexp(values, -exponent)
    tolerance = np.finfo(float).eps * max(100, len(values))
    if float(np.max(np.abs(normalized - normalized.T))) > tolerance:
        raise ValueError("Custom covariance must be symmetric.")
    symmetric = np.where(values == values.T, values, 0.5 * values + 0.5 * values.T)
    _require_positive_custom_covariance(symmetric)
    return symmetric


def _require_positive_custom_covariance(symmetric):
    diagonals = np.diag(symmetric)
    standard_deviations = np.sqrt(np.maximum(diagonals, 0.0))
    if np.any(standard_deviations == 0.0):
        raise ValueError("Custom covariance must be positive definite.")
    larger = np.maximum(standard_deviations[:, None], standard_deviations)
    smaller = np.minimum(standard_deviations[:, None], standard_deviations)
    with np.errstate(over="ignore"):
        correlation = (symmetric / larger) / smaller
    if not np.isfinite(correlation).all():
        raise ValueError("Custom covariance must be positive definite.")
    try:
        np.linalg.cholesky(correlation)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Custom covariance must be positive definite.") from exc


def read_custom_covariance(path: str, leaf_names) -> np.ndarray:
    text = read_input_text(path)
    if text.strip() == "":
        raise ValueError("'--evolution-covariance' is empty.")
    dataframe = read_tsv_frame(text, dtype=str, option_name="'--evolution-covariance'")
    if dataframe.columns[0] != "leaf_name":
        raise ValueError(
            "'--evolution-covariance' must be a wide TSV whose first column is 'leaf_name'."
        )
    if dataframe["leaf_name"].duplicated().any():
        raise ValueError("'--evolution-covariance' contains duplicated leaf_name rows.")
    dataframe = dataframe.set_index("leaf_name")
    try:
        numeric = dataframe.apply(pd.to_numeric, errors="raise")
    except (TypeError, ValueError) as exc:
        raise ValueError("'--evolution-covariance' values must be numeric.") from exc
    return validate_custom_covariance(numeric, leaf_names)


def build_evolutionary_process(
    tree,
    *,
    model: str = "brownian",
    parameter: float | None = None,
    branch_length: str = "original",
    root_mode: str = "fixed",
    root_mean: float = 0.0,
    root_variance: float | None = None,
    variance_scale: float = 1.0,
    allow_zero: bool = False,
) -> GaussianTreeProcess:
    """Build the shared linear-Gaussian branch process for one tree model.

    Regression normally requests a fixed root and subsequently profiles its
    fixed-effect mean.  Continuous ASR can instead request a flat Brownian root
    or the stationary OU root.  ``variance_scale`` remains in original process
    units; covariance consumers may normalize only when they explicitly ask.
    """

    if branch_length not in {"original", "unit"}:
        raise ValueError("Unsupported branch-length mode: {}.".format(branch_length))
    if model == "custom":
        raise ValueError("Custom covariance has no tree-process representation.")
    parameter = validate_evolution_parameter(model, parameter)
    root_mean = float(root_mean)
    if not math.isfinite(root_mean):
        raise ValueError("Gaussian process root means must be finite.")

    if model == "ou":
        assert parameter is not None
        lengths = _base_edge_lengths(tree, branch_length, allow_zero=allow_zero)
        transitions = {}
        stationary_variance = (
            ou_stationary_variance(parameter, 1.0)
            if root_mode == "stationary"
            else None
        )
        for node, length in lengths.items():
            if not node.is_root:
                transitions[node] = ou_branch_transition(
                    length, parameter, 1.0, root_mean
                )
    else:
        edge_variances = transformed_edge_variances(
            tree,
            model=model,
            parameter=parameter,
            branch_length=branch_length,
            allow_zero=allow_zero,
        )
        transitions = {
            node: brownian_transition(edge_variances[node])
            for node in tree.traverse()
            if not node.is_root
        }
        stationary_variance = None

    if root_mode == "fixed":
        if root_variance not in {None, 0}:
            raise ValueError("A fixed Gaussian root cannot take root_variance.")
        root = GaussianRootPrior("fixed", root_mean, 0.0)
    elif root_mode == "flat":
        if root_variance is not None:
            raise ValueError("A flat Gaussian root cannot take root_variance.")
        root = GaussianRootPrior("flat", root_mean, None)
    elif root_mode == "stationary":
        if model != "ou":
            raise ValueError("A stationary root is currently defined only for OU.")
        if root_variance is not None:
            raise ValueError(
                "OU stationary root variance is determined by alpha and sigma2."
            )
        assert stationary_variance is not None
        root = GaussianRootPrior("stationary", root_mean, stationary_variance)
    elif root_mode == "gaussian":
        if root_variance is None:
            raise ValueError("A Gaussian root requires root_variance.")
        root = GaussianRootPrior("gaussian", root_mean, root_variance)
    else:
        raise ValueError("Unsupported Gaussian root-prior mode: {}.".format(root_mode))

    process = GaussianTreeProcess(
        tree=tree,
        transitions=transitions,
        root=root,
        model=model,
        parameter=parameter,
    )
    return process if variance_scale == 1.0 else process.scaled_variance(variance_scale)


def build_evolutionary_covariance(
    tree,
    leaf_names,
    *,
    model: str = "brownian",
    parameter: float | None = None,
    branch_length: str = "original",
    custom_covariance=None,
) -> np.ndarray:
    """Build a positive-definite tip covariance in the requested tip order."""
    if branch_length not in {"original", "unit"}:
        raise ValueError("Unsupported branch-length mode: {}.".format(branch_length))
    spec = evolution_model_spec(model)
    leaf_names = [str(name) for name in leaf_names]
    leaf_by_name = {str(leaf.name): leaf for leaf in tree.leaves()}
    missing = sorted(set(leaf_names) - set(leaf_by_name))
    if missing:
        raise ValueError(
            "Evolutionary covariance requested absent tree tips: {}.".format(
                ", ".join(missing)
            )
        )
    if model == "custom":
        if custom_covariance is None:
            raise ValueError("Custom evolution model requires a covariance matrix.")
        return validate_custom_covariance(custom_covariance, leaf_names)
    if custom_covariance is not None:
        raise ValueError("A custom covariance is only valid with model 'custom'.")
    process = build_evolutionary_process(
        tree,
        model=model,
        parameter=parameter,
        branch_length=branch_length,
        root_mode="fixed",
    )
    return _checked_tip_covariance(process.tip_covariance(leaf_names), spec.name)


def _checked_tip_covariance(covariance, model):
    try:
        np.linalg.cholesky(covariance)
    except np.linalg.LinAlgError as exc:
        raise ValueError(
            "Evolutionary model '{}' produced a non-positive-definite covariance matrix.".format(
                model
            )
        ) from exc
    return covariance


def _transformed_covariance_builder(tree, leaf_names, model, branch_length):
    """Reuse preorder and ancestor indices for fixed-root Brownian transforms."""
    compiled = CompiledTree.from_tree(tree)
    names = [str(name) for name in leaf_names]
    missing = sorted(set(names) - compiled.leaf_index_by_name.keys())
    if missing:
        raise ValueError(
            "Evolutionary covariance requested absent tree tips: " + ", ".join(missing)
        )
    if len(set(names)) != len(names):
        raise ValueError("Gaussian covariance requested duplicated tree-tip names.")
    requested = np.array(
        [compiled.leaf_index_by_name[name] for name in names], dtype=np.intp
    )
    table = preorder_lca_table(compiled.parents)
    transform = _prepare_edge_variance_transform(
        tree, model, branch_length=branch_length
    )
    parents = np.asarray(compiled.parents, dtype=np.intp)
    slopes = np.ones(len(parents))

    def covariance_at(parameter):
        edges = transform(validate_evolution_parameter(model, parameter))
        variances = np.fromiter(
            map(edges.__getitem__, compiled.nodes), float, len(parents)
        )
        if np.any(variances < 0):
            raise ValueError("Negative Gaussian innovation variance.")
        # Unit slopes make each node variance the sum on its root path.
        propagate_affine(parents, slopes, variances, 1)
        if not np.isfinite(variances).all():
            raise ValueError("Gaussian covariance exceeds floating-point range.")
        covariance = np.empty((len(requested), len(requested)))
        _fill_shared_covariance(covariance, requested, table, variances)
        return _checked_tip_covariance(covariance, model)

    return covariance_at


def evolutionary_covariance_factory(
    tree,
    leaf_names,
    *,
    model: str = "brownian",
    branch_length: str = "original",
    custom_covariance=None,
) -> EvolutionaryCovarianceFactory:
    """Return a covariance factory exposing dense and sparse representations."""
    return EvolutionaryCovarianceFactory(
        tree=tree,
        leaf_names=tuple(str(name) for name in leaf_names),
        model=model,
        branch_length=branch_length,
        custom_covariance=custom_covariance,
    )


def build_sparse_evolutionary_model(
    tree,
    leaf_names,
    *,
    model: str = "brownian",
    parameter: float | None = None,
    branch_length: str = "original",
) -> SparseCovarianceModel:
    """Build an O(nodes)-storage latent GMRF for a tip covariance."""
    if model == "custom":
        raise ValueError("Custom evolutionary covariance has no sparse tree model.")
    names = tuple(str(name) for name in leaf_names)
    process = build_evolutionary_process(
        tree,
        model=model,
        parameter=parameter,
        branch_length=branch_length,
        root_mode="fixed",
    )
    try:
        return process.sparse_tip_model(names, normalize=True)
    except ValueError as exc:
        message = str(exc)
        prefix = "Gaussian covariance requested absent tree tips:"
        if message.startswith(prefix):
            raise ValueError(
                message.replace(
                    prefix,
                    "Sparse evolutionary covariance requested absent tree tips:",
                    1,
                )
            ) from exc
        raise


def optimization_parameterization(
    tree,
    model: str,
    *,
    branch_length: str = "original",
    allow_zero: bool = False,
) -> tuple[tuple[float, float], Callable[[float], float]]:
    """Return bounded optimizer coordinates and their decoder."""
    spec = evolution_model_spec(model)
    if spec.parameter_name is None:
        raise ValueError(
            "Evolutionary model '{}' has no shape parameter.".format(model)
        )
    depths = tree_depths(tree, branch_length, allow_zero=allow_zero)
    height = _tree_height(tree, depths)
    if model == "lambda":
        return (0.0, 1.0), float
    if model == "kappa":
        return (0.0, 3.0), float
    if model == "eb":
        return (-_finite_rate_bound(50.0, height), 0.0), float
    if model == "acdc":
        limit = _finite_rate_bound(50.0, height)
        return (-limit, limit), float
    if model == "ou":
        return _ou_rate_parameterization(height)
    if model == "delta":
        return (math.log(1e-4), math.log(1e4)), math.exp
    raise ValueError("No optimizer parameterization for model '{}'.".format(model))


def _finite_rate_bound(numerator, height):
    return min(
        float(np.finfo(float).max), max(math.ulp(0.0), float(numerator) / height)
    )


def _ou_rate_parameterization(height):
    bounds = (
        math.log(_finite_rate_bound(1e-6, height)),
        math.log(_finite_rate_bound(1e3, height)),
    )
    if bounds[0] >= bounds[1]:
        raise ValueError("The OU rate bounds exceed floating-point range.")
    return bounds, math.exp


def encoded_evolution_parameter(model: str, parameter: float) -> float:
    if model in {"ou", "delta"}:
        return math.log(parameter)
    return parameter


def _encoded_boundary_bounds(
    tree,
    model,
    branch_length,
    allow_zero,
    parameter_bounds,
):
    if parameter_bounds is None:
        return optimization_parameterization(
            tree,
            model,
            branch_length=branch_length,
            allow_zero=allow_zero,
        )[0]
    lower, upper = parameter_bounds
    lower = validate_evolution_parameter(model, lower)
    upper = validate_evolution_parameter(model, upper)
    assert lower is not None and upper is not None
    encoded_bounds = (
        encoded_evolution_parameter(model, lower),
        encoded_evolution_parameter(model, upper),
    )
    bounds = min(encoded_bounds), max(encoded_bounds)
    if bounds[0] >= bounds[1]:
        raise ValueError("Evolution-parameter bounds must be increasing.")
    return bounds


def parameter_near_boundary(
    tree,
    model: str,
    parameter: float,
    *,
    branch_length: str = "original",
    allow_zero: bool = False,
    parameter_bounds: tuple[float, float] | None = None,
) -> bool:
    bounds = _encoded_boundary_bounds(
        tree, model, branch_length, allow_zero, parameter_bounds
    )
    encoded = encoded_evolution_parameter(model, parameter)
    if model in {"eb", "acdc"}:
        return _near_rate_change_boundary(encoded, bounds)
    return _near_encoded_boundary(encoded, bounds)


def _near_rate_change_boundary(encoded, bounds):
    # Rate-change parameters have units of inverse time. Compare relative
    # distances so a change of branch-length units preserves the warning.
    lower, upper = bounds
    if not math.isfinite(upper - lower):
        lower, upper, encoded = lower / 2.0, upper / 2.0, encoded / 2.0
    fraction = (encoded - lower) / (upper - lower)
    return fraction <= 1e-5 or fraction >= 1.0 - 1e-5


def _near_encoded_boundary(encoded, bounds):
    tolerance = max(1e-5, (bounds[1] - bounds[0]) * 1e-5)
    return encoded <= bounds[0] + tolerance or encoded >= bounds[1] - tolerance
