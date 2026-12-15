"""Conditional, per-family sensitivity profiles for a focal WGD.

All nuisance parameters are supplied, not optimized. Competing components
are mixed *before* ascertainment even for tip-specific missingness masks.
"""

from dataclasses import dataclass, replace

import numpy as np
from scipy.special import logsumexp

from nwkit.wgd_count_model import CountLikelihood, MultiplicationEvent


@dataclass(frozen=True)
class PulseProfile:
    family_log_likelihoods: np.ndarray
    state_error: float

    @property
    def log_likelihood(self):
        return float(self.family_log_likelihoods.sum())


def _clone(model, tree, groups, events):
    return CountLikelihood(
        tree,
        model.counts,
        detection=model.detection,
        rate_scales=model.rate_scales,
        branch_groups=groups,
        fixed_events=events,
        ascertainment=model.ascertainment,
        copy_number_cap=model.copy_number_cap,
        copy_number_cap_mode=model.copy_number_cap_mode,
    )


def _post_loss(model, rates, event, loss_factor):
    """Split the focal edge at the pulse; accelerate loss only below it."""
    t = model.tree
    i = event.node
    if not 0 < event.fraction < 1:
        raise ValueError("Post-WGD loss needs an interior event position.")

    def shift(j):
        return j + int(j >= i)

    def insert(seq, extra):
        return (*seq[:i], extra, *seq[i:])

    parents = insert(tuple(shift(p) for p in t.parents), t.parents[i])
    lengths = insert(t.lengths, t.lengths[i] * event.fraction)
    tree = replace(
        t,
        parents=(*parents[: i + 1], i, *parents[i + 2 :]),
        lengths=(
            *lengths[: i + 1],
            t.lengths[i] * (1 - event.fraction),
            *lengths[i + 2 :],
        ),
        tip_nodes=tuple(map(shift, t.tip_nodes)),
        branch_ids=insert(t.branch_ids, max(t.branch_ids) + 1),
        clade_ids=insert(t.clade_ids, "pre-event:" + t.clade_ids[i]),
    )
    groups = insert(model.branch_groups, model.branch_groups[i])
    groups = (*groups[: i + 1], model.num_groups, *groups[i + 2 :])
    fixed = tuple(replace(e, node=shift(e.node)) for e in model.fixed_events)
    new_rates = np.vstack((rates, rates[model.branch_groups[i]] * [1, loss_factor]))
    return _clone(model, tree, groups, fixed), new_rates, replace(event, fraction=1.0)


def _component(model, rates, mean, bound, event):
    # Conditional logs plus log selection recover log joint masses.
    conditional = model.family_log_likelihoods(rates, mean, bound, event)
    selection = logsumexp(
        np.stack(
            [
                model._selection_logs(rates, scale, mean, event)
                for scale in model.rate_scales
            ]
        ),
        axis=0,
    ) - np.log(len(model.rate_scales))
    return conditional, selection[model.pattern_index]


def pulse_profile(
    model: CountLikelihood,
    rates,
    root_mean,
    max_count,
    event: MultiplicationEvent,
    *,
    active_fraction=1.0,
    post_loss_factor=1.0,
    ssd_extra_rate=0.0,
    state_tolerance=1e-7,
):
    """Profile a pulse OR an SSD increase on a subset of families.

    Supply the other fitted pulses through model.fixed_events. event.retention
    is q in the active class. Set it to zero for the SSD-only competitor;
    ssd_extra_rate is an additive duplication rate before family rate scaling.
    The inactive fraction follows the original model without the focal pulse.
    """
    pars = [active_fraction, post_loss_factor, ssd_extra_rate, state_tolerance]
    if not np.all(np.isfinite(pars)) or not (
        0 < active_fraction <= 1
        and post_loss_factor > 0
        and ssd_extra_rate >= 0
        and state_tolerance > 0
    ):
        raise ValueError(
            "Invalid pulse profile weight, loss factor, SSD rate or tolerance."
        )
    if (
        not 0 < event.node < len(model.tree.parents)
        or model.tree.lengths[event.node] <= 0
        or event.node in model._fixed_by_node
    ):
        raise ValueError("Profile needs an unoccupied, positive-length focal branch.")
    if (ssd_extra_rate and event.retention) or (
        post_loss_factor != 1 and not event.retention
    ):
        raise ValueError(
            "Use either a retained pulse with optional post-loss, or SSD alone."
        )
    rates = np.asarray(rates, dtype=float)
    if (
        rates.shape != (model.num_groups, 2)
        or not np.all(np.isfinite(rates))
        or np.any(rates < 0)
    ):
        raise ValueError("Invalid profile background rates.")
    active = model
    adjusted = rates
    pulse = event
    if post_loss_factor != 1:
        active, adjusted, pulse = _post_loss(model, rates, event, post_loss_factor)
    if ssd_extra_rate:
        # Separating one edge must not change any sister in its rate group.
        groups = list(model.branch_groups)
        k = groups[event.node]
        adjusted = rates.copy()
        if groups[1:].count(k) > 1:
            groups[event.node] = len(rates)
            adjusted = np.vstack((rates, rates[k]))
            active = _clone(model, model.tree, tuple(groups), model.fixed_events)
        adjusted[groups[event.node], 0] += ssd_extra_rate

    def evaluate(bound):
        if active_fraction == 1:
            return active.family_log_likelihoods(adjusted, root_mean, bound, pulse)
        a, sa = _component(active, adjusted, root_mean, bound, pulse)
        b, sb = _component(model, rates, root_mean, bound, None)
        sa = sa + np.log(active_fraction)
        sb = sb + np.log1p(-active_fraction)
        return np.logaddexp(a + sa, b + sb) - np.logaddexp(sa, sb)

    logs = evaluate(max_count)
    doubled = evaluate(2 * max_count)
    if not (np.isfinite(logs).all() and np.isfinite(doubled).all()):
        raise ValueError("Nonfinite pulse profile probability.")
    error = float(np.max(np.abs(doubled - logs)))
    if error > state_tolerance:
        raise ValueError(
            f"Pulse profile state doubling error {error:g} exceeds tolerance."
        )
    return PulseProfile(logs, error)
