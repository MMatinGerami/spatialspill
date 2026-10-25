"""Treated / control group definitions shared by E1 to E3 (docs/estimands.md, Section 3)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from spatialspill.exposure import NTC_PREFIX, Exposure


@dataclass(frozen=True)
class GroupConfig:
    # "ntc": NTC cells are recipients/controls; "any_other_guide": any cell with a confirmed guide
    # other than the target (NTC or another targeting guide); "unperturbed": any cell without a
    # targeting guide (includes cells with no call; not recommended under clonal growth, ADR-003);
    # "recipient_type": cells of ``recipient_cell_type`` that carry no guide at all. The last one
    # is for cross-type spillover onto a population the library never reached (host T cells
    # around perturbed tumour cells in Perturb-FISH): such a recipient cannot be an undetected
    # sibling of its donor, so ADR-003 does not apply to it, but guide detection is spatially
    # clustered, so ``require_labelled_neighbour`` keeps only recipients and controls that have at
    # least one guide-carrying neighbour (of any guide) within D_max, matching that structure.
    control_policy: str = "ntc"
    clean_controls: bool = (
        True  # recipients/controls must have no other perturbed neighbour within D_max
    )
    recipient_cell_type: str | None = None
    require_labelled_neighbour: bool = False


def eligible_recipients(
    exp: Exposure,
    is_ntc: np.ndarray,
    is_perturbed: np.ndarray,
    cfg: GroupConfig,
    cell_type: np.ndarray | None = None,
) -> np.ndarray:
    if cfg.control_policy == "ntc":
        elig = is_ntc.copy()
    elif cfg.control_policy == "unperturbed":
        elig = ~is_perturbed
    elif cfg.control_policy == "any_other_guide":
        elig = is_ntc | is_perturbed  # own-target cells are removed per target below
    elif cfg.control_policy == "recipient_type":
        if cfg.recipient_cell_type is None or cell_type is None:
            raise ValueError(
                "control_policy='recipient_type' needs recipient_cell_type and cell_type"
            )
        elig = (np.asarray(cell_type).astype(str) == cfg.recipient_cell_type) & (
            np.asarray(exp.labels) == "none"
        )
    else:
        raise ValueError(cfg.control_policy)
    if cfg.require_labelled_neighbour:
        any_labelled = np.asarray(exp.total_count_matrix().sum(axis=1)).ravel() > 0
        elig = elig & any_labelled
    return elig


def group_masks(
    exp: Exposure,
    is_ntc: np.ndarray,
    is_perturbed: np.ndarray,
    cfg: GroupConfig,
    cell_type: np.ndarray | None = None,
) -> tuple[sp.csr_matrix, list[sp.csr_matrix], sp.csr_matrix]:
    """Indicator matrices (cells x targets).

    Returns ``(T_auto, [T_ring_b ...], C)`` where ``T_auto[:, k]`` marks cells perturbed with
    target k in an otherwise unexposed neighbourhood, ``T_ring_b[:, k]`` marks eligible recipients
    with target-k neighbours only in ring b, and ``C[:, k]`` marks eligible controls with no
    target-k neighbour (and, if ``clean_controls``, no perturbed neighbour at all).
    """
    n, K = exp.n_cells, len(exp.targets)
    labels = exp.labels
    Z = exp.label_matrix(labels)  # n x K: cell carries target k
    tot = exp.total_count_matrix()  # n x K: number of target-k neighbours within D_max
    any_pert = exp.any_perturbed_within  # n: number of perturbed neighbours (targeting guides)
    elig = eligible_recipients(exp, is_ntc, is_perturbed, cfg, cell_type)

    # neighbours perturbed with something other than target k
    is_pert_target = np.array(
        [exp.is_perturbed_label.get(t, False) for t in exp.targets], dtype=float
    )
    other_pert = any_pert[:, None] - tot.multiply(is_pert_target[None, :]).toarray()
    clean_other = other_pert <= 0 if cfg.clean_controls else np.ones((n, K), dtype=bool)

    tot_d = tot.toarray()
    T_auto = sp.csr_matrix(Z.multiply(sp.csr_matrix((tot_d == 0) & clean_other)))
    Z_d = Z.toarray() > 0
    C_d = elig[:, None] & (tot_d == 0) & clean_other & ~Z_d
    # NTC pseudo-targets: a cell carrying that very guide is not a control for itself
    for k, t in enumerate(exp.targets):
        if t.startswith(NTC_PREFIX):
            C_d[labels == t, k] = False
    C = sp.csr_matrix(C_d.astype(float))
    rings = []
    for b in range(exp.n_bins):
        cb = exp.counts[b].toarray()
        m = elig[:, None] & (cb >= 1) & (tot_d == cb) & clean_other & ~Z_d
        rings.append(sp.csr_matrix(m.astype(float)))
    return T_auto, rings, C
