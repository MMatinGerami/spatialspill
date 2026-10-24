"""Clone (spatial patch) identification and a design-based null that keeps clones intact.

Why this exists. The stratified permutation null of :mod:`spatialspill.permutation` moves guide
labels between individual cells inside a stratum. That is the right null when guides are
delivered to cells independently. In every in vivo screen audited here they are not: cells
carrying the same target sit together far beyond the cell-level null, because a transduced cell
divides and its daughters stay next to it (and because delivery itself is patchy). A cell-level
null therefore generates draws whose exposure field is spatially scattered while the observed
exposure field is clumped. Clumped exposure plus spatially autocorrelated expression inflates
the variance of the observed statistic above the variance of the null draws, so the null is
anticonservative: this is the failure measured on non-targeting pseudo-targets (NOTEBOOK
2026-10-05) and on the simulator under clonal assignment.

Tile strata fix it by shrinking every comparison to a tile, which also removes most of the data.
The null here fixes it without removing data: the clone, not the cell, is the unit that received
a guide, so the null re-randomises which guide each clone carries and leaves each clone's
position, size and shape exactly as observed. Exposure is clumped in the null draws in the same
way as in the data. With few treated clusters, cluster-robust variances and the wild cluster
bootstrap are both unreliable and randomisation inference at the cluster level is the
recommended alternative (MacKinnon and Webb 2020, doi:10.1016/j.jeconom.2020.04.024).

A clone is a single-linkage connected component of same-label cells within a stratum at linkage
radius ``radius_um``. Components are built inside (sample, cell type) so the null preserves the
stratified design exactly, and the scheme nests the old one: at ``radius_um = 0`` every cell is
its own component and :func:`permute_clone_labels` reduces to a cell-level permutation.

Choosing the radius is not a free parameter. :func:`conditional_clustering_ratio` reports the
observed same-target adjacency divided by its expectation under the clone null; the radius is
chosen as the smallest one whose ratio is consistent with 1, i.e. the smallest spatial scale
that accounts for the clustering the data show (:func:`calibrate_radius`).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

UNASSIGNED = -1


def clone_components(
    xy: np.ndarray,
    labels: np.ndarray,
    strata: np.ndarray,
    radius_um: float,
    unassigned: tuple[str, ...] = ("none",),
) -> np.ndarray:
    """Component id per cell; cells with an unassigned label get ``UNASSIGNED``.

    Cells are in the same component when they share a stratum and a label and are joined by a
    chain of same-label cells each within ``radius_um`` of the next (single linkage). At
    ``radius_um <= 0`` every assigned cell is its own component.
    """
    xy = np.asarray(xy, dtype=float)
    labels = np.asarray(labels).astype(str)
    out = np.full(len(labels), UNASSIGNED, dtype=np.int64)
    assigned = ~np.isin(labels, unassigned)
    if not assigned.any():
        return out
    if radius_um <= 0:
        out[assigned] = np.arange(int(assigned.sum()))
        return out
    next_id = 0
    key = pd.Series(
        [f"{s}|{g}" for s, g in zip(strata[assigned], labels[assigned])], dtype="object"
    )
    idx_assigned = np.flatnonzero(assigned)
    for _, pos in key.groupby(key.to_numpy()).indices.items():
        idx = idx_assigned[pos]
        if len(idx) == 1:
            out[idx] = next_id
            next_id += 1
            continue
        tree = cKDTree(xy[idx])
        pairs = tree.query_pairs(radius_um, output_type="ndarray")
        if len(pairs) == 0:
            out[idx] = np.arange(next_id, next_id + len(idx))
            next_id += len(idx)
            continue
        A = sp.coo_matrix(
            (np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(idx), len(idx))
        )
        n_comp, comp = connected_components(A, directed=False)
        out[idx] = comp + next_id
        next_id += n_comp
    return out


def clone_table(
    labels: np.ndarray, strata: np.ndarray, components: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Per-component arrays ``(component_id, label, stratum, size)`` for assigned cells."""
    m = components != UNASSIGNED
    comp = components[m]
    order = np.argsort(comp, kind="stable")
    comp_s = comp[order]
    first = np.concatenate(([True], comp_s[1:] != comp_s[:-1]))
    ids = comp_s[first]
    lab = np.asarray(labels).astype(str)[m][order][first]
    st = np.asarray(strata)[m][order][first]
    size = np.diff(np.concatenate((np.flatnonzero(first), [len(comp_s)])))
    return ids, lab, st, size


def _size_bin(size: np.ndarray, n_bins: int = 4) -> np.ndarray:
    """Coarse size classes so a large clone never takes a label only small clones carried."""
    if len(size) == 0:
        return size
    uniq = np.unique(size)
    if len(uniq) <= n_bins:
        return np.searchsorted(uniq, size)
    # singletons are their own class; the rest split by quantile of log size
    out = np.zeros(len(size), dtype=int)
    big = size > 1
    if big.any():
        q = pd.qcut(np.log(size[big]), min(n_bins - 1, big.sum()), labels=False, duplicates="drop")
        out[big] = 1 + np.asarray(q, dtype=int)
    return out


def permute_clone_labels(
    labels: np.ndarray,
    strata: np.ndarray,
    components: np.ndarray,
    rng: np.random.Generator,
    size_match: bool = True,
    n_size_bins: int = 4,
) -> np.ndarray:
    """Re-randomise which guide each clone carries, keeping clone geometry fixed.

    Labels are permuted among components within a stratum (and within a size class when
    ``size_match``), then written back to every cell of the component. Unassigned cells keep
    their label, so the assigned / unassigned pattern, each clone's footprint and the per-stratum
    multiset of clone labels are all preserved.
    """
    ids, lab, st, size = clone_table(labels, strata, components)
    if len(ids) == 0:
        return np.asarray(labels).astype(str).copy()
    new_lab = lab.copy()
    bins = _size_bin(size, n_size_bins) if size_match else np.zeros(len(size), dtype=int)
    key = pd.Series([f"{a}|{b}" for a, b in zip(st, bins)], dtype="object")
    for _, pos in key.groupby(key.to_numpy()).indices.items():
        if len(pos) > 1:
            new_lab[pos] = lab[pos][rng.permutation(len(pos))]
    mapping = dict(zip(ids.tolist(), new_lab.tolist()))
    out = np.asarray(labels).astype(str).copy()
    m = components != UNASSIGNED
    out[m] = [mapping[c] for c in components[m].tolist()]
    return out


def same_label_edges(
    A: sp.spmatrix, labels: np.ndarray, exclude: tuple[str, ...] = ("none", "NTC")
) -> float:
    """Number of graph edges joining two cells with the same, non-excluded label."""
    r, c = A.nonzero()
    m = r < c
    lr, lc = np.asarray(labels).astype(str)[r[m]], np.asarray(labels).astype(str)[c[m]]
    keep = ~np.isin(lr, exclude) & ~np.isin(lc, exclude)
    return float(((lr == lc) & keep).sum())


def conditional_clustering_ratio(
    A: sp.spmatrix,
    labels: np.ndarray,
    strata: np.ndarray,
    components: np.ndarray,
    rng: np.random.Generator,
    n_perm: int = 50,
    exclude: tuple[str, ...] = ("none", "NTC"),
) -> dict[str, float]:
    """Observed same-label adjacency over its expectation under the clone null.

    A ratio near 1 means the clone structure at this linkage radius accounts for the observed
    clustering; a ratio well above 1 means clustering remains at a larger scale and the radius
    is too small. The interval is the 2.5 and 97.5 percentiles of the null.
    """
    obs = same_label_edges(A, labels, exclude)
    null = np.array(
        [
            same_label_edges(A, permute_clone_labels(labels, strata, components, rng), exclude)
            for _ in range(n_perm)
        ]
    )
    lo, hi = np.percentile(null, [2.5, 97.5])
    sd = float(null.std(ddof=1))
    return {
        "observed": obs,
        "null_mean": float(null.mean()),
        "ratio": float(obs / null.mean()) if null.mean() > 0 else float("nan"),
        "ratio_lo": float(obs / hi) if hi > 0 else float("nan"),
        "ratio_hi": float(obs / lo) if lo > 0 else float("nan"),
        "z": float((obs - null.mean()) / sd) if sd > 0 else float("nan"),
    }


def calibrate_radius(
    A: sp.spmatrix,
    xy: np.ndarray,
    labels: np.ndarray,
    strata: np.ndarray,
    radii: list[float],
    rng: np.random.Generator,
    n_perm: int = 50,
    tol: float = 1.0,
) -> tuple[float, pd.DataFrame]:
    """Smallest radius in ``radii`` whose conditional clustering ratio is not above 1.

    The rule is ``ratio_lo <= tol``: the observed same-label adjacency is no longer significantly
    above what the clone null at that radius produces, so the null accounts for the clustering the
    data show. Larger radii are not preferred: they keep the diagnostic satisfied but merge
    independent clones, which costs units and power. A ratio below 1 means the null produces more
    same-label adjacency than the data, which makes it conservative rather than anticonservative,
    so it is accepted. If no radius qualifies, the largest is returned and the table shows how far
    it got; the radius is a diagnostic choice and calibration is still checked on non-targeting
    pseudo-targets and on the simulator.
    """
    rows = []
    chosen = None
    for r in radii:
        comp = clone_components(xy, labels, strata, r)
        res = conditional_clustering_ratio(A, labels, strata, comp, rng, n_perm)
        n_comp = int((comp != UNASSIGNED).sum() and len(np.unique(comp[comp != UNASSIGNED])))
        rows.append({"radius_um": r, "n_clones": n_comp, **res})
        if chosen is None and res["ratio_lo"] <= tol:
            chosen = r
    table = pd.DataFrame(rows)
    return (chosen if chosen is not None else radii[-1]), table
