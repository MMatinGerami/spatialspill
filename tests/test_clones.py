"""Clone identification and the clone-level randomisation null."""

from __future__ import annotations

import numpy as np
import pytest
import scipy.sparse as sp

from spatialspill.clones import (
    UNASSIGNED,
    calibrate_radius,
    clone_components,
    clone_table,
    conditional_clustering_ratio,
    permute_clone_labels,
    same_label_edges,
)


def two_clumps():
    xy = np.array([[0, 0], [1, 1], [2, 0], [100, 100], [101, 101], [102, 100], [50, 50]], float)
    labels = np.array(["A", "A", "A", "B", "B", "B", "none"])
    strata = np.zeros(len(labels), dtype=int)
    return xy, labels, strata


def test_components_group_by_label_and_distance():
    xy, labels, strata = two_clumps()
    comp = clone_components(xy, labels, strata, radius_um=5.0)
    assert comp[6] == UNASSIGNED
    assert len(set(comp[:3])) == 1
    assert len(set(comp[3:6])) == 1
    assert comp[0] != comp[3]


def test_zero_radius_gives_one_component_per_cell():
    xy, labels, strata = two_clumps()
    comp = clone_components(xy, labels, strata, radius_um=0.0)
    assigned = comp != UNASSIGNED
    assert len(set(comp[assigned])) == int(assigned.sum())


def test_same_label_cells_far_apart_are_separate_clones():
    xy = np.array([[0, 0], [1000, 1000]], float)
    labels = np.array(["A", "A"])
    comp = clone_components(xy, labels, np.zeros(2, dtype=int), radius_um=10.0)
    assert comp[0] != comp[1]


def test_strata_separate_clones():
    xy = np.array([[0, 0], [1, 0]], float)
    labels = np.array(["A", "A"])
    comp = clone_components(xy, labels, np.array([0, 1]), radius_um=10.0)
    assert comp[0] != comp[1]


def test_permutation_keeps_clones_intact_and_preserves_label_counts():
    xy, labels, strata = two_clumps()
    comp = clone_components(xy, labels, strata, radius_um=5.0)
    rng = np.random.default_rng(0)
    seen = set()
    for _ in range(40):
        perm = permute_clone_labels(labels, strata, comp, rng)
        # every cell of a clone carries the same label
        assert len(set(perm[:3])) == 1
        assert len(set(perm[3:6])) == 1
        # unassigned cells keep their label, counts are preserved
        assert perm[6] == "none"
        assert sorted(perm.tolist()) == sorted(labels.tolist())
        seen.add(tuple(perm))
    assert len(seen) > 1, "the null must actually move labels"


def test_permutation_at_zero_radius_moves_single_cells():
    xy, labels, strata = two_clumps()
    comp = clone_components(xy, labels, strata, radius_um=0.0)
    rng = np.random.default_rng(1)
    perms = {tuple(permute_clone_labels(labels, strata, comp, rng)) for _ in range(40)}
    assert len(perms) > 2


def test_clone_table_sizes():
    xy, labels, strata = two_clumps()
    comp = clone_components(xy, labels, strata, radius_um=5.0)
    ids, lab, _st, size = clone_table(labels, strata, comp)
    assert len(ids) == 2
    assert sorted(size.tolist()) == [3, 3]
    assert sorted(lab.tolist()) == ["A", "B"]


def test_clustering_ratio_detects_clumping_and_radius_removes_it():
    rng = np.random.default_rng(0)
    # 6 clumps of 5 same-label cells, clumps 300 um apart, cells about 5 um apart within a clump
    centres = np.array([[0, 0], [300, 0], [600, 0], [0, 300], [300, 300], [600, 300]], float)
    xy, labels = [], []
    for i, c in enumerate(centres):
        xy.append(c + rng.normal(0, 3, size=(5, 2)))
        labels += [f"G{i % 3}"] * 5
    xy = np.vstack(xy)
    labels = np.array(labels)
    strata = np.zeros(len(labels), dtype=int)
    # graph: join everything within 20 um, so only within-clump pairs are edges
    from scipy.spatial import cKDTree

    pairs = cKDTree(xy).query_pairs(20.0, output_type="ndarray")
    A = sp.coo_matrix(
        (np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(xy), len(xy))
    ).tocsr()
    assert same_label_edges(A, labels) > 0
    cell = conditional_clustering_ratio(
        A, labels, strata, clone_components(xy, labels, strata, 0.0), rng, n_perm=50
    )
    clone = conditional_clustering_ratio(
        A, labels, strata, clone_components(xy, labels, strata, 20.0), rng, n_perm=50
    )
    assert cell["ratio"] > 2.0, "cell-level null must under-predict clumped same-label adjacency"
    assert clone["ratio"] == pytest.approx(1.0, abs=1e-9), "clone null fixes within-clump edges"
    chosen, table = calibrate_radius(A, xy, labels, strata, [0.0, 20.0], rng, n_perm=30)
    assert chosen == 20.0
    assert len(table) == 2
