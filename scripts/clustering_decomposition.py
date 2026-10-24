"""Decompose same-target spatial clustering into guide-detection clustering and clonality.

The audit's clonality statistic (scripts/audit_datasets.py) compares the observed number of
graph edges joining two cells with the same target gene against a null that permutes target
labels among ALL cells within a stratum. That null randomises two things at once: which cells
carry the same target, and which cells carry a guide call at all. Guide detection is itself
spatially clustered (density, segmentation quality, delivery), so the ratio it produces is an
upper bound on same-target clustering rather than an estimate of it.

This script separates the two:

  null_all       permute target labels among all cells in the stratum (the audit's null)
  null_assigned  permute target labels among assigned cells only, holding the assigned /
                 unassigned pattern fixed (clonality given detection)

and reports, for each null, the observed/expected ratio of same-target edges, plus the
observed/expected ratio of assigned-assigned edges under null_all, which is the detection
clustering factor. ratio_all is approximately ratio_assigned times the detection factor.

Usage: uv run python scripts/clustering_decomposition.py --dataset perturb_fish
Writes results/<hash>/clustering_decomposition.{json,csv}.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from spatialspill.graphs import GraphConfig, build_graph
from spatialspill.loaders.registry import load_dataset
from spatialspill.permutation import permute_within_strata, strata_codes

DATASET_KWARGS: dict[str, dict] = {
    "perturb_multi": {"batches": ["4", "5", "8", "9", "10"], "max_cells_per_batch": 150_000},
}
# (Delaunay max edge um, knn) matched to scripts/audit_datasets.py SCALES
SCALES: dict[str, tuple[float, int]] = {
    "default": (50.0, 10),
    "perturb_map": (120.0, 6),
    "perturb_dbit": (1.5, 8),
    "perturb_dbit_xenium": (50.0, 10),
}
EXCLUDE = ("none", "NTC")


def edge_list(A) -> tuple[np.ndarray, np.ndarray]:
    r, c = A.nonzero()
    m = r < c
    return r[m], c[m]


def counts(r: np.ndarray, c: np.ndarray, labels: np.ndarray) -> tuple[float, float]:
    """(same-target edges, assigned-assigned edges) for a labelling."""
    lr, lc = labels[r], labels[c]
    ar = ~np.isin(lr, EXCLUDE)
    ac = ~np.isin(lc, EXCLUDE)
    both = ar & ac
    return float(((lr == lc) & both).sum()), float(both.sum())


def decompose(name: str, n_perm: int = 100, seed: int = 0) -> dict:
    adata = load_dataset(name, **DATASET_KWARGS.get(name, {}))
    max_edge, _knn = SCALES.get(name, SCALES["default"])
    build_graph(adata, GraphConfig(kind="delaunay", max_edge_um=max_edge))
    r, c = edge_list(adata.obsp["spatial_connectivities"])
    labels = adata.obs["target"].astype(str).to_numpy()
    strata = strata_codes(adata.obs, ("sample", "cell_type"))
    assigned = ~np.isin(labels, EXCLUDE)

    obs_same, obs_pairs = counts(r, c, labels)

    rng = np.random.default_rng(seed)
    all_same, all_pairs = [], []
    for _ in range(n_perm):
        s, p = counts(r, c, permute_within_strata(labels, strata, rng))
        all_same.append(s)
        all_pairs.append(p)

    # null_assigned: permute labels among assigned cells only, within strata
    idx = np.flatnonzero(assigned)
    sub_labels = labels[idx]
    sub_strata = strata[idx]
    rng = np.random.default_rng(seed + 1)
    asg_same = []
    for _ in range(n_perm):
        perm = labels.copy()
        perm[idx] = permute_within_strata(sub_labels, sub_strata, rng)
        asg_same.append(counts(r, c, perm)[0])

    all_same_a = np.array(all_same)
    all_pairs_a = np.array(all_pairs)
    asg_same_a = np.array(asg_same)

    def ratio_ci(obs: float, null: np.ndarray) -> dict:
        lo, hi = np.percentile(null, [2.5, 97.5])
        return {
            "observed": obs,
            "null_mean": float(null.mean()),
            "null_sd": float(null.std(ddof=1)),
            "ratio": float(obs / null.mean()) if null.mean() > 0 else None,
            "ratio_lo": float(obs / hi) if hi > 0 else None,
            "ratio_hi": float(obs / lo) if lo > 0 else None,
            "z": float((obs - null.mean()) / null.std(ddof=1)) if null.std(ddof=1) > 0 else None,
        }

    return {
        "dataset": name,
        "n_cells": int(adata.n_obs),
        "n_assigned": int(assigned.sum()),
        "guide_call_rate": float(assigned.mean()),
        "n_edges": len(r),
        "delaunay_max_edge": max_edge,
        "n_perm": n_perm,
        "same_target_vs_null_all": ratio_ci(obs_same, all_same_a),
        "same_target_vs_null_assigned": ratio_ci(obs_same, asg_same_a),
        "assigned_pairs_vs_null_all": ratio_ci(obs_pairs, all_pairs_a),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", nargs="+", required=True)
    ap.add_argument("--n-perm", type=int, default=100)
    ap.add_argument("--out", default="results/clustering_decomposition")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for name in args.dataset:
        rep = decompose(name, n_perm=args.n_perm)
        (out / f"{name}.json").write_text(json.dumps(rep, indent=2))
        rows.append(
            {
                "dataset": name,
                "guide_call_rate": round(rep["guide_call_rate"], 4),
                "ratio_null_all": rep["same_target_vs_null_all"]["ratio"],
                "ratio_null_assigned": rep["same_target_vs_null_assigned"]["ratio"],
                "ratio_assigned_lo": rep["same_target_vs_null_assigned"]["ratio_lo"],
                "ratio_assigned_hi": rep["same_target_vs_null_assigned"]["ratio_hi"],
                "detection_factor": rep["assigned_pairs_vs_null_all"]["ratio"],
            }
        )
        print(json.dumps(rows[-1], indent=2), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out / "summary.csv", index=False)
    print(df.to_markdown(index=False))


if __name__ == "__main__":
    main()
