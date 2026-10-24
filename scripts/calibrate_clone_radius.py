"""Pick the clone linkage radius from the data, not by hand.

For a grid of linkage radii, the same-label adjacency of the observed labelling is compared with
its expectation under the clone-level null at that radius (spatialspill.clones). The smallest
radius whose null interval covers the observed count is the smallest spatial scale that accounts
for the clustering the data show, and is the radius used by the E1 clone null.

Usage: uv run python scripts/calibrate_clone_radius.py --dataset perturb_fish
Writes results/clone_radius/<dataset>.{csv,json}.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from spatialspill.clones import UNASSIGNED, calibrate_radius, clone_components
from spatialspill.exposure import exposure_labels
from spatialspill.graphs import GraphConfig, build_graph
from spatialspill.loaders.registry import load_dataset
from spatialspill.permutation import strata_codes

DATASET_KWARGS: dict[str, dict] = {
    "perturb_multi": {"batches": ["4", "5", "8", "9", "10"], "max_cells_per_batch": 150_000},
}
MAX_EDGE = {"perturb_map": 120.0, "perturb_dbit": 1.5}
RADII = {
    "default": [0.0, 15.0, 25.0, 40.0, 60.0, 100.0, 150.0, 250.0, 400.0],
    "perturb_dbit": [0.0, 1.0, 1.5, 2.5, 4.0, 8.0],
    "perturb_map": [0.0, 110.0, 160.0, 250.0, 400.0, 600.0],
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", nargs="+", required=True)
    ap.add_argument("--n-perm", type=int, default=50)
    ap.add_argument("--out", default="results/clone_radius")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for name in a.dataset:
        adata = load_dataset(name, **DATASET_KWARGS.get(name, {}))
        build_graph(adata, GraphConfig(kind="delaunay", max_edge_um=MAX_EDGE.get(name, 50.0)))
        A = adata.obsp["spatial_connectivities"]
        labels = exposure_labels(adata.obs)
        strata = strata_codes(adata.obs, ("sample", "cell_type"))
        xy = np.asarray(adata.obsm["spatial"], dtype=float)
        radii = RADII.get(name, RADII["default"])
        chosen, table = calibrate_radius(
            A, xy, labels, strata, radii, np.random.default_rng(0), n_perm=a.n_perm
        )
        comp = clone_components(xy, labels, strata, chosen)
        n_clones = len(np.unique(comp[comp != UNASSIGNED]))
        n_assigned = int((comp != UNASSIGNED).sum())
        table.to_csv(out / f"{name}.csv", index=False)
        rep = {
            "dataset": name,
            "radii": radii,
            "chosen_radius_um": chosen,
            "n_clones_at_chosen": n_clones,
            "n_assigned_cells": n_assigned,
            "cells_per_clone": round(n_assigned / max(n_clones, 1), 3),
        }
        (out / f"{name}.json").write_text(json.dumps(rep, indent=2) + "\n")
        print(table.to_markdown(index=False), flush=True)
        print(json.dumps(rep, indent=2), flush=True)


if __name__ == "__main__":
    main()
