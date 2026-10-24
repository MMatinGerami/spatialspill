"""How many independent recipient units does a screen actually give per target?

The power analysis counts confirmed non-target recipient *cells* per target. If recipients sit in
clones, the cells inside one clone are not independent replicates: they share a niche, a
transduction event and a position. This script counts both, per (target, ring):

  n_recipients        eligible recipient cells, the number the power analysis used
  n_recipient_clones  distinct clones those recipients belong to, at the calibrated radius
  n_donor_clones      distinct clones of target-carrying cells that supply the exposure of those
                      recipients: the number of independent perturbation events the contrast rests
                      on, and the effective sample size of a design-based test
  design_effect       n_recipients / n_recipient_clones
  exposure_effect     n_recipients / n_donor_clones

The last one is the one that matters. Recipients of a ring-b contrast can be many and spread out
while the exposure they share comes from one or two clones; a test treating recipient cells as
independent replicates of the exposure then has an effective n of the donor clone count.

Usage: uv run python scripts/recipient_units.py --dataset perturb_fish --clone-radius 25
Writes results/recipient_units/<dataset>.{csv,json}.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from spatialspill.clones import UNASSIGNED, clone_components
from spatialspill.estimators.groups import GroupConfig, group_masks
from spatialspill.exposure import compute_exposure, exposure_labels
from spatialspill.graphs import GraphConfig, build_graph
from spatialspill.loaders.registry import load_dataset
from spatialspill.permutation import strata_codes

DATASET_KWARGS: dict[str, dict] = {
    "perturb_multi": {"batches": ["4", "5", "8", "9", "10"], "max_cells_per_batch": 150_000},
}
BINS = {"default": [0.0, 15.0, 30.0, 60.0], "perturb_dbit": [0.0, 1.5, 2.5, 3.5]}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", nargs="+", required=True)
    ap.add_argument("--clone-radius", type=float, default=25.0)
    ap.add_argument("--out", default="results/recipient_units")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    for name in a.dataset:
        adata = load_dataset(name, **DATASET_KWARGS.get(name, {}))
        build_graph(adata, GraphConfig(kind="delaunay", max_edge_um=50.0))
        bins = BINS.get(name, BINS["default"])
        exp = compute_exposure(adata, bins)
        labels = exposure_labels(adata.obs)
        strata = strata_codes(adata.obs, ("sample", "cell_type"))
        comp = clone_components(
            np.asarray(adata.obsm["spatial"], dtype=float), labels, strata, a.clone_radius
        )
        is_ntc = adata.obs["is_ntc"].to_numpy()
        is_pert = adata.obs["is_perturbed"].to_numpy()
        T_auto, rings, _C = group_masks(exp, is_ntc, is_pert, GroupConfig())

        def n_units(cl: np.ndarray) -> int:
            """Clones among these cells; a cell with no clone id counts as its own unit."""
            return int(len(np.unique(cl[cl != UNASSIGNED])) + int((cl == UNASSIGNED).sum()))

        rows = []
        for kind, M in [("autonomous", T_auto), *[(f"ring{b}", R) for b, R in enumerate(rings)]]:
            Mc = M.tocsc()
            for k, target in enumerate(exp.targets):
                idx = Mc.indices[Mc.indptr[k] : Mc.indptr[k + 1]]
                if len(idx) == 0:
                    continue
                n_cl = n_units(comp[idx])
                if kind == "autonomous":
                    # the treated cells are the donors
                    n_donor = n_cl
                else:
                    b = int(kind[4:])
                    donors = np.flatnonzero(labels == target)
                    if len(donors) == 0:
                        n_donor = 0
                    else:
                        sub = exp.rings[b][idx][:, donors]
                        touched = donors[np.unique(sub.nonzero()[1])]
                        n_donor = n_units(comp[touched])
                rows.append(
                    {
                        "dataset": name,
                        "kind": kind,
                        "target": target,
                        "is_ntc_pseudotarget": str(target).startswith("NTC:"),
                        "n_recipients": len(idx),
                        "n_recipient_clones": n_cl,
                        "n_donor_clones": n_donor,
                        "design_effect": round(len(idx) / max(n_cl, 1), 3),
                        "exposure_effect": round(len(idx) / max(n_donor, 1), 3),
                    }
                )
        df = pd.DataFrame(rows)
        df.to_csv(out / f"{name}.csv", index=False)
        real = df[~df["is_ntc_pseudotarget"]]
        summary = {
            "dataset": name,
            "clone_radius_um": a.clone_radius,
            "n_targets": int(real["target"].nunique()),
            "by_kind": {
                kind: {
                    "median_recipients": float(g["n_recipients"].median()),
                    "median_recipient_clones": float(g["n_recipient_clones"].median()),
                    "median_design_effect": float(g["design_effect"].median()),
                    "max_recipient_clones": int(g["n_recipient_clones"].max()),
                    "median_donor_clones": float(g["n_donor_clones"].median()),
                    "median_exposure_effect": float(g["exposure_effect"].median()),
                    "max_donor_clones": int(g["n_donor_clones"].max()),
                }
                for kind, g in real.groupby("kind")
            },
        }
        (out / f"{name}.json").write_text(json.dumps(summary, indent=2) + "\n")
        print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
