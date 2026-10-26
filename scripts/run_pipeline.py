"""Run the estimator pipeline for the datasets in a config and write results/<hash>/.

Usage: uv run python scripts/run_pipeline.py --config configs/smoke.yaml [key=value ...]

Outputs per dataset:
  <dataset>_e1_estimates.csv   full E1 table with BH q-values
  <dataset>_calibration.json   false-positive rate of NTC pseudo-targets at the configured FDR,
                               plus counts of identified estimands
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from spatialspill.config import load_config, results_dir
from spatialspill.estimators import E2GLM, E1Stratified, NCEMLinear, NeighbourTTest, SquidpyNhood
from spatialspill.estimators.groups import GroupConfig
from spatialspill.exposure import compute_exposure
from spatialspill.loaders.registry import load_dataset
from spatialspill.outcomes import lognorm


def _rates(ident, fdr: float) -> dict[str, object]:
    ntc = ident[ident["target"].str.startswith("NTC:")]
    tgt = ident[~ident["target"].str.startswith("NTC:")]
    out: dict[str, object] = {
        "n_tests": len(ident),
        "n_ntc_tests": len(ntc),
        "n_target_tests": len(tgt),
        "ntc_fraction_q_below_fdr": float((ntc["qvalue"] < fdr).mean()) if len(ntc) else None,
        "ntc_fraction_p_below_0.05": float((ntc["pvalue"] < 0.05).mean()) if len(ntc) else None,
        "target_fraction_q_below_fdr": float((tgt["qvalue"] < fdr).mean()) if len(tgt) else None,
    }
    for kind in ("autonomous", "spillover"):
        sub = tgt[tgt["kind"] == kind]
        out[f"n_{kind}_hits"] = int((sub["qvalue"] < fdr).sum())
        nsub = ntc[ntc["kind"] == kind]
        out[f"ntc_p05_{kind}"] = float((nsub["pvalue"] < 0.05).mean()) if len(nsub) else None
        out[f"ntc_q_{kind}"] = float((nsub["qvalue"] < fdr).mean()) if len(nsub) else None
        # NTC-scaled expectation of false hits and the implied false discovery proportion
        exp_false = (out[f"ntc_q_{kind}"] or 0.0) * len(sub)
        out[f"expected_false_{kind}"] = float(exp_false)
        hits = out[f"n_{kind}_hits"]
        out[f"ntc_fdp_{kind}"] = float(min(1.0, exp_false / hits)) if hits else None
    for ring in sorted(ident["ring"].unique()):
        nsub = ntc[ntc["ring"] == ring]
        if len(nsub):
            out[f"ntc_p05_ring{int(ring)}"] = float((nsub["pvalue"] < 0.05).mean())
    return out


def calibration_summary(df, fdr: float) -> dict[str, object]:
    """Calibration on the pooled cell-type group ('all'), plus the same over every group."""
    ident = df[df["identified"]]
    out: dict[str, object] = {"fdr": fdr}
    out.update(_rates(ident[ident["cell_type"] == "all"], fdr))
    out["all_groups"] = _rates(ident, fdr)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("overrides", nargs="*")
    a = ap.parse_args()
    cfg = load_config(a.config, a.overrides)
    out = results_dir(cfg)
    rng_seed = int(cfg.seed)
    for name in cfg.datasets:
        kw = dict(cfg.get("dataset_kwargs", {}).get(name, {})) if "dataset_kwargs" in cfg else {}
        kw = {
            k: (list(v) if hasattr(v, "__iter__") and not isinstance(v, str) else v)
            for k, v in kw.items()
        }
        adata = load_dataset(name, **kw)
        if cfg.get("cell_type_annotation"):
            # replace the loader's cell types with an annotation table (scripts/annotate_cell_types.py)
            ann = pd.read_csv(str(cfg.cell_type_annotation), index_col=0)
            col = str(cfg.get("cell_type_annotation_column", "cell_type_annot"))
            ct = ann[col].reindex(adata.obs_names)
            adata.obs["cell_type_loader"] = adata.obs["cell_type"].astype(str)
            adata.obs["cell_type"] = ct.fillna("unannotated").astype(str).to_numpy()
            print(
                f"[{name}] cell types from {cfg.cell_type_annotation}: "
                f"{adata.obs['cell_type'].value_counts().to_dict()}",
                flush=True,
            )
        print(f"[{name}] {adata.n_obs} units x {adata.n_vars} features", flush=True)
        bins = list(cfg.distance_bins_um)
        tile_um = float(cfg.get("tile_um", 0) or 0)
        if tile_um > 0:
            xy = np.asarray(adata.obsm["spatial"], dtype=float)
            tx = np.floor(xy[:, 0] / tile_um).astype(int)
            ty = np.floor(xy[:, 1] / tile_um).astype(int)
            adata.obs["tile"] = [f"{a}_{b}" for a, b in zip(tx, ty)]
        exp = compute_exposure(adata, bins)
        if "max_outcomes" in cfg and cfg.max_outcomes and adata.n_vars > int(cfg.max_outcomes):
            # whole-transcriptome assays: keep the most detected genes before normalisation so
            # the dense outcome matrix stays small (size factors use all genes)
            tot_cells = np.asarray(adata.X.sum(axis=1)).ravel()
            tot = np.asarray(adata.X.sum(axis=0)).ravel()
            keep = np.sort(np.argsort(-tot)[: int(cfg.max_outcomes)])
            sub = adata[:, keep].copy()
            target_sum = float(np.median(tot_cells[tot_cells > 0]))
            Xs = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
            sf = np.where(tot_cells > 0, target_sum / np.maximum(tot_cells, 1e-12), 0.0)
            Y = np.log1p(Xs * sf[:, None]).astype(np.float32)
            names = [str(v) for v in sub.var_names]
        else:
            Y = lognorm(adata)
            names = [str(v) for v in adata.var_names]
        gcfg = GroupConfig(
            control_policy=str(cfg.get("control_policy", "ntc")),
            clean_controls=bool(cfg.get("clean_controls", True)),
            recipient_cell_type=cfg.get("recipient_cell_type"),
            require_labelled_neighbour=bool(cfg.get("require_labelled_neighbour", False)),
        )
        est_name = str(cfg.get("estimator", "E1"))
        est: E1Stratified | E2GLM | NeighbourTTest | NCEMLinear | SquidpyNhood
        if est_name == "E5":
            est = NCEMLinear(min_cells=int(cfg.get("min_cells", 5)), groups=gcfg)
        elif est_name == "E6":
            est = SquidpyNhood(
                min_cells=int(cfg.get("min_cells", 5)),
                groups=gcfg,
                n_clusters=int(cfg.get("n_clusters", 10)),
                n_perms=int(cfg.get("n_perm", 200) or 200),
                seed=rng_seed,
            )
        elif est_name == "E0":
            # the published design: Welch t-test, no strata, no permutation null, no covariates
            est = NeighbourTTest(min_cells=int(cfg.get("min_cells", 5)), groups=gcfg)
        elif est_name == "E1":
            est = E1Stratified(
                n_perm=int(cfg.n_perm),
                seed=rng_seed,
                strata_keys=tuple(cfg.strata),
                min_cells=int(cfg.get("min_cells", 5)),
                groups=gcfg,
                null=str(cfg.get("perm_null", "cell")),
                clone_radius_um=float(cfg.get("clone_radius_um", 0.0)),
            )
        elif est_name == "E2":
            est = E2GLM(
                strata_keys=tuple(cfg.strata),
                min_cells=int(cfg.get("min_cells", 5)),
                groups=gcfg,
                spatial_basis=int(cfg.get("spatial_basis", 0)),
                cluster_tile_um=float(cfg.get("cluster_tile_um", 0.0)),
                n_perm=int(cfg.get("n_perm", 0) or 0),
                seed=rng_seed,
            )
        else:
            raise KeyError(est_name)
        tab = est.fit(adata, exp, Y, names)
        df = tab.with_fdr()
        df.to_csv(out / f"{name}_{est_name.lower()}_estimates.csv", index=False)
        summ = calibration_summary(df, float(cfg.fdr))
        summ["dataset"] = name
        summ["targets"] = len(exp.targets)
        (out / f"{name}_calibration.json").write_text(json.dumps(summ, indent=2) + "\n")
        print(json.dumps(summ, indent=2))
    print(f"results in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
