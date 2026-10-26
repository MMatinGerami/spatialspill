"""Autonomous effects in the Perturb-FISH astrocyte screen, with calibration, against the
authors' FR-Perturb tables.

No positions are available (reports/audit/perturb_fish_astrocytes_inspection.md), so this is the
one estimand the deposit supports. For each target, the difference in log-normalised means
against control cells (both control classes pooled), studentised and judged against a
label-permutation null (labels shuffled over all guide-carrying cells, which is the design
null for an in vitro pool). Each control class is also run as a pseudo-target against the
other, so the calibration check of the main analysis carries over: a control class must show
nothing. The estimates are then compared with the published profiles per target, with the
mismatched-target correlation as the chance level, exactly as for the tumour section.

Usage: uv run python scripts/astrocyte_autonomous.py [--n-perm 200]
Writes results/astrocytes/{estimates.csv, calibration.json, published_agreement.{csv,json}}.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from spatialspill.loaders.registry import load_dataset
from spatialspill.multiple_testing import bh_fdr
from spatialspill.outcomes import lognorm

FT = Path("data/raw/perturb_fish/astrocytes/processed/finaltables")


def dim_t(Y: np.ndarray, a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    ma, mb = Y[a].mean(0), Y[b].mean(0)
    va, vb = Y[a].var(0, ddof=1), Y[b].var(0, ddof=1)
    se = np.sqrt(va / a.sum() + vb / b.sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        return ma - mb, (ma - mb) / se


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-perm", type=int, default=200)
    ap.add_argument("--min-cells", type=int, default=5)
    ap.add_argument("--fdr", type=float, default=0.1)
    ap.add_argument("--out", default="results/astrocytes")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)

    adata = load_dataset("perturb_fish_astrocytes")
    Y = np.asarray(lognorm(adata), dtype=np.float64)
    genes = [str(v) for v in adata.var_names]
    guide = adata.obs["guide"].astype(str).to_numpy()
    usable = guide != "multi"
    labels = guide[usable]
    Yu = Y[usable]
    classes = sorted(set(labels))
    controls = [c for c in classes if c.startswith("Control_")]
    targets = [c for c in classes if c not in controls]

    def contrasts(lab: np.ndarray) -> dict[str, tuple[np.ndarray, np.ndarray]]:
        """estimate and t for every target against pooled controls, and each control class
        against the other (pseudo-targets)."""
        res = {}
        ctrl_all = np.isin(lab, controls)
        for t in targets:
            m = lab == t
            if m.sum() >= a.min_cells and ctrl_all.sum() >= a.min_cells:
                res[t] = dim_t(Yu, m, ctrl_all)
        for c in controls:
            m = lab == c
            other = np.isin(lab, [x for x in controls if x != c])
            if m.sum() >= a.min_cells and other.sum() >= a.min_cells:
                res[f"NTC:{c}"] = dim_t(Yu, m, other)
        return res

    obs = contrasts(labels)
    null_sum = {k: np.zeros(len(genes)) for k in obs}
    null_sq = {k: np.zeros(len(genes)) for k in obs}
    n_valid = {k: 0 for k in obs}
    for _ in range(a.n_perm):
        perm = contrasts(rng.permutation(labels))
        for k in obs:
            if k in perm and np.all(np.isfinite(perm[k][1])):
                null_sum[k] += perm[k][1]
                null_sq[k] += perm[k][1] ** 2
                n_valid[k] += 1
    rows = []
    for k, (est, t) in obs.items():
        nv = max(n_valid[k], 1)
        mu = null_sum[k] / nv
        sd = np.sqrt(np.maximum(null_sq[k] / nv - mu**2, 1e-12))
        z = (t - mu) / sd
        p = 2 * stats.norm.sf(np.abs(z))
        n_cells = int((labels == (k[4:] if k.startswith("NTC:") else k)).sum())
        for g, gene in enumerate(genes):
            rows.append(
                {
                    "target": k,
                    "outcome": gene,
                    "estimate": float(est[g]),
                    "z": float(z[g]),
                    "pvalue": float(p[g]),
                    "n_cells": n_cells,
                    "identified": bool(np.isfinite(p[g]) and n_valid[k] >= a.n_perm // 2),
                }
            )
    df = pd.DataFrame(rows)
    df["qvalue"] = np.nan
    m = df["identified"].to_numpy()
    df.loc[m, "qvalue"] = bh_fdr(df.loc[m, "pvalue"].to_numpy())
    df.to_csv(out / "estimates.csv", index=False)

    ntc = df[df["target"].str.startswith("NTC:") & df["identified"]]
    tg = df[~df["target"].str.startswith("NTC:") & df["identified"]]
    cal = {
        "n_cells_used": int(usable.sum()),
        "n_targets": len(targets),
        "controls": controls,
        "n_tests": int(df["identified"].sum()),
        "n_ntc_tests": len(ntc),
        "ntc_fraction_p_below_0.05": float((ntc["pvalue"] < 0.05).mean()) if len(ntc) else None,
        "ntc_fraction_q_below_fdr": float((ntc["qvalue"] < a.fdr).mean()) if len(ntc) else None,
        "target_fraction_q_below_fdr": float((tg["qvalue"] < a.fdr).mean()),
        "n_autonomous_hits": int((tg["qvalue"] < a.fdr).sum()),
        "ntc_fdp_autonomous": float(
            min(
                1.0, (ntc["qvalue"] < a.fdr).mean() * len(tg) / max((tg["qvalue"] < a.fdr).sum(), 1)
            )
        )
        if len(ntc)
        else None,
    }
    (out / "calibration.json").write_text(json.dumps(cal, indent=2) + "\n")

    # agreement with the published FR-Perturb profiles
    pub = pd.read_csv(FT / "effects_astrocytes_LFCs.csv", index_col=0)
    pubq = pd.read_csv(FT / "effects_astrocytes_qvals.csv", index_col=0)
    ours = {t: g.set_index("outcome")["estimate"] for t, g in tg.groupby("target")}
    arows, null = [], []
    for t, v in ours.items():
        if t not in pub.columns:
            continue
        common = v.index.intersection(pub.index)
        x, y = pub.loc[common, t].astype(float), v[common]
        hits = pubq.loc[common, t].astype(float) < a.fdr
        ourq = tg[tg["target"] == t].set_index("outcome")["qvalue"].reindex(common) < a.fdr
        arows.append(
            {
                "target": t,
                "n_genes": len(common),
                "spearman": float(stats.spearmanr(x, y).statistic),
                "published_hits": int(hits.sum()),
                "our_hits": int(ourq.sum()),
                "published_hits_we_call": int((hits & ourq).sum()),
            }
        )
        for t2 in pub.columns:
            if t2 != t and t2 in ours:
                null.append(stats.spearmanr(pub.loc[common, t2].astype(float), y).statistic)
    agree = pd.DataFrame(arows).sort_values("spearman", ascending=False)
    agree.to_csv(out / "published_agreement.csv", index=False)
    q95 = float(np.nanquantile(null, 0.95))
    summ = {
        "n_targets": len(agree),
        "median_spearman": float(agree["spearman"].median()),
        "mismatched_target_null_median": float(np.nanmedian(null)),
        "mismatched_target_null_q95": q95,
        "targets_above_null_q95": int((agree["spearman"] > q95).sum()),
        "published_hits_total": int(agree["published_hits"].sum()),
        "published_hits_we_call": int(agree["published_hits_we_call"].sum()),
        "our_hits_total": int(agree["our_hits"].sum()),
    }
    (out / "published_agreement.json").write_text(json.dumps(summ, indent=2) + "\n")
    print(json.dumps(cal, indent=2))
    print(agree.head(12).to_string(index=False))
    print(json.dumps(summ, indent=2))


if __name__ == "__main__":
    main()
