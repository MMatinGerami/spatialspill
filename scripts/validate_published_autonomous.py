"""Do our autonomous estimates agree with the authors' published ones on the same cells?

Binan et al. report per-target log fold changes for the 500 panel genes in perturbed tumour cells
(``tumorcells_LFCs.csv``, FR-Perturb). Our E1 autonomous estimate for the same targets is a
stratified difference in log-normalised means against NTC cells. The two differ in model and in
scale, so the comparison is rank-based: per target, Spearman correlation across genes between
the published LFC vector and ours, with the published q < 0.1 genes also scored by our q-values.
NTC pseudo-targets have no published column; the "Control" column is the authors' intercept and
is not used.

Usage: uv run python scripts/validate_published_autonomous.py --results results/5d30bb4682
Writes <results>/published_autonomous_agreement.{csv,json}.
"""

from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

FT = Path("data/raw/perturb_fish/extras/tumors/processed/finaltables")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument(
        "--cell-type", default="unknown", help="recipient group holding the tumour cells"
    )
    ap.add_argument("--fdr", type=float, default=0.1)
    a = ap.parse_args()
    d = Path(a.results)
    f = glob.glob(str(d / "perturb_fish_e1_estimates.csv")) or glob.glob(
        str(d / "perturb_fish_e2_estimates.csv")
    )
    ours = pd.read_csv(f[0])
    ours = ours[
        (ours["kind"] == "autonomous") & (ours["cell_type"] == a.cell_type) & ours["identified"]
    ]
    pub = pd.read_csv(FT / "tumorcells_LFCs.csv", index_col=0)
    pubq = pd.read_csv(FT / "tumorcells_qvals.csv", index_col=0)
    rows = []
    for target, g in ours.groupby("target"):
        if target not in pub.columns:
            continue
        g = g.set_index("outcome")
        common = g.index.intersection(pub.index)
        if len(common) < 20:
            continue
        x = pub.loc[common, target].astype(float)
        y = g.loc[common, "estimate"].astype(float)
        rho = stats.spearmanr(x, y).statistic
        pub_hits = pubq.loc[common, target].astype(float) < a.fdr
        our_hits = g.loc[common, "qvalue"] < a.fdr
        rows.append(
            {
                "target": target,
                "n_genes": len(common),
                "spearman": float(rho),
                "sign_agreement": float((np.sign(x) == np.sign(y)).mean()),
                "published_hits": int(pub_hits.sum()),
                "our_hits": int(our_hits.sum()),
                "published_hits_we_call": int((pub_hits & our_hits).sum()),
                "spearman_within_published_hits": float(
                    stats.spearmanr(x[pub_hits], y[pub_hits]).statistic
                )
                if pub_hits.sum() >= 5
                else np.nan,
            }
        )
    df = pd.DataFrame(rows).sort_values("spearman", ascending=False)
    df.to_csv(d / "published_autonomous_agreement.csv", index=False)
    # a null for the correlation: our estimate for target A against the published LFC of target B
    null = []
    for ta, ga in ours.groupby("target"):
        if ta not in pub.columns:
            continue
        ga = ga.set_index("outcome")
        for tb in pub.columns:
            if tb in ("Control", ta) or tb not in set(ours["target"]):
                continue
            common = ga.index.intersection(pub.index)
            null.append(stats.spearmanr(pub.loc[common, tb], ga.loc[common, "estimate"]).statistic)
    summ = {
        "results": d.name,
        "n_targets": len(df),
        "median_spearman": float(df["spearman"].median()),
        "fraction_spearman_above_0.3": float((df["spearman"] > 0.3).mean()),
        "mismatched_target_null_median": float(np.nanmedian(null)),
        "mismatched_target_null_q95": float(np.nanquantile(null, 0.95)),
        "targets_above_null_q95": int((df["spearman"] > np.nanquantile(null, 0.95)).sum()),
        "published_hits_total": int(df["published_hits"].sum()),
        "published_hits_we_call": int(df["published_hits_we_call"].sum()),
        "our_hits_total": int(df["our_hits"].sum()),
    }
    (d / "published_autonomous_agreement.json").write_text(json.dumps(summ, indent=2) + "\n")
    print(df.to_string(index=False))
    print(json.dumps(summ, indent=2))


if __name__ == "__main__":
    main()
