"""The published tumour-to-T-cell spillover of Perturb-FISH against a calibrated reanalysis.

Binan et al. report, for 113 T-cell genes and 18 tumour targets, the log fold change in host T
cells with a perturbed tumour neighbour against T cells with control-only neighbours
(``tcells_LFCs.csv``, ``tcells_qvals.csv``). This script compares those tables with our runs on
the same cells and the same contrast: per target, how many published q < 0.1 genes there are, how
many of them we call at q < 0.1 (any ring), the Spearman correlation between the published LFC
vector and our estimate vector, and the non-targeting calibration of our run. The "Control"
column of the published table is the authors' intercept and is skipped.

Usage: uv run python scripts/compare_published_tcell.py --results results/<hash> [more ...]
Writes <results>/published_tcell_agreement.{csv,json} for each run.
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


def compare(d: Path, fdr: float) -> dict:
    f = glob.glob(str(d / "perturb_fish_e*_estimates.csv"))[0]
    ours = pd.read_csv(f)
    ours = ours[(ours["kind"] == "spillover") & ours["identified"]]
    # pool rings: the published contrast has one neighbourhood; take the ring with the most
    # recipients per target for the estimate vector and any ring for a call
    group_col = "T cell" if (ours["cell_type"] == "T cell").any() else "all"
    ours = ours[ours["cell_type"] == group_col]
    pub = pd.read_csv(FT / "tcells_LFCs.csv", index_col=0)
    pubq = pd.read_csv(FT / "tcells_qvals.csv", index_col=0)
    rows = []
    for target in [c for c in pub.columns if c != "Control"]:
        g = ours[ours["target"] == target]
        if g.empty:
            rows.append({"target": target, "identified": False})
            continue
        ring_n = g.groupby("ring")["n_treated"].first()
        best_ring = int(ring_n.idxmax())
        gb = g[g["ring"] == best_ring].set_index("outcome")
        common = gb.index.intersection(pub.index)
        x = pub.loc[common, target].astype(float)
        y = gb.loc[common, "estimate"].astype(float)
        pub_hits = pubq.loc[common, target].astype(float) < fdr
        any_call = g.groupby("outcome")["qvalue"].min().reindex(common) < fdr
        rows.append(
            {
                "target": target,
                "identified": True,
                "ring_used": best_ring,
                "n_recipients": int(ring_n.max()),
                "n_genes": len(common),
                "spearman": float(stats.spearmanr(x, y).statistic) if len(common) > 5 else np.nan,
                "published_hits": int(pub_hits.sum()),
                "our_calls_any_ring": int(any_call.sum()),
                "published_hits_we_call": int((pub_hits & any_call).sum()),
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(d / "published_tcell_agreement.csv", index=False)
    cal = json.loads((d / "perturb_fish_calibration.json").read_text())
    ntc = ours[ours["target"].astype(str).str.startswith("NTC:")]
    summ = {
        "results": d.name,
        "estimator": str(ours["estimator"].iloc[0]) if len(ours) else None,
        "recipient_group": group_col,
        "targets_identified": int(df["identified"].sum()),
        "published_hits_total": int(df["published_hits"].fillna(0).sum()),
        "published_hits_we_call": int(df["published_hits_we_call"].fillna(0).sum()),
        "our_calls_total": int(df["our_calls_any_ring"].fillna(0).sum()),
        "median_spearman": float(df["spearman"].median()),
        "ntc_p05_spillover": cal.get("ntc_p05_spillover"),
        "ntc_q_spillover": cal.get("ntc_q_spillover"),
        "ntc_fdp_spillover": cal.get("ntc_fdp_spillover"),
        "ntc_tests": len(ntc),
        "n_spillover_hits_run": cal.get("n_spillover_hits"),
    }
    (d / "published_tcell_agreement.json").write_text(json.dumps(summ, indent=2) + "\n")
    print(df.to_string(index=False))
    print(json.dumps(summ, indent=2))
    return summ


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", nargs="+", required=True)
    ap.add_argument("--fdr", type=float, default=0.1)
    a = ap.parse_args()
    for r in a.results:
        print(f"==== {r}")
        compare(Path(r), a.fdr)


if __name__ == "__main__":
    main()
