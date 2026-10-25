"""Do effects replicate across tissue sections? (Perturb-Multi, the only screen with several.)

Each liver section is analysed on its own with E1 (sample x cell type strata, NTC recipients,
clean controls). For every pair of sections and every target, the autonomous and ring-wise
spillover estimate vectors over genes are correlated (Spearman) across the genes identified in
both. NTC pseudo-targets are the built-in null: their between-section correlations are what two
independent noise vectors give. A target whose profile correlates across sections far beyond the
NTC distribution replicates; one that does not has no evidence of a reproducible effect, whatever
its q-values in any single section said.

Also reported: of the calls (q < fdr) a section makes, the fraction that is identified in another
section, and the fraction that is called there too.

Usage: uv run python scripts/section_replication.py --sections 4 5 8 9 10 --n-perm 100
Writes results/section_replication/{<section>_e1_estimates.csv, pairs.csv, summary.json, summary.md}.
"""

from __future__ import annotations

import argparse
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from spatialspill.estimators import E1Stratified
from spatialspill.estimators.groups import GroupConfig
from spatialspill.exposure import compute_exposure
from spatialspill.graphs import GraphConfig, build_graph
from spatialspill.loaders.registry import load_dataset
from spatialspill.outcomes import lognorm

BINS = [0.0, 15.0, 30.0, 60.0]
KEY = ["target", "kind", "ring", "outcome"]


def run_section(
    section: str, n_perm: int, max_cells: int, out: Path, seed: int = 0
) -> pd.DataFrame:
    f = out / f"{section}_e1_estimates.csv"
    if f.exists():
        return pd.read_csv(f)
    adata = load_dataset("perturb_multi", batches=[section], max_cells_per_batch=max_cells)
    build_graph(adata, GraphConfig(kind="delaunay", max_edge_um=50.0))
    exp = compute_exposure(adata, BINS)
    Y = lognorm(adata)
    est = E1Stratified(n_perm=n_perm, seed=seed, min_cells=5, groups=GroupConfig())
    df = est.fit(adata, exp, Y, [str(v) for v in adata.var_names]).with_fdr()
    df = df[df["cell_type"] == "all"].copy()  # pooled over recipient types, one row per test
    df["section"] = section
    df.to_csv(f, index=False)
    print(
        f"[section {section}] {adata.n_obs} cells, {int(df['identified'].sum())} identified tests",
        flush=True,
    )
    return df


def pair_stats(a: pd.DataFrame, b: pd.DataFrame, fdr: float) -> list[dict]:
    m = pd.merge(
        a[a["identified"]][[*KEY, "estimate", "qvalue"]],
        b[b["identified"]][[*KEY, "estimate", "qvalue"]],
        on=KEY,
        suffixes=("_a", "_b"),
    )
    rows = []
    for (target, kind, ring), g in m.groupby(["target", "kind", "ring"]):
        if len(g) < 10:
            continue
        rho = stats.spearmanr(g["estimate_a"], g["estimate_b"]).statistic
        calls_a = g["qvalue_a"] < fdr
        rows.append(
            {
                "target": target,
                "is_ntc": str(target).startswith("NTC:"),
                "kind": kind,
                "ring": int(ring),
                "n_genes": len(g),
                "spearman": float(rho),
                "n_calls_a": int(calls_a.sum()),
                "n_calls_a_called_in_b": int((calls_a & (g["qvalue_b"] < fdr)).sum()),
                "sign_agreement": float(
                    (np.sign(g["estimate_a"]) == np.sign(g["estimate_b"])).mean()
                ),
            }
        )
    return rows


def mismatched_null(tables: dict[str, pd.DataFrame], sections: list[str]) -> dict:
    """Correlation of target A in one section with target B in another: the chance level.

    NTC pseudo-targets give few pairs (few cells per guide per section), so this is the null
    the matched-target correlations are judged against.
    """
    rows = []
    for s1, s2 in combinations(sections, 2):
        a, b = tables[s1], tables[s2]
        a = a[a["identified"] & (a["kind"] == "autonomous")]
        b = b[b["identified"] & (b["kind"] == "autonomous")]
        pa = {t: g.set_index("outcome")["estimate"] for t, g in a.groupby("target")}
        pb = {t: g.set_index("outcome")["estimate"] for t, g in b.groupby("target")}
        for ta in pa:
            if str(ta).startswith("NTC:"):
                continue
            for tb in pb:
                if str(tb).startswith("NTC:"):
                    continue
                common = pa[ta].index.intersection(pb[tb].index)
                if len(common) < 10:
                    continue
                rho = stats.spearmanr(pa[ta][common], pb[tb][common]).statistic
                rows.append((ta, ta == tb, float(rho)))
    df = pd.DataFrame(rows, columns=["target", "matched", "rho"])
    m, mm = df[df["matched"]], df[~df["matched"]]
    per_target = m.groupby("target")["rho"].median()
    q95 = float(mm["rho"].quantile(0.95)) if len(mm) else float("nan")
    return {
        "matched_pairs": len(m),
        "matched_median": float(m["rho"].median()) if len(m) else None,
        "mismatched_pairs": len(mm),
        "mismatched_median": float(mm["rho"].median()) if len(mm) else None,
        "mismatched_q95": q95,
        "targets_above_mismatched_q95": int((per_target > q95).sum()),
        "n_targets": len(per_target),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sections", nargs="+", default=["4", "5", "8", "9", "10"])
    ap.add_argument("--n-perm", type=int, default=100)
    ap.add_argument("--max-cells", type=int, default=150_000)
    ap.add_argument("--fdr", type=float, default=0.1)
    ap.add_argument("--out", default="results/section_replication")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    tables = {s: run_section(s, a.n_perm, a.max_cells, out) for s in a.sections}
    rows = []
    for s1, s2 in combinations(a.sections, 2):
        for r in pair_stats(tables[s1], tables[s2], a.fdr):
            rows.append({"section_a": s1, "section_b": s2, **r})
    pairs = pd.DataFrame(rows)
    pairs.to_csv(out / "pairs.csv", index=False)
    mismatched = mismatched_null(tables, a.sections)
    (out / "mismatched_null.json").write_text(json.dumps(mismatched, indent=2) + "\n")

    summary: dict[str, object] = {"sections": a.sections, "n_perm": a.n_perm, "fdr": a.fdr}
    for (kind, ring), g in pairs.groupby(["kind", "ring"]):
        real, ntc = g[~g["is_ntc"]], g[g["is_ntc"]]
        ntc_q95 = float(ntc["spearman"].quantile(0.95)) if len(ntc) else float("nan")
        per_target = real.groupby("target")["spearman"].median()
        summary[f"{kind}_ring{ring}"] = {
            "n_target_pairs": len(real),
            "n_ntc_pairs": len(ntc),
            "median_spearman_targets": float(real["spearman"].median()) if len(real) else None,
            "median_spearman_ntc": float(ntc["spearman"].median()) if len(ntc) else None,
            "ntc_spearman_q95": ntc_q95,
            "targets_above_ntc_q95": int((per_target > ntc_q95).sum()) if len(ntc) else None,
            "n_targets": int(per_target.shape[0]),
            "calls_replicated": int(real["n_calls_a_called_in_b"].sum()),
            "calls_made": int(real["n_calls_a"].sum()),
        }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    lines = [
        "# Cross-section replication, Perturb-Multi",
        "",
        "Generated by scripts/section_replication.py. Spearman correlation of per-gene estimate",
        "vectors between sections, per target; NTC pseudo-targets give the null distribution.",
        "",
    ]
    for k, v in summary.items():
        if isinstance(v, dict):
            lines.append(f"- **{k}**: " + ", ".join(f"{kk} = {vv}" for kk, vv in v.items()))
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
