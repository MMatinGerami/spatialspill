"""Do the surviving calls survive the tuning knobs?

The primary pre-registered analysis of Perturb-FISH keeps calibration with local tile strata and
reports a handful of calls at q < 0.1. Tile size and the distance binning are tuning parameters,
not hypotheses, so a call that depends on them is not a finding. This script takes several E1
runs of the same dataset that differ only in those knobs, lists the calls each one makes and
reports how often a call is reproduced in the other runs.

A call is the tuple (target, kind, ring, cell_type, outcome). Rings are compared both as given
and by the distance interval they stand for, since different binnings number rings differently;
``--by-interval`` uses the interval and is the honest comparison when the bin edges differ.

Usage: uv run python scripts/call_stability.py --runs results/8c106a7091 results/a16b3fdbc3 ...
Writes <out>/call_stability.{csv,md,json}.
"""

from __future__ import annotations

import argparse
import glob
import json
from itertools import combinations
from pathlib import Path

import pandas as pd
import yaml

KEY = ["target", "kind", "ring", "cell_type", "outcome"]


def load_run(d: Path, fdr: float) -> tuple[pd.DataFrame, dict]:
    files = sorted(glob.glob(str(d / "*_e1_estimates.csv"))) + sorted(
        glob.glob(str(d / "*_e2_estimates.csv"))
    )
    if not files:
        raise SystemExit(f"no estimate table in {d}")
    df = pd.read_csv(files[0])
    cfg = yaml.safe_load((d / "config.yaml").read_text()) if (d / "config.yaml").exists() else {}
    bins = [float(b) for b in cfg.get("distance_bins_um", [])]
    df["run"] = d.name
    df["tile_um"] = cfg.get("tile_um", 0)
    df["bins"] = "/".join(str(int(b)) for b in bins)

    # ring r spans (bins[r], bins[r+1]]; autonomous rows get the interval "auto"
    def interval(r: int) -> str:
        if r < 0:
            return "auto"
        if len(bins) > r + 1:
            return f"({bins[r]:g},{bins[r + 1]:g}]"
        return f"ring{r}"

    df["interval"] = [interval(int(r)) for r in df["ring"]]
    calls = df[(df["qvalue"] < fdr) & df["identified"]].copy()
    calls["_fdr"] = fdr
    return (
        calls,
        {
            "run": d.name,
            "tile_um": cfg.get("tile_um", 0),
            "bins": df["bins"].iloc[0],
            "n_identified": int(df["identified"].sum()),
            "n_calls": len(calls),
            "n_calls_autonomous": int((calls["kind"] == "autonomous").sum()),
            "n_calls_spillover": int((calls["kind"] == "spillover").sum()),
            "n_calls_ntc_pseudotarget": int(
                calls["target"].astype(str).str.startswith("NTC:").sum()
            ),
        },
        df,
    )


def followup(
    per_run_all: dict[str, pd.DataFrame], calls: pd.DataFrame, key: list[str]
) -> pd.DataFrame:
    """For every call, what the same test did in the other runs.

    A call missing elsewhere can mean two different things: the test was identified there and not
    significant (a real disagreement), or it was not identified at all (the tile strata removed
    it). Both are reported, because only the first is evidence against the call.
    """
    rows = []
    for _, c in calls.iterrows():
        for run, df in per_run_all.items():
            m = df
            for k in key:
                m = m[m[k] == c[k]]
            if len(m) == 0:
                state, q = "absent", None
            elif not bool(m["identified"].iloc[0]):
                state, q = "not_identified", None
            else:
                q = float(m["qvalue"].iloc[0])
                state = "called" if q < c["_fdr"] else "identified_not_called"
            rows.append({**{k: c[k] for k in key}, "in_run": run, "state": state, "qvalue": q})
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", required=True)
    ap.add_argument("--fdr", type=float, default=0.1)
    ap.add_argument("--by-interval", action="store_true", help="match rings by distance interval")
    ap.add_argument("--out", default="results/summary")
    a = ap.parse_args()
    key = ["target", "kind", "interval" if a.by_interval else "ring", "cell_type", "outcome"]

    per_run, per_run_all, metas = {}, {}, []
    for r in a.runs:
        calls, meta, full = load_run(Path(r), a.fdr)
        per_run[meta["run"]] = calls
        per_run_all[meta["run"]] = full
        metas.append(meta)
    meta_df = pd.DataFrame(metas)

    # every call, with the runs that make it
    rows = []
    for run, calls in per_run.items():
        for _, c in calls.iterrows():
            rows.append(
                {
                    "run": run,
                    **{k: c[k] for k in key},
                    "estimate": c["estimate"],
                    "qvalue": c["qvalue"],
                }
            )
    allc = pd.DataFrame(rows)
    if allc.empty:
        print("no calls in any run")
        summary = {"runs": metas, "n_distinct_calls": 0}
    else:
        grp = allc.groupby(key, dropna=False)["run"].agg(
            ["nunique", lambda s: ",".join(sorted(set(s)))]
        )
        grp.columns = ["n_runs", "runs"]
        grp = grp.reset_index().sort_values("n_runs", ascending=False)
        grp["reproduced"] = grp["n_runs"] > 1
        pairs = {
            f"{x}|{y}": len(
                pd.merge(
                    per_run[x][key].drop_duplicates(), per_run[y][key].drop_duplicates(), on=key
                )
            )
            for x, y in combinations(per_run, 2)
        }
        summary = {
            "runs": metas,
            "n_distinct_calls": len(grp),
            "n_reproduced_in_2plus": int(grp["reproduced"].sum()),
            "n_in_all_runs": int((grp["n_runs"] == len(per_run)).sum()),
            "pairwise_overlap": pairs,
        }
        out = Path(a.out)
        out.mkdir(parents=True, exist_ok=True)
        grp.to_csv(out / "call_stability.csv", index=False)
        (out / "call_stability.md").write_text(
            "# Stability of calls across tile size and binning\n\n"
            "Generated by scripts/call_stability.py.\n\n## Runs\n\n"
            + meta_df.to_markdown(index=False)
            + "\n\n## Calls and how many runs make them\n\n"
            + grp.to_markdown(index=False)
            + "\n\n## Pairwise overlap of call sets\n\n"
            + pd.Series(pairs).to_frame("shared_calls").to_markdown()
            + "\n"
        )
        fu = pd.concat([followup(per_run_all, c, key) for c in per_run.values() if len(c)])
        fu = fu.drop_duplicates(subset=[*key, "in_run"])
        state_counts = fu[~fu["in_run"].isin([])].groupby("state").size().to_dict()
        summary["followup_states"] = {k: int(v) for k, v in state_counts.items()}
        disagree = fu[fu["state"] == "identified_not_called"]
        summary["n_call_run_pairs_identified_not_called"] = len(disagree)
        fu.to_csv(out / "call_followup.csv", index=False)
        (out / "call_stability.json").write_text(json.dumps(summary, indent=2) + "\n")
        print(meta_df.to_markdown(index=False))
        print()
        print(grp.to_markdown(index=False))
    print()
    print(json.dumps({k: v for k, v in summary.items() if k != "runs"}, indent=2))


if __name__ == "__main__":
    main()
