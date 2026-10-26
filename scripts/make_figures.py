"""Manuscript figures and tables, all from files under results/ and reports/.

Usage: uv run python scripts/make_figures.py --fish results/<hash> --multi results/<hash> [--bench results/<hash> --gate results/<hash>]
Writes paper/figures/*.png and paper/tables/*.tex. Every number in the manuscript comes from
these outputs; the LaTeX source only includes them.
"""

from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SHORT = {
    "perturb_fish": "Perturb-FISH",
    "perturb_multi": "Perturb-Multi",
    "perturb_map": "Perturb-map",
    "perturb_dbit": "Perturb-DBiT",
    "spatial_perturbseq": "Spatial Perturb-seq",
}
import sys  # noqa: E402

sys.path.insert(0, str(ROOT / "src"))
from spatialspill.plotting import (  # noqa: E402
    COLOR,
    apply_style,
    asym_err,
    figure,
    panel_label,
    save,
)

RES = ROOT / "results"
FIG = ROOT / "paper" / "figures"
TAB = ROOT / "paper" / "tables"


def fig_clonality() -> None:
    rows = []
    for name in [
        "perturb_fish",
        "perturb_multi",
        "perturb_map",
        "perturb_dbit",
        "spatial_perturbseq",
    ]:
        f = ROOT / "reports" / "audit" / name / "clonality.json"
        a = ROOT / "reports" / "audit" / name / "audit.json"
        if not f.exists() or not a.exists():
            continue
        c = json.loads(f.read_text())
        au = json.loads(a.read_text())
        g = au["graphs"]["delaunay_pruned"]
        # the audit null randomises guide detection together with guide identity; the
        # decomposition (scripts/clustering_decomposition.py) holds detection fixed
        dec_f = ROOT / "results" / "clustering_decomposition" / f"{name}.json"
        dec = json.loads(dec_f.read_text()) if dec_f.exists() else {}
        cond = dec.get("same_target_vs_null_assigned", {})
        det = dec.get("assigned_pairs_vs_null_all", {})
        rows.append(
            {
                "dataset": name,
                "clonality_z": g["clonality_z"],
                "ratio": g["same_target_edges_observed"]
                / max(g["same_target_edges_null_mean"], 1e-9),
                "ratio_cond": cond.get("ratio", np.nan),
                "ratio_cond_lo": cond.get("ratio_lo", np.nan),
                "ratio_cond_hi": cond.get("ratio_hi", np.nan),
                "detection_factor": det.get("ratio", np.nan),
                "frac_in_components": c["same_guide_components"][
                    "fraction_assigned_in_components_ge2"
                ],
                "misassign_cor": (c.get("misassignment_signature") or {}).get("median_cor", np.nan),
            }
        )
    df = pd.DataFrame(rows)
    labels = [SHORT.get(d, d) for d in df["dataset"]]
    fig, ax = figure("double", 55, ncols=3)
    xpos = np.arange(len(df))
    ax[0].bar(xpos - 0.2, df["ratio"], width=0.4, color=COLOR["old"], label="detection randomised")
    ax[0].bar(
        xpos + 0.2,
        df["ratio_cond"],
        width=0.4,
        color=COLOR["new"],
        yerr=asym_err(df["ratio_cond"], df["ratio_cond_lo"], df["ratio_cond_hi"]),
        error_kw={"lw": 0.6, "capsize": 1.5, "capthick": 0.6},
        label="detection held fixed",
    )
    ax[0].set_xticks(xpos)
    ax[0].set_xticklabels(labels)
    ax[0].set_yscale("log")
    ax[0].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax[0].set_ylabel("Same-target adjacent pairs,\nobserved / expected")
    ax[0].axhline(1, color=COLOR["nominal"], lw=0.6)
    ax[0].legend(loc="upper right")
    ax[1].bar(labels, df["frac_in_components"], color=COLOR["ring1"])
    ax[1].set_ylabel("Guide-assigned cells in\nsame-guide components")
    ax[2].bar(labels, df["misassign_cor"].fillna(0), color=COLOR["autonomous"])
    ax[2].set_ylabel("r(autonomous profile,\nunassigned-neighbour profile)")
    for a_, letter in zip(ax, "abc"):
        a_.tick_params(axis="x", rotation=30)
        for lab in a_.get_xticklabels():
            lab.set_ha("right")
        panel_label(a_, letter)
    fig.subplots_adjust(wspace=0.45)
    save(fig, FIG / "fig1_clonality")
    df.to_csv(TAB / "clonality.csv", index=False)


def fig_calibration(fish: Path, multi: Path) -> None:
    summ = pd.read_csv(ROOT / "results" / "summary" / "real_data_calibration.csv")
    summ = summ[summ["dataset"].isin(["perturb_fish", "perturb_multi"])]
    summ["label"] = (
        summ["estimator"]
        + np.where(summ["spatial_basis"] > 0, " +basis" + summ["spatial_basis"].astype(str), "")
        + np.where(summ["tile_um"] > 0, " tile" + summ["tile_um"].astype(int).astype(str), "")
    )
    if "perm_null" in summ.columns:
        summ["label"] = summ["label"] + np.where(
            summ["perm_null"].astype(str) == "clone", " clone null", ""
        )
    # the bin-sensitivity reruns share a label with the primary tile run; keep one row per label
    summ = summ.drop_duplicates(subset=["dataset", "label"], keep="first")
    if "control_policy" in summ.columns:
        summ["label"] = summ["label"] + np.where(
            summ["control_policy"].astype(str) == "recipient_type", " T-cell recipients", ""
        )
    fig, axes = figure("double", 62, ncols=2, sharey=True)
    for ax, ds, letter in zip(axes, ["perturb_fish", "perturb_multi"], "ab"):
        s = summ[summ["dataset"] == ds]
        x = np.arange(len(s))
        w = 0.27
        ax.bar(x - w, s["ntc_p05_auto"], w, label="autonomous", color=COLOR["autonomous"])
        ax.bar(x, s["ntc_p05_r1"], w, label="15 to 30 \u00b5m", color=COLOR["ring1"])
        ax.bar(x + w, s["ntc_p05_r2"], w, label="30 to 60 \u00b5m", color=COLOR["ring2"])
        ax.axhline(0.05, color=COLOR["nominal"], ls=(0, (3, 2)), lw=0.6)
        ax.set_xticks(x)
        ax.set_xticklabels(s["label"], rotation=35, ha="right")
        ax.set_title(SHORT[ds])
        panel_label(ax, letter)
    axes[0].set_ylabel("Non-targeting pseudo-targets\nwith P < 0.05")
    axes[0].legend(loc="upper right")
    fig.subplots_adjust(wspace=0.12)
    save(fig, FIG / "fig2_calibration_real")


def fig_benchmark(bench: Path | None, gate: Path | None) -> None:
    frames = []
    for p in (bench, gate):
        if p and (p / "benchmark_summary.csv").exists():
            s = pd.read_csv(p / "benchmark_summary.csv")
            s["run"] = p.name
            frames.append(s)
    if not frames:
        return
    s = pd.concat(frames)
    sp = s[(s["kind"] == "spillover") & (s["ring"] > 0)]
    fig, axes = figure("double", 60, ncols=3)
    titles = [
        "Non-targeting false positives (P < 0.05)",
        "Power at q < 0.1",
        "False discovery proportion at q < 0.1",
    ]
    for ax, metric, title, letter in zip(axes, ["ntc_fpr_p05", "power_q", "fdp_q"], titles, "abc"):
        piv = sp.pivot_table(index="scenario", columns="estimator", values=metric, aggfunc="mean")
        piv.plot(kind="bar", ax=ax, width=0.85, legend=False)
        ax.set_title(title)
        ax.set_xlabel("")
        ax.tick_params(axis="x", rotation=30)
        for lab in ax.get_xticklabels():
            lab.set_ha("right")
        if metric == "ntc_fpr_p05":
            ax.axhline(0.05, color=COLOR["nominal"], ls=(0, (3, 2)), lw=0.6)
            ax.legend(ncol=2, loc="upper left")
        if metric == "fdp_q":
            ax.axhline(0.1, color=COLOR["nominal"], ls=(0, (3, 2)), lw=0.6)
        panel_label(ax, letter)
    fig.subplots_adjust(wspace=0.3)
    save(fig, FIG / "fig3_benchmark")
    agg = (
        sp.groupby(["scenario", "estimator"])[["ntc_fpr_p05", "power_q", "auroc", "fdp_q"]]
        .mean()
        .round(2)
    )
    agg.to_csv(TAB / "benchmark_spillover.csv")
    tex = agg.reset_index().rename(
        columns={
            "ntc_fpr_p05": "NTC FP (p<0.05)",
            "power_q": "power (q<0.1)",
            "auroc": "AUROC",
            "fdp_q": "FDP (q<0.1)",
        }
    )
    (TAB / "benchmark_spillover.tex").write_text(
        tex.to_latex(index=False, na_rep="--", float_format="%.2f", escape=True)
    )


def fig_ranking(fish: Path) -> None:
    rk = pd.read_csv(fish / "niche_ranking.csv")
    fig, ax = figure("single", 95)
    rk = rk.sort_values("score")
    ax.barh(
        rk["target"],
        rk["score"],
        color=np.where(
            rk["score"] > rk["ntc_score_q95"].iloc[0], COLOR["autonomous"], COLOR["old"]
        ),
    )
    ax.axvline(
        rk["ntc_score_q95"].iloc[0],
        color=COLOR["nominal"],
        ls=(0, (3, 2)),
        lw=0.6,
        label="non-targeting 95th percentile",
    )
    ax.set_xlabel("Niche score (mean z\u00b2 \u2212 1, 15 to 60 \u00b5m)")
    ax.legend(loc="lower right")
    ax.tick_params(axis="y", labelsize=5)
    save(fig, FIG / "fig4_ranking")
    rk.to_csv(TAB / "niche_ranking_fish.csv", index=False)


def tables(fish: Path, multi: Path) -> None:
    rows = []
    for d in (fish, multi):
        cal = glob.glob(str(d / "*_calibration.json"))
        af = d / "artifact_fraction.json"
        pr = d / "prediction.json"
        r = json.loads(Path(cal[0]).read_text()) if cal else {}
        a = json.loads(af.read_text()) if af.exists() else {}
        p = json.loads(pr.read_text()) if pr.exists() else {}
        rows.append(
            {
                "dataset": r.get("dataset"),
                "run": d.name,
                "n_tests_all": r.get("n_tests"),
                "ntc_p05_auto": r.get("ntc_p05_autonomous"),
                "ntc_p05_r1": r.get("ntc_p05_ring1"),
                "ntc_p05_r2": r.get("ntc_p05_ring2"),
                "auto_hits": r.get("n_autonomous_hits"),
                "auto_fdp_ntc": r.get("ntc_fdp_autonomous"),
                "spill_hits": r.get("n_spillover_hits"),
                "spill_fdp_ntc": r.get("ntc_fdp_spillover"),
                "artifact_r2_ring0_minus_last": a.get("r2_ring0_minus_last"),
                "alpha_ring0": a.get("alpha_ring0"),
                **{f"pred_{k}": v.get("mean_r") for k, v in p.items()},
                **{f"prednull_{k}": v.get("null_mean_r") for k, v in p.items()},
            }
        )
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "real_data_summary.csv", index=False)
    (TAB / "real_data_summary.tex").write_text(df.round(3).to_latex(index=False))


def fig_power_ablation_sibling() -> None:
    """Second-pass outputs: power grid figure, ablation table, sibling benchmark table."""
    runs = sorted(RES.glob("*/"), key=lambda d: d.stat().st_mtime)
    pw = [d for d in runs if (d / "power_summary.csv").exists()]
    if pw:
        import shutil

        shutil.copy(pw[-1] / "power_grid.png", FIG / "fig6_power.png")
        shutil.copy(pw[-1] / "power_summary.csv", TAB / "power_summary.csv")
    ab = [
        d
        for d in runs
        if (
            (d / "benchmark_summary.csv").exists()
            and "benchmark_ablation" in (d / "config.yaml").read_text()
        )
        or ((d / "config.yaml").exists() and "E1_sample_strata" in (d / "config.yaml").read_text())
    ]
    if ab:
        s = pd.read_csv(ab[-1] / "benchmark_summary.csv")
        sp = s[(s["kind"] == "spillover") & (s["ring"] > 0)]
        agg = (
            sp.groupby(["scenario", "estimator"])[["ntc_fpr_p05", "power_q", "fdp_q", "n_tests"]]
            .mean()
            .round(2)
        )
        agg.to_csv(TAB / "ablation.csv")
        (TAB / "ablation.tex").write_text(
            agg.reset_index()
            .rename(
                columns={
                    "ntc_fpr_p05": "NTC FP (p<0.05)",
                    "power_q": "power (q<0.1)",
                    "fdp_q": "FDP (q<0.1)",
                    "n_tests": "tests",
                }
            )
            .to_latex(index=False, na_rep="--", float_format="%.2f", escape=True)
        )
    sb = [d for d in runs if (d / "sibling_benchmark.csv").exists()]
    if sb:
        df = pd.read_csv(sb[-1] / "sibling_benchmark.csv")
        agg = (
            df.groupby(["scenario", "detection"])[
                ["pi", "r_unc_spill", "r_cor_spill", "r_unc_auto", "r_cor_auto"]
            ]
            .mean()
            .round(2)
        )
        agg.to_csv(TAB / "sibling.csv")
        (TAB / "sibling.tex").write_text(
            agg.reset_index()
            .rename(
                columns={
                    "pi": "pi hat",
                    "r_unc_spill": "r(unc., spill)",
                    "r_cor_spill": "r(corr., spill)",
                    "r_unc_auto": "r(unc., auto)",
                    "r_cor_auto": "r(corr., auto)",
                }
            )
            .to_latex(index=False, float_format="%.2f", escape=True)
        )


def numbers(fish: Path, multi: Path, gate: Path | None) -> None:
    """LaTeX macros for every number quoted in the manuscript prose."""
    macros: dict[str, object] = {}

    def add(name: str, value: object, fmt: str = "{:.3f}") -> None:
        if value is None or (isinstance(value, float) and not np.isfinite(value)):
            macros[name] = "n/a"
        elif isinstance(value, int | np.integer):
            macros[name] = f"{int(value):,}"
        else:
            macros[name] = fmt.format(value)

    # exploratory pixel-level E2 run on Perturb-DBiT (unperturbed-pixel controls, A4)
    dbit = sorted(RES.glob("*/perturb_dbit_calibration.json"), key=lambda q: q.stat().st_mtime)
    r = json.loads(dbit[-1].read_text()) if dbit else {}
    add("DbitNTests", int(r.get("n_tests", 0)))
    add("DbitNtcP", r.get("ntc_fraction_p_below_0.05"))
    add("DbitNtcQ", r.get("ntc_fraction_q_below_fdr"))
    add("DbitAutoFdp", r.get("ntc_fdp_autonomous"), "{:.2f}")
    add("DbitSpillFdp", r.get("ntc_fdp_spillover"), "{:.2f}")

    for tag, d in (("Fish", fish), ("Multi", multi)):
        cal = glob.glob(str(d / "*_calibration.json"))
        r = json.loads(Path(cal[0]).read_text()) if cal else {}
        add(f"{tag}NtcPAuto", r.get("ntc_p05_autonomous"))
        add(f"{tag}NtcPRingZero", r.get("ntc_p05_ring0"))
        add(f"{tag}NtcPRingOne", r.get("ntc_p05_ring1"))
        add(f"{tag}NtcPRingTwo", r.get("ntc_p05_ring2"))
        add(f"{tag}NtcQAuto", r.get("ntc_q_autonomous"))
        add(f"{tag}NtcQSpill", r.get("ntc_q_spillover"))
        add(f"{tag}AutoHits", int(r.get("n_autonomous_hits", 0)))
        add(f"{tag}SpillHits", int(r.get("n_spillover_hits", 0)))
        add(f"{tag}AutoFdp", r.get("ntc_fdp_autonomous"), "{:.2f}")
        add(f"{tag}SpillFdp", r.get("ntc_fdp_spillover"), "{:.2f}")
        add(f"{tag}NTests", int(r.get("n_tests", 0)))
        af = d / "artifact_fraction.json"
        a = json.loads(af.read_text()) if af.exists() else {}
        add(f"{tag}ArtifactFrac", a.get("r2_ring0_minus_last"))
        add(f"{tag}AlphaRingZero", a.get("alpha_ring0"))
        add(f"{tag}ArtifactTargets", int(a.get("n_targets", 0)))
        pr = d / "prediction.json"
        pz = json.loads(pr.read_text()) if pr.exists() else {}
        for k, v in pz.items():
            key = (
                k.replace("replogle_k562_gwps", "Rep")
                .replace("go", "Go")
                .replace(":", "")
                .replace("autonomous", "Auto")
                .replace("spillover", "Spill")
            )
            add(f"{tag}Pred{key}", v.get("mean_r"), "{:.2f}")
            add(f"{tag}PredNull{key}", v.get("null_mean_r"), "{:.2f}")
        rk = d / "niche_ranking.csv"
        if rk.exists():
            df = pd.read_csv(rk)
            add(f"{tag}TopTarget", str(df.iloc[0]["target"]), "{}")
            add(f"{tag}TopScore", float(df.iloc[0]["score"]), "{:.2f}")
            add(f"{tag}NtcScoreQ", float(df["ntc_score_q95"].iloc[0]), "{:.2f}")
            add(f"{tag}NAboveNtc", int((df["score"] > df["ntc_score_q95"]).sum()))
            add(f"{tag}NRanked", len(df))
    # Runs quoted in the prose, pinned by hash (NOTEBOOK 2026-10-05). Picking the last row per
    # setting took a bin-sensitivity rerun instead of the pre-registered primary tile run.
    summ = pd.read_csv(ROOT / "results" / "summary" / "real_data_calibration.csv")
    pinned = {
        "EOneGlobal": "5d30bb4682",  # Perturb-FISH E1, global strata
        "EOneTile": "8c106a7091",  # Perturb-FISH E1, 250 um tiles, bins 0/15/30/60 (primary)
        "FishAnalytic": "246b4deb3e",  # Perturb-FISH E2, 40-centre basis, analytic SEs
    }
    for tag, run in pinned.items():
        r = summ[(summ["run"] == run) & (summ["dataset"] == "perturb_fish")]
        if len(r):
            r = r.iloc[0]
            add(f"{tag}NTests", int(r["n_tests"]))
            add(f"{tag}NtcP", float(r["ntc_p05"]))
            add(
                f"{tag}NtcPRingZero",
                float(r["ntc_p05_r0"])
                if "ntc_p05_r0" in r and np.isfinite(r["ntc_p05_r0"])
                else None,
            )
            add(f"{tag}AutoHits", int(r["autonomous_hits"]))
            add(f"{tag}SpillHits", int(r["spillover_hits"]))
            for col, name in (
                ("ntc_p05_auto", "Auto"),
                ("ntc_p05_r1", "RingOne"),
                ("ntc_p05_r2", "RingTwo"),
            ):
                v = float(r[col]) if np.isfinite(r[col]) else None
                add(f"{tag}NtcP{name}", v)
    m1 = summ[(summ["run"] == "53c85fb53d") & (summ["dataset"] == "perturb_multi")]  # E1 global
    if len(m1):
        r = m1.iloc[0]
        add("MultiEOneNtcP", float(r["ntc_p05"]))
        add("MultiEOneNTests", int(r["n_tests"]))
    ht = ROOT / "results" / "summary" / "heldout_technology.json"
    if ht.exists():
        h = json.loads(ht.read_text())
        add("HeldoutRho", h["spearman"], "{:.2f}")
        add("HeldoutNull", h["null_mean"], "{:.2f}")
        add("HeldoutP", h["empirical_p"], "{:.2f}")
        add("HeldoutOverlap", int(h["n_overlapping_targets"]))
    cl = TAB / "clonality.csv"
    if cl.exists():
        c = pd.read_csv(cl).set_index("dataset")
        for ds, tag in (
            ("perturb_fish", "Fish"),
            ("perturb_multi", "Multi"),
            ("perturb_map", "Map"),
            ("perturb_dbit", "Dbit"),
            ("spatial_perturbseq", "Stereo"),
        ):
            if ds in c.index:
                add(f"{tag}ClonRatio", float(c.loc[ds, "ratio"]), "{:.0f}")
                add(f"{tag}ClonZ", float(c.loc[ds, "clonality_z"]), "{:.0f}")
                add(f"{tag}MisCor", float(c.loc[ds, "misassign_cor"]), "{:.2f}")
                for key, suffix in (
                    ("ratio_cond", "ClonRatioCond"),
                    ("ratio_cond_lo", "ClonCondLo"),
                    ("ratio_cond_hi", "ClonCondHi"),
                    ("detection_factor", "ClonDetectFactor"),
                ):
                    if key in c.columns and pd.notna(c.loc[ds, key]):
                        v = float(c.loc[ds, key])
                        # two decimals below 2, where one would hide whether a ratio clears 1
                        add(f"{tag}{suffix}", v, "{:.2f}" if abs(v) < 2 else "{:.1f}")
    for tag in ("EOneTile", "ETwoPerm"):
        for sdtag in ("Half", "One", "Two"):
            for suffix in ("MinRecipients", "MaxPower", "MaxRecipients"):
                macros.setdefault(f"Power{tag}{sdtag}{suffix}", "n/a")
    pw = TAB / "power_summary.csv"
    if pw.exists():
        ps = pd.read_csv(pw)
        for est, tag in (("E1_tile", "EOneTile"), ("E2_spatial_perm", "ETwoPerm")):
            sub = ps[ps["estimator"] == est]
            for sd, sdtag in ((0.5, "Half"), (1.0, "One"), (2.0, "Two")):
                ss = sub[sub["spill_lfc_sd"] == sd]
                if len(ss):
                    ok = ss[ss["power"] >= 0.8]
                    add(
                        f"Power{tag}{sdtag}MinRecipients",
                        float(ok["ntc_recipients"].min()) if len(ok) else None,
                        "{:.0f}",
                    )
                    add(f"Power{tag}{sdtag}MaxPower", float(ss["power"].max()), "{:.2f}")
                    add(
                        f"Power{tag}{sdtag}MaxRecipients",
                        float(ss["ntc_recipients"].max()),
                        "{:.0f}",
                    )
    sbf = TAB / "sibling.csv"
    if sbf.exists():
        sb = pd.read_csv(sbf)
        row = sb[(sb["scenario"] == "clonal") & (sb["detection"] == 0.4)]
        if len(row):
            r = row.iloc[0]
            add("SibPiClonalLow", float(r["pi"]), "{:.2f}")
            add("SibRUncAuto", float(r["r_unc_auto"]), "{:.2f}")
            add("SibRCorAuto", float(r["r_cor_auto"]), "{:.2f}")
            add("SibRUncSpill", float(r["r_unc_spill"]), "{:.2f}")
            add("SibRCorSpill", float(r["r_cor_spill"]), "{:.2f}")
    sr = sorted(RES.glob("*/sibling_real.json"), key=lambda f: f.stat().st_mtime)
    if sr:
        j = json.loads(sr[-1].read_text())
        add("SibRealNTargets", int(j.get("n_targets", 0)))
        add("SibRealPiMedian", j.get("pi_median"), "{:.2f}")
        iqr = j.get("pi_iqr")
        macros["SibRealPiIqr"] = f"{iqr[0]:.2f} to {iqr[1]:.2f}" if iqr else "n/a"
        add("SibRealAgreeCor", j.get("sign_agreement_corrected"), "{:.2f}")
        add("SibRealAgreeUnc", j.get("sign_agreement_uncorrected"), "{:.2f}")
        add("SibRealRCor", j.get("r_corrected"), "{:.2f}")
    third_pass_macros(add, macros)
    fourth_pass_macros(add, macros)
    lines = [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in macros.items()]
    (TAB / "numbers.tex").write_text("\n".join(lines) + "\n")


def third_pass_macros(add, macros: dict[str, object]) -> None:
    """Macros for the 2026-10-24 review pass (CRITIQUE.md, NOTEBOOK.md of that date)."""
    # the published design run on real Perturb-FISH (configs/e0_published_perturb_fish.yaml)
    e0 = [
        q
        for q in RES.glob("*/perturb_fish_calibration.json")
        if json.loads(q.read_text()).get("targets") and _cfg_get(q.parent, "estimator") == "E0"
    ]
    if e0:
        r = json.loads(sorted(e0, key=lambda q: q.stat().st_mtime)[-1].read_text())
        add("EZeroRealTests", int(r["n_tests"]))
        add("EZeroRealAutoHits", int(r["n_autonomous_hits"]))
        add("EZeroRealSpillHits", int(r["n_spillover_hits"]))
        add("EZeroRealNtcP", r["ntc_fraction_p_below_0.05"], "{:.3f}")
        add("EZeroRealNtcQ", r["ntc_fraction_q_below_fdr"], "{:.3f}")
        add("EZeroRealTargetQ", r["target_fraction_q_below_fdr"], "{:.3f}")
        add("EZeroRealSpillFdp", r.get("ntc_fdp_spillover"), "{:.2f}")

    # clone-level null against the cell-level null, same strata (results/summary table)
    cal = RES / "summary" / "real_data_calibration.csv"
    if cal.exists():
        d = pd.read_csv(cal)
        d = d[(d["dataset"] == "perturb_fish") & (d["estimator"] == "E1")]
        for tag, sel in (
            ("Clone", d[d["perm_null"] == "clone"] if "perm_null" in d.columns else d.iloc[:0]),
            ("Cell", d[(d["tile_um"] == 0) & (d.get("perm_null", "cell") == "cell")]),
        ):
            if len(sel):
                row = sel.iloc[-1]
                add(f"{tag}NullTests", int(row["n_tests"]))
                add(f"{tag}NullNtcP", float(row["ntc_p05"]), "{:.3f}")
                add(f"{tag}NullNtcRZero", float(row["ntc_p05_r0"]), "{:.3f}")
                add(f"{tag}NullSpillFdp", float(row["spill_fdp_ntc"]), "{:.2f}")
                add(f"{tag}NullSpillHits", int(row["spillover_hits"]))

    # clone linkage radius chosen from the data
    cr = RES / "clone_radius" / "perturb_fish.csv"
    crj = RES / "clone_radius" / "perturb_fish.json"
    if cr.exists() and crj.exists():
        tab = pd.read_csv(cr).set_index("radius_um")
        j = json.loads(crj.read_text())
        add("FishCellNullRatio", float(tab.loc[0.0, "ratio"]), "{:.2f}")
        add("FishCellNullRatioLo", float(tab.loc[0.0, "ratio_lo"]), "{:.2f}")
        add("FishCellNullRatioHi", float(tab.loc[0.0, "ratio_hi"]), "{:.2f}")
        add("FishCloneRadius", int(j["chosen_radius_um"]))
        add("FishNClones", int(j["n_clones_at_chosen"]))
        add("FishCellsPerClone", float(j["cells_per_clone"]), "{:.2f}")

    # simulator clonality against the real screens
    sr = RES / "simulator_realism" / "summary.csv"
    if sr.exists():
        d = pd.read_csv(sr).set_index("scenario")
        for scen, tag in (
            ("spill", "SimSpill"),
            ("spill_clonal", "SimClonal"),
            ("spill_misassign", "SimMisassign"),
            ("everything", "SimEverything"),
        ):
            if scen in d.index:
                add(f"{tag}Ratio", float(d.loc[scen, "ratio_cell_null"]), "{:.1f}")
                add(f"{tag}RatioLo", float(d.loc[scen, "ratio_cell_null_lo"]), "{:.1f}")
                add(f"{tag}RatioHi", float(d.loc[scen, "ratio_cell_null_hi"]), "{:.1f}")
        macros.setdefault("SimFishObsRatio", macros.get("FishCellNullRatio", "n/a"))

    # stability of the surviving calls across tile size and binning
    st = RES / "summary" / "call_stability.json"
    if st.exists():
        j = json.loads(st.read_text())
        add("StabNCalls", int(j["n_distinct_calls"]))
        add("StabNReproduced", int(j["n_reproduced_in_2plus"]))
        fs = j.get("followup_states", {})
        add("StabPairsAbsent", int(fs.get("absent", 0)))
        add("StabPairsNotIdentified", int(fs.get("not_identified", 0)))
        add("StabPairsIdentNotCalled", int(fs.get("identified_not_called", 0)))
        add("StabNRuns", len(j.get("runs", [])))

    # recipient cells against independent units
    ru = RES / "recipient_units" / "perturb_fish.json"
    if ru.exists():
        j = json.loads(ru.read_text())
        for ring, tag in (("ring0", "RZero"), ("ring1", "ROne"), ("ring2", "RTwo")):
            k = j["by_kind"].get(ring)
            if k:
                add(f"Recip{tag}", float(k["median_recipients"]), "{:.0f}")
                add(f"Donor{tag}", float(k["median_donor_clones"]), "{:.1f}")
                add(f"ExpEff{tag}", float(k["median_exposure_effect"]), "{:.1f}")


def fourth_pass_macros(add, macros: dict[str, object]) -> None:
    """Macros for the 2026-10-25 pass: T-cell contrast, published agreement, replication."""
    # T-cell recipient runs, one per (estimator, null, tiles)
    runs = []
    for q in RES.glob("*/perturb_fish_calibration.json"):
        d = q.parent
        if _cfg_get(d, "control_policy") != "recipient_type":
            continue
        est = _cfg_get(d, "estimator", "E1")
        if est not in ("E0", "E1"):
            continue  # the external baselines have their own macros
        null = _cfg_get(d, "perm_null", "cell")
        tile = _cfg_get(d, "tile_um", 0) or 0
        tag = (
            "TcEZero"
            if est == "E0"
            else ("TcClone" if null == "clone" else ("TcTile" if tile else "TcEOne"))
        )
        runs.append((tag, d, q.stat().st_mtime))
    seen = {}
    for tag, d, _mt in sorted(runs, key=lambda r: r[2]):
        seen[tag] = d
    for tag, d in seen.items():
        r = json.loads((d / "perturb_fish_calibration.json").read_text())
        add(f"{tag}Tests", int(r["n_tests"]))
        add(f"{tag}SpillHits", int(r["n_spillover_hits"]))
        add(f"{tag}NtcP", r.get("ntc_p05_spillover"), "{:.3f}")
        add(f"{tag}NtcQ", r.get("ntc_q_spillover"), "{:.3f}")
        add(f"{tag}NtcRZero", r.get("ntc_p05_ring0"), "{:.3f}")
        add(f"{tag}NtcROne", r.get("ntc_p05_ring1"), "{:.3f}")
        add(f"{tag}NtcRTwo", r.get("ntc_p05_ring2"), "{:.3f}")
        add(f"{tag}SpillFdp", r.get("ntc_fdp_spillover"), "{:.2f}")
        ag = d / "published_tcell_agreement.json"
        if ag.exists():
            j = json.loads(ag.read_text())
            add(f"{tag}PubHits", int(j["published_hits_total"]))
            add(f"{tag}PubHitsCalled", int(j["published_hits_we_call"]))
            add(f"{tag}PubRho", j["median_spearman"], "{:.2f}")
            add(f"{tag}Calls", int(j["our_calls_total"]))
    # agreement of autonomous estimates with the published FR-Perturb profiles
    ag = sorted(RES.glob("*/published_autonomous_agreement.json"), key=lambda q: q.stat().st_mtime)
    if ag:
        j = json.loads(ag[-1].read_text())
        add("PubAutoTargets", int(j["n_targets"]))
        add("PubAutoRho", j["median_spearman"], "{:.2f}")
        add("PubAutoNullRho", j["mismatched_target_null_median"], "{:.2f}")
        add("PubAutoNullQ", j["mismatched_target_null_q95"], "{:.2f}")
        add("PubAutoAbove", int(j["targets_above_null_q95"]))
        add("PubAutoHits", int(j["published_hits_total"]))
        add("PubAutoHitsCalled", int(j["published_hits_we_call"]))
    # cross-section replication on Perturb-Multi
    sr = RES / "section_replication" / "summary.json"
    mn = RES / "section_replication" / "mismatched_null.json"
    if sr.exists():
        j = json.loads(sr.read_text())
        a = j.get("autonomous_ring-1", {})
        add("RepSections", len(j.get("sections", [])))
        add("RepTargets", int(a.get("n_targets", 0)))
        add("RepRho", a.get("median_spearman_targets"), "{:.2f}")
        add("RepCallsMade", int(a.get("calls_made", 0)))
        add("RepCallsReplicated", int(a.get("calls_replicated", 0)))
    if mn.exists():
        j = json.loads(mn.read_text())
        add("RepNullRho", j["mismatched_median"], "{:.2f}")
        add("RepNullQ", j["mismatched_q95"], "{:.2f}")
        add("RepAbove", int(j["targets_above_mismatched_q95"]))
    # the pooled primary run on all 11 Perturb-Multi sections against the five-section run
    for q in RES.glob("*/perturb_multi_calibration.json"):
        d = q.parent
        kw = _cfg_get(d, "dataset_kwargs") or {}
        batches = list((kw.get("perturb_multi") or {}).get("batches") or [])
        if _cfg_get(d, "estimator", "E1") != "E1" or _cfg_get(d, "tile_um", 0):
            continue
        tag = "MultiAll" if len(batches) == 11 else ("MultiFive" if len(batches) == 5 else None)
        if tag is None:
            continue
        r = json.loads(q.read_text())
        add(f"{tag}Sections", len(batches))
        add(f"{tag}Tests", int(r["n_tests"]))
        add(f"{tag}NtcTests", int(r["n_ntc_tests"]))
        add(f"{tag}NtcP", r["ntc_fraction_p_below_0.05"], "{:.3f}")
        add(f"{tag}AutoHits", int(r["n_autonomous_hits"]))
        add(f"{tag}AutoFdp", r.get("ntc_fdp_autonomous"), "{:.2f}")
        add(f"{tag}SpillHits", int(r["n_spillover_hits"]))
    # external baselines (E5 NCEM-style, E6 squidpy) on Perturb-FISH, NTC and T-cell recipients
    for q in RES.glob("*/perturb_fish_calibration.json"):
        d = q.parent
        est = _cfg_get(d, "estimator", "E1")
        if est not in ("E5", "E6"):
            continue
        pol = "Tc" if _cfg_get(d, "control_policy") == "recipient_type" else "Ntc"
        tag = ("Ncem" if est == "E5" else "Squid") + pol
        r = json.loads(q.read_text())
        add(f"{tag}Tests", int(r["n_tests"]))
        add(f"{tag}NtcP", r["ntc_fraction_p_below_0.05"], "{:.3f}")
        add(f"{tag}NtcQ", r["ntc_fraction_q_below_fdr"], "{:.3f}")
        add(f"{tag}SpillHits", int(r["n_spillover_hits"]))
        add(f"{tag}SpillFdp", r.get("ntc_fdp_spillover"), "{:.2f}")
        add(f"{tag}AutoHits", int(r["n_autonomous_hits"]))
        add(f"{tag}AutoFdp", r.get("ntc_fdp_autonomous"), "{:.2f}")
        add(f"{tag}NtcPSpill", r.get("ntc_p05_spillover"), "{:.3f}")
        ag = d / "published_tcell_agreement.json"
        if ag.exists():
            j = json.loads(ag.read_text())
            add(f"{tag}PubHitsCalled", int(j["published_hits_we_call"]))
    # external baselines on the simulator
    ext = [
        d
        for d in RES.glob("*/")
        if (d / "config.yaml").exists()
        and "E5_ncem" in (d / "config.yaml").read_text()
        and (d / "benchmark_summary.csv").exists()
    ]
    if ext:
        s = pd.read_csv(sorted(ext, key=lambda d: d.stat().st_mtime)[-1] / "benchmark_summary.csv")
        sp = s[(s["kind"] == "spillover") & (s["ring"] >= 0)]
        agg = (
            sp.groupby(["scenario", "estimator"])[["ntc_fpr_p05", "power_q", "fdp_q"]]
            .mean()
            .round(2)
            .reset_index()
            .rename(
                columns={
                    "ntc_fpr_p05": "NTC FP (P<0.05)",
                    "power_q": "power (q<0.1)",
                    "fdp_q": "FDP (q<0.1)",
                }
            )
        )
        (TAB / "external_benchmark.tex").write_text(
            agg.to_latex(index=False, na_rep="--", float_format="%.2f", escape=True)
        )
        for est, tag in (
            ("E1", "BenchEOne"),
            ("E5_ncem", "BenchNcem"),
            ("E6_squidpy", "BenchSquid"),
        ):
            for scen, stag in (
                ("no_effect", "Null"),
                ("spill", "Spill"),
                ("spill_clonal", "Clonal"),
            ):
                g = s[
                    (s["estimator"] == est) & (s["scenario"] == scen) & (s["kind"] == "spillover")
                ]
                if len(g):
                    add(f"{tag}{stag}NtcFpr", float(g["ntc_fpr_p05"].mean()), "{:.3f}")
                    add(f"{tag}{stag}Power", float(g["power_q"].mean()), "{:.2f}")
                    add(f"{tag}{stag}Fdp", float(g["fdp_q"].mean()), "{:.2f}")
    # E4 against its deep ensemble on the simulator: coverage, null false positives, power
    e4 = [
        d
        for d in RES.glob("*/")
        if (d / "config.yaml").exists()
        and "E4_ens" in (d / "config.yaml").read_text()
        and (d / "benchmark_summary.csv").exists()
    ]
    if e4:
        s = pd.read_csv(sorted(e4, key=lambda d: d.stat().st_mtime)[-1] / "benchmark_summary.csv")
        # at the benchmark size the spillover contrasts of E4 are not identified under the
        # ntc policy (recipients need a graph neighbour of the target in the ring); the
        # autonomous contrast is where the two can be compared
        sp = s[s["kind"] == "autonomous"]
        for est, tag in (("E4", "EFourSingle"), ("E4_ens", "EFourEns")):
            for scen, stag in (
                ("no_effect", "Null"),
                ("spill", "Spill"),
                ("spill_clonal", "Clonal"),
            ):
                g = sp[(sp["estimator"] == est) & (sp["scenario"] == scen)]
                if len(g):
                    add(f"{tag}{stag}Cov", float(g["null_cov95"].mean()), "{:.2f}")
                    add(f"{tag}{stag}NullFpr", float(g["null_fpr_q"].mean()), "{:.2f}")
                    add(f"{tag}{stag}Power", float(g["power_q"].mean()), "{:.2f}")
                    add(f"{tag}{stag}Fdp", float(g["fdp_q"].mean()), "{:.2f}")
                    add(f"{tag}{stag}Auroc", float(g["auroc"].mean()), "{:.2f}")
    # the spillover-scorable variant (30% assigned, any other guide as control)
    e4s = [
        d
        for d in RES.glob("*/")
        if (d / "config.yaml").exists()
        and "E4_ens" in (d / "config.yaml").read_text()
        and "any_other_guide" in (d / "config.yaml").read_text()
        and (d / "benchmark_summary.csv").exists()
    ]
    if e4s:
        s = pd.read_csv(sorted(e4s, key=lambda d: d.stat().st_mtime)[-1] / "benchmark_summary.csv")
        sp = s[(s["kind"] == "spillover") & (s["ring"] > 0)]
        for est, tag in (("E4", "EFourSpSingle"), ("E4_ens", "EFourSpEns")):
            for scen, stag in (
                ("no_effect", "Null"),
                ("spill", "Spill"),
                ("spill_clonal", "Clonal"),
            ):
                g = sp[(sp["estimator"] == est) & (sp["scenario"] == scen)]
                if len(g):
                    add(f"{tag}{stag}Cov", float(g["null_cov95"].mean()), "{:.2f}")
                    add(f"{tag}{stag}NullFpr", float(g["null_fpr_q"].mean()), "{:.2f}")
                    add(f"{tag}{stag}Power", float(g["power_q"].mean()), "{:.2f}")
                    add(f"{tag}{stag}Fdp", float(g["fdp_q"].mean()), "{:.2f}")
                    add(f"{tag}{stag}Auroc", float(g["auroc"].mean()), "{:.2f}")
    # the astrocyte screen: autonomous effects against the published profiles (non-spatial)
    ac = RES / "astrocytes" / "calibration.json"
    ag = RES / "astrocytes" / "published_agreement.json"
    if ac.exists() and ag.exists():
        c = json.loads(ac.read_text())
        j = json.loads(ag.read_text())
        add("AstroCells", int(c["n_cells_used"]))
        add("AstroTargets", int(c["n_targets"]))
        add("AstroTests", int(c["n_tests"]))
        add("AstroCtrlP", c["ntc_fraction_p_below_0.05"], "{:.3f}")
        add("AstroAutoHits", int(c["n_autonomous_hits"]))
        add("AstroPubRho", j["median_spearman"], "{:.2f}")
        add("AstroPubNullRho", j["mismatched_target_null_median"], "{:.2f}")
        add("AstroPubNullQ", j["mismatched_target_null_q95"], "{:.2f}")
        add("AstroPubAbove", int(j["targets_above_null_q95"]))
        add("AstroPubTargets", int(j["n_targets"]))
        add("AstroPubHits", int(j["published_hits_total"]))
        add("AstroPubHitsCalled", int(j["published_hits_we_call"]))
    # annotated-strata runs on Perturb-FISH
    for q in RES.glob("*/perturb_fish_calibration.json"):
        d = q.parent
        ann = _cfg_get(d, "cell_type_annotation")
        if not ann:
            continue
        col = _cfg_get(d, "cell_type_annotation_column", "cell_type_annot")
        tag = "AnnotLeiden" if col == "leiden" else "AnnotTypes"
        r = json.loads(q.read_text())
        add(f"{tag}Tests", int(r["n_tests"]))
        add(f"{tag}NtcP", r["ntc_fraction_p_below_0.05"], "{:.3f}")
        add(f"{tag}NtcRZero", r.get("ntc_p05_ring0"), "{:.3f}")
        add(f"{tag}SpillFdp", r.get("ntc_fdp_spillover"), "{:.2f}")
    ann = RES / "celltypes" / "perturb_fish_annotation.json"
    if ann.exists():
        j = json.loads(ann.read_text())
        add("AnnotClusters", int(j["n_clusters"]))
        for k, v in j["counts"].items():
            add("AnnotN" + "".join(w.capitalize() for w in k.replace("or", "").split()), int(v))
        add("AnnotTcellRecovery", j["author_tcell_in_annotated_tcell"], "{:.2f}")


def fig_tcell() -> None:
    """Published tumour-to-T-cell contrast: reproduction, calibration, and the calibrated rerun."""
    runs = {}
    for q in RES.glob("*/published_tcell_agreement.json"):
        d = q.parent
        if _cfg_get(d, "control_policy") != "recipient_type":
            continue
        est = _cfg_get(d, "estimator", "E1")
        null = _cfg_get(d, "perm_null", "cell")
        tile = _cfg_get(d, "tile_um", 0) or 0
        if est == "E0":
            tag = "published design"
        elif est == "E5":
            tag = "NCEM-style linear"
        elif est == "E6":
            continue  # its outcomes are clusters, not genes: no published-hit comparison
        elif est == "E1":
            tag = (
                "E1, clone null"
                if null == "clone"
                else ("E1, tile strata" if tile else "E1, cell null")
            )
        else:
            continue
        runs[tag] = d
    if not runs:
        return
    order = [
        k
        for k in (
            "published design",
            "NCEM-style linear",
            "E1, cell null",
            "E1, clone null",
            "E1, tile strata",
        )
        if k in runs
    ]
    fig, ax = figure("double", 58, ncols=3)
    # a: our E0 estimate against the published LFC, pooled over targets
    d0 = runs.get("published design")
    if d0 is not None:
        ours = pd.read_csv(glob.glob(str(d0 / "perturb_fish_e*_estimates.csv"))[0])
        ours = ours[(ours["kind"] == "spillover") & ours["identified"]]
        pub = pd.read_csv(
            ROOT / "data/raw/perturb_fish/extras/tumors/processed/finaltables/tcells_LFCs.csv",
            index_col=0,
        )
        xs, ys = [], []
        for target, g in ours.groupby("target"):
            if target in pub.columns and target != "Control":
                g = g.set_index("outcome")
                common = g.index.intersection(pub.index)
                xs.extend(pub.loc[common, target].astype(float))
                ys.extend(g.loc[common, "estimate"].astype(float))
        ax[0].scatter(xs, ys, s=3, alpha=0.4, color=COLOR["new"], linewidths=0)
        ax[0].axhline(0, color=COLOR["nominal"], lw=0.4)
        ax[0].axvline(0, color=COLOR["nominal"], lw=0.4)
        ax[0].set_xlabel("Published log fold change\n(FR-Perturb, T cells)")
        ax[0].set_ylabel("This work, same contrast\n(log-normalised difference)")
    # b: non-targeting rate at p<0.05 and published-hit recovery per configuration
    ntc = [json.loads((runs[k] / "published_tcell_agreement.json").read_text()) for k in order]
    x = np.arange(len(order))
    ax[1].bar(x, [j["ntc_p05_spillover"] for j in ntc], color=COLOR["ntc"])
    ax[1].axhline(0.05, color=COLOR["nominal"], ls=(0, (3, 2)), lw=0.6)
    ax[1].set_xticks(x)
    ax[1].set_xticklabels(order, rotation=30, ha="right")
    ax[1].set_ylabel("Non-targeting pseudo-targets\nwith P < 0.05 (T-cell recipients)")
    ax[2].bar(
        x - 0.2,
        [j["published_hits_total"] for j in ntc],
        width=0.4,
        color=COLOR["old"],
        label="published, q < 0.1",
    )
    ax[2].bar(
        x + 0.2,
        [j["published_hits_we_call"] for j in ntc],
        width=0.4,
        color=COLOR["new"],
        label="also called here",
    )
    ax[2].set_xticks(x)
    ax[2].set_xticklabels(order, rotation=30, ha="right")
    ax[2].set_ylabel("Published T-cell effects")
    ax[2].set_ylim(0, 1.35 * max(j["published_hits_total"] for j in ntc))
    ax[2].legend(loc="upper left", ncol=1)
    for a_, letter in zip(ax, "abc"):
        panel_label(a_, letter)
    fig.subplots_adjust(wspace=0.5)
    save(fig, FIG / "fig7_tcell")


def _cfg_get(d: Path, key: str, default: object = None) -> object:
    f = d / "config.yaml"
    if not f.exists():
        return default
    import yaml

    return (yaml.safe_load(f.read_text()) or {}).get(key, default)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fish", required=True)
    ap.add_argument("--multi", required=True)
    ap.add_argument("--bench", default=None)
    ap.add_argument("--gate", default=None)
    a = ap.parse_args()
    FIG.mkdir(parents=True, exist_ok=True)
    TAB.mkdir(parents=True, exist_ok=True)
    apply_style()
    fish, multi = Path(a.fish), Path(a.multi)
    fig_clonality()
    fig_tcell()
    fig_calibration(fish, multi)
    fig_benchmark(Path(a.bench) if a.bench else None, Path(a.gate) if a.gate else None)
    fig_ranking(fish)
    tables(fish, multi)
    fig_power_ablation_sibling()
    numbers(fish, multi, Path(a.gate) if a.gate else None)
    print("figures in", FIG, "tables in", TAB)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
