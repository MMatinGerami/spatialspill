"""NCEM-style linear model and squidpy neighbourhood enrichment as calibrated baselines."""

from __future__ import annotations

import numpy as np

from spatialspill.estimators.baselines_external import NCEMLinear, SquidpyNhood
from spatialspill.estimators.groups import GroupConfig
from spatialspill.exposure import compute_exposure
from spatialspill.graphs import GraphConfig, build_graph
from spatialspill.outcomes import lognorm
from tests.conftest import make_toy


def _toy():
    a = make_toy(n=1500, n_genes=6, n_samples=2, seed=3, field_um=1500.0)
    m = (a.obs["target"] == "GENE_A").to_numpy()
    a.X[m, 0] += 20  # a planted autonomous effect on G0
    build_graph(a, GraphConfig(kind="delaunay", max_edge_um=50.0))
    exp = compute_exposure(a, [0, 15, 30])
    return a, exp, lognorm(a)


def test_ncem_recovers_autonomous_and_reports_both_kinds():
    a, exp, Y = _toy()
    df = (
        NCEMLinear(
            min_cells=3, groups=GroupConfig(control_policy="unperturbed", clean_controls=False)
        )
        .fit(a, exp, Y, list(a.var_names))
        .df
    )
    row = df[(df.target == "GENE_A") & (df.kind == "autonomous") & (df.outcome == "G0")].iloc[0]
    assert row["estimate"] > 0.5 and row["pvalue"] < 0.01
    assert set(df["kind"]) == {"autonomous", "spillover"}
    ntc = df[df["target"].str.startswith("NTC:") & df["identified"]]
    assert len(ntc) > 0  # pseudo-targets go through the same model


def test_squidpy_baseline_reports_target_by_cluster_rows():
    a, exp, Y = _toy()
    est = SquidpyNhood(min_cells=3, n_clusters=3, n_perms=20, seed=0)
    df = est.fit(a, exp, Y, list(a.var_names)).df
    assert (df["kind"] == "spillover").all()
    assert df["outcome"].str.startswith("cluster_").all()
    assert np.isfinite(df.loc[df["identified"], "pvalue"]).all()
    assert df["target"].str.startswith("NTC:").any()
