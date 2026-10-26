"""Deep-ensemble E4: wider intervals than one member, same estimand."""

from __future__ import annotations

from spatialspill.estimators import E4GNN, E4Ensemble
from spatialspill.estimators.groups import GroupConfig
from spatialspill.exposure import compute_exposure
from spatialspill.outcomes import lognorm
from tests.conftest import make_toy


def test_ensemble_combines_members_and_widens_intervals():
    a = make_toy(n=1500, n_genes=5, n_samples=2, seed=5, field_um=1500.0)
    m = (a.obs["target"] == "GENE_A").to_numpy()
    a.X[m, 0] += 20
    exp = compute_exposure(a, [0, 15, 30])
    Y = lognorm(a)
    g = GroupConfig(control_policy="unperturbed", clean_controls=False)
    kw = dict(min_cells=3, device="cpu", epochs=60, n_boot=50, groups=g)
    single = E4GNN(seed=0, **kw).fit(a, exp, Y, list(a.var_names)).df
    ens = E4Ensemble(n_members=2, seed=0, **kw).fit(a, exp, Y, list(a.var_names)).df
    key = (
        (ens.target == "GENE_A")
        & (ens.kind == "autonomous")
        & (ens.cell_type == "all")
        & (ens.outcome == "G0")
    )
    row = ens[key].iloc[0]
    assert row["estimate"] > 0.3 and row["identified"]
    assert row["se_between"] >= 0 and row["se"] >= row["se_within"]
    assert set(ens.columns) >= {"estimate", "se", "pvalue", "identified", "se_within", "se_between"}
    assert len(ens) == len(single)
