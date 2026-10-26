"""E4 with deep-ensemble uncertainty.

The bootstrap of :class:`E4GNN` measures the sampling variability of the recipient set for one
fitted network and nothing else; the fitted function itself varies with the training seed, and
that variation is the model uncertainty the single run leaves out (the module docstring of
:mod:`e4_gnn` says so). A deep ensemble (Lakshminarayanan, Pritzel and Blundell 2017,
arXiv:1612.01474) fits ``n_members`` networks from different seeds on the same data and reads
the counterfactual estimands off each. The ensemble estimate is the mean over members; its
standard error combines the within-member bootstrap variance with the between-member variance
of the estimates, with the small-ensemble correction of Rubin's rules:

    se^2 = mean_m(se_m^2) + (1 + 1/M) * var_m(estimate_m).

Everything else (recipient policy, rings, cell-type groups, identification) is the single-run
E4's. A test is identified when every member identified it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import stats

from spatialspill.estimators.base import EstimateTable, Estimator
from spatialspill.estimators.e4_gnn import E4GNN
from spatialspill.exposure import Exposure

KEY = ["target", "kind", "ring", "cell_type", "outcome"]


class E4Ensemble(Estimator):
    name = "E4_gnn_ensemble"

    def __init__(self, n_members: int = 5, seed: int = 0, **e4_kwargs: object) -> None:
        if n_members < 2:
            raise ValueError("an ensemble needs at least two members")
        self.n_members = n_members
        self.seed = seed
        self.e4_kwargs = e4_kwargs

    def fit(
        self, adata: AnnData, exposure: Exposure, outcomes: np.ndarray, outcome_names: list[str]
    ) -> EstimateTable:
        tables = []
        for m in range(self.n_members):
            member = E4GNN(seed=self.seed + 1000 * m, **self.e4_kwargs)  # type: ignore[arg-type]
            df = member.fit(adata, exposure, outcomes, outcome_names).df
            df["member"] = m
            tables.append(df)
        allm = pd.concat(tables, ignore_index=True)
        g = allm.groupby(KEY, sort=False)
        est = g["estimate"].mean()
        within = g["se"].apply(lambda s: float(np.mean(np.square(s))))
        between = g["estimate"].var(ddof=1).fillna(0.0)
        ident = g["identified"].all() & (g["estimate"].count() == self.n_members)
        n_treated = g["n_treated"].first()
        n_control = g["n_control"].first()
        se = np.sqrt(within + (1.0 + 1.0 / self.n_members) * between)
        with np.errstate(divide="ignore", invalid="ignore"):
            z = est / se
        p = 2 * stats.norm.sf(np.abs(z))
        out = pd.DataFrame(
            {
                "estimator": self.name,
                "estimate": est,
                "se": se,
                "ci_low": est - 1.959964 * se,
                "ci_high": est + 1.959964 * se,
                "pvalue": np.where(ident & np.isfinite(p), p, np.nan),
                "n_treated": n_treated,
                "n_control": n_control,
                "identified": ident & np.isfinite(p),
                "se_within": np.sqrt(within),
                "se_between": np.sqrt(between),
            }
        ).reset_index()
        tab = EstimateTable()
        tab.add([{str(k): v for k, v in r.items()} for r in out.to_dict("records")])
        return tab
