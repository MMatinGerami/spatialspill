"""Two baselines that stand in for methods the field already uses, run through the same
non-targeting calibration as the ladder.

E5, NCEM-style joint linear model. Node-centric expression models (Fischer, Schaar and Theis,
Nat Biotechnol 2023, doi:10.1038/s41587-022-01467-z) regress a cell's expression on its own
identity and on the composition of its neighbourhood within a radius, all neighbour types at
once, by ordinary least squares. The perturbation-screen version here regresses every gene on
sample and cell-type dummies, dummies for the cell's own guide label, and the count of each
guide label among its neighbours within D_max, for every target and every non-targeting guide
jointly. The autonomous effect of target k is the own-label coefficient, the spillover effect
is the neighbour-count coefficient; standard errors are heteroskedasticity-robust (HC1) and
p-values come from the t distribution. This is a reimplementation of the design, not a run of
the ncem package, and is named accordingly.

E6, squidpy neighbourhood enrichment. ``squidpy.gr.nhood_enrichment`` (Palla et al., Nat Methods
2022, doi:10.1038/s41592-021-01358-2) compares the observed number of edges between two labels
with a null obtained by permuting labels over all cells and reports a z-score. The common use
for perturbations labels perturbed cells by target and the remaining cells by an expression
cluster, and reads a large z for (target, cluster) as the target reshaping its neighbourhood.
Here eligible recipients are clustered by k-means on principal components, perturbed cells carry
their target label, non-targeting guides are labels too, and the squidpy function is called as
is. The permutation it runs is the cell-level null of Section 5.2 of docs/estimands.md, so this
baseline inherits that null's behaviour by construction.

Both report rows in the ladder's table format so ``calibration_summary`` scores them like E1.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import stats

from spatialspill.estimators.base import EstimateTable, Estimator
from spatialspill.estimators.e2_glm import _ols_multi
from spatialspill.estimators.groups import GroupConfig, eligible_recipients
from spatialspill.exposure import Exposure


def _dummies(values: np.ndarray, drop_first: bool = True) -> tuple[np.ndarray, list[str]]:
    codes, names = pd.factorize(pd.Series(values).astype(str))
    D = np.zeros((len(codes), len(names)), dtype=np.float64)
    D[np.arange(len(codes)), codes] = 1.0
    if drop_first and len(names) > 1:
        return D[:, 1:], [str(n) for n in names[1:]]
    return D, [str(n) for n in names]


class NCEMLinear(Estimator):
    name = "E5_ncem_linear"

    def __init__(self, min_cells: int = 5, groups: GroupConfig | None = None) -> None:
        self.min_cells = min_cells
        self.groups = groups or GroupConfig()

    def fit(
        self, adata: AnnData, exposure: Exposure, outcomes: np.ndarray, outcome_names: list[str]
    ) -> EstimateTable:
        obs = adata.obs
        Y = np.asarray(outcomes, dtype=np.float64)
        labels = np.asarray(exposure.labels).astype(str)
        is_ntc = obs["is_ntc"].to_numpy()
        is_pert = obs["is_perturbed"].to_numpy()
        ct = obs["cell_type"].astype(str).to_numpy() if "cell_type" in obs else None
        elig = eligible_recipients(exposure, is_ntc, is_pert, self.groups, ct)
        K = len(exposure.targets)
        Z = exposure.label_matrix(labels).toarray()  # own label, n x K
        N = exposure.total_count_matrix().toarray()  # neighbour counts within D_max, n x K
        # the model is fitted on cells that can carry an effect: own-labelled cells and eligible
        # recipients; other cells contribute nothing to either coefficient
        use = elig | (Z.sum(axis=1) > 0)
        parts = [np.ones((int(use.sum()), 1))]
        if "sample" in obs and obs["sample"].nunique() > 1:
            parts.append(_dummies(obs["sample"].to_numpy()[use])[0])
        if ct is not None and len(np.unique(ct[use])) > 1:
            parts.append(_dummies(ct[use])[0])
        parts.append(Z[use])
        parts.append(N[use])
        X = np.hstack(parts)
        offset_own = X.shape[1] - 2 * K
        offset_nb = X.shape[1] - K
        B, SE, df = _ols_multi(X, Y[use], None)
        rows: list[dict[str, object]] = []
        n_own = Z[use].sum(axis=0)
        n_exposed = ((N[use] >= 1) & elig[use, None]).sum(axis=0)
        n_ctrl = int(elig[use].sum())
        for k, target in enumerate(exposure.targets):
            for kind, j, nt in (
                ("autonomous", offset_own + k, n_own[k]),
                ("spillover", offset_nb + k, n_exposed[k]),
            ):
                ident = nt >= self.min_cells and n_ctrl >= self.min_cells
                for g, oname in enumerate(outcome_names):
                    est, se = float(B[j, g]), float(SE[j, g])
                    pval = 2 * stats.t.sf(abs(est / se), df) if (ident and se > 0) else np.nan
                    rows.append(
                        {
                            "estimator": self.name,
                            "target": target,
                            "kind": kind,
                            "ring": -1 if kind == "autonomous" else 0,
                            "cell_type": "all",
                            "outcome": oname,
                            "estimate": est,
                            "se": se,
                            "ci_low": est - 1.96 * se,
                            "ci_high": est + 1.96 * se,
                            "pvalue": pval,
                            "n_treated": int(nt),
                            "n_control": n_ctrl,
                            "identified": bool(ident and np.isfinite(pval)),
                        }
                    )
        tab = EstimateTable()
        tab.add(rows)
        return tab


class SquidpyNhood(Estimator):
    name = "E6_squidpy_nhood"

    def __init__(
        self,
        min_cells: int = 5,
        groups: GroupConfig | None = None,
        n_clusters: int = 10,
        n_pcs: int = 20,
        n_perms: int = 200,
        seed: int = 0,
    ) -> None:
        self.min_cells = min_cells
        self.groups = groups or GroupConfig()
        self.n_clusters = n_clusters
        self.n_pcs = n_pcs
        self.n_perms = n_perms
        self.seed = seed

    def fit(
        self, adata: AnnData, exposure: Exposure, outcomes: np.ndarray, outcome_names: list[str]
    ) -> EstimateTable:
        import squidpy as sq
        from sklearn.cluster import KMeans
        from sklearn.decomposition import PCA

        obs = adata.obs
        Y = np.asarray(outcomes, dtype=np.float32)
        labels = np.asarray(exposure.labels).astype(str)
        is_ntc = obs["is_ntc"].to_numpy()
        is_pert = obs["is_perturbed"].to_numpy()
        ct = obs["cell_type"].astype(str).to_numpy() if "cell_type" in obs else None
        elig = eligible_recipients(exposure, is_ntc, is_pert, self.groups, ct)
        # every guide-carrying cell keeps its label (targets and non-targeting pseudo-targets);
        # recipients are the eligible cells without a guide and get an expression cluster. The
        # squidpy design has no notion of a confirmed recipient, so under the "ntc" policy, whose
        # recipients all carry a guide, the unlabelled cells are clustered instead, which is how
        # the method is used in practice.
        own = labels != "none"
        rec = elig & ~own
        if rec.sum() < self.n_clusters:
            rec = ~own
        key = np.full(adata.n_obs, "other", dtype=object)
        if rec.sum() >= self.n_clusters:
            pcs = PCA(
                n_components=min(self.n_pcs, Y.shape[1] - 1), random_state=self.seed
            ).fit_transform(Y[rec])
            km = KMeans(n_clusters=self.n_clusters, n_init=3, random_state=self.seed).fit(pcs)
            key[rec] = [f"cluster_{c}" for c in km.labels_]
        key[own] = labels[own]
        tmp = AnnData(obs=pd.DataFrame(index=adata.obs_names))
        tmp.obsm["spatial"] = np.asarray(adata.obsm["spatial"])
        tmp.obs["nhood_label"] = pd.Categorical(key)
        # the neighbourhood is the one every other estimator uses: all cells within D_max
        W = exposure.rings[0].copy()
        for R in exposure.rings[1:]:
            W = W + R
        tmp.obsp["spatial_connectivities"] = (W > 0).astype(np.float32).tocsr()
        res = sq.gr.nhood_enrichment(
            tmp,
            cluster_key="nhood_label",
            n_perms=self.n_perms,
            seed=self.seed,
            copy=True,
            show_progress_bar=False,
        )
        zs = res["zscore"] if isinstance(res, dict) else res.zscore
        cats = list(tmp.obs["nhood_label"].cat.categories)
        clusters = [c for c in cats if str(c).startswith("cluster_")]
        counts = tmp.obs["nhood_label"].value_counts()
        rows: list[dict[str, object]] = []
        for target in exposure.targets:
            if target not in cats:
                continue
            i = cats.index(target)
            nt = int(counts.get(target, 0))
            for c in clusters:
                j = cats.index(c)
                z = float(zs[i, j])
                ident = nt >= self.min_cells and int(counts[c]) >= self.min_cells and np.isfinite(z)
                rows.append(
                    {
                        "estimator": self.name,
                        "target": target,
                        "kind": "spillover",
                        "ring": 0,
                        "cell_type": "all",
                        "outcome": c,
                        "estimate": z,
                        "se": 1.0,
                        "ci_low": z - 1.96,
                        "ci_high": z + 1.96,
                        "pvalue": float(2 * stats.norm.sf(abs(z))) if ident else np.nan,
                        "n_treated": nt,
                        "n_control": int(counts[c]),
                        "identified": bool(ident),
                    }
                )
        tab = EstimateTable()
        tab.add(rows)
        return tab
