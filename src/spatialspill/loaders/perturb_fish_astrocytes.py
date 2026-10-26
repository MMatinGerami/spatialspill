"""Loader for the Perturb-FISH astrocyte screen (Binan et al., Cell 2025), non-spatial.

Data: Brain Image Library doi:10.35077/ace-gem-get, ``astrocytes/processed/finaltables``.
iPSC-derived astrocytes, CRISPRi, 127 targets plus two control guide classes, 277-gene panel.

The deposit holds the counts of 14,926 QC-passing perturbed cells and their design, but no cell
identifier that links a row to a position: the authors wrote the expression table without its
index column and did not deposit the (well, index) table or their segmentation
(reports/audit/perturb_fish_astrocytes_inspection.md). The AnnData therefore has no
``obsm["spatial"]``; ``uns["spatialspill"]["spatial"]`` is ``False`` and only the autonomous
contrast is estimable. Cells carrying two guide classes are labelled ``multi`` and are neither
perturbed nor control.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata import AnnData

from spatialspill.schema import NONE_LABEL, NTC_LABEL, SpatialScreenSchema

CONTROL_CLASSES = ("Control_NT", "Control_ST")


def load_perturb_fish_astrocytes(
    raw_dir: str | Path = "data/raw/perturb_fish/astrocytes",
) -> AnnData:
    ft = Path(raw_dir) / "processed" / "finaltables"
    X = pd.read_csv(ft / "merfish_perturbed_cells_astrocytes.csv")
    D = pd.read_csv(ft / "perturbation_design_astrocytes.csv", index_col=0)  # targets x cells
    if D.shape[1] != X.shape[0]:
        raise ValueError(f"design has {D.shape[1]} cells, counts have {X.shape[0]} rows")
    classes = np.asarray(D.index.astype(str))
    M = (D.to_numpy() > 0).T  # cells x classes
    n_classes = M.sum(axis=1)
    first = M.argmax(axis=1)
    guide = np.where(n_classes == 1, classes[first], np.where(n_classes == 0, NONE_LABEL, "multi"))
    guide = guide.astype(object)
    is_ntc = np.isin(guide, CONTROL_CLASSES)
    target = np.where(is_ntc, NTC_LABEL, guide).astype(object)
    obs = pd.DataFrame(
        {
            "guide": guide.astype(str),
            "target": target.astype(str),
            "is_ntc": is_ntc,
            "is_perturbed": (~is_ntc) & (guide != NONE_LABEL) & (guide != "multi"),
            "n_guides": n_classes.astype(int),
            "guide_confidence": np.where(n_classes >= 1, 1.0, np.nan),
            "sample": "astrocytes_pooled",
            "batch": "astrocytes_pooled",
            "cell_type": "astrocyte",
            "total_counts": X.sum(axis=1).to_numpy(),
        },
        index=[f"cell_{i + 1}" for i in range(X.shape[0])],
    )
    adata = AnnData(X=sp.csr_matrix(X.to_numpy().astype(np.float32)), obs=obs)
    adata.var_names = [str(g) for g in X.columns]
    adata.var["is_blank"] = False
    adata.uns["spatialspill"] = SpatialScreenSchema(
        technology="Perturb-FISH (MERFISH), in vitro",
        dataset="BIL ace-gem-get astrocytes",
        organism="Homo sapiens iPSC-derived astrocytes",
        units="none",
        notes={
            "source": "doi:10.35077/ace-gem-get astrocytes/processed/finaltables",
            "spatial": "False: no cell identifier links rows to positions in the deposit",
            "controls": "Control_NT and Control_ST are the two control guide classes",
            "multi": "cells with two guide classes labelled 'multi', excluded from both roles",
        },
    ).to_uns()
    adata.uns["spatialspill"]["spatial"] = False
    return adata
