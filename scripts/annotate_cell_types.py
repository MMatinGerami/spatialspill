"""Cell-type annotation for the Perturb-FISH tumour section.

The authors' tables label only the 14,232 T cells; the remaining 172,983 cells are "unknown",
so the sample x cell type strata of the primary analysis contain two strata and the global null
is close to an unstratified permutation. If the regional confounding that only tile strata remove
is cell-type composition, annotating the section should recover part of the calibration without
tiles. Clusters are found on the 500-gene panel (normalise, log1p, PCA, kNN, Leiden) and named by
marker scores; a cluster that matches no marker set is "tumour or other", which is the honest
label for a xenograft panel without tumour-lineage genes.

Usage: uv run python scripts/annotate_cell_types.py --dataset perturb_fish
Writes results/celltypes/<dataset>_cell_types.csv (cell index, cluster, cell_type_annot) and a
marker table; scripts/run_pipeline.py joins it when a config sets ``cell_type_annotation``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from spatialspill.loaders.registry import load_dataset

MARKERS: dict[str, list[str]] = {
    "T cell": ["CD3E", "CD3D", "CD2", "CD8A", "CD4", "IL7R", "TRAC", "CD247"],
    "B cell": ["MS4A1", "CD79A", "CD79B", "CD19"],
    "NK cell": ["NKG7", "GNLY", "KLRD1", "NCAM1"],
    "myeloid": ["CD68", "CD14", "LYZ", "CD163", "ITGAM", "CSF1R", "FCGR3A", "C1QA"],
    "endothelial": ["PECAM1", "VWF", "CDH5", "KDR"],
    "fibroblast": ["COL1A1", "COL1A2", "COL3A1", "ACTA2", "FAP", "PDGFRB", "DCN"],
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"],
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="perturb_fish")
    ap.add_argument("--resolution", type=float, default=1.0)
    ap.add_argument("--n-pcs", type=int, default=30)
    ap.add_argument("--min-score", type=float, default=0.3)
    ap.add_argument("--out", default="results/celltypes")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    adata = load_dataset(a.dataset)
    ad = adata.copy()
    ad = ad[:, ~ad.var["is_blank"].to_numpy()].copy() if "is_blank" in ad.var else ad
    sc.pp.filter_cells(ad, min_counts=20)
    sc.pp.normalize_total(ad)
    sc.pp.log1p(ad)
    sc.pp.scale(ad, max_value=10)
    sc.tl.pca(ad, n_comps=a.n_pcs, random_state=0)
    sc.pp.neighbors(ad, n_neighbors=15, n_pcs=a.n_pcs, random_state=0)
    sc.tl.leiden(ad, resolution=a.resolution, random_state=0, flavor="igraph", n_iterations=2)

    present = {k: [g for g in v if g in ad.var_names] for k, v in MARKERS.items()}
    present = {k: v for k, v in present.items() if v}
    for k, genes in present.items():
        sc.tl.score_genes(ad, genes, score_name=f"score_{k}", random_state=0)
    scores = ad.obs[[f"score_{k}" for k in present]].groupby(ad.obs["leiden"]).mean()
    scores.columns = list(present)
    # A cluster takes the name of the marker set with the highest mean score when that score is
    # clearly positive (scanpy scores are centred on a random reference set, so 0 is "no
    # enrichment"); otherwise it is tumour or other. Scores are compared on their raw scale: a
    # z-score across clusters would let a marker set with near-zero spread win on noise. T and NK
    # marker scores co-vary (shared cytotoxic genes), so a T-cell call wins ties.
    name = {}
    for cl in scores.index:
        best = scores.loc[cl].idxmax()
        if scores.loc[cl, best] > a.min_score:
            if best == "NK cell" and scores.loc[cl, "T cell"] > a.min_score:
                best = "T cell"
            name[cl] = best
        else:
            name[cl] = "tumour or other"
    ad.obs["cell_type_annot"] = ad.obs["leiden"].map(name).astype(str)
    # keep the authors' T-cell label where present; the annotation fills the rest
    author = adata.obs["cell_type"].astype(str)
    final = pd.Series("tumour or other", index=adata.obs_names)
    final.loc[ad.obs_names] = ad.obs["cell_type_annot"]
    final[author == "T cell"] = "T cell"
    res = pd.DataFrame(
        {"leiden": ad.obs["leiden"].reindex(adata.obs_names).astype(str), "cell_type_annot": final}
    )
    res.to_csv(out / f"{a.dataset}_cell_types.csv")
    scores.to_csv(out / f"{a.dataset}_cluster_marker_scores.csv")
    rep = {
        "dataset": a.dataset,
        "n_cells": int(adata.n_obs),
        "n_clusters": int(ad.obs["leiden"].nunique()),
        "markers_present": present,
        "cluster_names": name,
        "counts": final.value_counts().to_dict(),
        "author_tcell_in_annotated_tcell": float(
            (
                ad.obs.loc[author.reindex(ad.obs_names) == "T cell", "cell_type_annot"] == "T cell"
            ).mean()
        ),
    }
    (out / f"{a.dataset}_annotation.json").write_text(json.dumps(rep, indent=2, default=str) + "\n")
    print(json.dumps(rep, indent=2, default=str))


if __name__ == "__main__":
    main()
