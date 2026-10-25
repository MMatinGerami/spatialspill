# spatialspill

Calibrated estimation of cell-autonomous and intercellular (spillover) effects in spatial CRISPR
screens, with a ground-truth simulator, non-targeting calibration for every estimator, and a
reanalysis of five public in vivo screens.

![The published tumour-to-T-cell contrast of Perturb-FISH, reproduced and calibrated](paper/figures/fig7_tcell.png)

*The published design for intercellular effects in Perturb-FISH, reproduced on the authors' own
T cells (a, Spearman 0.54 with their table), calls its non-targeting guides at the same rate as
real targets (b); almost none of the 292 published effects survive a matched, calibrated
comparison (c).*

## What this repository shows

- The design used to report intercellular effects in published spatial CRISPR screens, "cells
  with versus without a perturbed neighbour", returns its result from non-targeting guides as
  readily as from real ones. On Perturb-FISH it reproduces the authors' T-cell result and gives
  a non-targeting-estimated false discovery proportion of 1.0.
- Four of five in vivo screens show spatial clustering of same-target cells (8.5 times expected
  in Perturb-FISH, 60 times in Perturb-Multi once guide detection is held fixed), and guide
  detection is itself clustered; a missing guide call is neither evidence of an unperturbed cell
  nor a spatially random event. Recipients must carry a confirmed non-target guide, or belong to
  a cell type the library cannot reach.
- The standard permutation null is anticonservative because exposure is clumped while the null
  scatters it. Randomising clones rather than cells removes about half of the excess and keeps
  the data; only local spatial strata reach nominal, at the cost of most tests.
- Under any calibrated configuration no intercellular effect is reproducible in Perturb-FISH,
  autonomous effects in Perturb-Multi do not replicate between adjacent sections, and a power
  analysis says what a screen would need (about ten times more confirmed non-target recipients
  per target than these screens provide).

Full results, with every number generated from committed runs, are in the write-up
(`paper/main.pdf`, rebuilt by `make paper`). The lab notebook with pre-registrations and
amendments is [NOTEBOOK.md](NOTEBOOK.md); the referee record is [CRITIQUE.md](CRITIQUE.md);
the path to publication is [docs/ROADMAP.md](docs/ROADMAP.md).

## Install

```bash
git clone https://github.com/MMatinGerami/spatialspill
cd spatialspill
uv sync --extra torch
```

Python 3.11, numpy, scipy, pandas, anndata, scanpy and squidpy; `torch` and `torch_geometric`
only for the graph-neural-network estimator (E4).

## Use it on your own screen

The estimators take any `AnnData` with coordinates in `obsm["spatial"]` and the columns
`guide`, `target`, `is_ntc`, `is_perturbed`, `sample` and `cell_type` in `obs`
(`spatialspill.schema` validates them).

```python
from spatialspill.estimators import E1Stratified
from spatialspill.estimators.groups import GroupConfig
from spatialspill.exposure import compute_exposure
from spatialspill.graphs import GraphConfig, build_graph
from spatialspill.outcomes import lognorm

build_graph(adata, GraphConfig(kind="delaunay", max_edge_um=50.0))
exposure = compute_exposure(adata, bins_um=[0, 15, 30, 60])  # NTC guides become pseudo-targets
Y = lognorm(adata)

est = E1Stratified(
    n_perm=200,
    groups=GroupConfig(control_policy="ntc", clean_controls=True),
    null="clone",
    clone_radius_um=25.0,
)
table = est.fit(adata, exposure, Y, list(adata.var_names)).with_fdr()

# the calibration check that every run must pass: NTC pseudo-targets are true nulls
ntc = table[table["target"].str.startswith("NTC:") & table["identified"]]
print((ntc["pvalue"] < 0.05).mean())  # should be about 0.05
```

`notebooks/tutorial.ipynb` runs the whole ladder on the bundled subset.

## Data

| screen | technology | units analysed | reference |
|---|---|---|---|
| Perturb-FISH | MERFISH, one tumour xenograft section | 187,215 cells | Binan et al., Cell 2025, doi:10.1016/j.cell.2025.02.012 |
| Perturb-Multi | MERFISH, mouse liver, 5 of 11 sections | 750,000 cells | Saunders, Allen et al., Cell 2025, doi:10.1016/j.cell.2025.05.022 |
| Perturb-map | Visium, lung tumour lesions | spots | Dhainaut et al., Cell 2022, doi:10.1016/j.cell.2022.02.015 |
| Perturb-DBiT | microfluidic pixels | pixels | Baysoy et al., Nat Biotechnol 2026, doi:10.1038/s41587-026-03127-y |
| Spatial Perturb-seq | Stereo-seq, 3 samples | 229,775 cells | Shen et al., Nat Commun 2026, doi:10.1038/s41467-026-69677-6 |

`make data` downloads everything (about 20 GB) with checksums; accessions and loaders are
documented in [data/README.md](data/README.md). A small bundled subset under `data/bundled/`
lets the test suite and the smoke pipeline run without the downloads.

## Reproduce

```bash
make smoke                      # bundled subset, under a minute (what CI runs)
make data audit real bench      # downloads, audits, real-data runs, simulator benchmarks
make review analyze paper       # review-pass analyses, downstream analysis, figures and PDF
make reproduce                  # all of the above from a clean clone (many hours)
```

Every run writes to `results/<config hash>/` with the git revision that produced it; the
manuscript includes only generated macros and figures, so a number in the text cannot drift from
the run that made it. Citations are checked against Crossref for both resolution and title
(`scripts/check_citations.py`).

## Layout

```
src/spatialspill/     package: loaders, graphs, exposure, estimators E0 to E4, clones, simulator,
                      artifact detector, plotting style
scripts/              one script per analysis, figure or table
configs/              one YAML per run; results are keyed by its hash
results/              run outputs (tables, metrics); summary tables under results/summary/
reports/audit/        per-dataset audits and inspection notes
docs/                 estimands and identification, API, roadmap
paper/                LaTeX write-up, figures and generated tables
tests/                pytest suite (coverage gate 80%)
```

## Cite

Gerami M. spatialspill: calibrated estimation of cell-autonomous and spillover effects in
spatial CRISPR screens. Version 0.1.0, 2026. `CITATION.cff` has the machine-readable form.

MIT licence.
