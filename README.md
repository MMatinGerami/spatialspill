# SpatialSpill

Calibrated estimation of cell-autonomous and non-cell-autonomous (spillover) effects in
spatial CRISPR screens, with artifact detection and cross-technology benchmarking.

Status: complete and closed. Two full analysis passes (2026-10-05), the exploratory
Perturb-DBiT run (2026-10-09), a pre-publication audit of every quoted number (2026-10-09) and
the v0.1.0 tag. The repository is private and stays private (ADR-001); the write-up in
`paper/` is a project report and is not being submitted to a journal.

See [STATUS.md](STATUS.md) for what was and was not achieved, [NOTEBOOK.md](NOTEBOOK.md) for
the dated lab notebook with pre-registrations and amendments, [DECISIONS.md](DECISIONS.md) for
design decisions, [CRITIQUE.md](CRITIQUE.md) for the red-team record per phase,
`paper/main.tex` for the write-up (`make paper` rebuilds it, with every number generated from
the committed results) and `results/summary/` for the aggregated tables.

## Findings in one paragraph

The design in common use does not work on the data it is used on. Run on Perturb-FISH itself,
the published "control cells with versus without a perturbed neighbour" t-test returns 4,243
autonomous and 6,519 spillover calls at q < 0.1, while its own non-targeting guides are called
at a slightly higher rate than the real targets (52.4% against 31.2% of tests at q < 0.1): the
non-targeting-estimated false discovery proportion is 1.0, so the whole signal belongs to the
neighbourhood and not to the perturbation. Two things break it. Unassigned neighbours of
perturbed cells carry the perturbed expression signature (median correlation 0.7 in both MERFISH
screens), so recipients must carry a confirmed non-target guide (ADR-003); and cells carrying the
same target are spatially clustered, 8.5 times the expected adjacency in Perturb-FISH and 59.8
times in Perturb-Multi once guide detection is held fixed, with guide detection itself clustered
by a further 1.8 and 2.3 times. Conditioning on detection matters: in Spatial Perturb-seq the
apparent 7.7 times clustering is 6.6 times detection clustering and the clonality ratio is 1.1
(0.98 to 1.3), so that screen shows no same-target clustering at all. Clustering and
misassignment are also not independent evidence, since on the simulator misassignment with no
clonality planted manufactures 9.5 times apparent clustering on its own. Clustered exposure makes
the standard cell-level permutation null anticonservative, and a clone-level randomisation null
(the clone, not the cell, received the guide) removes about half of the excess at the first ring
(non-targeting p < 0.05 from 0.134 to 0.096) while keeping 45,000 of 47,500 tests; it is not a
cure, and only local tile strata reach nominal (0.036), at the price of 4,000 tests. Under any
calibrated configuration nothing survives: the handful of calls the tile-strata runs produce (0,
2, 3 and 10 across tile sizes and binnings) include a non-targeting pseudo-target and not one is
reproduced in a second configuration. Perturb-Multi shows no spillover beyond the null in any
calibrated configuration, and at pixel level (Perturb-DBiT) the estimator is not calibrated at
all (about 40% of calls expected false). A power analysis explains why: calibrated detection of
even large spillover needs roughly ten times more confirmed non-target recipients per target
than these screens provide, and the median Perturb-FISH target has 2, 6 and 27 of them in the
first three rings. Gene embeddings do not predict held-out effect profiles, and nothing transfers
across technologies with the available targets.

## Question

In a spatial CRISPR screen, knocking out gene g in cell i changes cell i itself
(cell-autonomous effect, tau_g) and may change nearby unperturbed cells (spillover,
tau_g(d, c), as a function of distance d and recipient cell type c). Published screens report
intercellular effects with ad hoc statistics. This project asks: which of those effects
survive a formal treatment of interference, calibration against non-targeting guides, and
explicit modelling of segmentation bleed-through, density, batch and tissue-edge artifacts?

## Contributions

Planned as C1 to C7; what was achieved and what was not is in [STATUS.md](STATUS.md).

- C1 Estimands and identification for spillover under network interference
  ([docs/estimands.md](docs/estimands.md)).
- C2 A ground-truth simulator with planted autonomous, spillover, bleed-through, density and
  batch effects; estimators benchmarked on bias, interval coverage, power and AUROC.
- C3 An artifact detector separating true spillover from segmentation bleed-through, density,
  batch and tissue-edge effects, with a per-dataset artifact fraction.
- C4 A benchmark of estimators E1 to E4 plus space-blind baselines on the simulator, and
  calibration on five datasets from four technologies (calibrated inference was possible only
  on the two single-cell MERFISH screens).
- C5 Held-out-gene and held-out-technology prediction of spillover from gene embeddings.
- C6 A ranked list of niche-remodelling genes with mechanistic hypotheses and proposed
  wet-lab validation (a hypothesis list: the DepMap and Open Targets checks were not run).
- C7 An installable `spatialspill` package, tutorial, write-up and Zenodo metadata.

## Layout

```
src/spatialspill/   package (loaders, graphs, estimators, simulator, artifact detector)
scripts/            every figure, table and number is produced here
configs/            Hydra/YAML configs; results are keyed by config hash
results/<hash>/     outputs of scripts (tables, figures, metrics)
reports/audit/      per-dataset audit reports
docs/               estimands, methods notes, tutorial
data/raw            immutable downloads (not tracked; see data/README.md)
data/bundled        tiny subset tracked for CI and the smoke pipeline
paper/              LaTeX write-up
tests/              pytest suite
```

## Reproduce

```
uv sync --extra torch
make smoke          # pipeline on the bundled subset (what CI runs, under a minute)
make data           # downloads raw data (about 20 GB; Perturb-FISH via scripts/download_perturb_fish.sh)
make audit real bench analyze paper   # or: make reproduce (everything, many hours)
```

Results are keyed by configuration hash under `results/<hash>/` with the git revision that
produced them; every number in the manuscript is a macro generated by `scripts/make_figures.py`.
The tutorial notebook (`notebooks/tutorial.ipynb`) runs the estimator ladder on the bundled
subset and shows how to adopt a scanpy/squidpy AnnData.
