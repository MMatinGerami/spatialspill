# STATUS

Last updated: 2026-10-25

## Achieved

- Repository, locked environment, CI (lint, mypy, pytest with an 80% coverage gate, about 91% covered, smoke
  pipeline on a bundled Perturb-DBiT subset), pre-commit hooks, Makefile with `reproduce`,
  `real`, `bench`, `analyze` and `paper` targets.
- Five datasets downloaded and loaded into one schema (Perturb-Multi with exact count
  recovery, Perturb-DBiT pixels, Perturb-map Visium, Perturb-FISH tumour, Spatial Perturb-seq
  Stereo-seq), with audits and clonality analyses for all five (reports/audit/).
- docs/estimands.md (C1); simulator and benchmark (C2) with composition-aware truth and NTC
  pseudo-targets as exact nulls; estimators E0 to E4; bleed-through detector (C3);
  embeddings, held-out-target and held-out-technology prediction (C5); niche ranking,
  ligand-receptor enrichment and a case-study script (C6); CITATION.cff, Zenodo metadata, API
  doc, executed tutorial notebook, manuscript draft that compiles with all numbers from
  generated macros (C7).
- Pre-registered real-data analyses with seven declared amendments (A1 to A7), each recorded
  with the failure that motivated it and the superseded numbers.

## Main findings so far

- Same-target cells are spatially clustered in four of the five screens (8.5 times in
  Perturb-FISH, 59.8 times in Perturb-Multi once guide detection is held fixed; not in Spatial
  Perturb-seq, where the apparent clustering is detection clustering). Whether the cause is
  clonal growth or guide miscalling cannot be settled on this evidence. Unassigned neighbours of
  perturbed cells carry the perturbed signature and guide detection is itself clustered, so
  recipients must carry a confirmed non-target guide (ADR-003). Revised in the third pass below;
  earlier versions of this file said "in every in vivo screen" and quoted 15 and 137 times.
- Globally stratified permutation nulls and HC1 regression SEs are anticonservative because
  exposure is clumped while the null scatters it, about half clustered exposure and the rest
  regional (third pass below; the second pass attributed all of it to recipients sharing a
  clone's niche). Local tile strata restore E1's calibration but remove nearly all power; in
  Perturb-FISH 0 autonomous and 2 spillover calls survive a local null (pre-registered H2 and H3
  not supported) and none of the calls is reproducible across tile size or binning, and in
  Perturb-Multi no spillover exceeds the non-targeting expectation in any calibrated
  configuration.
- On the simulator, the published neighbour-t-test design has false discovery proportions of
  0.3 to 0.6; E4 ranks planted spillover best (AUROC about 0.9) but its intervals are unusable.
- Gene embeddings do not predict held-out profiles beyond a permuted null; nothing transfers
  across technologies with the available target sets.

## Second pass (2026-10-05 morning)

- Robustness: tile-size (150, 250, 400 um) and bin sensitivity on Perturb-FISH; ablation on the
  simulator (strata, tiles, covariates, space). Conclusions unchanged; details in NOTEBOOK.
- Power analysis (configs/power_grid.yaml): calibrated detection of large outer-ring spillover
  reaches at most 0.54 power with about 350 confirmed non-target recipients per target on
  30,000 cells; Perturb-FISH has medians of 5.5 (first ring) and 10.5 to 32 (outer rings).
  Design recommendation in the manuscript.
- Undetected-sibling mixture model (src/spatialspill/sibling.py): recovers spillover from
  unassigned neighbours on the simulator; not identified on Perturb-FISH (niche read as
  contamination). Limitation recorded.
- Clean-clone test passed (tests, smoke, mypy). Manuscript extended (ablation, power,
  sibling sections) and recompiles with no undefined references.

## Third pass (2026-10-24): referee objections answered

A strict review of the finished work (CRITIQUE.md, "Strict external review, 2026-10-24") found
one reporting error that changes a headline finding, one claim with no real-data test, and one
set of reported calls that does not survive its own tuning parameters. All three were fixed; a
fourth objection produced a new estimator option. Details and run hashes in the NOTEBOOK entry
of that date.

- Corrected: the clustering ratios were computed against a null that randomises guide detection
  together with guide identity. Holding detection fixed: Perturb-FISH 15.3 to 8.5, Perturb-Multi
  137.4 to 59.8, Spatial Perturb-seq 7.7 to 1.1 (interval 0.98 to 1.3). The claim that same-guide
  cells cluster in every in vivo screen is withdrawn for Spatial Perturb-seq.
- New: the published design run on Perturb-FISH itself (results/d684642668): 4,243 autonomous and
  6,519 spillover calls at q < 0.1 with a non-targeting-estimated false discovery proportion of
  1.0, and non-targeting pseudo-targets called more often than real targets. The central claim no
  longer rests on the simulator.
- New: the calls that survived tile strata are not reproducible (results/summary/call_stability.*):
  0, 2, 3 and 10 unique calls across tile sizes and binnings, no call reproduced in two
  configurations, one call a non-targeting pseudo-target. They are withdrawn as findings.
- New estimator option: a clone-level randomisation null (src/spatialspill/clones.py, E1 with
  `perm_null: clone`), with the linkage radius chosen from the data. It halves the first-ring
  non-targeting false-positive excess on Perturb-FISH (0.134 to 0.096) while keeping 45,000 of
  47,500 tests, improves interval coverage on the simulator under clonal assignment, and is still
  not calibrated. Counting donor clones rather than recipient cells shows that recipients in
  Perturb-FISH mostly do not share a clone's niche, so the mechanism stated in the second pass
  was only part of the story.
- Checked and dismissed: the simulator's clonal gate is about six times harsher than
  Perturb-FISH, not easier. A side finding: misassignment with no clonality planted manufactures
  9.5 times apparent clustering, so the observed clustering cannot be attributed to clonal growth
  on the evidence here.
- Tooling: `scripts/check_citations.py` now verifies that a DOI is the work it is cited as, not
  only that it resolves. It caught a wrong DOI in this pass's own first draft.

## Fourth pass (2026-10-25): presentation and the published T-cell contrast

- The published intercellular result in Perturb-FISH (tumour cell to host T cell) had never been
  tested, because T cells carry no guide and ADR-003 excluded them. A recipient policy for cell
  types the library cannot reach was added. The published design is reproduced on the authors'
  own T cells (Spearman 0.54, 112 of 292 hits) and calls non-targeting guides at 26% of tests at
  q < 0.1 (FDP 1.0); under calibrated configurations 9, 7 and 0 of the 292 published hits remain.
- Our autonomous estimates agree with the authors' FR-Perturb profiles only slightly above a
  mismatched-target null (3 of 32 targets); autonomous effects in Perturb-Multi do not replicate
  between sections (2 of 102 targets, 205 of 6,196 calls).
- Perturb-FISH annotated into cell types and transcriptional states: named types explain almost
  none of the miscalibration (0.083 to 0.079); state strata take part of it at a cost in tests
  comparable to tiles (0.068 over 27,500 tests).
- Journal-style figures (`src/spatialspill/plotting.py`), rewritten README, cleaned manuscript
  prose, docs/ROADMAP.md on what publication at a strong venue would need.

- All eleven Perturb-Multi sections (2026-10-25, later the same day): replication over 11
  sections, 1 of 109 targets above the mismatched-target null, 248 of 8,078 calls replicate;
  the pooled primary run adds almost no tests because six sections carry 0.1 to 1.1% guide
  calls against 5 to 8% in the five already used.

## Open

Not finished, and listed with what each needs in docs/ROADMAP.md: external baselines (NCEM, squidpy) through the same calibration; the Perturb-FISH
astrocyte screen; E4 uncertainty; a positive control; statistician and supervisor review;
manuscript to journal format.

## Closed (2026-10-19, reopened 2026-10-24 and 2026-10-25)

The repository stays private (ADR-004). The analyses are complete as far as the public data
allow; the work that remains before submission is in docs/ROADMAP.md.

- Exploratory Perturb-DBiT E2 finished (results/8d9f6e37b2): not calibrated (NTC q < 0.10
  fraction 0.092, NTC-estimated FDP about 0.4), as expected for pixel units; in the write-up
  and NOTEBOOK.
- Decided against: PyPI release, Zenodo deposit and journal submission (ADR-004). No DOI is
  claimed anywhere.
- Not done, by design or by data: DepMap and Open Targets checks (no calibrated hit set);
  sibling model with local autonomous profiles; mask-based edge distance; E4 uncertainty.
  These are the honest gaps; they are stated in the write-up's limitations and are what a
  follow-up would pick up.

## Repository visibility

Private (ADR-001), and staying private by the owner's decision of 2026-10-19.

A pre-publication audit of every number in the README, STATUS and manuscript against the
generated results was completed on 2026-10-09 (corrections in the NOTEBOOK entry of that
date), so the repository is in a releasable state. The visibility flip was never performed:
earlier versions of this file and of CRITIQUE.md wrongly stated that it had been. One command
would flip it, if that decision is ever revisited:

    gh repo edit MMatinGerami/spatialspill --visibility public

The v0.1.0 tag and its GitHub release exist but are visible only to the owner while the
repository is private.
