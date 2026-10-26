# Red-team record

For each phase: the five strongest objections a skeptical reviewer would raise, and for each
whether it was fixed (with evidence) or recorded as a limitation.

Standing checklist (applied every phase): bleed-through, density, batch and tissue edge as
alternative explanations; double-dipping (split samples, pre-registration); multiple testing
across genes x distances x cell types; effect sizes with CIs rather than p-values alone;
robustness to neighbour-graph definition and distance binning; overclaiming causality and
untestable assumptions; undocumented manual steps; a simulator too close to the model's own
assumptions; guide misassignment and low-MOI confounding; comparison fairness to published
tools.

(Entries are added at the end of each phase.)

## Phase 1 (infrastructure and audit), 2026-10-05

Objection 1. "Your unit of analysis is wrong for three of five datasets." Perturb-DBiT is a
microfluidic pixel (20 to 50 um, several cells), Perturb-map is a Visium spot (55 um) with
lesion-level labels, and Stereo-seq cellbin segmentation is imperfect. Resolution: units are
recorded per dataset in `uns["spatialspill"]`, distance bins are set per technology
(scripts/audit_datasets.py SCALES), and no cross-technology table pools estimates across
units; each dataset's estimand is stated with its unit. For Perturb-map the estimand is the
lesion's effect on its microenvironment. Recorded as a limitation: pixel/spot-level
"spillover" cannot separate intra-unit mixing from intercellular effects.

Objection 2. "Same-guide cells cluster (z up to 2,400), so your exposure is not randomised."
Resolution: measured on every dataset (reports/audit/*/clonality.md), interpreted as clonal
growth or local delivery (guide-specific, flat or steeply decaying with distance), and handled
by ADR-003 (recipients must carry a confirmed non-target guide). The simulator has clonal and
misassignment scenarios to show what this does to estimators that ignore it. Still open: an
undetected-sibling model to recover power from unassigned cells.

Objection 3. "Perturb-Multi's deposited matrix is not counts; you may have manufactured
counts." Resolution: the deposited `raw.X` is log1p(normalised) with target_sum 93; the
inverse is exact to 1e-13 for every cell and is unit-tested, with the one documented
ambiguity (a common factor of all counts in a cell is unidentifiable; irrelevant at 209
genes). Counts are used only for size factors and GLMs; nothing depends on the tail of the
distribution beyond what the original study used.

Objection 4. "Row-order linkage in Perturb-FISH is fragile." Resolution: proven, not
assumed: the count table's third column decomposes exactly as a MATLAB linear index of the
coordinates (residual 6e-5 over 187,215 rows), the 500 gene names match 9,432 published rows
one-to-one, and the raw 77-column design agrees with the authors' calls on 98.4% of
single-call cells. The discrepancy (2,547 published cells without a raw guide) is recorded in
reports/audit/perturb_fish_inspection.md; both labels are kept in `obs`.

Objection 5. "Edge distance is a bounding-box proxy and density is a 30 um count; tissue
geometry is richer than that." Resolution: recorded as a limitation. Both covariates enter E2
and E3 only as adjustments; the audit reports density balance between perturbed, NTC and
unassigned cells (balanced in Perturb-Multi: 5.53 / 5.54 / 5.48; Perturb-FISH: 12.98 / 13.02
/ 13.26), which is the quantity that matters for A3. A convex-hull or mask-based edge
distance is listed as future work in STATUS.md.

Objection 6 (added). "Your first permutation p-values could not reject anything, then your
z-calibration produced absurd hits." Resolution: both failures are recorded in NOTEBOOK
(amendments A1, A2) with the mechanism (p floor at 1/201; null sd of a raw difference under
varying exposed-group sizes). The fix is a studentized permutation statistic with a minimum
number of valid permutations, checked on a pure null before use. The discarded hits are not
reported anywhere as findings.

## Phase 2 (estimands and identification), 2026-10-05

Objection 1. "Assumption A4 (no unmeasured spatial confounding) is untestable and, in your
own data, false." Resolution: partly conceded. The Perturb-FISH A2 run showed that globally
stratified permutation nulls are anticonservative because exposed recipients cluster around
one clone and share its niche. Tested implication: NTC pseudo-targets at ring 0 gave 13.4% of
tests at p < 0.05. Mitigation: spatial tile strata (A3) restore calibration (3.6%) at a large
cost in identified tests. The estimand document now states that A4 must be checked with
local nulls, and E2/E3 adjust for density and edge distance but not for unmeasured niche
variables. Limitation recorded.

Objection 2. "Recipients restricted to NTC cells are a tiny, possibly unrepresentative
subset." Conceded as a power limitation (ADR-003). Unassigned cells cannot be recipients
because many are undetected siblings. The `any_other_guide` policy enlarges the pool; its
cost is that recipients carry their own autonomous effects, which strata and covariates do not
remove and which the simulator's any_other_guide runs quantify.

Objection 3. "Your exposure mapping (ring counts of g cells) ignores how many cells of *other*
targets surround the recipient." Resolution: E1 and E3 use the clean-control restriction (no
other perturbed neighbour) where positivity allows; E2 can include other-target counts as
covariates; E4 models all guides jointly. Where the restriction is impossible (Perturb-DBiT,
23% of pixels perturbed) it is dropped and said so.

Objection 4. "The non-targeting calibration is only as good as the NTC guides: control
guides can have effects (cutting, immune response to Cas9 expression)." Resolution: NTC
pseudo-targets are tested against the other NTC guides, so a shared Cas9 or delivery effect
cancels; a guide-specific control effect would appear as a calibration failure for that
guide and is reported per guide (the pipeline table has one row per NTC guide).

Objection 5. "A positivity failure is silently set to zero somewhere." Resolution: every
(target, ring, cell type) with fewer than min_cells recipients or controls, or fewer than
min_valid_perm valid permutations, is flagged `identified = False`, excluded from BH, and
counted in the calibration JSON (`n_tests`). The number of identified tests per run is in
every results directory and in the notebook (95,000 global vs 8,000 at 250 um tiles).

## Phase 3 (estimators and simulator), 2026-10-05

Objection 1. "The simulator shares the estimators' assumptions, so good benchmark numbers are
circular." Resolution: the simulator generates negative-binomial counts with multiplicative
effects, exponential-kernel dose-dependent spillover, transcript relocation for bleed-through,
density and batch log-offsets, clonal assignment and barcode misassignment; the estimators
work on log-normalised means with ring indicators or counts and know nothing about kernels.
The benchmark exposed estimator failures (anticonservative ring 0, compositional bias of
normalisation, E3 anticonservative with small exposed groups, E4 uncalibrated), which is what
a non-circular simulator should do. Remaining gap: no simulated segmentation errors beyond
proportional transfer, no cell-type-specific responders in the default scenarios.

Objection 2. "You changed the test statistic twice after seeing real data." Conceded and
recorded (amendments A1, A2, A3; A4 for E2). Each change was declared before the rerun, the
discarded results are kept in `results/` and described in NOTEBOOK, and each statistic's
calibration was checked on a pure null before use. The honest summary is that the first
pre-registered design (E1, exact permutation p, global strata) was both underpowered and
confounded, and the project documents the path to a calibrated estimator rather than hiding
it.

Objection 3. "Your q-values are not nominal: the NTC pseudo-target hit rate at q < 0.10 is
1.6 to 4.4%, and you estimate FDPs of 0.27 to 0.31 among hits." Conceded. BH assumes p-values
that are uniform under the null; the residual niche confounding leaves them mildly
anticonservative. The manuscript reports, next to every hit count, the NTC-scaled expectation
and the implied FDP, which is the empirical null the data themselves provide. Hits are never
listed without that column.

Objection 4. "The GNN is a black box with made-up error bars." Conceded; E4's intervals are
not reported as inference (NOTEBOOK 2026-10-05, benchmark: null FPR above 0.9). E4 is used for
ranking only, where it outperforms E1 and E2 on the simulator (AUROC about 0.9 versus 0.6 at
10,000 cells). Fixing its uncertainty (retraining ensembles or NTC calibration) is future work.

Objection 5. "Comparison with published tools is unfair: you implemented the neighbour t-test
yourself." Partly conceded. E0 reproduces the design of the published analyses (control cells
with versus without a perturbed neighbour, per-gene test, no strata, no permutation) rather
than their exact code (Perturb-FISH used FR-Perturb on neighbour design matrices). On the
simulator this design has the highest apparent power and FDP 0.27 to 0.59; its NTC false
positive rate reaches 10% under clonal assignment. The manuscript states that E0 is a
re-implementation of the design, not the authors' software.

## Phase 4 (prediction and generalisation), 2026-10-05

Objection 1. "Thirty-three targets from one pathway cannot support a held-out-gene claim
either way." Conceded; this is why the result is reported as a failure to beat a
permuted-embedding null, not as evidence that embeddings are uninformative. The code and the
protocol (leave-one-target-out kernel ridge, permuted-embedding null) are in place for larger
libraries; Perturb-Multi's 200 targets give a second, mouse-liver test with the same outcome.

Objection 2. "Human and mouse symbols are aligned by upper-casing, which is not orthology."
Conceded as a simplification (docs/api.md, embeddings module docstring). For the datasets at
hand it affects the GO embedding only; the Replogle embedding is human-only and covers 25 of
35 Perturb-FISH targets.

Objection 3. "Held-out technology with zero overlapping targets is not a transfer test." It
tests whether a niche-score predictor learned on one screen's targets ranks another screen's
targets through a shared embedding. With no overlap and no signal in the test set it cannot
succeed, and the empirical p of 0.11 against the permuted null says exactly that. The honest
reading is "untestable with public data", recorded as such.

Objection 4. "You used E2 z-profiles as the prediction target while E2 was not calibrated."
Partly conceded. The response matrix uses z-statistics as a continuous summary, so
miscalibration scales but does not reorder them; the null-vs-observed comparison is
unaffected. The runs are repeated with the final estimator configuration.

Objection 5. "No ablations." Partly conceded. Removing space (E0 pseudobulk), cell type
(strata = sample only) and embeddings (permuted null) are each present somewhere in the
pipeline, but not as one systematic ablation table; listed in STATUS as not achieved.

## Phase 5 (biology and validation), 2026-10-05

Objection 1. "The niche ranking recapitulates the library (TLR/NF-kB adaptors), so it is
either trivially right or trivially confounded." Conceded. A tumour-cell NF-kB knockout
changing cytokine output to neighbours is the expected biology, and a clone-shared niche would
produce the same ranking. Only the non-targeting calibration separates them, and that
calibration is not established at the first ring and not met by E2 in the simulator under
clonal assignment (gate failures recorded). The ranking is therefore presented as a
hypothesis list with its NTC-estimated false discovery proportion, not as validated biology.

Objection 2. "Ligand-receptor enrichment with 8 testable pairs is meaningless." Conceded;
reported as uninformative. The library and panel do not contain the ligand-receptor space.

Objection 3. "No independent validation against Perturb-map immune phenotypes." Conceded in
part: Perturb-map's named knockouts (Tgfbr2, Ifngr2, Jak2) do not overlap the Perturb-FISH
library (TLR/NF-kB) or the Perturb-Multi liver library, and the lesion-level unit does not
match the cell-level estimand. DepMap and Open Targets plausibility checks were not run
because no spillover gene list reached a calibrated hit set; listed in STATUS as not
achieved.

Objection 4. "The proposed wet-lab experiment cannot distinguish spillover from niche
either." It can: a co-culture with randomised mixing breaks the clonal spatial confound that
the in vivo data cannot, and the conditioned-medium arm separates secreted from
contact-dependent effects. What it cannot do is reproduce the in vivo niche; that is the
trade-off stated in the manuscript.

Objection 5. "One case study is anecdote." Agreed; it illustrates the output format and the
pre-specified readout for validation. Its target changed between the A2 and A5 runs (MYD88 to
MAP3K7), which is itself evidence of how fragile the ranking is at this sample size.

## Phase 6 (packaging and manuscript), 2026-10-05

Objection 1. "The manuscript's numbers will drift from the results." Resolution: every
number in the prose is a LaTeX macro written by scripts/make_figures.py from files under
results/ and reports/; figures and tables are generated by the same script; `make paper`
rebuilds all of it, and `make reproduce` rebuilds the inputs. Hand-typed numbers appear
nowhere in paper/main.tex.

Objection 2. "The package is not on PyPI, so `pip install spatialspill` does not work."
Conceded: publishing to PyPI is an outward-facing action left for the owner; the package
builds with `uv build` and installs from a clone (`uv sync`). CITATION.cff and .zenodo.json
are in place for the archive release, which is also the owner's call.

Objection 3. "The tutorial runs on a subset with four NTC pixels and shows nothing
scientific." Agreed and stated at the top of the notebook; it exercises the API end to end in
under a minute, which is its purpose. The real analyses are the Makefile targets.

Objection 4. "Seven amendments in two days is not pre-registration." The pre-registration
protected against one thing only: changing the hypothesis or the success criterion after
seeing the result. The hypotheses H1 to H4 and their thresholds never changed; what changed
was the test statistic and the null, each time because a calibration check failed, each
change declared before the rerun, each superseded result preserved. A reader can follow the
sequence in NOTEBOOK.md and judge it.

Objection 5. "The repository is private, so none of this is verifiable." Conceded. The
repository is private (ADR-001) and stays private by the owner's decision of 2026-10-19, so
independent verification is not currently possible. What the repository does provide to anyone
granted access is a complete audit trail: configuration-hashed results carrying the git
revision that produced them, a manuscript whose every number is a generated macro, and the
dated pre-registrations and amendments in NOTEBOOK.md. The project is prepared for release and
can be opened with one command (STATUS.md) if that decision changes.

## Closing note (2026-10-05)

The strongest objection to the whole project is also its main result: on public in vivo spatial
screens, with the tools built here, no spillover claim survives a calibrated null, and the
autonomous signal of Perturb-FISH is weak once the niche is controlled. What the project
delivers is the machinery and the evidence that the ad hoc designs in use are not calibrated,
plus a documented path (A1 to A7) showing how each plausible fix behaved on simulated and real
data. Whether that is a negative result or a methods contribution depends on what the field
does with it; the repository is written so that a reader can check every step.

## Second pass (robustness, power, sibling model), 2026-10-05

Objection 1. "The power analysis is a straw man: you planted an effect model that your own
estimators cannot see." The effect model is the one the estimands define (dose-weighted,
exponentially decaying spillover on a fraction of genes), at sizes up to a log fold change of 2
on 20% of the panel, which is larger than any published intercellular effect. If that is
undetectable with 350 confirmed recipients per target, smaller realistic effects are more so.
Conceded: one geometry, one panel; the numbers are indicative, the gap is not.

Objection 2. "E1 with tiles identifying nothing at 30,000 simulated cells shows that your
'calibrated' estimator is useless." Partly conceded: tile strata are a tool for large sections
(they identify 2,000 to 7,500 tests on the 187,000-cell real section) and lose almost all
power. That is the honest price of a local null with the current designs; the manuscript says
so and the power analysis quantifies it for E2 with a permutation null instead.

Objection 3. "The sibling model was reported as working, then as not identified." Both are
stated with their conditions: it works on the simulator (where the autonomous profile is
genotype) and fails on Perturb-FISH (where it is niche), and the exploratory real-data use was
declared before running. The fix (local controls for the autonomous profile) is named as
future work, not claimed.

Objection 4. "Bin sensitivity with two binnings that share their identified rings is no
sensitivity analysis." Conceded in part: the finer binning dropped the first ring (too few
recipients) and the remaining rings coincide, so the two runs test only the removal of the
first-ring edges. The tile-size sensitivity (150, 250, 400 um) is the informative one.

Objection 5. "The pre-registered criterion for the bin runs (fewer than 10 spillover hits) was
missed, and you call the conclusion unchanged." The count was exactly 10 against an NTC-scaled
expectation of 0.7, with calibration intact and zero autonomous hits; the manuscript reports
the miss as such. Ten calls out of 1,000 tests is consistent with a weak signal or with the
residual anticonservativeness seen everywhere; it does not support a spillover claim and the
text does not make one.

## Strict external review, 2026-10-24 (third pass)

Objections written as a referee who concedes nothing, in the order that decides whether the work
stands. Each one records what was done about it, with the script and the result directory that
produced every number. Four objections were sustained and changed the paper; one was tested and
dismissed; three are conceded and unfixable with these datasets.

### O1 (sustained; the first finding is rewritten). "Your clustering ratios are not measures of clonality."

The audit statistic compares the observed number of graph edges joining two cells with the same
target against a null that permutes target labels over every cell in the stratum. That null
randomises two things at once: which cells share a target, and which cells carry a guide call at
all. Guide detection is itself spatially clustered, so the ratio charges detection clustering to
clonal growth. Decomposed by holding the assigned / unassigned pattern fixed
(`scripts/clustering_decomposition.py`, results/clustering_decomposition/, 100 permutations,
Delaunay graph pruned as in the audit, target labels, NTC and unassigned excluded):

| dataset | targeting-guide rate | ratio, detection randomised | ratio, detection fixed (95%) | detection factor |
|---|---|---|---|---|
| Perturb-FISH | 0.023 | 15.3 | 8.5 (6.2 to 14.4) | 1.8 |
| Perturb-Multi | 0.090 | 137.4 | 59.8 (54.6 to 66.3) | 2.3 |
| Spatial Perturb-seq | 0.016 | 7.7 | 1.1 (0.98 to 1.3) | 6.6 |
| Perturb-map | 0.222 | 1.6 | 1.6 (1.5 to 1.6) | 1.0 |
| Perturb-DBiT | 0.216 | 1.5 | 1.3 (1.3 to 1.4) | 1.1 |

Sustained. Every clustering ratio previously reported was an upper bound, inflated by 1.0 to 6.6
times. The conditional ratio replaces it everywhere. The claim that same-guide cells are
clustered **in every** in vivo screen is withdrawn for Spatial Perturb-seq: its interval covers
1, and what was reported as 7.7 times clustering is 6.6 times detection clustering. Detection
clustering is now reported in its own right, because it carries its own consequence: a cell
without a guide call is not a spatially random cell, which supports ADR-003 for a second reason
independent of clonality.

### O2 (sustained; the central claim had no real-data test). "You never ran the design you say is invalid on the data you say it was used on."

The false discovery proportion of 0.3 to 0.6 for the published neighbour t-test came from the
simulator alone. A referee is entitled to answer that the simulator is the author's own object.
The published design was therefore run on Perturb-FISH itself, with the published recipient
definition (cells with no targeting guide call), no strata, no permutation null, no covariates
and no clean-control restriction (`configs/e0_published_perturb_fish.yaml`, run
results/d684642668):

- 4,243 autonomous and 6,519 spillover calls at q < 0.1 over 38,500 tests;
- non-targeting pseudo-targets reach p < 0.05 in 54.7% of their tests and q < 0.1 in 52.4%;
- the non-targeting-estimated false discovery proportion is 1.0 for both kinds;
- the real targets are called at 31.2%, which is **lower** than the non-targeting rate.

Sustained, and it strengthens the paper: the entire signal of that design is a property of the
neighbourhood, not of the perturbation, since a non-targeting guide produces it slightly more
often than a real one. The claim no longer rests on the simulator.

### O3 (sustained; the surviving calls are withdrawn). "Are your two calls findings, or are they the tile size?"

Tile size and the distance binning are tuning parameters, not hypotheses. Across the four
calibrated Perturb-FISH runs they give 0, 2, 3 and 10 unique spillover calls. The called sets
were compared test by test (`scripts/call_stability.py`, results/summary/call_stability.*):

- 32 call rows across the four runs, **none reproduced in two or more runs**; every pairwise
  overlap between runs differing in a knob is 0;
- of the 96 (call, other run) pairs, 76 cannot be compared because that distance interval does
  not exist in the other binning, 12 were not identified there, and 8 were identified and not
  called. There is no pair where the same call appears twice;
- one of the 10 calls in the bin-sensitivity run is a non-targeting pseudo-target.

Sustained. The calls are reported as not reproducible and are no longer presented as findings.
The pre-registered hypotheses H2 and H3 were already unsupported; this removes the remainder.

### O4 (sustained in part; the mechanism was wrong). "You diagnosed clustered exposure and then fixed it by discarding 92% of your tests. Why is the cell still the unit?"

The diagnosis was that the null is anticonservative because exposed recipients share one clone's
niche. If that is the mechanism, the fix is to randomise at the unit that received the guide, not
to shrink every comparison to a tile. Three things were done.

1. **A clone-level randomisation null** (`src/spatialspill/clones.py`, E1 with
   `perm_null: clone`). A clone is a single-linkage component of same-label cells inside a
   stratum; the null re-randomises which guide each clone carries and leaves every clone's
   position, size and shape as observed, so null draws are as clumped as the data. The linkage
   radius is chosen from the data (`scripts/calibrate_clone_radius.py`: the smallest radius at
   which the observed same-label adjacency is no longer above the clone null; 25 um on
   Perturb-FISH, 8,255 clones from 9,374 labelled cells). At radius 0 the scheme reduces to the
   cell-level permutation, so the two nest. Clustered standard errors were not used instead
   because with few treated clusters they and the wild cluster bootstrap are both unreliable
   while cluster-level randomisation inference stays valid (MacKinnon and Webb 2020,
   doi:10.1016/j.jeconom.2020.04.024); the clustered-SE variant already in the project (E2 with
   `cluster_tile_um`) does indeed fail its gate: planted-null false-positive rates of 0.20 and
   0.17 at the first and outer ring in the everything scenario, against 0.11 and 0.10 for the
   same estimator without clustering.

2. **It helps and it is not a cure.** Non-targeting false-positive rate at p < 0.05 on
   Perturb-FISH, same estimator and same global strata, only the null changed:

   | null | tests identified | NTC p<0.05, all | NTC p<0.05, first ring | spillover NTC-FDP |
   |---|---|---|---|---|
   | cell-level (5d30bb4682) | 47,500 | 0.083 | 0.134 | 0.71 |
   | clone-level, 25 um (67bceb13b6) | 45,000 | 0.067 | 0.096 | 0.57 |
   | tile strata, 250 um (8c106a7091) | 4,000 | 0.036 | not identified | 0 |

   The clone null removes about half of the excess over nominal at the first ring while keeping
   95% of the tests, and it is still not calibrated. On the simulator under clonal assignment it
   improves interval coverage (0.908 to 0.922 in the outer ring, and 0.925 to 0.936 in the
   everything scenario) and lowers the null false-positive rate (0.035 to 0.015, 0.018 to 0.009),
   while tile strata identify nothing at all at 40,000 cells (results/9f59fe0bff). It does not
   restore power: spillover power stays at 0 in both.

3. **The stated mechanism does not hold for Perturb-FISH.** Counting units rather than cells
   (`scripts/recipient_units.py`, results/recipient_units/), the median target has 2, 6 and 27
   eligible recipients in rings 0, 1 and 2, drawn from 2, 5.5 and 18.5 distinct donor clones, so
   recipient cells per donor clone are 1.0, 1.2 and 1.4 and recipient cells per recipient clone
   are 1.0, 1.0 and 1.1. Recipients are **not** mostly clone-mates and mostly do not share a
   single donor clone's niche.

Sustained in part. Clustered exposure is real and accounts for roughly half the miscalibration,
which is why the clone null helps; the rest is regional confounding, which is why only local
strata calibrate and why the cost in tests is unavoidable with this design. The paper's sentence
"because exposed recipients share one clone's niche" is replaced by this decomposition.

### O5 (tested and dismissed). "Your calibration gate is easy: you plant clones of six cells and claim the data are far worse."

Measured with the same statistic on both sides (`scripts/simulator_realism.py`,
results/simulator_realism/; observed over expected same-label adjacency under the cell-level null,
exposure labels, Perturb-FISH geometry):

| scenario | planted clones | ratio (95%) |
|---|---|---|
| spill, independent assignment | one cell each | 1.25 (0.93 to 1.70) |
| spill_clonal, 6 cells in 40 um | 533 | 19.4 (17.3 to 22.3) |
| spill_misassign, no clonality planted | one cell each | 9.5 (7.7 to 11.6) |
| everything | 533 | 19.3 (17.1 to 23.4) |

Perturb-FISH on the same statistic is 3.2. The planted clonal regime is about six times harsher
than the screen it stands in for, so the gate failures reported under clonal assignment are
conservative rather than flattering. Dismissed.

The second row of that table is a finding in its own right and is now in the discussion:
misassignment alone, with no clonality planted at all, manufactures 9.5 times apparent same-label
clustering, because a mislabelled neighbour carries its donor's label. The clustering measured in
the real screens and the misassignment signature measured in the same screens are therefore not
independent pieces of evidence, and the observed clustering cannot be attributed to clonal growth
rather than guide miscalling on the evidence here. The first finding is stated accordingly.

### O6, O7, O8 (conceded, not fixable with these data)

- **One section.** Perturb-FISH, the dataset carrying the primary analysis, has
  `n_samples = 1`. Assumption A1 (no interference between samples) has no observable implication
  within it, the sample stratum is vacuous, and there is no biological replication. Every
  Perturb-FISH number is one tissue section.
- **Calibration rests on few pseudo-targets.** Perturb-FISH has 4 non-targeting guides,
  Spatial Perturb-seq has 1 (112 cells). A non-targeting-estimated false discovery proportion
  from one pseudo-target is a point with no precision, and the Spatial Perturb-seq calibration
  numbers should be read as indicative only.
- **E4 still reports no uncertainty**, so its ranking (AUROC about 0.9) cannot be turned into
  calls, and the power analysis remains one geometry and one panel.

### What a reader should take from the three passes

The negative result is stronger after this pass than before it, and for a better reason. The
published design fails on the real data by its own non-targeting control, not only in
simulation. Nothing survives the tuning knobs. The reason the standard null fails is now
decomposed into a clustered-exposure part, which a clone-level randomisation null fixes about
half of while keeping the data, and a regional part, which only local strata fix and which costs
92% of the tests. And the clustering that motivated the whole design is partly, perhaps largely,
a guide-calling artifact rather than clonal growth.

## Fourth pass, 2026-10-25: the work as a senior referee reads it, and what was done

This pass asks a different question from the third: not "are the numbers right" but "would a
careful reader at a strong department take this seriously, and what would they say". It covers
the presentation first, because that is what a reader sees first, then the science.

### A. Presentation

**A1. The timeline.** 71 of the 80 commits fall on three days (7 on 2026-10-04, 57 on 2026-10-05,
7 on 2026-10-09). Nobody reads that as a research project; they read it as a sprint, and they
will ask what was thought about and what was merely generated. Nothing about this can or should
be changed after the fact: commit dates are a record, and ADR-001 already says they were not
altered. The only honest remedy is forward-looking and is in docs/ROADMAP.md: the work that
remains (all sections of Perturb-Multi, a positive control, external baselines, review by a
statistician and a supervisor) takes months, and the log will show that it did.

**A2. The prose.** Several habits mark the earlier text as machine-assisted and, worse, as
written for its author rather than for a reader: sentence chains joined by colons, triads,
"honest" and "honestly" used as a virtue word (one subsection was titled "Prediction from gene
embeddings fails honestly"), notebook clock times quoted inside the manuscript ("notebook entries
of 07:47 to 08:03"), amendment identifiers (A6) and run hashes in running prose, and a title
that promises "what survives them". Fixed in the manuscript (the subsection is now "Gene
embeddings do not predict held-out effect profiles"; clock times and amendment identifiers are
gone from the main text; run hashes stay in the notebook and the supplement). The README is
rewritten for a reader who has thirty seconds. CRITIQUE.md and NOTEBOOK.md keep their register
on purpose: they are the record, not the paper.

**A3. The figures.** They were default matplotlib at 13 by 3.8 inches, 150 dpi PNG, DejaVu Sans,
the Tol palette, no panel letters, axis labels in lower case with underscores. A journal figure
is 89 or 183 mm wide, 5 to 7 pt Helvetica or Arial, vector, colour-blind safe, with lettered
panels. `src/spatialspill/plotting.py` now fixes all of that for every figure (Okabe and Ito
palette, mm sizes, PDF plus PNG, panel letters, TrueType embedding), and the manuscript includes
the PDFs.

**A4. The README.** A 340-word "findings in one paragraph" is not a README, it is an abstract
pasted at the top of a code repository. Repositories that accompany papers (the scverse
projects, the Theis and Regev labs' method repositories) open with one sentence, one figure, an
install line, a ten-line usage example, where the data come from, how to reproduce, and how to
cite. Rewritten in that shape.

**A5. The repository.** Scripts reach the package through `sys.path` edits instead of console
entry points; `reports/audit/*.log` files are committed; `dist/` is in the tree; the manuscript
has a 480-word abstract where Nature-portfolio journals allow 150 to 200 and no separation of
main text, Methods and Extended Data. The first three are small and left for the packaging pass
in the roadmap; the manuscript format is the last step before submission and is listed there.

### B. Science

**R1 (fatal as it stood). The published intercellular claim was never tested.** Binan et al.'s
intercellular result in the tumour section is the response of host T cells to a perturbed tumour
neighbour (`tcells_LFCs.csv`, 113 T-cell genes by 18 targets, 292 entries at q < 0.1). T cells
carry no library guide, so ADR-003 ("a recipient must carry a confirmed non-target guide")
excluded them as recipients, and every spillover analysis in the first three passes was tumour
cell to NTC tumour cell: a contrast the paper never reported. The project refuted a design nobody
had used on that dataset and left the one they had used untouched.

Fixed with a recipient policy for cell types the library cannot reach
(`GroupConfig(control_policy="recipient_type", recipient_cell_type="T cell")`; such a cell cannot
be an undetected sibling of its donor, so ADR-003 does not apply, but guide detection is
clustered, so `require_labelled_neighbour` matches controls on having a guide-carrying neighbour).
Four runs on the authors' own 14,232 T cells (`scripts/compare_published_tcell.py`):

| configuration | tests | spillover calls | NTC p<0.05 | NTC-FDP | published hits also called (of 292) | Spearman with published |
|---|---|---|---|---|---|---|
| published design (E0, control-only neighbours) | 38,000 | 2,348 | 0.291 | 1.00 | 112 | 0.54 |
| E1, cell-level null | 44,500 | 496 | 0.082 | 1.00 | 9 | 0.20 |
| E1, clone-level null | 41,000 | 382 | 0.063 | 0.84 | 7 | 0.20 |
| E1, 250 um tile strata | 15,500 | 1 | 0.048 | 1.00 | 0 | 0.00 |

The published design is reproduced (its estimates correlate 0.54 with the authors' table and it
recovers 112 of their 292 hits), and its non-targeting pseudo-targets are called at 26.2% of
tests at q < 0.1, which is the rate at which it calls real targets. Nothing in the published
T-cell result survives a matched, calibrated comparison. This is now the central real-data
result of the paper and is in Figure 7.

**R2. Agreement with the published autonomous effects is barely above chance.** Our autonomous
estimates for 32 tumour targets correlate with the authors' FR-Perturb profiles at a median
Spearman of 0.22, against a median of 0.13 and a 95th percentile of 0.35 when a target's estimate
is correlated with the published profile of a *different* target. Three of 32 targets exceed that
null (MYD88, MAP2K6, IRF5). Both methods agree on a large component shared by all targets; the
target-specific components they report mostly do not match
(`scripts/validate_published_autonomous.py`). The authors call 6,213 gene-target pairs at
q < 0.1 (about 40% of the panel per target), which is what a model with shared factors produces.

**R3. Autonomous effects do not replicate across sections in Perturb-Multi.** Each of five liver
sections analysed on its own (`scripts/section_replication.py`): the median Spearman correlation
of a target's autonomous profile between two sections is 0.023, against 0.017 (95th percentile
0.164) for mismatched target pairs; 2 of 102 targets exceed that; 205 of 6,196 single-section
calls at q < 0.1 are called in another section. No spillover test is identified within a single
section. A hit list from one section of this screen does not predict the next section.

**R4. The strata were vacuous.** The loader labels 14,232 T cells and leaves 172,983 cells as
"unknown", so "sample by cell type" was two strata and the global null was nearly an
unstratified permutation. If the regional confounding that only tiles remove were cell-type
composition, annotating the section should recover calibration without tiles. Annotated
(`scripts/annotate_cell_types.py`: 10 Leiden clusters on the 500-gene panel, marker scores; the
authors' T cells land in the T-cell cluster at 97%; 26,805 T cells, 1,251 fibroblasts, 159,159
tumour or other), the non-targeting rate at p < 0.05 moves from 0.083 to 0.079 overall and from
0.134 to 0.126 in the first ring. Named cell types explain almost none of it; the result with
Leiden clusters themselves as strata is recorded in the notebook. The confounding is spatial,
not compositional, at the resolution this panel allows.

**R5. No positive control.** No dataset here contains a known true intercellular effect, so the
pipeline's power claims rest on the simulator alone. The Perturb-FISH astrocyte screen (in vitro,
127 CRISPRi targets, on disk, not loaded) is the nearest thing to a contrast and is in the
roadmap; a designed positive control is what a referee will ask for and what the project cannot
supply from public data.

**R6. No external baseline.** Referees will name NCEM, MISTy, CellCharter and squidpy's
neighbourhood tests. The ladder E0 to E4 is home-made and the comparison is therefore internal.
Roadmap.

**R7. One in vivo screen carries the paper**, and it is one section with four non-targeting
guides. Conceded in the third pass; unchanged.

**R8. The venue.** A negative methods result on public data, without new data or experimental
confirmation, is a Nature Methods "Analysis", Genome Biology or Nature Communications paper if it
is done completely. It is not a Nature paper, and the roadmap says so.

### C. The reading after four passes

The paper's claim is now the strongest it has been and the narrowest: the design used to report
intercellular effects in the most cited in vivo spatial CRISPR screen produces its result from
non-targeting guides at the same rate as from real ones, on the authors' own cells; autonomous
effects in the other in vivo screen do not replicate between adjacent sections; the clustering
that was offered as the reason is partly a detection artifact and cannot be separated from guide
miscalling; and a correctly specified null fixes half of the problem while the other half needs
local strata that cost most of the data. What the field needs from a screen is stated in
numbers. What this project still lacks to be published well is stated in docs/ROADMAP.md.

### R6, revisited (2026-10-25, later). External baselines are in.

An NCEM-style joint linear model and squidpy neighbourhood enrichment were run through the same
non-targeting calibration (`src/spatialspill/estimators/baselines_external.py`, manuscript
section "Methods the field uses inherit the same failure"). On Perturb-FISH the linear model
calls non-targeting pseudo-targets at 26% (tumour recipients) and 22% (T-cell recipients) of
tests at p < 0.05 with a non-targeting false discovery proportion of 1.0, and reproduces the
published T-cell result about as well as the published design does; neighbourhood enrichment
calls 88% and 73% of its non-targeting (label, cluster) pairs. Both inherit the cell-level null
and both fail for the reason the published design fails. MISTy and CellCharter remain unrun;
nothing in their construction suggests a different outcome, and the roadmap says so.

### R5, revisited (2026-10-26). The astrocyte screen cannot be placed in space.

The deposit's count table has no cell identifier, the authors' index table is not deposited and
row order does not link to the Vizgen metadata (reports/audit/perturb_fish_astrocytes_inspection.md).
Loaded non-spatially; its autonomous effects agree with the published profiles target by target
(126 of 126 above the mismatched-target null, median Spearman 0.64), where the tumour section
gives 3 of 32. That is the useful thing it adds: the estimator is not the reason the tumour
profiles disagree. It is still not a positive control for spillover, and none exists in the
public data examined.

### R7 (E4 uncertainty), revisited (2026-10-26). Ensembles close most of the gap and expose the rest.

A five-member deep ensemble of E4 (`src/spatialspill/estimators/e4_ensemble.py`) takes the
planted-null false-positive rate from about 0.95 to 0.10 to 0.19 and interval coverage from
about 0.05 to 0.77 to 0.84 across scenarios, at which point the single network's apparent
power (0.85 to 0.97) is seen to have been false positives: calibrated power is 0.15 to 0.49 and
the false discovery proportion at q < 0.1 stays near 1. The objection is answered in the only
way that was available: the estimator now has honest intervals, and they say it cannot call
spillover at this size. It remains a ranking tool.
