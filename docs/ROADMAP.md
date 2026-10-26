# What it would take to publish this well

Written 2026-10-25 after the fourth review pass (CRITIQUE.md). This is the list of things the
repository cannot supply by itself, in the order a journal would ask for them, with an honest
estimate of where the work stands against each.

## 1. Where the work stands

The result is a negative, methodological one: on five public in vivo spatial CRISPR screens, the
intercellular ("spillover") effects that published analyses report do not survive calibration
against non-targeting guides, the design in common use fails on the data it was used on, the
reasons are identified (guide detection clustering, label clustering, clumped exposure, regional
confounding), and a power analysis says what a screen would need. All of that is reproducible
from `make reproduce`.

That is a publishable analysis, and the right venue for it is a methods or resource journal that
publishes benchmark and "analysis" articles. It is not, on its own, a *Nature* paper: those need
either new data or a positive discovery with experimental confirmation, and this has neither.
The realistic targets, in descending order of fit, are Nature Methods (Analysis), Genome Biology,
Nature Communications, Cell Systems or Bioinformatics. Aiming at them is the honest goal; what
follows is what each will ask.

## 2. What every referee will ask for, and what exists

| Requirement | Status | What is needed |
|---|---|---|
| Replication across biological units | Perturb-FISH is one section. Perturb-Multi: all 11 sections analysed; autonomous effects do not replicate between sections (1 of 109 targets above the mismatched-target null), and six sections carry too few guides to identify anything | Find a second in vivo screen with several sections and many non-targeting guides |
| A positive control | None: no dataset here has a known true intercellular effect. The Perturb-FISH astrocyte screen was loaded but cannot be placed in space from the deposit (no cell identifier in the counts; the authors' index table is not deposited), so only its autonomous effects are analysed | A co-culture or in vitro screen with a designed ligand or receptor knockout, or a synthetic spike-in of a known signal into real geometry; for the astrocytes, the segmentation masks on the Brain Image Library plus the authors' index table, or a request to them |
| Agreement with published autonomous effects | Checked on Perturb-FISH: only 3 of 32 targets correlate with the authors' FR-Perturb profile above the mismatched-target null | Report as is; it is a finding about shared non-specific structure |
| The published intercellular contrast, retested | Done: tumour to T cell in Perturb-FISH, reproduced (Spearman 0.54) and found uncalibrated (non-targeting FDP 1.0) | Report as the central real-data result |
| Comparison with existing spatial-interaction methods | Done for an NCEM-style joint linear model and squidpy neighbourhood enrichment: both call non-targeting pseudo-targets far above nominal on Perturb-FISH and are scored on the simulator (manuscript, external baselines section) | MISTy and CellCharter remain; the result is expected to be the same, since both inherit a cell-level null |
| Uncertainty for every estimator | Done for E4: a five-member deep ensemble takes its planted-null false-positive rate from about 0.95 to 0.10 to 0.19 and coverage from about 0.05 to 0.77 to 0.84, and reveals that its calibrated spillover power is 0.15 to 0.49 (ran on the Apple GPU; no external GPU was needed) | Conformal intervals on top of the ensemble if nominal coverage is wanted; E4 stays a ranking tool |
| Independent review of the statistics | None | A statistician co-author or a supervisor's read of docs/estimands.md and the clone null before submission |
| Experimental validation | None | Not required for a methods paper; required for any biological claim. There is none to validate at present |
| Timeline credibility | 71 of 80 commits fall on three days | Do not rewrite history. The work above takes months and the log will show it |

## 3. Compute

Nothing in this project is GPU-bound. The expensive parts are permutation nulls on 150,000 to
750,000 cells, which run on this machine in minutes to hours, and the Perturb-Multi full set (11
sections, about 1.6 million cells), which is a few hours here. The only GPU use is E4, and a
Kaggle notebook (free T4 or P100) or Google Colab covers it. A paid GPU would be money spent on
the least informative estimator.

## 4. Order of work

1. A second in vivo dataset; if none exists with enough non-targeting guides, say so in the
   paper: that absence is itself a design recommendation.
2. Supervisor and statistician review; co-authors.
3. Manuscript to journal format: 150-word abstract, 3,000-word main text, Methods, Extended Data.
