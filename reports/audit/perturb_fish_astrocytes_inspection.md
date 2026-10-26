# Perturb-FISH astrocyte screen: what the deposit allows (2026-10-26)

Dataset: Binan et al., Cell 2025; Brain Image Library doi:10.35077/ace-gem-get,
`astrocytes/processed/finaltables/`. iPSC-derived astrocytes, CRISPRi, 127 targets plus two
control guide classes (`Control_NT`, `Control_ST`), 277-gene MERFISH panel, four wells on two
coverslips plus a fifth sample.

## Files in the deposit

| file | shape | content |
|---|---|---|
| `merfish_perturbed_cells_astrocytes.csv` | 14,926 x 277, header = genes | counts of the authors' QC-passing perturbed cells, no cell identifier |
| `perturbation_design_astrocytes.csv` | 129 x 14,926 | 0/1/2 design: 127 targets and 2 controls; 12,748 cells carry one guide class, 2,178 two |
| `effects_astrocytes_LFCs.csv`, `effects_astrocytes_qvals.csv` | 277 x 129 | FR-Perturb effect tables |
| `all_calcium_cell_IDs.csv`, `calcium_clusters.csv` | 72,377 rows | (well, cell index) and calcium cluster for cells matched to the time lapse |
| `cell_metadata_region0/1.csv` (from `processed/sample1and2/MERFISH/DeriveEntityMetadataTask`) | 105,561 and 91,010 cells | Vizgen segmentation: EntityID, centre, volume, transcript count |

## Linkage

The authors re-segmented the mosaics themselves (`astrocyte_preprocessing/revisionsmerfishcounttable*.m`
in github.com/lbinan/Perturb-FISH) and wrote their count tables with a mask-label index in
column 1; `astrocyteanalysis/preppingFRRevs.m` then wrote the deposited expression table as
`goodperturbedcellsGoodGenesmerfish.csv` with columns `3:end`, i.e. **with the index column
removed**, and the matching `(well, index)` table (`goodcellsallindex.csv`, 14,926 rows) was not
deposited. The Vizgen `cell_metadata` tables describe a different segmentation. Tested here
(`scripts/astrocyte_forensics.py`): matching expression-row totals to `transcript_count` in
metadata order gives a monotone match for 23 of 14,926 rows in the best of four orderings, so
row order does not link the two.

Consequence: **the 14,926 perturbed astrocytes cannot be placed in space from the deposit.** A
spatial analysis would need the segmentation masks (`astrocytes/masks/` on the Brain Image
Library, image files) and the undeposited `(well, index)` table, or a request to the authors.
The Brain Image Library server did not answer directory listings on 2026-10-26 (connection
timeouts), so whether more tables exist under `processed/sample*/` could not be checked.

## What is analysed

The non-spatial part: autonomous effects of each target against the two control classes, with a
label-permutation null, compared with the published FR-Perturb profiles the same way as for the
tumour section (matched against mismatched-target correlations). Cells carrying two guide
classes are labelled `multi` and excluded from both roles. No spillover estimand exists for this
dataset here.
