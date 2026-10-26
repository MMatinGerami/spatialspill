# SpatialSpill pipeline. `make reproduce` regenerates everything from a clean clone.
# Every target is a script in scripts/; outputs land in results/<config_hash>/ or reports/.

UV ?= uv run
PY := $(UV) python
CONFIG ?= configs/default.yaml

.PHONY: help setup lint test smoke data audit real bench analyze review paper reproduce clean-results

help:
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | sort | awk 'BEGIN {FS = ":.*?## "}; {printf "  %-16s %s\n", $$1, $$2}'

setup: ## install the locked environment
	uv sync --extra torch --extra pert

lint: ## ruff + mypy
	$(UV) ruff check . && $(UV) ruff format --check . && $(UV) mypy

test: ## pytest with coverage gate
	$(UV) pytest

smoke: ## pipeline on the bundled subset (what CI runs)
	$(PY) scripts/run_pipeline.py --config configs/smoke.yaml

data: ## download raw data (idempotent, md5-checked)
	$(PY) scripts/download_data.py --all

audit: data ## per-dataset audit reports
	$(PY) scripts/audit_datasets.py --config $(CONFIG)

# Real-data runs reported in the manuscript (final configuration, NOTEBOOK 2026-10-05).
# Pinned so that `make paper` works from a clean clone, where the large estimate files
# are not present; override with FISH_RUN=... after a new `make real`.
FISH_RUN ?= results/197e22efb1
MULTI_RUN ?= results/fddb2ec60c

# Simulator runs shown in the manuscript (NOTEBOOK 2026-10-05). Pinned: picking the newest
# benchmark by date picked up the later ablation and power runs instead.
BENCH_RUN ?= results/a0b119699d
GATE_RUN ?= results/b4c9dbe669

real: ## pre-registered real-data runs (E1 and E2 configs)
	for c in e1_perturb_fish e1_perturb_fish_tile250 e2_perturb_fish_sb0 e2_perturb_fish_sb40 e1_perturb_multi e2_perturb_multi_sb40 e2_perturb_multi_sb150 e2_spatial_perturbseq e2_perturb_dbit; do \
	  $(PY) scripts/run_pipeline.py --config configs/$$c.yaml || exit 1; done

bench: ## simulator benchmarks
	$(PY) scripts/benchmark_simulator.py --config configs/benchmark_small.yaml
	$(PY) scripts/benchmark_simulator.py --config configs/benchmark_power.yaml
	$(PY) scripts/benchmark_simulator.py --config configs/benchmark_spatial.yaml

# Third pass, 2026-10-24 (CRITIQUE.md "Strict external review"): the clustering decomposition,
# the published design on real data, the clone-level null, call stability and the realism check.
CLONE_RADIUS ?= 25

review: ## third-pass analyses answering the 2026-10-24 review
	$(PY) scripts/clustering_decomposition.py --dataset perturb_fish perturb_multi perturb_map perturb_dbit spatial_perturbseq
	$(PY) scripts/calibrate_clone_radius.py --dataset perturb_fish
	$(PY) scripts/run_pipeline.py --config configs/e0_published_perturb_fish.yaml
	$(PY) scripts/run_pipeline.py --config configs/e1_perturb_fish_clone.yaml
	$(PY) scripts/recipient_units.py --dataset perturb_fish --clone-radius $(CLONE_RADIUS)
	$(PY) scripts/simulator_realism.py --geometry perturb_fish
	$(PY) scripts/benchmark_simulator.py --config configs/benchmark_clone.yaml
	$(PY) scripts/call_stability.py --by-interval --runs results/8c106a7091 results/a16b3fdbc3 results/055d929ee0 results/af478b8e52
	# fourth pass, 2026-10-25: the published tumour-to-T-cell contrast, agreement with published
	# autonomous effects, cross-section replication, cell-type and state strata
	for c in e0_published_tcell_perturb_fish e1_tcell_perturb_fish e1_tcell_perturb_fish_clone e1_tcell_perturb_fish_tile250; do \
	  $(PY) scripts/run_pipeline.py --config configs/$$c.yaml || exit 1; done
	$(PY) scripts/compare_published_tcell.py --results $$(grep -l recipient_type results/*/config.yaml | xargs -n1 dirname)
	$(PY) scripts/validate_published_autonomous.py --results results/5d30bb4682
	$(PY) scripts/section_replication.py --sections 0 1 2 3 4 5 6 7 8 9 10 --n-perm 100
	$(PY) scripts/run_pipeline.py --config configs/e1_perturb_multi_all.yaml
	$(PY) scripts/annotate_cell_types.py --dataset perturb_fish
	$(PY) scripts/run_pipeline.py --config configs/e1_perturb_fish_annot.yaml
	$(PY) scripts/run_pipeline.py --config configs/e1_perturb_fish_leiden.yaml
	# external baselines through the same calibration (NCEM-style linear model, squidpy)
	for c in e5_perturb_fish e5_tcell_perturb_fish e6_perturb_fish e6_tcell_perturb_fish; do \
	  $(PY) scripts/run_pipeline.py --config configs/$$c.yaml || exit 1; done
	$(PY) scripts/benchmark_simulator.py --config configs/benchmark_external.yaml
	# the astrocyte screen: linkage forensics and the one estimand the deposit supports
	$(PY) scripts/astrocyte_forensics.py
	$(PY) scripts/astrocyte_autonomous.py --n-perm 200
	# E4 with deep-ensemble uncertainty, autonomous and spillover-scorable settings
	$(PY) scripts/benchmark_simulator.py --config configs/benchmark_e4_ensemble.yaml
	$(PY) scripts/benchmark_simulator.py --config configs/benchmark_e4_ensemble_spill.yaml
	$(PY) scripts/aggregate_results.py

analyze: ## downstream analysis on the latest E2 runs
	$(PY) scripts/clonality_analysis.py --dataset perturb_fish perturb_map perturb_multi spatial_perturbseq perturb_dbit
	$(PY) scripts/analyze_real.py --results $(FISH_RUN)
	$(PY) scripts/analyze_real.py --results $(MULTI_RUN) --organism mouse
	$(PY) scripts/heldout_technology.py --train $(FISH_RUN) --test $(MULTI_RUN)
	$(PY) scripts/case_study.py --results $(FISH_RUN)
	$(PY) scripts/aggregate_results.py

paper: ## figures, tables and the PDF
	$(PY) scripts/make_figures.py --fish $(FISH_RUN) --multi $(MULTI_RUN) --bench $(BENCH_RUN) --gate $(GATE_RUN)
	cp $(FISH_RUN)/case_top.png paper/figures/fig5_case.png
	cd paper && latexmk -pdf -interaction=nonstopmode main.tex >/dev/null 2>&1 || pdflatex -interaction=nonstopmode main.tex >/dev/null
	$(PY) scripts/check_citations.py paper docs

reproduce: setup data audit real bench analyze review paper ## regenerate every result from a clean clone

clean-results:
	rm -rf results/*/
