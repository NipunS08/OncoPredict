PYTHON ?= .venv/bin/python
NODE ?= node
WORKERS ?= 5
export PYTHONPATH := src
export OMP_NUM_THREADS := 1
export OPENBLAS_NUM_THREADS := 1
export VECLIB_MAXIMUM_THREADS := 1
export MKL_NUM_THREADS := 1
export UV_CACHE_DIR := $(CURDIR)/.cache/uv

.PHONY: help setup fetch test lint audit pilot primary adaptive sensitivity uncertainty comparators costs strata simulation interval-check report verify reproduce screen screen-fetch followup followup-fetch followup-env
.PHONY: compatibility-fetch compatibility compatibility-verify
.PHONY: budget budget-points budget-bootstrap budget-committee budget-simulation budget-report budget-verify
.PHONY: readiness rehearsal rehearsal-verify
.PHONY: review review-verify review-replay review-replay-verify review-browser
.PHONY: intervals intervals-engine intervals-development intervals-report intervals-verify intervals-audit validation-size validation-size-verify
.PHONY: ordering ordering-simulation ordering-source ordering-report ordering-verify ordering-audit
.PHONY: synthetic synthetic-verify
.PHONY: transfer transfer-train transfer-report transfer-verify transfer-audit
.PHONY: pretraining pretraining-train pretraining-report pretraining-verify pretraining-audit
.PHONY: active active-train active-report active-verify active-audit
.PHONY: adaptivity adaptivity-train adaptivity-control adaptivity-report adaptivity-verify adaptivity-audit
.PHONY: ablation ablation-train ablation-report ablation-verify ablation-audit
.PHONY: forecast forecast-oracle forecast-pilot forecast-report forecast-verify forecast-audit
.PHONY: blend blend-train blend-report blend-verify blend-audit
.PHONY: leads leads-fetch leads-verify lab lab-verify lab-browser
.PHONY: decomposition decomposition-verify lab-portable lab-portable-verify lab-portable-browser
.PHONY: ranking ranking-train ranking-report ranking-audit ranking-verify
.PHONY: hybrid hybrid-development hybrid-evaluation hybrid-report hybrid-audit hybrid-verify
.PHONY: foundation-screen foundation-screen-fetch foundation-screen-verify
.PHONY: foundation-env foundation-fetch foundation-check foundation foundation-report foundation-audit foundation-verify
.PHONY: centered centered-report centered-audit centered-verify
.PHONY: frozen frozen-verify claims release-check
FOUNDATION_PYTHON := PYTHONPATH=.cache/foundation-libs:src $(PYTHON)
help:
	@echo "make setup         create the locked Python environment"
	@echo "make fetch         fetch missing public files and verify all input hashes"
	@echo "make test lint     run checks without requiring real study data"
	@echo "make audit pilot   verify the sources, then run a short rehearsal"
	@echo "make reproduce     run all analyses with the local Python environment"
	@echo "make report        audit existing run ledgers and refresh the offline demo"
	@echo "make screen-fetch  fetch and verify additional validation candidates"
	@echo "make screen        rerun the candidate data audit offline, without fitting"
	@echo "make followup-fetch  prepare Step 2 metadata and optional HDF5 reader"
	@echo "make followup        verify follow-up fields and cohort grouping offline"
	@echo "make compatibility-fetch   check the four Step 3 inputs, fetching any missing files"
	@echo "make compatibility         run the five source analyses and paired bootstrap"
	@echo "make compatibility-verify  replay Step 3 fits and check saved intervals offline"
	@echo "make budget         run the Step 4 review-budget study after Step 3"
	@echo "make budget-verify  check the Step 4 results and deterministic refits offline"
	@echo "make readiness      check the current restrictions on external evaluation"
	@echo "make rehearsal      freeze and evaluate models on synthetic data only"
	@echo "make rehearsal-verify  verify the saved rehearsal and population calculation"
	@echo "make review          refresh the 60% panel from the completed source study"
	@echo "make review-verify   recount, check the two exports and verify Steps 4 and 5"
	@echo "make review-replay   refit the main analyses in a clean offline environment"
	@echo "make review-replay-verify  compare the saved replay record to current files"
	@echo "make review-browser  test the offline demo with Node 20+ and Chromium"
	@echo "make intervals           run both synthetic statistical studies and verify results"
	@echo "make intervals-development  compile and run the paired interval and training-size study"
	@echo "make validation-size    simulate independent test sizes for frozen models"
	@echo "make intervals-verify    verify both Step 7 ledgers and reports with refit checks"
	@echo "make intervals-audit     independently recount Step 7 numeric records without refitting"
	@echo "make ordering            compare the candidate, then run the descriptive source check"
	@echo "make ordering-simulation  run the fixed simulation grid without biological data"
	@echo "make ordering-audit       independently recount saved simulation and source scores"
	@echo "make ordering-verify      check the ledgers, mathematical approximation and refits"
	@echo "make synthetic         generate a stand-alone fictional dataset for small-sample learning"
	@echo "make synthetic-verify  replay and compare all synthetic files and their ZIP archive"
	@echo "make transfer          train and compare neural networks with and without pretraining"
	@echo "make transfer-verify   reload saved weights and independently check the synthetic study"
	@echo "make pretraining             run masked pretraining and all seven label budgets (Steps 9 and 10)"
	@echo "make pretraining-verify      check trained models and independently recount the learning curves"
	@echo "make active            run and verify the synthetic active-learning experiment"
	@echo "make active-verify     rescore saved models, replay selected draws and audit results"
	@echo "make adaptivity            stress-test frozen selectors across eight matched conditions"
	@echo "make adaptivity-verify     rescore, replay and audit the synthetic stress experiment"
	@echo "make ablation            isolate the four adaptive selection components and verify results"
	@echo "make ablation-verify     check frozen fits, forecasts, attributions and report"
	@echo "make forecast            run the simulator diagnostic, then the adaptive blend pilot"
	@echo "make forecast-verify     rescore the two stages and check the blend histories"
	@echo "make blend            validate the frozen blend at seven review budgets"
	@echo "make blend-verify     rescore the frozen validation study and recount decisions"
	@echo "make leads            audit the 29 public metadata and supplementary files offline"
	@echo "make leads-fetch      retrieve and check missing public Step 16 inputs"
	@echo "make leads-verify     verify review decisions, typed table linkage and permission checks"
	@echo "make decomposition            decompose simulated gains and losses at 25, 38 and 50 reviews"
	@echo "make decomposition-verify     compare all 39 summaries with the original study"
	@echo "make ranking            compare five survival models on matched simulated follow-up"
	@echo "make ranking-verify     replay all archived scores and independently recount the results"
	@echo "make ranking-audit      check the two exported ranking tables using only Python"
	@echo "make hybrid            select, freeze and test neural survival models on synthetic data"
	@echo "make hybrid-verify     rescore both stages and verify the frozen choice and reports"
	@echo "make hybrid-audit      recount model selection and 13 paired comparisons from CSVs"
	@echo "make foundation-screen-verify   check public RAVmodel project IDs from cached metadata"
	@echo "make foundation-screen-fetch    fetch missing study metadata and verify the screen"
	@echo "make foundation-env foundation-fetch   install optional R data reader and fetch pinned inputs"
	@echo "make foundation-check      verify checkpoint, package examples and platform coverage"
	@echo "make foundation            run the transfer study on fictional profiles and check tables"
	@echo "make foundation-audit      recount transfer results from aggregate exports offline"
	@echo "make foundation-verify     regenerate and compare both simulation studies and figures"
	@echo "make centered            run the centered-expression and shift study on fictional profiles"
	@echo "make centered-audit      recount Step 21 curves, shifts and 8 contrasts from CSVs"
	@echo "make centered-verify     replay the Step 21 simulation, summaries and figure byte for byte"
	@echo "make frozen            freeze the full-review model and simulate external test precision"
	@echo "make frozen-verify     reproduce the frozen model and precision table byte for byte"
	@echo "make claims            check headline numbers in README, summary, status and manuscript"
	@echo "make release-check     check tracked files and history for private data before any release"
	@echo "make lab               export verified simulation aggregates for the offline explorer"
	@echo "make lab-portable      build reports/OncoPredict.html as one self-contained file"
	@echo "make lab-portable-verify   check the standalone explorer and its inputs"
	@echo "make lab-browser       check interactive comparisons in local headless Chromium"
	@echo "make lab-portable-browser  check all 390 comparisons in the standalone file"

setup:
	uv sync --locked --python 3.12

fetch:
	$(PYTHON) -m oncopredict.reproduction --fetch

screen-fetch: fetch
	$(PYTHON) -m oncopredict.screen --fetch

screen:
	$(PYTHON) -m oncopredict.screen

# Keep h5py separate from the original benchmark environment and lockfile.
followup-env:
	uv pip install --python $(PYTHON) --target .cache/followup-libs --no-deps "h5py==3.16.0"

followup-fetch: screen-fetch followup-env
	$(PYTHON) -m oncopredict.followup --fetch
	PYTHONPATH=.cache/followup-libs:src $(PYTHON) -m oncopredict.spatial_followup --fetch

followup:
	$(PYTHON) -m oncopredict.followup
	PYTHONPATH=.cache/followup-libs:src $(PYTHON) -m oncopredict.spatial_followup

compatibility-fetch:
	$(PYTHON) -m oncopredict.compatibility --fetch

compatibility:
	$(PYTHON) -m oncopredict.compatibility --workers $(WORKERS)
	$(MAKE) compatibility-verify

compatibility-verify:
	$(PYTHON) -m oncopredict.compatibility_verify

# The frozen Step 3 gene list is the only cross-study input to Step 4.
budget:
	$(MAKE) budget-points
	$(MAKE) budget-bootstrap
	$(MAKE) budget-committee
	$(MAKE) budget-simulation
	$(MAKE) budget-report
	$(MAKE) budget-verify

budget-points:
	$(PYTHON) -m oncopredict.budget --workers $(WORKERS)

budget-bootstrap:
	$(PYTHON) -m oncopredict.budget_resampling --workers $(WORKERS)

budget-committee:
	$(PYTHON) -m oncopredict.budget_committee

budget-simulation:
	$(PYTHON) -m oncopredict.budget_simulation --workers $(WORKERS)
	$(PYTHON) -m oncopredict.budget_precision

budget-report:
	$(PYTHON) -m oncopredict.budget_report

budget-verify:
	$(PYTHON) -m oncopredict.budget_precision --verify
	$(PYTHON) -m oncopredict.budget_report --verify

readiness:
	$(PYTHON) -m oncopredict.readiness

rehearsal: readiness
	$(PYTHON) -m oncopredict.rehearsal freeze
	$(PYTHON) -m oncopredict.rehearsal evaluate --workers $(WORKERS)
	$(PYTHON) -m oncopredict.rehearsal_repeat --workers $(WORKERS)
	$(PYTHON) -m oncopredict.rehearsal_report
	$(MAKE) rehearsal-verify

rehearsal-verify:
	$(PYTHON) -m oncopredict.rehearsal verify
	$(PYTHON) -m oncopredict.rehearsal_report --verify

review:
	$(PYTHON) -m oncopredict.review

review-verify:
	$(PYTHON) -I -S scripts/recount_study.py
	$(PYTHON) -m oncopredict.review --verify
	$(MAKE) budget-verify rehearsal-verify

review-replay:
	$(PYTHON) scripts/clean_replay.py --workers $(WORKERS)
	$(MAKE) review-replay-verify

review-replay-verify:
	$(PYTHON) scripts/clean_replay.py --verify

review-browser:
	"$(NODE)" scripts/check_demo.mjs

intervals-engine:
	$(PYTHON) -m oncopredict.intervals_engine
	$(PYTHON) -m pytest -q tests/test_intervals_parity.py

intervals-development: intervals-engine
	$(PYTHON) -m oncopredict.intervals --workers $(WORKERS)
	$(MAKE) intervals-report

intervals-report:
	$(PYTHON) -m oncopredict.intervals_report

validation-size:
	$(PYTHON) -m oncopredict.validation_size

validation-size-verify:
	$(PYTHON) -m oncopredict.validation_size --verify

intervals-audit:
	$(PYTHON) -I scripts/audit_intervals.py

intervals-verify:
	$(PYTHON) -m oncopredict.intervals_report --verify
	$(MAKE) validation-size-verify
	$(MAKE) intervals-audit

intervals:
	$(MAKE) intervals-development
	$(MAKE) validation-size
	$(MAKE) intervals-verify

ordering-simulation:
	$(PYTHON) -m oncopredict.ordering --workers $(WORKERS)

ordering-source:
	$(PYTHON) -m oncopredict.ordering_source --workers $(WORKERS)

ordering-report:
	$(PYTHON) -m oncopredict.ordering_report

ordering-audit:
	$(PYTHON) scripts/audit_ordering.py

ordering-verify:
	$(PYTHON) -m oncopredict.ordering_report --verify
	$(MAKE) ordering-audit

ordering:
	$(MAKE) ordering-simulation
	$(MAKE) ordering-source
	$(MAKE) ordering-report
	$(MAKE) ordering-verify

synthetic:
	$(PYTHON) -m oncopredict.synthetic

synthetic-verify:
	$(PYTHON) -m oncopredict.synthetic --verify

transfer-train: synthetic
	$(PYTHON) -m oncopredict.transfer --workers $(WORKERS)

transfer-report:
	$(PYTHON) -m oncopredict.transfer_report

transfer-audit:
	$(PYTHON) scripts/audit_transfer.py

transfer-verify: synthetic-verify
	$(PYTHON) -m oncopredict.transfer_report --verify
	$(MAKE) transfer-audit

transfer:
	$(MAKE) transfer-train
	$(MAKE) transfer-report
	$(MAKE) transfer-verify

pretraining-train:
	$(PYTHON) -m oncopredict.pretraining --workers $(WORKERS)

pretraining-report:
	$(PYTHON) -m oncopredict.pretraining_report

pretraining-audit:
	$(PYTHON) scripts/audit_pretraining.py

pretraining-verify:
	$(PYTHON) -m oncopredict.pretraining_report --verify
	$(MAKE) pretraining-audit

pretraining:
	$(MAKE) pretraining-train
	$(MAKE) pretraining-report
	$(MAKE) pretraining-verify

active-train:
	$(PYTHON) -m oncopredict.active --workers $(WORKERS)

active-report:
	$(PYTHON) -m oncopredict.active_report

active-audit:
	$(PYTHON) scripts/audit_active.py

active-verify:
	$(PYTHON) -m oncopredict.active_report --verify
	$(MAKE) active-audit

active:
	$(MAKE) active-train
	$(MAKE) active-report
	$(MAKE) active-verify

adaptivity-train:
	$(PYTHON) -m oncopredict.adaptivity --workers $(WORKERS)

adaptivity-control:
	$(PYTHON) -m oncopredict.adaptivity_followup --workers $(WORKERS)

adaptivity-report:
	$(PYTHON) -m oncopredict.adaptivity_report

adaptivity-audit:
	$(PYTHON) scripts/audit_adaptivity.py

adaptivity-verify:
	$(PYTHON) -m oncopredict.adaptivity_followup --verify --workers $(WORKERS)
	$(PYTHON) -m oncopredict.adaptivity_report --verify --workers $(WORKERS)
	$(MAKE) adaptivity-audit

adaptivity:
	$(MAKE) adaptivity-train
	$(MAKE) adaptivity-control
	$(MAKE) adaptivity-report
	$(MAKE) adaptivity-verify

ablation-train:
	$(PYTHON) -m oncopredict.ablation --workers $(WORKERS)

ablation-report:
	$(PYTHON) -m oncopredict.ablation_report

ablation-audit:
	$(PYTHON) scripts/audit_ablation.py

ablation-verify:
	$(PYTHON) -m oncopredict.ablation_report --verify --workers $(WORKERS)
	$(MAKE) ablation-audit

ablation:
	$(MAKE) ablation-train
	$(MAKE) ablation-report
	$(MAKE) ablation-verify

forecast-oracle:
	$(PYTHON) -m oncopredict.forecast oracle --workers $(WORKERS)

forecast-pilot:
	$(PYTHON) -m oncopredict.forecast pilot --workers $(WORKERS)

forecast-report:
	$(PYTHON) -m oncopredict.forecast_report

forecast-audit:
	$(PYTHON) scripts/audit_forecast.py

forecast-verify:
	$(PYTHON) -m oncopredict.forecast_report --verify --workers $(WORKERS)
	$(MAKE) forecast-audit

forecast:
	$(MAKE) forecast-oracle
	$(MAKE) forecast-pilot
	$(MAKE) forecast-report
	$(MAKE) forecast-verify

blend-train:
	$(PYTHON) -m oncopredict.blend --workers $(WORKERS)

blend-report:
	$(PYTHON) -m oncopredict.blend_report

blend-audit:
	$(PYTHON) scripts/audit_blend.py

blend-verify:
	$(PYTHON) -m oncopredict.blend_report --verify --workers $(WORKERS)
	$(MAKE) blend-audit

blend:
	$(MAKE) blend-train
	$(MAKE) blend-report
	$(MAKE) blend-verify

leads:
	$(PYTHON) -m oncopredict.leads

leads-fetch:
	$(PYTHON) -m oncopredict.leads --fetch --verify

leads-verify:
	$(PYTHON) -m oncopredict.leads --verify
	$(MAKE) readiness

decomposition:
	$(PYTHON) -m oncopredict.decomposition_report

decomposition-verify:
	$(PYTHON) -m oncopredict.decomposition_report --verify

ranking-train:
	$(PYTHON) -m oncopredict.ranking --workers $(WORKERS)

ranking-report:
	$(PYTHON) -m oncopredict.ranking_report

ranking-audit:
	$(PYTHON) scripts/audit_ranking.py

ranking-verify:
	$(PYTHON) -m oncopredict.ranking_report --verify --workers $(WORKERS)
	$(MAKE) ranking-audit

ranking:
	$(MAKE) ranking-train
	$(MAKE) ranking-report
	$(MAKE) ranking-verify

hybrid-development:
	$(PYTHON) -m oncopredict.hybrid development --workers $(WORKERS)

hybrid-evaluation:
	$(PYTHON) -m oncopredict.hybrid evaluation --workers $(WORKERS)

hybrid-report:
	$(PYTHON) -m oncopredict.hybrid_report

hybrid-audit:
	$(PYTHON) scripts/audit_hybrid.py

hybrid-verify:
	$(PYTHON) -m oncopredict.hybrid_report --verify --workers $(WORKERS)
	$(MAKE) hybrid-audit

hybrid:
	$(MAKE) hybrid-development
	$(MAKE) hybrid-evaluation
	$(MAKE) hybrid-report
	$(MAKE) hybrid-verify

foundation-screen:
	$(PYTHON) -m oncopredict.foundation_metadata

foundation-screen-fetch:
	$(PYTHON) -m oncopredict.foundation_metadata --fetch --verify

foundation-screen-verify:
	$(PYTHON) -m oncopredict.foundation_metadata --verify

foundation-env:
	uv pip install --python $(PYTHON) --target .cache/foundation-libs --no-deps rdata==1.0.0 xarray==2025.12.0

foundation-fetch:
	$(PYTHON) -m oncopredict.foundation_sources --fetch

foundation-check:
	$(FOUNDATION_PYTHON) -m oncopredict.foundation_model

foundation:
	$(FOUNDATION_PYTHON) -m oncopredict.foundation --workers $(WORKERS)
	$(FOUNDATION_PYTHON) -m oncopredict.foundation_offset
	$(MAKE) foundation-report
	$(MAKE) foundation-audit

foundation-report:
	$(PYTHON) -m oncopredict.foundation_report

foundation-audit:
	$(PYTHON) scripts/audit_foundation.py

foundation-verify:
	$(FOUNDATION_PYTHON) -m oncopredict.foundation --workers $(WORKERS) --verify
	$(FOUNDATION_PYTHON) -m oncopredict.foundation_offset --verify
	$(PYTHON) -m oncopredict.foundation_report --verify
	$(MAKE) foundation-audit

centered:
	$(FOUNDATION_PYTHON) -m oncopredict.centered --workers $(WORKERS)
	$(MAKE) centered-report
	$(MAKE) centered-audit

centered-report:
	$(PYTHON) -m oncopredict.centered_report

centered-audit:
	$(PYTHON) scripts/audit_centered.py

centered-verify:
	$(FOUNDATION_PYTHON) -m oncopredict.centered --workers $(WORKERS) --verify
	$(PYTHON) -m oncopredict.centered_report --verify
	$(MAKE) centered-audit

frozen:
	$(PYTHON) -m oncopredict.frozen
	$(PYTHON) -m oncopredict.frozen_precision

frozen-verify:
	$(PYTHON) -m oncopredict.frozen --verify
	$(PYTHON) -m oncopredict.frozen_precision --verify

claims:
	$(PYTHON) -I scripts/check_claims.py

release-check:
	$(PYTHON) -I scripts/check_release.py

lab:
	$(PYTHON) -m oncopredict.lab

lab-verify:
	$(PYTHON) -m oncopredict.lab --verify

lab-browser:
	$(NODE) scripts/check_demo.mjs --lab

lab-portable: lab
	$(PYTHON) -m oncopredict.portable_lab

lab-portable-verify:
	$(PYTHON) -m oncopredict.portable_lab --verify

lab-portable-browser:
	$(NODE) scripts/check_demo.mjs --lab --portable

test:
	$(PYTHON) -m pytest -q

lint:
	.venv/bin/ruff check src tests scripts
	.venv/bin/ruff format --check src tests scripts

audit:
	$(PYTHON) -m oncopredict.reproduction

pilot primary adaptive sensitivity:
	$(PYTHON) -m oncopredict.benchmark --mode $@

uncertainty:
	$(PYTHON) -m oncopredict.resampling --workers $(WORKERS)

comparators costs strata simulation report:
	$(PYTHON) -m oncopredict.$@

interval-check:
	$(PYTHON) -m oncopredict.interval_check

verify:
	$(MAKE) lint test
	$(MAKE) audit
	$(MAKE) report

# Stage the dependencies even when invoked with make -j.
reproduce:
	$(MAKE) fetch test lint
	$(MAKE) audit
	$(MAKE) primary
	$(MAKE) simulation adaptive sensitivity comparators uncertainty interval-check
	$(MAKE) costs strata
	$(MAKE) report
