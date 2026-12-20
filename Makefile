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
.PHONY: step7 step7-engine step7-development step7-report step7-verify step7-audit validation-size validation-size-verify
.PHONY: step8 step8-simulation step8-source step8-report step8-verify step8-audit
.PHONY: synthetic synthetic-verify
.PHONY: transfer transfer-train transfer-report transfer-verify transfer-audit
.PHONY: step9 step9-train step9-report step9-verify step9-audit
.PHONY: step11 step11-train step11-report step11-verify step11-audit
.PHONY: step12 step12-train step12-control step12-report step12-verify step12-audit
.PHONY: step13 step13-train step13-report step13-verify step13-audit
.PHONY: step14 step14-oracle step14-pilot step14-report step14-verify step14-audit
.PHONY: step15 step15-train step15-report step15-verify step15-audit
.PHONY: step16 step16-fetch step16-verify lab lab-verify lab-browser
.PHONY: step17 step17-verify lab-portable lab-portable-verify lab-portable-browser
.PHONY: step18 step18-train step18-report step18-audit step18-verify
.PHONY: step19 step19-development step19-evaluation step19-report step19-audit step19-verify
.PHONY: step20-screen step20-screen-fetch step20-screen-verify
.PHONY: step20-env step20-fetch step20-check step20 step20-report step20-audit step20-verify
.PHONY: step21 step21-report step21-audit step21-verify
.PHONY: step23 step23-verify claims release-check
STEP20_PYTHON := PYTHONPATH=.cache/step20-libs:src $(PYTHON)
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
	@echo "make step7           run both synthetic statistical studies and verify results"
	@echo "make step7-development  compile and run the paired interval and training-size study"
	@echo "make validation-size    simulate independent test sizes for frozen models"
	@echo "make step7-verify    verify both Step 7 ledgers and reports with refit checks"
	@echo "make step7-audit     independently recount Step 7 numeric records without refitting"
	@echo "make step8            compare the candidate, then run the descriptive source check"
	@echo "make step8-simulation  run the fixed simulation grid without biological data"
	@echo "make step8-audit       independently recount saved simulation and source scores"
	@echo "make step8-verify      check the ledgers, mathematical approximation and refits"
	@echo "make synthetic         generate a stand-alone fictional dataset for small-sample learning"
	@echo "make synthetic-verify  replay and compare all synthetic files and their ZIP archive"
	@echo "make transfer          train and compare neural networks with and without pretraining"
	@echo "make transfer-verify   reload saved weights and independently check the synthetic study"
	@echo "make step9             run masked pretraining and all seven label budgets (Steps 9 and 10)"
	@echo "make step9-verify      check trained models and independently recount the learning curves"
	@echo "make step11            run and verify the synthetic active-learning experiment"
	@echo "make step11-verify     rescore saved models, replay selected draws and audit results"
	@echo "make step12            stress-test frozen selectors across eight matched conditions"
	@echo "make step12-verify     rescore, replay and audit the synthetic stress experiment"
	@echo "make step13            isolate the four adaptive selection components and verify results"
	@echo "make step13-verify     check frozen fits, forecasts, attributions and report"
	@echo "make step14            run the simulator diagnostic, then the adaptive blend pilot"
	@echo "make step14-verify     rescore the two stages and check the blend histories"
	@echo "make step15            validate the frozen blend at seven review budgets"
	@echo "make step15-verify     rescore the frozen validation study and recount decisions"
	@echo "make step16            audit the 29 public metadata and supplementary files offline"
	@echo "make step16-fetch      retrieve and check missing public Step 16 inputs"
	@echo "make step16-verify     verify review decisions, typed table linkage and permission checks"
	@echo "make step17            decompose simulated gains and losses at 25, 38 and 50 reviews"
	@echo "make step17-verify     compare all 39 summaries with the original study"
	@echo "make step18            compare five survival models on matched simulated follow-up"
	@echo "make step18-verify     replay all archived scores and independently recount the results"
	@echo "make step18-audit      check the two exported ranking tables using only Python"
	@echo "make step19            select, freeze and test neural survival models on synthetic data"
	@echo "make step19-verify     rescore both stages and verify the frozen choice and reports"
	@echo "make step19-audit      recount model selection and 13 paired comparisons from CSVs"
	@echo "make step20-screen-verify   check public RAVmodel project IDs from cached metadata"
	@echo "make step20-screen-fetch    fetch missing study metadata and verify the screen"
	@echo "make step20-env step20-fetch   install optional R data reader and fetch pinned inputs"
	@echo "make step20-check      verify checkpoint, package examples and platform coverage"
	@echo "make step20            run the transfer study on fictional profiles and check tables"
	@echo "make step20-audit      recount transfer results from aggregate exports offline"
	@echo "make step20-verify     regenerate and compare both simulation studies and figures"
	@echo "make step21            run the centered-expression and shift study on fictional profiles"
	@echo "make step21-audit      recount Step 21 curves, shifts and 8 contrasts from CSVs"
	@echo "make step21-verify     replay the Step 21 simulation, summaries and figure byte for byte"
	@echo "make step23            freeze the full-review model and simulate external test precision"
	@echo "make step23-verify     reproduce the frozen model and precision table byte for byte"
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

step7-engine:
	$(PYTHON) -m oncopredict.step7_engine
	$(PYTHON) -m pytest -q tests/test_step7_parity.py

step7-development: step7-engine
	$(PYTHON) -m oncopredict.step7 --workers $(WORKERS)
	$(MAKE) step7-report

step7-report:
	$(PYTHON) -m oncopredict.step7_report

validation-size:
	$(PYTHON) -m oncopredict.validation_size

validation-size-verify:
	$(PYTHON) -m oncopredict.validation_size --verify

step7-audit:
	$(PYTHON) -I scripts/audit_step7.py

step7-verify:
	$(PYTHON) -m oncopredict.step7_report --verify
	$(MAKE) validation-size-verify
	$(MAKE) step7-audit

step7:
	$(MAKE) step7-development
	$(MAKE) validation-size
	$(MAKE) step7-verify

step8-simulation:
	$(PYTHON) -m oncopredict.step8 --workers $(WORKERS)

step8-source:
	$(PYTHON) -m oncopredict.step8_source --workers $(WORKERS)

step8-report:
	$(PYTHON) -m oncopredict.step8_report

step8-audit:
	$(PYTHON) scripts/audit_step8.py

step8-verify:
	$(PYTHON) -m oncopredict.step8_report --verify
	$(MAKE) step8-audit

step8:
	$(MAKE) step8-simulation
	$(MAKE) step8-source
	$(MAKE) step8-report
	$(MAKE) step8-verify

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

step9-train:
	$(PYTHON) -m oncopredict.step9 --workers $(WORKERS)

step9-report:
	$(PYTHON) -m oncopredict.step9_report

step9-audit:
	$(PYTHON) scripts/audit_step9.py

step9-verify:
	$(PYTHON) -m oncopredict.step9_report --verify
	$(MAKE) step9-audit

step9:
	$(MAKE) step9-train
	$(MAKE) step9-report
	$(MAKE) step9-verify

step11-train:
	$(PYTHON) -m oncopredict.step11 --workers $(WORKERS)

step11-report:
	$(PYTHON) -m oncopredict.step11_report

step11-audit:
	$(PYTHON) scripts/audit_step11.py

step11-verify:
	$(PYTHON) -m oncopredict.step11_report --verify
	$(MAKE) step11-audit

step11:
	$(MAKE) step11-train
	$(MAKE) step11-report
	$(MAKE) step11-verify

step12-train:
	$(PYTHON) -m oncopredict.step12 --workers $(WORKERS)

step12-control:
	$(PYTHON) -m oncopredict.step12_followup --workers $(WORKERS)

step12-report:
	$(PYTHON) -m oncopredict.step12_report

step12-audit:
	$(PYTHON) scripts/audit_step12.py

step12-verify:
	$(PYTHON) -m oncopredict.step12_followup --verify --workers $(WORKERS)
	$(PYTHON) -m oncopredict.step12_report --verify --workers $(WORKERS)
	$(MAKE) step12-audit

step12:
	$(MAKE) step12-train
	$(MAKE) step12-control
	$(MAKE) step12-report
	$(MAKE) step12-verify

step13-train:
	$(PYTHON) -m oncopredict.step13 --workers $(WORKERS)

step13-report:
	$(PYTHON) -m oncopredict.step13_report

step13-audit:
	$(PYTHON) scripts/audit_step13.py

step13-verify:
	$(PYTHON) -m oncopredict.step13_report --verify --workers $(WORKERS)
	$(MAKE) step13-audit

step13:
	$(MAKE) step13-train
	$(MAKE) step13-report
	$(MAKE) step13-verify

step14-oracle:
	$(PYTHON) -m oncopredict.step14 oracle --workers $(WORKERS)

step14-pilot:
	$(PYTHON) -m oncopredict.step14 pilot --workers $(WORKERS)

step14-report:
	$(PYTHON) -m oncopredict.step14_report

step14-audit:
	$(PYTHON) scripts/audit_step14.py

step14-verify:
	$(PYTHON) -m oncopredict.step14_report --verify --workers $(WORKERS)
	$(MAKE) step14-audit

step14:
	$(MAKE) step14-oracle
	$(MAKE) step14-pilot
	$(MAKE) step14-report
	$(MAKE) step14-verify

step15-train:
	$(PYTHON) -m oncopredict.step15 --workers $(WORKERS)

step15-report:
	$(PYTHON) -m oncopredict.step15_report

step15-audit:
	$(PYTHON) scripts/audit_step15.py

step15-verify:
	$(PYTHON) -m oncopredict.step15_report --verify --workers $(WORKERS)
	$(MAKE) step15-audit

step15:
	$(MAKE) step15-train
	$(MAKE) step15-report
	$(MAKE) step15-verify

step16:
	$(PYTHON) -m oncopredict.step16

step16-fetch:
	$(PYTHON) -m oncopredict.step16 --fetch --verify

step16-verify:
	$(PYTHON) -m oncopredict.step16 --verify
	$(MAKE) readiness

step17:
	$(PYTHON) -m oncopredict.step17_report

step17-verify:
	$(PYTHON) -m oncopredict.step17_report --verify

step18-train:
	$(PYTHON) -m oncopredict.step18 --workers $(WORKERS)

step18-report:
	$(PYTHON) -m oncopredict.step18_report

step18-audit:
	$(PYTHON) scripts/audit_step18.py

step18-verify:
	$(PYTHON) -m oncopredict.step18_report --verify --workers $(WORKERS)
	$(MAKE) step18-audit

step18:
	$(MAKE) step18-train
	$(MAKE) step18-report
	$(MAKE) step18-verify

step19-development:
	$(PYTHON) -m oncopredict.step19 development --workers $(WORKERS)

step19-evaluation:
	$(PYTHON) -m oncopredict.step19 evaluation --workers $(WORKERS)

step19-report:
	$(PYTHON) -m oncopredict.step19_report

step19-audit:
	$(PYTHON) scripts/audit_step19.py

step19-verify:
	$(PYTHON) -m oncopredict.step19_report --verify --workers $(WORKERS)
	$(MAKE) step19-audit

step19:
	$(MAKE) step19-development
	$(MAKE) step19-evaluation
	$(MAKE) step19-report
	$(MAKE) step19-verify

step20-screen:
	$(PYTHON) -m oncopredict.step20_metadata

step20-screen-fetch:
	$(PYTHON) -m oncopredict.step20_metadata --fetch --verify

step20-screen-verify:
	$(PYTHON) -m oncopredict.step20_metadata --verify

step20-env:
	uv pip install --python $(PYTHON) --target .cache/step20-libs --no-deps rdata==1.0.0 xarray==2025.12.0

step20-fetch:
	$(PYTHON) -m oncopredict.step20_sources --fetch

step20-check:
	$(STEP20_PYTHON) -m oncopredict.step20_model

step20:
	$(STEP20_PYTHON) -m oncopredict.step20 --workers $(WORKERS)
	$(STEP20_PYTHON) -m oncopredict.step20_offset
	$(MAKE) step20-report
	$(MAKE) step20-audit

step20-report:
	$(PYTHON) -m oncopredict.step20_report

step20-audit:
	$(PYTHON) scripts/audit_step20.py

step20-verify:
	$(STEP20_PYTHON) -m oncopredict.step20 --workers $(WORKERS) --verify
	$(STEP20_PYTHON) -m oncopredict.step20_offset --verify
	$(PYTHON) -m oncopredict.step20_report --verify
	$(MAKE) step20-audit

step21:
	$(STEP20_PYTHON) -m oncopredict.step21 --workers $(WORKERS)
	$(MAKE) step21-report
	$(MAKE) step21-audit

step21-report:
	$(PYTHON) -m oncopredict.step21_report

step21-audit:
	$(PYTHON) scripts/audit_step21.py

step21-verify:
	$(STEP20_PYTHON) -m oncopredict.step21 --workers $(WORKERS) --verify
	$(PYTHON) -m oncopredict.step21_report --verify
	$(MAKE) step21-audit

step23:
	$(PYTHON) -m oncopredict.step23
	$(PYTHON) -m oncopredict.step23_precision

step23-verify:
	$(PYTHON) -m oncopredict.step23 --verify
	$(PYTHON) -m oncopredict.step23_precision --verify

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
