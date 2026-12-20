# Step 6 · Independent review packet

**Prepared 14 December 2026 · Local draft · All three human assessments pending**

Start with the [methods report](../reports/METHODS.md) and [offline comparison](../web/index.html#evidence). This packet records the evidence and asks reviewers to decide which claims survive scrutiny. No invitation has been sent. The automated checks below do not fill any human decision field.

## What is ready

- [x] Reconcile trial counts and distinguish an oral cancer anywhere in the participant from transformation of a sampled lesion. [Endpoint audit](../reports/CLINICAL_CLAIMS.md)
- [x] Separate the original equal-budget comparison from the later comparison with full review. [Statistical review](../reports/STATISTICAL_REVIEW.md)
- [x] Recount all 56 mean C values across 1,200 trajectories and 8,400 checkpoints using a separate standard-library implementation. [Recount](../reports/RECOUNT.md)
- [x] Refit the principal analyses in a fresh locked environment using cached inputs on this machine. Eight output files matched exactly. Four summaries matched apart from runtime metadata. [Replay script](../scripts/clean_replay.py)
- [x] Check both references, three illustrative tolerances and four policies in the local preview. Inspect keyboard controls, fallback behaviour and layout from 320 to 1,440 pixels. [Demo instructions](../web/README.md)
- [ ] Obtain independent oral pathology, statistical and computational assessments and record unresolved objections.
- [ ] Document the intended use, permissions, privacy review and any required institutional determination before wider distribution.
- [ ] Establish a suitable independent time-to-event cohort before making a transport claim. [Current eligibility assessment](../reports/VALIDATION_READINESS.md)

## Update · 20 December 2026 (Step 24)

The project is now in a private git repository. Start from the [study summary](../reports/SUMMARY.md), which covers Steps 1–21. Steps 7–24 were added after this packet was first written; the [Step 23 record](../reports/FROZEN.md) covers the frozen model and scoring kit. The [Step 24 record](../reports/REPRODUCIBILITY.md) documents a reproduction from a fresh clone.

- [x] **Fresh clone.** A clone of the repository installs, passes lint and tests and runs the offline audits for Steps 7, 9, 11–15 and 18–21 from committed records alone. The Step 8 audit additionally needs the primary ledger from `make reproduce`.
- [x] **Real-data reproduction.** In the clone, `make reproduce` and the Step 3–4 targets regenerated every real-data result from public downloads. Only recorded run times differed. The gene reference and 60% study were byte-identical.
- [x] **Continuous checks.** Every push runs lint, tests, the [claims check](../scripts/check_claims.py), eleven offline audits and the Step 23 frozen-model reproduction on Linux.
- [x] **Claims.** Headline numbers in the README, summary and status page are checked against their source tables.
- [ ] The three human reviews below remain open. Automated checks cannot replace them.

For section 3, a reviewer can now record the exact commit they reviewed instead of file digests. Start with `git clone`, then run `make setup lint test claims` and the audit targets listed in the Step 24 record.

## 1. Oral pathology review

Read the [endpoint audit](../reports/CLINICAL_CLAIMS.md), [source review](source_review.md) and [trial report](https://pmc.ncbi.nlm.nih.gov/articles/PMC2645856/). Compare the draft wording to the definitions of baseline, invasive disease, treatment and subsequent cancer.

- [ ] Check eligibility and the mixture of 40 hyperplasias and 22 dysplasias. Identify whether any evidence contradicts the baseline or one-person-per-array assumptions.
- [ ] Assess whether trial entry, first biopsy and the first eligible observation can be aligned. Flag early events that might represent occult disease. Record what the public data cannot resolve.
- [ ] Determine whether the claim stays at participant level throughout the report and demo. Require linked site and pathology evidence before discussing progression of the index lesion.
- [ ] Assess the effects of surveillance, excision, prevention treatment, prior cancers, death and loss to follow-up. Identify what would limit comparison with another cohort.
- [ ] Provide corrected wording, cite the supporting evidence and classify remaining uncertainties as limiting interpretation or preventing the analysis.

## 2. Statistical review

Read the [original protocol](protocol.md), [60% specification](budget_protocol.md), [statistical critique](../reports/STATISTICAL_REVIEW.md) and [model card](model_card.md).

- [ ] Define the population and the quantity estimated by comparable-pair ranking. Assess enrichment, censoring, proportional hazards, joint array processing and event-balanced partitioning. Decide whether a different estimand is required for a future population.
- [ ] Reconcile the two main contrasts. Coverage minus random across budgets is +0.0193. Coverage at 60% minus full is +0.0024. Inspect the width of both intervals before recommending any interpretation.
- [ ] Check identical starts, participant-level pairing, retained failures, within-fold pairs and variability across splits. Assess the effect of resampling only 39.46 distinct participants on average and of using 250 committee draws.
- [ ] Review the [simulation extension](../reports/BUDGET_PRECISION.md) and [frozen-model interval experiment](../reports/VALIDATION_REHEARSAL.md). Distinguish precision for fixed scores from variability due to reselection and refitting. Specify any additional simulation needed to assess interval inclusion under a nonzero effect.
- [ ] Decide which conclusions survive multiple exploratory choices. Define the independent justification needed for any loss margin, minimum useful full-model performance and precision target in a future study.

## 3. Independent computational review

Use a new working directory, a trusted source snapshot, Make, uv and Python 3.12. Record the source revision or file digests, operating system, architecture, package lock, commands, logs, disagreements and any changes. Obtain study inputs only through permitted routes. Keep identifiers, individual scores, local paths and source data out of shared logs.

**A. Reproduction from source.** Start without the original virtual environment, run ledgers, demo exports or cached gene reference. The fetch targets below need access to public repositories. Check the [source manifest](../data/sources.tsv), [panel checksum](../src/oncopredict/reproduction.py) and [shared reference specification](../configs/compatibility.json). The Step 1–2 candidate search need not be rerun for this numerical reproduction.

```sh
make setup
make lint test
make reproduce WORKERS=2
make compatibility-fetch
make compatibility WORKERS=2
make budget WORKERS=2
make rehearsal WORKERS=2
make review
make review-verify
```

**B. Verification on the prepared local workspace.** These commands require the prior study artifacts. The standalone recount uses Python's standard library in isolated mode. The optional full replay creates a temporary environment from the local uv cache, reuses the frozen shared reference and refits both principal studies. It deliberately excludes the cohort search, simulation grids and demonstration UI. The verification target checks the saved replay record without rerunning the fits.

```sh
make lint test
make review-verify
make review-replay WORKERS=2
make review-replay-verify
```

A fresh source reproduction and a same-machine replay can disagree across numerical libraries or tied selections. Trace the first divergence in the input hash, feature construction, fold membership, order, coefficient or pair count. Preserve the failed comparison and report its effect before changing any tolerances. Timing and worker count are the only ignored fields in replayed summaries. A rerun of the original source analyses may change these metadata and require a new replay record.

**C. Independent checks.**

- [ ] Construct the strict ordering and censoring example in the [methods report](../reports/METHODS.md) without the project metric functions. Verify the tie, equal-time and early-censoring cases separately.
- [ ] Check 86 arrays with 35 events before filtering and 62 with 21 after. Audit the mapping to participant records, training-only scaling and absence of look-ahead. Review original joint normalization as a limitation.
- [ ] Rebuild at least one three-fold result independently, pool pair counts before averaging and explain why the 150 trajectories cannot be treated as 150 independent patients. Compare to the [standalone recount](../scripts/recount_study.py).
- [ ] Verify the paired differences and intervals from unrounded results. Check that replacing the 19,036-gene reference with the 11,879-gene list never introduces Taiwan outcomes.
- [ ] Inspect the [demo export](../src/oncopredict/review.py) for identifiers, free text, prediction arrays or clinical functionality. Run `make review-browser` with Node 20+ and Chromium if available. Check the same values using keyboard navigation.
- [ ] Supply an independent result record, including failed commands and the scope of the reproduction. Report any shared code or assumptions that limit independence.

## 4. Decision record

A reviewer should record the evidence examined, any conflict of interest, requested changes and a dated disposition. Suggested dispositions are **accept for the stated research scope**, **revise**, **cannot assess** and **reject**. An unresolved question should stay open even if another reviewer accepts their section.

| Review | Name and role | Date and source snapshot | Disposition | Evidence, requested changes and follow-up |
|---|---|---|---|---|
| Oral pathology | — | — | Pending | — |
| Statistics | — | — | Pending | — |
| Independent computational reproduction | — | — | Pending | — |

## 5. Scope and release checks

Use [TRIPOD+AI](https://doi.org/10.1136/bmj-2023-078378) as a reporting aid. This abbreviated mapping does not certify compliance.

| Topic | Available record | Still needed |
|---|---|---|
| Data sources, study population and outcome | [Cohort flow](../reports/reproduction.md) and [source limitations](source_review.md) | Crosswalk, clock and event adjudication |
| Predictors, fitting, evaluation and uncertainty | [Protocol](protocol.md), [model card](model_card.md), [results](../reports/RESULTS.md) and [secondary comparison](../reports/BUDGET.md) | Independent statistical assessment and credible external observations |
| Reproducibility and deviations | [Run history](status.md), [tests](../tests/) and scripts above | Independent reproduction with differences recorded |
| Intended use, transparency and oversight | Local educational demonstration with aggregate data only. AI tools helped develop code, draft documentation and check results. | Human accountability for claims, contribution disclosures, applicable ethics, data rights and any future release |

Before any wider distribution, check [GEO guidance](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html), [MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) and [Waterloo research ethics guidance](https://uwaterloo.ca/research-ethics/research-human-participants/does-my-data-collection-activity-require-ethics-review) for the proposed purpose. Record attribution and redistribution conditions. Keep `data/raw/`, `runs/`, caches and individual outputs private. Do not include participant-level records in the demo, screenshots, repository or correspondence.

**Current disposition** remains local review only. Human assessments and a data-use determination are outstanding. Completing this checklist alone cannot establish generalization, clinical utility, a safe reduction in follow-up or permission to publish.
