# Statistical methods review for OncoPredict

**14 December 2026 · Automated internal review · Human statistical review pending**

**Decision.** The evidence supports a retrospective methods and feasibility study. The comparison is informative about the cost of reviewing historical records in one selected sample. It leaves substantial uncertainty about whether 60% review preserves useful discrimination, whether choosing records beats random review and whether either result transports to another clinic.

This document reviews the local specifications, implementations, tests and aggregate reports for a future statistician. The automated reviewer contributed to the simulation and synthetic model-freezing code. This is an internal check with that dependency. No independent statistician, clinician or data custodian has endorsed these conclusions. This review involved no external evaluation, new data acquisition or contact.

## Three questions with different evidence

The endpoint is time from the deposited study origin to a recorded oral cancer or last observation. The unit is a participant represented by one baseline biopsy. Individual-cell fate and same-site transformation cannot be established from these records.

| Question | Estimate and exploratory 95% percentile interval | Interpretation |
|---|---|---|
| Does coverage outperform random review across the original 40%, 60% and 80% budgets? | **+0.0193** [−0.0237, +0.0500] | Original local contrast with weights ¼, ½, ¼. A disadvantage remains plausible. [Original results](RESULTS.md) |
| How does coverage at 60% compare with full review? | **+0.0024** [−0.0585, +0.0360] | A loss exceeding 0.020 remains plausible. The lower endpoint also fails the 0.010 and 0.030 checks. [Budget study](BUDGET.md) |
| At 60%, does coverage outperform random review? | **+0.0206** [−0.0283, +0.0620] | The observed difference favors coverage. Its uncertainty includes a reversal. [Budget study](BUDGET.md) |

The [original specification](../docs/protocol.md) records a local lock after metadata review. The [60% specification](../docs/budget_protocol.md) followed inspection of the original curves. Reusing the same participants, outcomes and partitions makes these related exploratory estimates. Neither changing the question nor adding many random seeds supplies a replication.

The 60% policy buys 25 of 41 or 26 of 42 records in each training fold. The difference of 16 records follows from the design. It is not an estimate of savings achievable while maintaining a prespecified standard of performance. All expression profiles must be available in advance, and evaluation still needs outcome records for held-out patients. The [cost analysis](costs.md) is a sensitivity analysis. It cannot price prospective follow-up or clinical consequences.

## What the ranking measure estimates

For observed follow-up $Y$, event flag $\delta$ and score $s$, count pairs with $\delta_i=1$ and $Y_i<Y_j$. Award one for $s_i>s_j$ and half for equal scores. Within each partition and initial review order, divide total credit by total comparable pairs summed over the three test folds. Average these ratios across partitions and starts. This weights folds by comparable pairs and compares scores only within a fitted model. It estimates ranking among observable orderings under this observation process.

- Censoring can alter the mix of observable pairs even with an independent censor clock. Outcome-enriched sampling can change their distribution further. In the [controlled simulation](simulation.md), changing only the test population to enrich observed cases shifted coverage concordance by −0.0240 at training size 60, while its difference from random shifted by −0.0011. These are mechanism-specific examples.
- The 278–289 comparable pairs per partition share participants. The ten partitions and five starts also share the same 62 people. Treating pairs, folds, starts or review trajectories as independent replicates would exaggerate precision.
- The original trial profiled all 35 usable cases and selected 51 of 106 usable noncases. The baseline subset has 21 events and 41 censored observations. The full-series sampling fractions alone cannot recover selection into the baseline subset. A population risk, unbiased incidence estimate or calibrated three-year probability would require additional assumptions and data. The [reproduction audit](reproduction.md) also documents disagreement about follow-up summaries and trial entry versus first biopsy.
- A constant model earns 0.5 when pairs exist. Full review itself is uncertain, with C 0.7011 and interval [0.4793, 0.8022]. In 92 of 1,000 resamples the full score was at or below the illustrative 0.55 guard. Keeping weak draws in the signed comparison avoids conditioning the primary contrast on good reference performance.

## Audit of information flow and numerical choices

| Check | Evidence and remaining limitation |
|---|---|
| Time ordering and identity | [Ingestion](../src/oncopredict/cohort.py) requires unique specimen titles and aligned accessions and separates 24 later biopsies. The publication supports one profile per person. A specimen identifier alone cannot verify patient independence, exact chronology or absence of concurrent disease. |
| Predictor construction | Within-specimen ranks and fixed gene lists avoid outcome-guided feature selection. Training-pool standardization uses unreviewed training features under the stated cost model. The deposited arrays underwent joint RMA processing upstream. This limits claims about an independently processed future specimen. The [shared-reference sensitivity](COMPATIBILITY.md) also uses knowledge of target assay availability. |
| Masking | [Replay](../src/oncopredict/benchmark.py) and the [acquisition functions](../src/oncopredict/acquisition.py) use a common nine-record random prefix, a unique-review ledger and paid outcomes for adaptive batches. Held-out outcomes determine evaluation pairs and event-balanced splits. Inspection found no direct path from unpaid or held-out labels into fitting or selection. Stratification uses retrospective outcome knowledge. The unstratified sensitivity gave +0.0244 on the original integrated contrast. |
| Numerical fit | [Ridge Cox](../src/oncopredict/survival.py) uses Efron ties, loss per paid event and fixed penalty 1. A check of 2,100 primary checkpoint predictions against the penalized score equation found 1,465 usable fits and 635 constant fallbacks, mostly at the earliest budgets. The [tests](../tests/test_core.py) include integer multiplicities. Correct optimization alone cannot validate proportional hazards or independent observation. |
| Reference sensitivity | Changing the rank universe retained 74.6% of coverage choices beyond the forced prefix at 60%. No complete coverage set matched across the 150 trajectories. Similar average performance therefore coexists with different decisions about whom to review. |
| Order disagreement | The original heuristic used repeated event rows inside bootstrap committee fits. The [distinct-person sensitivity](BUDGET_COMMITTEE.md) changed 38 of 150 review sets and shifted C by +0.000623. Order minus coverage at 60% was −0.0042 [−0.0174, +0.0096]. The data give no clear reason to prefer the extra complexity. |

The [unrestricted reassignment](RESULTS.md) and [grade-by-arm reassignment](strata.md) moved time and status together. Respectively 5 and 9 of 999 shuffled scores reached the observed full-review C. These are signal diagnostics conditional on exchangeability. Neither addresses the policy comparison, censoring bias, biological specificity or selection among candidate representations. No confirmatory multiplicity-controlled family was tested.

## Which uncertainty has actually been checked?

### Development patients and refitting

The [development bootstrap](../src/oncopredict/budget_resampling.py) redraws participants, keeps all copies of each individual in one fold and reruns selection and fitting. Multiplicities enter scaling, coverage mass, risk sets and pair counts. Each strict pair carries the product of the two multiplicities. Budgets and event support count distinct people. Pairing the methods within each draw preserves the dependence of their scores.

**The effective selection problem changes during resampling.** The 1,000 supported draws averaged 39.46 distinct participants and 13.43 distinct events before folding. A typical training fold therefore offers about 26 distinct people rather than 41–42. The order heuristic reverted to coverage for 50.6% of eligible original selections through 60% and 87.0% in resampling. That can pull order-versus-coverage contrasts toward zero. A total of 250 draws for order places each 2.5% tail near only six observations. Additional draws could reduce numerical noise without resolving this change in the procedure.

The [reduced null check](interval_check.md) included zero in 60 of 60 intervals. Its 95% binomial bounds were 94.04%–100%. It used one partition, one start and 99 bootstrap draws. It leaves open whether the full development procedure has adequate coverage for nonzero contrasts, especially under enrichment or selective follow-up.

### Simulated performance and Monte Carlo error

The [fixed 60% simulation grid](BUDGET_SIMULATION.md) separates estimation error about the simulation mean from variation across individual studies. Under crossing hazards with 42 training records, mean coverage minus full was −0.0066, yet 25% of draws lost more than 0.020. Four of 160 contrasts missed the 0.005 Monte Carlo SE target. The [exploratory extension](BUDGET_PRECISION.md) added 200 draws for all four linked enrichment comparisons at size 42 after inspecting precision. The updated maximum was 0.004997. This addresses simulation precision only.

### Frozen models and new test participants

The [rehearsal](VALIDATION_REHEARSAL.md) uses a different target. It fixes training data, review decisions, coefficients and source scaling, then resamples synthetic test participants. The [evaluator](../src/oncopredict/paired_validation.py) uses identical multiplicities across strategies, averages pair credits across starts and excludes tied times and self-pairs. This estimates uncertainty for fixed predictors evaluated on a new test sample. It cannot account for the choice of development cohort or training policy.

The [post-run population calculation](../docs/rehearsal_math.md) gave a paired difference of −0.0023173 under the matched Gaussian and exponential model. It agreed closely with the independent batch mean. Intervals included this value in 598 of 600 cohorts across three sizes for one training pool. A further exploratory check using 20 new training pools and 100 test cohorts per pool at size 120 gave mean inclusion of 96.45%, ranging from 91% to 100% by pool. The population loss exceeded 0.020 for three training pools. Use the 20 source pools as independent units for this last comparison. A high inclusion rate can reflect wide intervals and supplies no evidence of high discrimination or reliable clinical transport.

## Decisions requested from an independent statistician

1. **Choose the population and estimand.** Should the primary target remain observed comparable-pair ranking under the selected study design? If the target is time-limited discrimination in an incident cohort, define time zero, competing events, observation horizon, censoring assumptions and support requirements before designing a weighted analysis.
2. **Specify what must generalize.** A fixed-score evaluation and a replication of the acquisition procedure answer different questions. For the latter, define independent development pools, a separate evaluation cohort, permitted pre-review information, cost accounting and variance from retraining. Define whether five starts represent expected performance of a randomized policy or whether a particular deployment rule will be tested.
3. **Evaluate interval calibration.** Simulate the complete repeated-split and refitting design at the original pool size under nonzero effects, realistic ties, enrichment and informative censoring. Compare interval inclusion, bias, width and fallback frequencies against large independent simulations of the same finite-pool procedure. Consider an alternative preserving the number of distinct candidates. A test-only bootstrap would answer a narrower question.
4. **Set the decision rule independently.** Justify a tolerable loss, a minimum useful full model, acceptable event support and desired precision from the intended use. Lock one primary method and contrast, specify handling of other comparisons and estimate recruitment needs before collecting new validation results.
5. **Review transport eligibility jointly with a clinical investigator.** The [readiness review](VALIDATION_READINESS.md) found no verified survival test across 13 candidate groups. Require documented baseline linkage, event and last-observation times, disjoint patients and a locked assay transformation. A [status-only AUROC](../docs/status_only_protocol.md) would answer a separate question.

**Current recommendation.** Retain the paired benchmark, report imprecision and negative findings, and keep external survival evaluation open. Human statistical review, independent reproducibility review and clinical assessment remain outstanding.
