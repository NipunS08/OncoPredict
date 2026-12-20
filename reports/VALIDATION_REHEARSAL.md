# Step 5 preparation · Can we evaluate a frozen model on new people?

**Synthetic rehearsal only. The real external test remains blocked.** No biological record was read, trained on or scored in this rehearsal. The [readiness review](VALIDATION_READINESS.md) covers the 13 external groups currently listed. None has a verified link between eligible tissue and dated patient-level outcomes.

We froze the models before generating independent test cohorts. With the first training pool the nominal 95% intervals contained the population difference in **598 of 600 trials**. When we repeated the calculation with 20 new training pools and 120 test observations per cohort, the inclusion rate averaged **96.45%**. These rates tell us how often intervals covered a known quantity. They do not measure prediction accuracy.

[Design](../docs/rehearsal_protocol.md) · [Population calculation](../docs/rehearsal_math.md) · [Development study](BUDGET.md) · [Real-data requirements](FOLLOWUP_AUDIT.md)

## What was tested

Each synthetic training pool has 62 people with two generated predictors. One pool has a signal and approximately 70% censoring. The other has no signal. For each of five random starts, the four strategies shared 13 initial reviews. We froze each strategy at 25, 38 and 50 reviews and retained a common full model for 62 reviews. This gives 12 partial-review models per start and one shared full model per training pool.

The evaluation program loads frozen coefficients, checks their hashes and applies only the training-pool scaling. Test outcomes enter the evaluator after ranking. All strategies share the same test patients. We average each start's strict concordance, giving half credit to tied scores. No comparison uses a pair with tied follow-up or a shorter observation ending in censoring.

## Four independent test illustrations

Each test cohort has 120 new synthetic people. The first three rows share a single trained bundle. The fourth is a negative control with its own training pool. In each row the intervals reflect paired resampling of test people, conditional on fixed training data and fixed review choices.

| Test conditions | Events | Comparable pairs | C full | Coverage C60 | Coverage − full [95% interval] | Coverage − random at 60% [95% interval] | Usable draws |
|---|---:|---:|---:|---:|---|---|---:|
| Matched heavy censoring | 31 | 1,882 | 0.6621 | 0.6593 | −0.0028 [−0.0105, +0.0050] | +0.0286 [+0.0022, +0.0540] | 2,000/2,000 |
| Selective censoring | 54 | 3,433 | 0.6452 | 0.6401 | −0.0051 [−0.0133, +0.0033] | +0.0260 [−0.0008, +0.0518] | 2,000/2,000 |
| Crossing hazards | 55 | 3,320 | 0.6542 | 0.6543 | +0.0001 [−0.0064, +0.0068] | +0.0344 [+0.0081, +0.0610] | 2,000/2,000 |
| No signal | 59 | 3,368 | 0.4967 | 0.5041 | +0.0074 [−0.0385, +0.0520] | +0.0075 [−0.0376, +0.0501] | 2,000/2,000 |

The no-signal full model ranks near chance, below the provisional 0.55 usefulness guard. Matching that reference would have little meaning. Selective censoring and crossing hazards change several aspects of the generator. These examples cannot isolate a causal effect.

**Why the intervals answer different questions.** Step 4 resampled development participants, selected records again and refitted models. Here the fitted models and review orders stay fixed while the synthetic test participants change. Sample sizes and the process generating the observations also differ. We cannot attribute differences in interval width to any one of these factors. A narrow interval for a fixed model can coexist with substantial uncertainty about retraining. See the [real development results](BUDGET.md).

## How often did a 95% interval contain the reference?

The prespecified estimate for coverage at 60% minus full review averaged -0.0023195 across 200 independent batches of 2,000 synthetic people (Monte Carlo SE 0.0000239). A post-run [numerical integration](../docs/rehearsal_math.md) gave C values 0.6753484 and 0.6776658, a difference of **-0.0023173**. The two approaches differ by 0.0000021.

For each size we generated 200 new test cohorts under matched heavy censoring, keeping the same trained models. We computed 500 paired bootstrap draws per cohort. The inclusion count uses the numerical integration value. Brackets here are exact 95% binomial intervals for the inclusion frequency across independently generated test cohorts.

| Test size | Mean events | Mean difference | Empirical SD | Median interval width | Intervals containing population value | MCSE of inclusion | Unsupported bootstrap draws |
|---|---:|---:|---:|---:|---|---:|---:|
| 60 | 18.3 | -0.00246 | 0.00535 | 0.03345 | 199/200 [97.2%, 100.0%] | 0.50% | 0 |
| 120 | 36.3 | -0.00211 | 0.00295 | 0.01689 | 199/200 [97.2%, 100.0%] | 0.50% | 0 |
| 240 | 73.7 | -0.00228 | 0.00135 | 0.00888 | 200/200 [98.2%, 100.0%] | 0.00% | 0 |

Increasing test size narrowed intervals in this experiment. The empirical SD measures variability across the 200 test cohorts. The width describes uncertainty estimated within a cohort. The plug-in Monte Carlo standard error of the inclusion frequency is zero for 200/200, while the binomial interval still permits coverage below 100%.

Using the original batch estimate or moving it by 1.96 of its Monte Carlo standard errors in either direction gave the following inclusion frequencies, with the numerical calculation shown for comparison.

| Test size | Lower reference | Batch reference | Upper reference | Numerical integration |
|---|---:|---:|---:|---:|
| 60 | 99.5% | 99.5% | 99.5% | 99.5% |
| 120 | 99.5% | 99.5% | 99.5% | 99.5% |
| 240 | 100.0% | 100.0% | 100.0% | 100.0% |

## What changed when we retrained the models?

After seeing the high inclusion rate, we added a [fixed sensitivity check](../src/oncopredict/rehearsal_repeat.py) under the same heavy-censoring generator. We trained on 20 new synthetic pools of 62 and froze each set of models. For each pool we generated 100 independent test cohorts of 120 people each. We used 500 paired resamples per cohort and recomputed the population difference for each training pool by numerical integration. These additional runs were exploratory.

- Inclusion ranged from 91% to 100% across the training pools. The mean was 96.45% with Monte Carlo SE 0.53%, using the 20 independent training pools as the units. In the initial rehearsal at the same test size it was 199/200.
- The underlying difference in concordance for coverage at 60% minus full review ranged from −0.0551 to +0.0163. In 3 of 20 training pools the population loss exceeded 0.020. No pools were discarded, including 1 with full performance at or below 0.55.
- The new training pools had 11 to 24 observed events. Full model failures numbered 0. Coverage at 60% had 0 failed fits across the five starts per pool. The additional tests had 0 unscorable bootstrap draws.

The unusually high inclusion rate for the first fit did not generalize uniformly across training samples. The results describe one synthetic mechanism. They cannot specify a required clinical sample size or guarantee interval behaviour under informative censoring.

## All frozen strategies

The table gives mean concordance across the five starts. The full model is identical across starts. Each synthetic cohort has its own event count and set of comparable pairs.

| Method | Reviews | Matched | Selective | Crossing | Null | Failed fits, heavy / null |
|---|---:|---:|---:|---:|---:|---:|
| Random 40% | 25 | 0.6345 | 0.6197 | 0.6287 | 0.5004 | 0/5 · 0/5 |
| Random 60% | 38 | 0.6307 | 0.6141 | 0.6199 | 0.4966 | 0/5 · 0/5 |
| Random 80% | 50 | 0.6611 | 0.6420 | 0.6571 | 0.4989 | 0/5 · 0/5 |
| Coverage 40% | 25 | 0.6278 | 0.6232 | 0.6313 | 0.5109 | 0/5 · 0/5 |
| Coverage 60% | 38 | 0.6593 | 0.6401 | 0.6543 | 0.5041 | 0/5 · 0/5 |
| Coverage 80% | 50 | 0.6610 | 0.6407 | 0.6536 | 0.4988 | 0/5 · 0/5 |
| Farthest-first 40% | 25 | 0.6453 | 0.6355 | 0.6463 | 0.5055 | 0/5 · 0/5 |
| Farthest-first 60% | 38 | 0.6458 | 0.6239 | 0.6339 | 0.5013 | 0/5 · 0/5 |
| Farthest-first 80% | 50 | 0.6524 | 0.6335 | 0.6469 | 0.5002 | 0/5 · 0/5 |
| Order + coverage 40% | 25 | 0.6099 | 0.6015 | 0.6077 | 0.5069 | 0/5 · 0/5 |
| Order + coverage 60% | 38 | 0.6448 | 0.6263 | 0.6383 | 0.5056 | 0/5 · 0/5 |
| Order + coverage 80% | 50 | 0.6494 | 0.6320 | 0.6446 | 0.4933 | 0/5 · 0/5 |
| Full | 62 | 0.6621 | 0.6452 | 0.6542 | 0.4967 | 0/5 · 0/5 |

## Reproduction and next decision

Run `make rehearsal` to repeat the synthetic freeze, separate evaluation, interval checks and report. Use `make rehearsal-verify` to verify the saved run offline. The [source fitter](../src/oncopredict/frozen_review.py), [paired evaluator](../src/oncopredict/paired_validation.py) and [runner](../src/oncopredict/rehearsal.py) are separate. The machine-readable `runs/rehearsal/summary.json` includes paired intervals for every partial budget. Raw scores and generated patient records are discarded.

Step 5 remains open for an independent biological cohort. A documented index specimen, comparable measurements, verified times and patient grouping are still missing. The [status-only design](../docs/status_only_protocol.md) addresses a different question. No external predictions, outreach, changes to permissions or clinical claims follow from this rehearsal.
