# Step 7 · Planning the size of an independent test cohort

**Synthetic precision experiment · 14 December 2026 · No real participants scored**

[Step 7 conclusions](STATISTICAL_VALIDATION.md) · [Design and seeds](../docs/validation_size_protocol.md) · [Population calculation](../docs/rehearsal_math.md) · [Code](../src/oncopredict/validation_size.py) · [External data gaps](VALIDATION_READINESS.md)

How large would a new test sample need to be to measure a *fixed* model comparison accurately? We looked for the first tested size where at least 95% of evaluations met both error goals and every larger tested size also passed.

- **Matched follow-up** — 960 test participants (mean 290.2 events).
- **Shorter follow-up** — 1,920 test participants (mean 284.1 events).

Treat these as examples for designing a simulation with an eventual partner cohort. The results cannot prescribe a real recruitment target, establish a benefit from fewer reviews or determine the number needed to train a new model.

## What counts as an accurate estimate?

Imagine we know exactly how well two frozen models rank an unlimited stream of comparable test pairs. How often will a finite test sample reproduce both the full model's performance and the difference between the models?

1. Estimate full-review concordance within **0.050** of its population value.
2. Estimate the change from using coverage at 60% review instead of full review within **0.020** of its population value.

For example, if the true change is −0.040, an estimate of −0.039 is very precise. It still indicates a loss. The tolerance here concerns error in the estimate. It says nothing about whether that loss is acceptable. The 95% goal measures how often simulated errors stay within both bounds. It is distinct from confidence interval coverage, statistical power and a clinical decision threshold.

We generated **48 independent training pools of 62**, each with its own fitted models. The coverage strategy reviewed 38 records per start. Full review used all 62. We averaged the five separately scored coverage starts and compared with the same full model. Training used simulated correlated features and heavy censoring. For each frozen set we drew 32 fresh test cohorts, giving 1,536 evaluations per row. Each test cohort supplies nested prefixes across sizes. Both observation settings share the same event clocks, profiles and underlying censor clocks. Rows therefore share information.

## Precision at each test size

The event range spans the 5th through 95th percentiles of recorded events. The two error columns are the 95th percentiles of absolute errors among scorable evaluations. The joint pass rate includes all attempts. The final column shows the 5th through 95th percentiles of the pass rates across training pools. Those rates also reflect test simulation noise.

### Matched follow-up

The independent censoring rate was 2.5081. On the largest test cohorts, 30.3% of participants had a recorded event on average.

| Test N | Mean events | Event range | Full C error | Difference error | Joint pass rate | MC SE in percentage points | By training pool |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 60 | 18.2 | 12–24 | 0.1482 | 0.0315 | 44.34% | 1.96 | 17.8%–64.5% |
| 120 | 36.3 | 28–45 | 0.1000 | 0.0224 | 63.74% | 1.95 | 37.7%–78.1% |
| 240 | 72.7 | 61–84 | 0.0697 | 0.0155 | 82.29% | 1.64 | 65.8%–92.7% |
| 480 | 145.3 | 128–162 | 0.0501 | 0.0101 | 92.58% | 1.41 | 81.2%–100.0% |
| 960 | 290.2 | 268–314 | 0.0337 | 0.0087 | 98.31% | 0.98 | 96.9%–100.0% |
| 1,920 | 580.3 | 549–612 | 0.0236 | 0.0060 | 99.54% | 0.39 | 100.0%–100.0% |
| 3,840 | 1161.6 | 1115–1210 | 0.0173 | 0.0043 | 100.00% | 0.00 | 100.0%–100.0% |

After omitting one training pool at a time, 48 of 48 checks selected 960 participants. Unscorable evaluations across the grid totaled 0.

### Shorter follow-up

The independent censoring rate was 6.7048. On the largest test cohorts, 14.8% of participants had a recorded event on average.

| Test N | Mean events | Event range | Full C error | Difference error | Joint pass rate | MC SE in percentage points | By training pool |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 60 | 8.9 | 5–13 | 0.2235 | 0.0449 | 27.47% | 1.50 | 7.3%–44.7% |
| 120 | 17.8 | 12–24 | 0.1474 | 0.0314 | 43.62% | 1.64 | 26.1%–56.2% |
| 240 | 35.6 | 27–45 | 0.1021 | 0.0202 | 63.54% | 1.66 | 45.9%–78.1% |
| 480 | 71.6 | 59–84 | 0.0708 | 0.0142 | 79.82% | 1.66 | 60.6%–90.6% |
| 960 | 142.3 | 124–162 | 0.0494 | 0.0110 | 93.23% | 1.28 | 87.5%–100.0% |
| 1,920 | 284.1 | 259–310 | 0.0339 | 0.0080 | 98.50% | 0.94 | 96.9%–100.0% |
| 3,840 | 569.6 | 533–606 | 0.0251 | 0.0051 | 99.48% | 0.52 | 100.0%–100.0% |

After omitting one training pool at a time, 48 of 48 checks selected 1,920 participants. Unscorable evaluations across the grid totaled 0.

Each Monte Carlo standard error uses the SD of the training-pool rates divided by the square root of the number of pools. Counting the repeated test cohorts as fully independent would miss their shared fitted models. Zero observed variation at a boundary cannot guarantee certainty. A small gap around 95% may be simulation noise. The grid doubles in size, so a passing size is a planning scenario, never an exact minimum.

## How strongly does the answer depend on the error goal?

Hold the full-model error goal at 0.050. Reapply the sustained 95% criterion to all three difference tolerances.

| Maximum absolute difference error | Matched follow-up | Shorter follow-up |
|---:|---|---|
| 0.010 | 960 test participants (mean 290.2 events) | 1,920 test participants (mean 284.1 events) |
| 0.020 | 960 test participants (mean 290.2 events) | 1,920 test participants (mean 284.1 events) |
| 0.030 | 960 test participants (mean 290.2 events) | 1,920 test participants (mean 284.1 events) |

## What more test participants cannot fix

For each training pool, numerical integration gives the population ranking under each observation process. The table shows 5th, 50th and 95th percentiles across the same frozen fits. A change in follow-up changes which pairs are observable. Precision alone cannot tell us if a fixed model is useful.

| Follow-up | Full C percentiles | Difference percentiles | Full C ≤ 0.55 | Difference < −0.020 |
|---|---|---|---:|---:|
| Matched follow-up | 0.6220, 0.6546, 0.6791 | -0.0129, -0.0002, +0.0197 | 2/48 | 1/48 |
| Shorter follow-up | 0.6251, 0.6577, 0.6819 | -0.0128, -0.0002, +0.0199 | 2/48 | 1/48 |

The simulation retained failed fits as tied predictions. Of 240 fits per policy across the five starts, 0 coverage fits and 0 full fits failed. Full fits repeat the same model within each source. These cutoffs are illustrative comparisons from [Step 4](BUDGET.md).

The calculation conditions on each fitted set and its own population value. It describes repeated measurement of a fixed model. A different training cohort changes that value. Increasing the test size reduces sampling error around the frozen result without removing uncertainty about what retraining would produce.

The generator assumes exponential event times, independent censoring and two continuously measured features. No outcome enrichment, assay shift, tied dates or competing mortality were simulated here. Confirm the observation process, expected event rate, eligibility and performance goals before redoing a design for actual data. Neither event counts nor sample sizes transfer mechanically.

## Repeat or check

From a prepared environment run `make validation-size` to regenerate the simulation and `make validation-size-verify` to check every source freeze, the population calculations, the complete grid and selected direct pair counts. The private numerical record is in `runs/validation_size/ledger.json`. No biological inputs are required.
