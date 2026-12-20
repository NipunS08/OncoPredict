# Step 7 · Development interval and training-size study

**14 December 2026 · Local exploration defined after runtime and synthetic parity checks, before the main draws.** This document covers retraining. The [fixed-model test-size experiment](validation_size_protocol.md) has a separate design. Neither uses patients. See the [methods review](statistical_sources.md) and [settings](../configs/intervals.json). No public preregistration, outside contact or real external scoring.

## Targets

The independent experimental unit is a generated **development cohort**. At $n=62$ target the mean of the following repeated cross-validation statistics over fresh scorable cohorts from each mechanism, conditional on the original partition and start seeds. A training fold contains 41 or 42 people. We are evaluating the procedure at that training size.

1. **G** measures the gain from coverage over equally budgeted random review. Its weights across 40%, 60%, 80% are ¼, ½, ¼ as in the [original analysis](protocol.md).
2. **D** measures coverage at 60% minus full review as in the [budget study](budget_protocol.md). Negative means worse ranking.

Use 4,096 independent reference cohorts per mechanism, separate from the cohorts for interval assessment. For the null the exact expected contrasts are zero by feature independence and exchangeability within held-out pairs. Show empirical null references as a check. For signal settings estimate the target from the reference mean, with Monte Carlo SE equal to sample SD divided by the square root of the supported count. Check inclusion again at reference mean ±1.96 Monte Carlo SE. This sensitivity does not integrate over all uncertainty in the reference. The known hazard effects alone do not give the expected contrasts.

## Data-generating mechanisms

Use [simulation.clocks and sample](../src/oncopredict/simulation.py). Features are $X_1=Z_1$ and $X_2=0.7Z_1+\sqrt{0.51}Z_2$ for independent standard normal $Z$. Given features, the event clock is unit exponential divided by $\exp(0.9X_1-0.4X_2)$ except as specified below. Divide the unit exponential censor clock by a fixed rate. Calibrate each rate as the target quantile of the ratio of unscaled censor to event time on 200,000 separate simulated people. Use the earlier time and event flag. No biological parameters were inferred from a new cohort.

| Setting | Observation process |
|---|---|
| Null | Set log event rate to zero. Use independent censoring targeting 41/62 censored. |
| Independent | Use the linear log hazard and 70% independent censoring. |
| Selective | Add $0.6U$ to log event rate for an independent unobserved standard normal $U$. Multiply the censor clock by $\exp(-0.6U-0.8X_1)$ before calibration to 70% censoring. |
| Enriched | Start with 80% independent censoring. After determining events, retain all events and independently retain each censored record with probability 51/106. Round observed times **up** to units of 0.01 after determining status. This tests outcome selection together with ties. It cannot isolate those effects or reconstruct the original trial. |

Use independent NumPy streams from [master seed, stream, setting index, sample size, replicate]. Stream 0 is calibration, 1 is the reference, 2 supplies interval experiments, 3 larger cohorts, 4 the inner bootstrap for each interval. Keep the same policy permutations for each mechanism. Give each outer cohort an independent stream of bootstrap draws.

## Repeated selection and interval assessment

- Keep the [benchmark](../src/oncopredict/benchmark.py) ten stratified three-fold partitions, five starts, 20% common prefix, ceil-rounded budgets, frequency-weighted training standardization, median-distance kernel, Efron ridge Cox fits and strict held-out pairs. Combine pair counts across folds before averaging, with tied predictions worth half and equal observed times excluded. The original and full models differ only in training records. No additional model selection.
- For **Step 7 development simulations only**, resolve gains within $10^{-12}$ of the maximum by earliest position in the permutation. A parity check found two algebraically equivalent coverage gains differing by less than $10^{-18}$ due to floating-point summation. Test a zero-tolerance native sensitivity on every original interval cohort and compare against the original Python routine on the first five per setting. The original studies and the fixed-score planning study keep their existing rule. This exercise does not certify bitwise identity of policies across implementations.
- Count a constant score as a fit fallback when there are fewer than three distinct reviewed events or no usable training pair. Abort for numerical nonconvergence or nonfinite results. Mark a cohort unsupported if either status has fewer than three distinct people or an entire partition has no comparable pair. Retain and report unsupported counts. No replacement of unsupported outer cohorts.
- For each of **160 new cohorts per setting**, attempt 1,000 ordinary participant bootstrap draws. Collapse duplicates, keep them within a fold, charge once per distinct person, weight by multiplicity and rerun splits, scaling, selection, fitting and scoring. Exclude unsupported inner draws and report them. Require at least 950 supported draws to evaluate an interval and 190 for the first-199 sensitivity. The study uses a fixed number of attempts. The original primary implementation instead replenished unsupported draws.
- Score the 2.5th and 97.5th percentiles of the paired contrasts. Report target inclusion, two tail counts, exact binomial 95% limits conditional on a fixed reference, interval width, mean bootstrap SD, empirical SD across fresh cohorts, centering shift, distinct participants, events and main-budget fit fallbacks. Compare the first 199 attempts to the full run. Also report the reflected basic interval $[2\hat\theta-q_{.975},2\hat\theta-q_{.025}]$ as a sensitivity only. Do not choose a replacement based on these results.
- At 95% inclusion the projected Monte Carlo SE is about 1.7 percentage points per setting. Use the range of observed inclusion and uncertainty as descriptive evidence. Do not pool settings, equate high inclusion with reliability, count folds as independent, or infer clinical noninferiority from an interval. No claims of correct calibration outside the tested mechanisms.

## Training size and reproducibility

Use the 4,096 reference cohorts at 62 and 400 independent cohorts each at 124 and 248. Report mean events, mean full and partial concordance, mean and SD of both contrasts, mean SE and frequency of observed D below −0.020. Show the number per training fold. Larger sizes test how the pipeline changes with available training data. These are separate cohorts, not additional trials of bootstrap coverage. The smaller Monte Carlo sample at larger sizes limits comparisons.

Save the synthetic point results, paired inner draws, attempt indices, code and design digests locally. Verify the native routine against a Python implementation on data with ties and multiplicities, spot-replay every setting, regenerate the summaries from the complete ledgers and retain the source-study checks. No external services or personal data are required.

## Numerical amendment during the first run

The first run stopped at zero-based null cohort 91, bootstrap draw 413. Undamped Newton steps failed to converge within 20 iterations. The original benchmark has a secondary BFGS optimizer. The compiled simulation lacked this retry. After inspecting partial results, we restored the original optimizer by repeating the entire affected draw in Python with the same start orders and Step 7 tie rule. Unresolved numerical failures still stop the run. The recovered draw contained 38 distinct people with 11 events. The entire study was restarted from the same seeds, without dropping the problematic draw or changing any planned scenario, interval, sample size or contrast. Compare the 304 previously checkpointed blocks with their replacements.
