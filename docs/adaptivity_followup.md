# Step 12 · Additional control for shorter follow-up

**15 December 2026 · Exploratory addition after reviewing the eight-condition results**  
[Original protocol](adaptivity_protocol.md) · [Code](../src/oncopredict/adaptivity_followup.py)

The adaptive selector lost ground in all four conditions with selectively shortened follow-up. The switch also shortens follow-up in general. This supplementary experiment asks whether the relative loss persists when we compare two ways to shorten follow-up with the **same population distribution of censoring times**. It leaves the original 11 comparisons unchanged. We chose this question after inspecting their results and specified the design below before scoring the supplementary draws.

## One comparison on fresh data

Use 800 independent seeds 971701–972500. Fix both added measurement noise and the subgroup switch to off. Retain the same nonlinear model, PCA training, scoring, funding of the first 13 reviews, 38-review cutoff, full reference, fallback rules, sample sizes and pairing as in the original protocol. On each draw change only the training censor time, keeping the original censor clock D, event times, features and order shared.

| Condition | Censoring time | Interpretation |
|---|---|---|
| Base | D | Original independent exponential clock with mean 0.45. |
| Short independent | D / (1 + exp(1.6 Z)) | Z is a fresh independent standard normal per row, using stream 20. |
| Short selective | D / (1 + exp(1.6 a)) | a is the first latent factor that also enters the event rate. |

Z and a have the same distribution and each is independent of D. By symmetry the expected multiplier is one half, so both shorter clocks have population mean 0.225. Their realized sample distributions can differ. The distribution of the **observed** minimum of event and censor times, and the number of observed events, can also differ. Matching the censor-time distribution leaves these consequences of the dependence intact.

Score all frozen fits against the same complete event times in an independent test pool. Define Δ as the adaptive minus feature-only concordance at 38 reviews. The sole follow-up comparison is Δ(short selective) − Δ(short independent) paired within each draw. Report the mean and ordinary two-sided 95% Monte Carlo Student interval with 799 degrees of freedom. An interval below zero supports a relative loss associated with dependence under this generator. A result spanning zero leaves this comparison unresolved. Summarize mean clock duration, observed event count in the full training pool and the three Δ values as descriptive checks. No clinical, causal or general equivalence claim is intended.

Retain all draws. Verify that the feature-only selector makes the same purchases in all arms. Replay every draw from seeds and check a separate arithmetic recount. Keep the supplementary results apart from the primary family. No additional tuning or control selection follows from this comparison.
