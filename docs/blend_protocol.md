# Step 15 · Validation of the frozen blend on fresh synthetic draws

**15 December 2026 · Local specification written before generating the validation results**  
[Configuration](../configs/blend.json) · [Development pilot](../reports/FORECAST.md) · [Blend definition](forecast_math.md)

## Question and scope

Can learning how much to trust an individual event forecast improve the final ranking of future event times over a single pooled probability? Does the gain over the older individual weighting rule seen with short selective follow-up recur? The first question determines whether to keep the extra complexity. The second is a replication check.

Freeze the Step 14 code, unit penalty, probability convention, 13-review start, tie handling, fallback and downstream ridge Cox model. The [configuration](../configs/blend.json) contains the original policy hash. Use new random streams and all 800 planned draws, seeds **1011701–1012500**. No hyperparameter search, method substitution, favourable seed selection or extension based on validation outcomes. No simulator probability, true risk, rare-group indicator, unseen follow-up or test data may guide a purchase. This is a local specification informed by the earlier experiments. It has no public registration. Independence is at the level of new random draws under a familiar generator. There are no patient data, external clinical validation or independent institutions here.

## Matched design

Within each draw, independently generate 10,000 unlabelled source profiles, a training pool of 62 and 2,000 test profiles. Use the existing nonlinear model with 64 fictional measurements. Fit the eight standardized principal components on the source measurements alone. Use a fresh source and transformation per draw, held fixed across the 12 conditions and all budgets within that draw. Reuse the same target latent factors, event draws, base censor draws, initial permutation, group uniforms and measurement errors across the applicable conditions. Pair every comparison on the same test profiles.

Cross the three [Step 13 follow-up processes](ablation_protocol.md) with both switches from [Step 12](adaptivity_protocol.md). Apply the conditions to training and test profiles. All four combinations of additional noise and subgroup presence occur within each follow-up setting.

| Factor | Levels and implementation |
|---|---|
| Follow-up | Original independent exponential censor time D with mean 0.45. Short independent divides D by 1 + exp(1.6 Z), with a separate normal Z from stream 20 in each split. Short selective uses the first latent risk factor in place of Z. The short censoring clocks have equal marginal laws. Their observed event counts can differ. |
| Measurement noise | Off or independent additive Gaussian errors with SD 1.5 on every target feature, followed by division by √3.25 and seven-decimal rounding. |
| Rare subgroup | Off or independent membership with probability 0.05. Add 1.75 to the last eight raw measurements before any extra noise, and 1.5 to log event rate for those members. Retain draws with zero such training records. The artificial shift represents no specific population. |

## What is available at each budget?

One review reveals a duration and whether an event was observed. A censored review is charged in full. Every policy first reviews the same uniformly permuted 13 records. Tie-breaking follows that permutation. Scores are evaluated at the ceiling of 5%, 10%, 20%, 40%, 60%, 80% and 100% of 62 records. The nominal 60% checkpoint therefore costs 38 reviews (61.3% of 62). The first three checkpoints measure the shared random start. No active selection is possible at that stage.

| Reviews | What is compared |
|---:|---|
| 4, 7, 13 | One common fit per checkpoint on the ordered prefix. |
| 25, 38, 50 | Five methods. Each continues from its own purchases with no resetting or transfer of outcomes between policies. |
| 62 | One common fit using all records. Purchase order is irrelevant once all data are available. |

- **Random** continues the permutation.
- **Feature-only** uses reviewed feature geometry to select, ignoring outcome values in its decisions.
- **Pooled** estimates a shared smoothed event fraction. Its other selection terms still use paid follow-up.
- **Individual** estimates a candidate-specific probability of observing an event before censoring.
- **Blend** starts with the pooled weight. It updates the mixture from earlier predictions frozen immediately before their outcomes were revealed. Reuse the [Step 14 selector](../src/oncopredict/forecast_policy.py) unchanged. Keep numerical checks of all 37 updates, including the final decision at review 50.

Use one path through review 50 per policy and take its nested prefixes. Fit the same penalty-one ridge Cox model on the purchased outcomes in canonical row order at each checkpoint. Fewer than three observed events or no usable pair gives a constant score and C = 0.5. Keep those cases in all averages. Log numerical retries on the same loss. Stop on unresolved numerical failure, unscorable test pairs, missing checkpoints or fewer than two test members in either group when enabled. Never replace a seed. Save purchases, representation and coefficients for the whole draw before generating its test data.

## Endpoints and decision rules

The primary score is concordance C on **complete simulated test event times**. A higher risk score for the earlier event earns one, a prediction tie earns half. Compare distinct times. This score can only be calculated because the simulation retains event times after censoring. Also report observed C using the pairs where the earlier follow-up ends in an event. Complete-time C controls which pairs are scored across follow-up processes. Neither endpoint is an individual's probability of developing cancer.

Use **one paired difference per independent draw**. Unless specified, equally average the 12 within-condition differences at 38 reviews inside the draw. The weighting defines a balanced stress experiment, with no claim about the frequency of these settings in practice. Let Δ denote blend minus comparator, with positive values favouring the blend. One joint family covers the following nine comparisons.

| Key | Paired contrast | Required lower limit |
|---|---|---:|
| pooled | Blend minus pooled at 38, primary question | +0.005 |
| static | Blend minus feature-only at 38 | +0.005 |
| individual | Blend minus individual at 38 | 0 |
| random | Blend minus random at 38 | +0.005 |
| full | Blend at 38 minus all 62 | −0.010 |
| selective | Replicate the Step 14 selective condition at 38, blend minus individual, no extra noise or subgroup | 0 |
| joint | Same comparison at 38, short selective follow-up with both challenges enabled | 0 |
| area | Normalized area under the blend minus pooled learning curve from 13 to 62, averaged across all 12 conditions | 0 |
| subgroup | Within-subgroup C at 38, blend minus pooled, averaged over the six subgroup-enabled settings | −0.010 |

For the area comparison, linearly interpolate between the actual record counts. With differences zero at 13 and 62, each condition contributes

$$
A=\{25\Delta_{25}+25\Delta_{38}+24\Delta_{50}\}/98.
$$

This is the trapezoidal integral divided by 49 reviews. A normalized area compares performance over a budget range. It does not translate to a number of labels saved.

Take the sample SD of the 800 draw-level values and divide by √800 for Monte Carlo SE. Use two-sided Student intervals at quantile $1-0.05/(2\times9)$ with 799 degrees of freedom, a Bonferroni adjustment for simultaneous 95% coverage of the nine means. A lower endpoint strictly above a threshold passes. An upper endpoint strictly below it counts against that target. Otherwise leave the comparison unresolved. Report the relation to zero separately. An interval crossing zero does not establish equality. At paired SD 0.02, the planned half-width is about 0.002. Actual precision will vary.

The +0.005 and −0.010 magnitudes are illustrative choices carried forward from [Step 11](active_protocol.md). They have no clinical interpretation. The subgroup loss screen uses the same 0.010 magnitude as an additional precaution for this experiment.

- **Advance the blend as the preferred method** only if the pooled, feature-only, area and subgroup criteria all pass. Otherwise retain both simple references.
- **Replication** requires the selective criterion to pass. Claim persistence under all three challenges together only if both selective and joint pass. These tests compare with the older individual rule. They cannot establish value over pooling.
- **Budget claim** requires both random and full criteria to pass. Reviewing 24 fewer records at the chosen budget is arithmetic. Comparable ranking at that reduction is a separate question.

## Secondary diagnostics and audit

Show all seven learning-curve checkpoints, unadjusted paired intervals by condition and budget, mean weights on individual estimates, observed event yield, overlap with pooling, support failures and the frequency of losses greater than 0.020 relative to pooled and full review. Report within-subgroup, within-other and between-group rankings separately, including how often review completely misses an available subgroup. Treat these diagnostics as descriptive. Never choose a winning budget or subgroup from them.

Verify the selector against the frozen hashes, paid-only gradients, masking of future outcomes, forecast chronology, unchanged feature-only orders under different follow-up, correct subgroup pair partitions and common endpoints. Recompute all scores from saved fits, repeat selected whole draws, and check the decision arithmetic through a separate standard-library recount. No real-data fitting, contact with others, clinical deployment or publication is part of this validation.
