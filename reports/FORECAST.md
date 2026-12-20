# Step 14 · Can better forecasts improve review selection?

**15 December 2026 · Simulator diagnostic and development pilot**  
[Protocol](../docs/forecast_protocol.md) · [Worked example and proof](../docs/forecast_math.md) · [Prior work](../docs/forecast_sources.md) · [Paired differences](forecast_contrasts.csv)

**Keep pooling as the reference for candidate probabilities.** The new blend recovered much of the loss associated with the original individual forecast under short, selective follow-up. Its advantage over the simpler pooled forecast was unclear in all three pilot settings.

The simulator exposed a problem with the selection objective. With original follow-up, the feature oracle reduced average forecast error from 0.23693 to 0.19775 and found 14.44 events per 38 reviews compared with 12.78 for pooling. Yet the final model correctly ordered **5.04 fewer pairs per thousand**. A better forecast of whether a record contains an observed event does not guarantee that reviewing it will help rank future event times.

![Differences from pooling and mean weight given to individual forecasts](forecast_comparison.svg)

## What changed?

A review reveals the duration of follow-up and whether an event was recorded. The first 13 random reviews supply the same starting information to every policy. Each method chooses another 25 out of 49 unopened records. It trains the same ridge Cox model on the 38 reviewed records. All profiles and follow-up times are simulated.

The original adaptive selector estimates an event probability for every candidate. It uses this probability to weight the expected information from opening that candidate's record. We tried three replacements. The pooled version gives all candidates one smoothed probability. The simulator diagnostic uses the known data-generating process. The new blend starts pooled and learns from errors on earlier purchases. The rest of the adaptive score stays fixed. The **feature-only** comparison ignores outcomes entirely when selecting records and uses them to fit the final model.

Every draw uses 10,000 unlabelled source profiles to fit eight principal components, a pool of 62 training profiles and 2,000 independent test profiles. Original follow-up uses the base censoring process. Short independent follow-up ends sooner, independently of the risk factors. Short selective follow-up ends sooner for some risk profiles. The short censor times share the same population distribution, but observed event counts can differ.

The primary score is complete-time concordance. It gives one point when the earlier simulated event receives higher predicted risk and half credit for tied scores. Higher is better. The evaluator can use event times hidden by censoring because this is a simulation. No clinical outcome, diagnosis or individual-cell fate was predicted.

## 1 · Simulator diagnostic on 800 new draws

The **feature oracle** averages event probabilities over the hidden factors consistent with the model's eight visible measurements. It knows the simulator law. The **latent oracle** additionally knows the actual hidden risk factors. Both integrate over the independent shortening variable and neither sees realized event or censor times before purchase. The [derivation](../docs/forecast_protocol.md) explains the conditional Gaussian approximation and the seven-decimal measurement rounding.

The first-decision Brier score is the mean squared error of the chance that an event will be observed before censoring. We checked it on all 49 records unopened after the common prefix, only after freezing the selections. Lower is better. The event count refers to the eventual 38 reviews. The final C score refers to the independent test pool.

| Follow-up | Selector | Initial Brier ↓ | Events reviewed | Final C ↑ |
|---|---|---:|---:|---:|
| Original | Feature-only | — | 12.81 | 0.61455 |
| Original | Pooled | 0.23693 | 12.78 | 0.61407 |
| Original | Individual | 0.26919 | 13.82 | 0.61143 |
| Original | Feature oracle | 0.19775 | 14.44 | 0.60903 |
| Original | Latent oracle | 0.19379 | 14.67 | 0.60767 |
| Short independent | Feature-only | — | 7.82 | 0.59610 |
| Short independent | Pooled | 0.17205 | 7.72 | 0.59674 |
| Short independent | Individual | 0.20370 | 8.40 | 0.59415 |
| Short independent | Feature oracle | 0.14779 | 8.87 | 0.59068 |
| Short independent | Latent oracle | 0.14573 | 9.10 | 0.58950 |
| Short selective | Feature-only | — | 6.06 | 0.57276 |
| Short selective | Pooled | 0.14572 | 6.04 | 0.57439 |
| Short selective | Individual | 0.17867 | 6.21 | 0.56520 |
| Short selective | Feature oracle | 0.13145 | 6.71 | 0.57362 |
| Short selective | Latent oracle | 0.13025 | 6.88 | 0.57356 |

### Paired differences in test concordance

| Follow-up | Difference | Mean | Simultaneous 95% interval | Direction |
|---|---|---:|---|---|
| Original | Feature oracle − pooled | −0.00504 | −0.00715 to −0.00293 | Negative |
| Original | Feature oracle − individual | −0.00240 | −0.00484 to +0.00004 | Unclear |
| Original | Latent oracle − pooled | −0.00640 | −0.00849 to −0.00431 | Negative |
| Short independent | Feature oracle − pooled | −0.00606 | −0.00884 to −0.00327 | Negative |
| Short independent | Feature oracle − individual | −0.00347 | −0.00644 to −0.00050 | Negative |
| Short independent | Latent oracle − pooled | −0.00724 | −0.00998 to −0.00450 | Negative |
| Short selective | Feature oracle − pooled | −0.00077 | −0.00383 to +0.00229 | Unclear |
| Short selective | Feature oracle − individual | +0.00841 | +0.00452 to +0.01231 | Positive |
| Short selective | Latent oracle − pooled | −0.00083 | −0.00392 to +0.00227 | Unclear |

The feature oracle lowered initial Brier error and increased event yield relative to pooling in all three settings. Its ranking score was lower than pooling's in the original and short independent settings. Under selective shortening it improved over the original individual forecast, with an uncertain difference from pooling. Access to hidden factors also failed to establish a gain over pooling. These controls are diagnostic substitutions, with no expectation that they maximize concordance.

The nine comparisons use Bonferroni simultaneous 95% Monte Carlo intervals from 800 paired draw-level differences. The three conditions share draws. The two oracle controls use privileged knowledge of the simulated population and are excluded from the pilot.

## 2 · A blend that can learn from its mistakes

At each review let p be the smoothed observed event fraction from the records already opened. Let r be the fitted probability specific to the candidate. Each unopened record gets a weight

$$
q=(1-\alpha)p+\alpha r.
$$

Use the same mixing coefficient for every candidate at this decision. Initially it is zero. Before opening the selected record, save p and r. Once its flag y is known, update the coefficient for the **next** decision. With $d_s=r_s-p_s$ for each earlier purchase,

$$
\alpha=\operatorname{clip}_{[0,1]}\left(\frac{\sum_s d_s(y_s-p_s)}{1+\sum_s d_s^2}\right).
$$

This is a one-variable ridge regression with an explicit unit penalty favouring pooling. Positive evidence can raise trust in individual estimates. Poor predictions can lower it again. The update needs two running sums. The [worked example and bound](../docs/forecast_math.md) show how it behaves and why controlling forecast loss on the records actually chosen cannot guarantee a better ranking. [Prior work](../docs/forecast_sources.md) motivates the update. We make no claim that the blend or its mathematical ingredients are new.

### Development pilot on 200 separate draws

No pilot method received simulator probabilities. The formula, penalty and review budget were unchanged after the diagnostic. These results inform development and leave the independent validation question open.

| Follow-up | Feature-only | Pooled | Individual | Blend |
|---|---:|---:|---:|---:|
| Original | 0.61461 | 0.61288 | 0.61206 | 0.61334 |
| Short independent | 0.59559 | 0.59611 | 0.59202 | 0.59596 |
| Short selective | 0.57446 | 0.57683 | 0.56630 | 0.57689 |

| Follow-up | Difference | Mean | Pointwise 95% interval | Direction |
|---|---|---:|---|---|
| Original | Blend − pooled | +0.00046 | −0.00079 to +0.00170 | Unclear |
| Original | Blend − individual | +0.00129 | −0.00196 to +0.00454 | Unclear |
| Original | Blend − feature-only | −0.00127 | −0.00328 to +0.00075 | Unclear |
| Short independent | Blend − pooled | −0.00015 | −0.00128 to +0.00098 | Unclear |
| Short independent | Blend − individual | +0.00395 | −0.00033 to +0.00822 | Unclear |
| Short independent | Blend − feature-only | +0.00038 | −0.00252 to +0.00327 | Unclear |
| Short selective | Blend − pooled | +0.00005 | −0.00125 to +0.00135 | Unclear |
| Short selective | Blend − individual | +0.01058 | +0.00537 to +0.01580 | Positive |
| Short selective | Blend − feature-only | +0.00243 | −0.00094 to +0.00580 | Unclear |

With short selective follow-up, the blend scored **0.57689** versus 0.56630 for the original adaptive selector and 0.57683 for pooling. The paired gain over individual weighting was +0.01058 (+0.00537 to +0.01580). The change from pooling was +0.00005 (−0.00125 to +0.00135). The latter interval includes zero. All three comparisons with feature-only selection also span zero. The pilot's pointwise intervals are descriptive and have no multiplicity adjustment. They establish neither equivalence nor a validated improvement.

### How much did the blend actually change?

| Follow-up | Mean individual weight | Weight at review 38 | Always zero / 200 | Same set as pooled / 200 | Shared purchases / 25 |
|---|---:|---:|---:|---:|---:|
| Original | 13.3% | 17.7% | 17 | 76 | 23.50 |
| Short independent | 7.0% | 8.8% | 24 | 104 | 23.93 |
| Short selective | 5.0% | 6.1% | 43 | 127 | 24.25 |

Under short selective follow-up, the individual forecast received an average weight of 5.0%. In 127 of 200 draws the blend and pooled selector ended with exactly the same records. Different weights can still produce the same ordering. The overlap excludes the initial 13 random records.

### Forecast errors on the blend's own sequence

| Follow-up | Pooled forecast | Individual forecast | Issued blend |
|---|---:|---:|---:|
| Original | 0.23275 | 0.26573 | 0.23197 |
| Short independent | 0.16797 | 0.20297 | 0.16852 |
| Short selective | 0.13872 | 0.17412 | 0.13966 |

These are Brier scores for the 25 successive purchases on the **blend's own path**. The pooled and individual columns reuse the forecasts available on that path. To measure how the other policies perform when allowed to make different choices, use the replayed model scores above. Each draw contributed one paired value to each test contrast. The number of logged purchases does not increase the number of independent draws.

## 3 · Research decision

Keep the pooled and feature-only methods as separate benchmarks. Retain the frozen blend as a challenger. The diagnostic shows that finding more observable events can come at a ranking cost. One explanation worth testing is that the acquisition score overweights the likelihood of observing an event relative to the value of learning from that record. The current comparisons cannot identify the precise reason for the loss.

For Step 15, use fresh seeds, fix the principal budget and comparator before scoring, and check how results change under noisy measurements and a rare subgroup. Preserve the original method, random selection and full review as references. This pilot intentionally covers only 38 reviews. The wider budget study, patient validation and any claim about reductions in real follow-up remain open.

## Audit and reproduction

- [Runner](../src/oncopredict/forecast.py) · [Simulator controls](../src/oncopredict/forecast_oracle.py) · [Blend](../src/oncopredict/forecast_policy.py) · [Verification](../src/oncopredict/forecast_analysis.py) · [Independent recount](../scripts/audit_forecast.py)
- [Diagnostic scores](forecast_oracle.csv) use seeds 991701–992500. [Pilot scores](forecast_pilot.csv) and [15,000 individual decisions](forecast_trace.csv) use seeds 1001701–1001900. Each stage uses three matched follow-up settings. [All 18 contrasts](forecast_contrasts.csv) include means, paired SDs, standard errors and interval endpoints.
- The [numerical sensitivity check](forecast_quadrature.csv) recalculated both simulator controls at higher precision on five draws. The largest absolute change was 1.81e-07 in probability. The selected order changed in 0 of 30 sequences. This checks numerical integration at those inputs. It cannot validate the assumed population distribution.
- Across 14,400 scores there were 222 constant rankings for insufficient support and 9 solver retries on the same objective. All draws were retained. We saved coefficients and purchases before scoring. Verification rescores the models, checks paid-row gradients, reruns every blend sequence and refits five complete draws per stage. The separate CSV audit checks both paired comparisons and the coefficient update on every pilot decision.
- Run `make forecast WORKERS=6` to reproduce both stages from the project root. Use `make forecast-verify WORKERS=6` to verify the saved study or `make forecast-audit` to check the exported scores and decisions with the Python standard library. No GPU, clinical files or network downloads are needed after setup.

### Supplementary counts and observed follow-up

Observed C uses only comparable pairs for which the earlier follow-up ended in an event. It can change with the censoring mechanism. The last two columns show mean overlap among the 25 purchases following the shared start. A constant ranking scores 0.5.

| Stage | Follow-up | Selector | Observed C | Events | Constant fits | Shared with pooled | Shared with individual |
|---|---|---|---:|---:|---:|---:|---:|
| Diagnostic | Original | Feature-only | 0.62760 | 12.81 | 0 | 21.62 | 17.81 |
| Diagnostic | Original | Pooled | 0.62702 | 12.78 | 0 | 25.00 | 17.71 |
| Diagnostic | Original | Individual | 0.62435 | 13.82 | 0 | 17.71 | 25.00 |
| Diagnostic | Original | Feature oracle | 0.62173 | 14.44 | 0 | 19.43 | 19.02 |
| Diagnostic | Original | Latent oracle | 0.62002 | 14.67 | 0 | 19.03 | 18.75 |
| Pilot | Original | Feature-only | 0.62839 | 12.84 | 0 | 21.68 | 17.88 |
| Pilot | Original | Pooled | 0.62664 | 12.72 | 0 | 25.00 | 17.85 |
| Pilot | Original | Individual | 0.62583 | 13.87 | 0 | 17.85 | 25.00 |
| Pilot | Original | Blend | 0.62717 | 12.81 | 0 | 23.50 | 18.70 |
| Diagnostic | Short independent | Feature-only | 0.61067 | 7.82 | 8 | 21.49 | 17.41 |
| Diagnostic | Short independent | Pooled | 0.61147 | 7.72 | 7 | 25.00 | 16.98 |
| Diagnostic | Short independent | Individual | 0.60895 | 8.40 | 8 | 16.98 | 25.00 |
| Diagnostic | Short independent | Feature oracle | 0.60448 | 8.87 | 4 | 18.85 | 18.05 |
| Diagnostic | Short independent | Latent oracle | 0.60311 | 9.10 | 5 | 18.39 | 17.75 |
| Pilot | Short independent | Feature-only | 0.61034 | 7.53 | 1 | 21.48 | 17.61 |
| Pilot | Short independent | Pooled | 0.61121 | 7.42 | 1 | 25.00 | 17.11 |
| Pilot | Short independent | Individual | 0.60654 | 7.86 | 2 | 17.11 | 25.00 |
| Pilot | Short independent | Blend | 0.61102 | 7.54 | 1 | 23.93 | 17.75 |
| Diagnostic | Short selective | Feature-only | 0.57236 | 6.06 | 39 | 21.57 | 17.58 |
| Diagnostic | Short selective | Pooled | 0.57380 | 6.04 | 32 | 25.00 | 16.91 |
| Diagnostic | Short selective | Individual | 0.56523 | 6.21 | 31 | 16.91 | 25.00 |
| Diagnostic | Short selective | Feature oracle | 0.57330 | 6.71 | 18 | 19.58 | 16.82 |
| Diagnostic | Short selective | Latent oracle | 0.57282 | 6.88 | 17 | 19.02 | 16.60 |
| Pilot | Short selective | Feature-only | 0.57399 | 6.14 | 11 | 21.61 | 17.73 |
| Pilot | Short selective | Pooled | 0.57613 | 6.04 | 12 | 25.00 | 17.07 |
| Pilot | Short selective | Individual | 0.56543 | 6.16 | 12 | 17.07 | 25.00 |
| Pilot | Short selective | Blend | 0.57597 | 6.09 | 13 | 24.25 | 17.46 |
