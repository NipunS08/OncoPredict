# Step 13 · Which parts of adaptive selection help or hurt?

**15 December 2026 · Local analysis plan set before scoring the new draws**  
[Configuration](../configs/ablation.json) · [Step 12 results](../reports/ADAPTIVITY.md) · [Acquisition equations](active_method.md)

Shorter, risk-dependent follow-up reduced the advantage of adaptive selection in Step 12. A separate comparison with equally short independent censoring could not identify the reason. We now ask which uses of earlier outcomes in the selection algorithm contribute to the difference from feature-only review. This question follows inspection of Step 12. The study is exploratory and uses entirely new simulated data. There is no public preregistration.

## What stays fixed

Use 800 independent draws, seeds 981701–982500. Within each draw, use the Step 12 nonlinear baseline with no additional measurement error or rare subgroup. Fit eight principal components on 10,000 independent unlabelled source profiles. Reuse them on the same 62 training and 2,000 independent test profiles for all conditions. As in the [Step 12 control](adaptivity_followup.md), share true event times, baseline censor clocks D, features and the random review order across three conditions.

| Condition | Censoring time | Interpretation |
|---|---|---|
| Base | D | Original exponential clock, mean 0.45. |
| Short independent | D divided by 1 + exp(1.6 Z) | Z is a new independent standard normal per row, stream 20 in each split. |
| Short selective | D divided by 1 + exp(1.6 a) | The first latent risk factor a also determines the shortening. |

The two short clocks share a population distribution. They can yield different observed event counts. Apply each clock to both training and test observations. The primary outcome uses all simulated event times in the test pool, so the set of scored pairs remains the same across the three conditions in a draw.

Use a common random start of 13 paid records. Make 25 further choices, one at a time. Each review returns the observed duration and event flag, costing one even when follow-up ends before an event. Follow the existing tie convention and coverage fallback. Each policy can use only the visible training features and its own earlier purchases. Refit the identical penalty-one ridge Cox model on its 38 records in canonical order. Use a constant score for fewer than three events or no usable pair, with C = 0.5. Keep optimizer retries on the same objective, record them and halt on unresolved failures. Every seed counts.

## Four switches and all 16 combinations

The [Step 11 selector](../src/oncopredict/active_policy.py) uses event and censoring regressions fitted on the paid records. Their outputs enter the selection calculation in four places. Toggle each place separately. The four digits are in this exact order, with 1 meaning on. The final predictive model always sees the paid outcomes.

| Digit | Component | Off | On |
|---|---|---|---|
| 1 | Candidate event probability | $q_i=1/2$ | Set the weight of a candidate's information update to the fitted chance that its event will be observed before censoring. |
| 2 | Precision matrix | $H_0=0.5X_L^\top X_L+\operatorname{diag}(0.5,2,\ldots,2)$ | Use the fitted event regression's penalized Hessian, including paid exposure times. |
| 3 | Pair margin | Zero log-rate difference | Use the fitted event coefficients in the numerator of the standardized log-rate difference. |
| 4 | Pair observability | $q_{ab}=1/2$ | Use fitted event and censor rates to estimate how likely the first observation in pair $(a,b)$ is an event. |

Specifically, use $V=H^{-1}$, feature contrast $d=x_a-x_b$, variance $v=d^\top Vd$ and margin $k=d^\top b/\sqrt{v}$. The target matrix $W$ averages $u_{ab}q_{ab}g(k)dd^\top/v$ over all pool pairs using the same residual coverage weight $u_{ab}$ and sign-information function $g$ as Step 11. Give exact feature duplicates zero contribution. For candidate $i$ use the score

$$
\frac{q_i x_i^\top V W V x_i}{1+q_i x_i^\top Vx_i}.
$$

Switching precision affects the update, the pair variances and the margin denominator. Changing the margin switch only changes its numerator. Candidate and pair weights can use the same fitted rates even if margin or precision is off. Mixed settings are algorithmic interventions. They need not correspond to one coherent posterior distribution. Recompute the whole review sequence for each combination. Later changes in purchased data are part of the effect.

- **0000** must reproduce feature-only selection and **1111** must reproduce adaptive selection. Both include the residual weight. It cannot be the sole difference between them.
- **Pooled** changes only the candidate weight in 1111 to the shared smoothed paid event fraction $(\sum_{i\in L}d_i + 0.5)/(|L|+1)$, where $d_i$ here is the event indicator. This checks dependence on individual event forecasts versus their overall level.
- **Plain feature-only** and **plain adaptive** replace the residual weight by one at the two endpoints. Their difference helps check whether weighting poorly represented pairs changes the gap.
- Retain **random** at 38 and **full** at 62 as separate references. Train all 21 policies per condition. No post hoc changes to features, design, sample size, estimators or target based on the scores.

## Primary decomposition and inference

For each subset $S$ of the four switches let $C(S)$ be test concordance from the resulting review order. Higher predicted risk should correspond to the earlier true event time, with half credit for a risk tie. In each draw and condition take the difference between all switches on and all off. Divide this difference among the four uses of outcomes using exact Shapley values. For component $j$,

$$
\phi_j=\sum_{S\subseteq F\setminus\{j\}}
\frac{|S|!(3-|S|)!}{4!}\{C(S\cup\{j\})-C(S)\}.
$$

This is the average change from enabling $j$ across all 24 possible orders. The four contributions must sum to $C(1111)-C(0000)$ **in each draw**. Interactions are shared by this convention. An average contribution can differ from the effect of disabling a single switch in the otherwise complete policy. These are attributions to algorithm inputs under this generator, with no biological causal interpretation.

The primary family contains **15 means**, the total and four contributions in each of the three conditions. Compute differences within draw first, then use the sample SD divided by $\sqrt{800}$ and a Student critical value with 799 degrees of freedom at quantile $1-0.05/(2\times 15)$. Report the mean and Bonferroni simultaneous 95% Monte Carlo interval. A lower endpoint above zero supports a positive contribution. An upper endpoint below zero supports a negative contribution. Otherwise the direction remains uncertain. Give the effect size in concordance and correctly ordered pairs per thousand. No clinical or minimum effect threshold is assigned. The 50,400 scores, test pairs and 24 paths are not independent sample units.

## Secondary tests of possible explanations

1. Report the change from turning off one switch in the complete adaptive rule, the change from using a pooled candidate probability, and the gap with residual weighting removed. Also give the effect of removing that weight from each endpoint, matched overlaps among the 25 purchases, support failures, event yield and observable-pair concordance. These comparisons are exploratory. Any individual intervals use unadjusted two-sided 95% Student limits on paired draws.
2. On the unmodified adaptive review path after **13, 25 and 37** purchases, evaluate two auxiliary forecasts. Reconstruct them using only the saved paid prefix. Do this after all orders and coefficients are frozen. For the chance of observing an event before censoring, compare fitted $q_i$ against the smoothed paid fraction on the 2,000 test flags. Report mean squared probability error (Brier score, smaller is better). Neither target is the probability of developing cancer by a clinical horizon.
3. For 1,000 disjoint pairs of adjacent test rows compare $\Phi(k)$ with the **simulated ordering of the two underlying log event rates**. Keep the fitted numerator fixed and compare fitted versus feature-only precision. Score both using the Brier score for the true direction. The constant forecast 0.5 has error 0.25. This probes one implication of the working uncertainty approximation. Latent rates are available only in the simulation evaluator. No model receives them. Ranking underlying rates and ordering event times are different targets.
4. Preserve acquisition histories, flags, weights and checksums. Verify paid indices and fitted gradients, reproduce the two original selectors, test unseen-label isolation, check direct pair calculations, rescore all models, refit selected draws and independently recount the primary family via all 24 paths. No real patient data or external predictions are involved.

Use these results to choose what to investigate next. A useful attribution can coexist with a poor final selector. A beneficial ablation would require a separate validation study before adoption.
