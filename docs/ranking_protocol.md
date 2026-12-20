# Step 18 · Direct survival ranking under a review budget

**19 December 2026 · Local specification before the 400 evaluation draws**  
[Configuration](../configs/ranking.json) · [Simulator and shifts](blend_protocol.md) · [Development history](../reports/DECOMPOSITION.md)

## Question

Does replacing the Cox training loss with a logistic ranking loss that gives every comparable event equal total weight improve test ranking with the same paid follow-up? The **primary** comparison fixes 38 reviews and the existing feature-only selector. Additional questions concern the weighting of the pairs, a small neural network and the interaction between training objective and selection policy. This is a new simulation experiment informed by previous results, with no public preregistration. A single architecture here is a control for the training objective. Broader architecture selection is outside this test.

## Fixed inputs

- Use 400 draws with fresh seeds 1021701 through 1022100. Only unrelated seed 618 is used for an end-to-end development rehearsal. Use separate tiny artificial examples for numerical checks. No patient data, external scoring, outreach or publication.
- Reuse the [Step 15 generator](../src/oncopredict/blend.py), using 10,000 unlabelled source profiles for eight standardized principal components, 62 target training profiles and 2,000 separate target test profiles. The 64 measurements are fictional. Cross original, short independent and short risk-dependent follow-up with measurement noise off/on and the artificial 5% subgroup off/on. Match the 12 conditions within draw. Average them equally.
- Follow-up costs one review even when censored. All policies share the first 13 shuffled purchases. Use their prefixes at 4, 7 and 13. Then use the same three nested purchase histories at 25, 38 and 50 across all models. Random follows the permutation. Feature-only uses the fixed static selector. Pooled uses earlier paid outcomes to estimate a common event probability. Nothing from the downstream model can affect purchases. Fit one common full review at 62, with each model trained separately. That gives 13 reviewed subsets per condition.
- Filter to the paid subset in canonical row order before building any risk set or pair. Finish and save every fit in a draw before scoring any test profile. The selector and model do not receive hidden event times, true risks, subgroup flags or evaluation labels. There is no cross-draw learning.

## What the models learn

For observed follow-up $t_i$ and event flag $d_i$, let $J_i=\{j:t_j>t_i\}$, $A=\{i:d_i=1,\ |J_i|>0\}$ and $P=\sum_{i\in A}|J_i|$. For each comparable pair a higher risk score $s_i$ for the earlier event is rewarded. Observed censoring at the earlier time supplies no ordering. Tied follow-up times contribute no mutual comparison. Duplicate times would invalidate the continuous Cox implementation, so stop that run. The pair loss uses

$$
L(s)=\sum_{i\in A}\sum_{j\in J_i} w_{ij}\log(1+\exp(s_j-s_i)).
$$

Use $w_{ij}=1/P$ for uniform pairs. The proposed study rule uses $w_{ij}=1/(|A|\cdot|J_i|)$ for equal total weight per eligible event. The objective is a differentiable surrogate, and need not maximize test concordance. The same record can contribute to many terms. Pairs are never treated as independent observations. This weighting can amplify late events with few comparators and does not correct informative censoring.

| Key | Fixed score model | Fitting |
|---|---|---|
| cox | Linear ridge Cox | Existing event-averaged partial likelihood, unit penalty |
| pair | Linear uniform-pair logistic | Damped Newton with unit ridge |
| balanced | Linear event-balanced logistic | Same optimizer and penalty |
| neural_cox | One hidden layer with eight tanh units | Cox loss |
| neural_rank | Identical network | Event-balanced logistic loss |

Linear regularization is $\|\beta\|^2/2$. Both networks use $s=\tanh(xW+b)v$, 80 parameters with no output intercept. Initialize $W,v$ from independent normals with variance 1/8 using draw stream 180 and set hidden biases to zero. Share that initialization across models, budgets and conditions within a draw. Use 48 full-batch Adam updates with learning rate 0.02, moment rates 0.9 and 0.999, epsilon $10^{-8}$ and penalty $0.02(\|W\|_F^2+\|v\|^2)/2$. No validation-based stopping, pretraining of the neural head or tuning. Batched calculations only combine independent fits for efficiency.

Use constant predictions when there are fewer than three observed events or no comparable pairs. Retain all such fits with score 0.5. Record retries on the existing Cox objective. Stop for numerical failure, unscorable tests or incomplete data. Keep the same seeds throughout.

## Outcomes and decisions

Primary metric C uses all distinct simulated test event times, with one point for a correct ordering and half for a prediction tie. Secondary observed C uses only pairs with the earlier recorded time ending in an event. Neither measures probability calibration. Observed pairs can change with follow-up even on the same test profiles. The complete-time score is possible only in this simulation.

Use one difference per draw by taking the mean across its 12 conditions. Unless stated, use 38 reviews with feature-only selection and complete event times. For shorthand B is the linear balanced model, U the linear uniform model, C the linear Cox model, NR the neural ranking model and NC the neural Cox model.

| Comparison | First minus second | Required lower limit |
|---|---|---:|
| primary | B minus C | +0.005 |
| uniform | B minus U | 0 |
| neural | NR minus NC | 0 |
| capacity | NR minus B | 0 |
| neural_vs_cox | NR minus C | +0.005 |
| area | Mean B minus C over 4–62 via trapezoids at the seven actual review counts, divided by 58 | 0 |
| random | B minus B using random reviews | +0.005 |
| full | B minus B with all 62 reviews | −0.010 |
| pooled | B minus C, both using the pooled selector | +0.005 |
| interaction | Primary difference minus B minus C under random review, i.e. a difference of two differences | 0 |
| full_cox | B minus C with all 62 reviews | −0.010 |

Compute two-sided simultaneous 95% Monte Carlo intervals across all 11 means using the sample standard deviation of draw differences divided by √400 times the Student quantile at $1-0.05/22$ with 399 degrees of freedom. Lower limit strictly greater than target passes. Upper limit strictly below target misses it. Otherwise unresolved. Report signs relative to zero separately. The ± magnitudes are illustrative research criteria carried forward from Step 15. No clinical interpretation is assigned.

- Advance linear B over C only if the primary and area criteria pass. Treat the uniform and pooled comparisons as separate evidence. Do not reselect the primary endpoint.
- Consider the neural ranking approach for further development on efficacy grounds if neural, capacity and neural_vs_cox all pass. Otherwise retain it as a benchmark.
- Evidence for the budget claim requires random, full and full_cox to pass together. The interaction controls any claim that ranking increases the relative benefit of feature-only selection over random.
- Keep all per-condition, support and observed-time summaries descriptive. Failure to pass a target is not an equivalence result. The number of labels and simulation draws cannot be used to infer external patient performance.

## Verification

Check gradients against finite differences, hand-count comparable pairs, compare vectorized training with scalar reference updates, test for leakage through unrevealed outcomes, inspect gradients of saved linear fits, replay every saved score and fully refit selected draws. Preserve file hashes, run a second calculation from the exported CSVs and report numerical retries. Do not modify the original benchmark or the Step 15–17 results.
