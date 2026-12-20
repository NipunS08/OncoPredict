# Step 12 · When is it worth adapting the review order?

**15 December 2026 · Local protocol written before scoring**  
[Settings](../configs/adaptivity.json) · [Previous study](../reports/ACTIVE.md) · [Selector mathematics](active_method.md)

In Step 11 the adaptive rule gained only 0.00015 in mean observed concordance over a feature-only rule. The uncertainty interval included zero. This experiment asks whether measurement error, shorter follow-up or a small subgroup changes the value of using outcomes to choose the next record. It is an exploratory follow-up with fresh seeds, no public preregistration and no human records. The two selectors, their hyperparameters, the representation, the starting budget and the final prediction model stay fixed. The outcome used to evaluate them changes explicitly below.

## Eight matched conditions

Use **800 independent draws**, seeds 961701–962500 inclusive. Each draw has one source of 10,000 unlabelled profiles, one training pool of 62 and one independent test pool of 2,000. The three-digit condition code switches on **noise, selective follow-up and a rare subgroup** from left to right. Cross all three switches for eight conditions. Share latent profiles, measurement errors, event and censoring clocks, group uniforms, source PCA and starting permutation across conditions within a draw. Draw each of these independently across replications. The switches apply to training and test profiles. Source data always follow the original generator.

Start with the [synthetic nonlinear model](synthetic.md). Each target row has eight independent standard normal factors and 64 measurements in blocks of eight. A block measures its factor with loading 0.7 and independent normal noise of variance 0.51. For factors a, b, c and d the log event rate is 0.7a − 0.4b + 0.8 tanh(c) tanh(d). Divide a unit exponential draw by the rate to obtain event time T. The independent base censoring time C has exponential mean 0.45. The observation is the smaller time and the flag T ≤ C. Condition 000 must reproduce the Step 11 generator exactly, including seven-decimal feature rounding.

| Switch | Change when on | Purpose and constraint |
|---|---|---|
| Noise | Add independent normal errors with SD 1.5 to all 64 target features, then divide by √(1 + 1.5²) before rounding. | Lower the signal while preserving ordinary marginal variance. No event or censor time changes. |
| Selective follow-up | Divide the original censoring time by 1 + exp(1.6a). | Follow-up shortens more at high a. Keep the same events and measurements underneath. Both average follow-up and its dependence on a change together. |
| Rare subgroup | Independently mark each row with probability 0.05. For those rows add 1.75 to the last eight features before noise and 1.5 to the log event rate. | A small group with a visible proxy and shifted baseline risk. Never pass group membership to a learner. Keep training pools even when no group member appears. |

These are stress levels chosen for this exercise. The small subgroup has an expected 3.1 members per training pool and 100 per test pool. It represents no named disease, demographic group or clinical prevalence. The design includes neither a tuned dose response nor a shift between training and test hospitals.

## Follow-up purchases

1. Fit the same eight-component PCA and scaling on unlabelled source measurements as in Step 11. Freeze them across all eight conditions in each draw. No source outcome is generated for fitting.
2. Start each limited-budget method with the same 13 random, paid records. Continue in random order, use the Step 11 feature-only rule (`static`), or update the two working clocks after every purchase (`proposed`). Stop at 38, including the initial 13. Use the same permutation for tie-breaking. All censored reviews cost one. Also fit an all-62 reference. Keep the full review independent of the limited-budget methods.
3. Use the same ridge Cox head at penalty one on the selected rows in canonical order. Undefinable fits with fewer than three events or no usable pair get a constant score and remain in the analysis. Log alternate optimizer retries and halt on unresolved numerical failure. No hyperparameter search, seed substitution, budget selection or early stopping.
4. Keep the hidden event times, censor clocks and group membership out of the selection and fitting functions. The selector sees a training feature matrix, an order and an interface revealing follow-up only for purchased records. Save the selected orders and coefficients for **all eight conditions** before scoring on the independent test data.

## What counts as an advantage?

The primary metric is concordance against **all simulated event times** on the independent test pool. Award one point for giving the earlier event the higher score and half a point for tied scores. Average over all unordered pairs with distinct event times. This evaluates the same event-ranking target even when the set of observable pairs changes. The evaluator can know T after censoring only because the study is synthetic. No model ever receives hidden T. In contrast, Step 11 used observed follow-up for evaluation.

For each draw and condition compute Δ = C(adaptive, 38) − C(feature-only, 38). Estimate **eight mean differences**. For each switch also compute the mean of the four Δ values with it on minus the mean of the four with it off, *within each draw*. Estimate the means of these **three paired changes in advantage**. These are interactions with selection, averaged equally over the other switches. They can conceal opposing effects.

- Use two-sided Student intervals with 799 degrees of freedom and critical quantile 1 − 0.05/(2 × 11). Multiply by the sample SD of the paired values divided by √800. Bonferroni covers the family of 11 means at approximately 95% under the simulation model. The unit of replication is one entire draw. The 6,400 settings, held-out pairs and method scores are correlated.
- A meaningful gain in a condition needs a lower bound **above +0.005**. This local threshold carries over from Step 11 and represents five extra correctly ranked pairs per thousand. An upper bound below +0.005 rules out that size of mean gain at this precision. Otherwise leave it unresolved. Report direction relative to zero separately. Do not claim equivalence from overlapping zero.
- For a switch, a lower bound above zero indicates increased relative advantage. An upper bound below zero indicates decreased advantage. A change in relative advantage alone cannot establish useful absolute performance. All thresholds are illustrative research choices with no clinical interpretation.
- The replication count doubles the earlier 400. Under a paired SD around 0.025, the planned simultaneous half-width is about 0.0025. This is a planning calculation, with no guarantee that all conditions will reach that precision.

## Secondary checks and integrity

Report observed comparable-pair concordance as in Step 11, random and all-record references, loss frequency below −0.020 versus feature-only, events purchased, overlap after the shared prefix, unsupported fits, and fraction of comparable test pairs. In conditions with a subgroup, count its pool presence and purchases. Partition true test pairs into within-subgroup, within-other and between-group pairs. Report average concordance within each partition and paired differences, using one mean per draw. An increase across groups can coexist with a decrease within either group. If a test group has fewer than two members or an endpoint cannot be scored, stop for review. Do not omit the draw. Additional intervals use unadjusted paired 95% Student limits and are descriptive.

Confirm that changing censoring leaves random and feature-only selection fixed. Check masking, feature and clock invariants, charged prefixes, distinct purchases, constant-score handling and tie credit. Verify saved hashes, recompute fit gradients on selected rows, rescore every model, refit selected draws and independently recount the contrasts. No claim of clinical validity, external generalization, mathematical priority or guaranteed savings follows from these simulations.
