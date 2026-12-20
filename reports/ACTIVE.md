# Step 11 · Can active learning close the gap between 38 and 62 reviews?

**15 December 2026 · Synthetic survival study**  
[Protocol](../docs/active_protocol.md) · [Mathematical derivation](../docs/active_method.md) · [Closest research](../docs/active_prior_art.md) · [Policy code](../src/oncopredict/active_policy.py) · [All scores](active_results.csv)

**Choosing which 38 records to open improved ranking over random review, but the evidence falls short of the target for replacing 62 reviews.** On 400 fresh nonlinear simulations with eight principal components (PCA), the proposed rule averaged **0.62419**, random selection **0.61687** and full review **0.63634**. The algorithm closed 37.6% of the mean gap in this experiment. That fraction is descriptive and uses the ratio of two mean differences.

**The simpler comparison matters.** Geometry alone reached **0.62404** without using outcomes to decide the order. The added value of adapting selection to earlier outcomes remains uncertain. Keep the simpler rule as a reference for the next experiment.

![Mean differences with 95% Monte Carlo intervals. Both primary intervals cross their required thresholds.](active_contrasts.svg)

## The two decisions at 38 reviews

We set both criteria locally after reviewing [the earlier learning curves](PRETRAINING.md) and before scoring the new draws. They are illustrative research thresholds. No clinical meaning has been established for these margins. Both had to pass.

| Proposed minus reference | Target for lower endpoint | Mean difference | 95% Monte Carlo interval | Decision |
|---|---:|---:|---:|---|
| Random at 38 | Above +0.005 | +0.00732 | +0.00370 to +0.01094 | unresolved |
| All 62 | Above −0.010 | −0.01216 | −0.01458 to −0.00973 | unresolved |

The estimated gain over random selection was positive and its interval excluded zero. The interval still includes gains smaller than 0.005. The observed mean loss against full review exceeded 0.010, with its interval spanning that threshold. **Reviewing 24 fewer records is a 38.7% budget reduction by design. Comparable performance at that reduction remains unproven.**

### How often did a training draw go badly?

Each row subtracts the reference score from the proposed score on the same test profiles. A win means strictly higher concordance. The last column counts decreases greater than 0.020, an illustrative loss screen. Both counts are out of 400. The two rows for 25 reviews are exploratory.

| Proposed reviews | Reference | Mean ΔC | 95% interval | Paired SD | Monte Carlo SE | Wins | Losses > 0.020 |
|---:|---|---:|---:|---:|---:|---:|---:|
| 38 | Random, 38 | +0.00732 | +0.00370 to +0.01094 | 0.03679 | 0.00184 | 227 | 76 |
| 38 | All 62 | −0.01216 | −0.01458 to −0.00973 | 0.02470 | 0.00123 | 130 | 121 |
| 25 | Random, 25 | +0.00523 | +0.00097 to +0.00949 | 0.04333 | 0.00217 | 230 | 107 |
| 25 | All 62 | −0.03177 | −0.03575 to −0.02779 | 0.04047 | 0.00202 | 80 | 228 |

The proposed rule lost more than 0.020 against full review in **121/400** draws (30.2%). It beat random selection in 227/400 draws. Variation across new training and test samples was much larger than the uncertainty around the average. A mean gain does not make this a dependable way to reduce follow-up review on every dataset.

## What changed in the algorithm?

Every method started with the same 13 randomly chosen records and the same eight features for all 62 training profiles. Each new review revealed a follow-up time and whether the event was observed. Even a censored record cost one review. The proposed rule refit two auxiliary models after each purchase to estimate how events and censoring depend on the visible features. It scored each remaining profile by the information its follow-up might provide about uncertain risk orderings across the pool.

The [Step 8 rule](ORDERING.md) rewarded a candidate for covering previously neglected profiles. Step 11 instead gives extra weight to **comparisons involving a poorly represented profile**. For instance, reviewing one record can clarify the relative ordering of two other profiles. The [derivation](../docs/active_method.md) connects this score to a local approximation of sign entropy and explains its limits.

Only the review order changes within each comparison. A separate ridge Cox model learns the final ranking on the selected records at each budget. The measured outcome is strict concordance (C). A pair is comparable if the earlier follow-up ended in an observed event. Higher scores should belong to that earlier event. Equal times are excluded and tied scores get half credit. A C of 0.624 means about 62.4% of comparable pairs were ordered correctly. It gives no individual's event probability.

## Did the new ingredient help?

| Selection rule | C at 25 | C at 38 | Proposed − rule at 38 | 95% interval | Events | Coverage | Overlap | Failed 25 / 38 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Random | 0.59934 | 0.61687 | +0.00732 | +0.00370 to +0.01094 | 12.84 | 0.942 | 51.3% | 0 / 0 |
| Coverage | 0.60357 | 0.62094 | +0.00325 | +0.00029 to +0.00621 | 12.90 | 0.959 | 58.8% | 0 / 0 |
| Farthest-first | 0.60788 | 0.62218 | +0.00201 | −0.00058 to +0.00460 | 13.04 | 0.956 | 66.8% | 0 / 0 |
| Log determinant | 0.60613 | 0.62151 | +0.00268 | +0.00100 to +0.00437 | 14.02 | 0.943 | 90.0% | 0 / 0 |
| Sign only | 0.60387 | 0.62309 | +0.00109 | −0.00015 to +0.00234 | 13.94 | 0.944 | 93.8% | 0 / 0 |
| Step 8 product | 0.60461 | 0.62261 | +0.00158 | −0.00019 to +0.00335 | 13.79 | 0.951 | 85.3% | 0 / 0 |
| Proposed | 0.60457 | 0.62419 | — | — | 13.99 | 0.945 | 100.0% | 0 / 0 |
| Geometry only | 0.60620 | 0.62404 | +0.00015 | −0.00232 to +0.00262 | 13.00 | 0.951 | 71.1% | 1 / 0 |

Events, coverage and overlap refer to the 38-review checkpoint. Events is the average number of observed events purchased. Coverage is mean similarity to the nearest reviewed profile, including the reviewed profiles themselves. Overlap measures the fraction of 25 post-start purchases also selected by the proposed rule, regardless of order. Failed fits lacked three observed events or a comparable training pair. They remain in the analysis with tied predictions. All methods use the same complete fit at 62 reviews.

- **Do the new weights matter?** Without the pair coverage weights, sign-only selection shared 93.8% of the proposed rule's additional purchases. The two methods selected exactly the same set in 77/400 runs. Their mean difference of +0.00109 had an interval spanning zero. The comparison with the Step 8 product also spans zero.
- **Did seeing earlier outcomes help?** Geometry alone used the same residual weights and equal working event and censor rates. Its choice of the next record depended only on features and earlier choices. The proposed rule bought 0.99 more events on average but gained just +0.00015 C against geometry alone (−0.00232 to +0.00262). A higher event yield did not guarantee an appreciable improvement in ranking.
- **What can we claim?** The [prior-work assessment](../docs/active_prior_art.md) identifies precedents for censored queries, experimental design, ranking information and coverage. This study contributes a reproducible test of a particular weighting hypothesis. It cannot establish mathematical priority or a reliable benefit from that weighting.

## Does this carry over to a learned representation?

For 100 of the draws we ran both PCA and a frozen neural encoder using [the previous masked reconstruction procedure](PRETRAINING.md). Each was learned from the same 10,000 unlabelled source profiles. The encoder additionally used 1,000 unlabelled validation profiles. No source outcomes were consumed. All methods received fresh data and independent 2,000-profile target test cohorts for each draw. Within each draw the methods shared the test profiles.

| Setting | Draws | Random at 38 | Proposed at 38 | Full | Δ vs random | 95% interval | Δ vs full | 95% interval |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PCA · nonlinear | 400 | 0.61687 | 0.62419 | 0.63634 | +0.00732 | +0.00370 to +0.01094 | −0.01216 | −0.01458 to −0.00973 |
| PCA · linear | 100 | 0.62046 | 0.62220 | 0.63629 | +0.00174 | −0.00549 to +0.00897 | −0.01409 | −0.01942 to −0.00876 |
| PCA · no signal | 100 | 0.50013 | 0.50027 | 0.50109 | +0.00015 | −0.00218 to +0.00247 | −0.00082 | −0.00258 to +0.00095 |
| Encoder · nonlinear | 100 | 0.59323 | 0.60231 | 0.61354 | +0.00908 | +0.00069 to +0.01748 | −0.01124 | −0.01780 to −0.00467 |
| Encoder · linear | 100 | 0.59064 | 0.59921 | 0.60714 | +0.00857 | −0.00048 to +0.01761 | −0.00794 | −0.01339 to −0.00248 |
| Encoder · no signal | 100 | 0.50146 | 0.50166 | 0.50251 | +0.00020 | −0.00185 to +0.00225 | −0.00085 | −0.00274 to +0.00104 |

**Matched comparison.** On just the first 100 nonlinear draws, the proposed-minus-random change was +0.00700 with PCA and +0.00908 with the encoder. Subtracting these changes within each draw gave +0.00208 (−0.00558 to +0.00975) for encoder minus PCA. There is no clear evidence here that one representation gains more from the selection rule. The null scenarios stayed close to chance.

### Scope of the evidence

- The primary results use seeds 951701–952100. Each seed generates a new source sample, training pool, review permutation and held-out sample. The additional five settings share the first 100 seeds. We keep their estimates separate and never count multiple policies or individual pairs as independent experiments.
- Each interval is the observed mean plus or minus a Student critical value times the paired SD divided by the square root of the replicate count. This quantifies simulation error in the mean under this generator. The supplementary intervals have no adjustment for multiple comparisons.
- The outcome and eight-factor feature structure are simulated. The assumed exponential clocks approximate event observability. They can be wrong, and the acquisition objective differs from the final Cox ranking objective. Input assays, target evaluation and the availability of unlabelled profiles are outside the review budget.
- No patient data entered this experiment. It cannot establish clinical performance, prediction of malignant cell fate or a safe reduction in real follow-up.

## Next research decision

Retain random review, the geometry-only control and full review. Before tuning more components, test whether the difference between adaptive and geometry-only selection changes under altered follow-up, noisy outliers and rare feature groups. Use fresh draws with a fixed primary comparison. This addresses the extra information supplied by prior reviews, which a comparison with random selection alone cannot isolate.

## Reproduction and audit

Run `make active WORKERS=6` at the project root after setup. This trains all policies, generates the results and verifies them on CPU. The synthetic generator needs no external downloads. Use `make active-report` to rebuild the report from complete ledgers and `make active-verify` to verify without replacing them.

- [Simulation runner](../src/oncopredict/active.py) saves reviewed indices, event counts, auxiliary diagnostics, representation weights and Cox coefficients before test scoring. The 400 local archives in `runs/active/weights/` cover 7,200 complete acquisition orders and two partial budgets per order. There were 3 retries using the existing alternate optimizer on the same loss and data. No draw was excluded.
- [Verification](../src/oncopredict/active_analysis.py) checks hashes, unique purchases, shared starts, support, event counts and marginal fit gradients using the paid rows. It rescores every saved coefficient set and retrains draws 1, 100, 101 and 400. A [standard-library recount](../scripts/audit_active.py) checks the CSV structure and independently recomputes 12 paired contrasts. [Policy tests](../tests/test_active_policy.py) include scalar pair calculations, numerical curvature and masking of unpaid outcomes.
- [Score CSV](active_results.csv) contains one row per policy, setting and draw. The fields `c25` and `c38` are the two checkpoint scores. `full` repeats the same reference for all methods in that draw and setting. Overlap excludes the common prefix. Fallback counts refer to the selector, whereas failure indicators refer to the downstream Cox fit.
