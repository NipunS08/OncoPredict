# Step 4 · Can OncoPredict learn from fewer follow-up records?

**14 December 2026 · Retrospective development study · No external outcome evaluation**

We selected records to represent the range of molecular profiles in the training pool. This strategy, called coverage, used **16 fewer records per training fold**. Its concordance was **0.7035** against **0.7011** with full review. The paired difference was **+0.0024** and the exploratory 95% interval was **−0.0585 to +0.0360**. The data leave open a loss larger than the provisional 0.020 tolerance. We cannot establish a reliable number of reviews saved.

At the same budget, coverage minus random was **+0.0206** (95% interval −0.0283 to +0.0620). The first comparison asks how much performance changes when fewer records are available. The second asks whether choosing particular records helps.

[Protocol](../docs/budget_protocol.md) · [Study settings](../configs/budget.json) · [Original experiment](RESULTS.md) · [Shared genes](COMPATIBILITY.md) · [Simulation](BUDGET_SIMULATION.md) · [Precision extension](BUDGET_PRECISION.md) · [Committee check](BUDGET_COMMITTEE.md)

![Paired change in concordance for four selection methods at 60% review under both gene references](budget_intervals.svg)

## The comparison

Each of 62 baseline participants in [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549) supplies a molecular profile. The outcomes are 21 recorded oral cancers and 41 censored follow-ups. Reviewing a record reveals the recorded time and event status and costs one, even when censored. Expression is assumed available for everyone. The [historical study](https://doi.org/10.1158/1940-6207.CAPR-10-0155) enriched the sample for future cases. All arrays had already undergone joint processing. The analysis inherits these limitations.

For every training pool the strategies first review the same nine randomly chosen records. They then review another 16 or 17. That is 25/41 or 26/42 records, a reduction of 39.0% or 38.1% by design. Evaluation still requires follow-up on all held-out participants. These counts exclude assay, recruitment and evaluation costs.

| Selection rule | How the next record is chosen |
|---|---|
| Random | Continue along the seeded shuffle. |
| Coverage | Maximize the increase in average similarity between each training profile and its nearest reviewed neighbour. This is the principal strategy. |
| Farthest-first | Choose the profile least similar to its nearest reviewed neighbour. An isolated outlier can dominate this criterion. |
| Order + coverage | A 20-member committee estimates how much models disagree about the ordering of event times. Discount by the chance of observing the ordering and mix this utility with coverage at 25% weight. Revert to coverage when there is insufficient support. |

Each method fits the same two-feature ridge Cox model with Efron ties. The two inputs are scores for E2F targets and inflammatory response. The original ranks use 19,036 genes. The sensitivity analysis uses the 11,879 genes fixed in Step 3. Availability of measurements in Taiwan informed that second list. Step 4 reads only the stored list and source study data. No Taiwan risk score or external clinical record enters this analysis.

Concordance measures how often the earlier observed event receives the higher ranking among comparable held-out pairs. A prediction tie gets half credit and equal follow-up times are excluded. A change of 0.020 corresponds to about two additional correct orderings per 100 comparable pairs. Those pairs share participants. This measure cannot tell an individual their cancer probability.

## Paired results at the 60% checkpoint

Differences are partial minus full and partial minus random at equal cost. Positive values favour the named method. Intervals come from paired patient resampling. The order heuristic uses fewer draws, so its interval endpoints are less precise.

| Gene list | Strategy | C at 60% | Change from full [95% interval] | Change from random [95% interval] | Draws |
|---|---|---:|---|---|---:|
| Original | Random | 0.6828 | −0.0182 [−0.0745 to +0.0196] | Reference | 1,000 |
| Original | Coverage | 0.7035 | +0.0024 [−0.0585 to +0.0360] | +0.0206 [−0.0283 to +0.0620] | 1,000 |
| Original | Farthest-first | 0.7091 | +0.0080 [−0.0610 to +0.0479] | +0.0262 [−0.0250 to +0.0683] | 1,000 |
| Original | Order + coverage | 0.6993 | −0.0018 [−0.0679 to +0.0397] | +0.0164 [−0.0341 to +0.0642] | 250 |
| Shared | Random | 0.6844 | −0.0234 [−0.0746 to +0.0148] | Reference | 1,000 |
| Shared | Coverage | 0.7070 | −0.0008 [−0.0562 to +0.0282] | +0.0226 [−0.0243 to +0.0652] | 1,000 |
| Shared | Farthest-first | 0.7129 | +0.0051 [−0.0516 to +0.0445] | +0.0285 [−0.0194 to +0.0682] | 1,000 |
| Shared | Order + coverage | 0.7059 | −0.0019 [−0.0609 to +0.0303] | +0.0215 [−0.0258 to +0.0639] | 250 |

On the original list, order minus coverage was −0.0042 [−0.0174 to +0.0096]. Farthest-first minus coverage was +0.0056 [−0.0350 to +0.0449]. The same people were used to explore several policies. Choosing the highest row as a new primary model would introduce selection bias.

After averaging the five starts in each partition, coverage minus full review ranged from −0.0207 to +0.0532. It was positive in 3, negative in 6 and tied in 1 of 10 partitions. These splits reuse participants and do not supply independent confidence intervals.

### How much loss could the data rule out?

The project plan suggested a tolerance of 0.020. It has no independent clinical or statistical endorsement. The 60% comparison was chosen with some point estimates already visible. The table asks whether the lower end of each paired 95% interval is strictly above the negative tolerance. A positive entry is an exploratory check only.

| Gene list | Strategy | Lower endpoint | 0.010 | 0.020 | 0.030 |
|---|---|---:|---:|---:|---:|
| Original | Random | −0.0745 | No | No | No |
| Original | Coverage | −0.0585 | No | No | No |
| Original | Farthest-first | −0.0610 | No | No | No |
| Original | Order + coverage | −0.0679 | No | No | No |
| Shared | Random | −0.0746 | No | No | No |
| Shared | Coverage | −0.0562 | No | No | No |
| Shared | Farthest-first | −0.0516 | No | No | No |
| Shared | Order + coverage | −0.0609 | No | No | No |

- Original full-review C was 0.7011 (95% interval 0.4793 to 0.8022). In 92/1000 draws, full C was at or below the 0.55 usefulness guard. The lower endpoint did not clear that guard.
- Shared full-review C was 0.7078 (95% interval 0.4882 to 0.8068). In 79/1000 draws, full C was at or below the 0.55 usefulness guard. The lower endpoint did not clear that guard.

### Does a result near full performance persist at higher budgets?

The crossing diagnostic seeks the first main checkpoint where C is within **absolute** distance 0.020 of full and remains there at all later checkpoints. For example, a close match at 40% followed by a larger deviation at 60% fails the 40% check. Weak full performance makes this diagnostic undefined. Every result remains in the signed comparison above.

| Gene list | Method | C40 | C60 | C80 | C100 | First sustained match | Draw counts at 40 / 60 / 80 / 100 / weak |
|---|---|---:|---:|---:|---:|---:|---|
| Original | Random | 0.6620 | 0.6828 | 0.6929 | 0.7011 | 60% | 16 / 213 / 441 / 238 / 92 |
| Original | Coverage | 0.6892 | 0.7035 | 0.7015 | 0.7011 | 40% | 108 / 457 / 213 / 130 / 92 |
| Original | Farthest-first | 0.7025 | 0.7091 | 0.7004 | 0.7011 | 40% | 122 / 401 / 235 / 150 / 92 |
| Original | Order + coverage | 0.6858 | 0.6993 | 0.7043 | 0.7011 | 40% | 60% resampled only |
| Shared | Random | 0.6663 | 0.6844 | 0.6980 | 0.7078 | 80% | 14 / 239 / 443 / 225 / 79 |
| Shared | Coverage | 0.7001 | 0.7070 | 0.7031 | 0.7078 | 40% | 80 / 510 / 190 / 141 / 79 |
| Shared | Farthest-first | 0.6985 | 0.7129 | 0.7046 | 0.7078 | 40% | 114 / 466 / 212 / 129 / 79 |
| Shared | Order + coverage | 0.6947 | 0.7059 | 0.7083 | 0.7078 | 40% | 60% resampled only |

On the original gene list, coverage met the sustained match criterion by 60% in 565 of 1,000 draws. Random review did so in 229. The denominators include weak full models, shown separately in the table. These frequencies describe resampling the same cohort. They cannot estimate the chance that a future study will succeed.

We inspected multiple budgets. This diagnostic does not supply a simultaneous confidence bound or a recommended minimum budget. The 5%, 10% and 20% checkpoints use the same records by design and are excluded from this search.

## Which records changed when the genes changed?

The first overlap includes the forced nine-record prefix. The second compares only the choices made after it. The last column measures how the partial-minus-full contrast changed when using the shared list, with both lists evaluated in each matched draw.

| Strategy | All reviewed | Beyond prefix | Identical sets | Shared minus original change [95% interval] |
|---|---:|---:|---:|---|
| Random | 100.0% | 100.0% | 150/150 | −0.0052 [−0.0206 to +0.0164] |
| Coverage | 83.6% | 74.6% | 0/150 | −0.0032 [−0.0297 to +0.0302] |
| Farthest-first | 84.8% | 76.5% | 0/150 | −0.0029 [−0.0288 to +0.0320] |
| Order + coverage | 85.5% | 77.6% | 0/150 | −0.0001 [−0.0275 to +0.0293] |

If the two sets of records after the shared start were selected independently at random, they would overlap by 50.5% on average. The actual random control is deliberately paired. Coverage and order chose exactly the same 60% set in 5/150 original and 2/150 shared comparisons.

## Where the methods struggled

Order fallback counts reviews made by coverage after the initial random prefix. A failed final fit instead gives all held-out patients a tied prediction. Such fits stay in the evaluation.

| Gene list | Order reviews reverting to coverage | Bootstrap fallback share for order | Failed fits at 60%, R / C / F / O | Largest failed-fit count at any main checkpoint | Folds without test pairs |
|---|---:|---:|---:|---:|---:|
| Original | 1,240/2,450 (50.6%) | 87.0% | 0 / 0 / 0 / 0 | 2/150 | 0/30 |
| Shared | 1,147/2,450 (46.8%) | 85.9% | 0 / 0 / 0 / 0 | 2/150 | 0/30 |

R, C, F and O denote random, coverage, farthest-first and order. A budget with over 25% failed fits or a design with over 10% unscorable folds would trigger the feasibility rule. Sparse events make the order method depend on coverage even when the final Cox model fits successfully.

In the [committee sensitivity test](BUDGET_COMMITTEE.md), requiring three distinct sampled people with events inside each committee fit changed 38/150 selected sets. The change in concordance was +0.000623. The main risk model always requires three distinct paid event patients.

## Stress tests with known data-generating mechanisms

Each row below uses 200 independent synthetic training pools of 42, each evaluated on 2,000 fresh test profiles. These are selected examples from the fixed simulation grid. The last column counts draws where coverage lost more than 0.020 relative to full review.

| Scenario | Full C | Coverage − full | Coverage − random | Order − coverage | Loss > 0.020 |
|---|---:|---:|---:|---:|---:|
| Null | 0.5007 | −0.0006 | −0.0013 | +0.0008 | 2.5% |
| Linear | 0.6498 | −0.0037 | +0.0063 | +0.0018 | 9.5% |
| Heavy | 0.6487 | −0.0073 | +0.0087 | +0.0001 | 15.5% |
| Rare | 0.6420 | −0.0044 | +0.0072 | +0.0018 | 8.5% |
| Selective | 0.6235 | −0.0089 | +0.0020 | +0.0026 | 17.0% |
| Crossing | 0.5879 | −0.0066 | +0.0115 | +0.0027 | 25.0% |

Under the null, matching a near-chance full model has little practical value. With crossing hazards a small mean loss can conceal frequent larger losses. The simulations estimate behaviour under the specified mechanisms. They supply no additional biological participants.

The [full grid](BUDGET_SIMULATION.md) includes 20 settings and 4,000 paired evaluations. 4 of 160 comparisons exceeded the 0.005 Monte Carlo standard error target. A [fixed additional block](BUDGET_PRECISION.md) of 200 draws for the 42-person enrichment scenario brought the maximum to 0.004997 across the updated grid. The extra simulations were chosen after examining precision. Both reports remain available.

## How uncertainty was estimated

Each strategy used ten event-stratified three-fold partitions and five initial permutations per fold. Feature scaling used the unlabelled training pool. The evaluator summed concordant and comparable pairs over held-out folds within each partition and start before averaging. No scores crossed fold boundaries. The audit checked 1,200 review trajectories, including all seven budgets.

Of 1,000 attempted paired patient draws, 1,000 were scorable. They averaged 39.46 distinct people and 13.43 distinct events. Copies stay together in one fold. A distinct patient is reviewed once. Multiplicity weights scaling, coverage, model fitting and held-out pairs. The first 250 draws also reran the more expensive order committee through 60% review. Its interval endpoints have more simulation noise.

The interval is the 2.5th to 97.5th percentile of within-draw differences. The bootstrap reselects records and refits models. Its smaller distinct training pools can distort performance and fallback rates. It does not correct outcome enrichment, joint array processing, limited censoring information or selection of the question after inspecting these data.

For the original coverage comparison, interval endpoints by cumulative draw count were 100 draws [−0.0578 to +0.0466], 500 draws [−0.0558 to +0.0388], 1,000 draws [−0.0585 to +0.0360].

## Decision and reproduction

**Keep coverage as the simple benchmark.** Continue reporting random review and farthest-first. The order committee has no established incremental benefit here. A new independent cohort with documented timing, a compatible assay and an independently justified tolerance would be needed to test whether the smaller budget is adequate. The [external eligibility decision](FOLLOWUP_AUDIT.md) remains unchanged.

From a prepared workspace run `make budget-verify` to recount the ledgers, rebuild the summaries and check deterministic refits. Run `make budget WORKERS=5` to regenerate the full experiment after Step 3. On a fresh checkout, use the [setup instructions](../README.md#reproduce-locally) and complete [Step 3](COMPATIBILITY.md) first. The local `runs/budget/` directory includes individual data and must remain private.

[Study runner](../src/oncopredict/budget.py) · [Resampling](../src/oncopredict/budget_resampling.py) · [Audit](../src/oncopredict/budget_audit.py) · [Tests](../tests/test_budget.py) · [Study history](../docs/status.md)
