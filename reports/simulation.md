# Synthetic stress tests of follow-up review

**Synthetic data only.** No clinical records enter this experiment. These results describe the specified probability models. They cannot validate patient predictions.

Coverage minus random ranged from -0.0006 to +0.0106 across 26 train/test settings. The largest Monte Carlo standard error (MCSE) was 0.00359. 0 of 26 settings exceeded the planned 0.005 MCSE. A precise simulation mean need not imply a reliable gain in a single small study.

In the moderate linear setting, the average difference was +0.0106 with 60 candidates and +0.0011 with 200. With a rare high-risk subgroup, the corresponding differences were -0.0003 and -0.0002. 0 of 26 point estimates reached the [project plan’s provisional 0.02 margin](../PROJECT_PLAN.md). This comparison does not establish equivalence or clinical relevance.

## Main comparison

Each row uses 150 independent draws of a training pool and a fresh test population of 2,000 people per draw. Each policy sees identical features, the same initial random 20% of records and the same test cases. A review includes the full observed record and costs one even if censored. Each arm uses the same ridge Cox model (penalty 1.0) and training-pool standardization. Coverage greedily increases the average best Gaussian similarity to reviewed profiles.

The score averages strict-pair concordance at 40%, 60% and 80% of training reviews with weights ¼, ½ and ¼. A constant fallback gets half credit. Failure counts sum over these three fits in each draw. MCSE is the sample SD of the within-draw differences divided by the square root of the number of draws. Intervals quantify Monte Carlo error in the estimated mean (±1.96 MCSE). They omit model uncertainty about the real data-generating process. Rows share scenarios and some test samples.

| Setting | Pool size | Train → test | Censored train / test | Random | Coverage | Δ | MCSE | Approx. 95% MC interval | Failed fits R / C |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| crossing | 60 | source → source | 49.6% / 50.0% | 0.5897 | 0.5914 | +0.0017 | 0.00307 | [-0.0043, +0.0077] | 0 / 0 |
| crossing | 200 | source → source | 50.1% / 50.0% | 0.6126 | 0.6204 | +0.0078 | 0.00237 | [+0.0031, +0.0124] | 0 / 0 |
| enrichment | 60 | selected → selected | 52.8% / 52.9% | 0.6218 | 0.6255 | +0.0038 | 0.00235 | [-0.0008, +0.0084] | 0 / 0 |
| enrichment | 60 | selected → source | 52.8% / 70.0% | 0.6458 | 0.6512 | +0.0054 | 0.00279 | [-0.0001, +0.0108] | 0 / 0 |
| enrichment | 60 | source → selected | 70.4% / 52.9% | 0.6155 | 0.6214 | +0.0060 | 0.00283 | [+0.0004, +0.0115] | 3 / 1 |
| enrichment | 60 | source → source | 70.4% / 70.0% | 0.6384 | 0.6454 | +0.0071 | 0.00324 | [+0.0007, +0.0134] | 3 / 1 |
| enrichment | 200 | selected → selected | 53.2% / 52.9% | 0.6330 | 0.6358 | +0.0027 | 0.00072 | [+0.0013, +0.0042] | 0 / 0 |
| enrichment | 200 | selected → source | 53.2% / 70.1% | 0.6619 | 0.6649 | +0.0030 | 0.00078 | [+0.0014, +0.0045] | 0 / 0 |
| enrichment | 200 | source → selected | 70.4% / 52.9% | 0.6327 | 0.6358 | +0.0031 | 0.00098 | [+0.0012, +0.0051] | 0 / 0 |
| enrichment | 200 | source → source | 70.4% / 70.1% | 0.6612 | 0.6648 | +0.0036 | 0.00098 | [+0.0017, +0.0055] | 0 / 0 |
| heavy | 60 | source → source | 70.3% / 69.8% | 0.6355 | 0.6446 | +0.0091 | 0.00359 | [+0.0021, +0.0162] | 4 / 1 |
| heavy | 200 | source → source | 69.8% / 69.6% | 0.6603 | 0.6614 | +0.0011 | 0.00084 | [-0.0006, +0.0027] | 0 / 0 |
| interaction | 60 | source → source | 49.9% / 50.2% | 0.4992 | 0.4990 | -0.0002 | 0.00088 | [-0.0019, +0.0016] | 0 / 0 |
| interaction | 200 | source → source | 50.1% / 50.3% | 0.5006 | 0.5000 | -0.0006 | 0.00073 | [-0.0020, +0.0009] | 0 / 0 |
| light | 60 | source → source | 20.6% / 19.9% | 0.6466 | 0.6508 | +0.0042 | 0.00159 | [+0.0011, +0.0073] | 0 / 0 |
| light | 200 | source → source | 20.1% / 19.9% | 0.6540 | 0.6562 | +0.0021 | 0.00047 | [+0.0012, +0.0031] | 0 / 0 |
| linear | 60 | source → source | 50.4% / 50.1% | 0.6419 | 0.6525 | +0.0106 | 0.00277 | [+0.0052, +0.0160] | 0 / 0 |
| linear | 200 | source → source | 50.3% / 50.2% | 0.6587 | 0.6598 | +0.0011 | 0.00057 | [-0.0000, +0.0022] | 0 / 0 |
| null | 60 | source → source | 49.2% / 50.0% | 0.5000 | 0.5005 | +0.0005 | 0.00066 | [-0.0008, +0.0017] | 0 / 0 |
| null | 200 | source → source | 50.2% / 50.0% | 0.4996 | 0.5000 | +0.0004 | 0.00053 | [-0.0007, +0.0014] | 0 / 0 |
| rare | 60 | source → source | 50.7% / 50.4% | 0.6398 | 0.6395 | -0.0003 | 0.00184 | [-0.0039, +0.0033] | 0 / 0 |
| rare | 200 | source → source | 50.6% / 50.4% | 0.6518 | 0.6516 | -0.0002 | 0.00038 | [-0.0009, +0.0006] | 0 / 0 |
| selective | 60 | source → source | 50.0% / 49.9% | 0.6108 | 0.6168 | +0.0060 | 0.00320 | [-0.0003, +0.0123] | 0 / 0 |
| selective | 200 | source → source | 49.8% / 49.7% | 0.6334 | 0.6367 | +0.0033 | 0.00122 | [+0.0009, +0.0057] | 0 / 0 |
| strong | 60 | source → source | 50.5% / 50.2% | 0.7555 | 0.7587 | +0.0032 | 0.00120 | [+0.0008, +0.0055] | 0 / 0 |
| strong | 200 | source → source | 50.2% / 50.1% | 0.7592 | 0.7623 | +0.0031 | 0.00060 | [+0.0019, +0.0043] | 0 / 0 |

## Does the setting change the advantage of coverage?

Each entry subtracts Δ in the 50% censoring linear setting from Δ in the indicated setting. Positive values favor coverage more strongly there. The two simulation streams are independent, so the MCSE of each contrast is the square root of the sum of the squared MCSEs. The selective setting changes both censoring and event risk. These exploratory comparisons share a reference.

| Alternative setting | Change ± MCSE, n = 60 | Change ± MCSE, n = 200 |
|---|---:|---:|
| light | -0.0064 ± 0.0032 | +0.0010 ± 0.0007 |
| heavy | -0.0015 ± 0.0045 | -0.0000 ± 0.0010 |
| selective | -0.0046 ± 0.0042 | +0.0022 ± 0.0013 |
| rare | -0.0109 ± 0.0033 | -0.0013 ± 0.0007 |
| crossing | -0.0089 ± 0.0041 | +0.0067 ± 0.0024 |

## What changes under outcome enrichment?

The source follows the same linear model and 70% censoring target as the heavy setting. The selected sample retains each observed event and independently retains each censored record with probability 51/106, inspired by the [original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3074595/). Sampling continues until the required size. This deliberately simplified design does not reproduce the original trial or adjust its results.

For each draw, two independent training pools share a random permutation of row positions and are tested on the same two independent test cohorts. Changing the test population keeps fitted models fixed. Changing the training population keeps test individuals fixed. Entries give mean change ± one MCSE. Δ denotes coverage minus random. A shift in absolute concordance can occur even if Δ hardly changes.

| n | Change | Random | Coverage | Δ |
|---:|---|---:|---:|---:|
| 60 | Test only | -0.0229 ± 0.0014 | -0.0240 ± 0.0014 | -0.0011 ± 0.0007 |
| 60 | Training only | +0.0074 ± 0.0047 | +0.0057 ± 0.0037 | -0.0017 ± 0.0039 |
| 60 | Both | -0.0166 ± 0.0044 | -0.0199 ± 0.0035 | -0.0033 ± 0.0036 |
| 200 | Test only | -0.0285 ± 0.0014 | -0.0290 ± 0.0014 | -0.0004 ± 0.0003 |
| 200 | Training only | +0.0007 ± 0.0016 | +0.0001 ± 0.0012 | -0.0006 ± 0.0012 |
| 200 | Both | -0.0282 ± 0.0020 | -0.0290 ± 0.0017 | -0.0008 ± 0.0012 |

## Exploratory order-disagreement rule

First 100 draws per setting with 60 candidates. The comparison uses the same draws for both policies, 20 bootstrap models and mixing weight 0.25. Batches of up to two use paid outcomes only. Fall back to coverage if support is inadequate. The fallback fraction counts reviews between 20% and 80%. The change in membership counts records included by order and absent from coverage at 60% of the budget. A change in membership alone cannot show improved discrimination.

| Setting | Train → test | Order | Order − coverage ± MCSE | Fallback | Mean changed at 60% | Failed fits |
|---|---|---:|---:|---:|---:|---:|
| crossing | source → source | 0.5934 | +0.0067 ± 0.0028 | 5.3% | 6.9 | 0 |
| enrichment | selected → selected | 0.6238 | +0.0007 ± 0.0014 | 4.9% | 6.6 | 0 |
| enrichment | selected → source | 0.6492 | +0.0004 ± 0.0016 | 4.9% | 6.6 | 0 |
| enrichment | source → selected | 0.6185 | +0.0003 ± 0.0015 | 23.7% | 5.8 | 1 |
| enrichment | source → source | 0.6425 | +0.0008 ± 0.0020 | 23.7% | 5.8 | 1 |
| heavy | source → source | 0.6455 | -0.0020 ± 0.0021 | 26.2% | 5.7 | 0 |
| interaction | source → source | 0.4990 | -0.0001 ± 0.0007 | 3.1% | 6.7 | 0 |
| light | source → source | 0.6499 | -0.0017 ± 0.0008 | 0.0% | 6.8 | 0 |
| linear | source → source | 0.6538 | -0.0006 ± 0.0014 | 4.3% | 7.1 | 0 |
| null | source → source | 0.4998 | +0.0003 ± 0.0005 | 5.0% | 6.6 | 0 |
| rare | source → source | 0.6387 | +0.0001 ± 0.0013 | 4.6% | 6.6 | 0 |
| selective | source → source | 0.6167 | +0.0008 ± 0.0027 | 3.3% | 6.7 | 0 |
| strong | source → source | 0.7576 | +0.0004 ± 0.0007 | 4.7% | 7.2 | 0 |

Order minus coverage ranged from -0.0020 to +0.0067. 0 of 13 comparisons exceeded an MCSE of 0.005. The rule is exploratory. No utility weights were tuned on these draws.

## Generators and limits

The two observed features are standard Gaussian with correlation 0.7 before rare-group modification. Let the linear log hazard L = 0.9x₁ − 0.4x₂. Draw independent unit exponential clocks E and F. Event time is E exp(−L) and censor time is F/r unless modified below. Observe the earlier clock and whether the event occurred first. Estimate r once per setting from the desired quantile of the unit censor clock divided by event time in 100,000 independent pilot rows. The default censoring target is 50%. The CSV records r and realized fractions.

| Scenario | Modification |
|---|---|
| null, linear, strong | Use 0, L or 2L as log hazard. Under the null, expected concordance is 0.5. |
| interaction | Use x₁x₂ − 0.7. A linear Cox fit cannot represent this product. |
| selective | Add 0.6U to L and multiply F by exp(−0.6U − 0.8x₁), where U is an unobserved independent standard normal. Both event risk and censoring change. |
| light, heavy | Set the linear model censoring target to 20% or 70%. |
| enrichment | Cross source and selected training and test populations as described above. |
| rare | In a random 5% group add 3 to x₂ and 2 to the original L. Group membership is hidden. |
| crossing | Hazard exp(L) until time 0.5, then exp(−L). Use the remaining cumulative hazard clock after the switch. |

Rare and crossing are independent stress scenarios held out from rule design. They provide no external biological validation. The study uses two synthetic features and simplified observation mechanisms. It evaluates ranking among comparable observed pairs. Selective censoring can change which pairs count. This design does not evaluate clinical calibration, causal effects or confidence interval coverage for a bootstrap on real participants.

## Reproduction

Run `PYTHONPATH=src .venv/bin/python -m oncopredict.simulation` from the project root. [Per-draw results](../runs/simulation.csv) include the three concordances, weighted means, paired differences, failure counts and order diagnostics. Empty order fields indicate an unevaluated arm.

The seed is 43055 from [the protocol](../configs/protocol.json). Separate streams index scenario, pool size, replicate and draw purpose. The runner caps numerical thread pools at one. Use `--smoke` for a smaller check with separate output filenames.
