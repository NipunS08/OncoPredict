# Step 7 · Do the development intervals describe repeated training?

**14 December 2026 · Synthetic study · No patient observations or external scores**

[Step 7 conclusions](STATISTICAL_VALIDATION.md) · [Local protocol](../docs/intervals_protocol.md) · [Methods references](../docs/statistical_sources.md) · [Test sample planning](VALIDATION_SIZE.md)

The nominal 95% percentile intervals included their targets at a rate of **100.0% in each of the eight comparisons**. The average bootstrap standard deviation was **1.33 to 2.17 times** the observed standard deviation over fresh experiments. Inspect both the frequency and width of the intervals before judging them.

## Which quantities are being estimated?

- **G** is the change in concordance from choosing records by molecular coverage instead of randomly, using ¼, ½ and ¼ weights on the 40%, 60% and 80% budgets. Positive values favour coverage.
- **D** is concordance with coverage at 60% minus full-review concordance. Negative values favour full review. A value below −0.020 means an observed loss greater than two correct rankings per 100 comparable pairs.

Here the target for each contrast is the average result of repeating the specified development study on fresh, scorable cohorts. All four settings use two correlated normal inputs. The no-signal setting has independent clocks. The independent setting adds a linear log hazard. Selective censoring shares an unobserved factor with the event clock. Enrichment retains all observed cases, samples censored records and rounds times, so two effects change together.

Each cohort has 62 people. The procedure reuses the ten three-fold partition seeds, five matched starts, training-only standardization, common 20% prefix, ridge Cox fits and within-fold concordance of the [original analysis](RESULTS.md). A failed fit contributes tied scores. No split or start is counted as a separate patient cohort.

![Inclusion and variation for each setting and contrast](intervals_coverage.svg)

## Interval inclusion

The null targets are exactly zero. Other targets use 4,096 separate development cohorts per setting. Each row then evaluates 160 fresh experiments with 1,000 participant bootstrap attempts apiece. Each resample repeats selection and fitting. A miss below means the entire interval falls below the target. The binomial limits quantify Monte Carlo uncertainty conditional on the reference. The two contrasts share experiments.

| Setting | Contrast | Target | Hits / evaluable | Inclusion | Exact 95% limits | Below / above | Mean width |
|---|---|---:|---:|---:|---:|---:|---:|
| No signal | G | 0.0000 | 160/160 | 100.00% | 97.72%–100.00% | 0 / 0 | 0.0956 |
| No signal | D | 0.0000 | 160/160 | 100.00% | 97.72%–100.00% | 0 / 0 | 0.1380 |
| Independent | G | +0.0093 | 160/160 | 100.00% | 97.72%–100.00% | 0 / 0 | 0.0895 |
| Independent | D | −0.0087 | 160/160 | 100.00% | 97.72%–100.00% | 0 / 0 | 0.1402 |
| Selective | G | +0.0070 | 160/160 | 100.00% | 97.72%–100.00% | 0 / 0 | 0.0941 |
| Selective | D | −0.0090 | 160/160 | 100.00% | 97.72%–100.00% | 0 / 0 | 0.1461 |
| Enriched + ties | G | +0.0083 | 160/160 | 100.00% | 97.72%–100.00% | 0 / 0 | 0.0857 |
| Enriched + ties | D | −0.0083 | 160/160 | 100.00% | 97.72%–100.00% | 0 / 0 | 0.1163 |

A high inclusion frequency may reflect wide intervals. The exact limits quantify error in the estimated frequency, not uncertainty about a patient. The study was exploratory. We did not select a replacement interval based on these results.

## Spread and centering

Fresh SD measures variation across outer estimates. Boot SD is the mean of the within-experiment resampling SDs. The ratio divides the latter by the former. Shift is the mean resampled estimate minus its original cohort estimate. A shift measures a recentering of the bootstrap distribution. It does not establish bias against the true target.

| Setting | Contrast | Outer mean | Fresh SD | Boot SD | Ratio | Shift | Reference MC SE |
|---|---|---:|---:|---:|---:|---:|---:|
| No signal | G | −0.0011 | 0.0181 | 0.0244 | 1.35 | +0.0014 | 0.00000 |
| No signal | D | +0.0002 | 0.0259 | 0.0345 | 1.33 | −0.0003 | 0.00000 |
| Independent | G | +0.0097 | 0.0146 | 0.0223 | 1.53 | −0.0012 | 0.00022 |
| Independent | D | −0.0066 | 0.0163 | 0.0353 | 2.17 | −0.0126 | 0.00028 |
| Selective | G | +0.0084 | 0.0173 | 0.0238 | 1.38 | −0.0031 | 0.00025 |
| Selective | D | −0.0075 | 0.0246 | 0.0366 | 1.49 | −0.0030 | 0.00036 |
| Enriched + ties | G | +0.0082 | 0.0129 | 0.0214 | 1.66 | −0.0010 | 0.00021 |
| Enriched + ties | D | −0.0071 | 0.0141 | 0.0290 | 2.05 | −0.0085 | 0.00027 |

## Sensitivity to resampling choices

Compare percentile inclusion after 199 attempts with all 1,000. The basic interval reflects the percentile endpoints around the original estimate. The final two counts check how many full percentile intervals include a target shifted down or up by 1.96 reference Monte Carlo SE. For the null this leaves the exact zero target unchanged. This check cannot capture every source of simulation or modelling uncertainty.

| Setting | Contrast | First 199 | All 1,000 | Basic | Lower / upper target hits |
|---|---|---:|---:|---:|---:|
| No signal | G | 160/160 | 160/160 | 139/160 | 160 / 160 |
| No signal | D | 160/160 | 160/160 | 138/160 | 160 / 160 |
| Independent | G | 160/160 | 160/160 | 151/160 | 160 / 160 |
| Independent | D | 160/160 | 160/160 | 143/160 | 160 / 160 |
| Selective | G | 160/160 | 160/160 | 142/160 | 160 / 160 |
| Selective | D | 160/160 | 160/160 | 143/160 | 160 / 160 |
| Enriched + ties | G | 160/160 | 160/160 | 151/160 | 160 / 160 |
| Enriched + ties | D | 160/160 | 160/160 | 152/160 | 160 / 160 |

### Did the intervals resolve either practical question?

This descriptive check was added after examining partial simulations. It counts percentile lower endpoints above zero for the gain G and above −0.020 for D. These are illustrative thresholds only. A useful full model is a separate requirement. Neither count establishes power, clinical acceptability or savings.

| Setting | Lower G above 0 | Lower D above −0.020 |
|---|---:|---:|
| No signal | 0/160 | 0/160 |
| Independent | 0/160 | 0/160 |
| Selective | 0/160 | 0/160 |
| Enriched + ties | 0/160 | 0/160 |

## Support, resampling and fit failures

A draw with fewer than three distinct people of either status or a partition with no usable pair is unsupported. All resamples charge once per distinct profile. Copies stay in the same fold and weight training and pair counts. If a resample changes the number of distinct profiles it changes the selection problem. We report the fallback fraction of all six partial-budget fits separately from full-review fits. The paired numbers are the original outer rate followed by the bootstrap rate among supported runs.

| Setting | Outer supported | Unsupported draws / attempts | Distinct people | Distinct events | Partial fallback | Full fallback |
|---|---:|---:|---:|---:|---:|---:|
| No signal | 160/160 | 18/160,000 | 39.38 | 13.38 | 1.054% / 8.371% | 0.000% / 0.079% |
| Independent | 160/160 | 53/160,000 | 39.36 | 11.80 | 2.360% / 12.974% | 0.000% / 0.280% |
| Selective | 160/160 | 4/160,000 | 39.38 | 12.14 | 1.782% / 11.582% | 0.000% / 0.071% |
| Enriched + ties | 160/160 | 3/160,000 | 39.38 | 13.32 | 0.940% / 8.157% | 0.000% / 0.021% |

## What happens as the development sample grows?

Each row uses independently generated cohorts of the stated total size. The 62-person rows are the reference simulations above. Each larger row uses 400 new cohorts. C60 is the coverage score. Parentheses give Monte Carlo SE of the mean. The final column counts observed D below −0.020. That frequency includes training and held-out sampling variability. It cannot quantify the chance of true harm in a future population.

| Setting | N | Training N | Supported | Mean events | Full C | C60 | G (SE) | D (SE) | Loss > 0.020 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| No signal | 62 | 41–42 | 4,096/4,096 | 20.9 | 0.5009 | 0.5008 | 0.0000 (0.00028) | −0.0001 (0.00041) | 19.9% |
| No signal | 124 | 82–83 | 400/400 | 42.1 | 0.4997 | 0.4988 | −0.0004 (0.00065) | −0.0009 (0.00094) | 14.2% |
| No signal | 248 | 165–166 | 400/400 | 84.7 | 0.4998 | 0.4992 | +0.0004 (0.00044) | −0.0006 (0.00066) | 7.5% |
| Independent | 62 | 41–42 | 4,096/4,096 | 18.5 | 0.6468 | 0.6380 | +0.0093 (0.00022) | −0.0087 (0.00028) | 19.4% |
| Independent | 124 | 82–83 | 400/400 | 37.6 | 0.6601 | 0.6581 | +0.0060 (0.00031) | −0.0020 (0.00036) | 2.0% |
| Independent | 248 | 165–166 | 400/400 | 75.4 | 0.6611 | 0.6621 | +0.0035 (0.00017) | +0.0011 (0.00017) | 0.0% |
| Selective | 62 | 41–42 | 4,096/4,096 | 18.6 | 0.6016 | 0.5926 | +0.0070 (0.00025) | −0.0090 (0.00036) | 25.3% |
| Selective | 124 | 82–83 | 400/400 | 37.0 | 0.6194 | 0.6130 | +0.0065 (0.00050) | −0.0064 (0.00057) | 11.8% |
| Selective | 248 | 165–166 | 400/400 | 74.6 | 0.6318 | 0.6302 | +0.0053 (0.00021) | −0.0016 (0.00026) | 0.5% |
| Enriched + ties | 62 | 41–42 | 4,096/4,096 | 21.0 | 0.6302 | 0.6219 | +0.0083 (0.00021) | −0.0083 (0.00027) | 18.8% |
| Enriched + ties | 124 | 82–83 | 400/400 | 42.0 | 0.6387 | 0.6354 | +0.0057 (0.00034) | −0.0033 (0.00040) | 3.5% |
| Enriched + ties | 248 | 165–166 | 400/400 | 83.9 | 0.6410 | 0.6415 | +0.0031 (0.00016) | +0.0005 (0.00016) | 0.0% |

As training size changes, both the comparison and its spread can change. The table below gives SD over fresh studies and Monte Carlo SE for the estimated loss frequency, in percentage points. These are separate from the standard errors of the means above.

| Setting | G SD at 62 / 124 / 248 | D SD at 62 / 124 / 248 | Loss frequency SE at 62 / 124 / 248 |
|---|---:|---:|---:|
| No signal | 0.0179 / 0.0129 / 0.0087 | 0.0265 / 0.0188 / 0.0132 | 0.62 / 1.75 / 1.32 |
| Independent | 0.0142 / 0.0063 / 0.0035 | 0.0180 / 0.0073 / 0.0035 | 0.62 / 0.70 / 0.00 |
| Selective | 0.0161 / 0.0099 / 0.0042 | 0.0227 / 0.0114 / 0.0052 | 0.68 / 1.61 / 0.35 |
| Enriched + ties | 0.0135 / 0.0068 / 0.0033 | 0.0170 / 0.0080 / 0.0033 | 0.61 / 0.92 / 0.00 |

## Numerical sensitivity

When gains differ by no more than 10⁻¹², the simulation selects the first candidate in the common random order within that distance of the maximum. This makes algebraic ties reproducible across arithmetic implementations. The previous studies retain their existing strict maximum. Two checks quantify the difference. In the first, the same compiled evaluator uses strict selection for every outer cohort. In the second, the original Python implementation repeats the first five cohorts per setting. A change counts if either contrast moves by more than 10⁻¹².

| Setting | Comparison | Changed / checked | Mean absolute shift G / D | Maximum absolute shift G / D |
|---|---|---:|---:|---:|
| No signal | Strict compiled | 160/160 | 0.001297 / 0.001862 | 0.007815 / 0.008168 |
| No signal | Original Python | 5/5 | 0.001251 / 0.002416 | 0.004152 / 0.005049 |
| Independent | Strict compiled | 160/160 | 0.000933 / 0.001392 | 0.005476 / 0.009488 |
| Independent | Original Python | 5/5 | 0.000464 / 0.000541 | 0.000761 / 0.001055 |
| Selective | Strict compiled | 160/160 | 0.001191 / 0.001775 | 0.008212 / 0.007519 |
| Selective | Original Python | 5/5 | 0.000561 / 0.001004 | 0.001167 / 0.001805 |
| Enriched + ties | Strict compiled | 160/160 | 0.000881 / 0.001247 | 0.004478 / 0.007611 |
| Enriched + ties | Original Python | 5/5 | 0.001047 / 0.001380 | 0.002207 / 0.002433 |

## Reproduction

The [estimator](../src/oncopredict/intervals_engine.cpp) uses the [original Python folds and permutations](../src/oncopredict/intervals_engine.py). The [driver](../src/oncopredict/intervals.py) records generated data summaries and digests. The [audit](../src/oncopredict/intervals_analysis.py) checks pairing, attempt counts, support, arithmetic and deterministic refits. The [parity tests](../tests/test_intervals_parity.py) independently reconstruct predictions with Python, including weighted ties and constant-score failures.

Run `make intervals-development` to regenerate this study, or `make intervals-report` to rebuild this report from the local blocks. Run `make intervals-verify` to check both Step 7 studies after both have completed. The repeated folds, settings and Monte Carlo intervals provide no independent biological validation.
