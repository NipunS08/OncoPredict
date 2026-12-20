# Precision check for the 42-person enrichment simulation

**Exploratory extension.** [Original simulation](BUDGET_SIMULATION.md) · [Development study](BUDGET.md) · [Original protocol](../docs/budget_protocol.md)

The largest Monte Carlo standard error (MCSE) among these 32 paired contrasts changed from **0.005504** to **0.003694**. The count exceeding 0.005 changed from **4** to **0**.

We chose this setting after the original precision check. All four estimates exceeding the target used the underlying source population for both training and testing. We then fixed one additional block of 200 draws for all four combinations of training and test populations. We did not tune on point estimates, stop early or add further blocks based on the updated results.

Each draw uses two independently sampled training pools of 42 and two independent test cohorts of 2,000. The source targets 70% censoring. The selected population preferentially includes events. The same two test cohorts score both training pools. Initial random reviews, model settings, fallback rules and test subjects remain paired across methods. Each partial policy buys 26 records including the shared first nine. Full review buys 42.

## Change in paired estimates

Higher concordance favors the first method in each difference. All policies except full use the 60% checkpoint. MCSE is the sample SD of paired differences divided by the square root of the draw count. The first 200 draws are part of the combined 400. The two columns therefore share data, as do comparisons using the same training or test cohort.

### Source training → source test

Mean full-review C changed from 0.64085 to 0.64048.

| Contrast | Mean, 200 | MCSE, 200 | Mean, 400 | MCSE, 400 |
|---|---:|---:|---:|---:|
| Random − Full | -0.02597 | 0.005347 | -0.02327 | 0.003558 |
| Coverage − Full | -0.00700 | 0.003557 | -0.00966 | 0.002589 |
| Farthest first − Full | -0.00464 | 0.002941 | -0.00868 | 0.002317 |
| Order − Full | -0.00524 | 0.002804 | -0.00700 | 0.002303 |
| Coverage − Random | +0.01897 | 0.005195 | +0.01361 | 0.003515 |
| Farthest first − Random | +0.02133 | 0.005504 | +0.01459 | 0.003694 |
| Order − Random | +0.02073 | 0.005125 | +0.01627 | 0.003689 |
| Order − Coverage | +0.00176 | 0.002485 | +0.00266 | 0.002078 |

### Source training → selected test

Mean full-review C changed from 0.61894 to 0.61908.

| Contrast | Mean, 200 | MCSE, 200 | Mean, 400 | MCSE, 400 |
|---|---:|---:|---:|---:|
| Random − Full | -0.02265 | 0.004544 | -0.01991 | 0.003024 |
| Coverage − Full | -0.00543 | 0.003041 | -0.00798 | 0.002198 |
| Farthest first − Full | -0.00378 | 0.002565 | -0.00736 | 0.001979 |
| Order − Full | -0.00479 | 0.002412 | -0.00589 | 0.001947 |
| Coverage − Random | +0.01722 | 0.004448 | +0.01193 | 0.003046 |
| Farthest first − Random | +0.01886 | 0.004706 | +0.01255 | 0.003193 |
| Order − Random | +0.01786 | 0.004371 | +0.01402 | 0.003208 |
| Order − Coverage | +0.00064 | 0.002123 | +0.00209 | 0.001800 |

### Selected training → source test

Mean full-review C changed from 0.64673 to 0.64632.

| Contrast | Mean, 200 | MCSE, 200 | Mean, 400 | MCSE, 400 |
|---|---:|---:|---:|---:|
| Random − Full | -0.01609 | 0.003675 | -0.01186 | 0.002414 |
| Coverage − Full | -0.00982 | 0.002689 | -0.00783 | 0.002142 |
| Farthest first − Full | -0.00779 | 0.002560 | -0.00692 | 0.001921 |
| Order − Full | -0.00837 | 0.002250 | -0.00743 | 0.001934 |
| Coverage − Random | +0.00627 | 0.003952 | +0.00402 | 0.002622 |
| Farthest first − Random | +0.00831 | 0.003768 | +0.00494 | 0.002478 |
| Order − Random | +0.00772 | 0.003711 | +0.00443 | 0.002463 |
| Order − Coverage | +0.00145 | 0.002132 | +0.00041 | 0.001318 |

### Selected training → selected test

Mean full-review C changed from 0.62472 to 0.62480.

| Contrast | Mean, 200 | MCSE, 200 | Mean, 400 | MCSE, 400 |
|---|---:|---:|---:|---:|
| Random − Full | -0.01355 | 0.003183 | -0.01005 | 0.002067 |
| Coverage − Full | -0.00880 | 0.002334 | -0.00705 | 0.001833 |
| Farthest first − Full | -0.00676 | 0.002188 | -0.00579 | 0.001617 |
| Order − Full | -0.00762 | 0.002029 | -0.00685 | 0.001701 |
| Coverage − Random | +0.00475 | 0.003409 | +0.00300 | 0.002266 |
| Farthest first − Random | +0.00679 | 0.003254 | +0.00426 | 0.002145 |
| Order − Random | +0.00593 | 0.003229 | +0.00321 | 0.002169 |
| Order − Coverage | +0.00118 | 0.001817 | +0.00021 | 0.001139 |

## Scope and reproduction

Taking the 32 combined estimates here together with the 128 unchanged original estimates gives a maximum MCSE of 0.004997. In this mixed-size summary, 0 of 160 contrasts exceed the precision target. The original analysis remains unchanged. Greater simulation precision only narrows error about the chosen generators. It cannot strengthen clinical evidence or establish a review saving.

The [original rows](../runs/budget/simulation.csv) use replicate indices 0–199. The [additional rows](../runs/budget/precision.csv) continue the same seed 43055, stream family 4, scenario and pool size with indices 200–399. See the [summary and hashes](../runs/budget/precision.json). Run `PYTHONPATH=src .venv/bin/python -m oncopredict.budget_precision` with the original simulation outputs in place. Append `--verify` to check the tables and repeat the first and last added draws offline.
