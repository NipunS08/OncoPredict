# Step 19 · Can a small neural network improve on linear Cox?

**Keep linear Cox as the benchmark.** At 38 reviews, a model that added a neural correction to Cox achieved **0.57962** concordance on fresh simulations. Cox alone achieved **0.58015**. The paired change was **−0.00053** (simultaneous 95% Monte Carlo interval −0.00098 to −0.00008). The planned gain was +0.005. The estimated disadvantage is small and the evidence is specific to this simulator.

**Stronger regularization helped the original network.** On these same draws, the Step 18 architecture scored 0.57358. Increasing its weight penalty alone raised concordance by 0.00412. The selected hybrid gained 0.00604 over the original network. Both still ranked events less accurately than linear Cox.

[Protocol](../docs/step19_protocol.md) · [Mathematics and prior studies](../docs/step19_sources.md) · [Development choice](step19_selection.json) · [All comparisons](step19_contrasts.csv) · [Earlier benchmark](STEP18.md)

## What did the development stage choose?

We compared nine neural approaches and two fixed linear references. In 100 development draws at 38 reviews, the highest-scoring neural candidate was the **hybrid**. It first fits a ridge Cox model on paid follow-up, freezes its score and then learns an additive correction from two layers of four tanh units. We saved the selection and the hashes of its supporting files before the first evaluation draw.

We then fit all 11 methods on 400 new draws. The primary comparison kept the selected method fixed. Every method within a draw, condition and budget received the same records, selected using measurements alone. Each review revealed either an observed event time or the end of follow-up without an observed event. Both cost one review.

| Method | Development C | Evaluation C | Change from Cox | Observed C |
| --- | ---: | ---: | ---: | ---: |
| Linear Cox | 0.57805 | 0.58015 | Reference | 0.58964 |
| Linear, balanced ranking | 0.57684 | 0.57902 | −0.00113 | 0.58831 |
| Original network, eight units | 0.57295 | 0.57358 | −0.00657 | 0.58217 |
| Stronger penalty, eight units | 0.57581 | 0.57770 | −0.00245 | 0.58672 |
| Four units, lighter penalty | 0.57284 | 0.57383 | −0.00632 | 0.58240 |
| Four units, stronger penalty | 0.57515 | 0.57720 | −0.00295 | 0.58622 |
| Dropout, eight units | 0.57419 | 0.57515 | −0.00500 | 0.58387 |
| Early stopping, eight units | 0.56726 | 0.57057 | −0.00958 | 0.57895 |
| Two layers, four units each | 0.57339 | 0.57535 | −0.00480 | 0.58414 |
| **Hybrid, Cox plus two layers** | 0.57773 | 0.57962 | −0.00053 | 0.58891 |
| Three networks, stronger penalty | 0.57598 | 0.57787 | −0.00228 | 0.58690 |

Each draw used 10,000 unlabelled fictional source profiles to estimate eight standardized principal components, 62 training profiles and 2,000 separate test profiles. The 12 matched conditions cross follow-up length and selectivity, measurement noise and a simulated subgroup. [The generator](../docs/step15_protocol.md) defines all changes. The development and evaluation columns refer to different draws. Compare methods **within** a column. Step 18 estimates came from another set of draws.

Concordance (C) is the fraction of pairs ordered correctly, with half credit for a tie. Higher scores predict earlier events. Development and evaluation C use all simulated event times. The final column uses only orderable pairs from recorded evaluation follow-up. This secondary score changes the hybrid-minus-Cox difference to −0.00073. Neither score estimates an individual's probability of developing cancer.

![Paired model performance differences, with simultaneous Monte Carlo intervals](step19_comparisons.svg)

## Which changes helped?

- **Weight penalty.** Moving from 0.02 to 0.10 improved the eight-unit model by +0.00412. A 20% dropout rate also helped the original network (+0.00158). These were separate changes.
- **Width and depth.** Halving the width had an uncertain effect under the lighter penalty and reduced performance under the stronger one. Adding the second layer to the strongly penalized four-unit model changed C by −0.00186.
- **Linear contribution.** Giving the two-layer model an existing Cox score improved its performance by +0.00427. The reverse question matters most here. Starting with Cox, did the neural correction help? The primary result favours Cox alone.
- **Stopping and averaging.** The specified early-stopping rule lost 0.00300 compared with the original network. The gain from averaging three strongly penalized networks over using one remains uncertain.
- **Review budget.** The hybrid at 38 reviews trailed Cox at 62 by 0.01173. The interval crosses the allowed loss of 0.010, so we cannot claim that 24 reviews were saved within the planned tolerance.

| Comparison | Mean change | Simultaneous 95% interval | Target | Decision |
| --- | ---: | ---: | ---: | --- |
| Hybrid − linear Cox | −0.00053 | −0.00098 to −0.00008 | +0.00500 | below |
| Hybrid − original network | +0.00604 | +0.00466 to +0.00742 | +0.00000 | above |
| Hybrid − linear ranking | +0.00060 | −0.00006 to +0.00126 | +0.00000 | unclear |
| Hybrid − Cox, average over budgets | −0.00049 | −0.00082 to −0.00017 | +0.00000 | below |
| Stronger penalty − original | +0.00412 | +0.00325 to +0.00499 | +0.00000 | above |
| Four units − eight, lighter penalty | +0.00025 | −0.00048 to +0.00098 | +0.00000 | unclear |
| Four units − eight, stronger penalty | −0.00050 | −0.00081 to −0.00018 | +0.00000 | below |
| Dropout − original | +0.00158 | +0.00109 to +0.00206 | +0.00000 | above |
| Early stopping − original | −0.00300 | −0.00543 to −0.00058 | +0.00000 | below |
| Two layers − one, four units | −0.00186 | −0.00261 to −0.00110 | +0.00000 | below |
| Hybrid − two layers alone | +0.00427 | +0.00316 to +0.00538 | +0.00000 | above |
| Three networks − one, strong penalty | +0.00017 | −0.00002 to +0.00036 | +0.00000 | unclear |
| Hybrid at 38 − Cox at 62 | −0.01173 | −0.01400 to −0.00946 | −0.01000 | unclear |

Each row uses complete simulated times and 38 reviews unless specified. First subtract within matched conditions, then average the 12 differences within each draw. The interval uses the standard deviation of 400 independent draw means divided by 20, with a Student critical value adjusted across all 13 comparisons. The area comparison averages trapezoids over actual review counts from 4 to 62. “Above” and “below” require the entire interval on that side of the target. “Unclear” includes the target. A negative target allows a limited loss.

Advancing a replacement required the primary, area, original-network and linear-ranking comparisons to clear their targets together. Only the comparison with the original network passed among those four. The procedure fixes the selected network in advance. It leaves uncertainty about repeating the development search itself unmeasured.

## How many recorded events supported training?

![Early stopping feasibility and model changes against Cox across the seven review budgets](step19_support.svg)

| Reviews | Mean events | Constant | No split | Usable split | Shorter fit | Cox | Original | Hybrid |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.93 | 4,518 | 282 | 0 | 0 | 0.50108 | 0.50066 | 0.50087 |
| 7 | 1.65 | 3,632 | 1,006 | 162 | 110 | 0.51064 | 0.50951 | 0.51031 |
| 13 | 3.10 | 1,966 | 1,654 | 1,180 | 928 | 0.53140 | 0.52766 | 0.53060 |
| 25 | 6.16 | 447 | 1,260 | 3,093 | 2,622 | 0.56486 | 0.55917 | 0.56420 |
| 38 | 9.39 | 80 | 627 | 4,093 | 3,543 | 0.58015 | 0.57358 | 0.57962 |
| 50 | 12.27 | 14 | 305 | 4,481 | 3,962 | 0.58742 | 0.58037 | 0.58710 |
| 62 | 15.01 | 0 | 144 | 4,656 | 4,264 | 0.59135 | 0.58510 | 0.59122 |

Each row includes all 4,800 matched subsets at that budget. The constant, no-split and usable-split columns partition the row. Fewer than three events or no comparable pair gave a constant prediction with C = 0.5 for every model. A supported fit with an unusable validation split received all 48 training updates. “Shorter fit” counts the usable splits that chose fewer than 48 updates.

At 38 reviews we reserved 10 paid records for validation and used 28 to fit the internal model. Of 4,093 usable splits, 2,158 chose the first checkpoint after eight updates. The chosen duration was then applied to all 38 records. Sparse validation outcomes may make the checkpoint choice noisy. This experiment alone cannot identify the cause of the loss. [Full checkpoint counts](step19_stopping.csv)

### Holding the review count at 38

| Events | Subsets | Distinct draws | Usable split | Cox | Original | Stronger penalty | Hybrid | Hybrid − Cox |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0–2 | 80 | 37 | 0 | 0.50000 | 0.50000 | 0.50000 | 0.50000 | +0.00000 |
| 3–5 | 710 | 215 | 329 | 0.55998 | 0.55636 | 0.55741 | 0.55941 | −0.00057 |
| 6–9 | 1,868 | 381 | 1,649 | 0.57666 | 0.57007 | 0.57401 | 0.57604 | −0.00062 |
| 10–14 | 1,572 | 377 | 1,548 | 0.59077 | 0.58304 | 0.58844 | 0.59027 | −0.00050 |
| 15+ | 570 | 196 | 567 | 0.59870 | 0.59077 | 0.59637 | 0.59834 | −0.00036 |

A draw can contribute to several rows through different follow-up conditions. These are descriptive means conditional on an observed outcome count. Follow-up, measurement quality and the underlying risk distribution can all affect the rows. They do not establish a causal threshold for how many events a neural model needs. [All models by event count](step19_events.csv)

## Which rankings did the neural correction change?

This **exploratory analysis** was added after inspecting the main results. We counted every complete test pair whose order changed between Cox and the selected hybrid at 38 reviews. Across the matched tests, the correction changed **2.85%** of the orders. Among those changes, **49.07%** fixed an error and **50.93%** introduced one. That small imbalance explains the negative mean difference.

Per 10,000 test pairs, about 139.7 errors were corrected and 145.0 were introduced. The counts reuse profiles many times. The primary interval still uses 400 draws. At the level of entire draw-condition comparisons, the hybrid won 2,225, tied 87 and lost 2,488. [Reversal counts](step19_reversals.csv) · [Derivation](../docs/step19_sources.md#reading-the-exploratory-reversal-count)

## Implications for OncoPredict

Keep linear Cox as the reference. Retain the stronger-penalty network as a comparison for later transfer experiments. Before considering a biological encoder, establish that its input representation is compatible with the source assay and that its pretraining data can be checked for overlap. Use fresh evaluation data for future choices. These draws are reserved for reporting.

The findings describe one synthetic generator and one fixed selection policy. Complete event times are available by construction, including in the separate development comparisons. The results cannot establish performance on people, review savings in real cohorts, calibrated cancer risk or individual-cell transformation. [Independent biological validation](VALIDATION_READINESS.md) remains open.

## Reproducibility

The [configuration](../configs/step19.json) and local protocol were fixed before development. No public registration took place. The linear Cox solver retried 1 fit in development and 13 in evaluation, always using the same objective. The ledgers retain every planned draw, including constant cases.

- `make step19 WORKERS=6` runs development, locks the choice, runs evaluation and generates and verifies all exports. Use `make step19-report` to rebuild from the saved archives.
- `make step19-verify WORKERS=6` checks input and archive hashes, replays paid histories, verifies the linear gradients and stopping decisions, rescores both stages and fully refits three development draws and five evaluation draws.
- `make step19-audit` uses a [separate standard-library calculation](../scripts/audit_step19.py) to recover the selection and all 13 contrasts from the [development](step19_development.csv), [evaluation](step19_results.csv) and [comparison](step19_contrasts.csv) tables.

[Learning curves by condition](step19_curves.csv) · [Network code](../src/oncopredict/step19_net.py) · [Two-stage fitting](../src/oncopredict/step19.py) · [Statistics](../src/oncopredict/step19_stats.py) · [Verification](../src/oncopredict/step19_verify.py)

In the tables, `all` averages conditions within a draw. `truth` means complete event times and `observed` uses recorded follow-up. `failed` marks the constant fallback, `eligible` marks a usable internal split, and `epochs` is the selected full-data training duration, zero for constant cases. In the model keys `residual` means the hybrid.
