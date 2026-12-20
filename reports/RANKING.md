# Step 18 · Does training on event order help?

**Synthetic study · 400 new draws · 12 matched conditions · Five models**

**Keep linear Cox as the reference.** With 38 of 62 records reviewed, Cox ranked future events correctly on average in 58.14% of test pairs. Direct linear ranking with equal weight per eligible event reached 58.04%. Its mean change was **−0.00097** in concordance (simultaneous 95% Monte Carlo interval **−0.00170 to −0.00025**). The comparison favours Cox by a small amount. The planned improvement was +0.005.

**The same change in training objective helped the small neural network.** Direct ranking gained +0.00215 over neural Cox (+0.00117 to +0.00313). It still trailed linear Cox by 0.00733. These findings apply to the fixed architecture, optimization settings and fictional data tested here. They leave open how other networks would perform.

[Protocol](../docs/ranking_protocol.md) · [Worked example and prior work](../docs/ranking_sources.md) · [All 11 comparisons](ranking_contrasts.csv) · [Learning curves](ranking_curves.csv)

## Same reviews, five ways to learn

For each draw, eight principal components were learned from 10,000 unlabelled fictional profiles. A separate training pool contained 62 profiles. Reviewing one released either an event time or the end of observation without an event. **A censored record cost one review too.** Every model received the same paid outcomes at a given checkpoint. We saved the fits before evaluating them on 2,000 separate test profiles in each condition.

A Cox loss compares the event with its whole risk set. Pairwise losses compare the event with one later observation at a time. Uniform weighting lets early events with many comparisons count more. Balancing gives every event with at least one later comparison the same total influence on the loss. The two neural models share the same eight hidden units, 80 parameters, initialization and 48 optimization steps. No settings were selected on these results.

| Model | Complete C | Change from linear Cox | Observed C |
| --- | ---: | ---: | ---: |
| Linear Cox | 0.58141 | Reference | 0.59067 |
| Linear, uniform pairs | 0.57761 | −0.00381 | 0.58656 |
| Linear, balanced events | 0.58044 | −0.00097 | 0.58977 |
| Neural Cox | 0.57193 | −0.00948 | 0.57990 |
| Neural, balanced events | 0.57409 | −0.00733 | 0.58203 |

The table uses **38 feature-only reviews**. The selector sees the pool's measurements and ignores outcomes when choosing the next record. C awards one point for ranking a pair correctly and half a point for a tie. Complete C uses all simulated event times. Observed C uses only pairs whose earlier follow-up ended in an observed event. This secondary difference for balanced versus Cox was −0.00090 (pointwise 95% interval −0.00147 to −0.00033). C measures ordering. It cannot tell someone their probability of developing cancer.

![Paired changes in concordance with individual thresholds and simultaneous intervals](ranking_ranking.svg)

## What passed the planned tests?

| Difference | Mean | Simultaneous 95% interval | Target | Target decision | Sign |
| --- | ---: | ---: | ---: | --- | --- |
| Balanced − Cox | −0.00097 | −0.00170 to −0.00025 | +0.00500 | below | negative |
| Balanced − uniform pairs | +0.00283 | +0.00091 to +0.00476 | +0.00000 | above | positive |
| Neural ranking − neural Cox | +0.00215 | +0.00117 to +0.00313 | +0.00000 | above | positive |
| Neural ranking − balanced | −0.00636 | −0.00811 to −0.00460 | +0.00000 | below | negative |
| Neural ranking − Cox | −0.00733 | −0.00897 to −0.00569 | +0.00500 | below | negative |
| Balanced − Cox, average over budgets | −0.00050 | −0.00104 to +0.00003 | +0.00000 | unclear | unclear |
| Balanced − Cox, pooled selection | −0.00091 | −0.00160 to −0.00021 | +0.00500 | below | negative |
| Change in gain, feature-only vs random | −0.00009 | −0.00078 to +0.00060 | +0.00000 | unclear | unclear |
| Balanced − balanced, random selection | +0.00708 | +0.00370 to +0.01046 | +0.00500 | unclear | positive |
| Balanced − balanced with all 62 | −0.00837 | −0.01047 to −0.00626 | −0.01000 | unclear | negative |
| Balanced − Cox with all 62 | −0.00953 | −0.01168 to −0.00737 | −0.01000 | unclear | negative |

Terms without “neural” refer to linear models. Unless specified, both sides use 38 feature-only reviews and complete event times. The pooled comparison applies the earlier [pooled selector](../docs/forecast_protocol.md) to both models. The interaction subtracts the balanced-minus-Cox gain under random selection from the gain under feature-only selection.

Each interval uses one paired average over 12 conditions per independent draw, with a Student critical value adjusted by Bonferroni across 11 comparisons. “Above” requires the whole interval above the target. “Below” requires the whole interval below it. “Unclear” includes the threshold. The last column compares the interval with zero, an independent question from clearing a stated target. Thresholds describe a simulation research goal. They have no clinical interpretation.

- **Weighting mattered.** Balanced linear ranking improved on uniform pairs by +0.00283. This only establishes an advantage within the two linear pair losses. The area difference against Cox across the seven budgets remains uncertain.
- **The neural comparison did not clear all three criteria.** Ranking helped within the network, while both comparisons against linear models favoured the linear models. The linear and neural models also use different penalties and optimizers, so this experiment cannot isolate network size as the cause.
- **Review savings remain unresolved.** Balanced ranking at 38 reviews gained +0.00708 over random selection, with a lower limit of +0.00370 against the +0.005 target. The lower limits against balanced ranking and Cox at all 62 reviews were −0.01047 and −0.01168. Both extend past the tolerated loss of 0.010. The interaction is unresolved too.

## How much information did the reviews buy?

| Reviews | Events | Anchors | Pairs | Constant / 4,800 | Cox | Uniform | Balanced | Neural Cox | Neural rank |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 1.00 | 0.74 | 1.5 | 4,460 | 0.50121 | 0.50116 | 0.50127 | 0.50121 | 0.50128 |
| 7 | 1.68 | 1.44 | 5.0 | 3,614 | 0.50902 | 0.50874 | 0.50946 | 0.50709 | 0.50744 |
| 13 | 3.13 | 2.92 | 19.0 | 1,918 | 0.53103 | 0.53009 | 0.53137 | 0.52583 | 0.52706 |
| 25 | 6.14 | 5.95 | 75.6 | 372 | 0.56637 | 0.56391 | 0.56624 | 0.55852 | 0.56016 |
| 38 | 9.26 | 9.07 | 175.3 | 52 | 0.58141 | 0.57761 | 0.58044 | 0.57193 | 0.57409 |
| 50 | 12.09 | 11.90 | 301.5 | 4 | 0.58725 | 0.58281 | 0.58612 | 0.57767 | 0.57986 |
| 62 | 14.87 | 14.68 | 460.6 | 2 | 0.58997 | 0.58487 | 0.58881 | 0.58005 | 0.58214 |

The first three budgets use common random prefixes. The intermediate rows use feature-only selection. The last uses all records. “Events” counts observed events, “anchors” counts events with at least one later record, and “pairs” counts known orderings. These are means over 4,800 matched draw and condition combinations at each budget. At 38 reviews, 175.3 pairs came from just **9.07 anchors** on average. The comparisons reuse records. Treating each comparison as an independent training example would overstate the information available.

Fewer than three events or no comparable pairs trigger a constant prediction for all five methods, with C = 0.5. The constant counts refer to subsets. These cases remain in every mean. At 38, balanced ranking beat Cox in 2,137 matched conditions, tied in 52 and lost in 2,611. These are descriptive counts. Statistical uncertainty uses 400 independent draws.

## What changed across conditions?

| Follow-up | Noise | Group | Events | Cox | Balanced | Balanced − Cox | Neural rank − neural Cox |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Original | off | off | 12.76 | 0.61461 | 0.61352 | −0.00109 | +0.00285 |
| Original | off | on | 13.55 | 0.61432 | 0.61339 | −0.00093 | +0.00354 |
| Original | on | off | 12.71 | 0.57890 | 0.57807 | −0.00084 | +0.00115 |
| Original | on | on | 13.46 | 0.57846 | 0.57798 | −0.00048 | +0.00163 |
| Short independent | off | off | 7.72 | 0.59620 | 0.59602 | −0.00018 | +0.00425 |
| Short independent | off | on | 8.43 | 0.59734 | 0.59670 | −0.00064 | +0.00370 |
| Short independent | on | off | 7.70 | 0.56653 | 0.56661 | +0.00008 | +0.00286 |
| Short independent | on | on | 8.34 | 0.56774 | 0.56767 | −0.00008 | +0.00277 |
| Short selective | off | off | 6.20 | 0.57786 | 0.57536 | −0.00250 | +0.00026 |
| Short selective | off | on | 6.95 | 0.58145 | 0.57906 | −0.00239 | +0.00108 |
| Short selective | on | off | 6.29 | 0.55041 | 0.54913 | −0.00128 | +0.00108 |
| Short selective | on | on | 6.98 | 0.55315 | 0.55179 | −0.00136 | +0.00065 |

These means are descriptive. Each row uses 38 feature-only reviews. Noise alters the measurements. The artificial group occurs with 5% probability when enabled and changes both measurements and event rates. Short selective follow-up depends on a latent risk factor. Short independent follow-up uses an independent clock with the same marginal distribution. The [generator specification](../docs/blend_protocol.md) defines all shifts. These are matched scenarios under one simulator, with no evidence about human subgroups.

## What this changes

Retain the simple benchmark and archive these draws for reporting. If pursuing neural models, use fresh evaluation draws and separate the effect of regularization from the training loss. Choose architecture settings on development draws only. A larger study of neural capacity should include an unchanged linear comparator and report how often sparse follow-up makes a model unusable.

The study reuses the earlier generator and gives equal weight to 12 designed conditions. The intervals measure Monte Carlo error under those assumptions. They cannot establish generalization to human cohorts, calibrated transformation risk or savings in clinical annotation. The [independent validation requirements](VALIDATION_READINESS.md) remain open. No biological records entered this experiment.

## Reproduction and audit

There were **62,400** reviewed subsets including **11,409** constant cases. Across five models that gives 254,955 supported fits, 57,045 constant predictions and 624,000 concordance values across the two endpoints. The existing linear Cox solver needed 19 retries on the same objective. All planned draws are included.

- `make ranking WORKERS=6` reruns the experiment, builds the report and verifies it. `make ranking-report` regenerates artifacts from local results.
- `make ranking-verify WORKERS=6` checks the [configuration](../configs/ranking.json), hashes, paid histories, training support and linear gradients. It rescores all saved models, refits draws 1, 100, 200, 300 and 400, and compares the exports byte for byte.
- `make ranking-audit` runs a [second calculation](../scripts/audit_ranking.py) from the [score ledger](ranking_results.csv) and [comparison table](ranking_contrasts.csv) using only Python's standard library.

The [learning curves](ranking_curves.csv) include both endpoints, Monte Carlo standard errors and training support. The [matched comparisons](ranking_paired.csv) give pointwise, unadjusted intervals against linear Cox at each checkpoint. The key `all` averages equally across conditions within a draw. `static` means feature-only selection, `prefix` means common initial reviews and `full` means all 62 records. In the score ledger `failed` denotes the planned constant fallback. The [analysis](../src/oncopredict/ranking_analysis.py) and [decision rules](../src/oncopredict/ranking_stats.py) are separate from [training](../src/oncopredict/ranking.py).
