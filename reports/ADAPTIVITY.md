# Step 12 · When does using earlier outcomes help select the next record?

**15 December 2026 · Synthetic survival study**  
[Protocol](../docs/adaptivity_protocol.md) · [Methods and sources](../docs/adaptivity_sources.md) · [All scores](adaptivity_results.csv) · [Paired comparisons](adaptivity_contrasts.csv) · [Supplementary control](../docs/adaptivity_followup.md)

**Use the feature-only selector as the default in the next simulation.** At the same 38-review budget it had the higher mean ranking score in all eight conditions. The adaptive rule fell clearly behind in the four conditions with short, selective follow-up. The other four differences remain uncertain around zero. All eight simultaneous upper bounds were below the preset gain of +0.005.

In [Step 11](ACTIVE.md), choosing records adaptively improved on random review. Here the feature-only rule also beat random review on average in every condition. The important comparison for deciding whether earlier outcomes help guide selection is adaptive against feature-only. **Full review still had the highest mean score in all eight conditions.** These simulations give no assurance that 38 reviews can replace 62.

![Adaptive minus feature-only concordance per thousand test pairs in all eight conditions](adaptivity_contrasts.svg)

## What did the models see?

A review opens a follow-up time and an event flag. It costs one record even when the event has yet to be observed at last follow-up. All three limited-budget methods started with the same 13 random records. Each chose 25 more from the same 62 profiles.

- **Random** continued the random order.
- **Feature-only** used the eight principal components of each profile and which profiles were already represented. It ignored outcomes when deciding whom to review next.
- **Adaptive** used the [Step 11 rule](../docs/active_method.md). After each review it updated its estimates of event and censoring rates to choose among profiles.
- **Full** included all 62 records. All four methods trained the same ridge Cox ranking model on the follow-up they acquired. The feature-only restriction applies to selection. Its final model also used the purchased outcomes.

For each of 800 fresh draws we fitted PCA on 10,000 fictional unlabelled source profiles and used 2,000 independent test profiles. We reused the same random streams across eight conditions within a draw. The switches added measurement noise, shortened follow-up more for higher values of one risk factor and introduced a 5% subgroup with shifted features and event rates. No named genes, patients or clinical measurements entered the study.

## Primary result · Ordering all simulated event times

The evaluator knows when every simulated event happens, including events hidden by censoring. Each score is the fraction of pairs for which the model gave the earlier event higher risk, with half credit for tied rankings. Higher is better. A score of 0.61 means about 61% of pairs were ordered correctly. It is not an individual's probability of developing cancer.

| Condition | Random 38 | Feature-only 38 | Adaptive 38 | Full 62 | Adaptive − feature-only | Simultaneous 95% interval |
|---|---:|---:|---:|---:|---:|---|
| Baseline | 0.60420 | 0.61242 | 0.61155 | 0.62308 | −0.00086 | −0.00321 to +0.00149 |
| Noise | 0.57138 | 0.57723 | 0.57666 | 0.58615 | −0.00057 | −0.00258 to +0.00144 |
| Rare subgroup | 0.60242 | 0.61162 | 0.61018 | 0.62121 | −0.00145 | −0.00369 to +0.00080 |
| Noise + subgroup | 0.57096 | 0.57726 | 0.57633 | 0.58588 | −0.00093 | −0.00285 to +0.00100 |
| Short selective follow-up | 0.56728 | 0.57033 | 0.56529 | 0.58580 | −0.00504 | −0.00875 to −0.00134 |
| Noise + selective | 0.54208 | 0.54496 | 0.54155 | 0.55481 | −0.00342 | −0.00634 to −0.00049 |
| Selective + subgroup | 0.57026 | 0.57529 | 0.56979 | 0.58819 | −0.00550 | −0.00895 to −0.00204 |
| All three | 0.54553 | 0.54936 | 0.54511 | 0.55777 | −0.00426 | −0.00701 to −0.00150 |

The intervals quantify Monte Carlo uncertainty in the **average paired difference** over fresh draws from this generator. The family covers the eight differences above and three changes below with a Bonferroni adjustment. We used one paired value per draw and 799 degrees of freedom. The 6,400 conditions share draws. The independent sample size for each comparison is 800. The +0.005 research target represents five additional correct orderings per 1,000 pairs. No clinical margin was used.

### Which challenge changed the comparison?

For each switch we averaged the adaptive advantage over the four conditions with it on, then subtracted the corresponding average with it off in the same draw. Positive means more benefit from adapting. This is a change in the difference between selectors, separate from changes in the absolute performance of either model.

| Switch | Change in advantage | Simultaneous 95% interval | Relative advantage |
|---|---:|---|---|
| Noise | +0.00092 | −0.00155 to +0.00339 | Unresolved |
| Short selective follow-up | −0.00360 | −0.00594 to −0.00126 | Decreased |
| Rare subgroup | −0.00056 | −0.00182 to +0.00071 | Unresolved |

Short selective follow-up changed the relative score by **−0.00360** (−0.00594 to −0.00126). The noise and rare-subgroup intervals include zero. A small change in relative advantage can coexist with substantial deterioration in both models.

## Additional check · Is the loss specific to who loses follow-up?

We designed this **after looking at the first eight conditions**. The main follow-up switch changes both the duration and dependence of censoring. On 800 additional matched draws with no extra measurement noise or subgroup, we compared two short censoring clocks with identical population distributions. One depends on the first risk factor. The other depends on an independent random value. The observed event count can still differ.

| Training follow-up | Mean censor time | Events in 62 | Feature-only 38 | Adaptive 38 | Difference |
|---|---:|---:|---:|---:|---:|
| Original | 0.4494 | 20.75 | 0.61288 | 0.60968 | −0.00321 |
| Short independent | 0.2245 | 12.47 | 0.59541 | 0.59086 | −0.00456 |
| Short selective | 0.2251 | 10.24 | 0.57403 | 0.56841 | −0.00562 |

The adaptive advantage changed by **−0.00106** from independent to selective shortening (ordinary 95% interval −0.00371 to +0.00159). This interval spans zero. We cannot attribute the relative loss specifically to the dependence of follow-up on risk. We also cannot infer equal effects. The [additional protocol](../docs/adaptivity_followup.md), [scores](adaptivity_followup.csv) and [contrast](adaptivity_followup_contrast.csv) stay separate from the original 11 comparisons.

## Secondary checks

### Does the observed follow-up tell the same story?

[Step 11](ACTIVE.md) scored only pairs where the earlier follow-up ended in an event. This secondary analysis uses that definition. At baseline it includes 35.9% of test pairs. Under short selective follow-up alone it includes 16.0%. A score can change simply because a different subset of pairs is observable.

| Condition | Pairs retained | Random 38 | Feature-only 38 | Adaptive 38 | Full 62 | Adaptive − feature-only |
|---|---:|---:|---:|---:|---:|---:|
| Baseline | 35.9% | 0.61638 | 0.62523 | 0.62437 | 0.63690 | −0.00086 |
| Noise | 35.9% | 0.58044 | 0.58723 | 0.58658 | 0.59713 | −0.00065 |
| Rare subgroup | 37.9% | 0.61485 | 0.62557 | 0.62396 | 0.63574 | −0.00161 |
| Noise + subgroup | 37.9% | 0.58048 | 0.58818 | 0.58703 | 0.59762 | −0.00115 |
| Short selective follow-up | 16.0% | 0.56706 | 0.57051 | 0.56566 | 0.58634 | −0.00484 |
| Noise + selective | 16.0% | 0.54203 | 0.54538 | 0.54178 | 0.55537 | −0.00359 |
| Selective + subgroup | 17.6% | 0.57378 | 0.58068 | 0.57512 | 0.59338 | −0.00556 |
| All three | 17.6% | 0.54877 | 0.55421 | 0.54943 | 0.56243 | −0.00479 |

### What did each budget buy?

The adaptive rule acquired slightly more observed events on average in each condition. That did not translate into a better mean ranking. Overlap counts shared purchases among the 25 decisions after the identical starting records. Constant fits count draws with fewer than three events or no usable pair. They received C = 0.5. The four counts follow the order random, feature-only, adaptive and full. Wins and large losses compare adaptive with feature-only on all event times, out of 800 draws per row.

| Condition | Feature-only events | Adaptive events | Overlap / 25 | Constant fits | Adaptive wins | Loss > 0.020 |
|---|---:|---:|---:|---:|---:|---:|
| Baseline | 13.04 | 14.03 | 17.9 | 0 / 0 / 0 / 0 | 407 | 125 |
| Noise | 12.92 | 13.63 | 19.0 | 0 / 0 / 1 / 0 | 429 | 106 |
| Rare subgroup | 13.81 | 14.78 | 18.0 | 0 / 0 / 0 / 0 | 386 | 134 |
| Noise + subgroup | 13.68 | 14.35 | 19.0 | 0 / 0 / 1 / 0 | 403 | 101 |
| Short selective follow-up | 6.12 | 6.25 | 17.6 | 24 / 31 / 28 / 0 | 370 | 202 |
| Noise + selective | 6.14 | 6.30 | 18.6 | 24 / 25 / 25 / 0 | 391 | 179 |
| Selective + subgroup | 6.85 | 7.00 | 17.6 | 16 / 20 / 18 / 0 | 378 | 211 |
| All three | 6.80 | 6.98 | 18.6 | 16 / 19 / 17 / 0 | 377 | 180 |

### How often did the selectors miss the small subgroup?

The subgroup appeared in **770 of 800** training pools. The average pool contained 3.09 such profiles including the 30 pools with none. Group membership was hidden from both selection and fitting. The models could detect correlated features. The first three columns count the mean number reviewed per draw. The last three count pools where a method reviewed none despite having at least one available.

| Condition | Random | Feature-only | Adaptive | Random misses | Feature-only misses | Adaptive misses |
|---|---:|---:|---:|---:|---:|---:|
| Rare subgroup | 1.91 | 2.55 | 2.42 | 82 | 20 | 38 |
| Noise + subgroup | 1.91 | 2.42 | 2.39 | 82 | 25 | 45 |
| Selective + subgroup | 1.91 | 2.55 | 2.39 | 82 | 20 | 42 |
| All three | 1.91 | 2.42 | 2.32 | 82 | 25 | 46 |

With all three challenges, the feature-only rule missed every available subgroup member in 25 pools, compared with 46 for the adaptive rule. This is a descriptive property of one artificial group with a particular measurement shift.

### Which pairs contribute to the overall score?

A typical test pool here had 99.34 subgroup members on average. Of 1,999,000 test pairs, the mean counts were 4,934 within the subgroup (0.25%), 1,805,353 within the remaining profiles and 188,713 across groups. Each draw's overall concordance weights its three partition scores by the corresponding pair counts. This explains why the overall score gives little information about ranking two subgroup members. These supplementary intervals are pointwise 95% Monte Carlo intervals without multiplicity adjustment.

| Condition | Pair | Feature-only | Adaptive | Difference | 95% interval |
|---|---|---:|---:|---:|---|
| Rare subgroup | Two subgroup members | 0.60879 | 0.60777 | −0.00102 | −0.00298 to +0.00093 |
| Rare subgroup | Two other profiles | 0.60982 | 0.60842 | −0.00140 | −0.00298 to +0.00018 |
| Rare subgroup | One from each | 0.62838 | 0.62634 | −0.00203 | −0.00591 to +0.00185 |
| Noise + subgroup | Two subgroup members | 0.57519 | 0.57492 | −0.00028 | −0.00201 to +0.00146 |
| Noise + subgroup | Two other profiles | 0.57572 | 0.57491 | −0.00081 | −0.00215 to +0.00053 |
| Noise + subgroup | One from each | 0.59156 | 0.58929 | −0.00227 | −0.00541 to +0.00086 |
| Selective + subgroup | Two subgroup members | 0.57073 | 0.56637 | −0.00436 | −0.00711 to −0.00160 |
| Selective + subgroup | Two other profiles | 0.57235 | 0.56714 | −0.00520 | −0.00761 to −0.00280 |
| Selective + subgroup | One from each | 0.60321 | 0.59469 | −0.00852 | −0.01342 to −0.00361 |
| All three | Two subgroup members | 0.54594 | 0.54241 | −0.00352 | −0.00590 to −0.00114 |
| All three | Two other profiles | 0.54675 | 0.54276 | −0.00399 | −0.00591 to −0.00207 |
| All three | One from each | 0.57400 | 0.56719 | −0.00681 | −0.01085 to −0.00276 |

## Implications and limits

- Retain feature-only selection as a parsimonious benchmark for this simulation family. The adaptive rule would need new evidence on independent data to justify the extra modelling. No changes to the existing real-data benchmark follow from this result.
- Further investigation could vary the number of initially observed events at a fixed total budget, or isolate errors in the two auxiliary clocks. Either would need a new protocol. These results alone cannot identify why a selector underperformed.
- The assumptions include free access to all baseline profiles, one cost per reviewed outcome and no acquisition delay. The event process, noise levels and subgroup effect are artificial. The full event-time metric is available only in simulation. These experiments cannot establish patient-level validity, clinical safety, fair treatment of real subgroups or prediction of individual cell fate.

## Reproduce and inspect

Run `make adaptivity WORKERS=6` from the project root after setup. Use `make adaptivity-verify WORKERS=6` to check saved outputs without replacing them and `make adaptivity-audit` for the separate standard-library arithmetic check. No biological downloads or GPU are required.

- [Simulation](../src/oncopredict/adaptivity_data.py) and [runner](../src/oncopredict/adaptivity.py) use seeds 961701–962500 and keep all 800 draws. The primary study has 25,600 scored model fits, including 265 constant fits. There were 8 optimizer retries on the same data and 0 fallback purchases. [Supplementary draws](../src/oncopredict/adaptivity_followup.py) use seeds 971701–972500 with 3 optimizer retries. No draw was discarded.
- A guard for tied event times across groups was strengthened after the first run. The full rerun reproduced the primary score file and every one of the 800 parameter archives byte for byte. No decision rule changed.
- [Verification](../src/oncopredict/adaptivity_analysis.py) reloads all orders and weights, checks fit support and ridge gradients on paid rows, rescores every model, refits draws 1, 400, 401 and 800, and checks the input and output digests. The supplementary control refits all 800 draws. A [separate recount](../scripts/audit_adaptivity.py) checks the comparisons and subgroup pair arithmetic from the exported tables.
- The result file labels the conditions with three binary digits in the order noise, selective follow-up and subgroup. Read `scenario` as text to preserve leading zeros. The `truth` and `observed` columns contain complete-time and observable-pair concordance. Empty group fields indicate the subgroup switch was off. All score tables and intervals in this report are reproducible from the two per-draw CSV files.
