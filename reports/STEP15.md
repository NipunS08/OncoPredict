# Step 15 · Does learning when to trust individual forecasts help?

**15 December 2026 · Synthetic validation**  
[Protocol](../docs/step15_protocol.md) · [Design and sources](../docs/step15_sources.md) · [Development pilot](STEP14.md) · [Numerical results](step15_contrasts.csv)

**Keep pooling and feature-only selection as the benchmarks.** At 38 reviews, the blend scored 0.57784 versus 0.57782 for pooling and 0.57746 for feature-only selection. The change from pooling was **+0.00002** (simultaneous 95% interval −0.00027 to +0.00031). Our target was +0.005. The upper limits against pooling and feature-only selection were +0.00031 and +0.00111, respectively.

The advantage over the older individual rule replicated under short selective follow-up (Δ +0.00446, interval +0.00069 to +0.00822). The advantage persisted when we added measurement noise and a rare subgroup (Δ +0.00305, interval +0.00053 to +0.00556). Both comparisons use the individual rule as the reference.

**The evidence does not justify a claim of label savings.** With 24 fewer reviews, the change from full review was −0.01025 (interval −0.01171 to −0.00878). We allowed a loss of at most 0.010. The gain required over random selection was +0.005. We measured +0.00617 (interval +0.00373 to +0.00862).

![Paired gains in correctly ranked pairs per thousand with simultaneous confidence intervals and prespecified targets](step15_validation.svg)

## What we tested

Each simulation starts with 62 fictional records. One review reveals the follow-up duration and whether an event was observed. A censored record costs just as much to open. We ask whether choosing which records to review improves the ranking of **future event times** on 2,000 separate simulated profiles. Concordance (C) gives one point for a correct ordering, half for a tie and zero for the reverse. It averages over pairs. A change of 0.005 means five additional correctly ranked pairs per thousand, counting ties as half.

- **Random** follows a shuffled list. **Feature-only** aims for coverage using the measured features alone.
- **Pooled** gives all candidates a shared estimate of the chance of observing an event. **Individual** estimates this chance for each candidate. Both also use information about uncertain rankings and feature coverage.
- **Blend** starts with pooling. After each purchase, it updates the weight α given to individual forecasts based on errors in predictions made *before* the records were opened. At α = 0 it uses the shared estimate. At α = 1 it uses the individual estimates. The [selector](../src/oncopredict/step14_policy.py) and [penalty](../docs/step14_math.md) are unchanged from Step 14.

All rules use the same eight principal components learned from 10,000 unlabelled synthetic source profiles and the same ridge Cox model fitted to the reviewed records. The simulator's private event times, true probabilities and subgroup indicators never enter selection. Only the evaluator sees the complete event times.

We ran 800 new draws with 12 matched conditions each. Follow-up was original, shortened independently of risk, or shortened using a latent risk factor. We crossed each with added measurement noise on or off and an artificial 5% subgroup on or off. All methods see identical starting records and test cases within a condition. The independent unit is a draw. The 9,600 combinations reuse data within each draw.

## Nine planned comparisons

Each difference is **blend minus the named reference**. Most rows compare 38 reviews, equally weighting the 12 conditions within each draw. The full-review reference uses 62. The two individual comparisons with qualifiers use single conditions. Selective only has shorter risk-dependent follow-up. All three shifts adds noise and the subgroup to that condition. Curve area averages differences across budgets from 13 to 62 using the actual gaps between checkpoints. Within-subgroup C uses only pairs where both members belong to the artificial subgroup in the six settings where it exists.

| Reference or contrast | Mean ΔC | Simultaneous 95% interval | Target | Versus target | Versus zero |
|---|---:|---:|---:|---|---|
| Pooled | +0.00002 | −0.00027 to +0.00031 | +0.00500 | Below | Unresolved |
| Feature-only | +0.00038 | −0.00034 to +0.00111 | +0.00500 | Below | Unresolved |
| Individual | +0.00242 | +0.00113 to +0.00371 | 0 | Above | Positive |
| Random | +0.00617 | +0.00373 to +0.00862 | +0.00500 | Unclear | Positive |
| All 62 records | −0.01025 | −0.01171 to −0.00878 | −0.01000 | Unclear | Negative |
| Individual · selective only | +0.00446 | +0.00069 to +0.00822 | 0 | Above | Positive |
| Individual · all three shifts | +0.00305 | +0.00053 to +0.00556 | 0 | Above | Positive |
| Pooled · curve area | +0.00001 | −0.00013 to +0.00015 | 0 | Unclear | Unresolved |
| Pooled · within subgroup | +0.00024 | −0.00020 to +0.00069 | −0.01000 | Above | Unresolved |

The 95% intervals use the paired standard deviation across 800 draws, divided by √800, with a Bonferroni adjustment across nine comparisons. “Above” means the entire interval clears the target. The sign column answers the separate question of improvement over zero. A negative target allows a limited loss. The thresholds were set for this simulation and have no clinical interpretation. These intervals quantify uncertainty about **means under this generator**. They say little about variation between individual training pools or performance on human data.

## How many reviews helped?

| Reviews | Shared fit | Random | Feature-only | Pooled | Individual | Blend |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.50097 | — | — | — | — | — |
| 7 | 0.50811 | — | — | — | — | — |
| 13 | 0.52843 | — | — | — | — | — |
| 25 | — | 0.55649 | 0.56296 | 0.56300 | 0.56195 | 0.56292 |
| 38 | — | 0.57167 | 0.57746 | 0.57782 | 0.57542 | 0.57784 |
| 50 | — | 0.58216 | 0.58451 | 0.58478 | 0.58326 | 0.58488 |
| 62 | 0.58809 | — | — | — | — | — |

The first three fits use the same random start for every rule. At 62 everyone has the same records. We show shared scores once. Each average includes cases with insufficient events, scored as a constant prediction (C = 0.5). Among 9,600 fits per shared checkpoint, the constant counts were 9,120 at 4, 7,394 at 7, 3,992 at 13 reviews. At 38 the blend produced 114 constant fits and averaged 9.28 observed events.

| Reviews | Mean α | Same set | Shared additions | Δ pooled (95%) | Loss vs pooled | Loss vs 62 |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | 0.066 | 60.1% | 11.19 / 12 | −0.00008 (−0.00037 to +0.00020) | 3.7% | 51.0% |
| 38 | 0.086 | 51.1% | 23.88 / 25 | +0.00002 (−0.00019 to +0.00023) | 2.2% | 28.0% |
| 50 | 0.099 | 56.8% | 36.23 / 37 | +0.00010 (−0.00003 to +0.00023) | 0.6% | 9.0% |

At 38 reviews, the blend gave the individual forecasts an average weight of **8.6%**. The blend and pooling selected an average of 23.88 of the same 25 additional records after the common 13. In 51.1% of comparisons they selected exactly the same set, regardless of order. In those cases the final model was identical. This overlap helps explain why the two learning curves track each other closely.

A loss in this table means the blend scored **more than 0.020 lower** in a draw and condition. The loss percentages use all 9,600 comparisons per row. The interval in this table is pointwise, with no adjustment for inspecting multiple budgets.

## Which conditions mattered?

| Follow-up | Noise | Subgroup | Blend C | Δ pooled | Δ individual | Δ feature-only | Events | Mean α |
|---|---|---|---:|---:|---:|---:|---:|---:|
| Original | No | No | 0.61115 | +0.00001 | +0.00022 | +0.00053 | 13.03 | 0.140 |
| Original | No | Yes | 0.60991 | +0.00042 | +0.00093 | +0.00019 | 13.80 | 0.143 |
| Original | Yes | No | 0.57723 | −0.00049 | +0.00067 | −0.00023 | 12.91 | 0.109 |
| Original | Yes | Yes | 0.57767 | −0.00028 | +0.00126 | +0.00012 | 13.59 | 0.112 |
| Short independent | No | No | 0.59401 | −0.00020 | +0.00203 | −0.00011 | 7.72 | 0.084 |
| Short independent | No | Yes | 0.59338 | +0.00008 | +0.00196 | −0.00069 | 8.38 | 0.093 |
| Short independent | Yes | No | 0.56351 | +0.00001 | +0.00282 | +0.00032 | 7.74 | 0.067 |
| Short independent | Yes | Yes | 0.56469 | +0.00059 | +0.00235 | +0.00041 | 8.33 | 0.076 |
| Short selective | No | No | 0.57017 | +0.00013 | +0.00446 | +0.00037 | 6.07 | 0.050 |
| Short selective | No | Yes | 0.57423 | +0.00006 | +0.00542 | +0.00151 | 6.78 | 0.060 |
| Short selective | Yes | No | 0.54740 | −0.00003 | +0.00389 | +0.00156 | 6.17 | 0.047 |
| Short selective | Yes | Yes | 0.55081 | −0.00007 | +0.00305 | +0.00061 | 6.80 | 0.056 |

These are descriptive means at 38. Events and α refer to the blend. Under the secondary scoring rule that uses only pairs orderable from the observed follow-up, the blend scored 0.58765 versus 0.58759 for pooling (Δ +0.00006, pointwise 95% interval −0.00018 to +0.00029). Shorter follow-up changes which pairs can be observed. The primary comparison uses all complete simulated times throughout.

## Could a small group be missed?

Membership changes eight features and increases the simulated event rate. The group had 3.05 records in the pool and 99.6 test profiles on average. 288 of 4,800 combinations had no group member in the training pool. They remain in score averages and are excluded only from the denominator for missed reviews.

| Rule | Mean reviewed in group | No member reviewed when present | Within group C | Within others C | Between groups C |
|---|---:|---:|---:|---:|---:|
| Random | 1.81 | 498 / 4,512 (11.0%) | 0.56899 | 0.57063 | 0.58426 |
| Feature-only | 2.42 | 99 / 4,512 (2.2%) | 0.57462 | 0.57619 | 0.59636 |
| Pooled | 2.39 | 95 / 4,512 (2.1%) | 0.57488 | 0.57647 | 0.59601 |
| Individual | 2.34 | 205 / 4,512 (4.5%) | 0.57267 | 0.57417 | 0.59299 |
| Blend | 2.41 | 93 / 4,512 (2.1%) | 0.57512 | 0.57656 | 0.59660 |

Within the artificial subgroup, the change from pooling was +0.00024 (simultaneous interval −0.00020 to +0.00069). The average cleared the prespecified loss limit of −0.010. The blend missed every available member in 2.1% of eligible cases. An average score cannot guarantee adequate coverage in any one pool. The simulated group represents no particular patient population.

## Scope and reproducibility

The [local specification](../configs/step15.json) fixed the budgets, comparisons and decision criteria before this run. The 800 new draws share the simulator and assumptions used to develop the method. The balanced mix of conditions is a design choice. This study cannot establish performance in an independent cohort, biological subgroup effects, individual transformation probabilities or a reduction in clinical review costs. No human data were scored.

**Next research decision.** Freeze this comparison. Tuning the blend on these 800 draws would turn them into development data. Before another biological experiment, check whether an independent cohort provides a compatible time origin, measured features and follow-up. The [existing feasibility review](VALIDATION_READINESS.md) lists the outstanding requirements.

The run produced **182,400 scores** including 25,033 constant predictions. There were 85 solver retries and 0 selection fallbacks. The archives store 355,200 sequential blend decisions. The protocol retains difficult draws. There was no retuning on these validation outcomes.

- `make step15 WORKERS=6` regenerates the experiment, report and verification. `make step15-report` builds the report from existing archives.
- `make step15-verify WORKERS=6` checks the input hashes, purchase order and forecast history, verifies fits against reviewed outcomes, rescores all draws and refits draws 1, 200, 400, 600 and 800. It compares the regenerated artifacts byte for byte.
- `make step15-audit` runs a [separate standard-library calculation](../scripts/audit_step15.py) using only the [score ledger](step15_results.csv) and [primary comparisons](step15_contrasts.csv).

[All learning curves](step15_curves.csv) · [Paired estimates by condition and budget](step15_paired.csv) · [Subgroup results](step15_groups.csv) · [Analysis code](../src/oncopredict/step15_analysis.py)

In the tables, `all` means the within-draw average over applicable conditions. `truth` uses complete event times and `observed` uses orderable pairs from follow-up. The `static` and `individual` keys refer to the feature-only and original adaptive rules. The exports use one row for each shared endpoint and leave inapplicable fields blank.
