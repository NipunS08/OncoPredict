# Step 7 · Can we trust the uncertainty estimates?

**OncoPredict · Statistical validation with simulated data · 14 December 2026**

[Development results and figure](INTERVALS_DEVELOPMENT.md) · [Independent test-size calculations](VALIDATION_SIZE.md) · [Statistical evidence](../docs/statistical_sources.md) · [Original methods report](METHODS.md)

**Keep the current results exploratory.** The bootstrap intervals were unusually wide across four simulated settings. They included the target every time, but left both a modest benefit and a meaningful loss plausible. The simulations give no basis to shorten the intervals reported for real people or to recommend reviewing fewer records.

## Two questions, two experiments

| Decision | Experiment | What varied |
|---|---|---|
| Can the development study distinguish better selection from random variation? | 640 generated cohorts of 62 people, each with 1,000 bootstrap attempts | The people, review choices, training, splits and evaluation |
| Would a larger development sample help? | 4,096 new reference cohorts per setting at 62 and 400 per setting at each of 124 and 248 | Available training records and event counts |
| How large might an independent evaluation need to be for **fixed** models? | 48 fitted model sets, each evaluated on 32 new cohorts at seven sizes and two follow-up settings | Test people and observation length, conditional on each model set |

All three rows use generated inputs. No external outcomes or source predictions entered the simulations. A training cohort of 62 means 41 or 42 records per training fold during cross-validation, whereas the fixed-model experiment trains on all 62 available records at full budget.

## What the interval experiment found

Imagine running the same study repeatedly with 62 new people each time. The target is the mean difference in ranking performance over those repetitions. We know it is zero when features carry no signal. For settings with signal we estimated it from an independent set of 4,096 generated cohorts each. We then asked how often the interval from a **single** study would contain that target.

- In every setting, **160 of 160** nominal 95% percentile intervals contained their target for each comparison. The exact 95% binomial limits for each inclusion frequency were **97.72% to 100%**, conditional on the reference. The two comparisons use the same cohorts. Counting them as independent would overstate precision.
- The mean bootstrap standard deviation was **1.33 to 2.17 times** the empirical standard deviation across fresh experiments. The 60%-minus-full intervals had mean widths of 0.1163 to 0.1461. An interval this wide can easily contain a small target.
- In an exploratory check added after inspecting partial results, the lower endpoint **never** exceeded zero for the equal-budget gain or −0.020 for the difference from full review. The latter threshold is illustrative. This check cannot determine the power of a formal noninferiority study.
- Reflecting the percentile intervals around each estimate gave inclusion frequencies ranging from 138/160 to 152/160. This alternative was less consistent across settings. We retained the original method and reported both.

![Intervals contain every target in these experiments. The average bootstrap standard deviation exceeds the variation observed in new cohorts.](intervals_coverage.svg)

**A plausible explanation is the loss of distinct training candidates.** Across the 640,000 bootstrap attempts, drawing 62 records with replacement left about 39.38 distinct people on average. That gives a training fold roughly 26 candidates to choose from. Across settings, constant-score fallbacks for partial fits rose from 0.94%–2.36% in the original simulated cohorts to 8.16%–12.97% in resamples. Multiplicity weights restore frequency, while the pool still contains fewer different people. This association does not isolate the cause of excess width. A controlled comparison that preserves the number of distinct candidates would help separate that mechanism from other resampling effects.

78 bootstrap draws lacked support across the four settings. All 640 outer cohorts had enough supported draws for interval evaluation. The [full tables](INTERVALS_DEVELOPMENT.md) include both tails, first-199 sensitivity, reference uncertainty and selection tie checks. The scope is limited to the two-feature pipeline, its fixed seeds and these generators. Separate scenarios stress informative follow-up and outcome enrichment with rounded times. Their joint effect in actual patients remains unknown.

## Does a larger development cohort help?

In the three settings with a signal, the observed loss from reviewing 60% instead of the entire training fold became smaller on average as the cohort grew. **The benefit over random review also shrank.** For example, with independent censoring the equal-budget coverage gain across the three budgets fell from +0.0093 at 62 people to +0.0035 at 248.

| Setting | Observed loss over 0.020 at 62 | At 124 | At 248 |
|---|---:|---:|---:|
| Independent censoring | 796/4,096 (19.4%) | 8/400 (2.0%) | 0/400 |
| Selective follow-up | 1,035/4,096 (25.3%) | 47/400 (11.8%) | 2/400 (0.5%) |
| Outcome enrichment and rounded times | 771/4,096 (18.8%) | 14/400 (3.5%) | 0/400 |
| No predictive signal | 815/4,096 (19.9%) | 57/400 (14.2%) | 30/400 (7.5%) |

These frequencies describe observed results in generated studies, including noise in the held-out rankings. Zero observed losses in 400 repetitions cannot establish zero probability. The no-signal comparison is a useful warning. Full-review ranking stays near 0.5 even as large differences become less frequent. Merely matching a weak model would have little value. The [training curves](INTERVALS_DEVELOPMENT.md#what-happens-as-the-development-sample-grows) include all means, event counts and numerical uncertainty. We did not test interval inclusion at the larger sizes.

## What does it take to measure a frozen model?

In a separate [test-size study](VALIDATION_SIZE.md), we generated 48 training pools of 62, froze the models and tested each on 32 new cohorts. We knew the target value for each fitted model from [numerical integration](../docs/rehearsal_math.md). Across the fourteen combinations of test size and observation process, this yielded 21,504 evaluations. Sizes reuse prefixes of the same test cohorts. The two follow-up settings share profiles and underlying event clocks.

The illustrative goal was to estimate **full-review concordance within 0.050 and the change from 60% review within 0.020** in at least 95% of evaluations at a given size and every larger tested size. An estimate close to a true loss still counts as precise. The goal measures joint estimation error, separate from both interval inclusion and evidence of acceptable performance.

| Observation process | Previous grid point and pass rate | First sustained pass | Mean recorded events (central 90%) | Both estimates within tolerance | Monte Carlo SE |
|---|---:|---:|---:|---:|---:|
| Matched, about 30% with events | 480 people · 92.58% | 960 | 290.2 (268–314) | 98.31% | 0.98 percentage points |
| Shorter, about 15% with events | 960 people · 93.23% | 1,920 | 284.1 (259–310) | 98.50% | 0.94 percentage points |

Shorter observation roughly halved the event fraction. The first passing sample size doubled. The similar event counts are specific to this pair of mechanisms. Both estimates passed at the same grid points when the difference tolerance changed to 0.010 or 0.030, and after leaving out one training pool at a time. The grid doubles in size, so it cannot identify an exact minimum. The Monte Carlo standard errors account for repeated evaluation of each fitted set.

**Do not recruit to these numbers.** The study did not simulate a particular partner cohort, competing mortality, a different assay, informative observation or outcome enrichment in this fixed-model exercise. For a real precision plan, specify the endpoint and model, estimate the new population's event and censoring distributions, define justified tolerances, simulate the intended analysis and examine finer sizes near the crossing. A formal superiority or noninferiority design would need a separate decision rule and power analysis. See [Riley et al.](https://doi.org/10.1002/sim.9275) and the [statistical notes](../docs/statistical_sources.md).

## What changes for OncoPredict?

1. Preserve the [original estimates](RESULTS.md) and [60% comparison](BUDGET.md). For the 62 real baseline participants, the difference between coverage at 60% and full review remains +0.0024 with an exploratory interval of −0.0585 to +0.0360. The simulations supply no correction factor and cannot establish the effect in new people.
2. For the next method experiment, report performance relative to **both** equal-cost random review and full review. Include spread, severe losses, selection stability, failed fits and label counts. Use independent generated development pools for algorithm work, preserve the original controls and reserve a new evaluation stream before selecting a method.
3. For real replication, first resolve [eligibility and follow-up](VALIDATION_READINESS.md). Testing frozen predictors in independent people measures one component of generalization. A claim about the learning policy also requires repeating acquisition and training in independent development pools. The [human review checklist](../docs/review_checklist.md) remains open.

## Reproduction and checks

The [development protocol](../docs/intervals_protocol.md) and [sizing protocol](../docs/validation_size_protocol.md) are local specifications. The test-size conclusions depend on the chosen synthetic generators. The development protocol records a numerical amendment. These studies have no public preregistration or independent human review.

From the project root use the locked Python environment and a C++17 compiler. No biological downloads, accelerator hardware, paid service or running website are needed. For a full run after `make setup`, use `make intervals WORKERS=5`. To check this prepared workspace without repeating the full simulation, run

```sh
make lint test
make intervals-verify
```

- `make intervals-engine` builds the optimized evaluator and runs its parity tests. If interrupted after a successful checkpoint, `PYTHONPATH=src .venv/bin/python -m oncopredict.intervals --workers 5 --resume` checks the recorded design, build and block digests. Use the same binary and environment. Then use `make intervals-report`. A changed design requires a fresh run.
- `make validation-size` runs the fixed-model study separately. `make intervals-audit` runs the [standalone recount](../scripts/audit_intervals.py) on the completed numerical records without importing the project code. This is a second arithmetic check of shared outputs, with no external replication implied.
- Keep `runs/intervals/`, `runs/validation_size/` and `.cache/` local. These new ledgers contain simulation outputs. Other project directories contain individual study records and must remain private.

## Two implementation findings

- **Selection ties matter.** Floating-point addition sometimes separated equal gains by less than 10⁻¹⁸. The new simulation chooses the first record in the common random order within 10⁻¹² of the maximum. Switching to a strict maximum moved at least one aggregate contrast in each of the 640 generated cohorts. The mean absolute shift in the 60% comparison ranged from 0.0012 to 0.0019 by setting, with a maximum of 0.0095. The [numerical checks](INTERVALS_DEVELOPMENT.md#numerical-sensitivity) compare both native calculations and the earlier Python implementation. The previous study and separate sizing analysis retain their original selection logic. Prespecify the tie rule in any new replication.
- **One hard fit needed a retry.** The first run stopped at null cohort 91, draw 413 using zero-based indices. The optimized evaluator now repeats the whole affected draw through the original Python optimizer, including its BFGS retry. After the [documented amendment](../docs/intervals_protocol.md#numerical-amendment-during-the-first-run) we restarted with the same seeds. All 304 previously checkpointed blocks matched byte for byte. The final run used one Python retry and kept that draw. The [regression tests](../tests/test_intervals_parity.py) cover this case and check all training sizes against a separate Python calculation.
