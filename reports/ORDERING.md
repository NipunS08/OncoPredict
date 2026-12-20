# Step 8 · Which follow-up record should we review next?

**14 December 2026 · Exploratory methods study**  
[Protocol](../docs/ordering_protocol.md) · [Derivation](../docs/ordering_derivation.md) · [Prior work](../docs/ordering_prior_art.md) · [Simulation results in CSV](ordering_results.csv) · [Selection code](../src/oncopredict/ordering_policy.py)

**Keep molecular coverage and random review as the reference methods.** The proposed rule changed many selections. Its estimated gain over coverage was **+0.00372** in the main simulation, with a 95% Monte Carlo interval of **[−0.00065, +0.00810]**. This leaves the advantage uncertain. On the 62 previously studied participants, the rankings differed by about 0.00012 in concordance. Neither analysis establishes a safe reduction in follow-up review.

## What changed

Imagine having every training profile but funding to open only 26 of 42 follow-up records. A record reveals the observed duration and whether oral cancer occurred by then. A record ending in censoring still costs one review. All methods start with the same nine reviews. Coverage chooses the next profile that best represents parts of the training pool still poorly covered.

The candidate asks an additional question. **Which review could clarify who has the higher underlying event rate across many pairs of profiles?** It fits separate event and censoring models using only records already opened. It estimates the information a new record would provide about uncertain rankings, allows for how often a pair would be observable and combines this score with coverage using a geometric mean. It repeats after each purchase. The [mathematical note](../docs/ordering_derivation.md) specifies the approximations, penalties, zero-information fallback and computational cost.

Every method trains the same two-feature ridge Cox predictor. Higher scores should rank earlier observed events first. Strict concordance (C) is the fraction of comparable test pairs ordered correctly, with half credit for score ties. A pair counts when its earlier observed time is an event, and equal follow-up times are excluded. Changes in censoring can change which pairs contribute. A C of 0.64 describes rankings among comparable pairs and gives no individual's cancer probability.

## Main comparison

Each of the 400 independent experiments in the primary setting used a new 42-person synthetic training pool, about 70% censoring and a separate 2,000-person test cohort. All methods shared the training data, initial permutation and test cohort within that experiment. At the nominal 60% budget they saw 26 records. Numbers below use the difference within each experiment before averaging.

| Comparison | Proposed C | Reference C | Mean difference | SD of differences | Monte Carlo SE | Approximate 95% interval |
|---|---:|---:|---:|---:|---:|---:|
| Coverage · primary | 0.63818 | 0.63446 | +0.00372 | 0.04454 | 0.00223 | [−0.00065, +0.00810] |
| Random · secondary | 0.63818 | 0.62312 | +0.01506 | 0.06692 | 0.00335 | [+0.00848, +0.02164] |
| Full review · secondary | 0.63818 | 0.64265 | −0.00447 | 0.03870 | 0.00194 | [−0.00827, −0.00066] |

- The candidate scored higher on average than random review. Coverage alone recovered much of that difference. The main interval crosses zero, so the planned criterion for an improvement over coverage was unmet. Equivalence remains untested.
- The candidate lost **more than 0.020 C** in **39/400** experiments against coverage and **55/400** against full review. The 0.020 threshold is an illustrative loss screen. The observed frequency depends on this generator, the start and the finite test size.
- The interval is the sample mean plus or minus the 97.5th percentile of Student's t with 399 degrees of freedom times the paired SD divided by √400. It describes numerical precision for the mean under the fixed generator. The much larger SD describes variation across individual experiments. Neither measures uncertainty in real patients.

## What happens when the assumptions change?

![Paired effect of the proposed rule versus coverage. The primary interval includes zero. The table below gives estimates in original units.](ordering_contrasts.svg)

The figure multiplies effects by 1,000 for readability. All tables use the original concordance scale. Δ is proposed minus coverage at 60%. Δ full is proposed at 60% minus full review. Losses count differences below −0.020 against coverage and full review respectively, each out of 400. Only the first row was primary.

| Setting | Random | Coverage | Proposed | Full | Δ | 95% interval for Δ | Δ full | Losses |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Heavy censoring | 0.62312 | 0.63446 | 0.63818 | 0.64265 | +0.00372 | [−0.00065, +0.00810] | −0.00447 | 39 / 55 |
| No signal | 0.49990 | 0.49986 | 0.49945 | 0.49971 | −0.00041 | [−0.00114, +0.00031] | −0.00027 | 7 / 5 |
| Linear | 0.63512 | 0.64367 | 0.64889 | 0.64897 | +0.00522 | [+0.00196, +0.00848] | −0.00008 | 15 / 23 |
| Strong signal | 0.75090 | 0.75729 | 0.75979 | 0.75554 | +0.00251 | [+0.00111, +0.00391] | +0.00425 | 8 / 4 |
| Selective censoring | 0.60321 | 0.61332 | 0.61572 | 0.61729 | +0.00240 | [−0.00124, +0.00604] | −0.00157 | 33 / 41 |
| Rare subgroup | 0.63357 | 0.63495 | 0.63790 | 0.64148 | +0.00295 | [−0.00034, +0.00623] | −0.00358 | 15 / 21 |
| Crossing hazards | 0.57281 | 0.58584 | 0.58650 | 0.58938 | +0.00066 | [−0.00437, +0.00569] | −0.00288 | 54 / 59 |
| Event enrichment | 0.61132 | 0.61586 | 0.61929 | 0.62269 | +0.00343 | [−0.00066, +0.00752] | −0.00340 | 29 / 38 |
| Follow-up shift | 0.59011 | 0.59612 | 0.59980 | 0.61002 | +0.00368 | [−0.00071, +0.00808] | −0.01022 | 67 / 95 |

The linear and strong-signal settings had positive intervals against coverage. These are exploratory comparisons without multiplicity correction. The no-signal setting stayed near chance. In the follow-up shift experiment the association between the first feature and censoring reversed from training to testing. The candidate lost more than 0.020 against coverage in 67 runs, despite a positive average difference. A favourable average can coexist with important losses on particular datasets.

The [protocol](../docs/ordering_protocol.md) gives the full design. Selective censoring shares a hidden factor with the event process. The rare subgroup changes the features and event hazard for about 5% of profiles. Crossing hazards reverse the direction of the effect after time 0.5. Enrichment preferentially retains observed events in both pools. Each setting changes the data-generating process, so interpret policy differences within rows.

## Which components helped?

All twelve policies at the primary setting share budgets of 17, 26 and 34 records. Area is the normalized trapezoidal average of the 40%, 60% and 80% checkpoints with weights ¼, ½ and ¼. The proposed-minus-coverage change in area was +0.00464 with interval [+0.00115, +0.00813].

| Policy | C40 | C60 | C80 | Area | Proposed − policy at 60% | 95% interval | Events | Failed 40/60/80 | Overlap | Fallback |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Random | 0.60633 | 0.62312 | 0.63496 | 0.62188 | +0.01506 | [+0.00848, +0.02164] | 7.88 | 20/2/0 | 55.6% | 0.0% |
| Coverage | 0.61237 | 0.63446 | 0.64027 | 0.63039 | +0.00372 | [−0.00065, +0.00810] | 7.87 | 25/1/0 | 100.0% | 0.0% |
| Farthest-first | 0.61552 | 0.63446 | 0.64108 | 0.63138 | +0.00372 | [+0.00004, +0.00740] | 7.75 | 32/3/0 | 74.5% | 0.0% |
| Order committee | 0.61032 | 0.63489 | 0.64154 | 0.63041 | +0.00329 | [−0.00091, +0.00749] | 8.16 | 25/1/0 | 83.2% | 60.2% |
| Proposed | 0.62185 | 0.63818 | 0.64190 | 0.63503 | — | — | 7.85 | 26/1/0 | 73.1% | 0.0% |
| Sign only | 0.62646 | 0.64278 | 0.64380 | 0.63896 | −0.00460 | [−0.00819, −0.00101] | 7.91 | 19/1/0 | 64.3% | 0.0% |
| Constant observability | 0.62316 | 0.63758 | 0.64282 | 0.63529 | +0.00060 | [−0.00209, +0.00329] | 7.64 | 25/1/0 | 72.3% | 0.0% |
| Constant uncertainty | 0.62003 | 0.63680 | 0.64192 | 0.63389 | +0.00138 | [−0.00057, +0.00333] | 7.76 | 25/1/0 | 74.0% | 0.0% |
| Uniform pairs | 0.62122 | 0.63727 | 0.64279 | 0.63464 | +0.00092 | [−0.00169, +0.00352] | 7.77 | 23/0/0 | 73.8% | 0.0% |
| Entropy + coverage | 0.62388 | 0.63891 | 0.64390 | 0.63640 | −0.00072 | [−0.00318, +0.00174] | 7.84 | 23/1/0 | 73.2% | 0.0% |
| Log determinant | 0.62716 | 0.64183 | 0.64321 | 0.63851 | −0.00365 | [−0.00745, +0.00015] | 8.27 | 20/0/0 | 64.1% | 0.0% |
| Log determinant + coverage | 0.62281 | 0.63737 | 0.64130 | 0.63471 | +0.00081 | [−0.00240, +0.00402] | 7.99 | 19/2/0 | 79.5% | 0.0% |

Events is the mean observed event count among 26 reviews. A failed fit had fewer than three events or no comparable training pair. It contributes a tied ranking with C = 0.5. These fits remain in the denominator. Overlap is the fraction of the 17 reviews after the shared start also chosen by coverage at 60%, regardless of order. Fallback counts the fraction of decisions through 60% after the shared start that used coverage because the policy lacked support or information.

- **Does the sign calculation add value?** Against log determinant with the same coverage term, the estimated difference was +0.00081. That interval and those against constant uncertainty, constant observability and uniform pairs all include zero. The comparisons do not isolate a reliable gain from the extra terms. Constant observability changes both the individual and pair weights together.
- **Does combining the scores help?** Sign only and log determinant alone each had higher point estimates than the planned mixture in this setting. Their relative performance raises a question about how much the geometric mean gives up by requiring both kinds of gain. We retain the original candidate in every comparison. Picking a new winner here would reuse the evaluation data.
- **Did it actually change choices?** In the primary setting, 88.8% of the candidate's decisions differed from the coverage choice given its current history. The final post-start sets still overlapped by 73.1% on average. They matched exactly in 0 of 400 experiments. Different routes can lead to many of the same records.

## Did the event proxy predict what a review would reveal?

Before opening each record after the initial nine up to review 26, we saved the candidate's estimated chance of observing an event before censoring. The reference was the number of events already seen plus 0.5, divided by the number of prior reviews plus one. Both forecasts are evaluated on the **same candidate-selected records**. The Brier score averages squared differences from the observed event flag. Smaller is better. This checks a working assumption for selection. It has no fixed clinical prediction horizon.

| Setting | Pool events | Reviewed events | Mean forecast | Observed | Proxy Brier | Reference | Difference | Choices changed | Overlap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Heavy censoring | 12.5 | 7.85 | 33.1% | 30.0% | 0.21860 | 0.22263 | −0.00404 | 88.8% | 73.1% |
| No signal | 20.8 | 12.96 | 50.1% | 49.3% | 0.28345 | 0.26309 | +0.02036 | 89.3% | 73.8% |
| Linear | 21.0 | 13.19 | 51.5% | 51.1% | 0.25619 | 0.26660 | −0.01041 | 89.9% | 73.0% |
| Strong signal | 21.0 | 13.37 | 54.5% | 52.3% | 0.21085 | 0.26697 | −0.05612 | 89.9% | 71.5% |
| Selective censoring | 20.7 | 12.88 | 49.4% | 49.3% | 0.27507 | 0.26400 | +0.01107 | 90.2% | 72.3% |
| Rare subgroup | 21.2 | 13.59 | 52.7% | 53.1% | 0.26233 | 0.26529 | −0.00297 | 87.3% | 73.1% |
| Crossing hazards | 21.0 | 13.21 | 50.7% | 51.6% | 0.28377 | 0.26409 | +0.01968 | 88.8% | 73.1% |
| Event enrichment | 14.3 | 8.84 | 35.9% | 34.4% | 0.23536 | 0.23804 | −0.00268 | 88.4% | 73.6% |
| Follow-up shift | 12.5 | 7.86 | 30.5% | 30.8% | 0.21040 | 0.22686 | −0.01646 | 86.1% | 75.0% |

Pool and reviewed event counts use 42 and 26 records respectively. Forecast, observed frequency and both errors cover only the 17 additional reviews. In the primary setting the mean forecast exceeded the observed frequency even though squared error improved slightly. The proxy improved on the simple reference with strong signal and during training under the follow-up shift. It did worse with no signal, selective censoring and crossing hazards. Good forecasts on an adaptively chosen training sample cannot establish transport to another cohort.

## How accurate was the mathematical approximation?

For a pair of profiles, k is the fitted log-rate difference in posterior standard deviations. The quantity r is the fractional variance reduction from one hypothetical Gaussian observation. Numerical integration over a standard normal variable from −10 to 10 evaluates the [conditional entropy expression](../docs/ordering_derivation.md#deriving-the-first-order-information-weight). This is a check inside the Gaussian approximation to the two event clocks.

| k | r | Integrated gain in bits | First-order gain in bits | Absolute error |
|---:|---:|---:|---:|---:|
| 0.0 | 0.0001 | 0.00004592 | 0.00004592 | 1.46e-09 |
| 0.0 | 0.05 | 0.02333538 | 0.02296120 | 0.000374 |
| 0.0 | 0.25 | 0.12519543 | 0.11480602 | 0.0104 |
| 0.0 | 0.5 | 0.27865248 | 0.22961205 | 0.049 |
| 0.0 | 0.9 | 0.67244530 | 0.41330168 | 0.259 |
| 1.0 | 0.0001 | 0.00003164 | 0.00003164 | 7.83e-10 |
| 1.0 | 0.05 | 0.01602102 | 0.01582019 | 0.000201 |
| 1.0 | 0.25 | 0.08472352 | 0.07910096 | 0.00562 |
| 1.0 | 0.5 | 0.18509312 | 0.15820192 | 0.0269 |
| 1.0 | 0.9 | 0.43166971 | 0.28476346 | 0.147 |

The maximum absolute error at r = 0.0001 across k = 0, 0.5, 1, 2 and 4 was 1.46e-09 bits. For large changes the approximation can materially understate the integrated gain. Neither expression calculates the true gain from a historical survival record. The rule uses expected curvature, assumes independent exponential clocks conditional on observed features, treats the fitted censoring model as fixed and approximates uncertainty in the auxiliary coefficients. The Cox model ultimately used to rank people has a different objective.

## Descriptive check on GSE26549

The [source study](../docs/source_review.md) contains 62 baseline participants and 21 recorded oral cancer events. The outcome is time from trial entry to a recorded oral cancer in the person. These bulk expression profiles cannot identify which cells or lesions eventually became malignant. Cohort selection and joint array processing limit interpretation.

At 60% review the proposed rule scored **0.70468** versus **0.70480** for coverage, a difference of **−0.00012**. Random review scored 0.68285. Full review scored 0.70107. For the proposed-minus-coverage comparison the ten partition averages ranged from −0.02837 to +0.01844. There were 6 positive, 3 negative and 1 effectively tied within 10⁻¹². These are repeated views of the same people. We make no split-level interval or significance claim.

| Policy | C40 | C60 | C80 | Area | Events | Failed | Choices changed | Overlap | Fallback |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Random | 0.66197 | 0.68285 | 0.69293 | 0.68015 | 8.46 | 0 | 94.1% | 54.2% | 0.0% |
| Coverage | 0.68601 | 0.70480 | 0.70127 | 0.69922 | 8.66 | 0 | 0.0% | 100.0% | 0.0% |
| Farthest-first | 0.70255 | 0.70906 | 0.70038 | 0.70526 | 8.71 | 0 | 76.4% | 73.1% | 0.0% |
| Order committee | 0.68167 | 0.70012 | 0.70467 | 0.69664 | 8.97 | 0 | 43.3% | 74.6% | 50.7% |
| Proposed | 0.70773 | 0.70468 | 0.70537 | 0.70562 | 8.13 | 0 | 90.3% | 66.5% | 0.0% |
| Sign only | 0.69528 | 0.70067 | 0.70175 | 0.69960 | 7.25 | 0 | 99.3% | 50.7% | 0.0% |
| Constant observability | 0.70820 | 0.70626 | 0.70509 | 0.70645 | 8.04 | 0 | 91.4% | 66.9% | 0.0% |
| Constant uncertainty | 0.70505 | 0.70569 | 0.70437 | 0.70520 | 8.21 | 0 | 88.8% | 69.0% | 0.0% |
| Uniform pairs | 0.70482 | 0.70746 | 0.70599 | 0.70643 | 8.24 | 0 | 89.3% | 68.8% | 0.0% |
| Entropy + coverage | 0.70552 | 0.70609 | 0.70480 | 0.70562 | 8.13 | 0 | 90.3% | 66.4% | 0.0% |
| Log determinant | 0.69750 | 0.70186 | 0.70402 | 0.70131 | 7.85 | 0 | 99.3% | 49.8% | 0.0% |
| Log determinant + coverage | 0.69735 | 0.70914 | 0.70563 | 0.70532 | 8.58 | 0 | 70.9% | 75.6% | 0.0% |

The table uses the existing ten participant-level three-fold partitions and five starting permutations. There were 150 training trajectories per policy. Each fold paid for 25 or 26 of 41 or 42 training records at 60%. We pooled comparable pairs **within** each partition and start across its three held-out folds (278–289 total pairs), then averaged those concordances. No pairs span folds. Events and failures describe the 60% checkpoint. Selection diagnostics cover the decisions after the common start through 60%.

**Why the coverage score differs from the original table.** The [original benchmark](RESULTS.md) used the raw maximum and gave 0.70345 at 60%. Step 8 follows the [Step 7 tie convention](../docs/intervals_protocol.md) across policies, using the first candidate within 10⁻¹² of the maximum in the shared permutation. Recounting both ledgers found 48 changed coverage orders and 30 changed sets by 60% across 150 trajectories. The largest gap from the maximum for either choice at the first disagreement was 1.73e-18. Tiny numerical differences can change which outcomes are purchased. Random and full-review concordance reproduce the earlier results within 10⁻¹². Use the matched Step 8 comparison for this experiment.

The source had already informed model development. Even the held-out scores here cannot provide independent validation of the design. [Step 7](STATISTICAL_VALIDATION.md) explains why the uncertainty from repeatedly developing a selector is different from that of a fixed model. The [independent cohort assessment](VALIDATION_READINESS.md) remains open.

## What this contributes and what to test next

The reusable result is a testable selection rule and a matched comparison with established simpler objectives when both event status and follow-up duration are hidden until review. The [prior-work review](../docs/ordering_prior_art.md) identifies precedents for these ingredients. Mathematical priority, a reliable incremental advantage and clinical utility all remain unestablished.

1. Keep the simpler reference policies. On fresh generated streams, compare sign information alone against log determinant alone with the same observation weights and budget. Freeze one primary contrast before inspecting new results. Both choices looked promising here, which makes this a new hypothesis.
2. Test whether early high-leverage reviews are where first-order information departs most from integrated sign information. Compare their actual selected records and downstream rankings. Preserve a no-signal control and a shift in follow-up.
3. For a real external experiment, obtain an independently eligible cohort with a compatible endpoint, baseline sampling, follow-up and assay processing. Keep the existing source out of any new claim of validation. No label savings, assay savings or individual predictions follow from Step 8.

## Reproduce and audit

Run from the project root with the locked environment. A fresh workspace needs `make setup`, `make fetch` and `make primary` first. The simulation alone can run after setup without biological downloads.

```sh
make ordering WORKERS=5
make ordering-verify
```

The combined target runs [simulation](../src/oncopredict/ordering.py), the [source check](../src/oncopredict/ordering_source.py), [analysis](../src/oncopredict/ordering_analysis.py) and [report generation](../src/oncopredict/ordering_report.py), including verification. Use `make ordering-report` to regenerate only the outputs from complete ledgers. Use `make ordering-verify` to check existing outputs without rewriting them.

- The verifier checks configuration and code hashes, the 3,600 simulation records, cohort counts, review sequences and support at each checkpoint. It replays the first and last replicate per setting and three source trajectories. It recounts held-out source comparisons and checks the previous coverage ledger. Sampled refits do not constitute an exhaustive independent reimplementation.
- The [separate arithmetic check](../scripts/audit_ordering.py) runs as part of verification or with `make ordering-audit`. It recomputes 324 paired simulation contrasts from individual experiments and 37 source concordances using the original follow-up fields and stored scores. It uses the Python standard library and shares no scoring implementation with the study package.
- The [CSV](ordering_results.csv) has one row per generated setting and policy. Paired contrasts use candidate minus policy for C60 and area, then policy at 60% minus full review. Columns ending in `below_minus_002` count differences below −0.020. The [plot](ordering_contrasts.svg) uses only generated results. Local ledgers and participant-level scores stay under `runs/`. No external participants were scored.
