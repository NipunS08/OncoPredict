# Does choosing whose follow-up to review improve prediction?

**Local study · 2026-12-14 · [Protocol](../docs/protocol.md) · [Data audit](reproduction.md) · [Model comparisons](comparators.md) · [Simulations](simulation.md)**

## Finding

Coverage reached **0.6994** versus **0.6801** for random review on the prespecified 40–80% learning-curve measure. The paired difference was **+0.0193** with an exploratory 95% bootstrap interval of **[-0.0237, +0.0500]**. The interval includes zero. Both a disadvantage and a benefit remain plausible. The point estimate fell short of the proposed +0.020 target. An equal-cost gain in ranking alone cannot establish a specific number of labels saved.

The experiment used existing gene expression from 62 baseline biopsies with 21 recorded oral cancers and 41 censored follow-ups in [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549). We simulated paying for a follow-up record, including when it was censored. Every baseline expression profile was already available in its training pool. These results cannot quantify savings on assays or prospective follow-up.

## What the numbers mean

With only two molecular inputs, the ridge Cox model gives each held-out person a ranking score. For every comparable pair in the same test fold, the earlier observed cancer should have the larger score. A score tie earns half credit. We exclude ties in time. A concordance of 0.70 means correct ordering of roughly seven in ten comparable pairs. It gives no individual probability of developing cancer.

Random review follows a shuffled list. Coverage starts with that same list through 20%, then chooses profiles that most improve representation of the training pool, measured by proximity to the nearest reviewed profile. Both refit the same model. At each checkpoint we divide the sum of correctly ordered pairs by the sum of comparable pairs across the three held-out folds. We then average across 10 partitions and five initial lists. The primary measure is ¼ C₄₀ + ½ C₆₀ + ¼ C₈₀. The unit is a person, even though each person participates repeatedly.

| Budget | Reviews | Random C | Coverage C | Gain | Reviewed events R / C | Failed fits R / C | Both usable / 150 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 5% | 3 | 0.5031 | 0.5031 | +0.0000 | 1.10 / 1.10 | 98.7% / 98.7% | 2 |
| 10% | 5 | 0.5187 | 0.5187 | +0.0000 | 1.73 / 1.73 | 81.3% / 81.3% | 28 |
| 20% | 9 | 0.5910 | 0.5910 | +0.0000 | 3.09 / 3.09 | 30.7% / 30.7% | 104 |
| 40% | 17 | 0.6620 | 0.6892 | +0.0273 | 5.75 / 5.67 | 1.3% / 0.7% | 147 |
| 60% | 25–26 | 0.6828 | 0.7035 | +0.0206 | 8.46 / 8.65 | 0.0% / 0.0% | 150 |
| 80% | 33–34 | 0.6929 | 0.7015 | +0.0086 | 11.21 / 11.83 | 0.0% / 0.0% | 150 |
| 100% | 41–42 | 0.7011 | 0.7011 | +0.0000 | 14.00 / 14.00 | 0.0% / 0.0% | 150 |

R and C denote random and coverage. Reviewed event counts are means. A failed fit receives a constant score and remains in the primary curve. The 5%, 10% and 20% rows are feasibility diagnostics only. Three or five reviews rarely produced a usable fit. All orders converge at full review. There were 278–289 comparable held-out pairs per partition and 0 folds without pairs. The failure and missing-pair limits in Section 8.2 were satisfied for the primary budgets.

Recounting from the private ledgers reproduced all ten policy curves and confirmed that each of random and coverage reproduced its own orders and scores in a separate run. Restricting comparisons to folds with two usable fits gave +0.0188 (50/50 complete partition–start combinations). That restriction selects on training outcomes, so the primary analysis keeps failures.

## How stable is the difference?

- Averaging the five starts within each partition gave 8/10 positive effects and a range of [-0.0089, +0.0610]. Across all 50 partition–start combinations the SD was 0.0374. These quantities describe algorithm variability. Split repetitions share patients.
- Each paired bootstrap draw resampled 62 people, grouped duplicate copies, repartitioned, scaled the features, selected records and refitted at all three primary budgets. Multiplicities weight the pool coverage, scaling, model and test pairs. Each distinct individual costs one review. The kernel uses distances between distinct profiles. **1000 of 1000** draws were scorable. They averaged 39.5 distinct people (range 31–49) and 13.4 distinct events. Smaller pools change the selection problem. Percentile intervals may have poor coverage.
- Interval stability by prefix of the same draws was 100 draws [-0.0200, +0.0492] · 500 draws [-0.0239, +0.0493] · 1000 draws [-0.0237, +0.0500]. The resampled mean difference was +0.0159. See the separate [null simulation](interval_check.md) for a limited coverage check.
- Deleting one person and rebuilding the entire primary contrast yielded 62/62 positive estimates, range [+0.0114, +0.0450]. Deletion also changes partitions and review orders. It cannot isolate causal influence.
- In a **separate signal check** the full-budget C was 0.7011. Of 999 random reassignments of paired times and event indicators, 5 met or exceeded that score (null mean 0.4978). Each reassignment rebuilt the event-balanced splits. This diagnostic assumes exchangeability across the selected sample, which clinical and processing strata may violate. It does not test whether a selection policy helps. A [second check](strata.md) restricts reassignment to people with the same baseline grade and treatment arm.

## Exploratory selection methods

| Selection rule | Mean area | Δ vs random | Δ vs coverage | Mean reviews reverting to coverage |
|---|---:|---:|---:|---:|
| Random | 0.6801 | +0.0000 | -0.0193 | 0.00 |
| Coverage | 0.6994 | +0.0193 | +0.0000 | 0.00 |
| Farthest first | 0.7053 | +0.0251 | +0.0059 | 0.00 |
| Grade-weighted coverage | 0.7014 | +0.0212 | +0.0020 | 0.00 |
| Order disagreement + coverage | 0.6972 | +0.0170 | -0.0022 | 8.27 |
| Entropy filter + coverage | 0.6909 | +0.0108 | -0.0085 | 1.16 |
| Three-year entropy | 0.6852 | +0.0051 | -0.0142 | 1.16 |
| Comparable yield + coverage | 0.7019 | +0.0217 | +0.0025 | 8.27 |
| Undiscounted disagreement + coverage | 0.6954 | +0.0153 | -0.0040 | 8.27 |
| Order disagreement alone | 0.6940 | +0.0139 | -0.0054 | 8.27 |

For the proposed method, each two-person batch uses a bootstrap committee on already reviewed records. It asks whether fitted models disagree about ordering each candidate against observed event times, discounted by estimated probability that the order will be observable. It adds that utility to coverage at a fixed 25% weight. A final single-person batch is allowed. When event support or committee convergence is insufficient, it reverts to coverage. The fallback column counts these substitutions after the initial nine reviews, through full review. This is distinct from a failed risk fit.

At 40%, 60% and 80% respectively, the proposed method changed the set of reviewed patients relative to coverage in **51 / 145 / 150** of 150 trajectories. The order method's difference from plain coverage was **-0.0022**. The added complexity showed no clear advantage. The real-data comparison ran before the simulation study finished. Treat this as exploratory. Committee members count event rows with replacement in the three-event fit check. The outer gate requires six distinct reviewed event patients. Every primary fit uses the distinct-person rule. The other comparisons are descriptive. Picking the largest row on these same patients would bias the performance estimate.

The [review-cost analysis](costs.md) compares selected grades, censoring, training-pair yield, overlap and illustrative unequal review costs. The [simulation study](simulation.md) tests the policies under controlled distributions.

## Sensitivity analyses

| Variation | Random area | Coverage area | Gain |
|---|---:|---:|---:|
| Ridge 0.1 | 0.6817 | 0.7011 | +0.0195 |
| Ridge 10 | 0.6766 | 0.6987 | +0.0221 |
| No event stratification | 0.6546 | 0.6790 | +0.0244 |
| Six-month landmark, n = 61 | 0.6219 | 0.6575 | +0.0356 |

The landmark requires observation beyond six months without an earlier recorded event, then subtracts six months from follow-up. It changes the population. The penalty and split variants were analysed separately. No variant replaces the original estimate.

## Interpretation and next decision

The leading limitation is the selected, outcome-enriched cohort. Joint preprocessing of the source arrays may carry information across splits. The public study supports one specimen per participant, though we lack a separate patient crosswalk. Censoring and clinical follow-up can affect which pairs are comparable. No independently validated absolute risks, treatment recommendations or single-cell predictions follow from this study.

Retain random review as the default comparison. Before testing a stronger claim, seek a separate cohort with compatible baseline assays and dated cancer outcomes. Compare simple geometry against the proposed method there without retuning on validation data. The [reproduction and transport audit](reproduction.md) records why the candidate spatial panel was insufficient. See the [model card](../docs/model_card.md) for use limits.

Rebuild with `make report` after the study runs. The local [analysis specification](../docs/protocol.md) and [configuration](../configs/protocol.json) define the computation. Hashes and timing are in `runs/` alongside private fold records. Only the aggregate fields required for the demo enter `web/results.js`.
