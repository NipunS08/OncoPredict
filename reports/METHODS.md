# Which follow-up records should we review first?

**OncoPredict · Methods report for independent review · 14 December 2026**

[Interactive comparison](../web/index.html#evidence) · [Full numerical results](BUDGET.md) · [Clinical endpoint](CLINICAL_CLAIMS.md) · [Statistical critique](STATISTICAL_REVIEW.md) · [Reproduction checks](RECOUNT.md) · [Open reviews](../docs/review_checklist.md)

## Decision in brief

A research team has molecular measurements for everyone in a historical study. It can afford to retrieve only some of the follow-up records needed to train a model. **Can it choose the records so the model still ranks future oral cancer events about as well as a model trained on every record?**

On 62 baseline participants, selecting records to represent the molecular profiles in the training pool gave a concordance of **0.7035** with 60% review and **0.7011** with full review. The difference was **+0.0024**, with an exploratory 95% interval of **−0.0585 to +0.0360**. At the lower end, the partial model would lose almost six correct orderings per 100 comparable pairs. The illustrative tolerance allowed only two.

**Keep the simpler coverage strategy as a benchmark.** The results leave open both a benefit and a meaningful loss. We cannot recommend a smaller review budget. At 60% review, changing the gene list changed the set selected by coverage in all 150 matched runs, even though mean ranking performance changed little. A replication should measure both performance and whom the policy selects.

## 1. Population and outcome

The [prevention trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC2645856/) randomized 167 people, of whom 162 remained eligible. In the [nested expression study](https://doi.org/10.1158/1940-6207.CAPR-10-0155), 153 frozen specimens were available. Twelve failed RNA quality checks. The researchers profiled all 35 remaining participants with recorded cancers and a random 51 of the 106 others. This sampling increased the event fraction. Treatment assignment was randomized in the trial. The order of reviewing records here was simulated retrospectively.

```text
86 deposited bulk microarrays with 35 recorded events
 ├── 24 month-three biopsies with 14 events     excluded from learning
 └── 62 baseline biopsies with 21 events        40 hyperplasia, 22 dysplasia
      ├── 41 or 42 in each training pool        expression available for all
      │    └── reveal follow-up only for selected records → fit ranking model
      └── 20 or 21 held out                     compare rankings within that fold
```

The unit is a participant, represented by one baseline array. This follows the paper and unique specimen labels. No separate participant crosswalk verifies identity. The [GEO deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549) and [supplementary dictionary](https://doi.org/10.1158/1940-6207.22524342.v1) supply years from trial inclusion and a recorded cancer indicator. The parent trial counted squamous cell carcinoma anywhere in the oral cavity. The data cannot identify the cell of origin or establish that the sampled lesion became malignant.

For participant $i$, observe $Y_i=\min(T_i,A_i)$ and event indicator $\delta_i$, where $T_i$ is time to a recorded cancer and $A_i$ is the end of observation. **41 people were censored.** Five participants had unknown status at year three, rising to 15 at year five. A censored record still costs one review and can contribute to an ordering before observation ends.

The [follow-up audit](reproduction.md) reproduced a median of 6.08 years among the 51 censored people in the full series. The paper's Table 1 lists 7.11 years. Reverse Kaplan–Meier medians were 6.98 years for all 86 and 6.27 for those at baseline. Different estimates answer different questions. The Table 1 discrepancy and the exact relation between biopsy and trial entry dates remain unresolved. We kept the deposited durations. The [source review](../docs/source_review.md) also explains why the historical prediction-error curve has not been replicated.

## 2. What the model and selectors can see

| Stage | Information available | Restriction |
|---|---|---|
| Prepare profiles | Jointly processed Affymetrix arrays, annotation and fixed [MSigDB Hallmarks](https://doi.org/10.1016/j.cels.2015.12.004) | The original joint RMA preprocessing predates our splits. It prevents a clean test of preprocessing a new array independently. |
| Partition participants | The evaluator uses event status to balance folds. | The policy sees only the training pool and its paid records. An unstratified check is reported [separately](RESULTS.md). |
| Select records | All training profiles, common starting order and any outcomes already reviewed | No held-out profiles, test outcomes or as-yet-unreviewed times enter policy decisions. |
| Fit and score | Reviewed outcomes, training-pool scaling and the fixed feature definition | Held-out scores are evaluated within their own fitted model. No tuning on the test folds. |

**Molecular representation.** Collapse uniquely mapped probe clusters for each symbol by their median. Rank the 19,036 genes within each specimen using midranks. Rescale each rank $r$ as $(r-1)/(G-1)-1/2$ for $G$ genes and take a mean over each measurable pathway. The original reference retained 194 of 200 E2F targets and 193 of 200 inflammatory response genes. Standardize both scores using the mean and population SD in the unlabelled training pool. Bulk expression mixes cell populations. These two scores do not isolate causal pathway activity.

**Ranking model.** With $D$ observed cancers among reviewed records $L$, the [ridge Cox fit](../src/oncopredict/survival.py) minimizes $-\ell_{\mathrm{Efron}}(\beta\mid L)/D+\|\beta\|^2/2$. Efron's method handles tied events in training. The fixed penalty restrains unstable coefficients. Larger $s_i=z_i^\top\hat\beta$ ranks a person earlier. The model provides no calibrated personal probability. Proportional hazards and independent censoring conditional on measured information remain uncertain. With fewer than three distinct reviewed event participants, no usable training pair or a failed fit, assign tied scores and retain the result.

**Competing review orders.** For training pool $U$ and reviewed set $L$, let $d$ be the median positive pairwise distance between standardized training profiles. The coverage objective is

$$
F(L)=\frac{1}{|U|}\sum_{i\in U}\max_{j\in L}
\exp\!\left(-\frac{\lVert z_i-z_j\rVert^2}{2d^2}\right).
$$

All policies begin with the same first nine records. The shuffled order resolves selection ties. Coverage uses a constant similarity if all profiles coincide.

| Policy | Next record | Main risk |
|---|---|---|
| Random | Continue the shuffled list. | At low budgets very few events may be reviewed. |
| Coverage | Maximize the increase in $F$. | Common profiles can dominate rare ones. Molecular similarity need not imply similar outcomes. |
| Farthest-first | Maximize distance to the nearest reviewed profile. | Outliers can dominate. |
| Order + coverage | Combine coverage with 25% weight on estimated disagreement about event ordering from 20 bootstrap fits. Discount orderings unlikely to be observable. | Sparse reviewed events can destabilize the committee. The method defaults to coverage when support is inadequate. |

The [model card](../docs/model_card.md) gives the entropy expression and per-batch scaling. This heuristic has no proven information-gain or performance guarantee. No claim of algorithmic priority is made.

## 3. Evaluation design

The [original protocol](../docs/protocol.md) was fixed locally after inspecting cohort counts and annotation yields, before the first held-out comparison. The [60% study](../docs/budget_protocol.md) followed inspection of the original curves. There was no public preregistration. The primary question compares coverage with random review at equal cost. The later question compares a smaller budget with full review. Changing the comparator changes the scientific claim.

1. Use ten event-stratified three-fold partitions with five paired starts per training fold. This gives 150 trajectories per policy and reference on the same 62 participants.
2. At 5%, 10%, 20%, 40%, 60%, 80% and 100%, round the fraction of the training pool up. Buy 3, 5, 9, 17, 25–26, 33–34 and 41–42 records respectively. The first three checkpoints share the same prefix. The 5% and 10% fits failed 98.7% and 81.3% of the time. They describe feasibility.
3. In each held-out fold count pairs with $\delta_i=1$ and $Y_i<Y_j$. Give 1 for $s_i>s_j$, ½ for equal scores and 0 otherwise. Omit equal times. Sum credits and comparable pairs across the three folds before dividing. Average these ratios over partitions and starts. Each partition had 278–289 comparable pairs. These pairs share people.
4. Compute $A=(C_{40}+2C_{60}+C_{80})/4$ for each policy. The original contrast is $A_{\rm coverage}-A_{\rm random}$. Keep each later 60% contrast separate.
5. For each of 1,000 draws, sample 62 participants with replacement and give each policy the same draw. Keep copies of a participant in one fold, charge once per distinct person and weight scaling, coverage, fitting and test pairs by multiplicity. Repeat selection and fitting. Use the first 250 matched draws for the committee at 60%. Take the 2.5th and 97.5th percentiles of paired differences. These exploratory intervals do not adjust for multiple comparisons.

**Worked example.** Suppose A has an event at year 1, B is censored at year 2 and C has an event at year 4. Scores of 0.7, 0.8 and 0.2 order A–C correctly and A–B incorrectly. B–C is unresolved because B's follow-up stopped. Concordance is 1/2. Reviewing all three records still costs three units.

## 4. What changed at a smaller budget?

| Question on the original reference | First C | Comparator C | Paired difference | Exploratory 95% interval |
|---|---:|---:|---:|---:|
| Coverage vs random, weighted across 40–80% | 0.6994 | 0.6801 | +0.0193 | −0.0237 to +0.0500 |
| Coverage vs random, 60% | 0.7035 | 0.6828 | +0.0206 | −0.0283 to +0.0620 |
| Coverage at 60% vs full | 0.7035 | 0.7011 | +0.0024 | −0.0585 to +0.0360 |
| Farthest-first vs coverage, 60% | 0.7091 | 0.7035 | +0.0056 | −0.0350 to +0.0449 |
| Order + coverage vs coverage, 60% | 0.6993 | 0.7035 | −0.0042 | −0.0174 to +0.0096 |

Differences use unrounded estimates. See the [primary experiment](RESULTS.md), [paired budget contrasts](BUDGET.md) and [six-decimal recount](RECOUNT.md).

![Paired differences between 60% and full review for four strategies on two gene lists. Every interval includes zero and losses beyond 0.020.](budget_intervals.svg)

**The 16 fewer records per training fold follow from the budget by design.** To support the illustrative loss bound, the lower endpoint would need to exceed −0.020. All eight intervals extend below even −0.030. The full model itself has a wide interval of 0.4793 to 0.8022. The project has established neither a clinically justified margin nor the usefulness of the reference model. Expression measurements for the whole pool and held-out follow-up are still needed. In a [cost sensitivity analysis](costs.md), charging two invented units for dysplasia and one for hyperplasia changed the original gain to +0.0211. No financial inference follows.

## 5. Findings that should change the next experiment

- **Measure selection stability.** An [assay availability check](COMPATIBILITY.md) fixed 11,879 shared symbols, including 188 E2F and 150 inflammatory genes. Only gene availability informed the reference from Taiwan. Repeating the experiment on the same 62 source participants gave 0.7070 at 60% and 0.7078 at full review. The 60% coverage sets overlapped by 83.6% on average, or 74.6% after removing the forced prefix. None of the 150 paired sets matched exactly. Prespecify a reference, report overlap beyond the common start and evaluate shifts in who is selected.
- **Report fallback rates.** The order committee reverted to coverage for 1,240 of 2,450 post-prefix selections through 60% on the original list. Its bootstrap fallback rate was 87.0%. [Requiring three distinct event participants inside each fit](BUDGET_COMMITTEE.md) changed 38 of 150 selected sets and moved C by +0.000623. There is little evidence here to justify added complexity.
- **Test the interval method.** The 62-person draws averaged only 39.46 distinct participants and 13.43 distinct events. This changes the available pool. A [reduced null check](interval_check.md) included zero 60/60 times. Coverage under realistic nonzero effects and selective observation remains unsettled. Repeated partitions and resampling cannot add patients.
- **Keep the original comparison visible.** At full review, two training-derived principal components scored 0.730 and E2F alone 0.711 in [additional comparisons](comparators.md). Picking a new winner on these outcomes risks optimism. The [permutation check](RESULTS.md) concerns signal in the full model, a different question from the value of choosing records.

## 6. What has been validated?

| Evidence | What it checks | Remaining uncertainty |
|---|---|---|
| [Simulation with repeated training](BUDGET_SIMULATION.md) | Under crossing hazards with 42 training profiles, coverage lost 0.0066 on average relative to full review. A loss above 0.020 occurred in 25% of repetitions. | Behaviour depends on the chosen generator. The [precision extension](BUDGET_PRECISION.md) followed inspection of simulation error. |
| [Synthetic frozen-model rehearsal](VALIDATION_REHEARSAL.md) | First pool, 598/600 intervals included the calculated population difference. In 20 additional training pools with 100 test cohorts of size 120 each, mean inclusion was 96.45%. | This is interval inclusion under a specified generator. It measures neither accuracy nor transport to new patients. Fixed predictors omit variation from refitting. |
| [Standalone recount](RECOUNT.md) | Recomputed 56 mean C values from 8,400 saved checkpoints and verified paired contrasts and interval endpoints within $10^{-12}$. | Uses saved predictions and per-draw statistics. |
| [Clean offline replay](../scripts/clean_replay.py) | Fresh locked Python 3.12 environment on the same machine, three cached source files and a frozen shared reference. Eight files matched byte for byte. Four additional summaries matched after removing elapsed time and worker metadata. | Shares code, inputs and hardware. It does not reproduce the literature search, independently derive the reference or supply human review. |
| [External eligibility review](VALIDATION_READINESS.md) | Zero of 13 reviewed groups qualified for independent time-to-event evaluation. No external participant was scored. | A compatible, disjoint cohort with documented baseline, event and censoring dates is still needed. A [status-only study](../docs/status_only_protocol.md) would have a different target. |

## 7. Disposition

**Local educational use and independent review only.** The [review packet](../docs/review_checklist.md) records what an oral pathologist, a statistician and an independent reproducer still need to assess. AI tools assisted implementation, analysis and drafting. No external human assessment, institutional determination, manuscript submission or website release is represented here.

For a subsequent study, distinguish scoring frozen predictors on new people from repeating the entire selection procedure in independently sampled development pools. Specify the target population, observation process, acceptable loss, minimum useful full-model performance, event support and precision before seeing new outcomes. Keep patient-level logs private. Use the [execution record](../docs/status.md) to track unresolved assumptions and deviations.
