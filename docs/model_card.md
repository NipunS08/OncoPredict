# OncoPredict model card

**Version GSE26549-baseline-v1 · local methods research · December 14, 2026**

This study estimates how the order of reviewing follow-up records affects held-out ranking. The model family is fixed across the primary comparisons. It is an evaluation pipeline with repeated research fits. There is no deployable patient predictor.

[Step 8](../reports/ORDERING.md) adds an exploratory [record selection rule](ordering_derivation.md) that uses two auxiliary models to decide which follow-up outcome to review. It leaves the predictor and historical benchmark below unchanged. The primary simulation did not establish an advantage over coverage.

## Population and label

- [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549) contains one deposited microarray per reported trial participant. We used 62 baseline biopsies and excluded 24 month-three biopsies. The [study audit](../reports/reproduction.md) describes quality filtering, outcome enrichment and the assumption of distinct people.
- The target is time from trial entry to recorded oral cancer under the study's follow-up and treatment conditions. The [original data dictionary](https://doi.org/10.1158/1940-6207.22524342.v1) defines the clock. Patients without a recorded cancer contribute their last observed follow-up time. Their subsequent status is unknown.
- There are 21 recorded events and 41 censored observations in the analysis cohort. Baseline pathology labels are hyperplasia in 40 people and dysplasia in 22. Trial arm and grade are used for diagnostics and named controls only. No public tissue lineage or lesion-to-tumour link was inferred.
- A review in the simulated training pool reveals time and status together. All baseline molecular features are available before review. The held-out outcomes used for research evaluation would also need to be collected in practice. Their cost is outside the simulated training budget.

## Representation and risk score

Within each array we collapse probe clusters sharing a unique mapped symbol by median. Over the 19,036 retained symbols, let $r_{ig}$ denote the average rank of gene $g$ in person $i$. For each predeclared pathway $P$ with measurable members $P^*$,

$$
x_{iP} = \frac{1}{|P^*|}\sum_{g\in P^*}
\left(\frac{r_{ig}-1}{19036-1}-\frac12\right).
$$

The two sets are E2F targets and inflammatory response from [MSigDB Hallmarks](https://doi.org/10.1016/j.cels.2015.12.004). They cover cell-cycle and inflammatory expression patterns. Their scores can also reflect cell composition, RNA quality and platform characteristics. Pathway activity and causal mechanisms cannot be inferred from these two averages.

Use the mean and population SD of the **outer training pool** to standardize each score into $z_i$. At each review budget fit a ridge Cox model on reviewed records $L$. If $D$ cancer events are present, minimize

$$
-\ell_{\mathrm{Efron}}(\beta \mid L)/D+\|\beta\|_2^2/2.
$$

A larger $z_i^\top\hat\beta$ ranks an individual earlier in time. The linear score has no absolute risk interpretation. The likelihood assumes proportional hazards and conditions on available risk sets. Neither proportional hazards nor non-informative censoring is assured in this study. With fewer than three distinct reviewed events, no usable training pair or unresolved fitting failure, use constant scores and record the reason. Failing to fit is part of the policy's performance.

## How records are chosen

For a training pool $U$, let $K(i,j)=\exp(-\|z_i-z_j\|^2/(2s^2))$, where $s$ is the median positive pairwise distance in that pool. If all profiles coincide, use a constant kernel. With uniform weights, coverage is

$$
F(L)=|U|^{-1}\sum_{i\in U}\max_{j\in L}K(i,j).
$$

Begin with a common random permutation through 20% of the pool. Random review continues down that list. Coverage selects the candidate giving the largest increase in $F$, using that list to resolve ties. These two policies do not see outcomes when constructing the rest of the order. Both retrain on the records they actually purchased.

The exploratory order policy uses 20 bootstrap refits on previously paid records. For a reference event time, let $a_m,b_m$ be model $m$'s estimated probabilities that a candidate can be ordered before or after the reference. The remaining mass represents an unresolved ordering. Define $q_m=a_m+b_m$, $p_m=a_m/q_m$ and $w_m=q_m/\sum q_m$. Give zero weight to an unresolvable model. The utility for this reference is

$$
\bar q\left[h_2\!\left(\sum_m w_mp_m\right)-\sum_m w_m h_2(p_m)\right].
$$

Average over supported event times, then add 25% of the per-batch utility to 75% of the marginal coverage gain. The acquisition code divides each candidate's utility by the current batch size. It recomputes coverage within batches of up to two. This entropy difference measures committee disagreement. It has no guarantee of improving concordance or of estimating Bayesian information gain. Pooled censoring estimates on selectively reviewed records are particularly vulnerable to bias. [Implementation](../src/oncopredict/acquisition.py) · [Ablations](../reports/RESULTS.md)

## Evaluation and boundaries

| Evidence | Implication |
|---|---|
| Ten partitions, three folds, five paired starts. Shared prefixes and identical full-budget scores. | Estimates are repeated internal comparisons on 62 participants. Splits cannot increase the patient count. |
| +0.0193 coverage minus random, exploratory interval −0.0237 to +0.0500. | Either direction remains plausible. No validated efficiency improvement. |
| [Coverage at 60% minus full review](../reports/BUDGET.md) was +0.0024 with an exploratory interval of −0.0585 to +0.0360. | All four policies on both gene lists left open a loss larger than 0.020. That tolerance is illustrative. |
| [No eligible external survival group](../reports/VALIDATION_READINESS.md) among the 13 examined. | The [synthetic rehearsal](../reports/VALIDATION_REHEARSAL.md) and [automated checks](../reports/METHODS.md) provide no independent biological evaluation. Human review is pending. |
| Full-budget two-score concordance 0.701. Simpler and alternative inputs were competitive. | Evidence of internal ranking must be separated from evidence that choosing labels helps. |
| At three years 12 events, 45 known non-events and five unknown statuses. Logistic AUROC 0.814 with mean sensitivity 0.125 at a fixed 0.5 cutoff. | Useful discrimination can coexist with poor threshold behaviour. These figures have no clinical decision interpretation. |
| Joint source RMA, selective sampling, limited metadata on processing batches, historical treatment arms, very few events. | Chronological transport, calibration, subgroup fairness and technical robustness remain unestablished. |

Do not use these results for patient counselling, screening, triage, clinical decisions, selecting treatment, or predicting the fate of individual cells. No clinical interface, model upload, persisted clinical weights or public service is provided. Future use outside this methods comparison would require a separately specified purpose, appropriate governance and much stronger evidence.
