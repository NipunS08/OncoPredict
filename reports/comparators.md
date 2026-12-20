# OncoPredict model comparisons

Exploratory internal evaluation on 62 baseline specimens from [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549). Each specimen is assumed to represent a different trial participant. The selected cohort contains 21 observed cancer events. Joint RMA processing predates our splits. The estimates cannot establish performance in new clinics or absolute individual risk.

## Full-review time-to-event models

With all training records reviewed, the two pathway scores gave mean concordance **0.701**. The E2F score alone gave **0.711** and two principal components gave **0.730**. There is little evidence here that the particular pair of pathways is essential. The comparisons share patients and serve as checks on the original choice of inputs.

| Ridge Cox inputs | Mean C (partition range) |
|---|---:|
| Constant | 0.500 (0.500–0.500) |
| Histology | 0.600 (0.580–0.613) |
| E2F only | 0.711 (0.686–0.731) |
| Inflammatory only | 0.461 (0.387–0.516) |
| Both pathways | 0.701 (0.603–0.749) |
| Both, ridge 0.1 | 0.706 (0.627–0.749) |
| Both, ridge 10 | 0.698 (0.603–0.733) |
| Pathways + histology | 0.673 (0.613–0.724) |
| Intensity median and SD | 0.439 (0.361–0.533) |
| Treatment arm | 0.439 (0.329–0.495) |
| Two principal components | 0.730 (0.689–0.788) |
| Two Gaussian projections | 0.574 (0.468–0.624) |

C counts strict time orderings with the earlier event observed and gives half credit for tied scores. We sum correct and comparable counts across the three held-out folds before division, then average over ten event-stratified partitions. Ranges summarize sensitivity to partitioning. They have no confidence-interval interpretation.

Per-specimen E2F targets and inflammatory response scores use mean within-array ranks. All models use training-pool scaling and an event-averaged Efron loss with ridge 1 unless shown. Histology distinguishes dysplasia from hyperplasia. Treatment arm is a one-hot diagnostic only. Median and standard deviation of mapped intensities are weak proxies for assay quality. These controls cannot rule out batch or composition effects. Principal components use centered training ranks and the Gaussian projection uses a single fixed draw on the same gene universe.

### Matched gene controls

Across **50** matched control replicates, mean C was **0.568 (0.508–0.609)** with **0** reaching the observed two-pathway C. Each training fold defines 25 strata by crossing quintiles of mean rank and rank SD across its profiles. Within each stratum we sample alternative genes without replacement, excluding both original pathways and preserving their sizes and shared membership. Control draws are deterministic within each fold and change across folds to keep matching independent of held-out profiles.

Averaging over fold-specific draws narrows the range relative to using a single fixed signature. This is a descriptive check. It supplies neither a permutation p-value nor proof of biological specificity. Matching omits coexpression and cellular composition.

## Model capacity at two review budgets

Both survival models use the same two pathway scores, random paid subsets and held-out patients. The 80% budget buys 33–34 reviews with five starts per partition. The 100% budget buys 41–42 reviews and needs one fit per fold. Every duration and censoring indicator purchased enters the survival loss.

| Budget | Ridge Cox, mean C (range) | Neural Cox, mean C (range) |
|---|---:|---:|
| 80% | 0.693 (0.571–0.747) | 0.686 (0.571–0.756) |
| 100% | 0.701 (0.603–0.749) | 0.696 (0.610–0.753) |

The neural Cox model has four tanh units and a linear output. It uses 120 full-batch gradient steps at 0.05 with an L2 penalty coefficient of 0.05. Both neural models use one initialization per fold shared across budgets. Model settings were fixed for these exploratory runs without an inner search. Single initializations and small training sets limit the interpretation of model differences.

## Three-year classification

Of 62 baseline records, **12** have events by year three and **45** are known event-free through that time, including later events. The **5** earlier censored records still cost one review each when selected, and contribute to neither binary loss nor scoring. These complete-status estimates may be biased by informative censoring. Observed prevalence among evaluable records is 12/57 (21.1%).

Training uses the two pathway scores. The controls are L2 logistic regression and linear SVM (C = 1), a 200-tree random forest (depth 2, minimum leaf size 5), 25 gradient-boosted stumps (rate 0.05), and a four-unit tanh MLP (120 full-batch Adam steps, learning rate 0.01, alpha 1). Fewer than five paid examples of either class triggers the same smoothed training prior for every classifier, (positives + 1) / (known + 2). All reported means retain those fits.

| Budget | Paid positives | Prior fallback folds | Single-class test folds | Expected AP under random ranking |
|---|---:|---:|---:|---:|
| 80% | 3–9 | 18/150 | 0/150 | 0.343 |
| 100% | 5–10 | 0/30 | 0/30 | 0.343 |

AUROC uses positive–negative pair counts as fold weights and noninterpolated average precision (AP) uses positive counts. Single-class test folds contribute to neither. Random AP averages over all possible untied orders at each fold’s class counts. A tied constant forecast instead yields each fold’s prevalence. Thresholds are ≥0.5 for probabilities and ≥0 for SVM margins. The Brier score is mean squared probability error, with no probability conversion for the SVM.

| Budget | Model | AUROC | AP | Precision | Recall | Specificity | F1 | Brier | TP / FP / TN / FN, first split |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| 80% | Smoothed prior | 0.500 | 0.234 | — | 0.000 | 1.000 | 0.000 | 0.173 | 0 / 0 / 45 / 12 |
| 80% | Logistic | 0.768 | 0.547 | 0.355 | 0.120 | 0.951 | 0.175 | 0.155 | 3 / 2 / 43 / 9 |
| 80% | Linear SVM | 0.768 | 0.547 | 0.435 | 0.192 | 0.936 | 0.257 | — | 3 / 4 / 41 / 9 |
| 80% | Forest | 0.713 | 0.487 | 0.352 (37/50) | 0.055 | 0.969 | 0.087 | 0.158 | 0 / 0 / 45 / 12 |
| 80% | Boosted stumps | 0.705 | 0.415 | 0.342 (48/50) | 0.128 | 0.942 | 0.180 | 0.161 | 2 / 4 / 41 / 10 |
| 80% | Binary MLP | 0.765 | 0.542 | 0.354 (48/50) | 0.133 | 0.944 | 0.185 | 0.157 | 3 / 3 / 42 / 9 |
| 100% | Smoothed prior | 0.500 | 0.234 | — | 0.000 | 1.000 | 0.000 | 0.172 | 0 / 0 / 45 / 12 |
| 100% | Logistic | 0.814 | 0.602 | 0.398 | 0.125 | 0.949 | 0.186 | 0.152 | 3 / 3 / 42 / 9 |
| 100% | Linear SVM | 0.815 | 0.605 | 0.462 | 0.200 | 0.933 | 0.271 | — | 3 / 4 / 41 / 9 |
| 100% | Forest | 0.746 | 0.531 | 0.381 (9/10) | 0.067 | 0.956 | 0.107 | 0.156 | 1 / 2 / 43 / 11 |
| 100% | Boosted stumps | 0.757 | 0.459 | 0.258 | 0.108 | 0.940 | 0.149 | 0.157 | 2 / 4 / 41 / 10 |
| 100% | Binary MLP | 0.813 | 0.599 | 0.324 | 0.150 | 0.936 | 0.199 | 0.152 | 4 / 5 / 40 / 8 |

Threshold metrics pool predictions across folds within each partition and start. We then average defined values across runs. A dash means unavailable or undefined. Parentheses indicate the fraction of runs with a defined value when some are missing. The final column shows counts for the first prespecified partition and start only. Every run evaluates the same 57 known outcomes. Repeated splits add no patients.

### Logistic calibration at full review

The first partition contributes one held-out prediction per evaluable patient. With only 12 events, these descriptive bins cannot establish calibration.

| Forecast bin | Count | Mean forecast | Observed fraction |
|---|---:|---:|---:|
| [0, 0.2) | 36 | 0.106 | 0.111 |
| [0.2, 0.5) | 15 | 0.319 | 0.333 |
| [0.5, 1] | 6 | 0.635 | 0.500 |

A model can rank many pairs correctly yet miss most events at a fixed threshold. Thresholds here are research diagnostics only. This small, outcome-enriched trial sample cannot resolve which algorithm would work best on independent patients.

Run `PYTHONPATH=src .venv/bin/python -m oncopredict.comparators` after data acquisition to regenerate this report and local aggregate results in `runs/comparators.json`. See the [analysis specification](../docs/protocol.md) and [project plan](../PROJECT_PLAN.md).
