# What can be reproduced from Saintigny et al.?

**Decision, 14 December 2026.** Reconstruct the study population and follow-up summaries. Treat a fresh fit as a reanalysis. The published “8%” describes a time-varying error curve. It cannot be converted into 92% classification accuracy or compared directly with OncoPredict’s concordance.

## Original study and time origin

| Check | Published evidence | Implication |
|---|---|---|
| Sampling | [Saintigny et al., 2011, Methods](https://doi.org/10.1158/1940-6207.CAPR-10-0155) reports 162 eligible trial participants, 153 frozen specimens and 12 RNA quality exclusions (4 of 39 cases, 8 of 114 others). Investigators included all 35 remaining cases and sampled 51 of 106 others. | The 86 profiled participants form an outcome-enriched sample. Its event fraction cannot estimate trial incidence. |
| Baseline characteristics | [Table 1, p. 221](https://aacrjournals.org/cancerpreventionresearch/article-pdf/4/2/218/2336721/218.pdf#page=4) lists 54 hyperplasias and 32 dysplasias. Treatment counts are 21 for beta-carotene plus retinyl palmitate, 47 for 13-cis-retinoic acid and 18 for retinyl palmitate alone. | Baseline histology is reported even for participants profiled later. Do not use histology timing to infer expression timing. |
| Event and clock | The [publisher’s Supplement 6 dictionary, p. 2](https://doi.org/10.1158/1940-6207.22524342.v1) defines years from **trial inclusion** to oral cancer or end of follow-up, with event coded 1. Biopsy timing is separate, coded 0 at baseline or 1 at three months. The paper identifies the event as oral squamous cell carcinoma. | Use trial inclusion for the released durations. Keep later biopsies out of the baseline prediction experiment. Exact biopsy dates and same-lesion transformation are unresolved. |
| Conflicting follow-up summaries | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549) gives 6.08 years. [Methods, p. 219](https://aacrjournals.org/cancerpreventionresearch/article-pdf/4/2/218/2336721/218.pdf#page=2) attributes 6.08 to the 51 without cancer. **Saintigny et al., [Table 1, p. 221](https://aacrjournals.org/cancerpreventionresearch/article-pdf/4/2/218/2336721/218.pdf#page=4)** gives **7.11 years** for censored observations in the included group, range 0.92–15.31. The [author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/pmid/21292635/) has the same table entry. | The [local replication](../reports/reproduction.md) gives 6.08 years (0.79–13.63) among 51 censored records and reverse Kaplan–Meier follow-up of 6.98 years across 86. The discrepancy with Table 1 remains unresolved. None of these summaries is a median time to cancer. |

## Why the exact error remains unresolved

[Table 2 and Figures 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3074595/) distinguish three models. The expression-only model lists 29 probe sets with rounded coefficients and selection frequencies across 100 runs. The combined model lists 23 plus age, baseline histology, ΔNp63 and podoplanin. The third uses only those four clinical and pathology variables. Figure 1 describes squared prediction error around 0.08 after year two for the first two models. Figure 2 shows a median split of the combined model on the development cohort. The authors explicitly flag training-data reuse. The separate five-year discriminant analysis has a different endpoint and sample.

The [publisher’s R script, Supplement 2, steps 1–4](https://doi.org/10.1158/1940-6207.22524354.v1) materially clarifies the evaluation.

- The script sets seed 124 and expects an ordered 86 × 29,096 matrix plus clinical annotations. It starts penalty optimization at 500. Preliminary five-fold Verweij cross-validation allows 150 steps. The 100 repeated fits allow 100 steps.
- Within each repetition, outcome-based selection on the complete matrix precedes error resampling. The reduced matrix goes to `peperr` with 20 `sub632` resamples. This permits evaluation outcomes to influence feature choice and may bias performance upward. The paper describes .632+ aggregation. Confirm the historical software defaults before equating that label with the resampling option.
- The plot averages pointwise error values and displays ±1 SD across runs. There is no single scalar 8% extraction rule. Exact replay requires reconstructing the local input tables from [Supplement 5](https://doi.org/10.1158/1940-6207.22524345.v1), the annotation and GEO, checking row order, coding and imputation, and recovering compatible R, package and random-number defaults. The script also references undeclared null-curve objects. The printed 29 coefficients alone cannot reconstruct this process.

A historical replay should retain the documented order of operations and label its bias. A separate assessment should repeat all outcome-dependent selection and tuning inside training folds. No historical R script was executed for this review.

## Later analyses of the same participants

[Foy et al., 2016](https://www.oncotarget.com/article/8321/text/) report reverse Kaplan–Meier median follow-up of 7 years (95% CI 5.6–8.6) for all 86 and describe a first-biopsy origin. The original data dictionary takes precedence for the deposited field. [Guo et al., 2026](https://doi.org/10.1111/eos.70157) report mean out-of-fold concordance 0.740 for a different 12-gene procedure using repeated nested validation on all 86. Both reuse the original cohort. Neither independently validates a baseline-only prediction model.
