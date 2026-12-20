# Cohort reproduction and independent validation audit

**We recovered the original participant and event counts and matched the follow-up median under one explicit convention.** The published prediction-error curve remains unreproduced. The independent spatial panel failed both molecular coverage requirements before outcome analysis.

## What was recovered

[Saintigny et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3074595/) reported 86 profiled participants, 35 oral cancers and median follow-up of 6.08 years. In the [public series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549), we found 86 unique specimen titles and array accessions with 35 events. All expression columns matched one metadata record by accession. The median time **among the 51 censored participants** is 6.08 years, matching the reported number to two decimals. The median of recorded times across all 86 is 4.955 years. The [published article](https://doi.org/10.1158/1940-6207.CAPR-10-0155) also lists 7.11 years (0.92–15.31) in Table 1, inconsistent with the public censored times, which range from 0.79 to 13.63 years. This difference remains unresolved.

Reversing event and censoring roles to estimate follow-up yields **6.98 years** across all 86 participants, consistent to one decimal with the 7.0 years in [Foy et al.](https://www.oncotarget.com/article/8321/text/). At a tied time we remove recorded cancers before computing the censoring jump. The baseline-only reverse Kaplan–Meier median was 6.27 years.

| Group | N | Events | Censored | Hyperplasia / dysplasia | Median observed years | Median censored years | KM at 3 y | KM at 5 y |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| All deposited specimens | 86 | 35 | 51 | 54 / 32 | 4.955 | 6.080 | 0.737 | 0.671 |
| Baseline only | 62 | 21 | 41 | 40 / 22 | 5.025 | 5.950 | 0.799 | 0.722 |
| Month-three tissue | 24 | 14 | 10 | 14 / 10 | 4.595 | 7.565 | 0.583 | 0.542 |

KM denotes the descriptive Kaplan–Meier estimate of remaining free of a recorded cancer. The rows use the deposited time axis and retain people censored before a horizon until their last observation. These are summaries of a selected sample. In particular, the month-three row is grouped by tissue availability after entry. It cannot estimate conditional survival beginning at month three. We excluded those profiles from every learning experiment. The [original supplementary data dictionary](https://doi.org/10.1158/1940-6207.22524342.v1) specifies years from trial inclusion. A [subsequent analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC6279331/) describes first biopsy as time zero. We use the deposited durations from trial entry, without assuming those two dates always coincide. The public matrix alone does not resolve every specimen and event date or verify same-site progression.

The [parent trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC2645856/) randomized 167 people, of whom 162 remained eligible to continue. The [expression study](https://doi.org/10.1158/1940-6207.CAPR-10-0155) retained 35 cases and a sample of 51 of 106 eligible noncases after specimen and quality filtering. We cannot reconstruct the excluded participants from the deposited 86 arrays. Each specimen is taken to represent one distinct person based on the expression study and the unique specimen labels. An independent participant crosswalk is unavailable.

The source's 29-transcript CoxBoost procedure and estimated prediction-error curve differ from this study's fixed two-score ridge Cox ranking. The [source review](../docs/source_review.md) describes the methods and missing pieces. The [Guo et al. study](https://doi.org/10.1111/eos.70157) reuses the same underlying series. Its model-selection procedure, cohort and folds are different. We have no independent test of that signature.

## Molecular compatibility

The source contains 29,096 transcript-cluster rows on [GPL6244](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244). Of those, 20,052 have a usable unambiguous symbol under this parser. Taking the within-specimen median across repeated symbols gives 19,036 gene symbols. We use average ranks for equal intensities. Each score averages ranks scaled to [−0.5, 0.5] within one specimen. The source used joint RMA processing upstream of our split. These within-array scores cannot reverse that dependence.

The target [GSE324769](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE324769) has a restricted spatial panel. Its [versioned probe definition](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE324nnn/GSE324769/suppl/GSE324769_Hs_R_NGS_CTA_v1.0.pkc.gz) has 1,779 distinct endogenous display names after controls are removed. We intersected exact symbols with the same two [MSigDB 2025.1 human Hallmark sets](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/). Each frozen set requires at least 20 genes and 70% coverage under Section 6 of the [plan](../PROJECT_PLAN.md).

| Pathway | Source array | Target spatial panel | Required count |
|---|---:|---:|---:|
| E2F targets | 194/200 (97%) | 59/200 (29.5%) | 140 |
| Inflammatory response | 193/200 (96.5%) | 114/200 (57%) | 140 |

**Transport decision — stop before scoring.** The spatial platform changes the within-sample rank reference and measures too few pathway members. The [study](https://doi.org/10.3389/fimmu.2026.1817749) also has multiple spatial regions per biopsy and different follow-up criteria. No target outcomes were used for scoring. A redesigned common-panel model would be a separate study requiring new development and validation.

[Download manifest](../data/sources.tsv) · [Panel URL and SHA-256](../src/oncopredict/reproduction.py) · [Primary results](RESULTS.md). Run `make audit` after `make fetch` to regenerate the numerical audit in `runs/reproduction.json`.
