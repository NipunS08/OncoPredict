# OncoPredict · Step 1 — find an independent cohort

**Update.** The [Step 2 follow-up audit](FOLLOWUP_AUDIT.md) adds BioSample, sequencing-run, spatial and figure-level checks. It supersedes this initial assessment where new fields were recovered.

The [Step 3 compatibility study](COMPATIBILITY.md) tested a shared gene reference on GSE26549. [Step 4](BUDGET.md) compared four acquisition strategies with full review. The [Step 5 rehearsal](VALIDATION_REHEARSAL.md) used synthetic data only. Independent survival testing remains blocked by [missing follow-up and assay evidence](VALIDATION_READINESS.md). The table below preserves the original sequence.

**14 December 2026 · Data audit complete · External survival validation remains open**

The [first benchmark](RESULTS.md) used 62 baseline biopsies and 21 recorded oral cancers. The question for this step was whether another cohort could test the same ranking of time to oral cancer. **No new cohort passed every check.** The most actionable public lead is [GSE305747](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305747). It adds a possible *separate* evaluation of observed transformation status in 39 people, subject to the checks below. We kept all candidates out of training and computed no new predictive scores.

[164 GEO search results](geo_search.tsv) · [22 additional source files and checksums](../configs/validation_sources.tsv) · [Audit code](../src/oncopredict/screen.py) · [Original validation requirements](../PROJECT_PLAN.md#8-experimental-methodology)

## What to do in order

**Step 6 update, 14 December 2026.** The [methods report](METHODS.md) and [local preview](../web/index.html) are ready for review. The [review checklist](../docs/review_checklist.md) separates completed internal checks from the three human assessments. No contact or release has taken place. The Step 5 data gap remains open.

| Step | Work | Evidence required to move forward |
|---|---|---|
| **1. Screen cohorts — done** | Look for independent, noninvasive index oral tissue linked to later invasive cancer. Check actual files, patient grouping, timing, gene coverage and assay type. | The tables below identify viable leads and explicit reasons to withhold scoring. |
| **2. Resolve the missing data** | Prioritize the Taiwan tissue series, then Newcastle and Brescia. Seek the limited follow-up fields listed below through an approved route. Confirm overlap and tissue timing. | Verified follow-up per person or a written decision to pursue a separate status-only question. |
| **3. Freeze a compatible analysis** | Document common genes, handling of duplicate measurements, sample inclusion, model fitting, reference cohort and evaluation before generating any target predictions. | A protocol and data checks that another researcher can reproduce. The original 19,036-gene ranking universe differs from every candidate here. |
| **4. Develop the acquisition method** | On development data and simulations only, compare random, coverage, farthest-first and the order heuristic. Set a practically acceptable loss for a 60% versus 100% comparison with a statistician. | Fixed primary contrast, cost definition, uncertainty procedure and failure rule. Do not tune on an independent cohort. |
| **5. Run one locked independent test** | If survival labels are available, score frozen source models trained under each review budget on the same independent people. Measure uncertainty accounting for shared test patients. | Report ranking, uncertainty, event counts and failures. A test of one full-budget model alone cannot validate a label-selection policy. |
| **6. Review and communicate** | Have an oral pathologist, statistician and independent reproducer assess the evidence. Prepare a methods report, then update the offline demo after appropriate review. | Evidence and access terms support the stated claims. No patient-facing predictions or public deployment are planned in this step. |

## Best lead — Taiwan tissue RNA sequencing

[Chen et al.](https://doi.org/10.1038/s41416-026-03486-y) describe tissue profiling and a separate prospective saliva study. The large saliva cohort does **not** provide hundreds of extra tissue expression profiles. We checked the [tissue matrix metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305747/matrix/), [expression file](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305747/suppl/) and [supplementary Table S1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41416-026-03486-y/MediaObjects/41416_2026_3486_MOESM1_ESM.doc).

| Check | Observed | Decision |
|---|---|---|
| Linkage | All 40 expression columns matched distinct GEO library names. One patient code occurs twice with specimens 1 and 2. Both have a positive label. | Keep both records together. Confirm which biopsy is the index before using either. Never select the specimen from its outcome or score. |
| Outcome count | 18 positive and 22 negative profiles reduce to **17 patients with recorded transformation and 22 without**. Table S1 agrees. | Use the patient as the independent unit. The 17/39 fraction describes a selected sample. |
| Follow-up | GEO supplies a yes/no field. The series design leaves the time window unspecified. Table S1 gives follow-up bands. For example, 21 of 22 nonprogressors were followed for over five years. | Group totals do not identify who was observed for how long. Neither a Cox endpoint nor a per-patient fixed-horizon label can be recovered reliably. |
| Expression | 25,275 rows, 23,609 distinct gene names, 17,870 also found in the source. The deposited log₂ FPKM matrix has **295,871 missing entries out of 1,011,000 (29.3%)**. Another 749 values are below −100, with a minimum near −1,053. | Clarify zero handling, missing values and extreme values. Do not silently replace them with zeros, clip them or interpret them as ordinary measured expression. |
| Pathways | Across all 40 libraries, 11,879 source symbols have at least one finite measurement per library. These include **188/200 E2F** and **150/200 inflammatory-response** genes. | Clears the provisional 140-gene threshold in both pathways. This is a presence check. The rank reference, assay, duplicate rows and comparability still need resolution. |

**Recommended decision.** Preserve Taiwan as an independent candidate while pursuing exact times. If times cannot be obtained, define a new exploratory question about ranking *observed status during variable follow-up*. Evaluate only after confirming index tissue and cross-platform preprocessing. Use a patient-level AUROC with uncertainty and report the sampling design. Such a result cannot establish three-year risk, survival concordance or clinical utility. An assay-specific common-gene model would require refitting from source data under a new protocol. Choosing genes based on biological outcomes in Taiwan would compromise its independence.

## Other candidates

The numbers in the gene columns are counts shared with the original microarray out of 200 genes per pathway. With the exception of the Taiwan complete-measurement check, they refer to feature names present in a file or panel design. They do not establish per-person detection. In the original study there were 194 E2F and 193 inflammatory-response genes.

| Study | Independent units and outcomes recoverable | E2F / inflammatory | Why scoring is on hold |
|---|---|---:|---|
| [Newcastle GSE156208](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156208) · [paper](https://researchonline.jcu.edu.au/68421/1/68421.pdf) | 20 libraries matched 20 GEO titles after removing the Sample_ prefix. 10 transforming, 10 non-transforming. 60,504 Ensembl rows and 17,623 shared symbols. | 194 / 193 | The paper recorded times but no linked numeric table was verified. All source-name fields say oral squamous cell carcinoma while the paper describes precursor biopsies. Confirm index tissue, study clock and possible overlap with the later UK study. |
| [Brescia GSE302239](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302239) · [paper](https://doi.org/10.1016/j.oraloncology.2025.107583) | 66 expression libraries matched GEO titles. 60,107 Ensembl rows and 17,615 shared symbols. Baseline lesions were surgically excised. | 194 / 193 | GEO provides molecular subtype, sex and age. No linked event and duration fields were verified. Distinguish subsequent carcinoma from recurrent dysplasia and check the effect of excision. |
| [GSE227919](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE227nnn/GSE227919/suppl/) · [Khan et al.](https://doi.org/10.1186/s40246-023-00519-y) | 66 expression columns matched annotations. Among 39 dysplasia or non-reactive hyperkeratosis records, 3 progressed to carcinoma, 4 progressed to dysplasia, 8 were stable and 24 lacked status. | 193 / 181 | No duration or independent patient key in the annotation CSV. Keep the two carcinoma outcomes among baseline controls outside this precursor group. Four histologic progressions must not be called cancers or assumed cancer-free. |
| [Toronto GSE347584](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE347nnn/GSE347584/suppl/) · [Lavoie et al.](https://pubmed.ncbi.nlm.nih.gov/42808889/) | 160 regions and 59 patient keys. After QC, 37 people have documented baseline dysplasia and 29 have a baseline epithelial region. Fourteen of the 37 have a subsequent carcinoma sample. | 194 / 193 at panel design | The published 24 progressing and 23 matched nonprogressing cases need reconciliation with public samples. Absence of a later tumour specimen cannot establish a non-event. No patient time key verified. Spatial compartments differ from bulk tissue. |
| [Newcastle and Sunderland](https://zenodo.org/records/4643470) · [study](https://doi.org/10.1038/s41416-021-01411-z) | 56 and 66 columns. [Supplementary Figure 2](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41416-021-01411-z/MediaObjects/41416_2021_1411_MOESM1_ESM.docx) displays matching within-cohort sample codes and 20 and 23 observed transformations. | 9 / 2 | The graph is a lead to outcomes. No verified numeric time table was identified. The 38-gene NanoString panel cannot support the frozen scores. No graph-derived labels were used. |
| [GSE184944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184944) · [study](https://doi.org/10.1158/2767-9764.CRC-21-0060) | 49 oral leukoplakia profiles, 730 symbol rows. | 7 / 82 | Limited immune panel. GEO histology categories describe existing disease. |
| [GSE202048](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202048/suppl/) · [study](https://doi.org/10.1007/s12672-023-00629-y) | Nine precursor samples and paired margins. The precursor table has 18 columns with 17 distinct names. | 193 / 191 | Duplicate header and no verified future malignancy table. Current tissue class cannot substitute for future cancer. |
| [GSE324769](reproduction.md) | 15 dysplasia biopsies among 42 specimens. | At most 59 / 114 on the entire panel | Already excluded in the initial audit. Multiple regions cannot increase the participant count. |

### Additional checks and limits

- [GSE351967](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE351nnn/GSE351967/matrix/) contains 16 spatial records, eight dysplasia/cancer profiles from four donors and 24 cell-line profiles on three platforms. Treating the 48 records as 48 independent baseline patients would be incorrect. The spatial grouping lacks the required patient-level time key.
- [GSE62809](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE62nnn/GSE62809/matrix/) has ten progressive and ten nonprogressive leukoplakia specimens with small-RNA profiling. It could motivate a separate microRNA study. [GSE72627](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE72nnn/GSE72627/matrix/) contains paired normal and moderate dysplasia specimens from three people. Neither supports this validation.
- [Jiang et al., preprint](https://www.biorxiv.org/content/10.64898/2026.09.17.751597v1.full) report five-year progression groups. A usable public donor-to-outcome table was not verified. [Wils et al.](https://pubmed.ncbi.nlm.nih.gov/40728388/) studied sequential genetic alterations in transforming lesions. Such data do not supply a comparison group of nonprogressing transcriptomes.
- These checks cannot establish that no suitable cohort exists. Restricted data, unpublished keys and other repositories may change the decision. No single-cell lineage-to-future-cancer dataset was verified here.

## What would unlock a valid evaluation

The following is a request specification for a future supervised data inquiry. **No correspondence was sent.** Avoid names, medical record numbers and exact dates.

1. A study-local patient key linked to the deposited sample/library code, an index-biopsy flag and documentation of repeated specimens.
2. Confirmation that the index sample predates invasive disease, whether previous oral cancers were excluded and whether the event is same-site or any oral cancer.
3. The time origin, elapsed follow-up in declared units, first invasive oral cancer indicator, censoring definition and any competing death information. Confirm how recurrent dysplasia was handled.
4. Selection criteria, overlap with other studies, prior treatment or excision, and assay preprocessing. For Taiwan, clarify missing values, very negative log values, repeated symbols and which of the repeated biopsies is the intended index.
5. Permitted uses and an approved route for access. No patient-level records should be emailed or committed to version control.

## Search and reproducibility

On 14 December 2026, a broad human-series search in [NCBI GEO DataSets](https://www.ncbi.nlm.nih.gov/gds/) returned 164 accessions. We retrieved titles and summaries, then inspected study files for ten candidates and used two earlier audits. The [catalogue](geo_search.tsv) labels those levels of review separately. Many hits are unrelated because the query is intentionally broad. The remaining 152 entries were not all audited at file level. The catalogue is a dated snapshot, not a systematic-review claim. Supplementary information and non-GEO leads were reviewed separately.

<details>
<summary>Search expression supplied to NCBI ESearch, database gds</summary>

```text
("leukoplakia" OR "erythroplakia" OR "OPMD" OR "PVL" OR "precancerous lesions of the mouth" OR (("oral" OR "mouth" OR "tongue" OR "buccal" OR "gingiva" OR "head and neck" OR "OSCC") AND (precancer* OR pre-cancer* OR premalign* OR pre-malign* OR preneoplas* OR pre-neoplas* OR dysplas* OR "malignant transformation" OR "malignant progression" OR "cancer development" OR "malignant conversion" OR "oral cancer risk" OR "potentially malignant" OR "cancer free survival" OR "oral submucous fibrosis"))) AND "Homo sapiens"[Organism] AND gse[Entry Type]
```

NCBI reported that the quoted phrase “precancerous lesions of the mouth” was unrecognized and ignored the stop words “of” and “the”. A narrower search returned 21 accessions, all contained in this snapshot.

</details>

Run `make setup` and `make screen-fetch` for a fresh checkout. Use `make screen` for a local repeat. The [manifest](../configs/validation_sources.tsv) pins 22 additional files. The existing [source files](../data/sources.tsv) define the reference. Ensembl IDs use the [2025.1 human MSigDB map](https://data.broadinstitute.org/gsea-msigdb/msigdb/annotations/human/Human_Ensembl_Gene_ID_MSigDB.v2025.1.Hs.chip). Other tables use exact symbol matching. For repeated gene rows in Taiwan, a symbol counts as present in a library if at least one row is finite. No imputation, normalization or model fitting was performed.

The audit writes aggregate results to `runs/cohort_screen.json`. Code checks joins, duplicate status consistency, gene availability, missing values and sample counts. Paper and figure interpretation requires manual review. Downloaded files remain under ignored local data paths. The original development cohort, protocol and results are unchanged.
