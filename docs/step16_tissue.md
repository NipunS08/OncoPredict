# Step 16 · Can three tissue studies supply individual follow-up?

**Checked 15 December 2026.** None of the three releases yielded a verified link from an eligible precursor biopsy to both an individual's outcome and their time to cancer or last follow-up. Keep the [cohort assignments](../configs/cohort_roles.tsv) unchanged. This review updates the [earlier follow-up audit](../reports/FOLLOWUP_AUDIT.md). No external predictions were made.

## Brescia · All three supplements inspected

[Gurizzan et al., methods and results](https://iris.unibs.it/retrieve/503f2741-d2f7-4956-a69a-e5ce5a4ddd98/1-s2.0-S1368837525004129-main.pdf#page=3) measured months from histological diagnosis to cancer in the same area. Among 66 people treated by excision, 15 developed cancer and 22 had a recurrence of an oral potentially malignant disorder. Count only the former as transformations. Median follow-up was 53 months. Seven participants had carcinoma in situ, so eligibility for a precursor study also needs review.

The [GSE302239](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302239) sample characteristics cover tissue, cluster, gender and age. The publisher's public files resolved the earlier access question.

| File | Contents verified directly |
|---|---|
| [Supplementary Data 1](https://ars.els-cdn.com/content/image/1-s2.0-S1368837525004129-mmc1.pdf) | Survival curves and numbers at risk by leukoplakia grouping |
| [Supplementary Data 2](https://ars.els-cdn.com/content/image/1-s2.0-S1368837525004129-mmc2.pdf) | Survival curves and numbers at risk by signature group |
| [Supplementary Data 3](https://ars.els-cdn.com/content/image/1-s2.0-S1368837525004129-mmc3.xlsx) | One worksheet spanning A1–F4 with univariable and multivariable hazard ratios and confidence intervals |

None supplies a clinical key. Even an accurate reconstruction of a curve would leave the correspondence to tissue profiles unknown.

## Taiwan · Grouped follow-up only

[Chen et al.](https://www.nature.com/articles/s41416-026-03486-y) describe 18 progressive and 22 nonprogressive tissue profiles. Their longitudinal saliva analysis of 749 people cannot supply tissue outcomes. [GSE305747](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305747) provides patient, specimen, tissue and transformation fields. One positive patient code occurs twice, yielding 39 distinct codes. The study design leaves the year cutoff unspecified.

Rechecking [Supplementary Table S1](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41416-026-03486-y/MediaObjects/41416_2026_3486_MOESM1_ESM.doc) against the [archived copy's checksum](../configs/followup_sources.tsv) confirmed these counts.

| Recorded transformation | 1–2 years | 2–3 | 3–4 | 4–5 | Over 5 | Total |
|---|---:|---:|---:|---:|---:|---:|
| Yes | 4 | 7 | 2 | 2 | 2 | 17 |
| No | 0 | 0 | 0 | 1 | 21 | 22 |

The table describes follow-up bands. It gives no individual durations, exact event dates or ordering for the repeated specimens. A fixed-year outcome cannot be assigned from these counts. The [status-only protocol](status_only_protocol.md) remains conditional on verifying biopsy chronology and assay compatibility.

## Newcastle · Additional numeric summaries

[Sathasivam et al., §§2.1 and 3](https://researchonline.jcu.edu.au/68421/1/68421.pdf#page=3) defined transformation as squamous cell carcinoma at least six months after the initial diagnosis of an oral potentially malignant disorder. The authors recorded time to transformation or last follow-up. The [2018 Newcastle thesis](https://theses.ncl.ac.uk/jspui/handle/10443/4595?mode=full) describes a 20-case RNA sequencing subset drawn from 65 people. [Table 6.1, printed page 136](https://theses.ncl.ac.uk/jspui/bitstream/10443/4595/1/Sathasivam%20HP%202018%20%2812mth%29.pdf) reports medians of 17 months to transformation among 10 cases and 28 months to last follow-up among 10 nontransformers. The indexed thesis text was readable, although a direct download returned an empty response during this check.

These group summaries supply no verified mapping to [GSE156208](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156208). Its sample characteristics give condition alone, and its source field describes carcinoma despite the paper's precursor-biopsy design. The paper identifies Table S1 as gene ontology enrichment. The spreadsheet itself returned HTTP 403 and remains unverified. Keep the tissue discrepancy and any overlap with later UK panels unresolved.

**Reopening criterion.** Require a documented link from each expression profile to an eligible index specimen, a defined event flag and elapsed time with units and censoring rules. Resolve specimen repeats and prior cancer history before considering external survival evaluation.
