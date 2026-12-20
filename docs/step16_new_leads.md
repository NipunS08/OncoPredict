# Step 16 · Independent oral tissue cohorts beyond the initial search

**15 December 2026 · One new lead, no new cohort cleared for scoring.** The [earlier screen](../reports/COHORT_SEARCH.md), [follow-up audit](../reports/FOLLOWUP_AUDIT.md) and [existing assignments](../configs/cohort_roles.tsv) define the comparison. A useful validation cohort needs a preinvasive index biopsy, compatible mRNA measurements and a verified link for each person to time until first invasive oral cancer or last cancer-free observation.

## Malaysia · A partial link in the public supplements

[Gan et al. (2022)](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.954567/full) report RNA sequencing of archived oral tissue. The article distinguishes the Malaysian study from its reanalysis of GSE26549. Do not add the five progressors and five nonprogressors in the latter comparison to the Malaysian count.

- **Linkage.** [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9479061.1/Table_1.xlsx) and [Supplementary Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC9479061.1/Table_3.xlsx) each contain 127 distinct specimen keys. All matched exactly between the assay and clinical tables. This does not establish 127 independent, eligible patients.
- **Follow-up.** Twelve moderate or severe dysplasia records had an RNA experiment, a known progression status and a duration of 2–50 months. Two progressed to oral squamous cell carcinoma and ten had no recorded progression. One of the twelve had a prior oral carcinoma and two had unknown histories. The duration accompanies diagnosis and last follow-up fields. I could not verify that the clock starts at the sequenced biopsy and stops at first invasive cancer for the two progressors.
- **Access.** [EGA study EGAS00001005520](https://www.ega-archive.org/studies/EGAS00001005520) describes 36 potentially malignant disorders, 14 benign controls and six cancers. The [controlled dataset](https://www.ega-archive.org/datasets/EGAD00001007970) displays ten samples. Reconcile this discrepancy before assuming the twelve relevant libraries are represented. The [authors’ code repository](https://github.com/BernardKBLee/OPMD_proj) lists two analysis notebooks. No public expression matrix linked to those twelve records was verified.

**Disposition.** Retain as a controlled-access lead. Even with verified clocks, matched libraries and assay coverage, two documented transformations would give little precision for comparing policies.

## Other leads checked

| Primary record | Reason to set aside |
|---|---|
| [EPOC study](https://doi.org/10.1002/cncr.34607) and [OralCancerPredict](https://pubmed.ncbi.nlm.nih.gov/41108137/) · [code](https://github.com/jaadeoye/OralCancerPredict) | Prospective invasive cancer outcomes in EPOC and time-to-event modelling in OralCancerPredict are relevant. The reported assays use immunofluorescence or immunohistochemistry. Neither report established a compatible tissue mRNA matrix. |
| [GSA Human HRA007439](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA007439) | Three patients had leukoplakia and carcinoma simultaneously. The single-cell profiles cannot demonstrate future transformation. |
| [Expression Atlas E-GEOD-30784](https://www.ebi.ac.uk/gxa/experiments/E-GEOD-30784) · [2026 time-to-transformation study](https://pubmed.ncbi.nlm.nih.gov/42949508/) | The first describes existing tissue classes. The second uses GSE26549 for longitudinal modelling. Neither establishes independent event times. |
| [Zenodo](https://zenodo.org/records/23695104) · [Mendeley Data](https://data.mendeley.com/datasets/bbmmm4wgr8) | Salivary metabolites and histopathology images answer different questions. |

## Search boundary

Searched for “oral epithelial dysplasia”, “oral leukoplakia” and “oral premalignant lesions” with “RNA sequencing”, “progressors”, “malignant transformation” or “oral cancer-free survival”. Checked indexed articles, supplements, GitHub, EGA, GSA Human, Zenodo, Mendeley Data, Figshare and EMBL-EBI. The [BioStudies](https://www.ebi.ac.uk/biostudies/) check inspected ArrayExpress and BioStudies submission titles among the first 100 hits or fewer per quoted dysplasia and leukoplakia query. This was a targeted search. No contact, access requests, uploads or patient scoring occurred.
