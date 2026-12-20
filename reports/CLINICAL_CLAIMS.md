# Step 6 · What does a recorded oral cancer mean?

**14 December 2026 · Automated internal evidence review · Independent oral pathology review pending**

**Decision.** Keep the endpoint at the participant level. The evidence supports a retrospective comparison of ways to select historical follow-up records. It cannot establish that an individual cell or the biopsied lesion became malignant. No clinician has endorsed this assessment. This review involved no contact, data requests or external patient scoring.

### Suggested wording for a research summary

> We studied 62 participants who had oral lesion biopsies at trial entry. We used gene expression in the tissue to select which historical follow-up records to review for training. We then tested how well the model ranked participants by time to a recorded oral cancer. We remain uncertain whether reviewing fewer records preserves performance.

## Who entered the analysis?

| Population | Evidence | Implication |
|---|---|---|
| Prevention trial | The [parent trial, Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC2645856/) randomized **167** people. Five were removed, leaving **162** eligible to continue. | Use 167 for all randomized participants and 162 for the eligible group in the expression study. Treatment was randomized. Our record selection was simulated retrospectively. |
| Available tissue | [Saintigny et al., Methods](https://doi.org/10.1158/1940-6207.CAPR-10-0155) describe **153** frozen samples taken before a cancer diagnosis, either at baseline or three months. RNA quality exclusions removed 4 of 39 cases and 8 of 114 other samples. | Specimen availability, timing and quality narrowed the study population. |
| Expression study | All 35 remaining cases and a random 51 of the other 106 participants were profiled in [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549). | The 86 profiles overrepresent people who developed cancer. Their observed event fraction cannot estimate incidence. |
| Development study | The [local audit](reproduction.md) retained **62 baseline profiles**, including 40 classified as hyperplasia and 22 as dysplasia. It excluded 24 month-three profiles, including 14 recorded events. | Using later tissue would introduce information unavailable at entry. The paper and unique specimen titles support one profile per participant. An independent patient crosswalk is unavailable. |

The [trial eligibility criteria](https://ascopubs.org/doi/pdfdirect/10.1200/JCO.2008.17.1850?role=tab#page=2) covered adults with leukoplakia or erythroplakia and included dysplasia or selected extensive hyperplastic lesions. Calling everyone a patient with dysplasia misstates the cohort. Prior cancer exclusions were time limited. Avoid assuming lifelong absence of cancer or inferring the untreated course of disease from a prevention trial.

## What was observed?

The [trial’s secondary endpoint](https://pmc.ncbi.nlm.nih.gov/articles/PMC2645856/) counted a diagnosis of squamous cell carcinoma **anywhere in the oral cavity** after randomization. Three-month lesion response was a separate outcome. [Table 3 of a companion marker study](https://ascopubs.org/doi/pdfdirect/10.1200/JCO.2007.13.4072?role=tab#page=6) documents cancers at both the original and other sites. Its site counts cannot be assigned to the expression subset. Even anatomical agreement alone would leave the lineage of the cancer cells unknown.

Use the deposited durations in years from **trial inclusion**, as documented in the [supplementary dictionary](https://doi.org/10.1158/1940-6207.22524342.v1). The trial uses randomization and a [later analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC6279331/) describes first biopsy. Exact agreement between dates remains unverified. The [source review](../docs/source_review.md) also documents conflicting follow-up medians.

Of 62 baseline participants, **21 had a recorded cancer and 41 were censored**. Censoring ends observation. It leaves later status unknown. The [cohort audit](../src/oncopredict/cohort.py) reproduced by `make audit` gives these counts in `runs/reproduction.json` under `audit.horizons`.

| From trial inclusion | Cancer by horizon | Observed cancer-free through horizon | Follow-up ended too early to tell |
|---|---:|---:|---:|
| 3 years | 12 | 45 | 5 |
| 5 years | 16 | 31 | 15 |

## How to communicate performance

- **Ranking.** The [budget study](BUDGET.md) found concordance 0.7035 with 60% review and 0.7011 with full review. This measures ordering among comparable pairs in held-out folds. Neither a classification accuracy nor a personal cancer probability follows from it.
- **Workload.** Training used 16 fewer records per fold by design. The paired difference was +0.0024 with an exploratory 95% interval of −0.0585 to +0.0360. A loss larger than the provisional 0.020 tolerance remains plausible. Expression was available for everyone. These results cannot justify reducing surveillance, ordering fewer biopsies or promising cost savings. See the [statistical review](STATISTICAL_REVIEW.md).
- **Biology.** The two scores summarize E2F targets and inflammatory response in bulk tissue. Differences in cell composition could influence both scores. Avoid inferring a causal mechanism, cell fate or treatment response.
- **Generalization.** [Zero of 13 external groups](VALIDATION_READINESS.md) qualified for independent survival evaluation. The [synthetic rehearsal](VALIDATION_REHEARSAL.md) tested software. The [Taiwan status-only proposal](../docs/status_only_protocol.md) remains unexecuted and addresses a different outcome.

## Questions for an independent oral pathologist

| Open question | Evidence needed before expanding the claim |
|---|---|
| Were lesions noninvasive at collection, and how were cancers diagnosed soon after entry handled? | Review index pathology, biopsy dates and event dates before describing events as newly arising disease. |
| Which events occurred at the sampled site? Were recurrences, second primaries or multiple lesions distinguished? | Require linked pathology and site adjudication for a lesion-specific study. Retain the participant endpoint here. |
| Are the historical categories comparable with a proposed external cohort? | Document diagnostic criteria, prior cancers, treatments and tissue composition before pooling or interpreting differences by grade. |
| Could excision, death or differential surveillance alter the chance of recording cancer? | Review intervention dates, follow-up schedules, competing events and reasons for censoring with a statistician before estimating absolute risk. |

Keep these questions open until a reviewer documents the evidence and remaining limitations. This audit provides no basis for screening, triage or patient-level recommendations.
