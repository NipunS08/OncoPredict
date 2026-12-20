# OncoPredict · Study summary for reviewers and collaborators

**Steps 1–27 · 20 December 2026 · Research and feasibility project, not a clinical tool**

[Methods report](METHODS.md) · [Manuscript draft](../manuscript/manuscript.md) · [Execution record](../docs/status.md) · [Review checklist](../docs/review_checklist.md) · [Validation readiness](VALIDATION_READINESS.md) · [Original plan](../PROJECT_PLAN.md)

## Project scope and completed work

The project began with a broad goal of predicting which nonmalignant cells might become cancerous. Available public data did not provide a verified individual-cell expression series linked to future malignant outcomes. The work therefore narrowed to a testable question using bulk gene expression from baseline oral premalignant lesions: can careful selection of follow-up records train a time-to-event ranking model with materially fewer labels?

The current analysis uses 62 baseline participants from GSE26549. It compares record-selection policies for a two-feature ridge Cox model and studies extensions through locked simulations. Work across the project includes:

- A detailed [master project plan](../PROJECT_PLAN.md), research review, data-source screen, feasibility decisions and a documented execution history.
- Reproducible data acquisition and processing for GSE26549, fixed Hallmark gene sets, patient-level splits, survival baselines, feature-selection comparisons and statistical sensitivity analyses.
- Synthetic data generators and a sequence of pre-specified simulation studies of uncertainty, active selection, transfer learning, neural survival models and pretrained expression representations.
- A verified assessment of the GenomicSuperSignature checkpoint. It failed the gene-coverage criteria before any patient-level transfer evaluation.
- A frozen full-review model and an aggregate-only scoring kit prepared for a future independent data holder. The current candidate validation cohort is too small for the planned precision.
- An offline interactive results demonstration, a methods manuscript draft, reporting checklist, reproducibility audits, citation and data statements, and release documentation.

The repository execution record includes Steps 1–21, 23–25 and 27. There is no separate Step 22 entry. Step 26, a website task, was skipped at the owner's request. No outreach draft has been sent, no manuscript has been submitted and no new clinical endpoint data have been received.

## The question and the short answer

A research team has baseline gene expression for everyone in a historical oral premalignancy study. It can afford to retrieve only some of the follow-up records needed to train a model of time to oral cancer. **Can choosing which records to review let a model rank future cancer events about as well as one trained on every record?**

**Not established.** In the only patient data analysed, every estimated gain or loss came with an interval wide enough to allow both a useful benefit and a meaningful loss. Across the later simulation studies, the more elaborate methods never reliably beat simple references. Those references are coverage-based or feature-only selection, linear ridge Cox and fixed Hallmark pathway scores. The evidence supports a **methods and feasibility study**. The next informative step is a locked replication in independent people. It cannot be another simulation.

## Data and design

- **Source.** [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549) is the expression study nested in a randomized oral cancer prevention trial. The analysis uses 62 baseline biopsies with 21 recorded oral cancers and 41 censored follow-ups. Each participant contributes one array. Month-three biopsies never enter training.
- **Costing.** Expression is available for the whole training pool. Each reviewed follow-up record costs one unit, whether it shows a cancer or is censored. Held-out participants are never charged to a strategy.
- **Model and metric.** Ridge Cox with two fixed Hallmark pathway features. Held-out Harrell concordance, aggregated over comparable pairs. A concordance of 0.70 means roughly seven in ten comparable pairs are ordered correctly. It is not an individual risk.
- **Protocol status.** The [protocol](../docs/protocol.md) and [configuration](../configs/protocol.json) were written locally before the first held-out comparison, but after cohort counts were inspected. There is no public preregistration. Each later step froze its own protocol and settings by SHA-256 before its outcome run.

## What the patient data showed

| Comparison | Estimate | 95% interval | Source |
|---|---:|---:|---|
| Coverage minus random review, weighted 40–80% curve | +0.0193 | −0.0237 to +0.0500 | [Results](RESULTS.md) |
| Coverage at 60% review minus full review | +0.0024 | −0.0585 to +0.0360 | [Budget study](BUDGET.md) |
| New selection rule minus coverage, descriptive check on the same 62 people | −0.00012 | — | [Step 8](ORDERING.md) |

All intervals are exploratory. The lower end of the 60% comparison would lose almost six correct orderings per 100 comparable pairs, compared with an illustrative tolerance of two. No policy cleared any of the three illustrative loss thresholds. Changing the gene list changed which participants coverage selected in all 150 matched runs at 60%, although mean performance changed little. A replication should therefore report *who* is selected, not only how well the model ranks.

## What the simulations established

Every row uses generated data. A row describes behaviour under a specified generator. None of them is evidence about patients.

| Step | Question | Finding |
|---|---|---|
| [5](VALIDATION_REHEARSAL.md), [7](STATISTICAL_VALIDATION.md) | Do the interval methods behave as intended? | Mean inclusion was 96.45% across 20 fresh training pools at a test size of 120. Nonzero-effect experiments covered selective follow-up and enrichment. |
| [8](ORDERING.md) | Does a new selection rule beat coverage? | +0.00372 (−0.00065 to +0.00810) across 3,600 paired experiments. Not established. |
| [Transfer](TRANSFER.md), [9–10](PRETRAINING.md) | Does learned pretraining help? | It helped synthetic-to-synthetic. PCA beat the masked autoencoder by 0.02023 on average across the learning curve. |
| [11](ACTIVE.md)–[15](BLEND.md) | Do adaptive, outcome-aware selectors help? | At 38 of 62 reviews, the final blend's gain over pooling was +0.00002 (−0.00027 to +0.00031). It lost 0.01025 compared with full review. Feature-only selection remains the reference. |
| [17](DECOMPOSITION.md) | Why are the differences so small? | At 38 reviews, 4,905 of 9,600 matched comparisons selected identical review sets. |
| [18](RANKING.md), [19](HYBRID.md) | Do ranking losses or neural models beat Cox? | No. The best neural hybrid trailed linear Cox by 0.00053 (−0.00098 to −0.00008). |
| [20](FOUNDATION.md), [21](CENTERED.md) | Does a pretrained bulk expression model transfer? | The checkpoint failed the platform criteria: 861 of 4,764 axes retained enough weight, against 2,382 required. After the overall-shift shortcut was removed, neither planted signal met all four locked criteria. |

The [Step 16 search](LEADS.md) catalogued 196 GEO accessions for possible independent data. Its most promising lead has public clinical and specimen tables. Access to time to first invasive cancer and to matching RNA remains unresolved.

## What has not been shown

- No independent biological validation. No external cohort has been scored.
- No saving in reviews, assays or prospective follow-up has been established.
- The joint RMA preprocessing predates our splits, so we cannot test preprocessing a new array in isolation.
- No separate participant crosswalk exists. The follow-up origin (trial entry or first biopsy) and one reported follow-up median remain unresolved with the data custodians.
- No claim of clinical relevance, mathematical novelty or priority for any proposed method.

## External-validation preparation and project packaging

| Work | Completed | Still open |
|---|---|---|
| **Independent test preparation (Step 23)** | Froze the model fitted with all 62 source participants and prepared a NumPy-only scoring kit. It accepts data-holder inputs locally and emits aggregate results. | No eligible independent outcomes have been scored. Precision simulations suggest about 40–60 observed cancers are needed for a 95% interval half-width near 0.10. The strongest current lead has 15 cancers. Outreach drafts exist, but none were sent. See [Step 23](VALIDATION_READINESS.md) and [frozen-model report](FROZEN.md). |
| **Reproducibility (Step 24)** | Reproduced the project in a fresh repository clone with the locked environment, tests, offline audits and public input checks. Real-data result values matched. Linux changed the frozen score by only 1.5 × 10⁻¹⁶ relative. Continuous integration passed 765 tests and eleven offline audits. Its claims check matched 27 of 29 claims, skipping two that require local real-data ledgers. | Independent human review remains open. See [reproducibility report](REPRODUCIBILITY.md). |
| **Manuscript draft (Step 25)** | Drafted a methods and feasibility manuscript and a TRIPOD+AI checklist. Checked references and added 18 manuscript values to automated claim checks. | Authors, affiliations, ethics determination, funding, competing interests, baseline characteristics table and code archive details still require author input. Nothing has been submitted. See the [manuscript](../manuscript/manuscript.md). |
| **Website (Step 26)** | The existing offline demonstration remains available at [OncoPredict.html](OncoPredict.html). | The separate website task was skipped at the owner's request. No public website or inference service was deployed. |
| **Release preparation (Step 27)** | Added a citation file, data statement, release checklist and privacy gate. The audit covered 1,420 tracked files and git history and found no raw data, real-data ledgers, sample identifiers, personal paths, email addresses or credentials. Added attribution for the MSigDB Hallmark lists and an MIT project license. | The owner still needs to supply authorship and ethics details, review source-data terms and decide on release visibility and archiving. See the [release checklist](../docs/release_checklist.md). |

## What we are asking for

1. **Statistical review.** Are the estimand, the paired resampling intervals and the simulation precision appropriate for designing a specific replication? See [Statistical review](STATISTICAL_REVIEW.md) and the [Step 7 protocols](../docs/intervals_protocol.md).
2. **Pathology review.** Is the endpoint interpretation correct? It covers oral squamous cell carcinoma anywhere in the oral cavity, counted from baseline biopsy expression. See [Clinical claims](CLINICAL_CLAIMS.md).
3. **Independent reproduction.** Can someone outside the implementation team rerun the workflow and check the claims? See below.
4. **Data.** Is there a cohort with baseline oral lesion expression on a compatible assay, dated time to first invasive cancer or last follow-up, valid censoring and verified patient linkage? A data-use and ethics determination comes before any request.

## Reproducing the work

The repository holds the code, locked protocols, configurations, aggregate outputs and an independent audit script for each step. Downloaded inputs are re-fetched and verified by SHA-256. Each audit script recounts a step's reported numbers from its exported aggregate tables without re-running models.

```sh
make setup               # locked Python environment
make test                # unit and integration tests
make centered-audit      # example: recount one step offline from its CSV exports
make help                # every rebuild, verify and audit target
```

Full replays such as `make centered-verify` regenerate the simulations and compare them byte for byte. They need the pinned inputs described in each step's sources document. Results are reproducible within one locked environment. Different numerical libraries or hardware could change near ties.
