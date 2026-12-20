# OncoPredict · Study summary for reviewers and collaborators

**Steps 1–21 · 20 December 2026 · Local research prototype, not a clinical tool**

[Methods report](METHODS.md) · [Execution record](../docs/status.md) · [Review checklist](../docs/review_checklist.md) · [Validation readiness](VALIDATION_READINESS.md) · [Original plan](../PROJECT_PLAN.md)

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
| New selection rule minus coverage, descriptive check on the same 62 people | −0.00012 | — | [Step 8](STEP8.md) |

All intervals are exploratory. The lower end of the 60% comparison would lose almost six correct orderings per 100 comparable pairs, compared with an illustrative tolerance of two. No policy cleared any of the three illustrative loss thresholds. Changing the gene list changed which participants coverage selected in all 150 matched runs at 60%, although mean performance changed little. A replication should therefore report *who* is selected, not only how well the model ranks.

## What the simulations established

Every row uses generated data. A row describes behaviour under a specified generator. None of them is evidence about patients.

| Step | Question | Finding |
|---|---|---|
| [5](VALIDATION_REHEARSAL.md), [7](STATISTICAL_VALIDATION.md) | Do the interval methods behave as intended? | Mean inclusion was 96.45% across 20 fresh training pools at a test size of 120. Nonzero-effect experiments covered selective follow-up and enrichment. |
| [8](STEP8.md) | Does a new selection rule beat coverage? | +0.00372 (−0.00065 to +0.00810) across 3,600 paired experiments. Not established. |
| [Transfer](TRANSFER.md), [9–10](STEP9.md) | Does learned pretraining help? | It helped synthetic-to-synthetic. PCA beat the masked autoencoder by 0.02023 on average across the learning curve. |
| [11](STEP11.md)–[15](STEP15.md) | Do adaptive, outcome-aware selectors help? | At 38 of 62 reviews, the final blend's gain over pooling was +0.00002 (−0.00027 to +0.00031). It lost 0.01025 compared with full review. Feature-only selection remains the reference. |
| [17](STEP17.md) | Why are the differences so small? | At 38 reviews, 4,905 of 9,600 matched comparisons selected identical review sets. |
| [18](STEP18.md), [19](STEP19.md) | Do ranking losses or neural models beat Cox? | No. The best neural hybrid trailed linear Cox by 0.00053 (−0.00098 to −0.00008). |
| [20](STEP20.md), [21](STEP21.md) | Does a pretrained bulk expression model transfer? | The checkpoint failed the platform criteria: 861 of 4,764 axes retained enough weight, against 2,382 required. After the overall-shift shortcut was removed, neither planted signal met all four locked criteria. |

The [Step 16 search](STEP16.md) catalogued 196 GEO accessions for possible independent data. Its most promising lead has public clinical and specimen tables. Access to time to first invasive cancer and to matching RNA remains unresolved.

## What has not been shown

- No independent biological validation. No external cohort has been scored.
- No saving in reviews, assays or prospective follow-up has been established.
- The joint RMA preprocessing predates our splits, so we cannot test preprocessing a new array in isolation.
- No separate participant crosswalk exists. The follow-up origin (trial entry or first biopsy) and one reported follow-up median remain unresolved with the data custodians.
- No claim of clinical relevance, mathematical novelty or priority for any proposed method.

## What we are asking for

1. **Statistical review.** Are the estimand, the paired resampling intervals and the simulation precision appropriate for designing a specific replication? See [Statistical review](STATISTICAL_REVIEW.md) and the [Step 7 protocols](../docs/step7_protocol.md).
2. **Pathology review.** Is the endpoint interpretation correct? It covers oral squamous cell carcinoma anywhere in the oral cavity, counted from baseline biopsy expression. See [Clinical claims](CLINICAL_CLAIMS.md).
3. **Independent reproduction.** Can someone outside the implementation team rerun the workflow and check the claims? See below.
4. **Data.** Is there a cohort with baseline oral lesion expression on a compatible assay, dated time to first invasive cancer or last follow-up, valid censoring and verified patient linkage? A data-use and ethics determination comes before any request.

## Reproducing the work

The repository holds the code, locked protocols, configurations, aggregate outputs and an independent audit script for each step. Downloaded inputs are re-fetched and verified by SHA-256. Each audit script recounts a step's reported numbers from its exported aggregate tables without re-running models.

```sh
make setup            # locked Python environment
make test             # unit and integration tests
make step21-audit     # example: recount one step offline from its CSV exports
make help             # every rebuild, verify and audit target
```

Full replays such as `make step21-verify` regenerate the simulations and compare them byte for byte. They need the pinned inputs described in each step's sources document. Results are reproducible within one locked environment. Different numerical libraries or hardware could change near ties.
