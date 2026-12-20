# TRIPOD+AI reporting checklist · draft manuscript

[Manuscript](manuscript.md) · [TRIPOD+AI statement](https://doi.org/10.1136/bmj-2023-078378)

This study develops a prediction model and evaluates it internally, then compares ways of choosing training records. It does not validate the model externally. Items are grouped by the topics of the TRIPOD+AI statement. **Item numbers follow our reading of the published checklist. Confirm them against the official checklist before submission.** "Gap" marks information the manuscript cannot yet supply.

| Topic | Item | Where addressed | Status |
|---|---|---|---|
| Title | 1 | Title states a prediction-model feasibility study, the outcome and the target population | Done |
| Abstract | 2 | Structured abstract | Done |
| Background | 3a–c | Introduction, paragraphs 1–2: clinical context, rationale and existing models from this series [2, 16] | Done |
| Objectives | 4 | Introduction, final paragraph (boxed question) | Done |
| Data source | 5a–b | Methods 2.1: trial, nested case selection, dates follow the parent trial | Done |
| Participants | 6a–c | Methods 2.1: 62 baseline biopsies, eligibility and grade | Done. Treatment arms are described in [6]; per-arm counts are not given. |
| Data preparation | 7 | Methods 2.3: probe collapse, within-profile ranks, standardization within training pools | Done. Joint RMA preprocessing predates the splits (Discussion 4.4). |
| Outcome | 8a–c | Methods 2.2: oral cancer anywhere in the oral cavity, years from trial inclusion | Partial. Time origin unconfirmed; outcome assessors' blinding to expression is not documented. |
| Predictors | 9a–c | Methods 2.3: two fixed Hallmark pathway scores, chosen before outcome analysis | Done |
| Sample size | 10 | Methods 2.1 (fixed by the public cohort); Results 3.6 gives the external-test target | Done. No formal development sample-size calculation. |
| Missing data | 11 | Methods 2.3: genes absent from the platform are dropped from each set (194/200 and 193/200); no missing outcomes among the 62 | Done |
| Analytical methods | 12a–g | Methods 2.3–2.6: ridge Cox, fixed penalty, partitions, concordance, paired bootstrap | Done. No hyperparameter tuning on test folds. |
| Class imbalance | 13 | Not applicable: time-to-event model, no reweighting or resampling of events | n/a |
| Fairness | 14 | Not assessed. The public data lack demographic fields beyond grade and treatment arm. | Gap |
| Model output | 15 | Methods 2.3: a ranking score only, no calibrated probability | Done |
| Training versus evaluation | 16 | Methods 2.5: held-out folds never charged or used in selection | Done |
| Ethical approval | 17 | Methods 2.10 | Gap: institutional determination to be added |
| Funding, conflicts | 18a–b | Declarations | Gap: to be added |
| Protocol | 18c | Methods 2.5 and 2.7: locked local protocols with SHA-256 digests in the repository | Done |
| Registration | 18d | Methods 2.5: no public preregistration | Reported as not done |
| Data sharing | 18e | Declarations: GEO GSE26549 | Done |
| Code sharing | 18f | Declarations | Gap: public URL and archive DOI on release |
| Patient and public involvement | 19 | Not undertaken | Gap: state explicitly in the submission |
| Participants (results) | 20a–c | Methods 2.1; Results 3.1 (events reviewed per budget) | Partial. No baseline characteristics table. |
| Model development | 21 | Results 3.1: fit failures by budget | Done |
| Model specification | 22 | Results 3.6: frozen coefficients and weights; model file and scoring kit in the repository | Done |
| Model performance | 23a–b | Results 3.1–3.3 with exploratory intervals | Done. Calibration is not applicable to a ranking-only score. |
| Model updating | 24 | Not applicable: no external data | n/a |
| Interpretation | 25 | Discussion 4.1–4.3 | Done |
| Limitations | 26 | Discussion 4.4 | Done |
| Usability | 27a–c | Discussion 4.5: not for clinical use; external test requirements | Done |

## Gaps to close before submission

1. Add a baseline characteristics table from the published aggregate tables of the source study, not from individual records.
2. Add the institutional determination, funding, competing interests and author contributions.
3. State patient and public involvement (none) and the absence of a fairness assessment, with reasons.
4. Release the repository publicly with an archived DOI, after the authors decide on licensing and release.
5. Confirm the follow-up time origin with the data custodians, or report it as unresolved.
