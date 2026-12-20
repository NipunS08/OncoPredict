# Step 23 · Preparing an independent test

**A frozen model and a scoring kit are ready. No independent cohort can be scored yet, and the leads we know of are too small for a conclusive test.** We froze the full-review model from all 62 GSE26549 baseline participants. A data holder can run the standalone kit on their own data. It returns aggregate counts only. Precision simulations show that a useful estimate needs **about 40–60 observed events**. The best current lead reports 15.

[Protocol](../docs/step23_protocol.md) · [Settings](../configs/step23.json) · [Frozen model](step23_model.json) · [Scoring kit](../scripts/step23_score.py) · [Precision table](step23_precision.csv) · [Outreach drafts](../docs/step23_outreach.md)

## 1. What was frozen

The protocol and settings were committed (`8e16962`) before the model was fitted or the precision simulation ran. The model uses no outcome data from outside the source.

| Element | Frozen value |
|---|---|
| Source | 62 GSE26549 baseline participants, 21 recorded cancers |
| Features | Within-profile rank means of Hallmark E2F targets (194 genes) and inflammatory response (193 genes) over a 19,036-gene universe |
| Model | Ridge Cox, penalty 1, on source-standardized features |
| Standardized coefficients | E2F +0.2790, inflammatory +0.0555 |
| Score weights on raw rank means | E2F +11.2294, inflammatory +1.4755 |
| Checksum | `545c3eab2704c8246d0f559c9f7bfff82815401d5f434acb56698ab616f13a9c` |

In standardized units the E2F targets carry about five times the weight of inflammatory response. A higher score means a predicted earlier cancer. Because the features are ranks within each profile, the score is unchanged by any monotone transform of a profile. That lets the same model be applied to RNA sequencing given length-normalized values. The kit's independent feature calculation reproduced the original pipeline's source features to within 10⁻¹².

## 2. The scoring kit

A data holder runs [step23_score.py](../scripts/step23_score.py) with the frozen model, an expression table and, if they choose, an outcome table. It needs only Python and NumPy.

- **It stops on any doubt.** It refuses an altered model file, missing or non-numeric values, unmatched samples, repeated outcomes, nonpositive times and non-binary events. It also refuses coverage below half the source universe, or below 20 genes or 70% of either gene set.
- **It shares aggregates only.** The output gives participants, events, comparable and concordant pairs, Harrell concordance, a 2,000-draw bootstrap interval, gene coverage and the model checksum. Per-person scores are written only to a file the data holder names.
- **It flags small cohorts.** Results with fewer than 20 events are marked as descriptive only, as the protocol requires.

Fifteen [tests](../tests/test_step23.py) check these rules on generated tables. They also check agreement with the project's concordance function, ranks with ties and invariance to monotone transforms.

## 3. How many events are needed?

We simulated Harrell concordance with an event fraction of 0.35, close to the source's 21 of 62, in 4,000 replicates per cell. The half-width is 1.96 times the Monte Carlo SD. The realized mean concordances were 0.59, 0.64 and 0.70 for the three targets.

| Observed events | Participants | Half-width, C ≈ 0.59 | C ≈ 0.64 | C ≈ 0.70 |
|---:|---:|---:|---:|---:|
| 10 | 29 | 0.221 | 0.211 | 0.198 |
| 15 | 43 | 0.177 | 0.170 | 0.158 |
| 20 | 57 | 0.149 | 0.147 | 0.132 |
| 30 | 86 | 0.119 | 0.115 | 0.104 |
| 40 | 114 | 0.103 | 0.102 | 0.090 |
| 60 | 171 | 0.084 | 0.081 | 0.073 |
| 80 | 229 | 0.072 | 0.069 | 0.064 |

**The protocol's expectation was wrong.** It anticipated a half-width of about 0.10 at 20 events and a true C of 0.65. The simulation gives 0.147. A half-width of 0.10 or less takes about 60 events at C ≈ 0.64 and 40 at C ≈ 0.70. The locked 20-event minimum stays unchanged as the floor for any conclusion. At 20 events, however, only an observed concordance above roughly 0.65 would put the interval's lower end above chance. Data holders should be told that 40 or more events would make the test informative.

These are approximations under a simple generator: normal scores, proportional exponential hazards and independent censoring. Real cohorts with tied times, informative censoring or a different event fraction will differ.

## 4. Where the leads stand

| Lead | Public expression | Events | What is missing | Under the protocol |
|---|---|---:|---|---|
| Brescia, GSE302239 | RNA sequencing, 66 participants | 15 reported | Per-specimen time and event table | Descriptive unless follow-up has added events |
| Newcastle, GSE156208 | RNA sequencing, 20 profiles | 10 | Linked durations; biopsy timing | Descriptive |
| Malaysia, EGAS00001005520 | Controlled access | 2 | Clock definition; matching libraries | Not approached |

Pooling Brescia and Newcastle could pass 20 events. It is not prespecified, so it would need a protocol amendment before any outcome is received. A conclusive test probably needs a larger cohort than any found so far, a new prospective collection or a consortium.

## 5. Next actions for the investigator

1. Get a data-use and ethics determination from your institution.
2. Fill in and send the [outreach drafts](../docs/step23_outreach.md), starting with Brescia. Ask in particular whether follow-up has continued since publication.
3. Send the GSE26549 clarification. It costs the custodians little and resolves the development cohort's time origin.
4. If a data holder chooses Option B, they run the kit themselves. Record the summary they return together with the model checksum.

No contact has been made, no external outcomes have been received and no external participant has been scored. The [cohort assignments](../configs/cohort_roles.tsv) are unchanged.

### Reproduce

`make step23-verify` refits the frozen model from the pinned source files and regenerates the precision table, comparing both byte for byte. `make test` runs the kit tests.
