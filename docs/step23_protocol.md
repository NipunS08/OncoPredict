# Step 23 · Frozen model and external validation plan

**Local design record, 20 December 2026.** Freeze the [settings](../configs/step23.json) and this record before fitting the frozen model or running the precision simulation. This step prepares an independent test. It does not run one. The project receives no external outcomes and scores no external participant. The [cohort assignments](../configs/cohort_roles.tsv) and the [readiness check](../src/oncopredict/readiness.py) are unchanged.

## Question

Does the full-review model developed on GSE26549 rank time to first invasive oral cancer in independent people better than chance? This tests ranking on new people only. A single frozen full-review model cannot validate a label-selection policy. That claim would need several frozen models trained under each review budget, compared on the same independent people. It also needs many more events than any current lead offers (see Precision).

## Frozen model

- **Source population.** All 62 GSE26549 baseline participants, with deposited durations and the recorded cancer indicator. Month-three biopsies are excluded.
- **Features.** For each profile, rank all genes in the ranking universe within that profile, scale ranks to −0.5 … +0.5, and average over the members of each gene set. Gene sets: MSigDB Hallmark E2F targets and inflammatory response (v2025.1), restricted to genes measured in the source.
- **Fit.** Event-averaged Efron ridge Cox with penalty 1 on source-standardized features. No tuning and no histology term. Report the coefficients and the combined weights on unstandardized features, `w = β / SD_source`. Ranking in a new cohort depends only on `w`.
- **Artifact.** A JSON file holding the gene-set members, the source ranking universe, the source means and SDs, β, `w` and a SHA-256 checksum of its own contents. The fit uses only source data.

## Scoring in a new cohort

The data holder runs a standalone script that needs only Python and NumPy. It is given the frozen artifact, an expression table (gene symbols by samples) and an outcome table (sample, time, event).

1. **Expression.** Collapse duplicate symbols by median. Use only genes in both the target and the source universe. Stop if fewer than half of the source universe is present. Stop if either gene set retains fewer than 20 members, or less than 70% of its frozen members. Ranks are computed within each profile, so any monotone transform of a profile gives identical scores. For RNA sequencing, supply length-normalized values such as TPM, not raw counts. Raw counts change the within-profile gene order.
2. **Score.** Compute the two rank means over the retained members, then the frozen linear score `w · f`.
3. **Outcomes.** One independent baseline specimen per person. The index specimen must precede the event. Time runs from that specimen to first invasive oral cancer or last cancer-free observation. Stop on missing, nonpositive or nonfinite times, nonbinary events or unmatched samples.
4. **Output.** Aggregates only: participants, events, comparable pairs, concordant pairs (ties count half), Harrell concordance, a percentile bootstrap interval, gene coverage and the artifact checksum. Per-person scores are written only if the data holder asks for them, to a path they choose.

## Primary analysis and interpretation

- **Estimand.** Harrell concordance using strictly earlier observed events as anchors, with tied scores given half credit. Interval: percentile bootstrap over participants, 2,000 draws, seed 230101.
- **Minimum cohort.** At least **20 observed events**. Below that, report the counts descriptively and draw no conclusion. The threshold comes from the precision simulation below, set before it runs: at 20 events and a true C of 0.65, the expected 95% half-width should be about 0.10 or less.
- **Reading the result.** A lower bound above 0.50 supports better-than-chance ranking in that population. It says nothing about clinical usefulness, calibration or review savings. The source cross-validated estimate (0.7011 at full review) is optimistic for a new setting. Do not compare the new estimate against it as a pass or fail threshold.
- **No changes after outcomes.** Gene sets, ranking rule, coefficients, inclusion rules and the interval method stay fixed. Report any deviation, and the reason, before showing results.

## Precision

Simulate the 95% interval half-width of Harrell concordance as a function of events. Use event counts 10, 15, 20, 30, 40, 60 and 80, an event fraction of 0.35 (close to the source's 21 of 62) and true C values of 0.60, 0.65 and 0.70. Draw 4,000 replicates per cell, seed 230102. Generate risk scores as standard normals, event times exponential with log hazard proportional to the score (the scale is chosen to reach each target C) and independent exponential censoring calibrated to the event fraction. The half-width is 1.96 times the Monte Carlo SD of C. Report the smallest event count reaching half-widths of 0.10, 0.075 and 0.05.

## Data holders to approach

Order of priority, by events reported and public expression. Approach a data holder only after the investigator has a data-use and ethics determination. Drafts are in the [outreach notes](step23_outreach.md).

1. **Brescia, GSE302239.** 66 participants with public RNA sequencing. 15 cancers in the same area and 22 recurrences of a potentially malignant disorder. A per-specimen time and event table is missing.
2. **Newcastle, GSE156208.** 20 public precursor profiles, 10 transforming. Durations were recorded but no linked table was published. Too few events for the primary analysis alone.
3. **GSE26549 custodians.** Confirm the participant key, the time origin and the follow-up convention of the development data. No new outcomes are requested.

The Malaysian lead (EGAS00001005520) has two documented transformations among the twelve relevant records. It stays a controlled-access lead and is not approached in this step.
