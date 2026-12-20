# Step 20 · Does transfer from bulk RNA sequencing improve ranking?

**Local exploratory protocol, 20 December 2026.** Freeze before the new outcome comparison. Prior GSE26549 results, including the pathway reference curve, are already known. There is no unused validation set here. This is a design record, not a prospective registration.

[Settings](../configs/foundation.json) · [First screen](../reports/FOUNDATION_SCREEN.md) · [Cohort assignments](../configs/cohort_roles.tsv) · [Original design](protocol.md)

## Question and decision

Among baseline oral lesion participants, does compressing a fixed pretrained bulk expression representation to two features improve held-out ranking of observed oral cancer times at 60% random follow-up review? Primary estimate is RAV minus original Hallmark concordance. A positive estimate justifies investigating reproducibility if the RAV model also clears both matched PCA and shuffled loadings at this budget and the Hallmark difference stays positive over the weighted middle budgets. Otherwise keep Hallmarks as the reference. This is a prioritization rule with no clinical margin or significance claim. Do not search over choices after seeing outcomes.

## Technical checks before opening the outcome analysis

1. Pin release C2 1.1.1, the public miniature model and example by SHA-256. Require 13,934 distinct symbols, 4,764 named finite loading columns, correct version, C2 annotation and the exact 536 training IDs. Require the original study screen to reproduce. Revisit its missing records using direct database links. Stop for direct matches, a credible source reuse signal, inconsistent metadata or an unverified checkpoint. The still-unmapped ERP023082 and lack of participant-level linkage limit the exercise to internal exploration. No assumption of independent donors.
2. Reproduce both upstream `miniTCGA` first-cohort tests to four decimals, using the package's top-level gene names. Compare all 20 example axes to the same release columns. Test reconstruction of projected scores via direct centering versus centering the matrix product, maximum absolute standardized error ≤ 10⁻⁸. Require a held-out perturbation test for the fitted transformation. 
3. Use only baseline GSE26549 joint-RMA intensities. Keep the established GPL6244 mapping, discard ambiguous and unnamed probes, take the within-sample median for repeated exact symbols. Require complete finite inputs. Match gene names exactly in checkpoint order, omit missing rows and use no inferred aliases. Count coverage for 19,036 source symbols and, separately, the already frozen 11,879 common symbols. The latter is a sensitivity check on the gene list only. No external matrices or outcomes.
4. Require ≥70% of model rows on the source platform. For each axis compute retained squared loading fraction `sum(w_matched²) / sum(w_full²)`. Retain axes with fraction ≥0.70, require at least half of all axes. Record the omitted fraction for every column on both lists. Assess actual score distortion by masking the first eight-profile package example to the source symbols, comparing with its own unmasked default scores on all 20 miniature axes. Require median across-axis root mean squared error ≤0.60 after separate sample-SD normalization. Report the worst axis too. These are engineering safeguards chosen for this pilot. They cannot validate transport across tissues or platforms.
5. If a required check fails, report the failure, keep patient scoring closed and use public test examples only. Keep source data, test profiles, weights and individual predictions local. Use package examples exclusively as technical checks.

## Paired experiment

Use the [existing protocol](../configs/protocol.json) unchanged. Three participant folds stratified by observed event, ten partitions, five review starts. Every model receives the same purchased records at 5, 10, 20, 40, 60, 80 and 100% of each training pool, rounded up. Random order is primary. The coverage sensitivity starts with the same random 20% prefix and uses the original standardized training Hallmark geometry for every model. No selector sees test data. Acquisition is simulated. Expression for all training participants is assumed to be available before paying for follow-up.

| Two features | Construction before final training-only standardization |
|---|---|
| Hallmark | Original within-profile rank means for E2F targets and inflammatory response, over the original source universe. |
| RAV | Center expression by training gene means, multiply by retained loadings, divide each axis by training sample SD, omit constant columns, take the first two training PCs. |
| PCA | First two training PCs of the identical matched expression rows, centered without gene scaling. |
| Gaussian | Two fixed standard normal directions on the same rows, seed 62661. |
| Shuffled | Jointly permute the matched loading rows once with seed 62662, then follow the RAV pipeline. This preserves relationships among loading columns and disrupts the symbol assignments. |

Use the established event-averaged ridge Cox fit with penalty 1 and Efron ties. All learned transformations use only training profiles and Cox uses only purchased follow-up. Fixed row-wise projections may be computed before splitting by linearity. Check that changing held-out rows leaves training features and predictions for untouched rows unchanged. The deposited joint preprocessing predates splitting and cannot be undone in this analysis.

Pool strict comparable pairs within each partition and start across the three held-out folds. Give tied predictions half credit. Retain constant predictions on failed fits. Average the 50 paired trajectories equally. Report paired differences, full-review results, failed fits, and the 40/60/80% weighted mean with weights ¼, ½, ¼. Describe variation across the ten partition averages. Partitions and starts reuse people. Do not treat them as independent replications, compute split-based significance tests, infer label savings, or claim clinical utility. Verify that the reference curves match the original benchmark. Release aggregate counts only.
