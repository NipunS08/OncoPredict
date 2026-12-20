# Step 3 · Common gene reference and source-only evaluation

**Local extension specification · 14 December 2026.** Written after the public data audits and original model comparison, before running the restricted-reference experiments. This exploratory study asks how much changing the expression reference alone alters the existing results. It does not replace the original [analysis lock](protocol.md). There is no public preregistration.

## What is fixed

1. Work with the pinned GSE26549 baseline array matrix and annotation, the existing human Hallmark sets and the GSE305747 tissue expression table. Use only the expression table for Taiwan. Discard library headers after verifying unique nonempty names. Never open Taiwan's series metadata, outcome ledgers, graph labels or clinical fields in this workflow. Take no action using any individual target outcome. No contacting researchers or uploading data.
2. Match exact gene symbols. Apply the existing source probe rule and within-specimen median. On the target side use the median of finite log₂ FPKM entries per symbol per library. Treat the exact NA token as missing. Reject invalid values and unexpected schema. If no finite measurement remains for a given symbol in any library, exclude that symbol from the common reference. Do not fill, clip, change scales across samples or use a fitted pooled normalization.
3. Freeze a sorted list of symbols measured in the source and in every target library. The [prior audit](../reports/FOLLOWUP_AUDIT.md) suggests 11,879 symbols, with 188 and 150 members of the two 200-gene sets. Require the expected counts and coverage of at least 70% and 20 members per set. Refuse incomplete input when applying a frozen reference. A future cohort must not silently change the list. The reference depends on unlabelled availability in this particular target study. This is a target-informed design, with a future fully independent test still needed.
4. Within each specimen, rank only the frozen symbols, average ties and transform rank r to (r−1)/(p−1)−½. Average within each retained pathway. Permit aggregate, unlabelled feature summaries to check range and shift across the two assays. Include all 40 libraries as technical observations in that diagnostic and make no independence claim. Never apply a risk model to these libraries, return individual target features from the study runner, fit to target distributions or select a variant using the apparent shift.
5. Keep the original baseline-only patient splits, 10 partitions, 3 folds, 5 paired starts, shared 20% prefix, one cost per reviewed record, event-averaged Efron ridge penalty 1 and strict within-fold concordance. All standardization, policy decisions, fitting and performance estimation take place on GSE26549 alone. Use the two numeric molecular features. The evaluator supplies a zero placeholder for the unused grade argument to random and coverage selection. No clinical covariates enter the model.

## Comparisons before viewing restricted-reference performance

| Run | Purpose |
|---|---|
| Original | Recreate all 19,036 source ranks and the original pathway memberships. Check agreement with the saved study if present. |
| Membership only | Retain the original rank universe, average only the members present in the common set. Isolate loss of pathway members. This diagnostic cannot be transferred. |
| Common, primary extension | Re-rank all source specimens using the common universe. Keep the same retained pathway members. |
| Flag exclusion | Remove every symbol with any finite target measurement below −100. This threshold was a prior diagnostic, with no biological meaning assumed. Rerun if both sets pass. |
| Single-row sensitivity | Remove all symbols represented by more than one target row, regardless of missingness. If the pathway requirement fails, report the failed gate and omit that fit. |

The main quantities are the original-to-common change in full-review concordance and change in the coverage-minus-random learning-curve contrast. Higher is better. Calculate each contrast as ¼ C₄₀ + ½ C₆₀ + ¼ C₈₀ for coverage minus the same weighted sum for random. Compare changes with the same 1,000 patient draws under the existing bootstrap seed. Keep repeated copies in the same fold, count distinct patients for budgets, weight repeated copies in the fit and scoring, and compare models within draw. Report attempted, supported and dropped draws. Keep the gene lists fixed. Percentile intervals are exploratory and conditional on these assays and the chosen reference.

Report all seven budgets, fit fallback rates, feature concordance by Spearman correlation, coverage set overlap, and the change under both diagnostic filters. No significance, equivalence or clinical threshold is claimed. A shift in the apparent ranking of the policies is worth reporting even if no advantage is established.

## Boundaries

No external probabilities, target model outputs, test AUROC, survival labels or estimates of saved reviews. Conditional status-only transport would require separate approval of the study design, an index rule, an assay rationale and a frozen source-only model. A candidate experiment would use patient-level AUROC for observed transformation over available follow-up, retaining repeated profiles as one group and never labelling an early censor as negative at a fixed horizon. Keep that experiment separate from this analysis.
