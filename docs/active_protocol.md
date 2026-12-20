# Step 11 · Choosing 38 of 62 follow-up records

**15 December 2026 · Exploratory simulation protocol**  
[Configuration](../configs/active.json) · [Step 8 mathematics](ordering_derivation.md) · [Steps 9–10](../reports/PRETRAINING.md)

Does using uncertainty about rankings in underrepresented parts of the pool help us select more useful follow-up records? A record supplies a duration and an event indicator, even when the follow-up ended without an observed event. The budget covers only target training outcomes. All profiles are fictional, already measured and available for selection. Independent test follow-up and unlabelled source profiles cost nothing under this convention. No external data, patient outcomes or clinical margins enter this experiment.

## Decisions fixed before scoring

Use **eight principal components, nonlinear outcomes and 38 reviews** for the primary question. The full pool has 62 profiles. Choosing 38 saves 24 reviews by construction, or 38.7%. At 25 reviews the reduction is 59.7%. Calling the reduced review performance adequate is a separate matter.

In the earlier nonlinear experiment, random review of 38 records scored 0.61547 versus 0.63356 for full review with the same PCA model. The observed gap of 0.01809 informs the scale of the following choices. These are local engineering targets, chosen after the earlier study and before the new one. They have no clinical endorsement or patient-level interpretation.

1. For each new replicate subtract concordance after 38 random reviews from concordance after 38 proposed reviews. The lower end of the 95% Monte Carlo interval for the mean difference must **exceed +0.005**. This asks for more than a negligible average improvement. Report the interval relative to zero separately.
2. Subtract concordance after all 62 reviews from that after 38 proposed reviews. The lower end must **exceed −0.010**. This permits a mean loss of less than one percentage point of correctly ordered comparable pairs. It is stricter than the 0.020 loss screen in earlier studies.
3. Require **both** conditions. Do not swap the candidate, change the budget or widen the margin after scoring. An interval crossing its threshold leaves that criterion unresolved. An upper endpoint below it counts against the target. This is a joint decision on simulation means, with each condition using the lower end of a two-sided 95% interval. Even two passes would leave uncertainty about individual training draws.
4. Report how often a draw loses more than 0.020 against full and equal-budget random review. Compare the sign-only, geometric-product and feature-only controls directly. If simpler rules are competitive, withhold attribution to the proposed ingredient. Do not declare a winning ablation to be a new primary method.

This is a local specification, with no public preregistration. The design follows inspection of earlier synthetic studies, including full-review scores. Fresh random streams reduce reuse of those evaluations. They cannot test claims about people.

## Replications, masking and fitting

- Use the [64-feature simulator](synthetic.md), rounded to seven decimal places, and seeds 951701 through 952100 for 400 independent PCA nonlinear draws. The first 100 draws also include PCA with linear and null outcomes, plus masked encoder features in all three scenarios. Matching within this subset permits a representation-by-policy comparison. Keep the paired subset separate from the 400-draw primary analysis. Do not count the two feature transformations, multiple scenarios or budgets as independent replications.
- Refit PCA from 10,000 fresh unlabelled source profiles in each draw. Use eight leading directions and standardize each score on the source training features. When evaluating the frozen neural representation, use the identical [Step 9 settings](pretraining_protocol.md) on the same source profiles and 1,000 additional unlabelled validation profiles. No source follow-up is required. Use both representations on the identical 62 training and 2,000 test profiles, each generated independently of source features. The linear, nonlinear and no-signal scenarios share features with separate outcome draws.
- Use the [Step 9 permutation](../src/oncopredict/pretraining.py), seeded by the dataset seed and 910. Every policy starts with the **same 13 random reviews**. Charge for the prefix. Make one query at a time through review 38, recording the order, eligibility, events and fallback counts. For each adaptive method update after every review. Use only training features and paid outcomes. Resolve scores within 10⁻¹² of the maximum by the earliest remaining position in the permutation. No held-out features, unobserved times, true hazards, latent factors or unpaid flags enter any policy.
- Fit the same event-averaged ridge Cox head with penalty one at 25 and 38 records for every policy and once on all 62. Sort the paid indices before each fit. These are nested subsets. The head uses the original frozen features, independent of the policy's auxiliary models. Keep C = 0.5 on fewer than three observed events or no usable training pair. Use the existing linear solver and its documented fallback. Unresolved numerical errors, a missing checkpoint or an unscorable evaluation stop the experiment. No seed substitutions.
- Freeze acquisition histories, parameters and representations before generating the test set. A test pair counts if its earlier observed time is an event and times differ. Award one for a higher score on that earlier event and half for a score tie. Use the same comparable pairs for every model within a scenario.

## Proposed change and comparators

Reuse the [Step 8 sign-information approximation](ordering_derivation.md), extending its regularized event and censor clocks to one intercept and eight slopes. For each training profile $a$, let $s_a$ be its maximum Gaussian kernel similarity to a reviewed profile. The bandwidth is the median positive distance in the training pool. For each pair $(a,b)$ multiply its contribution to the information matrix by $1-(s_a+s_b)/2$. This targets uncertain rankings whose endpoints are still poorly represented. The factor is recomputed after each purchase. It differs from rewarding the new candidate's own coverage gain. Use molecular coverage if every information score is at most $10^{-12}$. No adaptive mixing coefficient is fitted.

| Policy | Next review |
|---|---|
| random | Continue the shared permutation. |
| coverage | Largest increase in mean maximum similarity to a reviewed profile. |
| diversity | Lowest current maximum similarity, equivalent to farthest-first with this kernel. |
| logdet | Largest log determinant gain under the estimated probability of observing an event. |
| sign_only | Step 8 pair-sign information in eight dimensions, without coverage weights. |
| product | Geometric mean of normalized sign information and normalized marginal coverage, following Step 8. |
| proposed | Pair-sign information weighted by remaining endpoint coverage gaps. |
| static | Same endpoint weights, with zero margins, equal event and censor rates and precision given by half the paid design cross-product plus diagonal prior (0.5 for intercept and 2 for slopes). Recompute geometry after each review. Ignore all observed outcome values in deciding what to select. |

## Analysis and checks

Each contrast uses one paired difference per independent draw. Give each draw equal weight. Use the sample SD divided by the square root of the number of draws for Monte Carlo SE and a two-sided 95% Student interval for the generator mean. These intervals quantify simulation precision. The SD and observed loss frequencies capture variation across finite training and test cohorts.

Use 25 reviews as a secondary challenge. Compare equal-budget means, fit support, reviewed event counts, overlap of newly purchased sets, and paired differences at both checkpoints. Compare the effect of selection on the frozen neural features with its effect on PCA for the same 100 draws. The null control should average near 0.5. Treat all supplementary comparisons as exploratory, with no adjustment for multiplicity. Check mathematical identities, label isolation, starts, distinct payments and deterministic replay. Recount means independently and retain the earlier reports unchanged.
