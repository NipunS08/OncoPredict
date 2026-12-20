# Step 21 · Separating gene information from an overall expression shift

**Local design record, 20 December 2026.** Freeze the [settings](../configs/centered.json) and this record before any Step 21 outcome run. Existing [Step 20 findings](../reports/FOUNDATION.md) motivated the choices. No patient evaluation, public preregistration or clinical thresholds. A favourable result cannot override the [platform decision](foundation_protocol.md).

## Question and interpretation

When each fictional profile's average is removed, can a frozen bulk expression representation improve ranking at 38 of 62 reviews? Does the advantage survive a signal defined independently of its learned weights? A second experiment deliberately changes the correlation of a common shift with latent risk at test time.

Use the [verified C2 v1.1.1 checkpoint and symbol mapping](foundation_sources.md) only as fixed priors. Require checksums, prior test parity, original coverage failures, 9,683 matched gene positions and 861 retained loading columns. No real expression values, labels or times enter the simulated datasets. No patient model is fitted. Use the same matched genes in every method.

## Fixed factors and what the model may see

Draw a fixed permutation of the 861 retained columns. Reserve the first 287 solely to build one signal. Give the predictor only the other 574. Both subsets come from the same checkpoint, so this split cannot demonstrate independent biological transfer. For p matched genes let u be the constant unit vector and P = I − uuᵀ. Apply P to remove each profile's average over genes.

| Setting | Two fixed unit directions for the expression signal | Purpose |
|---|---|---|
| `reserved` | Center the 287 reserved loadings across genes, normalize each column and use the top two left singular vectors. Orient each so its largest absolute entry is positive. | Related signal without reusing a generator column in the encoder. |
| `pathway` | Center the E2F targets and inflammatory response membership vectors over matched genes. Orthonormalize in that order, with positive projection on each original vector. | A signal defined independently of checkpoint weights. It deliberately favours Hallmarks. |
| `unrelated` | Orthonormalize two fixed, centered standard Gaussian vectors. | A dense signal with no intended match to either prior. |
| `no_gene` | Reuse the reserved directions with two independent nuisance factors. | No gene-specific association with the outcome. With zero shift correlation this is the null. |

## Independent draws and paired changes

Generate 200 independent training/test pairs with **62 training and 256 new test profiles** each. This replaces the Step 20 three-fold design. A 60% review now costs 38 records. Index independent random streams by the master seed, replicate, train/test indicator and stream number. Within a replicate use common random numbers across models and conditions, including the same event and censoring times. Do not count those conditions as independent repeats.

Draw independent standard normals a, b, c, d, v and independent unit-variance Gaussian gene noise E per profile. Let η = 0.7a − 0.4b and z = η / √0.65. Use event time `Exp(mean 1) × exp(−η)` and independent censoring time `Exp(mean 0.45)`. Expose only their minimum and the event indicator to the review process. No fitting or model selection uses test outcomes, uncensored latent times, z or hidden factors.

For directions h₁, h₂, generate the centered component and the common shift as follows.

- `R = PE + 5(ah₁ + bh₂)`. Substitute c and d in the no-gene setting only.
- `X(ρ) = R + 5(ρz + √(1 − ρ²)v)u`. Here ρ is the population correlation between the common shift and standardized log hazard. Realized finite samples need not have exactly this correlation.
- `PX(ρ) = R` for any ρ. Verify zero sums, orthonormality, held-out perturbation invariance, row-shift subtraction and direct projection on representative generated inputs to absolute tolerance 10⁻⁸. Compute constant-shift responses by linearity. Keep the exact same residuals and noise when changing ρ.

## Learning curves

Use ρ = 0. Fit an event-averaged Efron ridge Cox model with penalty 1. Two features per method except the mean-only diagnostic. Use only training profiles for axis scaling, final feature scaling and principal components. All unlabelled training expression is available at every budget. No tuning.

1. Project R on the 574 encoder columns. Divide each resulting variable axis by its training sample SD after training centering. Retain its first two training principal component scores. This is the centered RAV method.
2. Repeat the identical pipeline with **five** fixed, joint permutations of the encoder's gene rows. Average the five concordances within each replicate. Do not average predictions, select the best permutation or treat permutations as additional cohorts.
3. Compare two principal components of R, two Hallmark within-profile rank means on the matched universe, two fixed Gaussian projections of R, and the uncentered profile mean alone. The latter sees the shift even when it carries no signal.
4. Use one fresh random review order per replicate. A secondary coverage order starts from the same 20% random prefix and uses only training Hallmark distances, as in Step 20. Charge one review per event or censoring record. All methods within an order share exact prefixes of 4, 7, 13, 25, 38, 50 and 62. Verify shared early and full results. Fewer than three events or no comparable training pair yields a constant score. Keep it and give tied scores half credit. Abort on numerical failure or no comparable test pairs.

Compute held-out concordance using strictly earlier observed events as anchors. Aggregate all comparable test pairs within a replicate before averaging across replicates. Report complete curves, constant rates and a descriptive weighted middle score with weights ¼, ½, ¼ on 40%, 60%, 80%.

## Eight locked comparisons

In each of `reserved` and `pathway`, subtract four controls from centered RAV at 60% **random** review. Controls are mean shuffled C, PCA and Hallmark C at 60%, plus centered RAV C at 100%. Use paired replicate differences. For each of the eight estimates calculate a two-sided Student t interval with 199 degrees of freedom, standard error SD/√200 and Bonferroni family error 0.05 across the eight. These are approximate, simultaneous Monte Carlo intervals conditional on the generator and fixed priors.

For a setting to qualify, all four lower bounds must strictly exceed their respective pilot margins, +0.005, +0.005, −0.010 and −0.010. Require both settings to qualify before prioritizing this particular representation for a further label-efficiency study. Report any mixed evidence. The full-review comparison measures loss relative to the same method, which could itself be weak. No post hoc change to a threshold or exclusion of a control.

## Shift challenge at 38 random reviews

Use each of the same training/test pairs in all four settings. For the raw RAV, five raw shuffled encoders and mean alone, train at ρ ∈ {0, 0.4, 0.8}. For each positive training correlation score the unchanged fitted model on matched, vanished (0) and reversed (−ρ) test shifts. For training correlation zero use only zero at test. The centered curves supply invariant references. Compare raw and centered methods, and show the loss from matched to reversed test correlation for each raw method. These comparisons are descriptive. At zero correlation the no-gene condition should rank near chance. At nonzero correlation it is a shift-only control.

Save aggregate pair counts, reviewed event counts, fit failures, design and dependency digests, the two signal/encoder column assignments and permutation digests. Provide an independent recount from these records and verify deterministic replay. No raw expression, checkpoint or individualized predictions belong in the reports.
