# Step 21 · Do frozen expression axes help once the overall shift is removed?

**Neither planted signal met all four locked criteria. Do not prioritize this representation for a further label-efficiency study.** We removed each fictional profile's average expression across genes, then reviewed 38 of 62 training records at random. With a signal built from checkpoint columns the encoder never saw, centered RAVs beat shuffled genes, principal components and Hallmark scores by clear margins. They still lost **0.0104** concordance compared with reviewing all 62 records. The simultaneous lower bound, −0.0185, missed the −0.010 margin. With a signal defined by two Hallmark pathways, Hallmark scores outperformed centered RAVs by **0.0257**.

**Removing the shift was itself a real gain.** If the shift is left in but unrelated to risk, it only adds noise. Raw RAVs then scored 0.0756 lower than centered RAVs in the reserved setting. When the shift tracked risk during training and reversed at test time, raw RAVs fell well below the centered version, which never sees the shift.

[Protocol](../docs/centered_protocol.md) · [Settings](../configs/centered.json) · [Eight locked contrasts](centered_contrasts.csv) · [Learning curves](centered_curves.csv) · [Shift challenge](centered_shifts.csv) · [Design record](centered_design.json)

## 1. What changed from Step 20

[Step 20](FOUNDATION.md) found that shuffled RAV weights could still rank fictional outcomes. The planted signal there was strongly aligned with the overall shift in expression. The [Step 21 protocol](../docs/centered_protocol.md) was frozen before any outcome run and makes four changes.

- **The generator cannot reuse encoder columns.** A fixed permutation splits the 861 retained C2 v1.1.1 columns into 287 used only to build one signal and 574 given to the predictor. Both halves still come from one checkpoint. This split is therefore not evidence of independent biological transfer.
- **Every signal is orthogonal to the overall shift by construction.** All four signal settings use zero-sum directions. The overall shift is a separate term with a correlation ρ with log hazard that we set by design.
- **Five fixed gene permutations replace one.** Their concordances are averaged within each replicate.
- **Train and test sets are independent.** There are 200 pairs, each with 62 training and 256 test profiles. A 60% review buys 38 records.

| Setting | Planted expression direction | What it tests |
|---|---|---|
| `reserved` | Top two singular vectors of the 287 held-back columns | A related signal that the encoder did not use |
| `pathway` | E2F targets and inflammatory response memberships, centered | A signal set without checkpoint weights. It favours Hallmark scoring by design. |
| `unrelated` | Two fixed Gaussian directions | A dense signal matching neither prior |
| `no_gene` | Reserved directions driven by nuisance factors | No gene-level association. This is the null at ρ = 0. |

The same outcomes, censoring times and review orders apply across all four settings within a replicate. Each method used two features and the same Efron ridge Cox fit with penalty 1. Scaling, principal components and the RAV compression used training profiles only. At 38 reviews the average draw contained 12.9 observed events. With random review, insufficient events made scores constant in 87%, 56% and 14% of attempts at 5%, 10% and 20% review, and never at 40% or above. Under coverage ordering, one attempt at 40% review gave a constant score. It was a no-gene draw whose 25 reviewed records included a single event.

## 2. Learning curves after centering

**Mean held-out concordance at 38 random reviews.** A value of 0.50 is chance ranking of comparable test pairs.

| Representation | Reserved | Pathway | Unrelated | No gene signal |
|---|---:|---:|---:|---:|
| Centered RAV | **0.6770** | 0.6531 | 0.5067 | 0.4988 |
| Shuffled RAV, mean of 5 | 0.5028 | 0.5044 | 0.5024 | 0.4986 |
| Principal components | 0.6387 | 0.6419 | **0.6413** | 0.5032 |
| Hallmark ranks | 0.5352 | **0.6788** | 0.5040 | 0.4994 |
| Gaussian projections | 0.5024 | 0.5014 | 0.5042 | 0.4995 |
| Profile mean only | 0.4975 | 0.4975 | 0.4975 | 0.4975 |

Shuffled weights now rank near chance in every setting. The Step 20 shortcut is gone. The null setting behaves as intended. A frozen representation can recover only signal that lies in the span it projects onto. In the `unrelated` setting, centered RAVs scored 0.1346 below PCA, which learns its directions from the training expression.

![Random-review learning curves for the reserved and pathway settings](centered_curves.svg)

Coverage ordering on Hallmark distances did not clearly change centered RAV results at 60%. The paired differences from random order were +0.0014 for reserved, +0.0053 for pathway, −0.0029 for unrelated and +0.0016 for no gene signal. Every pointwise 95% interval included zero.

## 3. The eight locked comparisons

Each row is centered RAV at 38 random reviews minus the named control, using paired differences over 200 replicates. The intervals are simultaneous Bonferroni intervals across the eight comparisons, using the Student t distribution with 199 degrees of freedom. A setting qualifies only if all four lower bounds exceed their margins.

| Setting | Control | Margin | Difference | Simultaneous 95% interval | Met |
|---|---|---:|---:|---:|:---:|
| Reserved | Shuffled RAV | +0.005 | +0.1743 | +0.1629 to +0.1857 | yes |
| Reserved | PCA | +0.005 | +0.0384 | +0.0273 to +0.0494 | yes |
| Reserved | Hallmark ranks | −0.010 | +0.1419 | +0.1298 to +0.1539 | yes |
| Reserved | Same method at 62 reviews | −0.010 | −0.0104 | −0.0185 to −0.0024 | **no** |
| Pathway | Shuffled RAV | +0.005 | +0.1488 | +0.1381 to +0.1594 | yes |
| Pathway | PCA | +0.005 | +0.0113 | +0.0001 to +0.0224 | **no** |
| Pathway | Hallmark ranks | −0.010 | −0.0257 | −0.0331 to −0.0183 | **no** |
| Pathway | Same method at 62 reviews | −0.010 | −0.0085 | −0.0152 to −0.0019 | **no** |

**Qualified settings: 0 of 2.** The reserved result came closest. Its point estimate for the review saving sits right at the margin, so the interval cannot exclude a larger loss. In the pathway setting the PCA comparison barely missed. Hallmark scoring was better, as the setting was designed to favour it. The full-review comparison measures loss relative to the same method. A small loss can therefore come from a weak method, not only from efficient reviewing. As the protocol requires, no margin, control or setting changed after the results.

## 4. Changing how the shift relates to risk

The raw methods saw the uncentered profiles. We trained each at ρ = 0, 0.4 or 0.8 using the same 38 random reviews. Each fitted model then scored test profiles whose shift correlation was matched, vanished or reversed. Centered RAV is unaffected by ρ and gives the reference.

| Setting | Centered RAV | Raw RAV, ρ = 0 | Raw RAV, 0.8 → 0.8 | Raw RAV, 0.8 → 0 | Raw RAV, 0.8 → −0.8 | Mean only, 0.8 → −0.8 |
|---|---:|---:|---:|---:|---:|---:|
| Reserved | 0.6770 | 0.6014 | 0.6716 | 0.6235 | 0.5504 | 0.3419 |
| Pathway | 0.6531 | 0.6350 | 0.6631 | 0.5760 | 0.4601 | 0.3419 |
| Unrelated | 0.5067 | 0.5017 | 0.6516 | 0.5046 | 0.3539 | 0.3419 |
| No gene signal | 0.4988 | 0.4979 | 0.6050 | 0.5004 | 0.3937 | 0.3419 |

- **With no shift correlation, centering helps.** Each encoder column has a nonzero gene sum, so the shift enters the raw RAVs as noise. The paired loss for raw compared with centered RAVs was −0.0756 (pointwise 95% interval −0.0842 to −0.0670) in the reserved setting. It was −0.0182 (−0.0236 to −0.0127) for the pathway setting.
- **A matched shift can look like gene signal.** At ρ = 0.8, matched training and test shifts lifted raw RAVs to 0.6516 in `unrelated` and 0.6050 in `no_gene`. Neither setting has a usable gene signal for this encoder. The mean alone reached 0.6612.
- **A reversed shift exposes the shortcut.** From matched to reversed test shifts at ρ = 0.8, raw RAVs lost 0.1212 in the reserved setting and 0.2030 for pathway. Shuffled RAVs lost 0.2962 and 0.2964. Reversed raw RAVs scored 0.1267 below centered RAVs in the reserved setting and 0.1930 below in pathway.

These shift comparisons are descriptive, with pointwise intervals and no multiplicity adjustment. They show what this generator does under a shift we chose. They do not estimate how often real cohorts shift, or by how much.

## 5. What to keep and what to do next

1. Keep the [patient benchmark](RESULTS.md) and the [Step 20 platform decision](FOUNDATION.md) unchanged. The simulations here used fixed checkpoint weights only as priors. No real expression values, labels or follow-up times were used. No patient model was fitted.
2. Any future use of frozen bulk axes should remove the per-profile average, or prove the shift irrelevant. The mean-only and shuffled controls should stay.
3. Neither setting qualified, and the reserved signal shared a checkpoint with the encoder. That leaves no case here for a dedicated RAV label-efficiency study. Hallmark scoring and PCA remain the simpler references.
4. Independent evaluation still depends on linked baseline expression with dated outcomes and a compatible assay. See the [validation assessment](VALIDATION_READINESS.md). No contact, external scoring, publication or deployment took place.

### Verification

The [simulation](../src/oncopredict/centered.py) checks geometry and projection on representative draws. The checks cover zero sums, orthonormality, row-shift removal, factorized against direct projections for all six encoders, and held-out perturbation invariance. Results must match at the review sizes every method shares. A second run with five workers reproduced the 16,800 aggregate rows and the design record byte for byte. The [summary module](../src/oncopredict/centered_report.py) rebuilds the curves, shift table, contrasts and figure from those counts alone. The [independent audit](../scripts/audit_centered.py) uses only the Python standard library. It rechecks the locks, the disjoint axis split, the pairing across settings and every reported estimate. Run `make centered-audit` offline, or `make centered-verify WORKERS=5` to replay everything. That requires the [Step 20 inputs](../docs/foundation_sources.md#reproduce-locally).
