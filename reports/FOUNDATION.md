# Step 20 · Can a pretrained expression model transfer to the oral lesion study?

**Keep the two Hallmark pathways and ridge Cox as the patient benchmark.** We verified the GenomicSuperSignature checkpoint and reproduced its example scores. Only **861 of 4,764 expression patterns** retained enough of their original weight on the study's gene list. The protocol required 2,382. We stopped the patient comparison at this point. There is no new estimate of patient accuracy or follow-up savings.

**The simulation exposed a shortcut.** Even after shuffling gene assignments, a model could rank fictional outcomes using an overall expression shift. In 100 fresh simulations the average across genes alone scored **0.6924**. Removing each profile's average reduced the shuffled control from **0.6843 to 0.5008**, close to chance. A useful transfer test needs a control for that shift.

[Sources and reproduction](../docs/foundation_sources.md) · [Original study screen](FOUNDATION_SCREEN.md) · [Patient protocol](../docs/foundation_protocol.md) · [Checks](foundation_checks.json) · [All paired comparisons](foundation_contrasts.csv)

## 1. Why the patient comparison stopped

A replicable axis of variation (RAV) is a weighted combination of genes learned from bulk expression studies. To use one on a different assay we have to know which genes are measured and how much each missing gene matters. For each axis we divided the sum of squared weights on matched genes by the sum on all model genes. A few missing genes with large weights can matter more than many with small weights.

We set the [technical criteria](../configs/foundation.json) before the new comparison. The source list had to cover at least 70% of checkpoint genes. At least half the axes also had to keep 70% or more of their squared weight. These are pilot safeguards, not established clinical standards.

| Check | Source platform | Common-symbol sensitivity |
|---|---:|---:|
| Symbols available | 19,036 | 11,879 |
| Exact matches out of 13,934 checkpoint genes | 9,683 (69.49%) | 7,021 (50.39%) |
| Median share of squared weight missing | 44.82% | 69.80% |
| Axes retaining at least 70% | 861 (18.07%) | 145 (3.04%) |
| Axes retaining at least 60%, descriptive only | 1,944 | 540 |

The source needs 71 more exact gene matches to clear the first criterion. The larger shortfall is **1,521 patterns** on the second. Even a 60% cutoff would leave fewer than half. Squared loading weight is a property of the model. It cannot tell us the fraction of biological signal or predictive accuracy lost. The shared list is the [existing Step 3 symbol list](COMPATIBILITY.md). No external cohort was scored.

![Fraction of model axes supported across loading thresholds for both gene lists](foundation_platform.svg)

[Losses for all 4,764 axes](foundation_loading_loss.csv) · [Platform checks](../src/oncopredict/foundation_model.py)

### Checks that passed

- **Release identity.** The original candidate URL pointed to a beta release. The pinned [C2 release](../docs/foundation_sources.md#what-was-transferred) was version 1.1.1. All 536 embedded training IDs matched the study manifest. All 20 example loading columns agreed with the full release.
- **Study provenance.** [Two additional links](../docs/foundation_sources.md#which-additional-studies-could-be-linked) brought coverage to **535 of 536** studies. No direct OncoPredict BioProject match was identified. ERP023082 and possible donor overlap remain unresolved.
- **Numerical fidelity.** The public example reproduced both upstream checks, −0.7251 and −30.8220. Masking that example to source symbols gave a median per-axis error of 0.01235 standardized units. It started with only 7,030 matching genes and lost just 344 of them. Its good agreement cannot establish full-platform coverage.
- **Isolation.** Direct and algebraically rearranged calculations agreed within 10⁻⁸ on generated profiles. Changing a held-out profile left the training features and other predictions unchanged. Published joint-RMA preprocessing would remain a limitation of any later source study.

## 2. What the pipeline recovered from invented profiles

We ran a separate [synthetic rehearsal](../docs/foundation_rehearsal.md) after the compatibility failure. All expression values, times and censoring events for this experiment were generated. We used the actual symbol mapping, two Hallmark gene sets and 861 retained RAV columns. The experiment tests the pipeline under deliberately chosen signals. It contains no observations of how a lesion progressed.

Each of 50 independent cohorts contained 62 fictional profiles. Each profile received outcomes under three settings. One depended on two directions derived from the retained loading matrix. A second depended on pathway factors. The third was independent of expression. In each setting we used three held-out folds and five starting orders. All models reviewed the same records within a policy. Each got **two features** and the same ridge Cox fit. The pretrained representation was fixed and was compressed to two components using training profiles only.

**Mean held-out concordance at 60% random review.** Each training fold paid for 25 or 26 follow-up records. A score of 0.50 means chance ranking of comparable pairs. It is not a probability of developing cancer.

| Representation | Planted RAV signal | Planted pathway signal | No signal |
|---|---:|---:|---:|
| Pretrained RAVs | 0.6620 | 0.5374 | 0.4882 |
| Hallmark rank scores | 0.4939 | 0.6727 | 0.5030 |
| Principal components of expression | 0.5817 | 0.5667 | 0.5077 |
| Two random projections | 0.4933 | 0.4905 | 0.4952 |
| RAVs with shuffled gene assignments | 0.6709 | 0.5240 | 0.5049 |

With planted RAV signal, the paired change from Hallmarks was +0.1681 (95% Monte Carlo interval +0.1352 to +0.2009). With pathway signal, it was −0.1353 (−0.1568 to −0.1138). Even under planted RAV signal, the original RAV model scored 0.0089 below the shuffled control (difference −0.0223 to +0.0045). That unexpected result motivated the follow-up below.

**Review costs and sparse events.** We used 5%, 10%, 20%, 40%, 60%, 80% and 100% of the training pool. In the first three budgets, 97.1%, 81.3% and 37.6% of attempts produced constant predictions because of insufficient event support. Those attempts received half credit per pair. Under planted RAV signal, RAV concordance with random review was 0.6620 at 60% and 0.6745 at full review. The weighted mean over 40%, 60% and 80% was 0.6564. The corresponding weighted result with coverage selection was 0.6557. These comparisons establish no safe reduction in reviews.

**Null check.** With no planted signal the five random-review means at 60% ranged from 0.4882 to 0.5077. The RAV-minus-PCA interval excluded zero even here (−0.0367 to −0.0023). These are descriptive intervals over many comparisons without multiplicity adjustment. A single interval can mislead.

![Random-review learning curves for three invented settings and results of the fresh overall-shift check](foundation_simulations.svg)

[All 210 curve points](foundation_curves.csv) · [Weighted and full-review results](foundation_summary.csv) · [First 52,500 aggregate records](foundation_counts.csv)

## 3. Why shuffling worked

Shuffling which gene receives each weight preserves the sum of those weights. When most genes move together, a weighted sum can still carry that shared movement after shuffling. In this generator the squared cosine between the planted risk direction and the constant direction was **0.749**. This describes the alignment of two mathematical vectors. It does not mean that 74.9% of cancer risk was explained.

We documented a [post hoc diagnostic](../docs/foundation_offset.md) and then generated **100 new cohorts** with the same RAV-based signal. We removed each profile's mean across the 9,683 matched genes before projection. This differs from the usual training-fold operation of centering each gene across people. We repeated random review at 60%.

| Method | Original C | After removing the profile mean | Paired drop with 95% Monte Carlo interval |
|---|---:|---:|---:|
| Pretrained RAVs | 0.6727 | 0.6417 | 0.0309 [0.0234, 0.0384] |
| Shuffled gene assignments | 0.6843 | 0.5008 | 0.1835 [0.1644, 0.2025] |
| Profile mean alone, one feature | 0.6924 | — | — |

After removing the common shift, correctly assigned weights outscored shuffled weights by 0.1410 [0.1192, 0.1627]. The simulator used those very weights to create the signal. This illustrates a mechanism by which a control can appear effective. It offers no evidence that the same mechanism explains real disease. The direction signs, one fixed permutation, chosen signal magnitude and censoring law all limit generalization.

[Geometry](foundation_geometry.json) · [2,500 follow-up aggregates](foundation_offset.csv) · [Paired intervals](foundation_contrasts.csv)

## 4. What to keep and what to do next

1. Keep the [original patient benchmark](RESULTS.md) unchanged. Reconsider this checkpoint only with an independently justified assay mapping or a compatible bulk platform. Do not relax a cutoff in response to a promising simulation.
2. For another synthetic transfer study, separate the common expression shift from the planted risk direction by construction. Vary their correlation, use several fixed gene permutations and retain a mean-only control. Freeze these choices before fresh draws.
3. Independent evidence still requires patient linkage, baseline sampling, time to first event or last follow-up, valid censoring and a donor-overlap review. The [validation assessment](VALIDATION_READINESS.md) remains in force. No contact, clinical scoring, publication or deployment took place.

### Verification

The [replay](../src/oncopredict/foundation.py) checks identical purchases, disjoint folds and equal predictions at shared review boundaries. We pooled comparable pairs across folds, averaged the five starts within each cohort and used independent cohorts for the paired uncertainty estimates. Repeated starts do not increase the number of independent cohorts. Both experiments reproduced byte for byte. The [independent audit](../scripts/audit_foundation.py) recomputed the reported estimates from aggregate records. Run `make foundation-audit` locally or see the [full reproduction instructions](../docs/foundation_sources.md#reproduce-locally).
