# Steps 9 and 10 · Learning from profiles without source outcomes

**15 December 2026 · Synthetic simulation only**  
[Experiment plan](../docs/pretraining_protocol.md) · [Prior work](../docs/pretraining_sources.md) · [Network](../src/oncopredict/pretraining_net.py) · [Training code](../src/oncopredict/pretraining.py) · [All results](pretraining_results.csv)

**The autoencoder learned useful features from unlabelled data. PCA performed better.** In 100 fresh nonlinear simulations with 62 target records, the masked autoencoder averaged **0.61085** concordance. An identical encoder with untrained weights averaged **0.54562**. Eight principal components from the same unlabelled training profiles averaged **0.63356**.

The autoencoder beat the untrained encoder in 91 of 100 runs. Its mean gain of +0.06523 had a 95% Monte Carlo interval of +0.05589 to +0.07458. Against a linear model using all 64 target features directly, the difference was +0.00106 with an interval of −0.00642 to +0.00854. We cannot conclude that the autoencoder reduces the number of follow-up records needed.

![Synthetic learning curves with numbers of supported fits. The data and paired intervals appear below.](pretraining_learning.svg)

## Step 9 · What did the network learn?

Imagine seeing 64 measurements but having no information about future events. During training, we hid 16 measurements in each profile. The network predicted those entries using the other 48. It got a new mask each epoch. This gives the network a learning signal even when no follow-up record has been opened.

1. The encoder transformed 64 measurements through 32 hidden units into eight numbers. A linear decoder reconstructed all 64 entries. Only the hidden entries counted towards reconstruction error.
2. Each draw used **10,000 unlabelled training profiles and 1,000 unlabelled validation profiles**. The encoder, random-feature control and principal component analysis (PCA) used zero source event flags or durations. The runner generated source outcomes for the supervised comparisons only after fitting every method that could operate without them.
3. We picked the lowest masked validation error among ten epochs, set the decoder aside and froze the encoder. A separate ridge Cox model learned eight coefficients from the available target follow-up. The untrained encoder and PCA used the same type of head and the same regularization.
4. We froze and saved all fitted parameters before generating 2,000 test profiles per draw. Neither the target test features nor outcomes selected the model. Training and validation draw new source data on every replication. All scenarios share the same feature matrices within a replication and have distinct outcomes.

### Reconstruction check

The mean masked validation error was 1.0030 when predicting zero, 1.0454 with initial weights and **0.4733** for the selected model. The median chosen epoch was 10. Validation selected the checkpoint, so this comparison is a training diagnostic. Accurate feature reconstruction alone cannot establish useful survival ranking.

### Held-out rankings with all 62 target records available

Concordance (C) is the fraction of comparable pairs ranked correctly. The earlier observed time must be an event. Tied predictions receive half credit and pairs with equal durations are excluded. Higher scores should correspond to earlier events. Chance averages 0.5. There is no estimate of individual cancer probability. The last column is the normalized area under the nonlinear learning curve from 20% to 100% review.

| Model | Nonlinear C | Linear C | No-signal C | Nonlinear area |
|---|---:|---:|---:|---:|
| Masked autoencoder | 0.61085 | 0.61895 | 0.50049 | 0.58859 |
| Untrained encoder | 0.54562 | 0.54983 | 0.50069 | 0.53425 |
| PCA | 0.63356 | 0.64193 | 0.50106 | 0.60882 |
| Target ridge Cox | 0.60979 | 0.61951 | 0.50197 | 0.58881 |
| Network from scratch | 0.58700 | 0.59566 | 0.50106 | 0.56690 |
| Supervised + fine-tuned | 0.67120 | 0.66586 | 0.50028 | 0.67018 |
| Supervised, unchanged | 0.69034 | 0.68192 | 0.49886 | 0.69034 |
| Source ridge Cox | 0.69129 | 0.69242 | 0.49801 | 0.69129 |

The first five methods need no source outcomes. The two supervised networks used 10,000 labelled training profiles and 1,000 labelled validation profiles. Source ridge used 10,000 labelled profiles. The unchanged network and source ridge spent zero target labels at every point. The supervised routes therefore answer a different cost question. The no-signal results stayed near chance, as expected when measurements carry no outcome information.

### Paired differences

Each difference below is masked minus the named comparison. The full-budget nonlinear comparison with untrained features was primary. Other rows are descriptive. The area row averages paired differences over 20%, 40%, 60%, 80% and 100% with weights ⅛, ¼, ¼, ¼ and ⅛.

| Comparison | Mean difference | SD | Monte Carlo SE | 95% interval | Wins / ties / losses |
|---|---:|---:|---:|---:|---:|
| Untrained encoder · primary | +0.06523 | 0.04710 | 0.00471 | +0.05589 to +0.07458 | 91 / 0 / 9 |
| PCA | −0.02271 | 0.03176 | 0.00318 | −0.02901 to −0.01641 | 20 / 0 / 80 |
| Target ridge Cox | +0.00106 | 0.03769 | 0.00377 | −0.00642 to +0.00854 | 53 / 0 / 47 |
| Network from scratch | +0.02386 | 0.03494 | 0.00349 | +0.01692 to +0.03079 | 72 / 0 / 28 |
| Supervised + fine-tuned | −0.06035 | 0.03751 | 0.00375 | −0.06779 to −0.05290 | 2 / 0 / 98 |
| PCA · 20–100% average | −0.02023 | 0.02563 | 0.00256 | −0.02532 to −0.01515 | 19 / 0 / 81 |
| Untrained encoder · linear | +0.06911 | 0.04763 | 0.00476 | +0.05966 to +0.07856 | 91 / 0 / 9 |
| Untrained encoder · no signal | −0.00020 | 0.01797 | 0.00180 | −0.00377 to +0.00336 | 47 / 0 / 53 |

In the nonlinear scenario, the autoencoder beat the network trained from scratch but trailed PCA by 0.02271 at full review. It also lagged PCA by 0.02023 on the average learning curve. The extra source labels available to supervised pretraining gave it a substantial advantage in this simulation.

## Step 10 · What changed as we bought more follow-up?

Each simulated training pool contained 62 target profiles. We drew a random order independently of outcomes, then took longer prefixes of the same order. Each record cost one review even if follow-up ended before any event. Every approach used exactly the same paid subset when fitting on the target. Budgets round up. For example, nominal 20% buys 13 records.

The table shows the nonlinear task. A fit was supported if the reviewed records contained at least three observed events and a comparable pair. This is a training rule, with no claim that three events suffice for a reliable model. We retained unsupported runs. The first five methods returned an uninformative ranking with C = 0.5. Supervised transfer kept the original pretrained network in those runs.

| Budget | Paid | Mean events | Fits supported | Masked | Untrained | PCA | Target ridge | Scratch | Supervised |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5% | 4 | 1.40 | 10/100 | 0.50386 | 0.50226 | 0.50370 | 0.50328 | 0.50389 | 0.68825 |
| 10% | 7 | 2.36 | 41/100 | 0.51669 | 0.50397 | 0.52262 | 0.52048 | 0.51583 | 0.68166 |
| 20% | 13 | 4.30 | 89/100 | 0.55334 | 0.51790 | 0.56711 | 0.55925 | 0.53490 | 0.67176 |
| 40% | 25 | 8.65 | 99/100 | 0.57546 | 0.52620 | 0.59278 | 0.57671 | 0.55629 | 0.66857 |
| 60% | 38 | 12.94 | 100/100 | 0.59325 | 0.53629 | 0.61547 | 0.59140 | 0.57008 | 0.66963 |
| 80% | 50 | 17.07 | 100/100 | 0.60355 | 0.54275 | 0.62670 | 0.60262 | 0.58028 | 0.67103 |
| 100% | 62 | 21.36 | 100/100 | 0.61085 | 0.54562 | 0.63356 | 0.60979 | 0.58700 | 0.67120 |

At four reviews only 10 of 100 draws supported a target fit. Seven reviews raised this to 41. At 13 reviews, 89 supported fitting. The change in mean performance at small budgets reflects both more information within a fit and fewer runs forced to tie. The apparent strength of supervised transfer at the smallest budgets partly reflects its ability to fall back on a fully trained source network.

### Can fewer labels match a full-review comparison?

The second column conditions on the subset of draws where target training was possible. It is a diagnostic, since that restriction selects favourable event counts. The remaining columns include every draw. PCA uses the same budget as the masked model. Full ridge always uses 62 target records.

| Paid | Masked C when supported | Masked − PCA | 95% interval | Masked − full ridge | 95% interval |
|---|---:|---:|---:|---:|---:|
| 4 | 0.53864 | +0.00017 | −0.00202 to +0.00236 | −0.10593 | −0.11446 to −0.09739 |
| 7 | 0.54072 | −0.00593 | −0.01197 to +0.00011 | −0.09310 | −0.10357 to −0.08262 |
| 13 | 0.55993 | −0.01377 | −0.02195 to −0.00559 | −0.05645 | −0.06847 to −0.04443 |
| 25 | 0.57622 | −0.01733 | −0.02491 to −0.00974 | −0.03433 | −0.04433 to −0.02434 |
| 38 | 0.59325 | −0.02222 | −0.02884 to −0.01561 | −0.01654 | −0.02598 to −0.00711 |
| 50 | 0.60355 | −0.02315 | −0.02895 to −0.01735 | −0.00625 | −0.01403 to +0.00154 |
| 62 | 0.61085 | −0.02271 | −0.02901 to −0.01641 | +0.00106 | −0.00642 to +0.00854 |

At 50 reviews the masked model differed from full ridge by −0.00625 with an interval of −0.01403 to +0.00154. An interval containing zero does not establish equivalence. There was no preset acceptable loss. We do not claim a minimum review count.

**Exploratory observation after seeing the curves.** PCA with 38 reviews averaged 0.61547 against 0.60979 for raw-feature ridge with 62 reviews. The paired difference was +0.00568 with an interval of −0.00097 to +0.01234. At 50 reviews it was +0.01690 with an interval of +0.01234 to +0.02147. These comparisons suggest a question for fresh simulations. They were inspected after comparing budgets, so they do not support a claim of label savings.

## How strong is this evidence?

- Each estimate uses 100 fresh draws, seeds 941701–941800. One paired difference per draw contributes to the mean. The sample SD describes variation across datasets and initializations. The Monte Carlo SE equals SD / √100. Intervals use Student's t with 99 degrees of freedom and quantify precision for the generator mean. The multiple secondary comparisons have no multiplicity adjustment.
- Replicate 0 was kept separate. On that earlier nonlinear example at 62 labels, masked C was 0.52527, untrained C was 0.48771 and PCA C was 0.51445. One draw can reverse the average ordering. All 15 comparable full-budget scores across the three scenarios matched the [prior experiment](TRANSFER.md).
- The generator uses eight independent latent factors with linear, correlated measurements. This structure favours linear compression. Both the encoder and PCA receive a dimension chosen with knowledge of that structure. A nonlinear event mechanism does not imply a nonlinear measurement mechanism. Only the final linear head learns from target outcomes after the encoder is frozen.
- All profiles are fictional. The simulated measurements have no direct mapping to human genes. No GSE26549 or external records were used. These comparisons cannot establish generalization to people, prediction of cell fate, clinical benefit or a safe reduction in follow-up.

**Next research decision.** Keep PCA, raw-feature ridge and random review as controls. To test active selection, first fix a question about which records to open in a small pool. Compare selectors under exactly the same frozen representation, review budget and random start. Then repeat with the other representation to separate better data selection from better compression.

## Reproduce and inspect

Run `make pretraining WORKERS=6` after setup for both Steps 9 and 10. No patient files, downloads or GPU are needed. `make pretraining-report` regenerates reports from complete records. `make pretraining-verify` reloads all 101 weight archives, rescores all 2,121 scenario and budget combinations, checks validation choices and repeats the fits for replicates 0, 1 and 100. `make pretraining-audit` uses a [separate standard-library implementation](../scripts/audit_pretraining.py) to recount 168 means, 21 support counts and six paired comparisons.

The [protocol amendment](../docs/pretraining_protocol.md#numerical-amendment-before-the-first-completed-run) records a numerical interruption and restart on identical seeds. BFGS retried 2 linear fits across replicates 3, 41. No training draws were dropped.

[All score rows](pretraining_results.csv) · [Learning curve](pretraining_learning.svg) · [Verification code](../src/oncopredict/pretraining_analysis.py) · [Gradient checks](../tests/test_pretraining_net.py) · [Isolation and support tests](../tests/test_pretraining.py)

With `src` on the Python path, inspect the saved example as follows. The returned vectors are relative ranking scores on the fictional test set.

```python
from oncopredict.pretraining import load_weights, scores, seed_for
from oncopredict.synthetic import generate

x, _ = generate("target_test", seed_for(0))
example = scores(load_weights(0), x.round(7), "nonlinear", 60)
assert len(example["masked"]) == 2000
```
