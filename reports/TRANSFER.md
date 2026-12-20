# Does pretraining help a deep network learn from 62 profiles?

**OncoPredict · 14 December 2026 · Synthetic data only**

[Experiment plan](../docs/transfer_protocol.md) · [Data guide](../docs/synthetic.md) · [Research context](../docs/transfer_sources.md) · [Network](../src/oncopredict/transfer_net.py) · [Per-run scores](transfer_results.csv)

**Yes, in the simulated nonlinear task.** Pretraining followed by fine-tuning beat the same network trained from scratch in **100 of 100** fresh experiments. Mean held-out concordance rose from **0.59325 to 0.67000**. The paired change was **+0.07675**, with a 95% Monte Carlo interval of **+0.07139 to +0.08211**.

**The extra source data explain why this result needs care.** The pretrained procedure used 10,000 labelled synthetic source profiles and another 1,000 for validation. Training from scratch used only 62 target profiles. In fact, the network that stopped after pretraining averaged **0.68714**, and a linear Cox model trained on the large source dataset averaged **0.68871**. These results support the value of a large, closely related labelled dataset in this simulator. They leave the advantage of deep learning itself unproven.

![Each dot represents a new nonlinear experiment. Pretraining improves on scratch. The unchanged network and the source linear model are competitive with fine-tuning.](transfer_comparison.svg)

## What we trained

The network takes 64 correlated measurements, transforms them through two hidden layers of 32 and 8 units and outputs a single score. Its 2,352 trainable parameters were optimized by backpropagation in NumPy. The Cox loss handles incomplete follow-up. A person whose follow-up ended without an event still contributes while under observation. A higher score means the model expects an earlier event relative to other profiles.

Each new experiment used independently drawn source training, source validation, target training and target test sets. Within a scenario, all methods saw the same 2,000 test profiles. All six sets of weights were saved before that test split was loaded or generated for evaluation. The model inputs were the numbered features only. The 62 target training profiles had a mean of 20.71 observed events in the nonlinear task, ranging from 10 to 29.

- **Scratch** used 20 full-batch Adam updates on 62 target records from a random initialization.
- **Pretrained + fine-tuned** began at the same random initialization. It trained for 60 updates on 10,000 source records, retained the lowest loss on the 1,000 source validation records and made the same 20 target updates as scratch. Both target schedules used a learning rate of 0.002 and fresh optimizer state.
- **Pretrained, unchanged** used the selected source model directly with zero target labels. **Slower fine-tuning** updated that model at one tenth of the learning rate. Both controls were specified before scoring. The median selected source step for the nonlinear scenario was 23 of 60.
- The two **linear Cox** controls used the same 64 features and a ridge penalty of one. One used 62 target labels and one used 10,000 source labels. Neither needed the 1,000 validation labels.

## Results on fresh simulations

Concordance (C) is the fraction of comparable pairs ranked correctly. For a pair to count, the earlier observed time must be an event. Equal follow-up times are excluded and tied scores receive half credit. Random ordering averages 0.5. A C of 0.67 means about 67% of comparable pairs are ordered correctly. It provides no individual probability or prediction horizon.

| Method | Nonlinear C | Linear C | No signal C |
|---|---:|---:|---:|
| Network from scratch | 0.59325 | 0.59508 | 0.49929 |
| Pretrained + fine-tuned | 0.67000 | 0.66630 | 0.49986 |
| Pretrained, unchanged | 0.68714 | 0.68105 | 0.50218 |
| Slower fine-tuning | 0.68699 | 0.68119 | 0.50193 |
| Linear Cox on target | 0.61779 | 0.61875 | 0.49972 |
| Linear Cox on source | 0.68871 | 0.69234 | 0.50075 |

In the nonlinear task two unobserved factors interact in addition to an additive signal. In the linear task only the additive signal remains. In both, measurements are noisier in the target and the signal points in closely related directions across datasets. In the no-signal task all observed features are independent of both event and censoring times. The near-chance test means are consistent with that control.

### Paired comparisons

The first row was primary. The rest are descriptive checks. Each row subtracts the second model from the first within the same experiment. Wins, ties and losses refer to the first model.

| Contrast | Mean ΔC | SD | Monte Carlo SE | Approx. 95% interval | W / T / L |
|---|---:|---:|---:|---:|---:|
| Nonlinear · pretrained + fine-tuned − scratch | +0.07675 | 0.02702 | 0.00270 | +0.07139 to +0.08211 | 100 / 0 / 0 |
| Linear · pretrained + fine-tuned − scratch | +0.07122 | 0.02654 | 0.00265 | +0.06596 to +0.07649 | 100 / 0 / 0 |
| No signal · pretrained + fine-tuned − scratch | +0.00057 | 0.01152 | 0.00115 | −0.00171 to +0.00286 | 50 / 0 / 50 |
| Nonlinear · fine-tuned − unchanged | −0.01713 | 0.00965 | 0.00097 | −0.01905 to −0.01522 | 4 / 0 / 96 |
| Nonlinear · slow update − unchanged | −0.00014 | 0.00129 | 0.00013 | −0.00040 to +0.00011 | 47 / 0 / 53 |
| Nonlinear · fine-tuned − target ridge | +0.05221 | 0.02068 | 0.00207 | +0.04811 to +0.05631 | 100 / 0 / 0 |
| Nonlinear · unchanged source network − source ridge | −0.00157 | 0.00655 | 0.00066 | −0.00287 to −0.00027 | 43 / 0 / 57 |

Every mean gives each of the 100 fresh experiments equal weight. The intervals use the sample standard deviation of the paired differences divided by √100, multiplied by the two-sided Student critical value with 99 degrees of freedom. They quantify precision for the simulation mean under these choices. The SD column captures variation between experiments. The three scenarios reuse features and initializations within a seed, so we analyze them separately. Secondary intervals have no multiplicity adjustment.

### What went wrong during fine-tuning?

The usual update reduced test concordance relative to the unchanged source network in **96 of 100** nonlinear experiments. Slowing the update preserved most of the source performance. Its interval against the unchanged network includes zero. This experiment does not establish a best learning rate.

After seeing those results we applied each saved model to the 62 training profiles as an **exploratory overfitting check**. These scores played no role in selection. For models that never used target labels the same 62 profiles provide an additional small evaluation sample.

| Method | Nonlinear, 62 training rows | Nonlinear, 2,000 test rows | No signal, 62 training rows | No signal, 2,000 test rows |
|---|---:|---:|---:|---:|
| Network from scratch | 0.91055 | 0.59325 | 0.91399 | 0.49929 |
| Pretrained + fine-tuned | 0.91168 | 0.67000 | 0.90535 | 0.49986 |
| Pretrained, unchanged | 0.69134 | 0.68714 | 0.50651 | 0.50218 |
| Slower fine-tuning | 0.72935 | 0.68699 | 0.63457 | 0.50193 |
| Linear Cox on target | 0.91864 | 0.61779 | 0.91819 | 0.49972 |
| Linear Cox on source | 0.69651 | 0.68871 | 0.50346 | 0.50075 |

In **96** nonlinear experiments, standard fine-tuning improved the ranking on the 62 profiles while hurting the ranking on new profiles. With completely random outcomes, scratch still achieved 0.914 on those 62 profiles and 0.499 on the test set. These gaps are consistent with overfitting. The no-signal case is a useful reminder that excellent training scores can arise from fitting noise.

## Separate example using the saved CSV files

The default dataset (seed 931701) was excluded from the 100-run means. Its nonlinear scenario has 21 observed training events and 667 observed test events. The following scores are from this single example. It has a much larger scratch-to-pretraining gap than the average across new draws.

| Method | Nonlinear C | Linear C | No signal C |
|---|---:|---:|---:|
| Network from scratch | 0.48478 | 0.61431 | 0.48694 |
| Pretrained + fine-tuned | 0.64445 | 0.67023 | 0.47956 |
| Pretrained, unchanged | 0.68022 | 0.67493 | 0.49588 |
| Slower fine-tuning | 0.67733 | 0.67640 | 0.49263 |
| Linear Cox on target | 0.49609 | 0.63852 | 0.49520 |
| Linear Cox on source | 0.67818 | 0.68988 | 0.50463 |

## What follows for OncoPredict

These are entirely synthetic profiles with anonymous features. They were never combined with the 62 human participants in GSE26549. The profile counts coincide by design. A synthetic event has no established biological counterpart. The study does not show that synthetic pretraining improves cancer prediction in people, that fewer real records can safely be collected, or that a particular cell will become malignant.

For future comparisons keep the unchanged source model and both linear controls. A useful next question is whether freezing the learned representation and fitting only a small output layer can help under a larger source-to-target change. Test it on fresh seeds with a fixed label budget. A separate experiment with feature-only pretraining would isolate what can be learned without any source labels.

## Reproduction and model access

From the project root in the locked environment, use `make transfer WORKERS=6` to rebuild the synthetic files if needed, train, score, report and verify. Use `make transfer-verify` for verification of the saved run. These targets require no downloads after setup.

The [training runner](../src/oncopredict/transfer.py) writes 303 checkpoint files under `runs/transfer/checkpoints/`. Each contains four networks and two linear coefficient vectors. The default files are `linear.npz`, `nonlinear.npz` and `null.npz`. Numbered files correspond to seeds 931702 through 931801. The manifest records input hashes, weight hashes and validation trajectories. The [CSV](transfer_results.csv) identifies the worked example with `rep=0`. Every other row is one fresh experiment in a named scenario.

To load the saved example in Python with `src` on the module path, use the following. The result contains relative scores for fictional profiles. Keep the test split reserved for evaluation.

```python
from oncopredict.synthetic import load_split
from oncopredict.transfer import ARMS, checkpoint, read_weights, scores

weights = read_weights(checkpoint(0, "nonlinear"))
x, time, event = load_split("target_test", "nonlinear")
by_method = dict(zip(ARMS, scores(weights, x), strict=True))
```

The [verification code](../src/oncopredict/transfer_analysis.py) reloads all saved weights, recalculates all 1,818 test scores and checks the validation choices. It retrains three runs per scenario. A [separate implementation](../scripts/audit_transfer.py) reconstructs all 18 default scores from weights and CSVs, counts comparable pairs directly and checks the three paired pretraining summaries. [Numerical tests](../tests/test_transfer_net.py) compare the loss to explicit risk sets and check gradients by finite differences.
