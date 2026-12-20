# Synthetic pretraining · comparison plan

**14 December 2026 · Exploratory local specification**  
[Dataset](synthetic.md) · [Scientific context](transfer_sources.md) · [Settings](../configs/transfer.json) · [Network](../src/oncopredict/transfer_net.py)

This plan uses only the fictional 64-feature data. It was set before fitting the study models or scoring the held-out profiles. The generator, default training counts and simulated relationships were known. Prior engineering checks included synthetic data integrity, gradient tests and ten timing steps on a separate generated training set. There is no public preregistration. This is a separate experiment from the candidate selection rule in Step 8.

## Question and primary comparison

Does **supervised synthetic pretraining followed by fine-tuning** improve held-out concordance over the same network trained from scratch on 62 target records? The primary outcome is the mean paired difference, pretrained minus scratch, in the nonlinear scenario. We expect a gain because source and target measurements share the same eight groups and underlying signal. A positive lower endpoint of the approximate 95% Monte Carlo interval supports an advantage under this generator. A negative upper endpoint favours scratch. Otherwise interpret the direction as unresolved.

- Use the existing CSV cohort (seed 931701, replicate 0) as a separate worked example. Its counts were already inspected. The primary comparison uses the next 100 independent seeds, 931702–931801 inclusive. Each draw regenerates all four splits, including the entire pretraining dataset. Round the features to seven decimals as in the CSV export. No real person, biological measurement or observed clinical duration enters training or evaluation.
- Within each draw, use the same target features, training outcomes, test set and starting random network for both learning routes. Seed the initial weights with 4,000,000 plus the dataset seed. Use one initialization per experiment. The three scenarios share profiles and initial weights while having separate outcomes. Train a fresh source model in each scenario. Keep scenario results separate.
- The target training set has 62 records and the test set has 2,000. Each profile has 64 noisy measurements with known population mean zero and variance one. Use them as supplied. Keep IDs, times, outcomes, other scenarios and hidden factors out of the feature matrix. Generate or load the test split for scoring only after saving the weights. The test split was previously checked for file integrity during data creation.
- Use the additive (linear) and no-signal (null) scenarios as diagnostics. On null data the model means should fluctuate around 0.5. Investigate systematic deviations before interpreting gains. These controls, supplementary models, the example and secondary contrasts do not constitute multiple confirmatory claims.

## Fixed models and training costs

| Route | Synthetic source labels | Target labels | Procedure |
|---|---:|---:|---|
| Scratch | 0 | 62 | Initialize randomly. Train all layers for 20 steps at 0.002. |
| Pretrained | 10,000 train + 1,000 validation | 62 | Train on the source and fine-tune all layers for the same 20 steps at 0.002. |
| Source only | 10,000 train + 1,000 validation | 0 | Keep the validation-selected source network unchanged. |
| Slower fine-tuning | 10,000 train + 1,000 validation | 62 | Start from the same source checkpoint. Use 20 steps at 0.0002. |
| Target ridge | 0 | 62 | Linear Cox model on the same 64 target inputs. |
| Source ridge | 10,000 train | 0 | Linear Cox model on source inputs, evaluated without adaptation. |

The four neural routes use a 64 → 32 → 8 → 1 network, with SiLU activation $z/(1+\exp(-z))$ after each hidden layer. There are 2,352 trainable parameters including hidden biases. The linear output has no intercept. Use seeded Xavier uniform weights and zero biases, full-batch Adam with a fresh optimizer at each stage, moment coefficients 0.9 and 0.999, and epsilon $10^{-8}$. Pretrain for 60 steps at 0.01. After each step evaluate the unpenalized Cox loss on the 1,000 source validation records. Keep the earliest step with the lowest validation loss. No target labels select a stopping time. Both ridge controls use L-BFGS and penalty 1.

For observed times $y_i$, event indicators $\delta_i$, event count $D$ and scores $f_i$, the loss is

$$
\frac{1}{D}\sum_{i:\delta_i=1}\left[\log\sum_{j:y_j\ge y_i}\exp f_j-f_i\right]
+\frac{\lambda}{2}\sum_{\ell}\|W_\ell\|_F^2.
$$

Use $\lambda=0.001$ on neural weights and leave biases unpenalized. A censored record remains in each risk set through its follow-up. Sort by descending time to evaluate all risk sets by cumulative sums. The generator uses continuous times. Fail loudly for tied times, zero events, nonfinite predictions or a missing comparison. Do not substitute new seeds.

## Evaluation and interpretation

- Calculate strict concordance with the existing fast implementation. Count a pair only when the earlier observed time is an event. Higher predicted score should belong to that earlier event. Award half credit for a score tie. Report the mean of per-draw scores so each replication has equal weight.
- For each paired difference report its sample SD and Monte Carlo SE (SD divided by 10), with a Student interval using 99 degrees of freedom. Also report win and loss counts. The estimates average over new source data, target training and test sets and initialization. Individual comparable pairs share subjects. They are not independent replications.
- Compare fine-tuning with the unchanged source network to check whether updating on 62 examples helps. A pretraining advantage over scratch could be explained entirely by access to many more source labels. Compare with both linear controls and report weaker results. Retain the original primary contrast regardless of the best observed route.
- Save weights and validation traces, verify repeatability, check the loss and gradients against direct calculations and independently recount default scores. No outcome-specific tuning after evaluation. This design does not test synthetic-to-human transfer, unlabelled pretraining, clinical risk calibration or any ability to identify a cell destined to become malignant.
