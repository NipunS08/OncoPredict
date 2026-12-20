# What can synthetic pretraining tell us?

**The question is whether a large, related training set helps a network rank event times when only 62 target profiles are available.** The [synthetic data generator](synthetic.md) gives both populations the same groups of correlated features. The target measurements contain more noise, and in the nonlinear scenario the interaction is weaker. This design makes it possible to study transfer under a known, limited change in the data.

## Neural survival models and transfer

[Katzman et al. (2018), DeepSurv](https://doi.org/10.1186/s12874-018-0482-1) used a feed-forward network to learn the log relative hazard in a Cox model. This lets the network learn interactions between inputs while preserving the proportional hazards assumption. Comparing the network with a linear Cox model helps assess the value of that flexibility. Concordance measures how well the scores order comparable pairs. An individual probability of an event by a given date would also require a baseline survival estimate and calibration assessment.

Two studies illustrate why the source label budget matters.

- [Sabbatini et al. (2026)](https://pubmed.ncbi.nlm.nih.gov/41812364/) studied disease-free survival using bulk RNA sequencing from 7,509 patients across 27 tumour types. They pretrained on other tumour types and fine-tuned on the target type. Their supervised design motivates reporting all source outcomes used for training and model selection alongside the target budget.
- [Kim et al. (2020), VAECox](https://doi.org/10.1093/bioinformatics/btaa462) pretrained a variational autoencoder on expression data from 20 TCGA datasets before transferring encoder weights to a survival model. Learning from expression alone asks a separate question about how much can be gained without source follow-up labels.

## Interpreting a comparison

Compare pretraining plus fine-tuning against training from scratch to measure the benefit of the whole transfer procedure. Compare the fine-tuned network against the unchanged source model to isolate the effect of adapting to 62 target records. The two comparisons can favour different strategies.

Following [Morris, White and Crowther (2019)](https://doi.org/10.1002/sim.8086), quantify Monte Carlo uncertainty using paired differences across independent simulated experiments. Each experiment contributes one difference, even though many test pairs share the same profiles.

The simulated features lack a biological measurement scale. Both transcriptomic studies concern people already diagnosed with cancer. Applying a model to future oral cancer after a baseline lesion would require compatible measurements, follow-up and an independent patient cohort. [Royston and Altman (2013)](https://doi.org/10.1186/1471-2288-13-33) explain how to evaluate a fitted Cox model in a new population.
