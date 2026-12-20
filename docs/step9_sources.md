# Steps 9–10 · What can a network learn without source outcomes?

**Can learning to reconstruct hidden measurements improve the ranking of future events when few target records have been reviewed?** The [synthetic generator](synthetic.md) creates groups of correlated features. A model can use the visible members of a group to estimate a hidden member. Whether it retains the directions needed for prediction is a separate question.

## How the experiment relates to prior work

- [Vincent et al. (2010)](https://www.jmlr.org/papers/v11/vincent10a.html) trained denoising autoencoders to recover clean inputs from corrupted versions. [Yoon et al. (2020), VIME](https://proceedings.neurips.cc/paper_files/paper/2020/hash/7d97667a3e056acab9aaf653807b4a03-Abstract.html) combined tabular reconstruction with a second task of identifying which entries were corrupted. OncoPredict uses the mask to score reconstruction errors on hidden entries only.
- [Kim et al. (2020), VAECox](https://doi.org/10.1093/bioinformatics/btaa462) pretrained a variational autoencoder on RNA sequencing measurements from 20 TCGA datasets and fine-tuned transferred weights for survival prediction. Here we freeze the encoder so that only the final linear model learns from target follow-up.
- [Gross et al. (2024)](https://doi.org/10.1038/s41598-024-67023-8) included masking autoencoders, principal component analysis (PCA) and original features in a bulk RNA sequencing benchmark that evaluated survival prediction. This precedent motivates asking whether a nonlinear encoder adds anything beyond linear compression.

## How to read the comparison

The autoencoder trains on 10,000 fictional profiles with 64 measurements each. It hides 25% of entries and learns to predict them from the rest. Validation uses measurements from 1,000 additional source profiles. Both stages use **zero source follow-up labels**. A ridge-penalized Cox model then uses the eight frozen encoder outputs and follow-up from 4 to 62 target records, subject to sufficient observed events.

The random encoder controls for the architecture and compressed dimension. Eight principal components provide a linear alternative with the same output dimension. Comparing each approach at matched review budgets separates the value of learning the representation from the effect of acquiring more outcomes. The supervised source model has access to additional labels and must be interpreted separately.

These methods have precedents. The experiment tests a hypothesis under known simulated conditions. The features have no mapping to human genes, and the simulation cannot establish either methodological priority or transfer to people.
