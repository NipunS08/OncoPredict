# Step 12 · What does each concordance measure tell us?

The [protocol](adaptivity_protocol.md) compares two review policies in hypothetical survival studies. Each policy spends the same budget and predicts risk on the same independent test profiles. These comparisons describe ranking performance under the specified generator. They cannot establish effects on patients.

## Primary measure · All simulated event times

After selection and fitting are frozen, only the evaluator can use the simulated event times hidden by censoring. For every pair with distinct event times, give one point if the earlier event receives the higher risk score, half for a score tie and zero otherwise. Average the points to obtain concordance \(C\).

Switching on selective follow-up leaves the underlying event times unchanged. The primary measure therefore keeps the same test pairs while allowing different training observations to change the fitted rankings.

## Secondary measure · Observable ordering

For observed follow-up \(Y=\min(T,D)\), where \(T\) is event time and \(D\) is censoring time, count a pair only if one \(Y\) is strictly earlier and that record ends in an event. Use the same score credits. Report the fraction of pairs retained alongside this \(C\).

[Uno et al.](https://pubmed.ncbi.nlm.nih.gov/21484848/) explain why this measure depends on the censoring distribution. [Han, Zhang and Shao](https://pmc.ncbi.nlm.nih.gov/articles/PMC5909734/) show that even equal underlying concordances can yield different observed concordances. Here a latent factor influences both event risk and selective censoring. The switch also shortens follow-up overall. A change in observed concordance alone cannot isolate either mechanism.

## Which pairs drive the result?

[Wang et al.](https://ai.jmir.org/2026/1/e85822) distinguish within-group and cross-group ranking. Partition the complete event-time pairs into two within-group sets and one between-group set when the rare group is present. Report counts and concordance separately. Within a draw, the overall score weights each set by its pair count. At 5% prevalence, two randomly drawn profiles both belong to the rare group only 0.25% of the time. Poor ordering within that group can barely move the overall score.

## Monte Carlo precision

The ADEMP framework links simulation aims, data generation, target quantities, methods and performance measures ([Morris, White and Crowther](https://pubmed.ncbi.nlm.nih.gov/30652356/)). Here, compute each paired contrast once per independent draw. Its sample standard deviation describes variation across hypothetical studies. Divide by \(\sqrt{800}\) for the Monte Carlo standard error of the mean. Shared profiles make pairs and matched conditions dependent. The protocol’s simultaneous intervals quantify simulation precision under these assumptions. They cannot account for misspecification of the generator.
