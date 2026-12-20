# Steps 9 and 10 · Can feature reconstruction help a model learn from scarce follow-up?

**15 December 2026 · Local exploratory specification**  
[Data generator](synthetic.md) · [Earlier supervised comparison](../reports/TRANSFER.md) · [Network](../src/oncopredict/pretraining_net.py) · [Configuration](../configs/pretraining.json)

We know the synthetic generator, the previous supervised results and the default example. This plan was fixed locally before evaluating the new experiment. It is not a public preregistration. No patient data enter this experiment.

## Step 9 · One primary comparison

In the nonlinear setting, with all 62 target follow-up records available, compare the held-out concordance of a **frozen masked autoencoder plus a ridge Cox head** with an **identically initialized, untrained frozen encoder plus the same head**. Both heads have eight coefficients and neither encoder sees source outcomes. The difference isolates feature learning with fixed architecture and head. A positive lower endpoint of the paired 95% Monte Carlo interval supports an advantage under this generator. A negative upper endpoint favours the untrained encoder. Otherwise the direction is unresolved.

Reconstruction may recover correlations without finding the directions most predictive of the outcome. Compare against eight principal components from the same unlabelled source, a ridge Cox fit on the original 64 measurements, the earlier scratch network, and supervised transfer. An advantage over random features alone cannot establish an advantage over linear dimension reduction or a reduction in required labels.

### Inputs and mechanism

- Use the [fictional feature distribution](synthetic.md). For each replication draw 10,000 source training profiles and 1,000 separate source validation profiles. Generate only the feature streams before fitting the autoencoder, untrained control and PCA. Never use source outcomes for these representations or their validation. The 62 target profiles and the 2,000 test profiles are independent draws with noisier measurements.
- Use seeds 941701 through 941800 for 100 fresh draws including fresh source data, all target data and network initialization. Seed the network with the cohort seed plus 4,000,000. Use one encoder per draw for the linear, nonlinear and null scenarios because all three use the same features. Replicate 0 uses the known synthetic example, seed 931701, separately. Round inputs to seven decimal places as in the CSVs. Verify equality with the earlier generator and reproduce the earlier full-budget supervised controls on that example.
- Hide exactly 16 of 64 entries uniformly in each row and replace them with zero. Draw new masks every pass through the source training data. Use independent fixed masks on the source validation set. Two SiLU hidden layers with widths 32 and 8 encode the masked features. The linear decoder predicts all 64 measurements. If $M$ denotes the set of hidden entries and $\tilde X$ denotes the corrupted input, minimize

$$
\frac{1}{|M|}\sum_{(i,j)\in M}\big[f_\theta(\tilde X)_{ij}-X_{ij}\big]^2
+\frac{10^{-4}}{2}\sum_\ell\|W_\ell\|_F^2 .
$$

- Train all three weight matrices and biases with Adam for 10 epochs, batches of 250 and learning rate 0.004. Use moment coefficients 0.9 and 0.999 and epsilon $10^{-8}$. Exclude biases from the penalty. Keep the earliest epoch with the lowest masked validation mean squared error. Record the initial network and zero-fill errors. These validation errors were used for selection. They cannot establish out-of-sample predictive benefit.
- Discard the decoder for survival ranking. Supply unmasked measurements to the frozen encoders. Center each eight-dimensional representation and divide by its own population SD, both estimated on the 10,000 source training profiles. Use the same convention for PCA fitted to centered source profiles. The raw features have known population variance one and use their native units. Use the same ridge penalty of one for all Cox heads. Do not tune on target performance.

## Step 10 · How does the ranking change with the review budget?

For each draw permute all 62 target training indices uniformly using a separate stream keyed by the dataset seed and 910. Use the same nested prefixes in every scenario and model. Each record reveals duration and event status together, including censored records. Never condition the permutation on outcomes. Fit each budget independently from its original initialization or source checkpoint. Exclude unpaid records from the target fit. Do not treat the different budgets from a single draw as independent.

| Nominal budget | 5% | 10% | 20% | 40% | 60% | 80% | 100% |
|---|---:|---:|---:|---:|---:|---:|---:|
| Paid records, rounded up | 4 | 7 | 13 | 25 | 38 | 50 | 62 |

**Secondary contrast.** In each fresh nonlinear replication, calculate masked minus PCA concordance averaged over the nominal 20–100% curve using normalized trapezoid weights ⅛, ¼, ¼, ¼, ⅛. Show 5% and 10% separately because very few events are expected. Compare all budgets on the same test profiles, with an interval for each key paired difference. As a further diagnostic compare each masked budget to full target ridge. Do not select a minimum budget by searching for favourable point estimates. No equivalence margin has been set.

| Model | Source follow-up | Use of target follow-up |
|---|---:|---|
| Masked, untrained encoder, PCA | 0 | Ridge Cox regression on eight frozen features |
| Target ridge | 0 | Ridge Cox regression on 64 raw features |
| Scratch | 0 | Full two-hidden-layer survival network, 20 updates |
| Supervised transfer | 10,000 training + 1,000 validation | 20 updates from the source network |
| Unchanged supervised network | 10,000 training + 1,000 validation | None |
| Source ridge | 10,000 training | None |

Use the [previous supervised training settings](transfer_protocol.md) and the same initial encoder weights for all neural routes. Supervised controls alone receive the source outcomes. They provide context with different costs. The two unchanged source controls are horizontal references and spend no target reviews.

If a paid subset has fewer than three observed events or lacks a comparable pair, retain a tied ranking (C = 0.5) for every target-only fit, including frozen encoders. The supervised model keeps its source weights. Report how many draws support fitting and show a conditional diagnostic on those draws. This cutoff is a computational support rule. Three events can still yield an unstable fit. Do not retry cohorts with different seeds or remove weaker draws. Numerical failures stop the experiment.

## Evaluation

Save all models before generating the test set for a draw. Count a test pair if its earlier observed time is an event. Higher scores should belong to the earlier event. Give half credit to score ties and exclude equal follow-up times. For each contrast average one paired difference per independent draw. Use sample SD divided by 10 for the Monte Carlo SE and a two-sided Student interval with 99 degrees of freedom for the generator mean. Report variability and support counts. Avoid split-level or cross-scenario pooling. Secondary intervals are descriptive, with no multiplicity adjustment. Inspect null performance for systematic gains above chance. Compare fresh summaries against the saved example, reload checkpoints for scoring, and independently verify the arithmetic.

These features have no gene mapping. The representation dimension matches the known eight-factor simulation. Easy reconstruction can coexist with weak survival ranking. No result here demonstrates clinical generalization, fewer assays, a safe clinical label budget or prediction of the fate of individual cells.

### Numerical amendment before the first completed run

The initial run stopped on replicate 3 when L-BFGS-B reported an abnormal line search for an eight-feature fit after nine iterations. The largest absolute gradient component was 1.18 × 10⁻⁸. No test comparisons were inspected. Apply the same retry to every linear fit if the optimizer reports failure or misses the gradient check. Restart BFGS from zero on the identical loss and data with a gradient tolerance of 10⁻⁷. Log retries and still stop on unresolved failures. Restart every experiment from its original seed. No cohorts, comparisons, masks, budgets or penalties changed.
