# Step 7 · How many new observations would give precise rankings?

**14 December 2026 · Exploratory simulation design recorded locally before the sizing runs**

This is a numerical planning experiment with generated data. It addresses the precision of a comparison on independent test observations **after fitting**. The [original study](../reports/BUDGET.md) involved repeated development splits. This experiment uses a different evaluation design with exactly the same fitted predictors for every person in a given test cohort. No real training or test records, source coefficients or biological files may enter. Keep [external scoring disabled](../reports/VALIDATION_READINESS.md). No contacts or uploads.

## What would count as precise?

Let $C_F$ be the population concordance of the fixed full-review model and $\Delta=C_P-C_F$ the change from using 60% review with coverage. $C_P$ is the average of five separate ranking measures for fixed review starts. The outcome is the relative ordering of observable pairs under each specified follow-up process. A prediction tie receives half credit. The shorter follow-up must be an event, with equal times excluded.

A simulated evaluation meets both planning goals when

$$|\widehat C_F-C_F|\le 0.050 \quad\mathrm{and}\quad |\widehat\Delta-\Delta|\le 0.020.$$

The illustrative comparison tolerance corresponds to two correct orderings per 100 comparable pairs. It matches the **scale** discussed in [Step 4](budget_protocol.md). Here it bounds estimation error, independent of the size or sign of the underlying model difference. A looser five-per-100 goal gives context for the full model, since an accurate difference alone can mask two poorly performing models. Also repeat with tighter 0.010 and looser 0.030 difference tolerances. None of these choices has clinical endorsement.

Take the first tested size where at least 95% of generated evaluations meet both goals and that fraction remains at least 95% at every larger tested size. Report when none qualifies. The 95% target describes a repeated-sampling frequency in these simulations. It has no special inferential status. This is not a confidence interval calculation, hypothesis test, power calculation or recruitment prescription. Separate from precision, count the training pools with a generator-level full $C_F\le0.55$ or $\Delta<-0.020$ to avoid interpreting accurate estimation as strong performance.

## Data-generating process

1. With master seed 708619, generate 48 independent training pools of 62 simulated subjects using the [heavy-censoring generator](../src/oncopredict/simulation.py). Train the [existing selection and Cox procedures](../src/oncopredict/frozen_review.py) on each pool, recording the five starts, frozen coefficients and training-only scaling before generating any test observations. Coverage uses 38 reviewed patients, including the 13-person random prefix. Keep tied predictions on failed fits and record their counts.
2. Use two correlated Gaussian predictors and the same exponential event clock as the [synthetic rehearsal](rehearsal_protocol.md). Hold the event process constant across test settings. For matched follow-up use the existing heavy independent censoring rate, targeting 30% observed events. For shorter follow-up calibrate a higher independent censoring rate targeting 15% observed events. Use the 85th percentile of the unit censor-clock to event-clock ratio on a separate 100,000-person simulation. These are illustrations of different observation processes. Neither reproduces the sampling design of GSE26549.
3. For each frozen training pool and each setting compute population strict concordance with the [numerical integration](rehearsal_math.md) specific to the Gaussian and exponential mechanism. Require agreement to $10^{-9}$ between 32 and 64 Hermite nodes. Compute the difference **after** averaging over the five coverage scores. Subtract the corresponding full value under the same censoring rate.
4. For each training pool generate 32 new independent test cohorts of 3,840 people. Use prefixes of 60, 120, 240, 480, 960, 1,920 and 3,840 for the size comparison. Share test individuals and latent clocks between settings, changing only the independent censoring rate. Share each test cohort between starts and both methods. Preserve these pairings. Neither sizes nor settings are independent replications. A cohort without comparable pairs counts as a precision failure.
5. Derive random streams with NumPy `default_rng` from `[708619, 0]` for censor calibration, `[708619, 1, pool]` for training and `[708619, 2, pool, replicate]` for testing. Pass `708619 + pool` to the frozen-model routine. Indices are zero-based. No resampling until success.

## Reporting and checks

- Report mean test event counts, central 90% ranges and the 95th percentiles of absolute errors. Compute the empirical joint success fraction over all attempts, including unscorable cohorts. Estimate its Monte Carlo standard error as the sample SD of the 48 training-pool fractions divided by $\sqrt{48}$. Also give the central range of those fractions. They include test simulation noise. A zero empirical standard error at a boundary cannot establish certainty.
- Report how the selected size changes if one training pool at a time is omitted. This sensitivity check is descriptive. Retain weak models and all tested sizes. Report Monte Carlo error and the coarseness of the grid alongside any passing size.
- During verification, regenerate frozen training models and population references, check the complete ledger and summary, and compare selected replays to a direct pair enumeration. Keep code and design digests with the local results.
- No event-count rule transfers directly to humans. An actual study needs an agreed endpoint and margin, a credible independent event and censoring process, assay and sampling compatibility, an external estimate of precision requirements and independent statistical review. Even a large test set cannot repair selection bias or account for how a new development sample might change the fitted model.
