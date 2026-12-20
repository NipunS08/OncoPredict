# Step 7 · How to interpret the statistical checks

**14 December 2026 · Focused methods review for OncoPredict**

Two studies can give different answers even when both are correct. A team deciding **which training records to buy** needs to understand what happens when training and selection are repeated. A team evaluating **already fitted models** needs to understand what happens when new people are scored. A larger test cohort addresses only the second source of uncertainty.

| Question | Quantity to estimate | Independent unit for simulation uncertainty |
|---|---|---|
| Would intervals from the development procedure include the target often enough? | Fraction of independently generated development cohorts whose intervals contain the specified contrast for that design | One development cohort, including all its splits, starts and inner resamples |
| How precisely could an external cohort compare fixed predictors? | Errors in the full model's concordance and in partial minus full concordance, relative to the population values for those frozen models | One test cohort conditional on its models. When summarizing across training draws, group repeated tests of each fitted bundle together. |

## What counts as the target?

[Bates, Hastie and Tibshirani (2024)](https://doi.org/10.1080/01621459.2023.2197686) formalize the distinction between performance averaged over training datasets and performance of a particular fitted model. Their ordinary least squares result motivates separating these questions here. Our paired Cox procedure needs its own empirical check.

The [original protocol](protocol.md) compares the coverage selection policy with random review across three budgets. The [later study](budget_protocol.md) compares coverage at 60% with full review. Keep those contrasts separate. Here **interval coverage** means the frequency with which intervals include a target. It is unrelated to **coverage selection**, the algorithm that chooses representative profiles.

For a finite development study, one possible target is $\theta_n=E\{\widehat\Delta(D_n)\}$, the mean contrast obtained by repeating the entire specified evaluation on new samples of size $n$. Match the reference simulation to the observation process, training sizes, fold rules, scoring, support criteria and handling of failed fits. If unscorable studies are excluded, identify the resulting conditional target and report the exclusion rate. A known coefficient in a hazard model does not give the expected difference in ranking performance after training. An independent, large simulation can approximate this target. Its Monte Carlo uncertainty matters when an interval endpoint is close to the estimated reference.

For a fixed pair of predictors, the target instead concerns the distribution of comparable pairs in the test population. The [population calculation](rehearsal_math.md) gives one such reference for the specified Gaussian and exponential mechanism. It does not integrate over retraining. For five fixed review starts, average the five concordances. Averaging scores before ranking would evaluate a different predictor.

## Why many resamples can still leave substantial uncertainty

[Bengio and Grandvalet (2004)](https://jmlr.org/papers/v5/grandvalet04a.html) showed that there is no universally unbiased estimator of the variance of K-fold cross-validation. Training sets overlap, and one person's observations can influence several fitted models. [Sun and Tibshirani (2023)](https://doi.org/10.1002/sim.9873) studied this problem for Cox prediction error and examined nested cross-validation for concordance. Their analysis motivates caution about treating folds as independent. It does not establish the performance of OncoPredict's paired bootstrap with record selection.

In the [source benchmark](../reports/RESULTS.md), the 150 training trajectories per policy came from 62 participants. The same participant can also contribute to many comparable pairs. Using the number of folds, seeds or pairs as an independent sample size would miss this dependence.

**An arithmetic check on the resampling scheme.** A particular person is absent from $n$ uniform draws with replacement with probability $(1-1/n)^n$. Summing the inclusion indicators gives

$$
E[N_{\mathrm{distinct}}]=n\{1-(1-1/n)^n\},\qquad
E[D_{\mathrm{distinct}}]=D\{1-(1-1/n)^n\},
$$

where $D$ people in the original cohort had events. For $n=62$ and $D=21$, these expectations are **39.38 people and 13.34 event participants** before any support exclusions. The [1,000 paired draws](../reports/BUDGET.md) averaged 39.46 and 13.43. That agreement checks the sampling counts. It gives no assurance that the intervals have the intended coverage. Multiplicity weights cannot restore the selection opportunities lost when profiles disappear. Monitor the distinct pool size, paid event count, constant predictions and policy fallbacks alongside interval width.

## How much simulation error remains?

Following [Morris, White and Crowther (2019)](https://doi.org/10.1002/sim.8086), state the aim, generator, target, method and performance measures together. Distinguish the number of **outer** experiments $R$ from the number of **inner** bootstrap draws $B$. More outer experiments improve precision about the operating behaviour of the procedure. More inner draws reduce numerical variation in a given interval's endpoints. With 99 inner draws, roughly 2.5 draws occupy each nominal 2.5% tail. With 1,000 draws, that figure is 25. Quote the actual design tested.

For independent experiments and a fixed common target, the estimated Monte Carlo standard error of the inclusion fraction $\hat p$ is $\sqrt{\hat p(1-\hat p)/R}$. For a mean difference it is the sample standard deviation of the independent differences divided by $\sqrt R$. If a common reference was estimated by simulation, these errors are conditional on it. Check how results change over plausible reference values. Avoid treating the reference simulation as exact.

| Independent experiments | Approximate Monte Carlo SE if inclusion is 95% |
|---:|---:|
| 50 | 3.08 percentage points |
| 100 | 2.18 percentage points |
| 200 | 1.54 percentage points |
| 500 | 0.97 percentage points |
| 1,000 | 0.69 percentage points |

These are planning examples. At the boundary, the plug-in SE can be zero. In the [earlier null experiment](../reports/interval_check.md), 60/60 intervals contained zero. The two-sided 95% [Clopper–Pearson binomial interval](https://doi.org/10.1093/biomet/26.4.404) for the inclusion probability still ran from 94.04% to 100%. Always inspect interval widths and misses on each side. Excessively wide intervals can attain high inclusion while offering little decision value.

## Why pairing and censoring both matter

Let $\hat C_P$ and $\hat C_F$ denote the partial and full concordances on the same test people. Then

$$
\operatorname{Var}(\hat C_P-\hat C_F)
=\operatorname{Var}(\hat C_P)+\operatorname{Var}(\hat C_F)
-2\operatorname{Cov}(\hat C_P,\hat C_F).
$$

[Kang et al. (2015)](https://doi.org/10.1002/sim.6370) derive covariance estimates for correlated concordances of fixed scores under right censoring. Preserve the same test participants and multiplicities across models. Independent resampling of the two scores breaks their covariance. If two predictors order every pair identically, their difference can have zero empirical spread even when each individual concordance is imprecise.

[Han, Zhang and Shao (2017)](https://doi.org/10.1002/sim.7414) gave counterexamples in which two predictors have equal underlying concordance probabilities but their observable-pair estimates converge to different values under censoring. Pairing alone cannot fix this. OncoPredict counts only comparisons where the shorter observation ends in an event and the other time is strictly longer. Interpret this ranking under the stated observation process. For a future time-limited concordance target, [Uno et al. (2011)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3079915/) offer a censoring-weighted approach. Specify the horizon, support and censoring assumptions first. Informative loss to follow-up and sampling by eventual outcome require separate scrutiny.

## Reading a sample-size result

[Riley et al. (2022)](https://doi.org/10.1002/sim.9275) propose simulating validation cohorts under assumed predictor, event and censoring distributions to target precision in survival-model assessment. Their main example concerns calibration slope and they also examine discrimination. The [OncoPredict sizing design](validation_size_protocol.md) adapts the planning principle to **joint accuracy of two estimates**, full-review concordance and its paired change. It uses neither a universal event threshold nor a published formula for this particular contrast.

- The sizing tolerance of 0.020 concerns **error in estimating a difference**. Step 4 considered **how large a true loss might be acceptable**. A precisely measured loss of 0.050 could pass the estimation check and still be concerning.
- The design uses 48 training pools with 32 test cohorts per pool. For a summary over retraining, estimate Monte Carlo variation across the 48 pool-specific fractions. Shared prefixes and clocks also link the results across sizes and settings.
- The first tested size satisfying a criterion is a point on a coarse grid. Report the neighbouring sizes, event-count distribution, Monte Carlo uncertainty and any settings that never meet the criterion. Changing follow-up can change the reference concordance as well as precision.
- Before using an estimate to plan recruitment, justify the target, margin, sampling scheme, event incidence and follow-up in the intended population. A claim of adequate power for a prespecified superiority or noninferiority test would require the test rule, error rates, effects and failure behaviour to be evaluated separately. The [independent survival evaluation](../reports/VALIDATION_READINESS.md) remains open.
