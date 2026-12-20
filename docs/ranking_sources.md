# Step 18 · What changes when we train on pairs?

[Study protocol](ranking_protocol.md) · [Results](../reports/RANKING.md) · [Numerical implementation](../src/oncopredict/ranking_rank.py)

## One worked example

Suppose four fictional records have the following outcomes. A high score means an earlier predicted event. A censor time tells us only that no event was observed up to that time.

| Record | Observed time | End of follow-up | Records known to outlast this event |
|---|---:|---|---|
| A | 1 | Event | B, C, D |
| B | 2 | Censored | None established |
| C | 3 | Event | D |
| D | 4 | Censored | None established |

The earlier event in a pair is its **anchor**. A and C supply four comparisons altogether. We cannot order B against C or D, even if the simulator knows what eventually happened to B.

| Pair | Uniform pair weight | Equal weight per anchor |
|---|---:|---:|
| A before B | 1/4 | 1/6 |
| A before C | 1/4 | 1/6 |
| A before D | 1/4 | 1/6 |
| C before D | 1/4 | 1/2 |

Uniform weighting gives A three quarters of the loss. Event balancing reduces A's total to one half. C's one comparison now matters as much as all of A's. Neither method adds observations. The study would return a constant prediction for this four-record illustration because it has only two events. The weights illustrate the loss before applying the study's minimum event rule.

## Relation to existing work

- [Steck and colleagues (2007), *On Ranking in Survival Analysis*](https://proceedings.neurips.cc/paper/2007/hash/33e8075e9970de0cfea955afd4644bb2-Abstract.html) developed the ranking view of censored data and smooth bounds for concordance. Minimizing a pairwise negative log sigmoid uses this existing idea.
- [Kvamme, Borgan and Scheel (2019), *Time-to-Event Prediction with Neural Networks and Cox Regression*](https://www.jmlr.org/papers/v20/18-424.html) discuss risk-set sampling, including a [single sampled control](https://www.jmlr.org/papers/volume20/18-424/18-424.pdf#page=6). With distinct times, choose one later record uniformly for each eligible event. Taking the exact conditional expectation of that single-control loss gives our event-balanced data term. Here we enumerate all controls, average only over anchors with a control and add a specified penalty. There is no theorem here transferring a consistency guarantee to a neural model or the selective follow-up setting.
- [Uno and colleagues (2011)](https://pubmed.ncbi.nlm.nih.gov/21484848/) explain how conventional observed-pair concordance can depend on censoring. Step 18 uses unweighted observable pairs for its secondary evaluation. It does not implement Uno's estimator. The simulation makes complete event times available for the primary evaluation.

The question in this project is empirical. When reviews are scarce, how much does the choice of training loss change rankings if the reviewed records, representations and test profiles are held fixed? These references preclude claiming the basic ranking idea or single-control formulation as a new algorithm. The comparison has a deliberately narrow scope. A systematic search for directly matching designs would be needed before claiming novelty for the study.

## Why the objectives can differ

For an observed event $i$ with later records $J_i$, write $a_{ij}=\exp(s_j-s_i)$. Its negative Cox partial log likelihood contribution is

$$
\log\left(1+\sum_{j\in J_i}a_{ij}\right).
$$

Its event-balanced contribution, before averaging over eligible anchors, is

$$
\frac{1}{|J_i|}\sum_{j\in J_i}\log(1+a_{ij}).
$$

They agree with a single control. With multiple controls, the Cox denominator pools all competitors before taking the log. If an event occurs last it contributes zero to the Cox numerator of the average loss and still counts toward its event denominator. It is ineligible for the balanced loss. The same numerical penalty across losses controls one choice, but gradient scales and effective regularization can still differ.

For a linear risk score and $\delta_{ij}=x_j-x_i$, the gradient of the penalized pair loss is

$$
\nabla L=\sum w_{ij}\sigma(\delta_{ij}^{T}\beta)\delta_{ij}+\lambda\beta .
$$

Each Hessian term is a nonnegative multiple of $\delta_{ij}\delta_{ij}^{T}$, plus $\lambda I$ once for the penalty. This gives a unique optimum at positive ridge strength. Verification uses score derivatives indexed by sorted times to check the saved solutions independently of the Newton update. For the network, each comparison sends equal and opposite derivatives to its two scores. We check these derivatives numerically and compare 48 batched Adam updates with a scalar reference. The nonlinear objective has no general guarantee of a unique optimum.

## Counting evidence

The same 62 profiles recur at multiple budgets. The same draw provides all 12 conditions. Consequently, 400 paired draw means determine Monte Carlo uncertainty. The generator, scenario weights and model choices remain assumptions even with precise Monte Carlo estimates. See the [simulation design note](blend_sources.md) for the rationale.

For the normalized area, let $\Delta_b$ be balanced minus Cox at $b$ reviews. Trapezoids over **actual record counts** give

$$
\Delta_{\mathrm{area}}=
(3\Delta_4+9\Delta_7+18\Delta_{13}+25\Delta_{25}+25\Delta_{38}
+24\Delta_{50}+12\Delta_{62})/116.
$$

The coefficients sum to 116, twice the budget span. Two models can rank differently even when they use identical records, so the shared start and end remain in this calculation. Fallback fits with no usable signal receive half credit. The score measures ordering only. Evaluating a predicted probability at a specified future time would require a separate estimation and calibration protocol.
