# Step 11 · How a review can inform an uncertain ranking

[Design and criteria](active_protocol.md) · [Prior work](active_prior_art.md) · [Code](../src/oncopredict/active_policy.py) · [Results](../reports/ACTIVE.md)

## One decision at a time

Suppose we have already reviewed 13 of the 62 follow-up records. We can see everyone's eight baseline features. Only those 13 records supply durations and event flags. We want to learn which profiles have a higher underlying event rate, including pairs of profiles unlike those we have already seen. The next record can clarify a direction of the risk model that affects the ranking of many other people.

1. Estimate the event and censoring rates from previously reviewed records.
2. For every pair in the training pool, estimate uncertainty about which rate is higher and how well both endpoints are represented by the reviewed profiles.
3. For each unopened record, estimate how much observing its follow-up would reduce uncertainty in those directions.
4. Open the highest-scoring record. Update both models and the coverage weights. Stop at the requested budget.

At the two checkpoints a separate ridge Cox model learns the final ranking from the paid subset. All selection methods use the same estimator, input representation, initial records and test set within each matched comparison.

## 1. What a new review might tell us

Use the [Step 8 working model](ordering_derivation.md) with eight frozen features $z_i$ and design vector $x_i=(1,z_i^\top)^\top$. The event score $\hat b$ and censoring score $\hat c$ are regularized exponential regressions fit on the paid set $L$. Scale durations by their current paid mean. Add one intercept pseudo-exposure, half a pseudo-event and slope precision two. These choices keep the auxiliary estimation finite even with only censored records. They can influence early choices.

Let $\lambda_i=\exp(x_i^\top\hat b)$, $\mu_i=\exp(x_i^\top\hat c)$ and $V$ be the inverse penalized event Hessian. Under the conditional independent exponential assumptions,

$$
q_i=\frac{\lambda_i}{\lambda_i+\mu_i},
\qquad q_{ab}=\frac{\lambda_a+\lambda_b}{\lambda_a+\lambda_b+\mu_a+\mu_b}.
$$

The first quantity multiplies the expected event-model curvature from a new duration and status. A censored record supplies exposure too. The second describes the probability that the first of four hypothetical clocks is an event, making a pair comparable. For an already reviewed person, the clock model still describes a hypothetical new observation. It does not condition on the realized ordering.

## 2. Where the reviewed set has gaps

Let $K$ be Gaussian similarity, using the median positive pair distance in the training pool as bandwidth. Define the remaining gap at $a$ and the pair weight by

$$
r_a=1-\max_{\ell\in L} K(z_a,z_\ell),
\qquad u_{ab}=\frac{r_a+r_b}{2}.
$$

Both quantities lie in $[0,1]$. A reviewed point or an exact feature duplicate has zero remaining gap. If both endpoints are represented exactly, the pair contributes no more weight. A pair with similarities 0.95 and 0.35 has weight 0.35. A pair with similarities 0.95 and 0.95 has weight 0.05. With equal information and observability the first contributes seven times as much.

This is the main change from Step 8, which multiplied a candidate's information gain by its own marginal coverage gain before taking a square root. Here the weight belongs to the **pair whose ordering we want to learn**. The candidate may be a third profile.

## 3. Local information score

For a pair let $d=x_a-x_b$, $v=d^\top Vd$, $k=d^\top\hat b/\sqrt v$. As in the [first-order derivation](ordering_derivation.md#deriving-the-first-order-information-weight), the derivative of sign information in bits with respect to fractional variance reduction at zero is

$$
g(k)=\frac{\phi(k)^2}{2\ln(2)\Phi(k)\Phi(-k)}.
$$

Here $\phi$ and $\Phi$ are the standard normal density and distribution function. This derivative is largest near an uncertain ordering. Let $m=n(n-1)/2$ be the number of unordered pairs. Define

$$
W_L=\frac1m\sum_{a<b,\;v>0}u_{ab}\,q_{ab}\frac{g(k)}{v}dd^\top .
$$

Exact duplicates contribute zero, with the denominator unchanged. On one hypothetical purchase of $i$, the Gaussian curvature approximation gives $V_i=(V^{-1}+q_i x_i x_i^\top)^{-1}$. Substituting the rank-one inverse formula yields

$$
S_i=\operatorname{tr}\{W_L(V-V_i)\}
=\frac{q_i(Vx_i)^\top W_L(Vx_i)}{1+q_i x_i^\top Vx_i}.
$$

Choose the largest normalized $S_i$. When all scores are at most $10^{-12}$, use marginal kernel coverage. Break ties within $10^{-12}$ by the original shared permutation. All required information is known before opening the record.

Every summand in $W_L$ is positive semidefinite. With fixed inputs, $S_i$ is between zero and $\operatorname{tr}(W_L V)$. The trace identity is exact for this frozen criterion. Its link to information is local and approximate. The correlated signs of different pairs cannot be added to obtain joint information. A reduction in the expected variance of a log-rate contrast also need not change the predicted ordering, much less the concordance of the separate Cox model.

There are 1,891 unordered pairs in the pool. Computing the matrix once per decision avoids a separate pass through all pairs for every candidate. For $p=9$ coefficients, forming the matrix costs $O(n^2p^2)$ and all candidate scores then cost $O(np^2+p^3)$ in addition to the auxiliary fits and kernel calculations. The implementation materializes pair differences and is intended for small pools.

## 4. What could disprove the motivation?

- **Pair weighting.** With constant positive residual weights the choice is the same as sign-only selection apart from numerical ties and fallback. If all feature differences point in one direction, a positive reweighting changes only a common scale. A comparison with sign only tests whether the new weighting actually adds value.
- **Outcome feedback.** The geometry-only control sets both clocks to the same constant and all margins to zero. The prior plus the paid feature cross-product still changes with every choice. If it works similarly, geometry may explain most of the improvement over random review.
- **Exposure to bias.** Outliers or measurement artifacts can receive high residual weights. Poorly modelled censoring can also concentrate queries where follow-up is most complete. A high event count among selected records is an outcome of selection, and cannot establish predictive utility.
- **Changes between steps.** Refitting clocks changes the matrix after each purchase. Diminishing returns for a fixed coverage function do not supply a performance guarantee for this procedure. Neither the mathematics nor the literature review establishes priority for the resulting rule.
