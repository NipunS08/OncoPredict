# Step 8 · Choosing records to reduce uncertainty in pairwise rankings

**Candidate rule · Local methodological experiment · 14 December 2026**

[Protocol](ordering_protocol.md) · [Prior art](ordering_prior_art.md) · [Selection code](../src/oncopredict/ordering_policy.py) · [Experiments](../reports/ORDERING.md)

## The question

Two people have similar predicted event rates. Are we unsure of the ordering because we have too few observations to estimate the direction of risk, or because even a known rate leaves the actual event time random?

We target uncertainty about the **sign of a difference in log event rates**. That sign gives the ordering of two underlying rates under a working model. An actual earlier event can occur in either person. For each candidate record we ask how much it could clarify these signs across the training pool, including pairs that do not involve that candidate. We favour a candidate that also represents molecular profiles poorly covered so far.

The scientific hypothesis is that estimating which *directions* of a ranking remain uncertain helps at small label budgets. The [earlier order committee](model_card.md) examined a candidate's order relative to previously observed event times. The new rule can evaluate all pairs before observing three or six events. With little data it relies heavily on its regularization assumptions.

## 1. Separate the review rule from the predictor

Let $z_i$ denote the two expression scores, standardized on the entire unlabelled training pool, and let $x_i=(1,z_i^\top)^\top$. In simulations the two correlated features stand in for the molecular scores. The predictor remains the original ridge Cox model for every method. Only the review rule fits two auxiliary exponential models. One estimates the event rate $\lambda_i$ and the other the censoring rate $\mu_i$.

The set $L$ contains only paid records. A payment reveals duration $Y_i$ and an event flag $\delta_i$, even when observation ended before any event. Scale observed time by the current paid mean, $t_i=Y_i/\bar Y_L$. For the event model minimize

$$
\mathcal L(b)=\sum_{i\in L}\{t_i\exp(x_i^\top b)-\delta_i x_i^\top b\}
+\exp(b_0)-\tfrac12 b_0+\|b_{1:2}\|_2^2.
$$

For the censor model replace $\delta_i$ with $1-\delta_i$. This is a regularized likelihood with one pseudo-exposure and half a pseudo-event on the intercept and slope precision two. The intercept curvature stays positive when the paid sample has no events. If all covariates vanish, the event-rate estimate is $(D+0.5)/(|L|+1)$ for $D$ recorded events. The censor-rate estimate is its complement. The time rescaling changes neither estimate under a common change of time units. The current mean and the auxiliary fit are recomputed after each review.

The event fit $\hat b$ has positive definite Hessian

$$
H=\sum_{i\in L}t_i\hat\lambda_i x_i x_i^\top+
\operatorname{diag}(\exp(\hat b_0),2,2),\qquad V=H^{-1}.
$$

$V$ is a local covariance approximation. The time scale and fitted censor rates are treated as fixed during a candidate comparison. This approximation ignores uncertainty in censoring, selection, model misspecification and changes in time scaling at the next fit.

## 2. Account for a record ending in censoring

For independent exponential event and censor clocks conditional on the features,

$$
q_i=P(\delta_i=1\mid x_i)=\frac{\lambda_i}{\lambda_i+\mu_i},
\qquad
q_{ab}=\frac{\lambda_a+\lambda_b}{\lambda_a+\lambda_b+\mu_a+\mu_b}.
$$

The second probability is the chance that the first of four independent clocks is an event. In the continuous working model this makes the pair comparable. Neither formula requires access to an unpaid label. Real censoring, selection by outcome, tied follow-up, and the synthetic crossing-hazard setting can invalidate the approximation. The clocks are estimated from adaptively reviewed records, which may not represent the whole training pool.

A single additional observed record contributes $t_i\lambda_i x_i x_i^\top$ to the event-model Hessian. Its expected value under the working model is $q_i x_i x_i^\top$, since $E[t_i\mid x_i]=1/(\lambda_i+\mu_i)$ in these units. Even a censored record contributes exposure. The factor $q_i$ is an expected curvature coefficient, not a probability that the record is useful. This full-likelihood argument has a [precedent in survival design](ordering_prior_art.md). It does not compute the exact incremental partial likelihood of the final Cox fit.

## 3. From uncertainty about a sign to an acquisition score

Consider the auxiliary Gaussian approximation $B\sim N(\hat b,V)$. For a pool pair $(a,b)$ let $d=x_a-x_b$, $v=d^\top Vd$, $k=d^\top\hat b/\sqrt v$ and $p=\Phi(k)$. Then $p$ is the local probability of a positive log-rate difference. Its entropy is $h_2(p)$ bits. A pair with identical profiles supplies no directional information and contributes zero.

A Gaussian observation of $x_i^\top B$ with noise precision $q_i$ would give

$$
V_i=(H+q_i x_i x_i^\top)^{-1}
=V-\frac{q_i Vx_i x_i^\top V}{1+q_i x_i^\top Vx_i}.
$$

The fractional reduction in variance of $d^\top B$ is therefore

$$
r_i(d)=\frac{q_i(d^\top Vx_i)^2}{v(1+q_i x_i^\top Vx_i)}.
$$

Cauchy–Schwarz gives $0\le r_i(d)<1$. A candidate can have high marginal variance yet offer no reduction along an orthogonal direction. A working exponential observation has been replaced by a Gaussian one matching expected curvature. This replacement is an approximation.

### Deriving the first-order information weight

Under this Gaussian observation the new conditional variance is $v(1-r)$. Before seeing the observation the updated mean is Gaussian with variance $vr$. Thus the *exact* expected decrease of sign entropy **under this Gaussian model** is

$$
I(k,r)=h_2(\Phi(k))-
E_{Z\sim N(0,1)}h_2\left(\Phi\left(\frac{k+\sqrt r Z}{\sqrt{1-r}}\right)\right).
$$

Let the random probability inside the last entropy be $P'$. By total expectation $E[P']=p$, and expanding at $r=0$ gives $P'-p=\phi(k)\sqrt r Z+O(r)$ for fixed $k$. Since $h_2''(p)=-1/(\ln(2)p(1-p))$, a Taylor expansion gives

$$
I(k,r)=g(k)r+o(r),\qquad
g(k)=\frac{\phi(k)^2}{2\ln(2)\Phi(k)\Phi(-k)}.
$$

This coefficient is largest near ambiguous signs and small at confident extremes. The code evaluates the ratio with log normal tails, truncating standardized margins beyond 38 standard deviations where this contribution is negligible. A first-order expansion need not preserve the ordering of two large candidate updates. For $k=0$, $g(0)=1/(\pi\ln 2)\approx0.4592$. A ten-percent reduction in pair variance gives a first-order estimate of about 0.0459 bits before weighting for comparability. See the [quadrature check](../reports/ORDERING.md) for finite-update errors.

## 4. Evaluate all candidates using one small matrix

Average the comparable-pair-weighted first-order terms over the entire $n$-profile pool. Keep the denominator $m=n(n-1)/2$ even when some profiles are identical. Freeze the pair weights during the current decision.

$$
W=\frac1m\sum_{a<b:v>0} q_{ab}\frac{g(k)}{v}dd^\top,\qquad
R_i=\operatorname{tr}\{W(V-V_i)\}
=\frac{q_i(Vx_i)^\top W(Vx_i)}{1+q_i x_i^\top Vx_i}.
$$

The equality follows by substituting the rank-one inverse update and applying cyclic trace invariance. For fixed $W$, $0\le R_i\le\operatorname{tr}(WV)$ because $W$ and $V-V_i$ are positive semidefinite and $V_i$ is positive definite. This identity is exact for the frozen trace criterion. It does not establish the magnitude of any expected concordance gain. The signs of different pairs share people and coefficients. The weighted average is a design utility, not joint mutual information over all signs.

A naive pass over every candidate and pair would evaluate roughly $n^3$ terms. Aggregating pairs once costs $O(n^2 p^2)$ for $p=3$ coefficients. The candidate contractions cost $O(np^2)$ after an $O(p^3)$ factorization. Computing molecular coverage still costs $O(n^2)$ per decision. The code materializes the pair arrays and kernel, which limits very large pools.

## 5. Choose one record, then update

Let $K$ be the original Gaussian kernel on $z$, with bandwidth equal to the median positive inter-profile distance. Let $F(L)$ be mean similarity to the closest reviewed profile. Define $A_i=F(L\cup\{i\})-F(L)$. Each review costs one unit. For an unpaid person compute

$$
S_i=\sqrt{\frac{A_i}{\max_j A_j}\frac{R_i}{\max_j R_j}}.
$$

The geometric mean favours candidates strong on both dimensions. Normalizing by the current maxima gives a common tie scale. With unequal costs the rule would need a separate derivation and evaluation. If all $R$ are at most $10^{-12}$, use coverage. If only the coverage gains vanish, use the information term. Choose the first candidate in the seeded permutation within $10^{-12}$ of the best decision score. Buy exactly one record, update both auxiliary models, repeat. No future durations or held-out features enter this rule. With all profiles identical, it follows the permutation.

### Which ingredients could be unnecessary?

| Control | Change from the proposed rule |
|---|---|
| Sign only | Drop molecular coverage and rank by $R_i$. |
| Constant observability | Use the smoothed paid event fraction for all $q_i$ and set all $q_{ab}=1$. Keep paid survival times in the event fit. |
| Constant uncertainty | Replace $g(k)$ with $g(0)$ while keeping $1/v$ and both observability factors. |
| Uniform pairs | Use unweighted $dd^\top$ without sign or pair-observability factors. Keep candidate-specific $q_i$. With centered profiles this pair sum is proportional to the usual pool scatter matrix. |
| Entropy mixture | Use $q_{ab}h_2(\Phi(k))dd^\top$ as the target contributions. This omits the first-order variance normalization. |
| Log determinant | Maximize $\log(1+q_i x_i^\top V x_i)$, alone and in a geometric mixture with coverage. This values all parameter directions, including the intercept. |
| Earlier controls | Random review, molecular coverage, farthest-first and the original two-at-a-time order committee. |

## 6. Ways this can fail

- A very precise coefficient can still order poorly when the hazards cross. The sign of a fitted log rate is different from the sign of an observed time difference.
- With one effective direction, reducing slope variance can leave every ranking unchanged. An intercept alone cannot change a within-pool order.
- Prior assumptions dominate early. If reviewed people have systematically better follow-up, observability estimates can reinforce that imbalance. Check pre-reveal probabilities against the next observed flags, and report which records are selected.
- Greedy coverage has diminishing returns under a fixed kernel. Refitting the two clocks, changing the sign weights and mixing gains destroys the conditions for applying that guarantee to the full policy.
- The small-sample experiments compare prediction after buying outcomes. They cannot demonstrate that fewer assays, biopsies or surveillance visits would suffice.

See the [original model card](model_card.md), [protocol](ordering_protocol.md) and [source comparisons](ordering_prior_art.md) before attributing novelty or clinical relevance.
