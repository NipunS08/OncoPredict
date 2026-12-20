# Step 14 · What the blend learns and what it can guarantee

[Protocol](forecast_protocol.md) · [Forecast combination and prior work](forecast_sources.md) · [Implementation](../src/oncopredict/forecast_policy.py) · [Experiment](../reports/FORECAST.md)

## One decision by hand

The first 13 records initialize the event and censoring models. The blend begins with zero trust in their *individual candidate probabilities*. Other parts of the [acquisition score](active_method.md) continue to use those models. The pooled comparator is therefore different from feature-only selection.

For an illustrative calculation, suppose three events have been observed in 13 records. The common forecast is $p=(3+0.5)/14=0.25$. The chosen candidate's individual forecast is $r=0.65$, so $d=r-p=0.40$. The first forecast issued is 0.25. After opening this record, the next decision's mixing weight is

- $0.40(1-0.25)/(1+0.40^2)\approx0.259$ if the event was observed.
- $0$ after clipping $0.40(0-0.25)/(1+0.40^2)$ if it was censored.

Each next candidate is evaluated with its own new $p$ and $r$ from the updated models. If the forecasters agree, this observation adds no information about their relative usefulness. Increasing the review count need not automatically increase the individual weight.

## The optimization problem

Index only the sequential choices after the prefix. Let $r_t$ and $p_t$ be the two forecasts frozen just before observing the selected flag $y_t$. Write $d_t=r_t-p_t$ and $\ell_t(a)=(y_t-p_t-a d_t)^2$. Define

$$
F_t(a)=a^2+\sum_{s=1}^t\ell_s(a), \qquad
H_t=1+\sum_{s=1}^t d_s^2, \qquad
B_t=\sum_{s=1}^t d_s(y_s-p_s).
$$

The coefficient used at decision $t+1$ is the unique minimizer of $F_t$ on $[0,1]$. Since $F_t'(a)=2H_t a-2B_t$ and $H_t\ge1$, it is $\alpha_{t+1}=\operatorname{clip}_{[0,1]}(B_t/H_t)$. Start with $H_0=1$ and $B_0=0$. Two scalar updates suffice after each reveal. The unit ridge penalty is an explicit choice. We did not select it using the simulation scores.

## A bound on the recorded forecasts

This is an algebraic check derived for the implemented update after the pilot. It follows the [regularized online optimization](https://proceedings.mlr.press/v15/mcmahan11b.html) framework. It adds no new performance comparison. On **any one recorded trajectory**, including adaptively selected records, write $e_t=y_t-p_t-\alpha_t d_t$. Then

$$
0\le \sum_{t=1}^T\ell_t(\alpha_t)-\min_{a\in[0,1]}F_T(a)
\le\sum_{t=1}^T\frac{d_t^2 e_t^2}{H_t}
\le\log H_T.
$$

**Derivation.** For any feasible $a=\alpha_t+u$, constrained optimality implies $F_{t-1}'(\alpha_t)u\ge0$. Expanding the two quadratic terms gives

$$
F_t(\alpha_t)-F_t(a)
\le 2u d_t e_t-H_tu^2\le d_t^2e_t^2/H_t.
$$

Set $a=\alpha_{t+1}$. The left-hand side is nonnegative. Summing cancels consecutive minima because $F_t(\alpha_t)=\min F_{t-1}+\ell_t(\alpha_t)$ and $\min F_0=0$. For the last step, $|e_t|\le1$ and $(H_t-H_{t-1})/H_t\le\log(H_t/H_{t-1})$. The verification code checks the inequalities on all 600 pilot paths.

For any fixed blend $a$, total logged loss is therefore at most $\sum_t\ell_t(a)+a^2+\log H_T$. In the worst case, against always pooling on the **same records**, the average excess is bounded by $\log(26)/25\approx0.1303$ over 25 purchases. This loose bound is about forecast error. A different policy can choose a different sequence of records. It gives no guarantee about performance on those records, a fully replayed policy, held-out concordance or a patient.

## Why more accurate probabilities can still hurt ranking

At a single decision hold all fitted quantities fixed. For candidate $i$, put $A_i=x_i^\top VWVx_i\ge0$ and $h_i=x_i^\top Vx_i\ge0$. The selection utility and derivative are

$$
U_i(q)=\frac{qA_i}{1+qh_i},\qquad U_i'(q)=\frac{A_i}{(1+qh_i)^2}.
$$

Holding the other terms fixed, a higher probability can only increase that candidate's utility. When that candidate has a higher chance of revealing an event, the review may yield more observed events. This derivative says nothing about the change in the separate Cox model's held-out ranking. The probability of an observable outcome and the incremental usefulness of that outcome answer different questions. The [simulator diagnostic](../reports/FORECAST.md) tests exactly this distinction.
