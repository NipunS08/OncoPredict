# Step 14 · Learning how much to trust an individual forecast

[Step 13](../reports/ABLATION.md) motivates a narrow question. Can the selector learn when individual forecasts improve on the shared event fraction soon enough to make better use of its remaining reviews?

## What is already established?

[Bates and Granger (1969)](https://doi.org/10.1057/jors.1969.103) used past forecast errors to weight two forecasts. [McMahan (2011)](https://proceedings.mlr.press/v15/mcmahan11b.html) studies follow-the-regularized-leader, which chooses a decision by minimizing cumulative past loss plus a penalty. [Hüttel et al. (2026)](https://doi.org/10.1007/978-3-032-05981-9_3) incorporate censoring into active selection using information about model parameters in their [ECML PKDD 2025 proceedings paper](https://orbit.dtu.dk/en/publications/bayesian-active-learning-for-censored-regression/). Here the blend changes the candidate probability in the [existing selection score](active_method.md). The research opportunity is testing how this choice affects ranking under different follow-up processes. These precedents preclude claiming the general techniques as original. This focused search cannot establish priority for the exact policy.

## A one-coefficient regression

The 13 common paid records initialize both forecasts. Start the blend at $\alpha=0$. At each subsequent decision, let $p_t$ denote the smoothed event fraction among prior paid records and $r_t$ the individual forecast for the record chosen. Save both **before revealing** its follow-up. Write $d_t=r_t-p_t$. The forecast for this record is $q_t=p_t+\alpha_t d_t$.

After observing its event flag $y_t$, update the weight for the next decision using only the saved forecasts and flags from these sequential purchases. This is constrained online ridge regression with binary Brier loss.

$$
\alpha_{t+1}
=\arg\min_{0\le a\le1}\left[a^2+\sum_{s=1}^t(y_s-p_s-a d_s)^2\right]
=\operatorname{clip}_{[0,1]}\left(\frac{\sum_{s=1}^t d_s(y_s-p_s)}{1+\sum_{s=1}^t d_s^2}\right).
$$

Differentiating the quadratic gives the fraction above. Clipping keeps the forecast between the two alternatives. The penalty favors pooling. If the forecasts differ by 0.1 on each of 20 purchases, the squared differences sum to $20(0.1)^2=0.2$. Before clipping, the penalty multiplies the fitted coefficient by $0.2/(1+0.2)=1/6$. The penalty strength is a design choice.

## What can these forecasts establish?

The flag records whether an event occurred before censoring. A zero means follow-up ended before the event. This probability depends on both clocks and has no direct interpretation as clinical risk by a fixed date. [Brier loss](https://doi.org/10.1198/016214506000001437) rewards accurate probabilities for that flag. It gives no guarantee about final event-time rankings.

The recorded errors describe the **actual paid path**. Active selection can distort the distribution of reviewed profiles ([Farquhar et al., 2021](https://openreview.net/pdf?id=JiYq3eqTKY)). Fitting another weight on that log holds the purchases and forecasts fixed. Running that weight from the start could change both, a distinction related to [policy regret](https://icml.cc/2012/papers/749.pdf). Replay each alternative from the same initial reviews, giving it only its own purchased observations. Compare final rankings against complete simulated event times on independent test profiles.
