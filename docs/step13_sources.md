# Step 13 · How to interpret the policy comparisons

## Which parts of the policy account for a change?

For one synthetic draw and condition, let $C(S)$ be test concordance against complete simulated event times when the switches in $S$ use learned values. The four switches control candidate event probability, precision, margin and pair observability. Disabled switches retain their [Step 11](step11_method.md) static values. Replay all $2^4=16$ policies from the same initial reviews. Changing one decision can change every later purchase.

Following [Shapley (1953)](https://doi.org/10.1515/9781400881970-018), consider all $4!=24$ orders for turning on the switches. For each order, record the change when switch $j$ joins the set $S$ already on.

$$
\phi_j=\frac{1}{24}\sum_{\text{orders}}\big[C(S\cup\{j\})-C(S)\big].
$$

The intermediate scores cancel along each path. The four contributions therefore sum exactly to $C(\mathrm{all})-C(\varnothing)$. Enumeration removes uncertainty about the order average. The mean across simulated studies still has Monte Carlo error.

Removing one switch from the full policy asks what would be lost with everything else on. Suppose two switches produce a gain of 0.004 only together. Removing either loses 0.004. Shapley assigns 0.002 to each because each completes the pair in half the orders. The same symmetry divides each interaction equally among its participants. The allocation depends on how we define the switches and defaults ([Sundararajan and Najmi, 2020](https://proceedings.mlr.press/v119/sundararajan20b.html)). It identifies neither feature importance nor biological causes.

## Are the working probabilities useful?

The binary [Brier score](https://journals.ametsoc.org/view/journals/mwre/78/1/1520-0493_1950_078_0001_vofeit_2_0_co_2.xml) averages $(p-y)^2$ for a probability forecast $p$ and a zero-or-one outcome $y$. Lower is better. The true conditional probability minimizes expected loss ([Gneiting and Raftery, 2007](https://doi.org/10.1198/016214506000001437)).

- **Candidate.** Score $q_i$ against the held-out flag for an event observed before follow-up ends. A zero means censoring occurred first. This target depends on both clocks.
- **Ordering.** On 1,000 disjoint held-out pairs, score $\Phi(k)$ against whether the first profile has the higher simulated log event rate. Even a higher rate allows a later realized event.

For feature difference $d$, keep the fitted contrast $d^\top\hat b$ fixed and divide by $\sqrt{d^\top H^{-1}d}$ to obtain $k$, using learned or static precision $H$. The standard normal distribution function $\Phi$ converts this margin into a working probability. Changing a positive denominator changes confidence while preserving which profile ranks higher. A misspecified model can give misleading uncertainty ([Kleijn and van der Vaart, 2012](https://doi.org/10.1214/12-EJS675)). A better Brier score alone cannot establish calibration, better review choices or higher final concordance.
