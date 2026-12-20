# Step 14 · Can better forecasts improve record selection?

**15 December 2026 · Development protocol fixed locally before scoring**  
[Settings](../configs/forecast.json) · [Step 13](../reports/ABLATION.md) · [Method and prior work](forecast_sources.md)

Step 13 found that weighting each candidate by its own estimated chance of showing an event hurt the ranking of future event times in some simulations. A forecast can be inaccurate, or the selection objective itself can reward the wrong records. This step separates those possibilities as far as the simulation allows. It also develops a conservative way of learning the individual weight from predictions saved before opening each record.

## Sequence and scope

1. **Simulator diagnostic first.** Use 800 new paired draws, seeds 991701–992500. Compare the two simulator-informed candidate probabilities below with ordinary individual, pooled and feature-only selection. Record the contrasts before running the development pilot.
2. **Development pilot.** On 200 different draws, seeds 1001701–1001900, run the frozen blend, individual, pooled and feature-only policies. Report engineering behaviour and descriptive estimates. Use no simulator probabilities in any pilot policy. The formula and unit penalty are fixed before seeing diagnostic results. No penalty search, early stopping or seed replacement.
3. **Reserve validation.** Do not run Step 15 or select a rule using validation outcomes. All Step 14 draws count as development data. Future validation needs disjoint random streams, a separate comparison plan and the wider budgets and stress conditions. No biological data, external records or clinical claims enter this work.

As in [Step 13](ablation_protocol.md), use the nonlinear generator with no additional noise or rare subgroup. The three matched conditions are original, short independent and short selective follow-up. Every draw shares latent profiles, underlying event times, original censoring times and starting order across conditions. Fit PCA on 10,000 independent unlabelled source profiles. The selector sees the same eight standardized principal components for all 62 training records. Start with the same 13 paid random records and choose 25 further records individually. Use the previous deterministic tie convention and coverage fallback. Every censored review costs one. Train the same penalty-one ridge Cox head on the 38 paid records in canonical order. Fewer than three observed events or no usable pair gives a constant ranking. Keep these draws. Log alternate solver retries and halt on an unresolved numerical failure.

Save all choices, parameters and forecast histories before evaluating the independent 2,000-profile test pool. The primary score is concordance with all simulated event times. The earlier event should get higher risk, with half credit for tied scores. Also report observed comparable-pair concordance, event counts, overlap of purchases after the first 13 and support failures. These are synthetic ranking scores. The event flag used for selection means an event was observed before censoring. It is distinct from developing cancer by a clinical deadline.

## How the simulator can supply a probability

The [simulator](../src/oncopredict/adaptivity_data.py) draws eight independent standard normal factors $f$. The first four are $a,b,c,d$. The log event rate is $\eta=0.7a-0.4b+0.8\tanh(c)\tanh(d)$. Given these factors the event clock has rate $\lambda=e^\eta$. The base censor clock has rate $1/0.45$. Short selective censoring multiplies that rate by $1+\exp(1.6a)$. Short independent censoring instead uses a separate standard normal $Z$ in place of $a$.

For independent exponential clocks conditional on their rates, the probability of seeing the event first is

$$
P(T\le D\mid \lambda,\mu)=\int_0^\infty\lambda e^{-(\lambda+\mu)t}\,dt
=\frac{\lambda}{\lambda+\mu}.
$$

For short independent follow-up, average this probability over an independent $Z$ in both diagnostics. Never use a record's realized shortening shock, actual event or censor time, or its event flag to construct a simulator probability.

- **Latent diagnostic.** Use the simulator's first four hidden factors for each training row and the above clock probabilities. It has information beyond the selector's inputs. This is a sensitivity check with privileged knowledge.
- **Feature-conditional diagnostic** (called `oracle` in the files). Use only the selector's eight training coordinates, source PCA transformation and the known generator law. Average the same probabilities over the conditional distribution of the hidden factors. This is the population target for squared error given the continuous measurements. It is a numerical approximation for the rounded measurements actually used.

Let $P$ contain the eight orthonormal PCA directions. Recover $s=P^\top x$ by undoing the known centering and scaling. The unrounded measurement model is $x=Lf+\epsilon$, with $L$ repeating each loading 0.7 eight times in its own block, and $\epsilon\sim N(0,0.51I)$. With $B=P^\top L$ the posterior covariance and mean are

$$
V=(I+B^\top B/0.51)^{-1},\qquad m=VB^\top s/0.51.
$$

Use the first four entries of $m$ and their covariance block, a Cholesky transform and a seven-point normal Gauss–Hermite rule per dimension. Evaluate the one-dimensional independent censor integral with 64 nodes, using linear interpolation in log odds over [−24,24] at 0.001 spacing. Check the fitted probabilities on draws 1, 200, 400, 600 and 800 against an 11-point rule with 128 censor nodes. Report the largest discrepancy and any change in purchases. Feature rounding to seven decimals is ignored in the conditional Gaussian calculation. Both diagnostics require knowledge unavailable in real studies. Neither gives an upper bound on the final ranking performance.

Only the candidate weight $q_i$ changes in the Step 11 adaptive score $q_i x_i^\top VWVx_i/(1+q_i x_i^\top Vx_i)$. Keep pair weights, uncertainties, margins and refitting as before, using paid outcomes. All ordinary methods run without access to hidden variables. Each choice can change the training set used at later decisions. The feature-only reference keeps all four Step 13 switches off.

## Primary diagnostic comparisons

In each of three conditions compare the feature-conditional diagnostic to pooled and individual selection, and the latent diagnostic to pooled selection. Take the difference in complete-event concordance within each draw before averaging. For these nine contrasts report simultaneous 95% Monte Carlo intervals using the sample SD of the paired differences divided by $\sqrt{800}$ and Student critical quantile $1-0.05/(2\times9)$ with 799 degrees of freedom. A lower bound above zero supports a positive effect. An upper bound below zero supports a negative effect. Otherwise the direction is unclear. No clinical margin is used.

The most relevant comparison for improving on the simple probability is **feature-conditional minus pooled**. A gain against individual forecasts alone could just recover a loss from poor estimation. If even the feature-conditional input falls short, consider revisiting the acquisition objective before fitting more complex probability models. Either outcome is compatible with a useful diagnostic. As a check, compute Brier error against the 49 as-yet unseen training flags for the first decision after the identical prefix. Do this only after freezing all paths. The score averages within each draw and checks a forecast target separate from concordance.

## Adaptive blend

Start after the common prefix with zero numerator and zero accumulated squared differences. At decision $t$, let $p_t=(e_t+0.5)/(n_t+1)$ be the shared estimate from previously paid events and $r_{it}$ the fitted individual candidate probability. Set $q_{it}=p_t+\alpha_t(r_{it}-p_t)$ for **every** remaining candidate. Score them, save the selected record's two forecasts, and only then reveal the flag $y_t$. With $d_t=r_{it}-p_t$ for this chosen record, set

$$
\alpha_{t+1}=\operatorname{clip}_{[0,1]}\frac{\sum_{s\le t}d_s(y_s-p_s)}{1+\sum_{s\le t}d_s^2}.
$$

This minimizes accumulated squared forecast errors plus a unit penalty on the mixing coefficient. The penalty is a design choice that favours the pooled forecast at low evidence. Stronger evidence can move the weight either way. The initial 13 records fit the two forecasters but supply no in-sample errors for this update. See the [derivation and limitations](forecast_sources.md). Every revealed flag can only influence future choices.

For the pilot compare the blend with pooled, individual and feature-only ranking separately in each condition. Report paired pointwise 95% Student intervals with 199 degrees of freedom, with no adjustment or formal adoption decision. Report how often the weight stays zero, its trajectory, purchase changes and Brier error on the paid path. Alternative forecasts on that path are descriptive. Each policy's final performance must come from replaying its own path. No Step 14 result establishes that a review budget can be reduced in practice.
