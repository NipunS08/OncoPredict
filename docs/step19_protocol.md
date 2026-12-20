# Step 19 · How much neural complexity can sparse follow-up support?

**19 December 2026 • Local protocol fixed before development and evaluation.**  
[Configuration](../configs/step19.json) · [Previous results](../reports/STEP18.md) · [Simulator](step15_protocol.md) · [Ranking loss](step18_protocol.md)

## Question and independence

Can a development-selected neural predictor improve complete-event-time concordance over the unchanged linear Cox model at 38 reviews? Does it also improve on the Step 18 network and across the budget range? We chose these hypotheses after Step 18. This is an internal simulation study using the same generator and new draws. There is no public preregistration.

1. Rehearse on unrelated seed 618 and use tiny artificial examples for mathematical tests. Keep the earlier studies untouched.
2. **Development.** Use 100 independent draws, seeds 1031701–1031800, at 38 reviews only. Fit the candidates on their paid outcomes. Use the separate synthetic test split of these development draws as a validation set. Select a single neural method by highest mean complete-time C over the 100 × 12 matched scenarios, breaking exact ties by the listed order. The two linear comparators cannot be selected. Keep the original network eligible. Record the scores, winner, ledger and input hashes in a local lock before any evaluation draw. This uses simulated validation outcomes that would be unavailable for a real study.
3. **Evaluation.** Use 400 fresh draws, seeds 1041701–1042100, at 4, 7, 13, 25, 38, 50 and 62 paid records. Use the locked method for all primary comparisons. Fit all prespecified alternatives for matched comparisons. No changes to selection, outcomes, hyperparameters, sample size or thresholds based on evaluation results. No external data, patient scoring or communications.

The synthetic source supplies 10,000 unlabelled profiles per draw for an eight-component standardized PCA of 64 fictional measurements. Each draw has a separate 62-profile training pool and 2,000 test profiles. Cross original, short independent and short selective follow-up with extra noise off/on and the artificial subgroup off/on. Reuse the 12 [Step 15 conditions](step15_protocol.md) and pair the methods within each condition. No claims about the prevalence of these conditions are implied.

Use the [Step 11 feature-only selector](../src/oncopredict/step11_policy.py). Purchase the same random prefix through 13 records. Extend to the specified intermediate budgets using measurements alone. At 62 fit on every training record. An event and a censor each cost one review. Within each subset, sort by original row before constructing losses. Use only paid measurements and recorded follow-up to fit the predictors. Test profiles, latent times, generator parameters and subgroup flags cannot guide fitting. Freeze every model in a draw before generating test profiles. No model in one draw trains on profiles from another.

## Models and training

| Key | Architecture | L2 penalty | Other change |
|---|---|---:|---|
| cox | Linear Cox, 8 coefficients | 1 | Fixed primary reference |
| balanced | Linear event-balanced ranking, 8 coefficients | 1 | Same ranking objective as the networks |
| original | 8 tanh units, 80 parameters | 0.02 | Fixed Step 18 neural ranking reference |
| strong | 8 tanh units | 0.10 | Fivefold weight penalty |
| narrow | 4 tanh units, 40 parameters | 0.02 | Fewer units |
| compact | 4 tanh units | 0.10 | Fewer units and stronger penalty |
| dropout | 8 tanh units | 0.02 | Mask final activations independently with probability 0.20, scale survivors by 1/0.80 during fitting |
| early | 8 tanh units | 0.02 | Internal validation and refit, as below |
| deep | Two 4-unit tanh layers, 60 parameters | 0.10 | Add a second hidden layer to compact |
| residual | Same two layers plus fixed linear Cox score | 0.10 | Train with the paid-subset Cox prediction as an additive offset, retain that offset at inference |
| ensemble | Three independently initialized strong networks | 0.10 each | Average the three unscaled risk scores, including the strong fit as member one |

For each observed event with later comparators, average $\log(1+\exp(s_j-s_i))$ over the strictly later records $j$. Average those contributions equally across eligible events $i$. All trainable neural weights incur half the specified penalty times their squared norm. Hidden biases are exempt. Use scalar linear output without an intercept. With distinct event times the residual score is $x^\top\hat\beta_{\rm Cox}+f_\theta(x)$. The offset is fixed throughout neural optimization, fitted on the same paid records. The skip comparison measures the full benefit of having that trained linear term. To credit the neural correction, also compare the hybrid with Cox alone.

Use 48 full-batch Adam updates, learning rate 0.02, moment rates 0.9 and 0.999, epsilon $10^{-8}$. Match the Step 18 stream 180 for the first 8-unit model and take its first four units for narrow models, with zero biases. Use stream 192 for the second layer, weights of variance 1/4. Additional ensemble members use stream 190 with member numbers 1 and 2. Use stream 191 for dropout, sharing a draw's sequence of masks across fits by update and descending paid follow-up position. Never use dropout at inference. These design choices isolate specific comparisons while retaining the earlier initialization scale.

**Early stopping.** Use a deterministic permutation of the paid subset with stream 193 and subset size. Reserve the first $\lceil b/4\rceil$ for validation and use the rest for the internal fit. Require at least three training events, a training comparison and a validation comparison. Evaluate unpenalized event-balanced validation loss after every eight steps. Keep the earliest minimum and stop considering checkpoints after two consecutive checks without strict improvement. For batching, later updates may be computed but never enter the choice. Refit on the entire paid subset from the original initialization for the selected duration. Reuse the corresponding full-data checkpoint. If the split is unusable, use 48 full-data updates and record the fallback. No extra reviews are allowed.

All methods use a constant score if the full paid subset has fewer than three events or zero comparable pairs. These cases receive C = 0.5 and stay in the denominator. Stop on ties in recorded follow-up, nonfinite output, an unscorable test or unresolved optimization failure. Record any same-objective numerical retries by the earlier Cox solver. No exclusion based on performance.

## Comparisons and conclusions

Primary C awards a point for a correct ordering and half for a tie across all complete test event times. Observed C uses only pairs with a strictly earlier observed event and is secondary. Both are rank measures. Let S denote the single development choice. Differences below use 38 reviews and complete times unless specified.

| Key | First minus second | Target |
|---|---|---:|
| primary | S − Cox | +0.005 |
| area | S − Cox, trapezoidal average over all seven actual review counts divided by 58 | 0 |
| recovery | S − original | 0 |
| linear | S − balanced | 0 |
| penalty | strong − original | 0 |
| width | narrow − original | 0 |
| compact | compact − strong | 0 |
| dropout | dropout − original | 0 |
| early | early − original, including fallbacks | 0 |
| depth | deep − compact | 0 |
| skip | residual − deep | 0 |
| ensemble | ensemble − strong | 0 |
| full | S − Cox at 62 reviews | −0.010 |

Average the 12 paired differences equally within each draw. For each comparison estimate the mean and sample SD of the 400 resulting values. Use two-sided simultaneous 95% Monte Carlo intervals with half-width $t_{399,1-0.05/26}\,\mathrm{SD}/\sqrt{400}$. Use the entire family even if the selection makes some comparisons identical or identically zero. “Above” requires a lower limit strictly above target. “Below” requires an upper limit strictly below target. Otherwise use “unclear”. Distinguish the sign from the threshold decision. These criteria describe this generator only.

Advance a replacement on efficacy grounds only if primary, area, recovery and linear all pass. Treat the comparison to full-review Cox separately. It cannot establish clinical review savings. Do not promote an alternative using the evaluation leaderboard. The intervals condition on a single development decision and do not include variability from repeating the method search.

Report descriptive learning curves, observed-time sensitivity, early stopping feasibility and performance by observed event count (0–2, 3–5, 6–9, 10–14, 15+) at 38 reviews. Include each model in the event summaries. Cells are correlated within draws and event counts are outcomes. These comparisons cannot identify a causal complexity threshold. Do not infer equivalence from an unresolved test.

## Verification

Check derivatives by finite differences, old-model parity, early stopping on paid data alone, dropout, ensemble arithmetic and sensitivity to unrevealed outcomes. Hash inputs, development choice, model archives and ledgers. Reconstruct review histories, split support, linear solutions and scores from saved models. Fully retrain draws 1, 50 and 100 of development and 1, 100, 200, 300 and 400 of evaluation. Independently recount selection and all 13 comparisons from exported tables. Keep all paired outcomes available for audit.
