# Step 13 · Why did adaptive selection lose accuracy?

**15 December 2026 · Synthetic survival study**  
[Pre-scoring plan](../docs/ablation_protocol.md) · [Mathematics and sources](../docs/ablation_sources.md) · [Primary comparisons](ablation_contrasts.csv) · [Secondary comparisons](ablation_secondary.csv)

**The strongest evidence points to how the selector used an individual record’s chance of revealing an event.** Under short, selective follow-up the adaptive method lost 5.05 correct rankings per 1,000 pairs relative to feature-only selection. The contribution assigned to the individual event forecast was −0.00532 concordance, with a simultaneous 95% interval of −0.00844 to −0.00220. The other three components partly offset that loss in the mean. Their individual directions remain uncertain.

The adaptive method used early outcomes to estimate how likely an event was to be recorded before follow-up ended. It gave more weight to candidates with a higher estimated chance. At the first decision under short selective follow-up, the model had seen just **2.14 events on average**. Its individual forecasts were less accurate than a common probability based on the paid records. That pattern persisted through review 37. The experiments isolate the effect of using the forecast in this score. They cannot establish whether forecast error alone explains the loss.

**Recommendation.** Keep the feature-only rule as the benchmark for the next simulation. Replacing individual weights with one shared weight improved the adaptive rule in these draws. Its advantage over feature-only selection remains uncertain. All outcomes here were simulated.

## The experiment in brief

We used 800 new draws of 62 fictional training records and 2,000 independent test profiles. The same 13 random follow-up reviews started each limited-budget method. Each method then chose 25 more records. All methods used the same eight principal components learned on 10,000 unlabelled profiles and the same ridge Cox prediction model. Only the review order changed. The feature-only method still used reviewed outcomes to train its final model.

We repeated each draw under the original follow-up process, shorter follow-up independent of underlying risk, and shorter follow-up related to a risk factor. The two shorter censoring clocks have the same population distribution. They can produce different observed event counts. All methods faced the same underlying simulated event times. The primary score is the fraction of test pairs ordered correctly by event time, with half credit for a tied prediction. Higher is better.

| Follow-up | Random 38 | Feature-only 38 | Adaptive 38 | Fixed weight 38 | Pooled weight 38 | Full 62 |
|---|---:|---:|---:|---:|---:|---:|
| Original | 0.60765 | 0.61585 | 0.61416 | 0.61608 | 0.61628 | 0.62691 |
| Short independent | 0.58986 | 0.59810 | 0.59590 | 0.59808 | 0.59875 | 0.61045 |
| Short selective | 0.57064 | 0.57674 | 0.57170 | 0.57689 | 0.57756 | 0.59128 |

**One example.** Under short selective follow-up, the adaptive model averaged 0.57170. Replacing just the candidate probability by the shared, smoothed fraction of observed events gave 0.57756, a paired change of +0.00587 (ordinary 95% interval +0.00335 to +0.00839). Feature-only selection averaged 0.57674. The pooled rule’s edge over it was +0.00082 (−0.00068 to +0.00233), an exploratory comparison added after the primary analysis.

## Which parts contributed?

We replayed all 16 combinations of four switches. Each switch replaces one feature-only input with an estimate learned from the records purchased so far.

| Switch | What changes when enabled |
|---|---|
| Candidate event forecast | Each unopened record gets its own estimated probability of revealing an event before censoring. The default is 0.5 for everyone. |
| Precision matrix | The uncertainty calculation uses the observed follow-up and the fitted event model. The default uses only the reviewed features and fixed regularization. |
| Pair margin | The selector uses fitted log-rate differences to weight uncertain rankings. The default centers every comparison at zero. |
| Pair observability | Each pair gets its own probability that the earlier observation ends in an event. The default gives the same weight to every pair. |

A switch can change the first purchase and therefore everything learned afterward. To share the effect of interactions, we averaged the gain from turning on each component across all 24 possible orders. These **Shapley contributions** sum to the observed difference in every draw, up to rounding. They depend on the chosen defaults. They describe parts of this algorithm and have no interpretation as effects of genes.

![Component contributions and simultaneous intervals for all three follow-up settings](ablation_contrasts.svg)

| Follow-up | Total or component | Change in concordance | Simultaneous 95% interval | Direction |
|---|---|---:|---|---|
| Original | Adaptive − feature-only | −0.00168 | −0.00385 to +0.00048 | unclear |
| Original | Candidate event forecast | −0.00213 | −0.00401 to −0.00024 | negative |
| Original | Precision matrix | +0.00039 | −0.00054 to +0.00132 | unclear |
| Original | Pair margin | +0.00018 | −0.00035 to +0.00070 | unclear |
| Original | Pair observability | −0.00012 | −0.00058 to +0.00033 | unclear |
| Short independent | Adaptive − feature-only | −0.00220 | −0.00527 to +0.00086 | unclear |
| Short independent | Candidate event forecast | −0.00194 | −0.00451 to +0.00062 | unclear |
| Short independent | Precision matrix | −0.00030 | −0.00158 to +0.00099 | unclear |
| Short independent | Pair margin | +0.00009 | −0.00052 to +0.00071 | unclear |
| Short independent | Pair observability | −0.00006 | −0.00070 to +0.00059 | unclear |
| Short selective | Adaptive − feature-only | −0.00505 | −0.00852 to −0.00157 | negative |
| Short selective | Candidate event forecast | −0.00532 | −0.00844 to −0.00220 | negative |
| Short selective | Precision matrix | +0.00062 | −0.00080 to +0.00204 | unclear |
| Short selective | Pair margin | +0.00008 | −0.00065 to +0.00081 | unclear |
| Short selective | Pair observability | −0.00043 | −0.00123 to +0.00037 | unclear |

The candidate contribution was negative under original and short selective follow-up. Under short independent follow-up its interval included zero. The original condition’s total difference also included zero. Different components can move in opposite directions, and the paired uncertainty differs across contrasts. The results do not establish that the candidate contribution differs between the two short conditions.

We computed all 15 intervals from the SD of the 800 paired draw-level values, divided by √800 and multiplied by the two-sided Bonferroni Student critical value (799 degrees of freedom). This describes uncertainty about generator means. The 24 switch orders and the individual test pairs provide no additional independent draws.

## Did the auxiliary models forecast well?

These checks use the adaptive policy’s actual purchase history. At each checkpoint we reconstructed the estimates from the paid prefix alone and scored them on the independent test profiles. **Lower Brier score means smaller mean squared probability error.** Compare the two event columns with each other and the two ordering columns with each other. They predict different quantities.

- The first pair of columns scores whether an event becomes observable before censoring. Compare the individual estimate with a shared fraction of observed events, smoothed by adding half an event and one record.
- The second pair scores which profile in each of 1,000 disjoint test pairs has the higher underlying simulated log rate. Both estimates use the same fitted difference in log rates. We changed only the precision matrix in the probability calculation. A forecast of 0.5 for every pair scores 0.25.

| Follow-up | Reviews | Mean paid events | Event · individual | Event · pooled | Ordering · fitted precision | Ordering · static precision |
|---|---:|---:|---:|---:|---:|---:|
| Original | 13 | 4.30 | 0.26819 | 0.23608 | 0.24031 | 0.24581 |
| Original | 25 | 9.08 | 0.24952 | 0.23177 | 0.22155 | 0.23067 |
| Original | 37 | 13.62 | 0.24162 | 0.22963 | 0.20680 | 0.21601 |
| Short independent | 13 | 2.62 | 0.20211 | 0.17118 | 0.24408 | 0.25127 |
| Short independent | 25 | 5.54 | 0.18081 | 0.16856 | 0.22895 | 0.24582 |
| Short independent | 37 | 8.25 | 0.17847 | 0.16657 | 0.21993 | 0.23956 |
| Short selective | 13 | 2.14 | 0.17812 | 0.14566 | 0.25075 | 0.25941 |
| Short selective | 25 | 4.15 | 0.15668 | 0.14185 | 0.24203 | 0.26376 |
| Short selective | 37 | 6.18 | 0.15709 | 0.14017 | 0.24162 | 0.27054 |

The individual event forecast had larger mean error in **all nine** checks. Fitted precision lowered the ordering error in all nine, yet its contribution to final test concordance remained uncertain. Changing the uncertainty scale can improve a probability estimate without changing which of two rates is ranked higher. A useful auxiliary forecast also needs to lead to better purchases to improve the final model.

## Secondary comparisons

The following intervals are ordinary paired 95% Monte Carlo intervals, without multiplicity adjustment. Use them to formulate further tests. They do not expand the primary family.

### Change just one input of the adaptive rule

The difference below is **modified minus original adaptive**. Positive values mean the change improved ranking. The first four rows in each block turn off a single switch, leaving the other three enabled. The last uses a common estimated candidate probability. This asks a different question from the average contribution across all 24 orders.

| Follow-up | Switch disabled or substitution | Change | 95% interval |
|---|---|---:|---|
| Original | Candidate event forecast | +0.00191 | +0.00049 to +0.00334 |
| Original | Precision matrix | −0.00069 | −0.00174 to +0.00035 |
| Original | Pair margin | +0.00014 | −0.00058 to +0.00085 |
| Original | Pair observability | +0.00032 | −0.00039 to +0.00104 |
| Original | Use pooled weight | +0.00212 | +0.00065 to +0.00358 |
| Short independent | Candidate event forecast | +0.00218 | +0.00012 to +0.00423 |
| Short independent | Precision matrix | +0.00000 | −0.00131 to +0.00131 |
| Short independent | Pair margin | −0.00020 | −0.00104 to +0.00063 |
| Short independent | Pair observability | −0.00005 | −0.00111 to +0.00100 |
| Short independent | Use pooled weight | +0.00285 | +0.00079 to +0.00492 |
| Short selective | Candidate event forecast | +0.00519 | +0.00275 to +0.00764 |
| Short selective | Precision matrix | −0.00119 | −0.00278 to +0.00039 |
| Short selective | Pair margin | +0.00013 | −0.00075 to +0.00101 |
| Short selective | Pair observability | +0.00005 | −0.00109 to +0.00120 |
| Short selective | Use pooled weight | +0.00587 | +0.00335 to +0.00839 |

### Does the coverage weight explain the gap?

Both original selectors give extra weight to pairs whose profiles have limited representation among reviewed records. We removed this weight at both endpoints. The first two columns show the changes in those selectors. The third gives the adaptive minus feature-only score with the weight removed. The final difference compares that gap to the original gap. All three intervals for the change in gap include zero.

| Follow-up | Feature-only change | Adaptive change | Unweighted gap | Change in gap | 95% interval for change |
|---|---:|---:|---:|---:|---|
| Original | −0.00002 | −0.00058 | −0.00224 | −0.00055 | −0.00161 to +0.00050 |
| Short independent | −0.00017 | +0.00022 | −0.00181 | +0.00039 | −0.00085 to +0.00163 |
| Short selective | −0.00035 | +0.00032 | −0.00438 | +0.00067 | −0.00066 to +0.00200 |

### How do the replacements compare with feature-only selection?

These comparisons were added **after inspecting the planned results**. Fixed sets the candidate probability to 0.5. Pooled estimates one probability from the paid set. Both retain the other three adaptive components. Every interval includes zero. The data do not establish an improvement over feature-only selection or equivalence between methods.

| Follow-up | Pooled − feature-only (95% interval) | Fixed − feature-only (95% interval) | Pooled − fixed (95% interval) |
|---|---|---|---|
| Original | +0.00043 (−0.00056 to +0.00143) | +0.00023 (−0.00076 to +0.00122) | +0.00020 (−0.00025 to +0.00066) |
| Short independent | +0.00065 (−0.00075 to +0.00205) | −0.00002 (−0.00146 to +0.00141) | +0.00068 (−0.00002 to +0.00137) |
| Short selective | +0.00082 (−0.00068 to +0.00233) | +0.00015 (−0.00143 to +0.00172) | +0.00067 (−0.00028 to +0.00163) |

### What was purchased?

Overlap is the mean number of the 25 new records shared with feature-only and adaptive selection respectively. Constant fits were retained at concordance 0.5 when there were fewer than three events or no usable ordering. Observed C uses only pairs whose earlier follow-up ends in an event, as in [Step 11](ACTIVE.md). Its comparability changes with censoring. The primary score above uses the hidden complete event times available only in simulation.

| Follow-up | Method | Mean events | Constant fits / 800 | Overlap with feature-only / adaptive | Observed C |
|---|---|---:|---:|---:|---:|
| Original | Random | 12.58 | 0 | 12.83 / 12.74 | 0.62043 |
| Original | Feature-only | 12.88 | 0 | 25.00 / 17.84 | 0.62906 |
| Original | Adaptive | 13.97 | 0 | 17.84 / 25.00 | 0.62749 |
| Original | Fixed weight 0.5 | 12.82 | 0 | 21.59 / 17.83 | 0.62946 |
| Original | Pooled weight | 12.80 | 0 | 21.64 / 17.78 | 0.62968 |
| Original | Full review | 20.73 | 0 | — | 0.64123 |
| Short independent | Random | 7.57 | 7 | 12.83 / 12.78 | 0.60453 |
| Short independent | Feature-only | 7.82 | 9 | 25.00 / 17.42 | 0.61369 |
| Short independent | Adaptive | 8.44 | 9 | 17.42 / 25.00 | 0.61142 |
| Short independent | Fixed weight 0.5 | 7.70 | 8 | 21.37 / 17.24 | 0.61346 |
| Short independent | Pooled weight | 7.67 | 7 | 21.49 / 17.06 | 0.61440 |
| Short independent | Full review | 12.43 | 0 | — | 0.62784 |
| Short selective | Random | 6.11 | 37 | 12.83 / 12.84 | 0.57140 |
| Short selective | Feature-only | 6.12 | 33 | 25.00 / 17.61 | 0.57692 |
| Short selective | Adaptive | 6.34 | 28 | 17.61 / 25.00 | 0.57227 |
| Short selective | Fixed weight 0.5 | 6.08 | 38 | 21.41 / 17.14 | 0.57699 |
| Short selective | Pooled weight | 6.05 | 38 | 21.57 / 16.95 | 0.57757 |
| Short selective | Full review | 10.10 | 0 | — | 0.59154 |

## Decision and limits

Keep the existing feature-only reference. A focused next experiment could test the pooled rule against it on fresh draws with a fixed performance threshold. To distinguish estimation error from a flaw in the selection objective, a separate simulation could compare the fitted probabilities with probabilities known only to the simulator. Such privileged information would be restricted to a diagnostic control.

This study deliberately isolates the follow-up mechanisms. It does not cover the rare subgroup and measurement perturbations together, alternate budgets, other disease processes or real people. The component allocation includes interactions and depends on the exact policies. No change to a clinical workflow, reduction in real follow-up, or prediction of individual malignant transformation is supported.

## Files and reproduction

- [Selection code](../src/oncopredict/ablation_policy.py) · [Simulator and scoring](../src/oncopredict/ablation.py) · [Analysis](../src/oncopredict/ablation_analysis.py) · [Independent arithmetic audit](../scripts/audit_ablation.py)
- [All 50,400 scores](ablation_results.csv) and [all 7,200 diagnostic rows](ablation_diagnostics.csv) use seeds 981701–982500. Read the policy column as text to preserve leading zeros. The digits encode candidate, precision, margin and pair switches in that order. The additional names denote pooled, two unweighted variants, random and full review.
- Run `make ablation WORKERS=6` after setup. Use `make ablation-verify WORKERS=6` to verify without replacing results or `make ablation-audit` to recount the primary comparisons from CSV. The runner saved all 800 sets of coefficients and orders before scoring their corresponding test pools. There were 801 constant fits, 12 numerical retries on the same loss and 0 fallback selections. All draws were retained.
- Verification checks hashes, common starts, unique purchases, gradient agreement using only paid records, all ranking and forecast scores and the decomposition in every draw. Draws 1, 400, 401 and 800 are retrained and compared with the original Step 11 selectors. The independent audit uses explicit permutations to check the subset-weighted calculation.
