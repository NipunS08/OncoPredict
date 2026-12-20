# Step 17 · How can a tiny average hide meaningful changes?

This is a descriptive follow-up to [Step 15](../reports/STEP15.md). Fix one budget $b\in\{25,38,50\}$. Compare the blend and pooling on the same complete simulated test times. Their concordance difference is $\Delta=C_{\mathrm{blend}}-C_{\mathrm{pooled}}$. A positive value means the blend ranked more pairs correctly, with half credit for ties.

## How often could the score change?

Both rules start with the same 13 records. Let $A$ and $B$ be the sets of additional records they purchase. Their size is $b-13$. The number of replacements needed to turn one set into the other is $K=(b-13)-|A\cap B|$. Write $D=\{K>0\}$ for a disagreement.

At $K=0$ both rules fit the same deterministic ridge Cox model on the same records in canonical order, even if they bought them in different sequences. The fallback for too few events is also identical. Thus $\Delta=0$ whenever the sets agree. Splitting the average over the two cases gives

$$
\mathbb E[\Delta]=\Pr(D)\,\mathbb E[\Delta\mid D].
$$

If the sets always agree, the unconditional change is zero and the conditional mean is undefined. Different sets can also yield tied scores.

## How do gains and losses balance?

Let $G=\mathbb E[\max(\Delta,0)]$ and $L=\mathbb E[\max(-\Delta,0)]$. Include zeros when computing both averages. Adding and subtracting the two parts gives

$$
\mathbb E[\Delta]=G-L,\qquad
\mathbb E[|\Delta|]=G+L.
$$

The first quantity measures net improvement. The second measures how much the **concordance score** moved in either direction. Even equal scores can hide a change in which pairs were ordered correctly.

**Fictional example.** In ten matched comparisons at 38 reviews, suppose eight sets agree. In one remaining comparison the blend improves C from 0.60 to 0.64. In the other it lowers C from 0.60 to 0.57.

| Quantity | Calculation | Result |
|---|---|---:|
| Disagreement frequency | $2/10$ | 0.20 |
| Mean change when sets differ | $(0.04-0.03)/2$ | +0.005 |
| Overall mean change | $0.20\times0.005$ | +0.001 |
| Mean absolute change | $(0.04+0.03)/10$ | 0.007 |

The eight identical sets contribute zero. The two remaining changes mostly cancel. Together those mechanisms leave an average gain of just one correctly ordered pair per thousand.

## What does overlap guarantee?

Since each C lies in $[0,1]$, the absolute difference is at most one on disagreement and zero otherwise. Consequently

$$
|\mathbb E[\Delta]|\leq\mathbb E[|\Delta|]\leq\Pr(K>0).
$$

This bound gives no useful guarantee that one replacement changes C by at most $1/b$. A single replacement can change whether the fit has three observed events. Even when both models fit, small changes in scores can reverse many nearly tied pairs. A tighter bound proportional to the fraction replaced would need additional assumptions about model stability and score separation.

## How to estimate these quantities

For each budget, first compute differences within each [matched condition](step15_protocol.md). Average all 12 within each draw to obtain $d_r$. With 800 independent draws, the Monte Carlo standard error of the overall mean is $\mathrm{SD}(d_1,\ldots,d_{800})/\sqrt{800}$. For mean absolute change, take each condition's absolute difference **before** averaging within a draw. The 9,600 comparisons share data within draws.

Estimate the conditional mean by dividing the sum of differences by the total number of disagreements, leaving it undefined if the denominator is zero. For resampling uncertainty, resample whole draws with all conditions together and recompute the ratio. The policies themselves determine which sets disagree. This subset describes their behaviour and cannot identify the causal effect of swapping one record or tell us in advance which training pools will benefit.
