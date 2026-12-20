# Step 17 · What does the average hide?

**19 December 2026 · Exploratory analysis of the frozen synthetic experiment**  
[Open the offline explorer](OncoPredict.html) · [Worked example](../docs/decomposition_math.md) · [All 39 comparisons](decomposition_decomposition.csv) · [Original study](BLEND.md)

**The two selectors often picked different records. Neither had a consistent advantage large enough to justify switching to the blend.** At 38 reviews, their mean difference in concordance was +0.00002. The average size of the change, ignoring direction, was 0.00388. That is about 3.88 correctly ordered pairs per thousand in either direction. The score alone cannot tell us which pairs switched order.

![Diverging plot of mean losses and gains from blending compared with pooling](decomposition_balance.svg)

## What happened at 38 reviews?

All selectors start with the same 13 records and choose another 25. Pooling gives each candidate a common estimate of the chance of observing an event. The blend adjusts that estimate using the past accuracy of individual forecasts. Both then fit the same ridge Cox model. The score is concordance on complete simulated test times, with half credit for tied predictions.

1. **Same choices.** In 4,905 of 9,600 comparisons, both selectors picked exactly the same records. Their final training data and predictions were identical.
2. **Different choices.** In 4,695 comparisons they picked different sets. The blend won 2,423, lost 2,208 and tied 64. The mean absolute change among these comparisons was 0.00792. The signed mean was +0.00004.
3. **Opposing changes.** Gains added 1.948 correctly ordered pairs per thousand, averaged over all comparisons. Losses removed 1.928. Their difference was +0.020 per thousand. More wins can coexist with a tiny net gain when losses are larger on average.
4. **Larger swings.** In 206 comparisons the gain exceeded 0.020 concordance. In 216 the loss exceeded 0.020. These cutoffs describe the simulation and have no clinical meaning.

## Does this depend on the budget?

| Reviews | Different sets | Mean replacements | Wins | Ties | Losses | Mean ΔC | Mean absolute ΔC |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 3,831 (39.9%) | 0.813 | 1,870 | 5,926 | 1,804 | −0.00008 | 0.00461 |
| 38 | 4,695 (48.9%) | 1.118 | 2,423 | 4,969 | 2,208 | +0.00002 | 0.00388 |
| 50 | 4,151 (43.2%) | 0.772 | 2,167 | 5,472 | 1,961 | +0.00010 | 0.00215 |

At each budget there are 9,600 paired comparisons. A replacement counts one record selected by the blend that pooling did not select. Mean replacements include identical sets. With more reviews, fewer unreviewed choices remain. At 62, both selectors must agree. At the first three checkpoints they share the same random start. At 25, 38 and 50 reviews, the mean absolute changes decrease even though disagreement is most frequent at 38.

| Reviews | Mean ΔC, pointwise 95% interval | Mean absolute ΔC, pointwise 95% interval | Mean ΔC when sets differ | Mean absolute ΔC when sets differ |
|---:|---:|---:|---:|---:|
| 25 | −0.00037 to +0.00020 | 0.00432 to 0.00490 | −0.00021 | 0.01155 |
| 38 | −0.00019 to +0.00023 | 0.00366 to 0.00409 | +0.00004 | 0.00792 |
| 50 | −0.00003 to +0.00023 | 0.00202 to 0.00229 | +0.00023 | 0.00498 |

The unit of uncertainty is one draw. For each of 800 independent draws, calculate differences within each of 12 matched conditions. Average those differences for the signed analysis, and average their magnitudes for the absolute analysis. The intervals use a Student multiplier with 799 degrees of freedom for each mean separately. Conditioning on different sets is descriptive. It cannot estimate the causal effect of replacing a record.

## What the evidence supports

The absolute change is a measure of variation. A method can have a large absolute change and improve nothing on average. Even equal concordance scores need not imply equal predictions. The observed pattern provides no rule for identifying a favourable pool before reviewing its records.

We examined this question after seeing the [Step 15 results](BLEND.md). The simulation draws, targets and coefficients were reused. The planned comparison remains +0.00002 with a simultaneous 95% interval of −0.00027 to +0.00031, below the +0.005 target. **Keep the simpler benchmarks.** Additional tuning requires new evaluation draws. The [external data audit](LEADS.md) still precludes a claim about patient performance or real review savings.

## Reproduction

- `make decomposition` checks the [frozen ledger](blend_results.csv), reconstructs the differences and rebuilds this report and figure. `make decomposition-verify` checks the saved bytes.
- [Calculation](../src/oncopredict/decomposition.py) validates the order of all 182,400 scores, the budget and record overlap. [Report checks](../src/oncopredict/decomposition_report.py) compare all 39 summaries with the earlier [paired results](blend_paired.csv) and [coverage counts](blend_curves.csv).
- In the explorer, select a condition and a budget, then open **Trade-offs**. This panel always compares the blend with pooling on complete simulated times. The earlier decision thresholds remain fixed.
