# Step 15 · Reading the validation results

## What is independent?

Step 15 tests review rules fixed after [development](../reports/FORECAST.md) on 800 fresh, independent simulation draws. Each rule can learn from its purchased records. Choosing settings after inspecting test outcomes would compromise the separation between development and evaluation ([Kapoor and Narayanan, 2023](https://pubmed.ncbi.nlm.nih.gov/37720327/)).

Within each draw, compare two rules on the same test profiles in each of 12 matched conditions. Compute each paired difference first, then average the 12 differences equally to obtain one value $D_r$ per draw. This weighting describes the chosen scenarios. A favourable average can conceal losses under one condition.

Following the ADEMP framework of [Morris, White and Crowther (2019)](https://pubmed.ncbi.nlm.nih.gov/30652356/), report the Monte Carlo standard error of the mean as $\mathrm{SD}(D_1,\ldots,D_{800})/\sqrt{800}$. The 9,600 condition runs share data within draws. Increasing the number of draws improves precision under the generator without testing its assumptions.

## How much does the review budget matter?

The learning curve starts with 13 common paid reviews, passes through 25, 38 and 50, and ends with all 62. Following [Zhan et al. (2021)](https://ijcai.org/proceedings/2021/634), connect adjacent scores with straight lines and sum trapezoids. Divide by the budget span of 49. For paired concordance differences $\Delta_b$, the common endpoints cancel, giving

$$
\Delta_{\mathrm{area}}=(25\Delta_{25}+25\Delta_{38}+24\Delta_{50})/98.
$$

The coefficient 25 at budget 38 comes from the two adjacent widths, 13 and 12. The denominator is twice the budget span. Report individual checkpoints too, since curves can cross. The area alone cannot establish how many reviews a rule saves.

## What does the score capture?

Calculate concordance differences separately for complete simulated event times and for observable pairs where the strictly earlier follow-up ends in an event. The second measure depends on censoring ([Uno et al., 2011](https://pubmed.ncbi.nlm.nih.gov/21484848/)). Only the evaluator sees hidden event times.

Keep and count prespecified constant predictions for insufficient events or usable pairs. Tied scores earn half credit. Log numerical retries and stop on unresolved errors. Dropping difficult draws can distort comparisons ([Wünsch et al., 2025](https://pubmed.ncbi.nlm.nih.gov/41065339/)).

Artificial shifts test sensitivity to changes built into this simulator. External patient validation requires independent observations from a relevant population ([Riley et al., 2024](https://pubmed.ncbi.nlm.nih.gov/38224968/)).
