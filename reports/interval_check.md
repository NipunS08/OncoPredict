# Bootstrap stress test with no predictive signal

**60 of 60** evaluable synthetic experiments produced a nominal 95% percentile interval containing the true contrast of zero. The estimated coverage was **100.0%**, with an exact 95% binomial Monte Carlo interval of **94.04% to 100.00%**. The latter describes uncertainty across independent simulations. It cannot quantify uncertainty about the treatment of real records or the effect of an acquisition strategy in the oral cohort.

## Design

We generated 60 independent cohorts of 62 simulated people. Each had two independent standard normal features, a continuous exponential event time with rate 1 and an independent exponential censoring time with rate 41/21. Neither clock depends on the features. The probability of observing an event is 21/62. In expectation a score from either learning strategy gives half credit for a comparable held-out pair, so the population difference in concordance is zero.

Each experiment used one three-fold event-stratified partition (seed 3101) and one acquisition start (seed 8101). Both policies shared the same initial random reviews. The [paired estimator](../src/oncopredict/resampling.py) recalculated the integrated coverage-minus-random concordance difference over 40%, 60% and 80% of the available training pool, with weights 0.25, 0.50 and 0.25.

For each interval we drew 62 people with replacement, regrouped duplicate copies by identity before partitioning and charged each unique person at most one review. Multiplicities entered scaling, coverage, fitting and test-pair counts. We repeated the full comparison in each resample and took the 2.5th and 97.5th percentiles of 99 supported draws. Unsupported draws were replaceable up to twice that attempt count. Experiments lacking a point estimate or a complete draw set were excluded.

| Diagnostic | Result |
|---|---:|
| Excluded experiments | 0 |
| Intervals entirely below / above zero | 0 / 0 |
| Unsupported draws / attempted draws | 0 / 5,940 |
| Mean event count in original cohorts | 20.93 |
| Mean number of distinct people per resample | 39.40 |
| Mean original contrast | -0.0132 |
| SD of original contrasts across cohorts | 0.0579 |
| Mean within-cohort bootstrap SD | 0.0855 |
| Mean percentile interval width | 0.3368 |

## Interpretation

The average resampled spread exceeded the observed variation of the original estimates across cohorts. The loss of distinct people and changes in review budgets during resampling could contribute to this difference. Wide intervals readily include zero even if they perform poorly for nonzero effects.

This inexpensive check uses fewer partitions, fewer starts and fewer bootstrap draws than the main analysis. It also omits outcome enrichment, tied times, informative censoring and genuine molecular signal. A result compatible with nominal coverage in this setting leaves substantial uncertainty about the more complex study. Retain the exploratory interpretation of the main interval. Further assessment would require nonzero reference effects, the complete repeated-split design, and many more independent cohorts and bootstrap draws.

Run `PYTHONPATH=src .venv/bin/python -m oncopredict.interval_check` to reproduce this report and `runs/interval_check.json`. The master simulation seed is 602741. No clinical records are loaded.
