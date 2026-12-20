# Step 20 · Does an overall expression shift survive shuffling?

**Post hoc diagnostic.** We saw RAV 0.66197 and shuffled RAV 0.67088 at 60% random review with planted RAV signal in the [first rehearsal](foundation_rehearsal.md). The calculation below uses 100 fresh cohorts, fixed before running the diagnostic. Keep the earlier results unchanged. No biological data or patient endpoints enter the generator.

A permutation of the gene coordinates preserves their mean. Write an invented expression vector as `x = m1 + r` with `m` the average across the 9,683 matched symbols and `sum(r) = 0`. For any column `w` and permutation matrix `P`,

`xᵀPw = m sum(w) + rᵀPw`.

The first term survives every permutation. Centering a feature across training profiles leaves participant-to-participant changes in `m`. Removing each profile's average **across genes** eliminates that term. A calculation on the fixed loading matrix after the first rehearsal found that 65.65% of the squared length of the first planted direction lies along the constant vector. The second direction also has a nonzero constant component. These are properties of deliberately constructed directions.

## Fixed diagnostic

- Keep the original generator, seed, retained loadings and one gene permutation. Generate independent cohort indices 50 through 149 with 62 fictional profiles each. Use the planted RAV hazard only.
- Evaluate 60% random review, five starts, a single three-fold partition per cohort cycling through the ten original seeds. Fit the same ridge Cox model to the original and shuffled projections, both before and after subtracting the matched-gene mean from each profile. Also fit a one-variable reference using that mean alone. It diagnoses a possible shortcut and has a different feature count.
- Compare shuffled before minus after centering, original before minus after centering, original minus shuffled in each preprocessing condition, and mean alone minus original uncentered. Average the five starts before computing the mean and a descriptive paired Student t interval across 100 independent cohorts. No adjustment for five comparisons. Check the identity numerically. Report the squared cosine between the normalized constant vector and the planted direction `0.7 u₁ − 0.4 u₂`.
- If shuffled performance declines after centering and the mean alone ranks above chance, an overall shift is a plausible explanation. The effect may be specific to the simulator and retained loadings. Subtraction also removes signal from the original representation. This experiment cannot prove clinical utility or justify opening patient evaluation.
