# Grade and treatment controls

## Grade-stratified random review

The stratified random policy differed from ordinary random review by **-0.0009**. Grade-weighted coverage differed from stratified random review by **+0.0221**. These exploratory estimates share participants with the [main study](RESULTS.md).

| Policy | C at 40% | C at 60% | C at 80% | Weighted mean C | Failed fits across three budgets |
|---|---:|---:|---:|---:|---:|
| random | 0.6620 | 0.6828 | 0.6929 | 0.6801 | 2 |
| grade random | 0.6608 | 0.6823 | 0.6917 | 0.6793 | 1 |
| coverage | 0.6892 | 0.7035 | 0.7015 | 0.6994 | 1 |
| grade coverage | 0.6949 | 0.7033 | 0.7038 | 0.7014 | 0 |

All policies share the first nine randomly ordered reviews per training fold, with baseline histology assumed available beforehand at no extra cost. For review number k, the stratified random policy prioritizes the grade with the largest deficit, k times its training fraction minus the number already reviewed in that grade. The first remaining person in the common random permutation breaks ties within and across grades. Grade-weighted coverage instead balances overall molecular representation with equal weight per grade. Its target differs from proportional allocation, so their contrast combines allocation and selection differences.

The same two molecular features, event-averaged ridge Cox model, ten three-fold partitions and five starts give 150 trajectories per policy. Constant predictions remain in failed fits. We pool strict concordance counts across folds within each partition and start, average the resulting scores and combine the checkpoints using weights ¼, ½ and ¼. The same patients recur throughout.

## Full-review signal under restricted shuffling

The observed full-review C was **0.7011**. Of 999 reassignments, **9** matched or exceeded that score. The shuffled mean was 0.5239 and the middle 95% of shuffled scores fell between 0.3819 and 0.6770.

Each reassignment moves follow-up duration and event indicator together within a joint baseline histology and treatment-arm group. The 6 group sizes were 6, 6, 8, 10, 11, 21. Expression profiles and group memberships stay fixed. Each reassignment rebuilds the event-balanced partitions, training-only scaling and full-budget fits. Initial review orders have no effect at full review.

The reference distribution assumes exchangeability of the paired records within each group under the null. Other prognostic factors, selective observation or processing differences may violate this assumption. Small groups restrict the possible assignments. The displayed range describes simulated scores. It provides no confidence interval for clinical performance. This check addresses full-review ranking only and cannot establish a benefit of choosing particular reviews.

Run `PYTHONPATH=src .venv/bin/python -m oncopredict.strata` from the project root. [Run output](../runs/strata.json) records the draws and curves. Each shuffle uses the protocol permutation seed, its zero-based draw index and stream identifier 1.
