# Which records did each policy review?

Exploratory analysis of the GSE26549 baseline subset. Each row averages 150 training trajectories at a fixed budget. The same people recur across partitions and starts. These averages describe selection within this cohort.

## Equal review counts

Dysplasia and censoring are shares of reviewed people. Remaining grades are hyperplasia. A pair is usable when the shorter observation ended in an event, with ties excluded. Yield divides usable pairs by all unordered pairs among the reviewed people. Overlap is the fraction of paid people shared with the reference. Match is the share of trajectories with identical paid sets, ignoring order. The shared initial reviews contribute to overlap. R denotes random and C denotes coverage.

| Budget | Policy | Reviews | Dysplasia | Censored | Pairs | Yield | Overlap R | Overlap C | Match R | Match C |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 40% | random | 17.0 | 35.9% | 66.2% | 63.0 | 46.3% | 100.0% | 65.7% | 100.0% | 0.0% |
| 40% | coverage | 17.0 | 33.9% | 66.7% | 58.7 | 43.2% | 65.7% | 100.0% | 0.0% | 100.0% |
| 40% | diversity | 17.0 | 35.0% | 65.8% | 62.4 | 45.9% | 65.2% | 77.1% | 0.0% | 0.0% |
| 40% | order | 17.0 | 36.5% | 64.5% | 62.4 | 45.9% | 65.8% | 94.1% | 0.0% | 66.0% |
| 60% | random | 25.3 | 35.7% | 66.6% | 140.6 | 45.5% | 100.0% | 70.1% | 100.0% | 0.0% |
| 60% | coverage | 25.3 | 34.8% | 65.8% | 141.1 | 45.8% | 70.1% | 100.0% | 0.0% | 100.0% |
| 60% | diversity | 25.3 | 34.1% | 65.6% | 144.8 | 47.0% | 68.7% | 82.7% | 0.0% | 0.0% |
| 60% | order | 25.3 | 40.8% | 64.4% | 148.5 | 48.2% | 68.8% | 83.6% | 0.0% | 3.3% |
| 80% | random | 33.3 | 35.5% | 66.4% | 246.6 | 45.7% | 100.0% | 82.7% | 100.0% | 0.0% |
| 80% | coverage | 33.3 | 34.0% | 64.5% | 254.6 | 47.2% | 82.7% | 100.0% | 0.0% | 100.0% |
| 80% | diversity | 33.3 | 34.0% | 64.2% | 258.8 | 48.0% | 81.9% | 92.0% | 0.0% | 2.0% |
| 80% | order | 33.3 | 39.0% | 65.9% | 253.0 | 46.9% | 82.3% | 85.9% | 0.0% | 0.0% |

## Synthetic review costs

Assume grade is known before review. Charge one invented unit for hyperplasia and two for dysplasia, irrespective of follow-up. Round the specified percentage of each training pool’s total cost up to an integer, giving both policies the same cap. Use the original random and coverage orders through the last affordable consecutive record. Neither policy can skip an expensive next record or rerank by cost. The model sees only the two expression scores. A failed fit receives constant predictions.

| Budget | Policy | Mean cap | Spent | Left | Reviews | Failed fits | Held-out C |
|---|---|---:|---:|---:|---:|---:|---:|
| 40% | random | 22.73 | 22.47 | 0.26 | 16.60 | 2.0% | 0.6570 |
| 40% | coverage | 22.73 | 22.48 | 0.25 | 16.85 | 2.0% | 0.6866 |
| 60% | random | 33.97 | 33.68 | 0.29 | 24.87 | 0.0% | 0.6813 |
| 60% | coverage | 33.97 | 33.72 | 0.25 | 25.07 | 0.0% | 0.7037 |
| 80% | random | 45.10 | 44.79 | 0.31 | 33.11 | 0.0% | 0.6914 |
| 80% | coverage | 45.10 | 44.79 | 0.31 | 33.41 | 0.0% | 0.7012 |

Held-out concordance pools strict pairs across folds before averaging over partitions and starts. The coverage minus random difference with weights ¼, ½, ¼ was **+0.0211** under invented costs and **+0.0193** with one unit per review. The latter replay reproduced the original curves. No interval was estimated for this sensitivity. The cost assumption is arbitrary and cannot establish actual expenses, savings or clinical benefit.

See the [main analysis](RESULTS.md) for the primary estimand and uncertainty.
