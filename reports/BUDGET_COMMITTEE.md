# Does counting distinct patients inside the committee matter?

The difference in held-out concordance at 60% review was **+0.000623** for the stricter rule minus the original. The reviewed set changed in **38 of 150** trajectories. Review order changed in 47. The mean share of reviewed people in common was 98.65%, including the shared initial reviews.

| Inner bootstrap rule | C at 60% | Draws | <3 event rows | ≥3 rows from <3 event patients | Threshold rejections | Other failed draws | Reviews using coverage fallback | Failed final fits |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Three event rows | 0.699283 | 12,600 | 139 | 312 | 139 | 0 | 1,240 | 0 |
| Three distinct event patients | 0.699907 | 12,600 | 139 | 319 | 458 | 0 | 1,257 | 0 |

Each of 10 three-fold partitions used five initial permutations. The original replay reproduced the saved order through 60%, fallback counts, held-out scores and concordance. Both arms start with nine random reviews and pay for 25 or 26 records. We pooled correct and comparable held-out pairs across folds before averaging over starts and partitions. The 150 trajectories reuse the same 62 participants.

The committee estimates how much fitted models disagree about observable event ordering. Both rules require six reviewed people with events and three distinct event times before attempting a committee. Each committee draws 20 bootstrap samples with replacement. A person drawn repeatedly contributes multiple rows. The stricter rule counts them once for eligibility while retaining repeated rows in the fitted likelihood. Rejected draws are never replaced. Fewer than 16 usable draws or insufficient common time support triggers coverage sampling, as does insufficient support before drawing. Fallback totals count reviews after the shared prefix through 60%. Different choices may change subsequent committee inputs.

This exploratory check isolates an implementation detail of the order policy on the original two pathway scores. It gives no independent validation or uncertainty interval, and cannot establish equivalence or label savings. See the [budget comparison](BUDGET.md) and [protocol](../docs/budget_protocol.md).
