# Step 6 · Recount of the saved study predictions

**14 December 2026 · Automated internal check · Independent human reproduction pending**

The [standalone recount](../scripts/recount_study.py) reproduced all 56 mean concordance values from 8,400 saved checkpoints across the two gene lists. It also reproduced the paired differences and interval endpoints below to an absolute tolerance of 0.000000000001 before rounding. The check uses the same participants, stored predictions and bootstrap results as the original analysis.

## Main comparisons

| Gene list | Comparison | Difference | Exploratory 95% percentile interval |
|---|---|---:|---:|
| Original | Coverage minus random across 40–80% | +0.019258 | −0.023674 to +0.049989 |
| Original | Coverage minus random at 60% | +0.020606 | −0.028267 to +0.061963 |
| Shared | Coverage minus random across 40–80% | +0.021066 | −0.020980 to +0.051827 |
| Shared | Coverage minus random at 60% | +0.022647 | −0.024349 to +0.065246 |

### At 60% review versus full review

Full-review concordance was 0.701072 on the original gene list and 0.707781 on the shared list. Each difference below subtracts the corresponding full score. Both lists were evaluated on the same 62 baseline participants from [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549).

| Gene list | Method | C at 60% | Difference | Exploratory 95% percentile interval | Paired draws |
|---|---|---:|---:|---:|---:|
| Original | Random | 0.682846 | −0.018226 | −0.074496 to +0.019632 | 1,000 |
| Original | Coverage | 0.703452 | +0.002380 | −0.058524 to +0.035990 | 1,000 |
| Original | Farthest-first | 0.709057 | +0.007985 | −0.060981 to +0.047897 | 1,000 |
| Original | Order and coverage | 0.699283 | −0.001789 | −0.067943 to +0.039732 | 250 |
| Shared | Random | 0.684363 | −0.023418 | −0.074604 to +0.014764 | 1,000 |
| Shared | Coverage | 0.707010 | −0.000771 | −0.056239 to +0.028163 | 1,000 |
| Shared | Farthest-first | 0.712861 | +0.005080 | −0.051623 to +0.044451 | 1,000 |
| Shared | Order and coverage | 0.705882 | −0.001899 | −0.060927 to +0.030292 | 250 |

Every interval above includes zero. None of the 60% comparisons rules out a loss larger than the provisional 0.020 tolerance. The arithmetic agrees with the [original results](RESULTS.md), [gene reference analysis](COMPATIBILITY.md) and [budget study](BUDGET.md).

## How the check works

1. Verify the pinned GEO file by SHA-256. Parse the biopsy timing, observed years and event status directly from the compressed series metadata in accession order. Check that the expression header contains the same unique samples. Among 86 records with 35 events, 62 were baseline records with 21 events. The 24 later biopsies are excluded.
2. For each of the 1,200 trajectories, confirm disjoint training and test indices, one appearance in the holdout per partition and start, the same nine initial reviews, event counts, review costs, tied scores for failed fits and identical full-review scores within a reference and fold. Check the earlier primary, adaptive and shared-reference ledgers for agreement on their overlapping policies.
3. Enumerate every unordered pair in each held-out fold. Keep pairs where the earlier observation ends in cancer and the other time is strictly later. Give two integer credits for a correct ordering, one for a tie and zero otherwise. Sum across folds, divide by twice the number of comparable pairs, then average the ten partitions and five starts. Each partition had 278–289 comparable pairs. These pairs share participants.
4. Weight the differences at 40%, 60% and 80% by ¼, ½ and ¼. Check each saved draw against the prior runs for matching draw order, distinct participant and event counts, integrated contrast and full score. Use the first 250 draws for the order heuristic. Compute each paired difference before sorting, then linearly interpolate the 2.5th and 97.5th percentiles. Check the shifts between the reference lists within draw.

## Repeat locally

After the benchmark, shared-reference and budget runs are present, run these commands from the project root.

```sh
.venv/bin/python -I -S scripts/recount_study.py
.venv/bin/python -m pytest -q tests/test_recount_study.py
```

The first command uses Python 3.11 or newer with isolated mode and site initialization disabled. It relies on the standard library alone, prints aggregate results and exits with a nonzero status on a mismatch. The [synthetic tests](../tests/test_recount_study.py) check timing, tied and censored observations, percentile interpolation, pairing and malformed ledgers.

## Scope of the evidence

The recount recomputes concordance from existing predictions and intervals from saved per-draw statistics. It does not regenerate the random splits, refit risk models, recompute expression features or establish that the recorded observation process is unbiased. Because it shares the original files and workspace, it cannot replace external reproduction, specialist assessment, or testing in independent participants. The [statistical review](STATISTICAL_REVIEW.md) discusses the uncertainty and [validation readiness](VALIDATION_READINESS.md) documents the missing evidence. No external patient outcomes were accessed for this check.
