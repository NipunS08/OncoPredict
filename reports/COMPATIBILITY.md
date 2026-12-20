# Step 3 · How much does the gene list change OncoPredict?

**14 December 2026 · Internal analysis complete · External validation remains open**

We can now calculate the same two molecular features on the two deposited assays using a fixed list of **11,879 genes**. On the original 62 participants, switching gene lists changed full-review concordance from **0.7011 to 0.7078**. The paired 95% interval for the change spans **−0.0238 to +0.0394**. This sample leaves room for either a loss or a gain.

**The biggest practical change was whom the model chose to review.** At 40% of the budget, each training fold allowed 17 records. On average, the old and new selection rules agreed on about 14 of them. At 60% and 80%, they also never selected exactly the same group in any of the 150 matched comparisons. Small changes in the features can alter individual choices even when the average ranking performance looks similar.

**Decision.** Keep the original analysis as the benchmark. Use the shared list as a fixed sensitivity analysis in Step 4 and measure selection stability alongside performance. No Taiwan outcomes entered this experiment and no Taiwan participant received a model prediction. There is no demonstrated improvement, equivalence, label saving or clinical use.

[Step 2 evidence](FOLLOWUP_AUDIT.md) · [Step 3 protocol](../docs/compatibility_protocol.md) · [Configuration](../configs/compatibility.json) · [Original results](RESULTS.md) · [Possible future status study](../docs/status_only_protocol.md)

## What was compared

| Input | Role | Boundary |
|---|---|---|
| [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549) and [GPL6244](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244) | The original 62 baseline microarrays, with 21 recorded oral cancers and 41 censored observations. | Only this cohort supplied follow-up data, model fits and test scores. Excluded all 24 later biopsies. |
| [GSE305747 tissue expression](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305747/suppl/) | 25,275 deposited RNA-sequencing rows and 40 libraries from 39 people. Determine shared measurements and calculate aggregate feature summaries. | No clinical join. One person supplied two profiles. Both count in the technical check, so the 40 libraries cannot be treated as independent people. |
| [MSigDB Hallmarks, 2025.1.Hs](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/) | E2F targets and inflammatory response, originally 200 genes each. | Fixed pathway membership. Neither gene weights nor a new gene signature were learned from Taiwan. |

The [source study](https://doi.org/10.1158/1940-6207.CAPR-10-0155) enriched its sample for later cancer and the deposited arrays were processed jointly. Our analysis inherits those limitations. The [Taiwan study](https://doi.org/10.1038/s41416-026-03486-y) provides transformation status with incomplete person-level timing. It cannot currently test the same time-to-event question.

### Build the reference once

1. Map the array probes using the existing annotation rules. Drop ambiguous mappings and aggregate multiple probes for a gene by the median within a specimen. For RNA sequencing use exact gene symbols and the within-library median of finite deposited log₂ FPKM entries. Accept only the documented `NA` marker for missing measurements. Reject unexpected columns or nonfinite numeric tokens.
2. Keep a symbol only if it is present on the array and has a finite value in every tissue library after aggregation. That leaves 11,879 of 19,036 source symbols (62.4%). The shared sets retain 188/200 E2F genes (94%) and 150/200 inflammatory genes (75%). Both clear the 70% and 20-member thresholds. Retaining a gene on both platforms does not establish that they measure it identically.
3. Rank the $p$ included genes separately within each specimen, using average ranks for ties. For pathway $S$, compute

   $$z_S=\frac{1}{|S|}\sum_{g\in S}\left(\frac{r_g-1}{p-1}-\frac12\right).$$

   A score above zero means that the pathway genes rank above the middle on average. Removing background genes can change $r_g$ even if every member of $S$ is retained. Each specimen contributes exactly two numbers. There is no pooled normalization or imputation across studies.
4. Freeze the ordered symbols and memberships. Reject a subsequent input missing a required symbol or value. The reference is **informed by availability in Taiwan**. A future comparison there would be conditional on this choice. A completely independent test would need another cohort kept outside the design process.

The common reference SHA-256 is `38a982dd1533df6c2570145d2c3855cc5f0fde11e29b63eed93140bb0bbb2cfd`. The [preprocessing code](../src/oncopredict/shared_genes.py) reconstructs it from the pinned inputs. Library headers are checked for uniqueness, then discarded. Some original names and positions reveal outcome status. Replacing all 40 library names and reversing the columns in memory reproduced the same reference and all five source feature matrices exactly.

## What happened in the original cohort

Full review means every training participant's follow-up is available. Test participants stay held out. Concordance $C$ measures how often the model ranks the earlier observed event higher in a comparable pair. The earlier time must be a recorded cancer and strictly precede the other participant's observed time. Tied predictions count as half. A value of 0.5 corresponds to chance ordering.

Both policies start from the same random 20%. Random selection continues along the initial shuffle. Coverage greedily adds the profile that most improves how well the reviewed records represent the training pool in the two-feature space. Every reviewed record costs one, including censored records. The assays are assumed to exist for everyone.

### Separate the effect of missing pathway genes from changing the ranking background

For each policy, $A=0.25C_{40}+0.50C_{60}+0.25C_{80}$ summarizes the middle of the learning curve. The last column is coverage $A$ minus random $A$. All five variants passed the pathway requirements. Values are rounded after computing differences.

| Variant | Genes ranked | E2F / inflammatory | Full-review C | Random A | Coverage A | Difference |
|---|---:|---:|---:|---:|---:|---:|
| Original | 19,036 | 194 / 193 | 0.7011 | 0.6801 | 0.6994 | +0.0193 |
| Shared members on original background | 19,036 | 188 / 150 | 0.6961 | 0.6755 | 0.6939 | +0.0184 |
| **Shared reference** | **11,879** | **188 / 150** | **0.7078** | **0.6833** | **0.7043** | **+0.0211** |
| Exclude any symbol with a value below −100 | 11,877 | 188 / 150 | 0.7078 | 0.6832 | 0.7037 | +0.0205 |
| Exclude any repeated RNA-seq symbol | 11,764 | 186 / 148 | 0.7085 | 0.6845 | 0.7039 | +0.0194 |

Keeping the original background but dropping pathway members lowered the full-review point estimate by 0.0049. Ranking only the shared genes then raised it by 0.0116 relative to the membership-only run. These two effects partly offset each other. The last two rows test sensitivity to the handling of very negative or duplicate measurements. The −100 flag has no assumed biological meaning. Neither filter was used to select the reference.

### The shared-reference learning curve

| Review budget | Records per training fold | Random C | Coverage C | Random constant fits / 150 | Coverage constant fits / 150 | Mean overlap of original and shared coverage sets |
|---|---:|---:|---:|---:|---:|---:|
| 5% | 3 | 0.5031 | 0.5031 | 148 | 148 | 100% |
| 10% | 5 | 0.5189 | 0.5189 | 122 | 122 | 100% |
| 20% | 9 | 0.5935 | 0.5935 | 46 | 46 | 100% |
| 40% | 17 | 0.6663 | 0.7001 | 2 | 1 | 83.1% |
| 60% | 25–26 | 0.6844 | 0.7070 | 0 | 0 | 83.6% |
| 80% | 33–34 | 0.6980 | 0.7031 | 0 | 0 | 89.3% |
| 100% | 41–42 | 0.7078 | 0.7078 | 0 | 0 | 100% |

The three earliest budgets share the same random prefix by design. At 5%, 148/150 fits per policy lacked three distinct reviewed events. These folds receive tied predictions and remain in the evaluation. At 100% the policies have identical information. The closeness of 60% coverage and 100% review in this table alone cannot justify a claim that 40% of reviews can be saved.

The source pathway scores were highly correlated with the original scores by Spearman rank correlation (E2F 0.9885, inflammation 0.9938). For the last column we measured $|S_\mathrm{old}\cap S_\mathrm{shared}|/k$ for matched sets of $k$ records and averaged over folds and starts. At each of the three middle budgets, **0/150** matched sets were identical. The unchanged random orders and held-out patients isolate the role of the altered features. The 150 comparisons reuse the same people.

### Uncertainty in the contrasts

| Quantity | Estimate | Exploratory 95% paired bootstrap interval |
|---|---:|---:|
| Original full-review C | 0.7011 | 0.4793 to 0.8022 |
| Shared full-review C | 0.7078 | 0.4882 to 0.8068 |
| **Change in full-review C** | **+0.0067** | **−0.0238 to +0.0394** |
| Original coverage minus random A | +0.0193 | −0.0237 to +0.0500 |
| Shared coverage minus random A | +0.0211 | −0.0210 to +0.0518 |
| **Change in the coverage advantage** | **+0.0018** | **−0.0180 to +0.0194** |

Use the paired intervals on the changes to compare gene lists. Each change is shared minus original within the same patient draw. The point estimate for the shared coverage advantage exceeds the original provisional +0.02 target, but its interval includes zero. The prespecified original comparison remains unchanged.

The [experiment](../src/oncopredict/compatibility.py) used ten event-stratified three-fold partitions and five matched starts per fold. The ridge Cox fit retains the original event-averaged penalty of 1 and Efron ties. Scaling uses the source training pool only. The evaluator pools comparable pairs within each partition and start before averaging. All ten partitions had usable pairs. No grade, filename, identifier or column position was a model feature.

All **1,000 of 1,000** bootstrap attempts were usable, with a mean of 39.464 distinct source participants per draw. Each draw resamples 62 people with replacement, keeps copies on the same side of a split, charges once per distinct reviewed person and weights the fit and pair counts by multiplicity. The reference stays fixed. The intervals use the 2.5th and 97.5th percentiles. Resampling reuses the same study, changes the number of distinct people available to fit the model, and cannot resolve bias from selection, array processing, assay differences or missing follow-up.

## Do the two studies look alike on these features?

| Unlabelled feature | Source mean | Taiwan library mean | Offset in source standard deviations | Taiwan libraries outside source range |
|---|---:|---:|---:|---:|
| E2F targets | 0.1232 | 0.1012 | −0.722 | 3/40 |
| Inflammatory response | −0.0166 | 0.0031 | +0.434 | 0/40 |

The offset is the difference in means divided by the source standard deviation using divisor 62. The comparison is descriptive. Platform, measurement limits, tissue composition, population and sampling differences could all contribute. The 40 libraries were used only for availability and technical diagnostics. There was no target distribution correction or target performance comparison.

## Reproduce or verify offline

After `make setup` on a fresh checkout, run `make compatibility-fetch` to obtain any missing files and check all four inputs. On a prepared machine use the following commands from the project root.

```sh
make test lint
make compatibility WORKERS=5
make compatibility-verify
```

The full run includes verification. The last command can also check existing results without repeating all 1,000 draws. The [verifier](../src/oncopredict/compatibility_verify.py) checks fingerprints, regenerates the reference, refits all five point experiments, checks their logs byte for byte, checks the draw identities and interval arithmetic, and refits three bootstrap draws. The [tests](../tests/test_compatibility.py) cover missing measurements, tied ranks, duplicated genes, header leakage, changed patient sets, target permissions and corrupted summaries.

- `runs/compatibility/reference.json` contains the ordered gene lists. `points.json` and `study.json` contain estimates and fingerprints. `bootstrap.json` contains the paired resamples. Keep these files and the five individual-level ledgers local.
- The original predictions matched the earlier primary ledger byte for byte. The distinct-person counts, event counts and original coverage differences matched every earlier bootstrap draw. A separate count of comparable pairs from all 10,500 saved checkpoints reproduced the curves.
- A second complete run reproduced all nine Step 3 output files byte for byte in this environment, including every bootstrap record. The prior run artifacts and demo data also retained their checksums.
- No external messages, data submissions, website changes or clinical predictions were made.

## Next decision

**Subsequent work.** The [Step 4 budget comparison](BUDGET.md) has now run. No strategy could rule out a loss of more than 0.020 concordance points. The original recommendation follows.

**Proceed with development and simulation work only.** Compare random review, coverage, farthest-first selection and the order heuristic under matched starts and review budgets. Evaluate the paired difference between 60% and 100% review, including sensitivity to the gene list and treatment of too few events. Choose the tolerance for an acceptable loss independently of these observed results. The [status-only design](../docs/status_only_protocol.md) defines a separate possible future experiment. Its eligibility and assay checks remain open.
