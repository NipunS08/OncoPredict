# Step 20 · Evidence, scoring and reproduction

[Decision and results](../reports/FOUNDATION.md) · [Original screen](../reports/FOUNDATION_SCREEN.md) · [Input URLs and SHA-256](../configs/foundation_sources.json) · [Stage 1 rules](foundation_protocol.md) · [Simulation design](foundation_rehearsal.md) · [Follow-up design](foundation_offset.md)

## What was transferred?

[Oh et al., Nature Communications 13, 3695 (2022)](https://doi.org/10.1038/s41467-022-31411-3) describe GenomicSuperSignature. The [maintainers](https://shbrief.github.io/GenomicSuperSignature/) describe combining similar principal component loadings across 536 bulk studies covering 44,890 RNA sequencing profiles. The resulting replicable axes of variation (RAVs) are directions in expression space. A loading is the coefficient of one gene in a direction. These coefficients were learned without training on OncoPredict's follow-up endpoint. We tested their numerical use as a representation. The [authors' colorectal microarray application](https://shbrief.github.io/GenomicSuperSignaturePaper/articles/CRC/CRC_Subtyping.html) motivates a platform check but cannot certify compatibility with this oral biopsy platform.

The [package release table](https://github.com/shbrief/GenomicSuperSignature/blob/bbda3fc8d970446d32e220dd44053f8ff54a372c/inst/extdata/availableRAVmodel.csv) marks `RAVmodel_C2`, the candidate in the original screen, as **beta**. We used `refinebioRseq_RAVmodel_C2_20220115`, the C2 entry marked latest at the pinned revision, with internal version 1.1.1. The [model loader](https://github.com/shbrief/GenomicSuperSignature/blob/bbda3fc8d970446d32e220dd44053f8ff54a372c/R/getModel.R) specifies the public storage bucket. We pinned [generation 1646769943723076](https://storage.googleapis.com/genomic_super_signature/refinebioRseq_RAVmodel_C2_20220115.rds?generation=1646769943723076). The object has 499,115,831 bytes. Its SHA-256 is `f48e7f965131dcd523df623d82d4cc53acadfa33d1e426e9d09814fad66395bf`. The initial download also matched the storage service's MD5, `2aefa86b184d9c43b6e2e793d81833a2`.

We checked the S4 class, version, C2 v7.1 annotation, assay name, finite loadings, unique gene names and ordered axes. All 536 unique training study IDs in the model matched the [pinned manifest](https://github.com/shbrief/GenomicSuperSignature/blob/ec8cbf9cb69bc65418c0377cbec154a530eeddab/inst/extdata/studyMeta.tsv.gz) membership. The package's 20 example columns agreed with the corresponding full columns within absolute tolerance 10⁻⁸.

**Use boundaries.** The [package metadata](https://github.com/shbrief/GenomicSuperSignature/blob/bbda3fc8d970446d32e220dd44053f8ff54a372c/DESCRIPTION) lists Artistic-2.0 for the software. We did not establish a separate blanket redistribution licence for the model and embedded annotations. The [MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) describe attribution and collection-specific conditions. C2 is the annotation of this checkpoint. OncoPredict separately uses the [MSigDB Hallmarks](https://doi.org/10.1016/j.cels.2015.12.004) E2F targets and inflammatory response from the [pinned 2025.1 human release](../data/sources.tsv). No C2 gene set contents were used to select axes. Keep model files, test profiles and gene lists local. The outputs here contain aggregate diagnostics and simulation results. Check permissions separately before redistribution or deployment.

## Which additional studies could be linked?

Retain the [533 original mappings](../reports/foundation_projects.tsv) unchanged. [Supplementary evidence](../src/oncopredict/foundation_sources.py) adds two. All endpoints and hashes are in the [download manifest](../configs/foundation_sources.json).

| Previously unmatched study | Decision | Evidence |
|---|---|---|
| SRP077921 | PRJNA327834 | [GSE84023](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84023) links both accessions directly in its series relations. |
| SRP014320 | PRJNA30709 | [GSE33480](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33480) links the study. [NCBI SRA search](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=SRP014320&retmax=100&retmode=json) returned 24 UIDs. Every direct `sra_bioproject` link returned UID 30709, mapped to [PRJNA30709](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA30709). We excluded broader `sra_bioproject_all` associations. |
| ERP023082 | Unresolved | [E-MTAB-4801](https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-4801) has a matching title but explicitly identifies ERP113092. A shared title cannot link these two accessions. |

No mapped study matched PRJNA136631 or PRJNA1307543. The first screen's flagged-project review still applies. Public study accession checks cannot exclude duplicate donors. This work gives no authorization to evaluate GSE305747 or another external cohort.

## Reproducing the package calculation

See the [reference implementation](https://github.com/shbrief/GenomicSuperSignature/blob/bbda3fc8d970446d32e220dd44053f8ff54a372c/R/calculateScore.R), [unit tests](https://github.com/shbrief/GenomicSuperSignature/blob/bbda3fc8d970446d32e220dd44053f8ff54a372c/tests/testthat/test-calculateScore.R) and [local implementation](../src/oncopredict/foundation_model.py). We parsed the vendor's [miniature model](https://github.com/shbrief/GenomicSuperSignature/blob/bbda3fc8d970446d32e220dd44053f8ff54a372c/data/miniRAVmodel.RData) and [example profiles](https://github.com/shbrief/GenomicSuperSignature/blob/bbda3fc8d970446d32e220dd44053f8ff54a372c/data/miniTCGA.rda) as data. The Python port was checked against published test values. We did not run an R interpreter or verify every package function.

For complete profiles represented as rows of X and matched loading columns W, let μ be the training column means of X. The centered score matrix is `S = (X − 1μᵀ) W`.

- The default divides each S column by its sample standard deviation with denominator `n − 1`. The alternative first divides each matched W column by its Euclidean length. The public example's first output under the two methods rounded to −0.7251 and −30.8220, respectively.
- We use exact top-level gene symbols. The vendor filters genes with nonfinite values. This port rejects incomplete assays. All checked example inputs were finite. For [GPL6244](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244) the [established mapping](../src/oncopredict/cohort.py) drops unnamed or ambiguous probes and represents each unique symbol once. The platform check needs only probe IDs and annotation. It uses zero expression rows. The existing baseline design's median collapse would apply to multiple probes per gene if evaluation were eligible.
- On public examples, masking 7,030 matched rows to 6,686 retained 95.1% of rows already present in the example. The median and maximum errors over its 20 axes were 0.01235 and 0.04929 standardized units. This is a small change on an already restricted example. It says little about weights missing from the full 13,934-row model.
- For simulations we precompute row-wise products only. The identity `(X − 1μᵀ)W = XW − 1(μᵀW)` permits training-only centering after multiplication. On independent noise, the largest standardized discrepancy was below 10⁻⁸. Replacing a held-out profile preserved the learned training coordinates and the other held-out coordinates. The automated fixtures also check the resulting Cox predictions.
- Each fold uses the same unlabeled training pool for feature scaling and dimensionality reduction. Only paid records supply follow-up to the Cox fit. In the first experiment, the coverage selector uses the original training Hallmark distances for every representation. All comparisons verify exact equality of purchased IDs across representations during replay.

## Reproduce locally

The [standard-library audit](../scripts/audit_foundation.py) needs only the repository's small exports and design files. It does not require a checkpoint, biological download or optional dependency. It checks the counts, reference contrasts, denominators, ordering, budget boundaries and intervals. Only the full replay verifies the transformations and actual review IDs.

| Command | Operation |
|---|---|
| `make foundation-audit` | Recount 55,000 aggregate rows, 4,764 loading losses, 210 curve points and 17 paired comparisons offline. |
| `make setup` then `make fetch` | Create the locked Python 3.12 environment and verify the original inputs if absent. |
| `make compatibility-fetch` then `make compatibility` | Only if `runs/compatibility/reference.json` is missing, reproduce the earlier Step 3 reference in its original workflow. Step 20 reads just its digest-checked symbol list. |
| `make foundation-env` | Add rdata 1.0.0 and xarray 2025.12.0 under the ignored project cache. The core environment and lockfile stay unchanged. |
| `make foundation-fetch` | Retrieve missing, pinned public metadata, checkpoint and examples. Fail on changed evidence. The full model download alone is about 499 MB. |
| `make foundation-check` | Verify the evidence, match the package checks, calculate missing loading fractions and run a perturbation test. No survival model is fitted. |
| `make foundation WORKERS=4` | Rebuild both simulated experiments, figures, tables and the aggregate audit. Use fewer workers if memory is tight. No GPU or R installation required. |
| `make foundation-verify WORKERS=4` | Repeat the computation, compare every exported data file and figure byte for byte, then rerun the audit. |
| `make foundation-report` | Rebuild the numeric summaries and SVGs from the saved aggregate counts only. The narrative is maintained separately. |

The core arrays include about 531 MB of double-precision loadings before parsing overhead. Allow several GB of available memory. The reader uses a version-specific streaming XDR interface and never executes serialized R code. The checks stop on input drift. A fresh upstream response can have different bytes even when a database record looks unchanged. Review the source evidence before changing any digest. A different numerical library may produce small deviations. Preserve the original results and investigate any discrepancy. If importing the CSVs with pandas, set `keep_default_na=False` because `null` is the literal name of the no-signal setting.
