# Step 20 · First transfer feasibility check

**Decision on GenomicSuperSignature — retain as a candidate for a technical rehearsal.** The public training list makes a preliminary study-level check feasible. We resolved 533 of 536 study IDs to distinct BioProjects. Neither OncoPredict project ID was among those 533. Three remain unresolved, and a match on participant identity cannot be excluded even for distinct projects. This screen establishes no performance result.

[Project crosswalk](foundation_projects.tsv) · [Metadata audit](foundation_screen.json) · [Screening code](../src/oncopredict/foundation_metadata.py) · [Cohort permissions](../configs/cohort_roles.tsv) · [Step 19](HYBRID.md)

## Why consider this representation?

The [source benchmark](reproduction.md) uses joint-RMA bulk microarrays from oral biopsies. A single-cell encoder would require an unsupported assumption that a tissue average represents one cell. The [existing transfer review](../docs/status.md#eligibility-for-learned-transfer) documents this mismatch and the large MultiPLIER archive.

[GenomicSuperSignature](https://www.nature.com/articles/s41467-022-31411-3) aggregates principal-component loadings from 44,890 RNA-sequencing profiles across 536 studies into replicable axes of variation (RAVs). Its authors include an [application to a colorectal cancer microarray compendium](https://shbrief.github.io/GenomicSuperSignaturePaper/articles/CRC/CRC_Subtyping.html). This provides a reason to test cross-platform projection. It does not establish compatibility with oral lesions or improve the evidence for prediction.

The [maintainers' model page](https://shbrief.github.io/GenomicSuperSignature/) lists a C2 model. A header-only request to the [public object](https://storage.googleapis.com/genomic_super_signature/RAVmodel_C2.rds) returned HTTP 200, 499,247,941 bytes and generation `1621314779767841`. No weights were downloaded, deserialized or run. The training list describes the published 536-study version. Verify that the specific object contains the same records before using it.

## How the overlap check works

1. Read the [pinned study manifest](https://github.com/shbrief/GenomicSuperSignature/blob/ec8cbf9cb69bc65418c0377cbec154a530eeddab/inst/extdata/studyMeta.tsv.gz) following the [authors' training-data instructions](https://shbrief.github.io/GenomicSuperSignaturePaper/articles/training_datasets/available_samples.html). Of 6,457 listed studies, 536 had `RAVmodel_536` set to true. Their prefixes were SRP (488), ERP (46) and DRP (2).
2. Query the [European Nucleotide Archive study index](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/advanced-search.html) for the two accession fields in ten batches. Retain missing rows in the crosswalk. Use the public project XML to check both target identities and eight studies flagged by a broad title search.
3. Compare mapped project identifiers and known secondary study identifiers. The [source project](https://www.ebi.ac.uk/ena/browser/api/xml/PRJNA136631) links GSE26549 to PRJNA136631. Its record supplied no secondary study identifier. The [Taiwan project](https://www.ebi.ac.uk/ena/browser/api/xml/PRJNA1307543) links GSE305747 to PRJNA1307543 and SRP610919. The latter secondary identifier was absent from all 536 manifest rows.
4. Three studies had no mapping in the batch response. Individual ENA lookups timed out. Additional NCBI searches did not supply a confirmed BioProject mapping. Retain all three as unknown. The manifest describes ERP023082 as breast cancer cell lines, SRP014320 as an ENCODE study linked to [GSE33480](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33480), and SRP077921 as pancreatic cancer cell lines. A title is insufficient to resolve project or participant identity.

### Manual review of the flagged project descriptions

The exploratory title search covered oral and head-and-neck terms, premalignancy, squamous disease, selected treatment terms and the two GEO accessions. Its exact expression is in the screening code. It can miss relevant records with generic titles. The following project descriptions help prioritize further checks.

| Public project | Relevant distinction |
|---|---|
| [SRP033248](https://www.ebi.ac.uk/ena/browser/api/xml/SRP033248) | MicroRNA study of prognosis after oral squamous cell carcinoma. |
| [SRP071758](https://www.ebi.ac.uk/ena/browser/api/xml/SRP071758) and [SRP071760](https://www.ebi.ac.uk/ena/browser/api/xml/SRP071760) | Airway studies of bronchial premalignancy. |
| [SRP078156](https://www.ebi.ac.uk/ena/browser/api/xml/SRP078156) | Taiwanese oral carcinoma sequencing, PRJNA327548. Distinct from the Taiwan candidate's BioProject. The geographic and disease overlap calls for a donor provenance check before any future external evaluation. |
| [SRP078505](https://www.ebi.ac.uk/ena/browser/api/xml/SRP078505) | Tumour-derived cell lines from one person. |
| [SRP123604](https://www.ebi.ac.uk/ena/browser/api/xml/SRP123604) | Adenomas in inherited cancer syndromes. |
| [SRP144003](https://www.ebi.ac.uk/ena/browser/api/xml/SRP144003) | Sorted cell populations from head-and-neck tumours and melanomas. |
| [SRP186685](https://www.ebi.ac.uk/ena/browser/api/xml/SRP186685) | Head-and-neck cancer cell lines. |

No source cohort was identified in those descriptions. Different accessions can represent the same people, and archived training metadata can differ from a released model. The [Taiwan cohort restrictions](FOLLOWUP_AUDIT.md) stay in force. No expression profiles, participant labels or clinical predictions were used here.

## Next experiment and decision conditions

- [ ] Verify model terms, checkpoint contents, a file digest and the embedded study list against this crosswalk. Resolve the three unmatched records where possible. Track potential participant reuse separately.
- [ ] Reproduce the package's scoring on a documented public example. The [package manual](https://bioc.r-universe.dev/GenomicSuperSignature/doc/manual.html) describes gene-symbol input and score rescaling. Inspect both the input transformation and post-projection scaling. Any cohort-dependent statistics must be estimated inside each training fold. Verify that replacing held-out profiles cannot change a training feature or prediction rule.
- [ ] Check measured gene coverage and duplicate handling against the [19,036-symbol source representation](../docs/model_card.md) and the [11,879-gene sensitivity list](COMPATIBILITY.md) before consulting outcomes. Quantify missing loading mass per axis. Prespecify how to handle missing genes and an unacceptable reconstruction error.
- [ ] For an eligible representation, predefine two features and compare them with the two pathway scores, two training-fold principal components and two matched random projections. Keep Cox, the same participant splits and review budgets fixed. Treat any reanalysis of the original 62 participants as exploratory. If the checkpoint or processing cannot be validated, restrict the exercise to public examples or simulated data.

## Reproduce the screen

`make foundation-screen-verify` compares the local mapping and summary with the cached metadata. From a fresh workspace, `make foundation-screen-fetch` retrieves only missing public metadata and verifies the exports. `make foundation-screen` rebuilds both tables from cached inputs. The source manifest is pinned to its revision and SHA-256 digest. The summary records XML hashes and the crosswalk preserves the normalized identifier pairs. Upstream records can change over time. Review differences before updating the evidence.
