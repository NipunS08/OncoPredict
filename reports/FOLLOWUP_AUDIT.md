# Step 2 · What the public follow-up records support

**Decision on 14 December 2026.** Keep the 62 baseline participants and 21 recorded cancers from [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549) as the only development cohort. **No new cohort satisfies the original time-to-cancer validation requirements.** Reserve Taiwan for a separate, conditional test of observed transformation status. Keep the spatial and UK outcomes isolated for review. No external messages, requests for data, clinical predictions, model fitting or changes to the original experiment were made in this step.

[Step 1 search](COHORT_SEARCH.md) · [Cohort assignments](../configs/cohort_roles.tsv) · [Original study results](RESULTS.md) · [Follow-up checks](../src/oncopredict/followup.py) · [Spatial checks](../src/oncopredict/spatial_followup.py)

**Subsequent work.** [Step 3](COMPATIBILITY.md) fixed the shared reference and measured its effect on the original source study. The external scoring restrictions remain in place.

## What changed since Step 1

| Evidence recovered | What it lets us do | What remains unknown |
|---|---|---|
| 392 sample annotations matched by GEO and BioSample accessions across six studies | Reconcile the published sample identifiers and look for follow-up variables beyond the series tables. | The underlying repositories largely mirror GEO. Matching entries are a consistency check, not independent observations. |
| Taiwan, 160 runs matched to 40 libraries and 39 patient codes | Count the same positive patient once and preserve the two specimen positions as a group. | The index specimen and exact follow-up for each person. |
| Two spatial data objects, 50 first-dysplasia patient keys with a numeric time field | Preserve one internally consistent time value per qualifying key for a potential separate study. | What each outcome code means, including the time origin, definition of the event and how censoring was handled. |
| UK, 122 published chart labels linked provisionally to expression columns | Check that the chart reproduces both published event totals. | Independent adjudication of the manual transcription, exact numeric times and a compatible assay. |

Counts in different rows must not be added. The study units differ, and overlap between related cohorts has not been ruled out. In this report “verified time and event” requires a documented duration from an eligible index specimen or trial origin, an interpretable event or censoring indicator and a defensible link to the same person.

## Taiwan is the leading status-only candidate

The [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305747), [BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1307543), [SRA study](https://www.ncbi.nlm.nih.gov/sra?term=SRP610919) and [European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/view/PRJNA1307543) agree on all 40 library links. Each library has four sequencing runs. Patient code, specimen number, tissue and transformation flag matched across GEO, BioSample and SRA. All 40 BioSample collection dates read “missing”. Even an available collection date would not establish a cancer date or last follow-up.

| Counting rule | Units | Transformation recorded | None recorded |
|---|---:|---:|---:|
| Tissue profiles, including a repeat | 40 | 18 | 22 |
| Distinct patient codes | 39 | 17 | 22 |
| Only people with one profile, for a potential sensitivity analysis | 38 | 16 | 22 |

The repeated code has two positive profiles and the same tissue description. Specimen numbering alone does not establish which came first. We retained both positions in one record. The 38-person row shows what omitting the unresolved pair would cost. It is not the final study population.

[Chen et al.](https://doi.org/10.1038/s41416-026-03486-y) report separate tissue and saliva cohorts. The 749 people used for the saliva analysis cannot be treated as tissue RNA profiles. [Supplementary Table S1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41416-026-03486-y/MediaObjects/41416_2026_3486_MOESM1_ESM.doc) confirms 17 progressing and 22 nonprogressing patients. Twenty-one of the 22 nonprogressors have more than five years of follow-up in the grouped table. It does not identify which person had shorter follow-up. The GEO design leaves the year cutoff unspecified. No duration or horizon-specific negative label was inferred from those groups.

### Two risks to resolve before scoring

**Label leakage.** The first character of the patient code and the first character of the library name each determine observed status perfectly in this release. The metadata appear in two consecutive outcome blocks. The title also describes the outcome. Using prefixes, patient IDs, filenames, accession numbers, raw column positions or order as features could make a classifier appear accurate without learning biology. The local review table uses study-specific hashed keys and keeps column positions solely for joining. These hashes remain linkable. Keep all keys and outcomes in a separate evaluator, use independent random ordering for acquisition and tie-breaking, and provide the model only explicitly approved molecular values. A future test should verify invariance to simultaneous reordering and arbitrary relabelling of sample identifiers.

**Measurement quality.** The [deposited log₂ FPKM table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305747/suppl/) contains 295,871 missing entries. Every library has at least one value below −100. We use −100 as a diagnostic flag only. No values were clipped, repaired or imputed.

| Genes shared with the source | Expression rows including duplicate names | Missing cells in those rows | Values below −100 | Symbols with a fully finite row in all 40 profiles |
|---|---:|---:|---:|---:|
| E2F targets | 206 | 529 | 0 | 188 of 200 |
| Inflammatory response | 207 | 1,034 | 0 | 150 of 200 |

The very negative values fall outside these pathway rows. They can still affect ranks because the original model ranks genes against a much larger reference set. Only 11,879 of the original 19,036 symbols had finite measurements for every Taiwan library under the Step 1 rule. Passing the 140-gene pathway threshold does not make the microarray and RNA-sequencing ranks equivalent.

**Conditional fallback.** A future status-only experiment could ask whether a source-trained ranking separates patients with recorded transformation from patients without recorded transformation over the available observation period. Before opening target scores, resolve the index rule, preprocessing, exclusion policy, assay mapping and permitted use. Prespecify a patient-level AUROC with uncertainty. Different lengths of follow-up limit its meaning. This would be a new cross-assay experiment. It cannot validate a three-year risk, the original survival concordance or a percentage reduction in label needs.

## New lead in the spatial data

[GSE351967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE351967) has public [discovery and validation H5AD objects](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE351nnn/GSE351967/suppl/). Their internal observation metadata have more information than the GEO series tables. We read selected byte ranges for the gene index and four annotation fields. No expression matrix was used to fit or score patients.

The audit grouped cells by `patient_id` within release, required a single `P_LP_NP` value, retained only the explicit `first_dys` category of `first_last_dys_cancer`, then required one finite positive `years_until_event_update` value across that person's retained cells. It discarded cancer tissue, later dysplasia and missing visit categories. No later specimen was substituted for a missing index biopsy.

| Public object | Cell records | Patient keys | With first dysplasia | Raw codes at that visit | E2F / inflammatory genes also present in source |
|---|---:|---:|---:|---|---:|
| Discovery | 1,977,302 | 32 | 29 | P 16, LP 7, NP 6 | 13 / 46 |
| Validation | 704,118 | 21 | 21 | P 9, NP 12 | 13 / 45 |

The discovery file lacks an explicit first-dysplasia record for three NP keys. The numeric donor keys do not intersect between files, but separate numbering schemes cannot prove cohort independence. The audit found 50 usable **field values**, with no conversion to adjudicated cancer or censoring times. The available descriptions did not establish how to interpret LP, how the clock ends for NP, or whether the first profiled dysplasia coincides with the clinical time origin. Both panels fail the 140-gene requirement for each pathway. The word “validation” in a filename refers to the depositing study. The model has not been externally validated here.

## Other leads investigated

| Cohort | Evidence and decision |
|---|---|
| [Newcastle GSE156208](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156208) | 20 BioSample records, 10 transforming and 10 non-transforming according to GEO and the [paper](https://researchonline.jcu.edu.au/68421/1/68421.pdf). The researchers measured durations but no linked public numeric key was verified. The precursor biopsy description conflicts with the GEO source-name field. Keep separate from the later UK panel. |
| [UK NanoString panel](https://zenodo.org/records/4643470) | The [study](https://doi.org/10.1038/s41416-021-01411-z) and [Supplementary Figure 2](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41416-021-01411-z/MediaObjects/41416_2021_1411_MOESM1_ESM.docx) support a provisional manual status transcription. We matched the chart’s sample labels to header suffixes within each cohort, checked flag colours against the graphic and confirmed **20/56** and **23/66** events. This is a same-figure consistency check. No exact durations were digitized. Only 9 E2F and 2 inflammatory genes were present. The [accepted manuscript](https://doi.org/10.25405/ncl.34426482), [related conference item](https://doi.org/10.25405/ncl.34385490) and [earlier RNA study](https://doi.org/10.25405/ncl.34410492) did not yield a numeric table. The [thesis record](https://theses.newcastle.ac.uk/jspui/handle/10443/4595) did not provide a verifiable full text in this review. |
| [Brescia GSE302239](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302239) | The [institutional manuscript, pp. 2–3](https://iris.unibs.it/retrieve/503f2741-d2f7-4956-a69a-e5ce5a4ddd98/1-s2.0-S1368837525004129-main.pdf#page=3) reports 15 cancers in the same area and 22 recurrences of a potentially malignant disorder among 66 participants. Eleven had a history of oral cancer and seven had carcinoma in situ. Exact duration links were missing in the checked public records. The [publisher's supplemental downloads](https://www.sciencedirect.com/science/article/pii/S1368837525004129) returned HTTP 403 in this review. Their full contents remain unverified. |
| [Toronto GSE347584](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE347nnn/GSE347584/suppl/) | 160 BioSample records are regions. The [paper](https://pubmed.ncbi.nlm.nih.gov/42808889/) reports 24 matched progressors and 23 nonprogressors. In the released QC-passing records, 37 baseline dysplasia keys include 14 with later carcinoma material. A missing tumour specimen cannot identify a censored case. No patient-time key was verified. |
| [GSE227919](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE227nnn/GSE227919/suppl/) and [GSE202048](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202048/suppl/) | 66 and 40 BioSample records respectively yielded no duration and event pair. The former has three recorded carcinomas and 24 missing progression labels among 39 precursor records. The latter has duplicate expression headers and current histology only. |

**Search boundary.** These are findings from the public records checked. Unavailable supplements, corrected releases or additional studies could change them. No emails, contact forms or controlled-access applications were used.

## Reproduce and inspect

The [source manifest](../configs/followup_sources.tsv) records 10 public inputs including six BioSample exports. The [byte-range manifest](../configs/spatial_ranges.tsv) covers 41 verified ranges of the two large H5AD objects, roughly 51 MiB in total. It contains offsets, source sizes and SHA-256 hashes. GEO download paths are in [the spatial reader](../src/oncopredict/spatial_followup.py). No complete multi-gigabyte file is required.

- This workspace has the inputs. Run `make followup` to repeat both checks offline and `make test lint` to run the tests.
- On a fresh checkout, run `make setup` followed by `make followup-fetch`. The HDF5 reader uses an isolated h5py 3.16.0 installation, leaving the original benchmark environment and lockfile unchanged. Live repositories can change record metadata, export ordering or checksums. The downloader stops on unexpected bytes. Review changes before replacing a snapshot.
- `runs/followup/audit.json` and `runs/followup/spatial.json` contain aggregate counts. `runs/followup/taiwan_groups.csv` is an indexed review ledger, with position 1 referring to the first expression column after the eight annotation columns. Its time field is intentionally blank. `runs/followup/spatial_fields_unadjudicated.csv` holds the raw study codes and numeric field for manual review.
- The optional `data/followup/uk_figure_review.csv` is a private, manually curated derivative of the published figure. A fresh checkout without it reports the review as absent. The code verifies its checksum, every column match and the aggregate totals. Recreating that table would require a separate figure transcription and verification.
- Keep all row-level files under `data/` and `runs/` private. Nothing in those tables should be passed directly to a model, made available through the demo or sent externally.

## Next decision

The [offline data questions](../docs/followup_questions.md) preserve what a future research supervisor would need to clarify. No communication has been initiated.

**Step 3 can proceed as a source-only compatibility study.** Freeze the transformation-status question separately, define a common-gene rank reference without looking at target performance, and quantify the effect of restricting GSE26549 to that reference. Keep all external predictions unopened until index timing and measurement handling are defensible. The [original protocol](../docs/protocol.md) remains in force for the 62-person study.
