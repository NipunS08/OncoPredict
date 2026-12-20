# Step 16 · Can we test on an independent oral precancer cohort?

**17 December 2026 · Public records captured 15 December 2026**  
[Audit output](step16_audit.json) · [Search and file hashes](../configs/step16_sources.json) · [Review decisions](../configs/step16_decisions.json) · [Original feasibility review](VALIDATION_READINESS.md)

**No new study cleared the requirements for an independent survival test.** The most useful new lead is a Malaysian study with public follow-up tables and controlled RNA sequencing. Its records let us check how specimens and outcomes were linked. They do not yet establish an analysable time to invasive oral cancer. No predictions, access applications, outreach or publication took place.

## What would count as validation?

For a person with a preinvasive oral biopsy, we need the time from a defensible origin to the first eligible invasive cancer, or the time to the last verified cancer-free observation. The index tissue, measurements, duration and event indicator must refer to the same individual. Two profiles from one person cannot stand in for two independent participants. The study also needs a compatible assay, a defensible comparison with the source population, and a way to check participant overlap.

We retained the [existing registry](../configs/cohort_roles.tsv) and [measurement rules](../configs/compatibility.json). The development population remains the 62 baseline participants in GSE26549. This search is a separate review of eligibility. The previous 13 external groups still have zero approved survival tests. Additional search hits and literature leads remain outside the registry.

## How far did the new search extend?

| Stage | Count | Unit and interpretation |
|---|---:|---|
| [Previous GEO search](geo_search.tsv) | 164 | Distinct series |
| Expanded search | 85 | Series returned by NCBI, including 53 previously seen |
| Additional accessions | 32 | Each received a recorded review decision |
| Combined coverage | **196** | Unique series across both searches. No assumption of distinct participants |
| New matrix header checks | 23 | 10 additional accessions and 13 selected from the earlier catalogue |
| Decisions in this update | 45 | 23 with a matrix check and 22 reviewed at summary level |

The [search file](../configs/step16_sources.json) contains the precise NCBI ESearch request, three summary batches, 23 series matrices and two published supplements. The query widened the vocabulary to include lichen planus, field cancerization and additional abbreviations. NCBI flagged five quoted phrases as unavailable in its phrase index. The [audit output](step16_audit.json) preserves those warnings. SuperSeries, component studies and unrelated tissue models appear among the hits. This was a targeted search with a dated set of results. Some files and papers were only partially accessible.

### How convincing were the apparent endpoints?

| Public record | What the source actually measures | Consequence |
|---|---|---|
| [GSE213346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213346) | A real follow-up field for 40 records, with 30 stable and 10 recalcitrant erosive lichen planus outcomes at one year | This answers a question about the course of inflammation. It cannot label future invasive cancer. |
| [GSE131567](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131567) | All 12 values in the time field describe fresh material | No elapsed follow-up is supplied by this field. |
| [GSE319719](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE319719) | Five fibrosis-associated and eight de novo carcinoma labels | The two labels distinguish cancer groups. Neither gives a baseline-to-event clock. |
| [GSE196296](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196296) | Three single-cell biopsies from one large lesion | Sampling different areas cannot establish the future fate of the sampled cells. |
| [GSE198811 and study methods](https://link.springer.com/article/10.1186/s12903-023-02911-5) | A microbiome assay with progression including severe dysplasia, carcinoma in situ or invasive carcinoma | Both the measurements and endpoint differ from our study. |
| [GSE101761](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE101761) | A wider follow-up study and eight deposited copy-number array records from two cancer patients | The study population cannot be used as the number of linked tissue mRNA profiles. |

## The new lead in Malaysia

[Gan et al.](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2022.954567/full) provide an [assay inventory](https://pmc-oa-opendata.s3.amazonaws.com/PMC9479061.1/Table_1.xlsx) and [clinical supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC9479061.1/Table_3.xlsx). We matched the two specimen identifiers exactly, preserving number and text types. This was an internal join between the authors’ own tables. We did not link names or identify people.

| Filter | Remaining specimens | What this does and does not establish |
|---|---:|---|
| Unique matched specimens in both tables | 127 | All matched. A distinct specimen need not be a distinct person. |
| Oral leukoplakia | 98 | Four specimens have a blank RNA assignment. |
| Main RNA experiment, including those also in the pilot | 31 | Excludes pilot-only specimens and blank assignments. |
| Known status and duration | **12** | Four moderate and eight severe dysplasias. The other 19 experiment specimens have unknown status. |
| Recorded progression to oral squamous cell carcinoma | **2** | Ten had no recorded progression over their observed period. These counts cannot estimate population incidence. |

The 12 durations range from 2 to 50 months. In all 12, they are within one month of the gap between diagnosis and last follow-up, using 30.4375 days per month as a consistency check. Neither a close match nor a positive status tells us whether the last visit coincided with the first cancer diagnosis. One specimen records prior oral cancer, two have unknown history and nine have no recorded history. Dropping uncertain histories cannot repair the missing event definition.

The [European Genome-phenome Archive](https://ega-archive.org/datasets/EGAD00001007970) lists controlled access and 10 samples. Its description totals 56 specimens. We cannot infer which libraries could be obtained or match them to the twelve records with follow-up. The [literature note](../docs/step16_new_leads.md) describes the discrepancy, the other repositories checked and why reanalysis of GSE26549 cannot add independent cases.

## What changed for previously screened studies?

- [Brescia, Newcastle and Taiwan](../docs/step16_tissue.md) now have a stronger source trail. We inspected all three Brescia supplements. They provide curves and hazard ratios. Newcastle's thesis supplies grouped durations. Taiwan's follow-up bands agree with 17 positive and 22 negative patient codes. None identifies the necessary durations per eligible specimen.
- [Spatial studies](../docs/step16_spatial.md) now have a plausible interpretation of two discovery group codes and more precise eligibility criteria for the Toronto study. Agreement with an abstract's median cannot define an event, substitute for a code dictionary or establish assay compatibility.
- [Taiwan status-only protocol](../docs/status_only_protocol.md) remains a distinct exploratory design. It still needs the index biopsy, expression preprocessing and review questions resolved. No status labels were repurposed as times.

## Reproduce and decide

1. Run `make step16-verify` to check the 29 pinned files offline, the [header checks](../src/oncopredict/step16.py), the [typed supplement linkage](../src/oncopredict/step16_linkage.py), the stored aggregate output and the unchanged permission rules. `make step16` regenerates the aggregate output.
2. A new workspace can use `make step16-fetch` to fetch missing public inputs if those precise versions are still available. The tool stops on a changed checksum. Search services can return a new ordering or new studies. Preserve the dated result and review a changed release separately.
3. The code checks structure and arithmetic. The [screening decisions](../configs/step16_decisions.json) and interpretation of the literature require scientific review. Detailed workbooks and metadata stay outside the web demonstration.

**Reopen survival evaluation** only when a release establishes index timing, patient identity within the study, event and censor definitions, expression linkage and adequate measurement overlap. Freeze the transfer and uncertainty procedures before scoring. Two documented cancers alone would give very little information about differences between review policies. Meanwhile, [Step 17](STEP17.md) examines what the existing simulated comparisons can already tell us.
