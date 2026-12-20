# Data statement

[Release checklist](release_checklist.md) · [Sources and digests](../data/sources.tsv) · [Manuscript](../manuscript/manuscript.md)

This statement says what data the project uses, what the repository contains and what it deliberately leaves out. It is written for reviewers, journal editors and anyone deciding whether the repository can be made public.

## Sources

| Source | What is used | Terms |
|---|---|---|
| [GEO GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549) series matrix | Baseline expression for 62 participants, durations and cancer indicators deposited by the original investigators | Public, de-identified GEO deposit. Check the [GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) for the intended use before release. |
| [GEO GPL6244](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL6244) annotation | Probe-to-gene mapping | As above |
| [MSigDB Hallmark gene sets](https://www.gsea-msigdb.org/gsea/msigdb/), v2025.1 | Gene symbols of HALLMARK_E2F_TARGETS and HALLMARK_INFLAMMATORY_RESPONSE | [Creative Commons Attribution 4.0](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp), which covers MSigDB v2022.1 and later. Attribution is given below. |
| Published articles and supplements | Study design, case selection and the data dictionary | Cited in the [manuscript](../manuscript/manuscript.md#references). Not redistributed. |

Every download is pinned by SHA-256 in [data/sources.tsv](../data/sources.tsv) and re-fetched by `make fetch`. Raw downloads are not committed.

## What the repository contains

- **Code, locked protocols and configurations** for every step.
- **Aggregate results.** These are concordance summaries, contrasts and intervals, and counts of selected records. No table reports a score, prediction or outcome for an identifiable participant.
- **Synthetic run records** under `runs/` that the offline audits read. They come from generators, not from people. The allowed paths are listed in [scripts/check_release.py](../scripts/check_release.py).
- **The frozen model** in [reports/step23_model.json](../reports/step23_model.json). It holds two coefficients, the source mean and standard deviation of each feature, the cohort counts (62 participants, 21 events), the 19,036 gene symbols measured on the source platform and the symbols of the two Hallmark sets. It holds nothing about individual participants.

## What it deliberately leaves out

- Raw GEO downloads, local caches and environments.
- Real-data run ledgers. These contain row indices, review orders and held-out predictions for individual participants. This includes `runs/step8/source.json`, which holds per-participant source scores and is never committed.
- Any patient-level data in the demo, screenshots or correspondence.

`make release-check` enforces these rules on every tracked file. It also scans for local paths, email addresses, GEO sample identifiers and credential-like strings. The continuous checks run it on every push.

## Attribution

The Hallmark gene sets are from the Molecular Signatures Database: copyright Broad Institute, Inc., Massachusetts Institute of Technology, and Regents of the University of California, used under CC BY 4.0. Cite Liberzon A, et al. *Cell Syst.* 2015;1(6):417–425. doi:10.1016/j.cels.2015.12.004. The project restricts each set to genes measured on the source platform (194 of 200 and 193 of 200 symbols) and derives within-profile rank means from them.

The expression data are from Saintigny P, et al. *Cancer Prev Res.* 2011;4(2):218–229. doi:10.1158/1940-6207.CAPR-10-0155, deposited as GSE26549.

## Ethics

The analysis uses only public, de-identified data and recruits no one. An institutional determination for the intended use has not yet been recorded; see the [release checklist](release_checklist.md). Any external cohort would be scored by its data holder under their own approvals, returning aggregates only (see the [Step 23 protocol](step23_protocol.md)).
