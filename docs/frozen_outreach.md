# Step 23 · Outreach drafts for data holders

**Drafts only. Nothing has been sent.** Before sending, the investigator should:

1. Obtain a data-use and ethics determination from their institution. Some data holders will ask for one before replying in detail.
2. Fill in the bracketed fields. Do not add details about individual participants.
3. Decide how to share the [protocol](frozen_protocol.md), the [scoring kit](../scripts/frozen_score.py) and the [frozen model](../reports/frozen_model.json). The repository is private, so attach the three files or share them by a link you control.

Each draft offers two routes. The data holder can share a minimal outcome table under their terms. Alternatively they can run the kit themselves and return only the aggregate summary it prints. The second route keeps all participant-level data with them.

---

## 1. Brescia · GSE302239

**To:** corresponding author of [the 2025 Oral Oncology study](https://doi.org/10.1016/j.oraloncology.2025.107583)
**Subject:** Request: follow-up linkage for GSE302239 to test a frozen oral cancer ranking model

Dear Dr [surname],

I am [name], [role] at [institution]. I am working on an independent test of a simple model that ranks time to oral cancer from baseline lesion expression. The model was developed on the public GSE26549 cohort. It uses two Hallmark gene-set scores computed within each profile, so it can be applied to RNA sequencing data without refitting. The model and the analysis are frozen and published in a protocol before any outcome is seen.

Your GSE302239 series is one of very few with baseline lesion expression and documented later cancers. The public record does not link each sample to its follow-up. Would you consider either of the following?

- **Option A.** A table with one row per GEO sample: months from the excised baseline lesion to the first invasive oral squamous cell carcinoma, or to the last cancer-free visit, and a 0/1 event flag. A flag for prior oral cancer would also help us apply the eligibility rule. We would follow your data-use terms and acknowledge your group as you prefer.
- **Option B.** You run our scoring script on your data. It needs only Python and NumPy, and it returns aggregate counts and a concordance estimate with no per-patient output. We would report only that summary.

Your paper reports 15 cancers in the same area. Our protocol treats fewer than 20 events as descriptive only. If follow-up has continued since publication, the updated counts would make the test considerably more informative.

I have attached the protocol, the script and the frozen model file. I would be glad to answer any questions or adapt the request to your governance requirements.

With thanks,
[name, affiliation, contact]

---

## 2. Newcastle · GSE156208

**To:** corresponding author of [the GSE156208 study](https://researchonline.jcu.edu.au/68421/1/68421.pdf)
**Subject:** Request: time-to-transformation linkage for GSE156208

Dear Dr [surname],

I am [name] at [institution]. I am preparing a locked, independent test of a frozen two-gene-set model that ranks time to oral cancer from precursor lesion expression. Your study is valuable because it profiled transforming and non-transforming precursors and recorded follow-up times.

The GEO series gives transformation status but no linked durations. Would you be willing to share, for each of the 20 samples, the time from the profiled biopsy to transformation or last follow-up? Alternatively, could you run our NumPy-only scoring script locally and send back its aggregate summary? I would also be grateful for clarification of the timing of the precursor biopsy relative to diagnosis.

With 10 transformations, the result would be reported descriptively under our prespecified rules. It would still be useful as an independent check of direction. The protocol, script and frozen model file are attached.

With thanks,
[name, affiliation, contact]

---

## 3. GSE26549 custodians · development data

**To:** corresponding author of [the GSE26549 expression study](https://doi.org/10.1158/1940-6207.CAPR-10-0155)
**Subject:** Clarification on follow-up definitions in GSE26549

Dear Dr [surname],

I am [name] at [institution]. I have used the public GSE26549 data to develop a research model ranking time to oral cancer. Before reporting results, I want to confirm three points about the deposited data.

1. **Time origin.** Is "oral cancer-free survival time" measured from trial inclusion or from the baseline biopsy?
2. **Follow-up summary.** Among the 51 participants without cancer in the full series, the deposited durations give a median of 6.08 years. Table 1 of the paper lists 7.11 years. Is the difference due to a later data cut or a different convention?
3. **Participant identity.** Can each baseline array be taken as a distinct participant, and is any participant represented twice?

No new data are requested. Your answers would let me describe the development cohort accurately.

With thanks,
[name, affiliation, contact]

---

## Not approached in this step

- **Malaysia, EGAS00001005520.** Only two documented transformations among the twelve relevant records. Retain as a controlled-access lead.
- **Pooling Brescia and Newcastle.** Together they might exceed 20 events, but pooling across platforms and centres is not prespecified. It would need a protocol amendment before any outcome is received.
