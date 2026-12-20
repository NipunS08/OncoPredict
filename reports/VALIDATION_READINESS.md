# Step 5 · Is independent survival validation possible?

**Blocked. None of the 13 external groups has a verified patient-level time and event pair linked to an eligible baseline measurement.** The [cohort assignments](../configs/cohort_roles.tsv) include two partitions of GSE351967. The groups have different units and may overlap, so adding their sample counts would overstate the evidence.

Only the 62 baseline participants in GSE26549 contribute to development. The 24 later biopsies belong to the same study and remain outside the baseline design. In [Step 4](BUDGET.md), the 60%-review strategy differed from full review by +0.0024 concordance, with an exploratory interval from −0.0585 to +0.0360. Repeating that comparison on the same participants cannot establish generalization.

## Where the evidence falls short

| Candidate | What is known | What the survival question needs |
|---|---|---|
| Taiwan, GSE305747 | 40 tissue libraries represent 39 patient codes. The [shared expression analysis](COMPATIBILITY.md) established a common 11,879-gene reference. | A documented baseline specimen for each person, including resolution of the repeat, and times to cancer or last observation. The [separate status-only design](../docs/status_only_protocol.md) addresses a different endpoint and remains unexecuted. |
| Brescia, GSE302239, and Newcastle, GSE156208 | The studies report later cancers. Brescia distinguishes 15 transformations from 22 recurrences of a potentially malignant disorder. | Link each eligible specimen to its own event indicator and elapsed time. Verify tissue timing, eligibility and prior cancer history. A group median cannot supply individual follow-up. |
| Spatial, targeted and other cohorts | Some records contain numeric times, provisional status labels or multiple regions per person. Others measure a different assay or a concurrent disease stage. | Resolve the event coding, starting point and censoring, retain one independent unit per patient, and verify assay compatibility. See the [follow-up audit](FOLLOWUP_AUDIT.md) and [cohort search](COHORT_SEARCH.md). |

## What would change the decision?

An independent cohort must have a documented pre-event index, a comparable assay, a defined time origin and a reliable patient-level link to cancer or last event-free observation. Verify cohort independence and freeze the transfer procedure before evaluation. Testing a frozen full-review model would address ranking on new people. A claim about saving reviews would also require an independent comparison of review strategies at matched costs.

The [rehearsal](VALIDATION_REHEARSAL.md) can test the evaluation procedure without scoring a real external participant. The [readiness check](../src/oncopredict/readiness.py) reads only the cohort assignments and [compatibility settings](../configs/compatibility.json). It verifies the current restrictions and stops if a permission is missing, unknown or broadened. It cannot independently verify the underlying clinical records.

Run `PYTHONPATH=src .venv/bin/python -m oncopredict.readiness`. A successful check reports `blocked` and zero eligible external groups. No external training, outcome access or predictions are enabled.
