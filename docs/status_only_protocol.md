# Conditional evaluation of recorded transformation in GSE305747

**14 December 2026 · Design only · No external scores.** This local specification defines a separate question for a possible later study. It was written with knowledge of published counts, the [follow-up audit](../reports/FOLLOWUP_AUDIT.md) and the [source-only compatibility results](../reports/COMPATIBILITY.md). It is exploratory. The counts and the availability of measurements in Taiwan informed the design. The source benchmark retains its [own protocol](protocol.md).

## Question and unit of analysis

Among people in the [Taiwan tissue cohort](https://doi.org/10.1038/s41416-026-03486-y) with a documented pre-transformation index specimen, does a ranking learned from the 62 baseline participants in [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549) tend to put people with a recorded transformation ahead of those without one over available follow-up?

Use **one person, one input, one score**. The published groups total 17 with transformation and 22 without. Different observation periods mean a person without a recorded event could still develop cancer. No fixed-year label, survival time, absolute risk, sensitivity threshold or treatment recommendation follows from this comparison. Even a strong result would address one full-review model alone. Evidence for saving reviews requires an independent experiment on the review strategies.

## Eligibility decisions before any scoring

- [ ] Verify the tissue, inclusion criteria, endpoint definition, direction of coding, and that the sampled lesion precedes the recorded event. Check for prior or concurrent cancer and overlap with source participants. Document any differences in treatment or follow-up. Exclude saliva, established cancer tissue and post-event samples.
- [ ] Verify the earliest eligible index tissue from documentation independent of outcomes and model values. Keep repeated specimens in the same group. Use a single identified index library. If the two records for one person cannot be ordered or distinguished, omit the entire ambiguous group and report the resulting denominator. Avoid assigning chronology from the numerical suffix. If timing is unclear for the cohort as a whole, stop.
- [ ] Resolve whether the deposited log₂ FPKM measurements, missing entries and unusually negative values support the frozen transformation. Document cross-platform limitations and permitted use. If corrected data or a different assay rule is necessary, version the change before evaluation and repeat the source analysis.
- [ ] Record a checksum for the final input, inclusion list, index rule, source model and evaluation script. Lock the outcome-blind mapping before opening any model scores. Keep the identity map and observed outcomes in a separate evaluator. Confirm both outcome groups remain represented.

These checks remain open. The current [cohort assignments](../configs/cohort_roles.tsv) and [runtime settings](../configs/compatibility.json) keep external outcome use and prediction disabled. An offline design document makes no change to those settings.

## Fixed approach if the checks are resolved

1. Use the exact [shared reference](compatibility_protocol.md) with SHA-256 `38a982dd1533df6c2570145d2c3855cc5f0fde11e29b63eed93140bb0bbb2cfd`. Keep all 11,879 symbols and the 188 E2F and 150 inflammatory members. Reject a missing required measurement. Fit the two-feature, Efron ridge Cox model once using **all 62 eligible source participants**, standardizing with the source mean and population standard deviation. Keep the event-averaged penalty at 1. A failed fit ends the evaluation. Use the linear predictor, with larger values indicating an earlier source event.
2. Apply that transformation and the source scaling without re-estimation. No assessment of target status may influence feature selection, scaling, model fitting, sign, cutoffs, patient inclusion or the choice of score. No identifiers, ordering, source of referral, textual annotation or encoded status may enter the predictor. Demonstrate invariance to name replacements and column permutations after realignment. Final predictions would be private and joined to statuses only by the evaluator.
3. Use a single patient-level **AUROC**. For scores $s_i$ among $n_+$ participants with a recorded transformation and $s_j$ among $n_-$ without one, compute

   $$A = \frac{1}{n_+ n_-}\sum_{i\in +}\sum_{j\in -}\left[\mathbf{1}(s_i>s_j)+\tfrac12\mathbf{1}(s_i=s_j)\right].$$

   Count ties as half, retain the prespecified direction even below 0.5, and state eligible patients, exclusions, class counts and ties. With 17 and 22 patients, the 374 possible pairs share participants. They are not 374 independent observations.
4. For a **conditional** 95% interval, resample target people with replacement separately within each observed status, preserving both counts. Recompute AUROC in 10,000 draws with NumPy `default_rng(305747)`. Report the 2.5th and 97.5th percentiles. This describes target sampling variability conditional on a fixed source model, class counts and the chosen reference. It omits source fitting uncertainty, possible follow-up bias and uncertainty about assay comparability. Do not refit or tune after seeing this result.
5. Report aggregate results even if rankings reverse or uncertainty is wide. If adequate dated follow-up becomes available, design the survival test separately before looking at scores. Do not reinterpret a status-only result as validation of concordance over time.

The [Step 3 report](../reports/COMPATIBILITY.md) records the analysis that actually ran. No target model has been fitted or applied as part of this design.
