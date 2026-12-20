# Choosing which follow-up records to review when training an oral cancer risk ranking: a locked, reproducible feasibility study with inconclusive results

**Draft manuscript · 20 December 2026 · Not submitted**

[Author names, affiliations and corresponding author to be added by the authors.]

**Article type.** Methods and feasibility study (secondary analysis of public data, with simulation studies).

**Reporting guideline.** TRIPOD+AI [1], where applicable. See the [item-by-item checklist](tripod_ai_checklist.md).

---

## Abstract

**Background.** Models that rank people with oral potentially malignant disorders by time to oral cancer need follow-up outcomes, and retrieving each outcome has a cost. When baseline gene expression is already available for a whole cohort, a research team could choose which follow-up records to review. We asked whether such a choice can train a model that ranks future cancers about as well as one trained on every record.

**Methods.** We used 62 baseline biopsies with 21 recorded oral cancers from a gene expression study nested in a randomized prevention trial (GEO GSE26549). A ridge Cox model used two fixed Hallmark pathway scores. Each reviewed record cost one unit whether or not it showed a cancer. Selection by molecular coverage of the training pool was compared with random review at equal cost. The comparison used 150 paired trajectories over ten event-stratified three-fold partitions and held-out Harrell concordance. The prespecified estimand weighted concordance at 40%, 60% and 80% review. Uncertainty came from 1,000 paired bootstrap draws that repeated selection and fitting. A later analysis compared 60% review with full review. We then ran a series of locked simulation studies of more elaborate selectors and models, froze the full-review model for external testing and audited reproducibility from a fresh copy of the repository.

**Results.** Coverage reached a weighted concordance of 0.6994 against 0.6801 for random review, a paired difference of +0.0193 (exploratory 95% interval −0.0237 to +0.0500). At 60% review, coverage differed from full review by +0.0024 (−0.0585 to +0.0360). Changing the gene reference changed the 60% coverage set in all 150 matched runs. In none of nine locked method comparisons did a new selector or model beat its simple reference by the planned margin. At 38 of 62 reviews, 4,905 of 9,600 matched simulated comparisons selected identical review sets. Simulation showed that an external test needs about 40–60 observed cancers for a 95% interval half-width near 0.10. A fresh clone reproduced every real-data result value.

**Conclusions.** The data are compatible with a useful benefit and with a meaningful loss from choosing records, so no saving in reviews can be claimed. The study contributes a locked, audited workflow, a frozen model with an aggregate-only scoring kit and a sample-size target for the independent cohort that this question now requires.

---

## 1. Introduction

Oral leukoplakia and related oral potentially malignant disorders progress to oral squamous cell carcinoma in a minority of patients. Ranking patients by expected time to cancer could guide surveillance intensity. Baseline gene expression from lesion biopsies carries prognostic information about this transformation [2]. A model trained to rank time to cancer, however, needs each training participant's outcome: a dated cancer or the date of last cancer-free follow-up. In retrospective cohorts that outcome often sits in clinical records that must be located, abstracted and verified one by one.

This creates a design question that differs from the usual sample-size problem. Expression may already be measured for everyone in a cohort while follow-up records are costly. Active learning and data subset selection study how to choose which examples to label [3, 4]. Coverage-based "core-set" selection picks examples that best represent the unlabelled pool [4], and active learning has been adapted to censored survival regression [5]. These ideas promise label savings. They are rarely tested with the small samples, censoring and event scarcity typical of oral premalignancy cohorts, and rarely against strong simple references.

We therefore asked a narrow question. **With expression available for the whole training pool and one unit of cost per reviewed record, can choosing which records to review train a model that ranks future oral cancers about as well as one trained on every record?** We report one prespecified real-data comparison, a smaller-budget analysis, a series of locked simulation studies and preparation for an external test. The findings are inconclusive, and we report them as a methods and feasibility study. All protocols, settings, aggregate outputs and audit scripts are in the accompanying repository.

## 2. Methods

### 2.1 Data source and participants

The parent trial randomized 167 people with oral premalignant lesions to 13-cis retinoic acid or retinyl palmitate with or without beta-carotene, of whom 162 remained eligible [6]. In the nested expression study, 153 frozen specimens were available and 12 failed RNA quality checks [2]. The investigators profiled all 35 remaining participants who developed oral cancer and a random 51 of the 106 others, which enriched the sample for events. The deposited series, GSE26549, contains 86 Affymetrix arrays.

We used the 62 baseline biopsies, from 40 participants with hyperplasia and 22 with dysplasia, which include 21 recorded oral cancers and 41 censored follow-ups. The 24 month-three biopsies never entered model training. Each participant contributes one array. No separate participant crosswalk exists, so identity rests on the published design and unique specimen labels.

### 2.2 Outcome and cost model

For participant *i* we observe *Y*ᵢ = min(*T*ᵢ, *A*ᵢ) and an event indicator δᵢ, where *T*ᵢ is the time to a recorded oral cancer and *A*ᵢ the end of observation. Durations are the deposited years from trial inclusion. The parent trial counted squamous cell carcinoma anywhere in the oral cavity, so the endpoint does not establish that the sampled lesion itself transformed.

Expression is available for every member of a training pool. Reviewing one participant's follow-up record costs one unit, whether it reveals a cancer or a censored follow-up. Held-out participants are never charged.

### 2.3 Features and model

Probe clusters mapping uniquely to a gene symbol were collapsed by their median. Within each specimen, the 19,036 genes were ranked using midranks. Each rank *r* was rescaled to (*r* − 1)/(*G* − 1) − ½ for *G* genes. The two features are the mean rescaled rank over measurable genes in the MSigDB Hallmark E2F targets (194 of 200 genes) and inflammatory response (193 of 200) sets [7]. Features were standardized with the mean and population standard deviation of the unlabelled training pool.

With *D* observed cancers among the reviewed set *L*, ridge Cox regression [8] minimized −ℓ_Efron(β | *L*)/*D* + ‖β‖²/2, with Efron's method for tied event times [9]. A larger linear score ranks a person earlier. The model gives no calibrated individual probability. If fewer than three distinct reviewed participants had events, or a fit failed, all held-out scores were tied and the result was kept.

### 2.4 Selection policies

All policies begin with the same first nine records of a shuffled order. Random review continues the shuffled order. Coverage adds the record that most increases

*F*(*L*) = (1/|*U*|) Σ_{*i*∈*U*} max_{*j*∈*L*} exp(−‖*z*ᵢ − *z*ⱼ‖² / 2*d*²),

where *U* is the training pool, *z* the standardized features and *d* the median positive pairwise distance. This is the facility-location objective used in data subset selection [3]. Exploratory policies included farthest-first selection, grade-weighted coverage and a committee rule that adds estimated disagreement about event ordering to coverage. That rule falls back to coverage when reviewed event support is inadequate.

### 2.5 Evaluation design

The protocol and configuration were written before the first held-out comparison but after cohort counts and annotation yields had been inspected. There was no public preregistration.

1. **Partitions.** Ten event-stratified three-fold partitions with five paired starting orders per training fold gave 150 trajectories per policy on the same 62 participants.
2. **Budgets.** Fits were made at 5%, 10%, 20%, 40%, 60%, 80% and 100% of the training pool, rounded up: 3, 5, 9, 17, 25–26, 33–34 and 41–42 records.
3. **Concordance.** Within each held-out fold, a pair is comparable when δᵢ = 1 and *Y*ᵢ < *Y*ⱼ. It earns 1 if *s*ᵢ > *s*ⱼ, ½ for tied scores and 0 otherwise [10]. Credits and comparable pairs were summed over the three folds before division and then averaged over partitions and starts. Each partition had 278–289 comparable pairs.
4. **Primary estimand.** For each policy *A* = (*C*₄₀ + 2*C*₆₀ + *C*₈₀)/4. The primary contrast was *A*_coverage − *A*_random, with a provisional target of +0.020.
5. **Uncertainty.** Each of 1,000 bootstrap draws sampled 62 participants with replacement and gave every policy the same draw. Copies of a participant stayed in one fold and were charged once. Scaling, coverage, fitting and test pairs were weighted by multiplicity. Selection and fitting were repeated in every draw. Giving both policies the same draw preserves the correlation between their concordances [11]. Percentile intervals of the paired differences are reported without multiplicity adjustment and are exploratory.

A separate signal check permuted paired times and event indicators 999 times, rebuilding the partitions each time, to ask whether the full-review model ranks better than chance.

### 2.6 Smaller budget against full review

A later protocol, written after the learning curves had been inspected, compared each policy at 60% review with full review. It asked whether the lower end of each paired interval lay above illustrative losses of 0.010, 0.020 or 0.030; the project plan had suggested 0.020 without independent endorsement. It used two gene references. The second reference restricted the universe to 11,879 genes shared with an external platform, which supplied only gene availability.

### 2.7 Simulation studies

A series of later studies (Steps 7–21 in the repository) tested interval behaviour and more elaborate methods on generated data. Each study fixed its protocol and settings by SHA-256 digest in version control before its outcome run. Each also has an independent standard-library script that recounts its reported numbers from exported aggregate tables. Designs followed recommended practice for simulation studies [12], and Monte Carlo intervals are simultaneous within a study where stated. The studies compared:

- interval methods for retrained and frozen models (Step 7);
- a new rule that targets uncertainty about the order of two people's event times (Step 8);
- self-supervised pretraining against principal component analysis, following a published bulk expression benchmark [13] (Steps 9–10);
- adaptive, outcome-aware selectors (Steps 11–15);
- a decomposition of why policy differences were small (Step 17);
- ranking losses and neural survival models against linear Cox (Steps 18–19);
- and a pretrained bulk expression representation [14] against fixed pathway scores (Steps 20–21).

### 2.8 Frozen model and external test planning

We froze the full-review model fitted to all 62 participants under a locked protocol. A standalone scoring kit that needs only Python and NumPy applies it to a data holder's expression table. Because the features are within-profile ranks, the score does not change under any monotone transform of a profile. The kit refuses altered model files, malformed outcomes and gene coverage below prespecified minimums. It returns only aggregate counts, Harrell concordance and a 2,000-draw bootstrap interval. The protocol fixed 20 observed events as the minimum for any conclusion. We simulated the precision of Harrell concordance at 10–80 events, with an event fraction of 0.35 and true concordance targets of 0.60, 0.65 and 0.70, in 4,000 replicates per cell. This follows the simulation approach to external validation sample size of Riley et al. [15].

### 2.9 Reproducibility audit

A fresh clone of the repository, with no local caches or ledgers, was installed from its lockfile (Python 3.12). It then ran the test suite and every offline audit and re-downloaded the public inputs against pinned SHA-256 digests. It reran the real-data analyses, and each output was compared field by field with the original ledgers. A claims check recomputes 29 headline numbers in the repository's summaries from their source tables and requires each rendered sentence verbatim. Continuous integration on Linux reruns the tests, audits, claims check and frozen-model reproduction on every change.

### 2.10 Ethics and data

The study used only publicly deposited, de-identified data. No new participants were recruited and no individual-level predictions are reported. [Institutional determination to be added by the authors.]

## 3. Results

### 3.1 Learning curves

Small budgets rarely supported a fit. At three and five reviews, 98.7% and 81.3% of fits failed, so those budgets describe feasibility only (Table 1). From 40% review onward almost every fit succeeded, and all policies converge at full review by construction.

**Table 1. Held-out concordance by review budget, mean over 150 paired trajectories.**

| Budget | Reviews | Random | Coverage | Difference | Reviewed events, random / coverage | Failed fits |
|---|---:|---:|---:|---:|---:|---:|
| 5% | 3 | 0.5031 | 0.5031 | +0.0000 | 1.10 / 1.10 | 98.7% |
| 10% | 5 | 0.5187 | 0.5187 | +0.0000 | 1.73 / 1.73 | 81.3% |
| 20% | 9 | 0.5910 | 0.5910 | +0.0000 | 3.09 / 3.09 | 30.7% |
| 40% | 17 | 0.6620 | 0.6892 | +0.0273 | 5.75 / 5.67 | 1.3% / 0.7% |
| 60% | 25–26 | 0.6828 | 0.7035 | +0.0206 | 8.46 / 8.65 | 0% |
| 80% | 33–34 | 0.6929 | 0.7015 | +0.0086 | 11.21 / 11.83 | 0% |
| 100% | 41–42 | 0.7011 | 0.7011 | +0.0000 | 14.00 / 14.00 | 0% |

The first three budgets share the common starting prefix, so the policies coincide there.

### 3.2 Primary comparison

Coverage reached a weighted concordance of **0.6994** against **0.6801** for random review. The paired difference was **+0.0193**, with an exploratory 95% interval of **−0.0237 to +0.0500**. The point estimate fell just short of the provisional +0.020 target, and the interval includes zero. All 1,000 draws could be scored. They averaged 39.5 distinct participants (range 31–49) and 13.4 distinct events, so each draw posed a smaller selection problem than the original cohort.

Two stability analyses describe variability of the procedure rather than sampling uncertainty. Averaging over starts, 8 of 10 partitions favoured coverage. Deleting each participant in turn and rebuilding the whole contrast gave 62 of 62 positive estimates, from +0.0114 to +0.0450. In the separate signal check, the full-review concordance of 0.7011 was met or exceeded by 5 of 999 permutations.

### 3.3 Smaller budget against full review

At 60% review coverage scored **0.7035** against **0.7011** for full review, a difference of **+0.0024 (−0.0585 to +0.0360)** (Table 2). The lower limit corresponds to losing almost six correctly ordered pairs per 100 comparable pairs. No policy on either gene reference cleared any of the three illustrative loss thresholds (Figure 1). The full-review model's own concordance interval ran from 0.4793 to 0.8022.

**Table 2. Paired contrasts on the original gene reference.**

| Comparison | First | Comparator | Difference | Exploratory 95% interval |
|---|---:|---:|---:|---:|
| Coverage minus random, weighted 40–80% | 0.6994 | 0.6801 | +0.0193 | −0.0237 to +0.0500 |
| Coverage minus random, 60% | 0.7035 | 0.6828 | +0.0206 | −0.0283 to +0.0620 |
| Coverage at 60% minus full review | 0.7035 | 0.7011 | +0.0024 | −0.0585 to +0.0360 |
| Farthest-first minus coverage, 60% | 0.7091 | 0.7035 | +0.0056 | −0.0350 to +0.0449 |
| Order committee minus coverage, 60% | 0.6993 | 0.7035 | −0.0042 | −0.0174 to +0.0096 |

![Figure 1. Paired differences between 60% and full review for four policies on two gene references. Every interval includes zero and extends below −0.030, the largest illustrative loss.](../reports/budget_intervals.svg)

**Figure 1.** Paired differences between 60% review and full review for four selection policies on two gene references, with exploratory 95% intervals. Every interval includes zero and extends below −0.030.

The committee rule fell back to coverage in 1,240 of 2,450 selections after the common prefix through 60% review.

### 3.4 Who gets selected

Restricting the universe to 11,879 shared genes changed full-review concordance from 0.7011 to 0.7078 (paired interval −0.0238 to +0.0394). At 60% review the two references led coverage to select different sets in all 150 paired runs, with mean overlap 83.6%, or 74.6% beyond the forced prefix. Mean performance barely moved while the identity of the reviewed participants changed. In exploratory comparisons at full review, two training-derived principal components reached 0.730 and the E2F score alone 0.711.

### 3.5 Locked simulation studies

None of the more elaborate approaches beat its simple reference by the planned margin (Table 3). Interval methods behaved as intended under the generators tested. Across 20 fresh training pools at a test size of 120, mean interval inclusion was 96.45%. Simple references survived throughout: coverage or feature-only selection, linear ridge Cox and fixed Hallmark scores.

**Table 3. Prespecified criteria and outcomes. Rows after the first two use generated data only.**

| Study | Prespecified criterion | Outcome |
|---|---|---|
| Primary (real data) | Coverage minus random, weighted 40–80%, target +0.020 | +0.0193 (−0.0237 to +0.0500); not reached |
| Smaller budget (real data) | 60% against full review, losses of 0.010, 0.020 and 0.030 | +0.0024 (−0.0585 to +0.0360); no threshold cleared |
| Step 8 | New ordering rule minus coverage, heavy censoring | +0.00372 (−0.00065 to +0.00810); not established |
| Step 11 | Two budget decision thresholds | Both unresolved |
| Step 12 | Adaptive over feature-only selection, +0.005 target, eight conditions | Simultaneous upper bound below +0.005 in all eight |
| Step 15 | Blend over pooling and feature-only, +0.005 target | Gain over pooling +0.00002 (−0.00027 to +0.00031); both upper limits below +0.005 |
| Step 18 | Ranking loss over linear Cox, +0.005 target | −0.00097 (−0.00170 to −0.00025); Cox retained |
| Step 19 | Frozen neural hybrid over linear Cox | −0.00053 (−0.00098 to −0.00008); Cox retained |
| Step 20 | Platform criteria for a pretrained representation | 861 of 4,764 axes passed against 2,382 required; stopped before outcomes |
| Step 21 | Four margins in two settings for centred representation axes | 0 of 2 settings qualified |
| Step 23 | At least 20 events for any external conclusion | Fixed; 40–60 needed for useful precision |

Intervals are 95% Monte Carlo or bootstrap intervals. They are simultaneous within a study where its protocol specified this, and never across studies. Self-supervised pretraining did not help either: PCA beat a masked autoencoder by 0.02023 on average across the learning curve (Steps 9–10).

**Why the differences were small.** At 38 of 62 reviews, 4,905 of 9,600 matched simulated comparisons selected identical review sets (Step 17). When most of the pool must be reviewed, different policies largely buy the same records. Contrasts are then confined to the remaining sets, and expected gains shrink accordingly.

### 3.6 Frozen model and precision for an external test

The frozen model's standardized coefficients were +0.2790 for E2F targets and +0.0555 for inflammatory response. Its weights on raw rank means were +11.2294 and +1.4755. The kit's independent feature calculation reproduced the source pipeline to within 10⁻¹².

Precision depended mainly on the number of observed events (Table 4). At the protocol minimum of 20 events, the 95% half-width was 0.147 for a concordance near 0.64. The protocol had anticipated about 0.10, so that expectation was wrong; the minimum was kept as locked. A half-width of 0.10 or less needed about 40 events at a concordance near 0.70 and about 60 at 0.59–0.64.

**Table 4. Simulated 95% half-width of Harrell concordance, event fraction 0.35.**

| Observed events | Participants | C ≈ 0.59 | C ≈ 0.64 | C ≈ 0.70 |
|---:|---:|---:|---:|---:|
| 10 | 29 | 0.221 | 0.211 | 0.198 |
| 15 | 43 | 0.177 | 0.170 | 0.158 |
| 20 | 57 | 0.149 | 0.147 | 0.132 |
| 30 | 86 | 0.119 | 0.115 | 0.104 |
| 40 | 114 | 0.103 | 0.102 | 0.090 |
| 60 | 171 | 0.084 | 0.081 | 0.073 |
| 80 | 229 | 0.072 | 0.069 | 0.064 |

No external cohort has been scored. Of 13 groups reviewed for eligibility, none qualified for an independent time-to-event test. The largest public lead identified reports 15 cancers without per-person follow-up.

### 3.7 Reproducibility

The fresh clone passed the test suite and all offline audits after one correction: three audits initially failed because their synthetic inputs had not been committed. Downloaded inputs matched their pinned digests. Rerunning the real-data analyses took about 11 minutes. Every result value matched the originals, and the only differences were recorded run times and hashes that cover them. The paired interval was again −0.0237 to +0.0500. On Linux the frozen model differed from the committed file by at most 1.5 × 10⁻¹⁶ relative. All 29 headline claims matched their sources.

## 4. Discussion

### 4.1 Principal findings

Choosing which follow-up records to review by molecular coverage produced point estimates that favoured coverage over random review. The data are equally compatible with a loss. At a 60% budget the comparison with full review left open a loss of about six correctly ordered pairs per 100. In the later locked simulation studies, no more elaborate selector, representation or model beat its simple reference by its planned margin. The honest summary is that a review saving has not been shown, and that the question cannot be settled with 62 participants and 21 events.

### 4.2 Why the effect is hard to detect

Three features of the problem work against detectable gains. First, small budgets fail outright: with 9 or fewer records, too few events are reviewed to fit even a two-feature model. Second, at the budgets where fits succeed, most of the pool must be reviewed, so policies overlap heavily. In simulation, half of matched comparisons at 38 of 62 reviews selected identical sets. Third, concordance estimated from about 280 comparable pairs among 20 held-out people per fold is noisy, and bootstrap draws contain only about 40 distinct people. These constraints come from the sample and would apply to any selection method.

### 4.3 Comparison with other work

Coverage selection is the facility-location form of submodular data subset selection [3] and is related to core-set active learning [4]. Active learning has been adapted to censored survival regression [5], but we are not aware of an evaluation in a setting this small with an equal-cost comparison against random review. Saintigny et al. derived a larger multigene signature from the same series and reported prognostic separation [2]. A recent reanalysis of the same series reported a mean out-of-fold concordance of 0.740 for a different 12-gene procedure [16]. Neither addresses the cost of retrieving outcomes, and estimates from this series share its participants and their limitations. Our finding that a pretrained expression representation [14] failed platform criteria is specific to this array platform and checkpoint.

### 4.4 Strengths and limitations

The study's strengths are procedural. Every protocol was fixed before its outcome run. Each step has an independent recount. The real-data results reproduced from a fresh copy and public downloads, and continuous checks keep reported numbers tied to their sources.

The limitations are substantial.

- **Sample size.** With 62 participants and 21 events, every real-data interval is wide.
- **Metric.** Harrell's concordance depends on the censoring distribution [17], so values from cohorts with different follow-up are not directly comparable.
- **Design.** The cohort was enriched for events by case selection, so concordance here may not transfer to unselected cohorts.
- **Preprocessing.** Joint RMA preprocessing of all arrays predates our splits. A clean test of processing a single new array was therefore impossible, although the rank features reduce this concern.
- **Follow-up origin.** The time origin of the deposited durations (trial entry or first biopsy) is unconfirmed [18]. A reported follow-up median could not be reproduced.
- **Protocol timing.** The original protocol was written after cohort counts had been inspected and was not publicly registered. The 60% analysis followed inspection of the learning curves.
- **Dependence across studies.** The simulation studies reused one family of generators, and each was designed after its predecessor's results. The series is exploratory as a whole, and its intervals do not account for that sequence.
- **Review.** No independent pathology, statistical or computational review has yet been completed.

### 4.5 Implications

For investigators designing similar studies, these results argue against assuming label savings from selective review in small survival cohorts. Report who is selected as well as aggregate performance. Changing only the gene reference changed every 60% review set while leaving mean concordance almost unchanged.

The scientific question now needs independent data. A locked external test of the frozen model needs a cohort with baseline lesion expression on a compatible assay, dated time to first invasive cancer or last follow-up, valid censoring and verified linkage. It should have about 40–60 observed cancers. A data holder can run the scoring kit locally and return aggregate counts only. A replication of the selection question itself would need several such cohorts, or one much larger.

## 5. Conclusions

In 62 participants with 21 oral cancers, choosing which follow-up records to review by molecular coverage did not demonstrably improve, or preserve, the ranking performance obtained by reviewing every record. Later locked simulation studies found no more elaborate method that beat simple references. We provide a reproducible workflow, a frozen model with an aggregate-only scoring kit and a target of about 40–60 events for the independent test that the question requires.

---

## Declarations

**Data availability.** Expression data and clinical annotations are public in the Gene Expression Omnibus under accession GSE26549 and in the supplementary files of [2]. The repository records how to re-download every input and verifies each by SHA-256 digest. No individual-level predictions are distributed.

**Code availability.** Code, locked protocols, configurations, aggregate outputs, audit scripts and the frozen model are in the project repository. [Public repository URL and archived release DOI to be added on release.]

**Use of AI tools.** AI tools (Claude, Anthropic) assisted with implementation, analysis and drafting under the authors' direction. The authors are responsible for the content. [Authors to confirm wording against the target journal's policy.]

**Funding.** [To be added.]

**Competing interests.** [To be added.]

**Author contributions.** [To be added.]

**Acknowledgements.** We thank the investigators of the parent trial and expression study for depositing their data.

---

## References

1. Collins GS, Moons KGM, Dhiman P, Riley RD, Beam AL, Van Calster B, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ.* 2024;385:e078378. doi:10.1136/bmj-2023-078378
2. Saintigny P, Zhang L, Fan YH, El-Naggar AK, Papadimitrakopoulou VA, Feng L, et al. Gene expression profiling predicts the development of oral cancer. *Cancer Prev Res.* 2011;4(2):218–229. doi:10.1158/1940-6207.CAPR-10-0155
3. Wei K, Iyer R, Bilmes J. Submodularity in data subset selection and active learning. In: *Proceedings of the 32nd International Conference on Machine Learning.* PMLR 37; 2015:1954–1963.
4. Sener O, Savarese S. Active learning for convolutional neural networks: a core-set approach. *International Conference on Learning Representations (ICLR)*; 2018. arXiv:1708.00489
5. Vinzamuri B, Li Y, Reddy CK. Active learning based survival regression for censored data. In: *Proceedings of the 23rd ACM International Conference on Information and Knowledge Management (CIKM '14).* ACM; 2014:241–250. doi:10.1145/2661829.2662065
6. Papadimitrakopoulou VA, Lee JJ, William WN Jr, Martin JW, Thomas M, Kim ES, et al. Randomized trial of 13-cis retinoic acid compared with retinyl palmitate with or without beta-carotene in oral premalignancy. *J Clin Oncol.* 2009;27(4):599–604. doi:10.1200/JCO.2008.17.1850
7. Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. *Cell Syst.* 2015;1(6):417–425. doi:10.1016/j.cels.2015.12.004
8. Cox DR. Regression models and life-tables. *J R Stat Soc Series B Stat Methodol.* 1972;34(2):187–202. doi:10.1111/j.2517-6161.1972.tb00899.x
9. Efron B. The efficiency of Cox's likelihood function for censored data. *J Am Stat Assoc.* 1977;72(359):557–565. doi:10.1080/01621459.1977.10480613
10. Harrell FE, Lee KL, Mark DB. Multivariable prognostic models: issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors. *Stat Med.* 1996;15(4):361–387. doi:10.1002/(SICI)1097-0258(19960229)15:4<361::AID-SIM168>3.0.CO;2-4
11. Kang L, Chen W, Petrick NA, Gallas BD. Comparing two correlated C indices with right-censored survival outcome: a one-shot nonparametric approach. *Stat Med.* 2015;34(4):685–703. doi:10.1002/sim.6370
12. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. *Stat Med.* 2019;38(11):2074–2102. doi:10.1002/sim.8086
13. Gross B, Dauvin A, Cabeli V, Kmetzsch V, El Khoury J, Dissez G, et al. Robust evaluation of deep learning-based representation methods for survival and gene essentiality prediction on bulk RNA-seq data. *Sci Rep.* 2024;14(1):17064. doi:10.1038/s41598-024-67023-8
14. Oh S, Geistlinger L, Ramos M, Blankenberg D, van den Beek M, Taroni JN, et al. GenomicSuperSignature facilitates interpretation of RNA-seq experiments through robust, efficient comparison to public databases. *Nat Commun.* 2022;13(1):3695. doi:10.1038/s41467-022-31411-3
15. Riley RD, Collins GS, Ensor J, Archer L, Booth S, Mozumder SI, et al. Minimum sample size calculations for external validation of a clinical prediction model with a time-to-event outcome. *Stat Med.* 2022;41(7):1280–1295. doi:10.1002/sim.9275
16. Guo Z, Shi Y, Zhang X, Wu Q. Time-to-transformation transcriptomic modeling identifies oral squamous cell carcinoma-initiation and SPP1-integrin niche programs in oral leukoplakia. *Eur J Oral Sci.* 2026:e70157. doi:10.1111/eos.70157
17. Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ. On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. *Stat Med.* 2011;30(10):1105–1117. doi:10.1002/sim.4154
18. Foy JP, Tortereau A, Caulin C, Le Texier V, Lavergne E, Thomas E, et al. The dynamics of gene expression changes in a mouse model of oral tumorigenesis may help refine prevention and treatment strategies in patients with oral cancer. *Oncotarget.* 2016;7(24):35932–35945. doi:10.18632/oncotarget.8321
