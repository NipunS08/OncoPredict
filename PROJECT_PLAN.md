# OncoPredict | A research plan for learning from scarce cancer follow-up data

**Master blueprint · 14 December 2026 · University of Waterloo undergraduate project · Planning only**

> **Recommendation.** Start with a retrospective study of people who had a noninvasive oral lesion biopsied. Predict the order in which oral cancers are subsequently recorded. Test how much that ranking changes when a model can see only a fraction of the follow-up records. Keep individual-cell fate prediction as a separate, long-term scientific question.

**How to use this document.** Read Sections 1, 4, 5 and 17 for the decision. Use Sections 6–9 as a draft protocol to critique and freeze before seeing model results. Issue one phase from Section 11 at a time, alongside its learning checkpoint in Section 12. All paths, experiments, costs, success thresholds and schedules below are proposals. No model has been trained, no predictive performance measured and no patient-facing product authorized.

| Navigate | Navigate | Navigate |
|---|---|---|
| [1. Executive summary](#1-executive-summary) | [2. Foundations](#2-scientific-background) | [3. Evidence matrices](#3-literature-review) |
| [4. Research gap](#4-research-gap-and-novelty) | [5. Dataset audit](#5-dataset-acquisition-and-feasibility) | [6. Architecture](#6-model-architecture) |
| [7. Mathematics](#7-proposed-mathematical-contribution) | [8. Experiments](#8-experimental-methodology) | [9. Metrics](#9-evaluation-and-success-criteria) |
| [10. Engineering](#10-technical-architecture) | [11. Phase briefs](#11-phased-implementation-roadmap) | [12. Learning](#12-personal-learning-roadmap) |
| [13. Risks](#13-risk-register) | [14. Publication](#14-publication-and-supervision) | [15. Website](#15-interactive-research-platform) |
| [16. Schedules](#16-timeline-and-resources) | [17. Recommendation](#17-final-recommendation) | [First week](#first-week-checklist) |

## 1. Executive summary

### In everyday language

Two people can have oral patches that look similar under a microscope. One might later develop oral cancer. The other might remain cancer-free throughout observation. Their biopsies contain a record of which genes were active. Could those measurements help rank who develops cancer sooner? If the measurements already exist but reviewing each person's records takes time, **which records should a researcher review first?**

A label here is a verified piece of follow-up information. A review might find a cancer after two years, or it might find that the person was last seen after nine months without cancer. The second record is informative for nine months. It tells us nothing definite about year three. A fair experiment charges both reviews against the budget.

This differs from detecting an existing tumour on a scan or separating tumour tissue from healthy tissue. At the prediction time, the sampled lesion must be noninvasive. The event happens later. Even a correct prediction would not tell us whether the cancer arose from a particular sampled cell or elsewhere in the mouth. The distinction matters for both biology and honest reporting.

### Technical statement of the project

Conduct a **retrospective, patient-level, pool-based label acquisition benchmark** in a selected oral premalignancy cohort. A pool is the set of eligible training patients with observable baseline features and hidden outcomes. One query reveals one person's recorded follow-up time and oral cancer indicator. Estimate the paired difference in held-out concordance across equal review budgets between greedy coverage of a fixed expression space and uniform sampling without replacement. Hold the predictor, features, training pool, initial labels and test patients constant. Use a ridge-penalized Cox model on two predeclared gene-set scores.

| Decision | Working specification | What would change it |
|---|---|---|
| Primary population | Baseline biopsies in [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549). Metadata indicate **62 people, 21 events and 41 censored observations**. | Failure to verify time origin, patient uniqueness, outcome coding or expression linkage. |
| Target | Ordering of time to recorded oral cancer among comparable patients under the study's follow-up and treatment conditions. | Reliable cause, site, death or competing-event data could justify a different, separately registered target. |
| Scarce resource | Reviewed follow-up records, with baseline expression assumed already measured for everyone in the training pool. | If molecular assays are the scarce resource, a selector that reads all profiles is infeasible. Redesign around cheap pre-assay variables. |
| Primary comparison | Mean normalized area under the concordance learning curve from 40% to 80% of available training patients. Coverage minus random. | Too few informative observations or unstable estimates lead to a feasibility report. |
| Secondary work | Three-year classification, transfer of fixed biological information, a small neural comparator and a censoring-aware acquisition hypothesis. | Run only where label support, assay compatibility and time permit. |
| Claim ceiling | A reproducible comparison conditional on one selected dataset. | Broader generalization requires independent patients with a matching endpoint and pipeline. Clinical utility would require substantially different evidence. |

**Why it matters.** Longitudinal clinical follow-up, expert adjudication and transcriptomics are rarely available together. A transparent estimate of when selection helps, when it wastes reviews and when the evidence is too imprecise could inform the design of larger studies. This simulation cannot shorten biological follow-up, recover missing facts, save biopsy costs or demonstrate improved patient outcomes.

**Expected value by horizon**

- **Winter break** — Verify the target, reproduce the cohort counts, freeze the protocol, understand the mathematics and obtain a defensible baseline if the checks pass.
- **Three months** — Deliver repeatable learning curves for simple predictors and competing acquisition policies, with uncertainty and a candid assessment of failure modes.
- **Six months** — Add replication, controlled simulations, a prespecified experimental rule, sensitivity analyses and a research demonstration. Seek critical review before deciding whether a manuscript is justified.
- **Long term** — Obtain an independent longitudinal cohort through a supervisor. Revisit cellular fate only with data that link earlier states to observed descendant outcomes. A larger collection of unlinked cells alone cannot close that gap.

**What counts as success.** A result such as “these data cannot distinguish adaptive selection from random selection at a scientifically useful precision” can be valuable if supported by a verified cohort, a fair comparison, an uncertainty analysis and a documented reason. A high score obtained by leaking follow-up information is a failure.

**Name check.** An existing [oncoPredict R package](https://pubmed.ncbi.nlm.nih.gov/34260682/) models drug response. Retain the working title here. Before releasing a package or paper, choose a distinct searchable identifier and describe the endpoint explicitly.

## 2. Scientific background

### 2.1 From DNA to a diagnosis

| Concept | Meaning | Implication for this project |
|---|---|---|
| DNA, RNA and expression | DNA stores sequence information. Transcription produces RNA. Messenger RNA can be translated into protein. Many RNAs have other roles. Expression assays estimate RNA abundance at collection. | A high transcript signal is neither a DNA mutation call nor proof of protein activity. See [NHGRI on RNA](https://www.genome.gov/about-genomics/educational-resources/fact-sheets/ribonucleic-acid-fact-sheet) and [gene expression](https://www.genome.gov/genetics-glossary/Gene-Expression). |
| Somatic evolution | Cells acquire sequence variants, copy-number changes and other alterations. Some confer a local reproductive advantage. Related descendants form a clone. Different clones can coexist and compete. | Selection depends on context. A driver alteration can occur in tissue that never invades during observation. See [NCI cancer genetics](https://www.cancer.gov/about-cancer/causes-prevention/genetics) and [Teixeira et al.](https://pubmed.ncbi.nlm.nih.gov/30664780/). |
| Epigenetics | DNA methylation, chromatin accessibility and associated regulatory processes can influence expression without changing the underlying sequence. | A methylation probe and a transcript measurement are different variables. Matching them requires specimen-level provenance. See [chromatin studies across tumours](https://pubmed.ncbi.nlm.nih.gov/37914932/). |
| Differentiation, state and fate | Differentiation gives cells specialized functions. State is what we can measure now. Fate is what the cell or its descendants subsequently do. | A cell expressing proliferation markers might divide, differentiate, die or be eliminated. Observing state alone does not establish fate. [Weinreb et al.](https://pubmed.ncbi.nlm.nih.gov/31974159/) illustrate the extra information carried by lineage links. |
| Dysplasia and carcinoma in situ (CIS) | Dysplasia describes abnormal tissue architecture and cell appearance. CIS is a severe pre-invasive state in the lung studies. Invasion into surrounding tissue changes the endpoint. | Grade progression, persistent dysplasia, CIS, local invasion and any later cancer in the same person must have separate codes. See [NCI overview](https://www.cancer.gov/about-cancer/understanding/what-is-cancer). |
| Tissue environment | Immune cells, stroma and epithelial cells contribute signals. Exposures may affect an entire field of tissue. | An association may reflect cell mixture, inflammation, site or field effects. A predictor may be useful for ranking without revealing the mechanism. See [Pennycuick et al.](https://pubmed.ncbi.nlm.nih.gov/32690541/) and [Foy et al.](https://pubmed.ncbi.nlm.nih.gov/30524889/). |

Cancer develops through branching, context-dependent changes. Growth signalling, checkpoint failure, impaired repair, evasion of elimination and interactions with nearby cells can all matter. The diagram gives possible observations in epithelial disease. It is not a deterministic sequence or a claim that the same stages apply in every organ.

```text
                                         ┌── regression or apparent disappearance
exposed tissue → altered clones → lesion ├── persistence or changing grade
                                         └── local invasion → possible later spread
      └──────────────────────────── another site may develop cancer independently

index biopsy ───────────── observed follow-up ──────────────►
  features frozen               event OR last cancer-free contact
```

A **lesion** is a locally abnormal area. A patient may have several. A biopsy removes part of one area, and a later biopsy may sample different cells. Clinical follow-up may record only that the patient developed cancer. Treating each of 1,000 cells from the original biopsy as an independently labelled future cancer would falsely inflate the sample size and assign an unsupported outcome.

### 2.2 What the assays measure

| Measurement | Typical representation | Main statistical problem | Legitimate use |
|---|---|---|---|
| Expression microarray | Probe intensities summarized to transcript clusters or gene symbols, often log₂ normalized. | Probe cross-hybridization, outdated identifiers, restricted dynamic range, joint normalization. | Primary oral dataset and lung CIS expression studies. Reconstruct annotation before counting distinct genes. |
| Bulk RNA sequencing | Mapped RNA fragments summarized as gene counts for each tissue specimen. | Library composition, count variability, RNA quality and the mixture of cells. | Tissue scores and external training if timepoints, assays and genes align. |
| Single-cell RNA sequencing | Sparse cell-by-gene counts, often unique molecular identifiers, plus cell and donor metadata. | Capture depth, doublets, ambient RNA, dissociation and correlated cells from one donor. | Cell-type references, donor summaries or frozen embeddings in compatible data. |
| Spatial or targeted transcriptomics | Counts within a defined panel and tissue region or compartment. | Repeated regions, small panels, morphology-guided sampling and different tissue composition. | Secondary cross-platform checks after aggregation to the correct independent unit. |
| Methylation array | CpG-associated measurements, often beta values approximately between 0 and 1. | Probe quality, cell mixture, platform effects and missing cross-assay links. | Separate exploratory modality only after verifying patient, site and visit matches. |

For a bulk profile on a **linear abundance scale**, $x_g \approx \sum_k \pi_k \mu_{gk}+\epsilon_g$. Here $\pi_k$ represents the contribution of cell type $k$ to captured RNA, $\mu_{gk}$ its expected expression of gene $g$, and $\epsilon_g$ noise. A change in either proportions or within-type expression changes the bulk signal. This formula does not decompose log-transformed intensities exactly. For bulk counts, a useful working model is $K_{ig}\sim\mathrm{NB}(s_i\mu_{ig},\phi_g)$ with depth factor $s_i$ and overdispersion $\phi_g$. It is inappropriate to feed already log-transformed microarray measurements to a count likelihood. See [bulk and single-cell integration](https://pubmed.ncbi.nlm.nih.gov/41977508/), [single-cell design](https://pubmed.ncbi.nlm.nih.gov/30446749/) and [multi-subject analysis](https://pubmed.ncbi.nlm.nih.gov/35880426/).

Ordinary single-cell profiling uses up the measured cell. Pseudotime orders cells by inferred similarity along a trajectory. It cannot supply a dated transformation event. RNA velocity, inferred copy number and a classifier's “malignant-like” score also cannot certify future malignancy. Even lineage-linked experiments typically establish **descendant or clone outcomes**. A future project must specify the relationship it can actually observe. See [lineage tracing and single-cell analysis](https://www.nature.com/articles/s41592-020-0802-3).

### 2.3 Mathematical foundations

1. **Define the unit and time zero.** Let $i$ index people, $X_i$ contain information available at the baseline biopsy, $T_i$ denote time to oral cancer and $C_i$ time to last observation without that event. Observe $Y_i=\min(T_i,C_i)$ and $\delta_i=\mathbf1(T_i\le C_i)$ under the study's coding convention. An observation with $\delta_i=0$ is right-censored.
2. **Distinguish questions.** A classifier can estimate $P(T\le t\mid X)$ under suitable sampling and censoring assumptions. A survival model relates $X$ to the event rate among those still at risk. A ranking model asks which of two people is likely to experience the event earlier. These targets require different evidence.
3. **Understand the timeline.** Survival $S(t\mid X)=P(T>t\mid X)$ and hazard $h(t\mid X)=-d\log S(t\mid X)/dt$ describe a distribution. In a discrete multistate model, $P_{ab}(\Delta)$ is the probability of changing from state $a$ to state $b$ over an interval. Estimating grade transitions requires dated repeated site-specific observations. A single biopsy and later patient event cannot identify that transition matrix.
4. **Separate prediction and explanation.** Correlated genes can substitute for one another. A large fitted coefficient, attention weight or feature attribution does not identify a causal driver. Age, exposure, surveillance intensity, trial arm and biopsy site can influence observed associations.
5. **Control complexity.** Tens of thousands of correlated measurements and tens of events create many opportunities for chance associations. Reduce dimension using information independent of the target labels, regularize coefficients, and evaluate the entire selection procedure on unseen people. See [Riley et al. on sample size](https://www.bmj.com/content/368/bmj.m441) and [feature-selection bias](https://pubmed.ncbi.nlm.nih.gov/26674595/).

**A check before any implementation.** For three records with event at year 2, censoring at year 1 and event at year 4, only the two observed events have a known order. At year 3 the labels are positive, unknown and negative respectively. A person who can explain both answers understands why binary accuracy over all records is unsafe.

**Required before implementation** — Draw the study timeline, explain the difference between patient, lesion, region and cell, distinguish an array from counts, work through a censored example, derive a regularization penalty, and identify at least three ways information from a test patient can enter training. Section 12 supplies the exercises.

## 3. Literature review

### 3.1 Scope and evidence rules

This targeted, critical scoping review covers sources found through **14 December 2026**. It cannot establish exhaustive coverage or priority. Searches used PubMed/PMC, journal and proceedings sites, GEO and linked repositories, plus arXiv and bioRxiv records. Starting points included the three requested accessions, their parent and child studies, and oral premalignancy cohorts with a subsequent cancer endpoint. The search included work published after the original dataset reports. A linked title or author in each row leads to its verification source. Dates use first online publication, the issue or the conference year as indicated. Numbers describe results **reported by the source**, with denominators and evaluation tasks kept separate. Abstract-only evidence is insufficient for exact replication.

| Search family to rerun | Illustrative combinations | Keep and exclude |
|---|---|---|
| Endpoint | `("oral leukoplakia" OR "oral epithelial dysplasia" OR "bronchial dysplasia" OR "carcinoma in situ") AND ("malignant transformation" OR "progression" OR "cancer-free survival") AND (expression OR transcriptome)` | Keep pre-event profiles with dated follow-up or an explicit later outcome. Tag present-stage classification separately. |
| Closest competitors | Each accession with `survival`, `nested cross-validation`, `transfer`, `active learning`, `few-shot`, `label budget`, `learning curve` and `external validation` | Track cohort reuse and the unit of validation. Count one study once when a preprint became a paper. |
| Mathematical methods | `("active learning" OR "sample selection") AND (Cox OR survival OR censoring OR "risk set" OR concordance)` plus `facility location`, `representativeness`, `mutual information`, `pairwise comparisons` | Keep explicit label or follow-up costs. Distinguish asking for outcomes, correcting a covariate, measuring expression and selecting a subset after seeing labels. |
| Representation | `(gene expression OR transcriptomic) AND (transfer learning OR foundation model OR few shot) AND (bulk OR single-cell OR prognosis OR benchmark)` | Prefer independent evaluations, patient-disjoint tasks and modality-matched pretraining. Include informative failures. |

At Phase 1 record the exact searches, date, candidates screened, reasons for exclusion, article version, dataset ancestry and whether claims come from an abstract, full paper or supplement. Repeat before submitting. A paper omitted here could change the novelty assessment.

### 3.2 Peer-reviewed studies of progression, fate and relevant negative controls

| Study and date | Research question | Dataset and unit | Method | Reported result | Limitation | Consequence for OncoPredict |
|---|---|---|---|---|---|---|
| [Saintigny et al., Feb 2011](https://doi.org/10.1158/1940-6207.CAPR-10-0155) | Can an oral lesion's expression profile predict subsequent oral cancer? | 86 participants sampled from a 162-person prevention trial, 35 events. | Arrays, survival association and CoxBoost prediction. | A 29-transcript model improved the study's prediction error over clinical models. | Outcome-enriched sampling, baseline and month-three tissue, limited validation. | Direct precedent and primary data source. Its prediction error is not a conventional classification error or a target AUROC. |
| [Foy et al., Sep 2018](https://doi.org/10.1080/2162402X.2018.1496880) | Are oral premalignancies molecularly heterogeneous? | Same 86, with 17, 13 and 15 OPLs in three additional sets. | Expression subtyping, pathway scores and immune deconvolution. | Identified immunological and classical groups with differing immune profiles. | Replicating subtype assignment does not validate time to cancer. Reuses the discovery patients. | Justifies examining tissue composition and keeping earlier signatures separate from independent tests. |
| [Teixeira et al., Mar 2019 issue](https://doi.org/10.1038/s41591-018-0323-0) | Which bronchial CIS lesions subsequently invade or regress at that site? | UCL surveillance, expression discovery 33 lesions and validation 18, overlapping assay subsets. | Microdissection, genomic and methylation analyses, 291-gene classifier. | All 18 validation lesions classified correctly, reported AUROC 1.00. TCGA tumour/control AUROC 0.81 addressed another question. | Small, selected index biopsies immediately before an endpoint, multiple sites per patient. | Strong direct lesion precedent. Demand a patient crosswalk and avoid turning this result into an expected score. |
| [Beane et al., Apr 2019](https://doi.org/10.1038/s41467-019-09834-2) | Do bronchial expression subtypes mark future histologic behaviour? | After filtering, 190 discovery and 105 validation biopsies plus brushes. | RNA-seq, coexpression modules, subtyping and mixed models. | Four subtypes. In proliferative lesions, immune-related expression was lower in persistent/progressive than regressing biopsies. | Composite includes persistence. Many outcomes unknown, repeats per person. | Useful separate task if site and follow-up links can be recovered. No direct invasion label for the composite. |
| [Weinreb et al., Feb 2020](https://pubmed.ncbi.nlm.nih.gov/31974159/) | How much of fate is identifiable from early cell state? | Lineage-linked haematopoietic progenitors and descendants. | Compare early transcriptomes with later clonal outcomes. | State predicted some fate biases. Snapshot RNA missed others. | The experiment measured haematopoietic differentiation. | Shows the extra evidence needed to validate a cellular forecast. |
| [Pennycuick et al., Jul 2020 online](https://doi.org/10.1158/2159-8290.CD-19-1366) | Does immune surveillance differ with lung CIS regression? | UCL longitudinal CIS material, including prior data and matched tissue. | Tissue imaging and genomic, stromal and expression analysis. | Greater immune infiltration was associated with regression, with evidence of immune escape in progressive lesions. | Shared source population and later events after apparent regression. | Use for biological interpretation. Counting this as independent replication would inflate evidence. |
| [Sathasivam et al., May 2021 online](https://doi.org/10.1038/s41416-021-01411-z) | Can a targeted diagnostic-biopsy panel predict oral transformation across hospitals? | Newcastle 56 patients, Sunderland 66, additional GSE26549 analysis. | NanoString panel, L1-penalized Cox, training-derived dichotomy. | Eleven-gene score. Reported test-set adjusted high-versus-low hazard ratio 12.65, and 2.38 in GSE26549. | Selected cohorts, different platforms and entry criteria. A hazard ratio is neither calibration nor discrimination. | Real cross-hospital precedent. Look for the sample-level outcome key before attempting new validation. |
| [Tapak et al., Feb 2023](https://doi.org/10.1186/s12920-023-01462-6) | Can nonlinear compression reveal prognostic groups? | GSE26549, 86 patients and 29,096 array features. | Autoencoder, univariate Cox screening, clustering and random forest. | Reported 0.916 classification accuracy for derived groups. | Derived cluster membership differs from observed future cancer. Multiple adaptive steps must be validated together. | Motivates a small neural comparator and an explicit distinction between surrogate labels and events. |
| [Lin et al., Dec 2025 online](https://doi.org/10.1002/ijc.70269) | Can signatures learned in lung tumours transfer to precursor lesions? | TCGA lung squamous carcinomas and precursor datasets. | Derived transcriptional signatures for 34 genomic alterations and applied them to earlier lesions. | Several signatures stratified CIS progression and correlated with immune features. | Organ-specific transfer. No equal-review learning curve established by this evidence. | Tumour-to-precursor transfer already exists. Demand a transfer-free control. |
| [Xu et al., Apr 2026](https://doi.org/10.1186/s13073-026-01636-8) | Can multimodal models recognize bronchial dysplasia or worse? | Multiple lung precancer studies including GSE109743, slides and expression. | Attention-based fusion with single-modality tests. | Four-study fusion model reported external expression AUROC 0.870 and slide AUROC 0.906. | Labels are present histology. | Useful example of external testing, unsuitable performance comparator for subsequent cancer. |
| [Raja et al., 2026](https://doi.org/10.3389/fimmu.2026.1817749) | Do epithelial and immune compartments differ in dysplasias with later cancer? | 42 oral biopsies including 15 dysplasias, 8 transforming and 7 without observed transformation. | GeoMx panel, compartment comparisons with mixed models. | Eleven epithelial differentially expressed genes, no significant immune-region genes in that contrast. | Few independent cases, targeted panel and minimum two-year control follow-up. | A possible directional replication. Avoid counting regions as new patients. |
| [Lavoie et al., Sep 2026 online](https://pubmed.ncbi.nlm.nih.gov/42808889/) | How do progressing oral dysplasias differ spatially? | Toronto, 24 progressing dysplasias with matched cancers and 23 nonprogressing cases. | Spatial expression, compartment analysis and pathway comparisons. | Reported differential expression, immune and matrix changes, and evidence concerning TNFRSF12A. | Matched case sampling. Accessible times and individual expression links need verification. | A concrete Canadian collaboration lead. Exclude any subsequent tumour from predictors. |
| [Guo et al., Oct 2026 online](https://doi.org/10.1111/eos.70157) | Can initial oral expression rank time to cancer? | GSE26549, all 86 and 35 events, plus external stage cohorts. | Multimethod selection and Cox-GLMNET, 20 repeated five-fold nested validations. | Reported mean out-of-fold C-index 0.740, 95% CI 0.679–0.801 for their procedure. Stage associations varied between external datasets. | Internal event prediction, distinct external stage comparisons, same source patients. | Closest direct competitor. A new signature or use of nested validation alone does not establish originality. The baseline-only subset changes comparability. |

### 3.3 Peer-reviewed studies of transfer, few-shot learning and foundation models

| Study and date | Research question | Dataset | Method | Reported result | Limitation | Decision informed |
|---|---|---|---|---|---|---|
| [Foroutan et al., 2018](https://pubmed.ncbi.nlm.nih.gov/30400809/) | Can a gene signature be scored one sample at a time? | Expression cohorts and simulation comparisons. | Within-sample rank-based singscore. | Scores remain interpretable independently of the other samples scored. | Gene universe and measurement platform still matter. | Motives for a fixed rank summary. The proposed simple mean rank is an adaptation. |
| [Taroni et al., May 2019](https://pubmed.ncbi.nlm.nih.gov/31121115/) | Can a large expression compendium teach useful factors for rare disease? | About 37,000 recount2 profiles, downstream autoimmune cohorts. | MultiPLIER learns pathway-informed latent variables and projects new data. | Recovered shared disease processes across tissues. | Transfer depends on representation and cohort composition. | A plausible frozen bulk feature comparator if weights and mapping are usable. |
| [Theodoris et al., May 2023](https://pubmed.ncbi.nlm.nih.gov/37258680/) | Can limited supervision adapt an expression transformer? | Original Geneformer, roughly 30 million single-cell transcriptomes and downstream tasks. | Rank-value encoding, self-supervised pretraining, task adaptation. | Improved several network tasks and generated cardiomyopathy hypotheses. | Neither bulk-array compatibility nor progression validity follows. | Only use in a properly supported assay or separate single-cell exercise. |
| [Cui et al., Feb 2024 online](https://doi.org/10.1038/s41592-024-02201-0) | Can one model serve several single-cell tasks? | Over 33 million cells and task-specific studies. | scGPT, gene and abundance representations with transformer pretraining. | Reported utility for cell annotation, integration and perturbation prediction. | The downstream sample size still depends on the number of independent patients. | No default use on normalized oral arrays. |
| [Hao et al., Aug 2024 issue](https://pubmed.ncbi.nlm.nih.gov/38844628/) | What does larger single-cell pretraining enable? | Over 50 million human profiles, about 20,000 genes. | scFoundation, asymmetric transformer-like model with 100 million parameters. | Competitive performance across several cellular tasks including response prediction. | Task and input shift, memory cost. | Another optional reference, with no presumption of an advantage. |
| [Wen et al., 2024 online, vol. 41](https://doi.org/10.1093/bioinformatics/btae684) | Can related cancers teach few-shot survival prediction? | Eleven TCGA cancer types. | MMOSurv meta-learns a multi-omics deep Cox initialization. | Reported improvements over single-omics and other transfer strategies in the evaluated tasks. | Multiple related, labelled post-diagnosis tasks are a resource this project lacks. | Sampling 10 patients from one cohort does not reproduce meta-learning. |
| [Kedzierska et al., Apr 2025](https://doi.org/10.1186/s13059-025-03574-x) | Do frozen single-cell representations consistently help? | Five single-cell datasets including pancreas and blood. | Zero-shot scGPT and Geneformer compared with variable genes, Harmony and scVI. | Simpler methods often performed better on the evaluated embeddings. | Embedding and integration tests do not determine clinical prediction performance. | Include simple features and matched-dimension controls before crediting pretraining. |
| [Sabbatini et al., Apr 2026](https://doi.org/10.1016/j.compbiomed.2026.111618) | Does cross-cancer pretraining help with small expression cohorts? | 7,509 TCGA patients, 27 tumour types. | Leave-target-type-out pretraining and fine-tuning for disease-free survival. | Reported gains over tumour-specific baselines for 24 of 27 types. | Existing cancer and substantially more training data. | Demonstrates relevant prior art while leaving a premalignancy domain shift. |
| [Kang et al., Jul 2026](https://doi.org/10.1016/j.cels.2026.101657) | Does training on bulk RNA help bulk tasks? | 581,503 bulk RNA-seq profiles, 20,010 protein-coding genes. | BulkFormer, graph encoder plus Performer, about 150 million parameters. | Reported advantages over single-cell foundation models in five downstream tasks. | RNA-seq and microarray intensities still differ. Pretraining overlap and access require audit. | Higher priority than a cell encoder for a future bulk sequencing arm. |

### 3.4 Peer-reviewed work on selecting labels

| Study and date | Question | Dataset | Method | Reported result | Limitation | Implication |
|---|---|---|---|---|---|---|
| [He et al., Aug 2014](https://doi.org/10.1155/2014/827586) | Can uncertainty, representativeness and diversity be combined? | Letters, USPS and Pendigits. | Combine uncertainty and representativeness, then filter redundancy by kernel clustering. | Reported improvements against competing acquisition strategies. | Classification benchmarks without follow-up. | This three-part combination was already explicit in 2014. |
| [Vinzamuri et al., CIKM Nov 2014](https://doi.org/10.1145/2661829.2662065) | Can active selection improve censored regression? | Ten real and synthetic sets including heart-failure records. | Active regularized Cox regression with discriminative gradient sampling. | Authors reported stronger performance on eight of ten datasets. | Their regularizer, sampling setting and outcome tasks differ. | An active Cox model is established prior art. Reproduce a compatible strategy or document the mismatch. |
| [Wei, Iyer and Bilmes, ICML 2015](https://proceedings.mlr.press/v37/wei15.html) | Can redundancy be controlled using set functions? | 20 Newsgroups and handwritten digits. | Submodular subset selection and uncertainty filtering followed by selection (FASS). | Better subset performance in the reported classification experiments. | Greedy coverage guarantees concern a surrogate objective. | Essential coverage and uncertainty-filtered controls. |
| [Gal, Islam and Ghahramani, ICML 2017](https://proceedings.mlr.press/v70/gal17a.html) | Can Bayesian uncertainty reduce image labelling? | MNIST and ISIC 2016 skin lesion images. | Approximate Bayesian convolutional networks and uncertainty acquisition. | Improved acquisition in the tested tasks. | Existing lesion diagnosis differs from longitudinal assessment. | Compare predictive entropy with disagreement between plausible models. |
| [Nezhad et al., 2019 issue](https://doi.org/10.1016/j.eswa.2018.07.070) | Can survival models learn from fewer expensive records? | SEER–Medicare prostate cancer records. | Deep feature learning and active survival selection. | Authors reported gains over their comparator models. | Post-diagnosis survival and assumptions about access to outcome information. | Check that each proposed oracle could exist outside a simulation. |
| [Kirsch et al., NeurIPS 2019](https://proceedings.neurips.cc/paper_files/paper/2019/hash/95323660ed2124450caaac2c46b5ed90-Abstract.html) | How can a batch avoid repeating the same information? | Image benchmarks including repeated MNIST. | BatchBALD approximates joint mutual information with parameters. | Reduced redundant selection relative to individual acquisition on reported benchmarks. | Posterior quality and cost. Standard categorical formulation lacks censoring. | A sum of marginal entropies is not joint information gain. |
| [Yang et al., Feb 2026](https://doi.org/10.1093/jamiaopen/ooag019) | Can selective annotation improve future lung cancer prediction? | Duke health records, 2014–2024. | RELEAP adaptively corrects noisy phenotypes with feedback from logistic and Cox models. | Reported logistic AUC 0.774 to 0.807 and survival concordance 0.715 to 0.749 against proxy-only baselines. | Corrects predictor phenotypes such as smoking, a different query from acquiring lesion follow-up. | Direct reason to reject broad claims of first using label-efficient AI for future cancer. |

### 3.5 Workshop evidence and preprints

These versions are kept apart from the journal and main-conference evidence above. Recheck publication status before submission.

| Status, source and date | Question | Dataset | Method | Reported result | Limitation | Implication |
|---|---|---|---|---|---|---|
| Published workshop proceedings, [Dedja, Nakano and Vens, Sep 2023](https://ceur-ws.org/Vol-3470/paper6.pdf) | What if follow-up information arrives in increments? | Six retained real datasets including NHANES and Framingham, two synthetic. | Conditional random survival forests with repeated queries. | Density-adjusted variance performed well. Random beat a density-plus-uncertainty strategy on real datasets. | Partial disclosure changes the meaning of a query. | Test a strong random baseline and declare the information gained per query. |
| arXiv preprint, [Parsaee et al., Oct 2025](https://arxiv.org/abs/2510.12144) | Which censored observations merit further follow-up? | MIMIC-IV, Northern Alberta Cancer Dataset and SUPPORT. | Budget-constrained extensions of observation time, Bayesian survival learner and information-based acquisition. | Reported performance differences varied by data and extension depth, with close alternatives in several settings. | Simulated extensions and costs. The cited version is a preprint. | Distinguish buying more follow-up from unmasking an existing record. |
| bioRxiv preprint, [Jiang et al., Sep 2026](https://pubmed.ncbi.nlm.nih.gov/42818080/) | Do cell states and their spatial relationships precede oral transformation? | Xenium data for 20 HPV-negative specimens from 16 patients, with independent single-cell and imaging evidence in 38 patients after QC. | Spatial profiling, single-cell expression and immunofluorescence comparisons. | Reported epithelial and immune changes in progressive lesions and replication of several tissue patterns. | Observational state associations. The report does not trace each baseline cell to its own future malignancy. | A highly relevant lead for a future donor-level extension. Verify public matrices, platform panel, groups, event times and access independently before counting this as a validation cohort. |

**Interpretation rule.** The 0.916 accuracy, 1.00 AUROC, 12.65 hazard ratio and 0.740 concordance above answer different questions. None supplies a pass mark. Several studies reused the same people. A literature count therefore overstates the number of independent opportunities to test the model.


## 4. Research gap and novelty

### 4.1 What is already solved, and what remains uncertain

**The broad premise has substantial precedent.** Teixeira and Saintigny directly studied prediction from pre-invasive specimens. Sathasivam tested an oral signature in another hospital and on another assay. Lin transferred tumour-derived information to precancers. Guo used repeated nested validation on the precise oral dataset under consideration. Vinzamuri, Nezhad and subsequent groups addressed active survival learning. RELEAP explicitly connects label-efficient phenotype review to future cancer prediction. Therefore avoid claims of being first to predict malignant progression, to use transfer, to combine uncertainty with diversity or to use active learning for cancer risk.

**The narrower gap worth testing** is whether an expression-informed choice of **which previously unreviewed follow-up records to reveal** yields a stable advantage over random review for a baseline-only oral premalignancy cohort, when early censoring still costs a review, people are held out, and the same model and information are available to each policy. The search did not establish a published head-to-head answer for that exact setting. This is a bounded finding. A restriction to a particular accession has little inherent scientific value. The transferable contribution would be identifying **under what conditions an apparent gain disappears**, for example with few events, correlated features, outcome enrichment or selective follow-up.

| Claim to test | What counts as support | What would invalidate it |
|---|---|---|
| Generalizes to new patients in the same study | Patient-disjoint held-out predictions, including all preprocessing dependencies and a quantified sampling interval. | Repeated patients across folds, visit duplicates, signatures trained on the test patients, or an unreported choice of best split. |
| Generalizes to other sites | Frozen feature definitions and model, independent institution, compatible entry time and endpoint, all mapping decisions recorded before outcome inspection. | Testing on tumours versus normal tissue or another analysis of the original patients. |
| Works with few labels | Equal numbers of reviewed people, seed labels and failed reviews included, more than one initialization, and simple small-data alternatives. | Random runs replaced when inconvenient, unpaid tuning labels, hidden follow-up used for candidate filtering, or a 100% result alone. |
| Reflects biology | Consistent results across plausible measurements, stronger than matched random signatures, robust to quality and composition checks. | Coverage simply selects processing batches or the same result arises for most random gene sets. Biological association would still not establish causality. |

### 4.2 Ranked contribution candidates

Scores reflect **supervisory judgment**. They do not estimate empirical probabilities. Each dimension runs from 1 (low) to 5 (high). **D** is difficulty, so higher D is more demanding. **O** originality, **A** availability of suitable data, **M** mathematical depth, **F** feasibility for one student, **I** prospective societal impact, **P** publication potential if executed well. Rank prioritizes valid data, interpretability and a useful result even after a null finding. It is not a sum of correlated ratings.

| Rank | Proposed contribution and falsifier | O | D | A | M | F | I | P |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | Equal-cost, patient-held-out oral follow-up acquisition benchmark with explicit censoring and failures. Advantage vanishes if curves overlap at informative budgets. | 3 | 3 | 5 | 4 | 5 | 3 | 4 |
| 2 | Quantify when selection gains reverse under outcome enrichment and informative censoring using controlled synthetic cohorts anchored to the observed design. Refuted in the chosen range if rankings remain stable. | 4 | 3 | 5 | 5 | 4 | 3 | 4 |
| 3 | Estimate the value of acquiring an informative time ordering while covering neglected biological profiles (Section 7). Redundant if simple coverage or standard uncertainty performs equally well. | 4 | 4 | 4 | 5 | 3 | 3 | 4 |
| 4 | Quantify the change in conclusions caused by mixing baseline and post-entry specimens, globally chosen features or endpoint substitutions. Little effect is itself informative. | 3 | 2 | 4 | 3 | 5 | 3 | 3 |
| 5 | Test whether fixed external pathways outperform size- and expression-matched random pathways under scarcity. A generic high-variance expression signal could explain the difference. | 2 | 3 | 4 | 3 | 4 | 3 | 3 |
| 6 | Cross-platform oral replication using an independent targeted or spatial assay. Fails if endpoint or gene coverage cannot be harmonized without outcome-guided choices. | 4 | 5 | 2 | 4 | 2 | 4 | 4 |
| 7 | Forecast malignant fate in individually linked cells or descendant clones. Cannot be evaluated without state-to-descendant links and verified later transformation. | 5 | 5 | 1 | 5 | 1 | 5 | 2 |

**Decision.** Combine 1 and 2 as the research core. Use 4 and 5 as stress tests. Treat 3 as a candidate extension that must survive a prior-art search and a simulation frozen before real-data comparisons. Attempt 6 only after obtaining a defensible common measurement. Defer 7.

**Primary question.** Given baseline expression profiles and a fixed budget for reviewing follow-up, does selecting patients to cover expression variation improve held-out ranking of time to oral cancer compared with random review at 40–80% of the training pool?

**Why this is feasible.** The original oral record has time and outcome fields for identifiable study samples, the predictions can be evaluated at patient level, and one can replay the acquisition process without waiting years. **Why it may fail.** Real reviews can only be simulated, the cohort is selected, and 21 baseline events may not resolve a plausible performance difference. Research value depends on showing uncertainty and checking the assumptions in controlled settings.

**Priority test before claiming a new method**

- [ ] Build a table for the five closest approaches recording oracle, cost, censoring, acquisition equation, update frequency, benchmarks and split unit.
- [ ] Compare the proposed rule with gradient sampling, density-weighted uncertainty, FASS, pairwise ranking acquisition, expected information gain and survival follow-up acquisition. Search formula components and related terminology independently.
- [ ] If an earlier method is algebraically equivalent, cite it, implement it under its established name and change the contribution to an evaluation or stress test.
- [ ] Ask a statistical supervisor to try to explain the claimed gain using simpler choices, such as selecting long-followed profiles or selecting primarily by clinical grade. Prespecify tests of those explanations.


## 5. Dataset acquisition and feasibility

### 5.1 Evidence ledger and correct denominators

**Evidence levels.** “Checked” denotes a public record, archive listing, metadata field or simple count inspected for this plan. “Reported” denotes an article's analysis population. “Pending” denotes a linkage, annotation or eligibility assertion that must be verified later. No expression–outcome associations were calculated. The counts below are planning checks to reproduce from a pinned copy. They do not establish that any cohort has passed full quality control.

The number of features on a platform, rows of a processed file, one-to-one mapped human genes, participants, specimens and events are different denominators. **Unknown** means no defensible exact number was established for that unit. Never replace it with the nearest larger count.

| Candidate and source | People and biological material | Assay, format and feature count | Time and class labels | Suitability |
|---|---|---|---|---|
| **[GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549)**, MD Anderson oral premalignancy | 86 people, one profiled oral lesion biopsy each from 162 trial participants. 62 baseline, 24 at three months. | Affymetrix Human Gene 1.0 ST, GPL6244. Raw CEL archive and processed RMA log₂ matrix. **29,096 transcript-cluster rows**, see annotation note below. | Clinical follow-up, one expression time per person. 35 oral cancers and 51 censored overall. Baseline 21 and 41. | **Primary.** Patient-level subsequent oral cancer under trial conditions. No proven same-cell or same-site link. |
| **[GSE108124](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108124)**, bronchial CIS | SuperSeries with **138 assay records** across three children. The wider [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7614970/) reports 129 index CIS biopsies from 85 patients. The expression subset has **51 samples from 42 patients**, the methylation subset 87 from 47. Their unique union requires linkage. | Three array platforms. No shared gene count. SOFT, MINiML, matrix files and CEL/IDAT materials. | Longitudinal surveillance. Expression children together contain 27 progressive and 24 regressive CIS samples. Do not add methylation labels as independent people. | Catalogue and provenance only. The paper's wider denominators do not define the downloadable training population. |
| ↳ [GSE94611](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94611), discovery | 33 microdissected CIS specimens. Paper Table 1 gives **16 patients in progression, 14 in regression**. The public workbook suggests 28 distinct people. | Illumina HumanHT-12 WG-DASL V4.0 R2, GPL18281. **19,134 gene-symbol rows**, normalized table plus non-normalized text. | 17 subsequently invasive at the same site, 16 subsequently low-grade or normal. Selected index sample before resolution. | Direct site-level endpoint. Repeated people and selection of the last pre-outcome biopsy restrict conclusions. |
| ↳ **[GSE108082](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108082)**, validation | 18 microdissected CIS specimens, **9 patients in progression, 8 in regression** per Table 1. The public workbook suggests 16 distinct people and possible overlap with discovery. | Affymetrix Clariom D, GPL23126. **138,745 reported rows**, including transcript/array features. Processed tables and CEL files. | 10 progressing, 8 regressing by subsequent site histology. Same surveillance programme, different array. | Potential locked test of a separately developed lung model. This same-programme validation cannot test an oral model. |
| ↳ [GSE108123](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108123), methylation | 87 tissue assays from 47 patients. Table 1 gives discovery patient counts 13/7/16 and validation 9/7/8 for progressive/regressive/control. | Illumina HumanMethylation450, GPL13534. **485,512 rows of methylation measures**, IDAT, beta and intensity tables. Gene count inapplicable. | 36 progressive CIS, 18 regressive CIS and 33 controls across discovery and validation. | A different molecular assay. Controls cannot stand in for followed regressive lesions. |
| **[GSE109743](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109743)**, Roswell Park bronchial lesions | Checked 50 distinct patient ID strings. Submitted 30 discovery and 20 validation subjects, 197 + 111 biopsies and 91 + 49 brushes = **448**. See analysis subsets below. | Bulk mRNA-seq, Illumina HiSeq 2500, GPL16791. Gzipped count and residual tables. **57,736 Ensembl rows** in counts, 16,653 genes in published discovery biopsy network. | Serial sampling at approximately annual visits. Predominantly later **grade persistence/progression versus regression** in eligible repeat sites. | Alternative histologic study only. Series matrix lacks a ready future class per biopsy. Current grade is insufficient. |
| [GSE324769](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE324769), oral dysplasia | 42 biopsy specimens, 13 benign, 15 dysplastic and 14 oral squamous cell carcinomas (OSCC). Distinct people across specimens pending. 379 regional/control records in the metadata. | GeoMx spatial digital profiling with Cancer Transcriptome Atlas, approximately 1,800 genes. RAW archive, panel file and annotation workbook. | Subsequent OSCC in the same patient for 8 dysplasias, 7 nonprogressing with at least two years of observation. | Cross-platform exploratory outcome check. Regional counts and benign or cancer specimens cannot expand the 15 index cases. |
| [Sathasivam et al. data](https://doi.org/10.5281/zenodo.4643470), UK oral epithelial dysplasia | 122 diagnostic biopsy patients at two hospitals, 56 and 66. | NanoString nCounter, 42 panel genes including four controls, 38 endogenous rows in the two abundance files, 33 retained by the paper. | Published training 20 transformations/36 others, test 23/43. Transformation at least six months after diagnosis, other cases observed at least 12 months. | Excellent candidate **if** linked times become available. Checked archive contains expression tables only. Published group totals are insufficient for individual labels. |
| [Human Lung Cell Atlas core v1.0 via HCA](https://data.humancellatlas.org/hca-bio-networks/lung/atlases/lung-v1-0) and [CELLxGENE](https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293) | One shared reference. [Paper](https://www.nature.com/articles/s41591-023-02327-2) reports 107 healthy individuals and 166 samples in the core. Portal asset has 584,944 cells. | Integrated single-cell studies with different protocols. Sparse H5AD, **27,402 features** in the checked core asset. | Healthy reference, no longitudinal malignant outcomes. Event classes inapplicable. | Cell annotation exercise or lung cell-type reference only. The two portals do not supply independent replications. |
| [TCGA head and neck squamous cell carcinoma](https://portal.gdc.cancer.gov/projects/TCGA-HNSC) via NCI GDC | [Original study](https://doi.org/10.1038/nature14129) profiled 279 carcinomas. Current project and filtered RNA file counts differ from the paper. | Bulk RNA-seq, harmonized STAR gene counts in TSV. Exact distinct gene count depends on release, annotation and mapping. | Established disease, tumour and tissue-normal material, possible follow-up after diagnosis. **No baseline oral premalignancy to incident cancer class.** | Optional tissue-domain representation or identity control, never a validation cohort for transformation. |

**Data behind these checks**

- The [GSE26549 matrix directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE26nnn/GSE26549/matrix/) supplies the biopsy, outcome and time fields. The [GPL6244 annotation](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/) contained **19,036 distinct nonempty symbol strings** after excluding multi-symbol entries marked `///` and placeholder `---`. This is a platform-level count. Recount the intersection with matrix row IDs, check aliases and collapse duplicates before stating the number of usable genes. Do the same for [GPL18281](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL18281) and [GPL23126](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL23126) with platform-appropriate annotation. Do not join the two lung arrays by probe ID.
- [Teixeira Table 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7614970/) give patient counts by outcome and assay. The [discovery](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE94nnn/GSE94611/matrix/), [validation](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108082/matrix/) and [methylation](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108123/matrix/) metadata account for $33+18+87=138$. The expression characteristics checked contain tissue and lesion outcome, without a complete patient grouping key. The authors describe independent discovery and validation groups. Their [public repository](https://github.com/ucl-respiratory/preinvasive/tree/e683fa79ad76d0784437eba4b267fb165b7c9ae4/resources) contains `gxnPhenoDiscovery.RData`, `gxnPhenoValidation.RData` and `overlap.samples.xlsx`. Their [data loader](https://raw.githubusercontent.com/ucl-respiratory/preinvasive/e683fa79ad76d0784437eba4b267fb165b7c9ae4/data_loaders/loadGeneData.R) explicitly maps validation accessions to sample names. Patient, biopsy and location fields are present in the validation metadata. Cross-check both files against Supplementary Table 1, reproduce the 42-person expression union and verify zero patient overlap before calling a test independent. Keep the authors’ combined, batch-adjusted matrix in the reproduction analysis only.

> **Potential patient overlap in the lung data.** A separate metadata check of the [authors’ overlap workbook](https://github.com/ucl-respiratory/preinvasive/blob/e683fa79ad76d0784437eba4b267fb165b7c9ae4/resources/overlap.samples.xlsx) used the patient-number column A and nonempty gene-expression sample keys in column G, grouping the named progressive/regressive discovery samples separately from the Affymetrix validation samples. Deduplicating the patient–assay pairs gives 33 discovery and 18 validation specimens, with 28 and 16 distinct patient numbers respectively. Two numbers occur in both groups, consistent with the published 42-person total ($28+16-2=42$). One assay key repeats, and one expression-flagged row has a blank key. Treat this as a linkage warning. Verify the workbook, phenotype tables and published supplement against each other before assigning patient identity. If confirmed, reserve every validation patient and remove all their records from model development, or regroup all specimens by patient for internal analysis. Recount classes after exclusion. This check alone cannot establish a flaw in the original analysis.

- [Beane Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6478943/) and the [submitted matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109743/matrix/) describe different populations. Published analyses include 29 discovery and 20 validation patients, 190/105 biopsies and 89/48 brushes after filtering. For discovery/validation biopsies there are respectively **44/20 progressive or persistent, 30/18 regressive, 47/35 normal or stable and 69/32 unknown**. These sum to 190/105. The narrower proliferative discovery comparison used 15 versus 15. The [count table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109743/suppl/) has 57,737 lines including header. Patient ID, grade, cohort, subtype, flow cell, transcript integrity and QC are visible in the series metadata. Recover site, visit and outcome from study sources and reconcile to Table 2 before use. [XTABLE](https://elifesciences.org/articles/77507) is a lead to derived labels, with provenance to verify independently.
- In the [GSE324769 metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE324nnn/GSE324769/matrix/) the transformation field occurs as 70 “Yes”, 64 “No” and 245 unavailable or inapplicable records. These are **region/control records**. Recover biopsy and participant keys from the [annotation files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE324nnn/GSE324769/suppl/), remove controls, choose the epithelial compartment in advance and aggregate only after QC. The [paper's endpoint rules](https://doi.org/10.3389/fimmu.2026.1817749) do not imply uniform three-year follow-up.
- The [Zenodo archive record](https://zenodo.org/api/records/4643470) identifies `BJC_data.tar.gz`, CC BY 4.0, MD5 `aada1c108b508c5d5902d6d8465b685a`. Its two normalized abundance files do not supply an event/time table. Look for a permitted supplementary crosswalk or a supervised data request. Never infer classes from sample order, file names or their expression values. [Toronto's 2026 study](https://pubmed.ncbi.nlm.nih.gov/42808889/) is another lead whose public sample-level data, platform details, exact gene panel, follow-up and permissions remain to be established. Assign neither lead a place in the guaranteed schedule.
- [CELLxGENE collection metadata](https://api.cellxgene.cziscience.com/curation/v1/collections/6f6d381a-7701-4781-935c-db10d30de293) identify core dataset `066943a2-fdac-4b29-b348-40cede398e4e`, version `688185ad-11c2-4172-a53a-f4f1f4076860`. The extended object includes the core plus other studies and diseases. Do not concatenate them. Preserve donor and study identifiers.

- The [GDC project summary](https://api.gdc.cancer.gov/projects/TCGA-HNSC?expand=summary,summary.experimental_strategies) returned 528 cases, 521 with RNA-seq. A [filtered file inventory](https://api.gdc.cancer.gov/files?size=0&facets=cases.samples.sample_type&filters=%7B%22op%22%3A%22and%22%2C%22content%22%3A%5B%7B%22op%22%3A%22in%22%2C%22content%22%3A%7B%22field%22%3A%22cases.project.project_id%22%2C%22value%22%3A%5B%22TCGA-HNSC%22%5D%7D%7D%2C%7B%22op%22%3A%22in%22%2C%22content%22%3A%7B%22field%22%3A%22data_type%22%2C%22value%22%3A%5B%22Gene%20Expression%20Quantification%22%5D%7D%7D%2C%7B%22op%22%3A%22in%22%2C%22content%22%3A%7B%22field%22%3A%22analysis.workflow_type%22%2C%22value%22%3A%5B%22STAR%20-%20Counts%22%5D%7D%7D%2C%7B%22op%22%3A%22in%22%2C%22content%22%3A%7B%22field%22%3A%22access%22%2C%22value%22%3A%5B%22open%22%5D%7D%7D%5D%7D) for open STAR counts returned 566 files by annotated specimen type, 520 primary tumour, 44 tissue normal and 2 metastatic. Files may represent repeated people or aliquots. Verify unique sample barcodes at acquisition. The [GDC pipeline](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/) describes GENCODE v36, whose [reference lists 60,660 genes](https://www.gencodegenes.org/human/stats_36.html) including noncoding features. Verify file rows, remove summary lines, and recount mapped genes. This does not turn normal-adjacent samples into prospective negatives.

### 5.2 Primary cohort and time audit

The [original report](https://pmc.ncbi.nlm.nih.gov/articles/PMC3074595/) describes 153 available samples, 39 from eventual cases and 114 from others. After RNA quality exclusions the investigators profiled all 35 usable cases and randomly selected 51 of 106 usable noncases. A [subsequent analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC6279331/) defines oral cancer-free survival from the first biopsy. GEO reports a median follow-up of 6.08 years. Recalculate follow-up with an explicit estimator and reconcile different publications' definitions before using a reported median.

| Direct count from GEO sample characteristics | People | Oral cancer recorded | Censored | Implication |
|---|---:|---:|---:|---|
| Biopsy at baseline | 62 | 21 | 41 | Primary pool, pending validation. |
| Biopsy three months after inclusion | 24 | 14 | 10 | Post-entry, potentially treatment-exposed. Exclude from primary analysis. |
| Combined | 86 | 35 | 51 | Legacy reproduction or explicitly defined delayed-entry sensitivity only. |

**How to reproduce the audit.** Align the three `!Sample_characteristics_ch1` fields `time of biopsy`, `outcome` and `oral cancer-free survival time (years)` by the same GEO sample column. Preserve the `!Sample_geo_accession` key. Match complete outcome strings, because the negative text also contains “oral cancer development”. Cross-tabulate biopsy group against event indicator and follow-up bands. Check one-to-one correspondence to the source study's participant and specimen identifiers. A unique array identifier alone cannot establish independence.

| Baseline-only horizon check | Positive by horizon | Known negative at horizon | Censored earlier, unknown at horizon | Total |
|---|---:|---:|---:|---:|
| Three years | 12 | 45 | 5 | 62 |
| Five years | 16 | 31 | 15 | 62 |

These are metadata counts from the released times. **An event after the horizon counts as event-free at the horizon.** Censoring earlier does not. The three-year secondary analysis thus has only 12 positives. Do not use future eligibility to reduce the candidate pool to 57 people before querying. A query that reveals early censoring costs one review even if no binary label can be assigned.

**Time and sampling decisions**

1. Confirm the first biopsy, baseline measurement, recorded origin of follow-up, pre-existing cancer exclusion and positive time units against the source. If the dates cannot support forecasting at baseline, stop that claim. Use time to **recorded diagnosis**, with interval uncertainty about the biological onset.
2. Define one observation per person and an index before any invasive diagnosis. Exclude unresolved duplicates, contradictory times and missing outcomes with explicit reasons. Never choose a biopsy because it was closest to a later event. Flag the earliest events and run a prespecified six-month landmark sensitivity restricted to those event-free and under observation at six months. State how many early events and censors this removes.
3. The three-month observations may reflect exposure and survival to a later visit. Add them only if actual measurement timing supports a common event-free landmark or a delayed-entry risk set. Compare baseline-only subjects observed at that landmark with later-biopsied subjects separately. Never simply subtract a nominal 0.25 years without verifying the origin. If unsupported, leave them out.
4. Outcome enrichment can change discrimination, censoring and model coefficients as well as calibration. The 35/86 fraction is not population incidence. Do not extrapolate the selected subset's hazards to the original trial. A sensitivity using noncase weight $106/51$ and case weight 1 could describe the RNA-eligible sample under the documented selection assumptions. It cannot repair selection into the trial, specimen timing, missing quality failures or informative observation. Reserve any formal weighted survival analysis for statistical review.
5. Confirm whether death or another cancer precludes the endpoint and whether causes are available. A cause-specific ranking under the recorded coding is different from estimating cumulative incidence with competing risks. If competing events are unidentifiable, name this limitation and withhold absolute-risk claims. No unrestricted population probability estimates.

### 5.3 Access, costs and bias by source

Estimates are planning envelopes for processed data, indexing and intermediate files. Recheck sizes before download. CPU means an ordinary laptop. Use the source paths below to plan future acquisition.

| Source | Access and file route | Approximate working resources | Main bias, missing information and safeguard |
|---|---|---|---|
| GSE26549 | Public [matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE26nnn/GSE26549/matrix/), [supplements](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE26nnn/GSE26549/suppl/), raw archive listed at 376 MB. | CPU, 8 GB RAM processed, 16 GB preferable for raw, reserve 5–10 GB disk. | Selected trial, exposure, old platform, batch and time origin. Preserve sample processing fields, check treatment arm and baseline histology, document absence of site-specific linkage. |
| GSE108124 | Public parent plus linked GEO children. WGS is separate, see [source data statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611527/). | Index only. Parent raw archive about 1.2 GB, overlapping children. | Shared tissue and repeated patients. Get patient–site–visit–assay links before pooling anything. |
| GSE94611 | Public normalized and non-normalized text. | CPU, 8 GB RAM, 1 GB disk. | Small, high-risk surveillance sample, preselected endpoints, different arrays from validation. Audit grouping, probe collapse and use of later observations. |
| GSE108082 | Public matrix and CEL archive around 350 MB. | CPU, 8–16 GB RAM, 3–5 GB disk. | Tiny test, shared clinic, potential patient overlap, platform shift. Retire as independent validation if overlap cannot be ruled out. |
| GSE108123 | Public array files, including IDAT and summarized measures. | CPU, 16–32 GB RAM for broad QC, 5–15 GB disk. | Shared lesions and additional normals, unverified matching. Postpone. |
| GSE109743 | Public processed counts around 22 MB and residuals around 59 MB compressed. GEO notes privacy restrictions on raw reads. Resolve current dbGaP/SRA access by file before requesting any. | CPU, 8–16 GB RAM, 2–5 GB processed. Avoid raw reads. | Smoking and surveillance selection, repeated sites, cohort and flow-cell effects, missing outcomes, published residualization. Use counts and training-specific transforms where possible. |
| GSE324769 | Public panel, annotation and count materials. Verify platform-specific QC and usage terms. | CPU, 8 GB RAM, reserve 1–3 GB. | Panel and compartment differences, retrospective ascertainment and patients shared across specimens. Confirm full follow-up and region map. |
| Zenodo UK study | Open expression archive around 11 KB compressed, linked outcomes unresolved. | CPU, under 1 GB workspace. | Limited gene intersection and differing transformation definition. A request for linkage may fail. Treat as unavailable for supervised testing until resolved. |
| HLCA core through HCA/CELLxGENE | Public annotated object, about 5.87 GB compressed/on disk by the asset record. Check contributing-study terms. | 20–40 GB disk, 16–32 GB RAM with sparse or backed access. Use a subset first. | Healthy lung, different organ, multiple protocols, repeated donors. No oral transformation labels. Do not interpret model transfer to this atlas as clinical evidence. |
| TCGA-HNSC | Use only explicitly open quantification and permitted clinical summaries. Raw and some sensitive files require authorization. See [GDC access information](https://gdc.cancer.gov/about-gdc/gdc-faqs). | 5–20 GB disk, 8–16 GB RAM for a filtered count matrix. No GPU required. | Post-diagnosis selection, anatomical site, HPV, purity and field effects. Audit overlap with pretrained representations. |

### 5.4 Acquisition and acceptance checklist

- [ ] Check the [University of Waterloo review decision process](https://uwaterloo.ca/research-ethics/research-human-participants/does-my-data-collection-activity-require-ethics-review), source terms, attribution and redistribution limits with a supervisor or Research Ethics. Document the determination before analysis. Public accessibility alone does not settle every proposed linkage or publication.
- [ ] Record accession, version, source URL, access date, file bytes, SHA-256, platform, raw versus processed status, consent or access conditions and citation. Retain originals read-only outside Git. Use [GEO's download guide](https://www.ncbi.nlm.nih.gov/geo/info/download.html).
- [ ] Create a restricted dictionary with `patient_key, sample_key, site_key, specimen, index_time, assay_time, event_time, last_contact, duration_years, event, grade, arm, batch, QC, reason_excluded`. Preserve unknowns. Use explicit mappings only. Confirm sample counts independently of any predictor.
- [ ] Separate the review table from model inputs. Opaque IDs, titles, accession order, inclusion flags, time of later visits, outcome-derived groups and future QC are never predictive features. Never try to re-identify anyone.
- [ ] Build a participant flow diagram, report missingness by cohort, and reconcile discrepancies with primary sources before freezing eligibility. If a material difference changes the protocol, date a new version before modelling.

```text
verified pre-event specimen + verified person + interpretable event and time?
     ├─ yes → primary oral survival benchmark → external match? → locked replication
     │                                            └─ absent → internal claims only
     └─ no  → linked lung patient/site keys and later outcome?
                  ├─ yes → new lesion protocol with its own estimand and splits
                  └─ no  → metadata audit + simulation + methods report
```

**Feasibility verdict.** The audited datasets do not support the future fate of an individual currently nonmalignant human cell. Supporting that claim would require a verified mapping from baseline state to that cell's or clone's later status, ascertainment of losses and competing fates, independent donors and separation of malignancy from ordinary differentiation. None of the atlases provides those labels. The oral study supports a narrower patient-level experiment. The lung CIS studies come closer to site-specific invasion, with greater grouping and ascertainment challenges.


## 6. Model architecture

### 6.1 Recommended starting model

**One baseline biopsy → two fixed expression scores → ridge Cox regression → an ordering of patients.** This design lets the student separate representation learning, statistical estimation and label acquisition. With about 14 events in a full outer training split, a two-slope model is already an experiment in limited data. No selection policy creates additional independent events.

```text
Training patients only
  baseline measurements ─→ ID harmonization ─→ fixed within-sample scores
                                                    │
                            ┌───────────────────────┴─────────────┐
                            ▼                                     ▼
              visible candidate feature pool          labelled patients' scores
                            │                                     │
                      selection policy                         Cox fit
                            │                                     │
                     query opaque ID                              │
                            └─→ follow-up vault ─→ paid labels ───┘
                                   hidden otherwise               │
                                               optional uncertainty feedback
Frozen test transform + locked model ─→ held-out ranks ─→ evaluator with outcomes
```

**Feature contract**

1. Freeze human gene identifiers, annotation release, duplicate policy, aliases, admissible gene universe and gene-set version before outcomes enter the modelling process. Map unambiguously annotated probes to genes and use the per-specimen median for duplicates. Exclude control probes, ambiguous mappings and nonfinite measurements under prespecified rules.
2. Use two external human Hallmark sets, [E2F targets](https://www.gsea-msigdb.org/gsea/msigdb/cards/HALLMARK_E2F_TARGETS) and [inflammatory response](https://www.gsea-msigdb.org/gsea/msigdb/geneset_page.jsp?geneSetName=HALLMARK_INFLAMMATORY_RESPONSE). They summarize cell-cycle-related and inflammatory expression. The choice is a biological hypothesis motivated by Sections 2–3. Prior literature using this same cohort creates a possibility of indirect selection bias. Record that fact. Do not optimize the pair on these patients.
3. Let $G$ be the frozen measurable universe of size $p$ and $r_{ig}$ the ascending midrank of expression for gene $g$ within specimen $i$. For set $A$ calculate
   $$s_{iA}=\frac{1}{|A\cap G|}\sum_{g\in A\cap G}\left(\frac{r_{ig}-1}{p-1}-\frac12\right).$$
   This bounded score reflects relative abundance. It cannot establish pathway activation. It is inspired by [single-sample scoring](https://pubmed.ncbi.nlm.nih.gov/30400809/). Use a provisional minimum of 70% of each frozen set and at least 20 mapped members. If either fails, resolve annotation before proceeding. Specify any redesigned panel in a new protocol before examining outcomes.
4. Standardize the two scores using means and SDs from the **outer training feature pool**, which the simulation assumes is available before reviews. Apply these frozen constants to test people. Prohibit using the outer test set for representation learning. A separate sensitivity refits scaling on paid labels alone with prespecified handling of constant columns.
5. Keep grade, age, smoking, sex and randomized arm for checks if genuinely available at the index. Compare histology alone, two molecular scores alone, and a prespecified addition of histology. No stepwise screening, no post-entry treatment response and no global list of outcome-associated genes.

**Normalization caveat.** The convenient GEO matrix has already undergone multi-array RMA and quantile normalization. Its published transform may depend on held-out arrays and the excluded later specimens. Within-sample ranks cannot undo all summarization. Label the first benchmark **conditional on a jointly processed public matrix**. For a stronger inductive test, use raw CELs with a verified platform-compatible frozen reference, or fit reference quantiles and probe effects using outer training arrays only and apply them unchanged to test arrays. [Frozen RMA](https://pubmed.ncbi.nlm.nih.gov/20097884/) illustrates the principle. Check GPL6244 support before promising it. Re-running RMA separately on a whole test cohort is also transductive. If no defensible independent transform exists, restrict the claim and disclose it in every result.

**Risk model.** Let $z_i$ be the two standardized scores. Assume $h(t\mid z_i)=h_0(t)\exp(\beta^\top z_i)$. The score $\eta_i=\beta^\top z_i$ increases with predicted hazard. For labelled set $L$, $D$ observed events and risk set $R_i=\{j\in L:Y_j\ge Y_i\}$, minimize the negative event-averaged partial log-likelihood plus ridge penalty, shown without ties,

$$
\mathcal L(\beta)=-\frac1D\sum_{i\in L:\delta_i=1}
 \left[\eta_i-\log\sum_{j\in R_i}\exp(\eta_j)\right]
 +\frac{\lambda}{2}\|\beta\|_2^2 .
$$

Use Efron handling for tied events, given rounded times. Set $\lambda=1$ on **this normalized scale** in the primary protocol as a conservative fixed choice. Confirm how the chosen software scales the loss and penalty with a hand-derived example. Report prespecified sensitivity at 0.1 and 10. Ridge shrinks unstable slopes. It does not resolve biases in patient selection or make hazards proportional. Inspect residual trends, early versus late concordance and very influential observations with adequate data. If hazards cross, interpret the score as a working ranking and examine the prespecified fixed horizon.

### 6.2 Model comparison matrix

Costs are relative estimates for this scale. A tiny network may run on CPU. Repeating the complete comparison accounts for most of the expected computational expense.

| Approach | Mechanism and mathematical idea | Appropriate comparison and advantage | Limitations and anticipated resources |
|---|---|---|---|
| Constant and grade controls | All equal risk, or one prespecified ordinal/binary histology predictor. A Kaplan–Meier curve estimates cohort survival under censoring assumptions. | Establish chance ranking and what baseline pathology alone provides. | Selection affects baseline survival. CPU, seconds. |
| Ridge Cox | Log-linear hazard and penalized risk-set likelihood above. | **Primary**, uses censored durations and fits few slopes. | Proportional hazards, informative censoring and event scarcity. CPU. |
| Logistic regression | $p_i=\sigma(b+w^\top z_i)$, penalized binary cross-entropy. | First three-year classifier, easy to inspect and calibrate when supported. | Drops early unknowns from the binary loss. Estimates selected-sample probabilities. CPU. |
| Random forest | Average predictions of bootstrap trees using randomized split candidates to reduce correlation. Survival forests aggregate survival or hazard estimates. | Nonlinear interactions, shallow trees as a stress test. | With few events, splits and feature importance vary sharply. Ordinary classifiers cannot treat censoring as a class. CPU, low to moderate. |
| XGBoost | Add regularized shallow trees to reduce the current loss using derivatives. | Three-year nonlinear comparator, optional separate survival objective with verified censor coding. | Many tuning choices and easy overfit. Use depth 1–2 and a small fixed number of rounds. CPU. |
| Linear support vector machine | Minimize $\|w\|^2/2+C\sum_i\max(0,1-y_i f_i)$ for labels $y_i\in\{-1,1\}$. | Binary margin baseline, useful under regularization with correlated features. | Raw margins are not probabilities. A kernel adds tuning cost. CPU. |
| Multilayer perceptron (MLP) | A small hidden layer learns nonlinear combinations, e.g. $v^\top\tanh(Wz+b)+a$. Fit logistic loss or a Cox loss. | Controlled deep-learning comparison using the same inputs. Try a second small layer only in simulation or a larger cohort. | Even four hidden units can fit noise here. Requires locked initialization, weight decay and fixed training schedule. CPU. |
| Custom constrained network | A pathway mask restricts input-to-hidden connections. Pool genes within pathways before a linear or shallow risk head. | Tests whether structural priors improve sample efficiency beyond fixed scoring. | Learning per-gene weights restores high dimension. Freeze pooling in the real pilot. CPU to modest GPU. |
| MultiPLIER or fixed external factors | Project expression onto prelearned pathway-linked latent factors and regularize a small risk head. | A genuinely learned transfer arm, distinct from manual gene sets. | Need weights, scale compatibility, independent pretraining and fixed factor reduction. CPU, 8–16 GB. |
| Generic transformer | Attention computes $\mathrm{softmax}(QK^\top/\sqrt d)V$ over gene tokens. It can learn contextual interactions. | Understand pretrained models and evaluate only where applicable. | Dense attention grows quadratically in token count. Training a new transformer on 62 people is unjustified. |
| BulkFormer | A graph encoder and efficient attention represent bulk RNA-seq. Freeze the encoder and fit a small head. | Candidate for a **bulk sequencing** study with compatible gene input, or a validated assay bridge. | Array values are not RNA counts. Check weights, licence, preprocessing and study overlap. Plan small batches and profile memory before renting a GPU. |
| scGPT | Transformer learns gene and expression context from cells. Pool compatible cell embeddings by donor and prespecified compartment. | Single-cell reference transfer or genuinely linked donor data. | A bulk array is not a cell. Cell-type success says little about cancer risk. Optional GPU inference. |
| Geneformer | Ranks expressed genes relative to a pretraining reference then applies an attention encoder. | Compare frozen networks with simpler cell or donor summaries on admissible single-cell data. | Pretraining vocabulary, count scaling and transfer shift matter. Ranking bulk arrays does not solve mismatch. Optional GPU. |
| scFoundation | Large asymmetric encoder represents gene context at single-cell scale. | Reserve for a supported single-cell benchmark after cheaper controls. | Greater memory and preprocessing burden, no direct transformation target here. GPU likely useful. |

### 6.3 Ways of learning with few labels

| Method | How it spends or uses information | Test and failure mode |
|---|---|---|
| Transfer learning | Learn parameters or features elsewhere, freeze most of them and fit a small target head. Fine-tuning allows more weights to move. | Compare against the same head on equally sized random projections or training-only PCA. Detect negative transfer and external data overlap. |
| Few-shot learning | Across related source tasks, learn an initialization $\theta$ that performs well after a small update on each task's support set, as measured on a disjoint query set. | Requires multiple related tasks and patients separated across them. Call small-budget subsampling a learning curve. Do not call it meta-learning. |
| Semi-supervised learning | Add an unlabeled consistency term such as $\gamma\sum_{i,j}K_{ij}(f_i-f_j)^2$ to the supervised loss using training profiles. | Compares smoothness on the expression graph against $\gamma=0$. A graph dominated by assay quality can propagate error. No pseudo-events or invented durations. CPU at this scale. |
| Uncertainty and entropy sampling | Ask for cases with small margins, high predicted class entropy or large variability between fitted predictors. | Distinguish irreducible ambiguity from parameter uncertainty. Poor calibration and outliers can attract the whole budget. |
| Diversity | Greedily choose the point farthest from its nearest selected neighbour. | Tests breadth. May overselect unusual or poor-quality profiles. |
| Representativeness | Choose patients whose addition most improves coverage of the entire pool. | Tests whether avoiding redundancy helps. Rare high-risk regions may have little mass. |
| Active learning | Refit after each batch and use only paid labels to steer future queries. | Compare with fully random and feature-only orders. Selection induces dependence and may change case mix. Review costs include initialization and unsuccessful reviews. |

**Model priority.** Implement the reference controls and ridge Cox first. Add fixed-horizon logistic regression next. Evaluate small forests, linear SVM, boosting and the MLP at high budgets only after validating the identical evaluation pipeline. If the input assay is incompatible, record the failed eligibility check and omit that model.


## 7. Proposed mathematical contribution

### 7.1 Start with information and coverage

A model may be uncertain because its parameters are poorly estimated or because two outcomes are intrinsically hard to distinguish. Only the first necessarily suggests that another label could improve the model.

For a discrete variable $A$ with probabilities $p_a$, Shannon entropy in bits is $H(A)=-\sum_a p_a\log_2 p_a$, with $0\log 0=0$. For a binary probability $p$, write $h_2(p)$. It is zero at 0 or 1, and one bit at 0.5. Information gain about model parameters $\Theta$ from a revealed record $O$ is the expected reduction in uncertainty,

$$I(O;\Theta\mid X,L)=H(O\mid X,L)-\mathbb E_{\Theta\mid L}H(O\mid X,\Theta).$$

Equivalently it is the expected KL divergence from the parameter posterior before a query to the updated posterior, in the direction $D_{\rm KL}(P(\Theta\mid L,O)\,\|\,P(\Theta\mid L))$. For categorical probabilities $p_m$ from $M$ plausible predictors, $h_2(\bar p)-M^{-1}\sum_m h_2(p_m)$ measures disagreement. If every predictor gives 0.5, predictive entropy is maximal but this disagreement is zero. A bootstrap committee provides a heuristic distribution of fitted predictors. It does not generally reproduce a Bayesian posterior. Do not claim exact mutual information when using it. See [Gal et al.](https://proceedings.mlr.press/v70/gal17a.html) and [BatchBALD](https://proceedings.neurips.cc/paper_files/paper/2019/hash/95323660ed2124450caaac2c46b5ed90-Abstract.html).

Let $P$ be the fixed outer training pool, $L$ the paid patients, $U=P\setminus L$, and $B\subseteq U$ a possible next batch. Similarity between patients is computed only from baseline features. Cosine similarity $\cos(a,b)=a^\top b/(\|a\|\|b\|)$ measures direction, discarding magnitude. In two dimensions that can erase meaningful differences and is undefined for zero vectors. Use a radial kernel by default,

$$K_{ji}=\exp\{-\|z_j-z_i\|^2/(2\sigma^2)\},$$

with $\sigma$ the median positive pairwise distance in $P$. As a sensitivity, use $(1+\cos)/2$ with zero-norm pairs assigned zero unless identical, and $K_{ii}=1$. If all profiles are identical, use the seeded random ordering and log the degeneracy.

Define $m_j(L)=\max_{i\in L} K_{ji}$ with empty maximum zero. For nonnegative weights summing to one, the weighted coverage is

$$F(L)=\sum_{j\in P} w_j m_j(L),\qquad
\Delta_i(L)=\sum_{j\in P}w_j\max(0,K_{ji}-m_j(L)).$$

**Primary selection rule.** Use $w_j=1/|P|$ and greedily add the largest $\Delta_i$. A second candidate nearly identical to a selected person adds little even if both are individually unusual. This label-free rule is a strong baseline. Its only biological input is the prespecified expression representation.

**Optional biological weighting.** If the baseline histology grouping is sufficiently complete and genuinely pre-review, define observed strata $g$ as hyperplasia and dysplasia, with counts $n_g$. Give half the weight to population frequency and half to equal stratum representation, $w_j=0.5/|P|+0.5/(G_s n_{g(j)})$, where $G_s$ is the number of strata. Predeclare how a missing stratum is handled, defaulting to uniform weights if any stratum has fewer than five patients or grade requires an extra review. Compare grade-stratified random selection with the weighted rule. This weighting sets a coverage preference without assuming clinical risk is known.

### 7.2 Which records could resolve an uncertain time ordering?

**Motivation.** A record may be uncertain but unhelpful for ranking if follow-up ends before it can be compared with others. Conversely a censored record can establish that someone was observed event-free longer than another patient's time to cancer. Estimate this distinction using already reviewed outcomes. This proposal is unvalidated and potentially unstable at small budgets.

1. Use previously reviewed **event** times $t_j=Y_j$ for $j\in E_L=\{j\in L:\delta_j=1\}$ as anchors. For a candidate $i$ and anchor $j$, define $O_{ij}$ with three categories. **Earlier** means an observed cancer in $i$ strictly before $t_j$. **Later** means $Y_i>t_j$, including later censoring. **Unresolved** includes censoring before $t_j$ and ties. This matches the strict-pair convention in Section 9.
2. For each of $M=20$ prespecified bootstrap refits on paid patients only, obtain survival $\hat S_{im}$ from the fitted Cox model and a pooled censor-survival estimate $\hat G_m$ from reverse Kaplan–Meier on paid labels. For this exploratory proxy assume event and censor times are independent given observed baseline information and that pooled censoring is adequate. Approximate the probabilities of earlier and later order by
   $$a_{ijm}=\sum_{u<t_j}\hat G_m(u^-)[\hat S_{im}(u^-)-\hat S_{im}(u)],\qquad b_{ijm}=\hat S_{im}(t_j)\hat G_m(t_j).$$
   Sum over fitted event-time jumps. Using $\hat G(u^-)$ allows observation to the event instant. The third probability is $1-a-b$. Use a consistent tie convention and check the distribution numerically. No extrapolation to anchors beyond supported observation time. The working model may be wrong in this enriched, adaptively selected sample.
3. Write $q_m=a_m+b_m$ and $p_m=a_m/q_m$ for this pair. Where $q_m=0$ give that member zero conditional weight. If $\sum_m q_m=0$ set pair utility to zero. Otherwise $\rho_m=q_m/\sum_\ell q_\ell$. The proposed candidate score is
   $$U_i=\frac1{|E_L|}\sum_{j\in E_L}\bar q_{ij}\left[h_2\!\left(\sum_m\rho_m p_m\right)-\sum_m\rho_m h_2(p_m)\right].$$
   Here $\bar q$ is the mean estimated probability of a usable comparison. Weights and probabilities inside the bracket are pair-specific. This discounts uncertainty when the record is unlikely to establish an order. It deliberately ignores information about the censoring process itself and pairings with already censored anchors.
4. Use a fixed mixture of coverage and the mean of these per-candidate utilities. For a planned batch of $k$ acquisitions define
   $$J(B\mid L)=(1-\alpha)[F(L\cup B)-F(L)]+\frac{\alpha}{k}\sum_{i\in B}U_i,\qquad |B|\le k.$$
   Default $\alpha=0.25$, $k=2$ or the smaller distance to the next reporting budget. Freeze utilities for the batch, choose greedily, break ties with a seeded permutation, then reveal records and refit. Use uniform $w$ in the first experimental rule. Test grade weighting as a distinct ablation. Both terms are bounded by one but may have very different empirical scales. Examine component distributions without retuning on test scores.
5. **Fallbacks are part of the policy.** Before six paid events or three distinct event times, use ordinary coverage. Require at least 16 valid committee fits out of 20 and three supported event anchors common to the usable fits, otherwise fall back to coverage. Use only supported anchors in the average. Record how often the rule actually makes a different choice. Never resample the initial labels until events appear.

**Example with hypothetical probabilities.** Two committee members assign earlier/later/unresolved probabilities of $(0.45,0.05,0.50)$ and $(0.05,0.45,0.50)$. They disagree sharply among resolvable pairs, with conditional probabilities 0.9 and 0.1. Pair utility is $0.50[1-h_2(0.9)]\approx0.266$ bits. Keeping the same conditional disagreement but making only 10% of pairs usable reduces that contribution to about 0.053 bits. These values explain the rule only.

**What can actually be proved.** For fixed $K,w,L$ and committee, $m_j$ cannot decrease when the selected set grows. Thus $\max(0,K_{ji}-m_j)$ cannot increase. Summation proves diminishing marginal returns and monotonicity of coverage. The frozen utility term is nonnegative and additive by candidate. Their mixture is a normalized, monotone submodular function of the added batch. For a cardinality limit $k$, greedy captures at least $1-(1-1/k)^k$ of the optimum of this **fixed surrogate**. At each step the best marginal gain is at least the remaining optimality gap divided by $k$. This proves the bound by induction. Adaptive refitting changes the function, so this argument gives no guarantee about the full sequence, clinical benefit or test concordance.

**Computational experiment.** For small $|U|$ enumerate all batches of size two and compare greedy with the exact optimum. Cache the $O(|P|^2)$ distance matrix and current maxima. Updating one choice costs roughly $O(|P||U|)$ comparisons. Committee cost scales with $M$ fits and the number of candidate–anchor pairs. Record it separately. Unit-test permutation invariance, duplicate candidates, zero vectors, tied events, no-event pools, no support, identical committees, early censoring and perfect disagreement.

**Originality test.** He et al. already combine the three common criteria. Wei et al. already use submodular selection. Active Cox and budgeted follow-up already exist. The specific hypothesis is that weighting **order disagreement by the chance that the queried record resolves that order** improves a fixed-budget ranking objective, and that a simulation can identify when this approximation breaks. Check whether equivalent censoring-aware pairwise utilities have appeared under ranking, survival, experimental-design or adaptive-follow-up terminology. Without that audit, a derivation and comparisons with simpler reductions, call this an experimental heuristic.

**Failure modes to expect.** Queries may concentrate on patients with predictable access to follow-up. Pooled censoring can amplify that bias. Repeated anchors are dependent, small committees may agree because of shrinkage, and a good estimate of pair utility need not improve Cox coefficients. Compare with $\alpha=0$, $\alpha=1$, replacing $\bar q$ by one, using only $q$, shuffling utilities, removing grade weights, and using matched random signatures. If the policy spends most rounds in fallback or loses its advantage after one ablation, report precisely that.


## 8. Experimental methodology

### 8.1 Protocol to freeze before modelling

| Element | Definition |
|---|---|
| Population | Verified baseline oral samples from the profiled trial subset. One prediction, cost unit and evaluation weight per person. |
| Index and outcome | Baseline noninvasive biopsy followed by elapsed time to recorded oral cancer or last observed cancer-free contact, in years. Event coding independently checked. |
| Primary predictor and exposure | Fixed two-score ridge Cox. Vary only the record acquisition policy. |
| Primary estimand | Expected difference, coverage minus random, in normalized area under the held-out strict-pair concordance curve over nominal training fractions 0.40, 0.60 and 0.80, conditional on the selected study population and acquisition design. |
| Primary hypothesis | $H_0:\Delta=0$ versus two-sided $H_1:\Delta\ne0$. The motivating directional expectation is positive. A negative difference is meaningful. |
| Secondary hypotheses | A censoring-aware utility improves on coverage, fixed biological scores improve on matched random sets, and gains change as outcome enrichment or censoring increases. These are exploratory unless separately locked and adequately supported. |
| Independent variables | Acquisition policy, number of reviews, representation, model family, simulation setting and training cohort. Change one factor at a time for the main comparisons. |
| Dependent variables | Concordance and its integrated learning curve, gain over controls, usable comparisons, event yield, failure rate, horizon metrics, calibration diagnostics and compute. |
| Held constant | Eligible patients, outer splits, label oracle, initialization prefixes, preprocessing permissions, outcome definition, budget rounding, model hyperparameters, tie rules and scoring code. |
| Excluded evidence | Retrospective identification of prior cases as “prediction”, an outcome-selected signature evaluated on its training patients, external cancer versus normal scores and uncharged adaptation labels. |

Register the primary question, estimand, split generator, master seeds, model formula, fallbacks, exclusions, plots, planned uncertainty estimates and stopping rules in a dated Git commit or time-stamped protocol. Keep identifiers and results private. Distinguish this **retrospective registration after inspecting aggregate metadata** from preregistration before data access. Version any changes and classify post-result analyses as exploratory.

### 8.2 Split, mask, acquire and evaluate

1. **Build a reviewed cohort first.** A data steward function holds a keyed table of eligible people, durations and event flags. Do not expose outcomes to selection through filenames, sorting, metadata, caches, clinical notes or a feature such as “time since last follow-up”. The eligibility check for basic recorded follow-up is a resource assumption. A real deployment where records may be entirely absent would require a separate cost model.
2. **Use repeated three-fold outer validation.** Tentatively use 10 predeclared partitions with seeds 3101–3110 and five initialization seeds 8101–8105 per partition. A separate splitter may stratify on the event indicator and, only where feasible, baseline grade. Retain all records from the same patient, site series, technical repeats and derived features in one fold. Never expose stratum assignments based on outcomes to the learner. When stratification itself could reveal aggregate information, repeat with unstratified grouped folds.
3. **Justify the split.** With 62 people and 21 events, balanced three-fold splits allow about 41–42 training people with 14 events and 20–21 test people with seven events. Five or ten folds leave fewer events per test set. A tiny permanent random holdout would squander scarce information. Retain genuinely independent institutions as separate locked tests when available.
4. **Fit allowed transforms.** Use only outer training profiles for centering, scaling, PCA, estimation of batch parameters, feature filtering and graph construction. The primary protocol permits the unlabelled training pool for those unsupervised operations. Test features may only receive the frozen transform. Any supervised operation must also be restricted to paid labels. Apply analogous boundaries to inner folds.
5. **Use identical random prefixes.** Draw a seeded, outcome-blind permutation without replacement per training pool. All strategies share the prefix through 20%. The random arm continues down its permutation. Start adaptive comparison after that prefix, making acquisitions in batches of at most two, ending exactly at checkpoints. Neither class balancing the initial set nor sampling extra event-positive records is permitted.
6. **Charge and refit.** Reveal the full recorded $(Y,\delta)$ once for each paid ID. Refit from scratch on the growing paid set, with fixed seeds and deterministic tie rules. Log requested ID, reason, scores computed before disclosure, failures and cumulative cost. Random, diversity and coverage orders may be precomputed without labels. All others see only earlier paid records.
7. **Handle failure without hiding it.** For the main analysis, if fewer than three distinct paid people have events, a training risk set supplies no usable comparison, or a fit fails after one fixed numerical retry, emit constant risk. Its C is 0.5 if test pairs exist. Report fallback rates and a secondary valid-fit-only comparison with denominators. With no test pairs, C is undefined for every strategy on that fold. Mark it missing, do not impute chance. If more than 10% of primary fold–budget comparisons are unscorable, or over 25% of fits at 40–80% use fallback, downgrade to feasibility.
8. **Evaluate without feedback.** The evaluator can access held-out outcomes only after policies and their predictions for all budgets are frozen. It never returns scores to the acquisition process. Save outcomes separately from predictions. Summarize paired differences within identical splits and seeds. At 100%, fixed-model results must agree to numerical tolerance across orders. Disagreement indicates an implementation problem.
9. **Account for reuse.** Repeating partitions and seeds characterizes instability. It does not create more than 62 independent patients. Compare scores within test folds to avoid comparing scores from differently scaled Cox fits across folds. Combine within-fold concordant and comparable counts within each repeat, then average over repeat–seed combinations for each strategy.

| Nominal share | Paid reviews if training size is 41 / 42, rounded up | Role in the protocol |
|---|---:|---|
| 5% | 3 / 3 | Shared random prefix. Report label yield and fit feasibility only. |
| 10% | 5 / 5 | Shared prefix. Show failure rates. No comparative claim. |
| 20% | 9 / 9 | Common starting point for all policies. A no-difference check. |
| 40% | 17 / 17 | First primary checkpoint. Inspect small-event instability. |
| 60% | 25 / 26 | Middle primary checkpoint. |
| 80% | 33 / 34 | Final primary checkpoint. |
| 100% | 41 / 42 | Full training reference. A smaller subset can score higher by chance. |

Use $b(f,n)=\min(n,\lceil fn\rceil)$, report realized fractions and collapse duplicated budgets in smaller cohorts. Percentages refer to the outer training pool only. Test labels are never used to acquire or tune. Training budgets exclude evaluation and study setup costs. Report those costs separately. At a fraction $b/n$ with $D$ available events, random sampling yields $bD/n$ expected events and probability $\binom{n-D}{b}/\binom nb$ of none. With 14 events in 41 people, nine random reviews yield only about 3.1 expected events. This is why very low-budget performance may be uninterpretable.

### 8.3 Ordered experiment list

| ID | Design and controls | Decision or output |
|---|---|---|
| E0 · plumbing | Manual toy outcomes, identical profiles, all-censored training, known perfect ranking, duplicate IDs and deliberately invalid time order. | Refuse invalid inputs. Demonstrate masking, metric direction and exact query costs. |
| E1 · signal check | Full-budget constant, grade-only, molecular ridge Cox and grade plus molecular Cox. Compare with permuted outcome pairs and matched random sets. | Estimate within-study discriminability. Continue a null result as a methodological test. Never choose endpoints in response. |
| E2 · reproduction | Rebuild published counts and endpoint definitions. Attempt the original all-86 survival analysis from the paper, independently of E1. If possible, lock a reproduction of Guo's selection pipeline or the UK signature. | Document reproduced figures or exact blockers. A differently processed or re-estimated signature is a reanalysis. Mark previously used outcomes explicitly. |
| E3 · primary | Same two-score ridge Cox, coverage versus random. | One paired primary curve contrast and uncertainty. |
| E4 · acquisition controls | Random, farthest-first, grade-stratified random if eligible, simple coverage, three-year entropy, committee disagreement, top-half uncertainty filtering followed by coverage, and the rule in Section 7. | Compare matched review counts and orders. If three-year survival cannot be estimated on the paid records, fall back to coverage and log it. Compare direct gradient-based survival sampling when the original information assumptions can be matched. |
| E5 · model capacity | Three-year logistic, forest, linear SVM, boosted stumps and tiny MLP on identical features and known horizon outcomes. Compare at 80% and 100% first. Separately compare survival MLP with Cox on all paid records. | Keep horizon scores and time-to-event scores in different tables. Report insufficient-class cells as such. |
| E6 · transfer | Untrained or random projection, two fixed pathways, training-only PCA, eligible frozen bulk factors, and only then an eligible frozen foundation representation with the same-dimensional risk head. | Estimate if learned transfer adds information beyond dimension reduction. Log ineligible models, pretraining overlap or unavailable checkpoints. |
| E7 · proposed method | Use simulations to fix the utility and compare with E4 policies on identical pools. Measure the effect of dropping each component. | Estimate incremental value over coverage and whether the policy changes any decisions. Label exploratory if designed after primary outputs. |
| E8 · transport | Lock common features and test on genuinely independent oral follow-up data if possible. Otherwise evaluate direction of a predefined signal in the 15 spatial dysplasias if support exists. | Record differences in endpoint, platform, population and eligibility. Never call a directional or stage comparison external time-to-event validation. |
| E9 · robustness | Run censoring, selection, treatment, time origin, QC, batch, normalization, influential patient and cost sensitivities. | Show which conclusions survive. Preserve every prespecified run, including failed fits. |

**Tuning policy.** Fix the primary hyperparameters and preprocessing in advance. No tuning on the outer test set, on unqueried outcomes or on the final learning curve. Use small controls, for example penalized logistic $C=1$, linear SVM $C=1$, 200 trees with depth 2 and minimum leaf size 5, boosting with depth 1 and 25 rounds at rate 0.05, and a four-unit tanh MLP with weight decay and a fixed epoch count selected on synthetic data. These trial configurations have no demonstrated optimality. Do not automatically try every combination.

For an optional tuned comparison require at least 12 paid events and enough censoring support for three inner folds with at least three events each. For binary models require at least four of each class per inner validation fold. Otherwise keep fixed settings. Fit a grid of at most three values of one hyperparameter at a time using paid patients only, refit all learned transforms internally, and choose the simplest within a prespecified near-tie tolerance. A policy hyperparameter would require **replaying the entire acquisition process inside the inner loop while accounting for all labels accessed**. Avoid doing this on the real small cohort. The [nested validation rationale](https://pubmed.ncbi.nlm.nih.gov/16504092/) applies to every adaptive choice.

**What the binary sample size permits.** With 12 positives overall, a balanced three-fold split leaves approximately eight positives in each outer training pool. The proposed three-fold inner rule would require at least 12 positives there. Therefore plan **fixed settings only** for the three-year comparisons on this cohort. If a small outer test fold has no positives, show the missing metric and counts. Do not search for a more convenient split.

**Class imbalance and missingness.** Use no oversampling or weighting in the primary survival model. Report actual events and censoring in each pool and order. For binary comparisons, require both classes, preferably at least five paid examples of each for the simple fit. Use a smoothed prior-only prediction if unsupported and record it. Restrict more flexible comparisons to enough observations per leaf or parameter to make a fit meaningful and describe them as exploratory. Estimate optional inverse-frequency class weights on paid labels alone. Never generate synthetic cases before splitting, oversample the test set or treat early censoring as negative. Fit covariate imputations on training data and show a complete-case sensitivity.

### 8.4 Stress tests that make a small cohort scientifically useful

**A controlled second study.** Before testing the proposed rule on real outcomes, specify known synthetic data distributions so mechanisms can be separated. The simulated populations support method research only.

- Generate two correlated latent baseline variables, e.g. standard normal with correlation 0 or 0.7, with optional noisy correlated gene blocks, a rare group and a batch offset. Fix effect directions in advance. Include no signal, linear signal and an interaction the basic Cox model cannot learn. Separate training and large independent test populations.
- For a transparent proportional-hazards scenario use $T=-\log V/[h_0\exp(\beta^\top z)]$, $V\sim U(0,1)$. Generate a separate censoring time. Vary its rate to achieve approximately 20%, 50% and 70% censoring. In a separate scenario couple censoring to risk or a latent variable. Include a time-varying effect to break proportional hazards.
- Start with $n=60$ and $n=200$ training candidates and 2,000 test patients per simulated population. Compare representative sampling with preferential inclusion of observed events and downsampling of noncases. Evaluate against **both** the selected and underlying target populations. Hold out independent scenarios for the method's final stress test.
- Begin with six scenarios. Use independent censoring with no signal, moderate linear signal and strong linear signal, followed by interaction-only risk, selective censoring and outcome enrichment. Add rare-group and crossing-hazard settings as holdout challenges. Use at least 100 independently generated datasets per key scenario if affordable, report the Monte Carlo SE of paired differences, and add replicates to reach a planned SE of 0.005 or disclose the shortfall. Test whether censoring, event enrichment and rare groups explain differences. Never combine synthetic and real patients to increase the clinical sample size.

**Sensitivity and ablation checklist**

- [ ] Drop each expression score in turn. Compare grade, treatment arm and a quality-only predictor when available. Report if assay quality alone predicts outcome. Compare against at least 50 fixed random gene sets matched for size and training-pool abundance and variability. [Venet et al.](https://pubmed.ncbi.nlm.nih.gov/22028643/) explain why random signatures matter.
- [ ] Assess date, platform, RNA quality, batch, site, treatment and grade distributions. Use training-only PCA coloured by batch, variance summaries, and leave-batch-out evaluation where both outcome classes and groups permit. If batch and event are inseparable, report non-identifiability. A global batch adjustment cannot solve it.
- [ ] Compare joint versus independently frozen normalization when feasible. Exclude near-index events in a landmark analysis. Keep clearly defined delayed-entry and original-study reproductions separate.
- [ ] Quantify policy coverage by baseline grade, composition of acquired cases, censoring fraction, pair yield, costs and proportion of queries matching random or coverage. Compare fixed review cost with a synthetic variable-cost oracle. Do not infer real monetary savings.
- [ ] Check patient and tissue overlap between all source and target data. Refit excluding one influential participant at a time for the main contrast if feasible. Report the range and any reversal.
- [ ] **Permutation control** — Permute whole $(Y,\delta)$ pairs among exchangeable patients, preserving groups and justified design strata. Rebuild all outcome-dependent splits, selections and fits. This tests absence of predictive signal under exchangeability. It does not test equality of two policies in the presence of signal.

### 8.5 Statistical analysis and independent validation

**Point estimate and variability.** For each partition and initial permutation, compute the integrated paired difference using the same patients. Estimate the mean over this fixed design. Show the distribution of split and initialization effects separately from sampling uncertainty. Never run an independent-samples test on fold scores, seed scores or patient pairs. Their training data overlap. See [Bates et al. on cross-validation uncertainty](https://pubmed.ncbi.nlm.nih.gov/39308484/) and [Cox test-error intervals](https://pubmed.ncbi.nlm.nih.gov/37580906/).

**Approximate 95% interval.** Prefer a paired patient-level bootstrap of the **entire** procedure. Draw patient IDs with replacement, keep every copy in one fold, and carry multiplicities as weights on fits and test-pair counts. Query a unique patient once. Recompute budgets on distinct training people and record the changed effective pool size. Apply the same draw and seeds to each strategy. Rebuild transforms, splits and policies. Start with 100 replicates for workload estimation and target 1,000 valid replicates for the primary contrast. Report failed draws, percentile bounds and stability by replicate count. A smaller distinct pool, event sparsity, discontinuous selection and cohort enrichment can distort coverage. Check it empirically in simulations. If weighting or repeated re-fitting is not reliable, present a paired resampling interval on fixed out-of-fold predictions **conditional on those fits**, with explicit warning that it omits training and acquisition uncertainty. Do not label split quantiles a population CI.

**Testing.** Treat the primary two-sided 5% decision as exploratory unless interval coverage and assumptions are defensible. Prefer estimation. If the full bootstrap is supported, invert a paired two-sided bootstrap interval for the prespecified zero contrast. If reporting a p-value, use a documented null-centred paired bootstrap approximation and assess type-I error under simulated equal performance. For the separate no-signal test use $p=(1+\#\{T_{\rm perm}\ge T_{\rm obs}\})/(1+R)$ for a predeclared one-sided predictive statistic with at least 999 permutations if feasible. Avoid p-values when exchangeability fails. Use Holm correction within a small, predeclared family of secondary formal contrasts. Report all other comparisons as exploratory without selecting the lowest p-value. A nonsignificant result does not establish equivalence.

**External validation contract**

1. Identify an independent source, check people and recruitment sites are distinct, verify noninvasive entry and follow-up definition, and document ascertainment and competing events. Freeze a common prediction horizon before opening external outcomes.
2. Require the same feature universe for rank scores or a separately specified common-panel model developed on the source only. A 38-gene panel will likely fail the two Hallmark coverage thresholds. Never manufacture missing genes. If re-engineering is required, document it as a different transport experiment.
3. Lock source normalization, coefficients, direction, tie convention, thresholds and exclusions. Transfer once. Report target flow, event count, uncertainty and shifts. Recalibration is a separate adaptation phase with its own validation data.
4. If only study-defined transformation status exists, test a frozen ranking against that endpoint with a clearly renamed exploratory analysis. If no defensible mapping exists, publish the failure of transport feasibility. Leave the original claim internal.


## 9. Evaluation and success criteria

### 9.1 Metrics for survival and acquisition

Define the strict comparable set in one test fold as $\mathcal P=\{(i,j):\delta_i=1,\ Y_i<Y_j\}$. A larger score $\eta$ indicates earlier expected cancer. Count ties in risk as half a win, exclude tied observation times, and report the number of comparable pairs and unique contributing people.

$$
C=\frac{\sum_{(i,j)\in\mathcal P}\left[\mathbf1(\eta_i>\eta_j)+0.5\mathbf1(\eta_i=\eta_j)\right]}{|\mathcal P|}.
$$

This Harrell-style concordance is the fraction of knowable orderings ranked correctly. Some libraries count event/censor ties differently. Verify the chosen convention with fixtures. Censoring can bias which pairs are knowable. The primary result describes observable comparisons in this study. As a sensitivity, use a truncated inverse-probability-of-censoring weighted concordance at a supported horizon, weighting eligible earlier events by approximately $1/\hat G(Y_i^-)^2$. Estimate $\hat G$ only from permitted paid training information. Report effective sample size, censoring assumptions and skip unstable estimates, e.g. where $\hat G<0.2$. See [Uno et al.](https://pubmed.ncbi.nlm.nih.gov/21484848/) and the [survival evaluation guide](https://scikit-survival.readthedocs.io/en/stable/user_guide/evaluating-survival-models.html).

| Quantity | Plain meaning | Formula or measurement |
|---|---|---|
| Normalized area under the learning curve | Average ranking performance across the chosen budgets. | For $f=(0.4,0.6,0.8)$, integrate a straight line between checkpoints and divide by 0.4. This gives $A=0.25 C_{40}+0.50 C_{60}+0.25 C_{80}$. |
| Primary benefit | Extra ranking ability for the same review cost. | $\Delta=A_{\rm coverage}-A_{\rm random}$. Show paired interval, individual budget differences and the common 100% anchor. |
| Label efficiency | Reviews needed to approach the full-data reference. | Define $b^*$ as the smallest tested budget that stays within 0.02 C of the fixed model's full-data C at that and every higher budget. Report $1-b^*/n$ and compare $b^*$ with random. Require a useful full-data reference. |
| Useful yield | How many events and usable comparisons each review buys. | $D/b$ and number of newly established strict comparisons divided by paid reviews. Pair counts are correlated. |
| Time-dependent AUROC | At horizon $t$, rank those who had cancer by $t$ above those event-free after $t$. | $P(\eta_i>\eta_j\mid T_i\le t,T_j>t)$ with half-credit ties and, where justified, censoring weights. This differs from an unweighted complete-case AUROC. |
| Brier score at time $t$ | Mean squared error of a probability forecast at a stated time. | For known binary status, $\mathrm{BS}_t=n_t^{-1}\sum_i(y_i(t)-\hat p_i(t))^2$. For survival use validated censoring weights, omitting unsupported horizons. |
| Training time | Time spent fitting the predictor. | Wall seconds from fit start to finish, reported as median and interquartile range on a named device. Separate data loading, representation, acquisition, inference and resampling. |
| Compute cost | Resources consumed for each comparison. | Report fit count, CPU core-hours, GPU-hours, peak RAM/VRAM, disk GB and $c_{\rm CPU}h_{\rm CPU}+c_{\rm GPU}h_{\rm GPU}+c_{\rm storage}m_{\rm GB}+c_{\rm transfer}g_{\rm GB}$, avoiding double counting bundled compute. |

Use the same scale at all checkpoints. With nominal budgets, a hypothetical curve of 0.56, 0.60 and 0.64 has $A=0.60$. For label-efficiency reporting, require full-data C above 0.55 as a provisional guard against “saving” labels by matching a useless reference. If uncertainty prevents an interpretable crossing, state that savings were unidentifiable. Treat a noninferiority claim as a distinct question requiring a justified margin and sufficient precision.

### 9.2 Three-year binary diagnostics

Use $y=1$ for observed oral cancer by year 3, $y=0$ if known cancer-free through year 3, and unknown if censored before then. The unweighted complete-status analysis targets only evaluable records. Report dropped subjects and compare with a censoring-weighted sensitivity where supported. Let TP, FP, TN and FN count true positives, false positives, true negatives and false negatives. Thresholds are purely for evaluating the model. Fix 0.5 for probability-producing classifiers and zero for a signed SVM margin. Do not select thresholds by looking at test patients.

| Metric | Plain-language question | Mathematical definition and caveat |
|---|---|---|
| AUROC | Does the model rank a positive higher than a negative? | Empirical probability of a higher positive score plus half the tie probability. 0.5 is chance ranking. Requires both classes. |
| AUPRC | Across thresholds, how well are positives retrieved without accumulating false positives? | Use noninterpolated average precision $\mathrm{AP}=\sum_k(R_k-R_{k-1})P_k$ over increasing recall. State this convention. Plot prevalence as a no-skill reference and show a permutation reference for small samples. |
| Precision / positive predictive value | Among flagged examples, how many had the event by three years? | $\mathrm{TP}/(\mathrm{TP}+\mathrm{FP})$. Depends on prevalence and the threshold. |
| Recall / sensitivity | Among actual positives, how many were detected? | $\mathrm{TP}/(\mathrm{TP}+\mathrm{FN})$. A single missed event matters greatly here. |
| Specificity | Among actual negatives, how many were left unflagged? | $\mathrm{TN}/(\mathrm{TN}+\mathrm{FP})$. One minus false-positive rate. |
| F1 | What is the harmonic balance of precision and recall? | $2\mathrm{TP}/(2\mathrm{TP}+\mathrm{FP}+\mathrm{FN})$. Omits true negatives and depends on the threshold. |
| Calibration | Among similar numerical forecasts, does observed frequency match? | Ideal $\mathbb E[Y\mid\hat p=p]=p$. Fit an exploratory intercept and slope from $\operatorname{logit} P(Y=1)=a+b\operatorname{logit}(\hat p)$, ideally $a=0,b=1$. Show uncertainty and counts. |

Report metrics with a zero denominator as **undefined**, including precision with no positive predictions. Provide raw confusion counts. Use [the AP definition](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.average_precision_score.html) and consider [class imbalance effects](https://pubmed.ncbi.nlm.nih.gov/25738806/). Avoid presenting accuracy alone. For Cox probabilities estimate $\hat p_i(t)=1-\hat S_0(t)^{\exp(\eta_i)}$ using the paid training records only. In this selected study, calibration is at most an internal diagnostic. Show one out-of-fold prediction per patient per repeat, preferably with a broad uncertainty band or at most three descriptive bins. Do not calibrate on external outcomes or fit an elaborate calibrator to 12 positives. Never show selected-sample probabilities as personalized disease risk.

### 9.3 Success ladder

These are **provisional decision thresholds for research**, chosen before experimentation. They are neither observed results nor validated clinical tolerances. Have the supervisor challenge the practical margin of 0.02 C and assess achievable precision by simulation before freezing it.

| Level | Required evidence | Defensible interpretation |
|---|---|---|
| Minimum credible study | Verified patient and temporal linkage, exact flow or documented corrections, zero detected split or budget violations, reproducible constant/grade/Cox controls, paired primary curves and uncertainty or a demonstrated feasibility limit. | A useful audit and benchmark even when no approach improves ranking. If the endpoint fails verification, limit the deliverable to an audit and simulated method study. |
| Target research result | As one possible positive outcome, $\Delta\ge0.02$ with credible paired 95% lower bound above zero, robustness to normalization and influential patients, useful full-model ranking, and no material increase in failures. Equally valuable is a well-supported explanation of instability across controlled scenarios. | Evidence of an internal advantage or a specific limitation under the registered design. No population risk claim. |
| Stretch | Repeat benefit on an independent endpoint-compatible cohort, or show robust useful gains over strong published controls across independently generated scenarios and more than one real acquisition task. Quantify extra compute per review saved. | Stronger transport evidence or methods evidence, with remaining limitations described separately. |

**Interpret negative findings in advance.** If the interval lies within $[-0.02,0.02]$ and interval validity is defensible, report evidence consistent with small differences for this setting. If it spans meaningful harm and gain, report insufficient precision. If random wins, test outlier selection, low event yield and censoring shift. If all models approach chance, inspect timing, mapping and signal strength without substituting a more convenient endpoint. If the molecular model ties grade alone, report no demonstrated incremental information. A reproducible demonstration that an apparent gain vanishes under fair evaluation can warrant publication.

## 10. Technical architecture

### 10.1 Software decisions

| Tool | Proposed use | Decision and constraint |
|---|---|---|
| Python, NumPy, Pandas, SciPy | Keyed tabular ingestion, vectorized scoring, model experiments, simulation and statistics. | Primary language and CPU stack. Validate merge cardinality and units explicitly. Prefer transparent functions to notebook-only state. |
| [Scikit-learn](https://scikit-learn.org/stable/) | Pipelines, logistic regression, SVM, forest, PCA, grouped splits and classification metrics. | Default conventional models. Build acquisition boundaries around the pipeline so labels remain masked. |
| [Scikit-survival](https://scikit-survival.readthedocs.io/en/stable/) or [lifelines](https://lifelines.readthedocs.io/en/latest/fitters/regression/CoxPHFitter.html) | Penalized Cox, baseline survival, censoring estimates and diagnostics. | Select one verified implementation for primary results. Cross-check a small fixture using [R survival](https://stat.ethz.ch/CRAN/web/packages/survival/index.html). Resolve ties and penalty scaling. |
| R and Bioconductor | GEO metadata reconciliation, platform-specific CEL processing and historical replication. | Small isolated environment with its own lockfile. Keep ID mappings identical across languages. |
| [XGBoost](https://xgboost.readthedocs.io/) | Shallow boosted trees. | Optional comparator. Use CPU and fix threads. |
| [PyTorch](https://docs.pytorch.org/tutorials/beginner/basics/intro.html) | Tiny MLP, transparent survival loss exercise and optional encoder inference. | Check gradients and numerical stability against an established implementation. Full risk sets fit comfortably in memory. |
| [Hugging Face](https://huggingface.co/docs/hub/main/en/model-cards) | Read model cards and retrieve eligible pinned weights when available. | Check vocabulary, licence, training overlap and revision, and review any custom model code. No arbitrary remote execution. |
| [Scanpy](https://scanpy.readthedocs.io/en/latest/api/preprocessing.html) and [AnnData](https://anndata.readthedocs.io/en/stable/generated/anndata.AnnData.html) | Optional annotated single-cell matrices, donor metadata and reference analyses. | Skip in the core. Keep raw sparse counts and transformed layers distinct. Never turn array rows into fictional cells. |
| [MLflow](https://www.mlflow.org/docs/latest/ml/tracking/) | Local experiment parameters, hashes, metrics and artifact lineage. | Start with versioned CSV/JSON plus a manifest. Add a local tracker when reruns multiply. |
| [Weights & Biases](https://docs.wandb.ai/) | Alternative dashboards for collaborating groups. | Optional alternative to MLflow. Avoid double logging. No hosted patient records, identifiers, model inputs or unreviewed metadata. |
| [FastAPI](https://fastapi.tiangolo.com/features/) | A future interface to approved aggregate data if static files are insufficient. | Omit initially. No uploads or patient prediction endpoint. |
| [Next.js](https://nextjs.org/docs/app/guides/static-exports) and TypeScript | Static interactive summary within nipuns.dev. | First inspect the existing site's stack. Reuse its framework if appropriate. No model training in a browser request. |
| Git/GitHub, lockfiles, pytest, Ruff, Jupyter, Matplotlib | Versioning, test automation, exploratory notes and figures. | Notebooks call tested modules. CI uses synthetic fixtures only. Pin Python, numerical dependencies, R, operating environment, threads and seeds. |

### 10.2 Student hardware and cost envelope

- **Core laptop.** Four CPU cores, 8 GB RAM minimum, 16 GB comfortable and 10–20 GB free disk. An $86\times29{,}096$ float64 array alone is about 20 MB before overhead. Many copies, raw arrays and parallel workers consume more. Use two or fewer workers until measured.
- **Optional single-cell work.** A dense float32 copy of $584{,}944\times27{,}402$ values is about 64 GB **before** overhead. Use sparse backed access or a donor-balanced subset. Plan 32 GB RAM and 40–80 GB scratch for larger extracts. Do not buy a GPU for this phase.
- **GPU gate.** No GPU is needed for the primary experiment. Only after compatibility checks, trial frozen inference on a small batch with roughly 16–24 GB VRAM and record actual peak usage. Token length and implementation determine memory. Stop if the only feasible option is substantial fine-tuning or unrestricted upload of protected data.
- **Cloud budgeting in USD.** [Google Cloud GPU pricing](https://cloud.google.com/products/compute/gpus-pricing?hl=en) lists an example T4 accelerator at USD 0.35/hour, excluding the host and ancillary charges. Use **USD 1–2 per provisioned hour** as a planning allowance. Ten hours plus a USD 5 storage/transfer allowance gives about USD 15–25. Confirm regional availability, rates, taxes and currency conversion before spending. Use a termination timer and delete only approved temporary resources after preserving permitted outputs. The base plan can proceed without university compute access.
- **Workload budget.** Ten repeats × three folds × five initializations = 150 trajectories per policy. Seven checkpoints give 1,050 checkpoint fits if all are executed. Refitting within batches, bootstraps and committees can multiply that by orders of magnitude. Benchmark one trajectory first. Estimate $H=\text{fits}\times\text{median seconds per fit}/3600$ plus preprocessing. Cache frozen features per fold, run full resampling on the primary contrast first, and scale optional experiments only after profiling. Report any simplification.

### 10.3 Proposed GitHub layout

This tree is a future design. Only this plan is being created now. Comments describe the contract for each path.

```text
OncoPredict/
├── PROJECT_PLAN.md              master decisions, phases and evidence
├── README.md                    scope, reproducible entry points and limitations
├── LICENSE                      approved licence for original code only
├── CITATION.cff                 authors, version and persistent release identifier
├── CONTRIBUTING.md              review, testing and data handling expectations
├── .gitignore                   excludes records, matrices, secrets, caches and weights
├── pyproject.toml               Python dependencies, tool configuration and entry points
├── uv.lock                      reproducible Python dependency resolution
├── Makefile                     named local targets for audit, tests, experiments and reports
├── .github/workflows/ci.yml     synthetic-only tests and documentation checks
├── configs/
│   ├── cohort.yaml              accessions, platform, time origin and inclusion rules
│   ├── features.yaml            mapping, set versions, coverage and transform policy
│   ├── protocol.yaml            estimands, seeds, budgets, fallback and scoring rules
│   ├── models.yaml              frozen model settings and permitted grids
│   ├── acquisition.yaml         candidate rule, committee and tie handling
│   └── simulation.yaml          generators, scenarios and Monte Carlo precision
├── docs/
│   ├── biology.md               glossary, timeline and endpoint reasoning
│   ├── evidence.csv             study matrix, cohort reuse and screening decisions
│   ├── protocol.md              locked analysis plan and amendments
│   ├── data_card.md             provenance, flow, data dictionary and access
│   ├── model_card.md            intended scope, metrics, subgroup limits and failures
│   ├── derivation.md            proof, counterexamples and algorithm comparisons
│   └── decisions/               dated technical and scientific decisions
├── data/
│   ├── sources.tsv              public acquisition instructions and checksums only
│   ├── raw/                     ignored immutable originals
│   ├── interim/                 ignored mappings and QC flags
│   ├── processed/               ignored model-ready baseline features
│   ├── restricted/              separately protected keys and outcome vault, outside Git
│   └── synthetic/               redistributable toy fixtures without patient information
├── r/
│   ├── renv.lock                R and Bioconductor versions
│   ├── preprocess_arrays.R      platform-specific normalization and mapping
│   └── reference_survival.R     independent survival fixture or replication
├── src/oncopredict/
│   ├── __init__.py              package metadata
│   ├── cli.py                   controlled pipeline entry points
│   ├── provenance.py            manifests, run IDs, schema and input hashes
│   ├── cohort.py                sample joins, endpoint validation and exclusions
│   ├── splits.py                patient partitions and overlap assertions
│   ├── oracle.py                paid label ledger, isolated from model feature access
│   ├── features/                array transforms, rank scores, transfer adapters
│   ├── models/                  reference, survival, classification and neural wrappers
│   ├── acquisition/             random, distance, coverage, uncertainty and proposed rule
│   ├── experiments/             runners for reproduction, acquisition and simulation
│   ├── evaluation/              metrics, paired resampling, robustness and calibration
│   └── reporting/               auditable figures and aggregate export allowlist
├── notebooks/                   numbered exploratory narratives, no sole copy of logic
├── tests/
│   ├── fixtures/                tiny synthetic cohorts with hand-computed answers
│   ├── test_cohort.py           joins, time origin, censoring and horizons
│   ├── test_leakage.py          disjoint patients and transform fit boundaries
│   ├── test_acquisition.py      masking, costs, fallbacks and coverage identities
│   ├── test_metrics.py          strict pairs, ties, AP and paired differences
│   └── test_release.py          reproducibility, file schema and disclosure checks
├── runs/                        ignored fold artifacts, predictions, logs and timings
├── reports/
│   ├── feasibility.md           acceptance gate and unresolved joins
│   ├── reproduction.md          source-by-source deviations and blockers
│   ├── figures/                 approved diagrams and aggregate plots
│   └── tables/                  approved counts, model and robustness tables
├── paper/                       later outline, bibliography, reporting and reviewer checks
├── release/                     reviewed aggregate JSON, schema and version manifest
├── web/                         optional site module, components and accessibility tests
└── api/                         optional read-only aggregate service and contract tests
```

A run ID should resolve to dataset hashes, protocol hash, code commit, feature definitions, permitted training IDs or private split hash, initialization, query ledger, model parameters, hardware, wall times, warnings and metrics. Never make the private join key, patient predictions or raw clinical fields dependencies of a public website. Git ignore rules prevent accidental staging only. Use actual filesystem access controls and permitted storage.


## 11. Phased implementation roadmap

**How to delegate a future phase.** Give an implementer this plan, the numbered brief, the approved inputs and the preceding phase's acceptance record. Request only the listed scope, a change summary, test evidence, remaining uncertainty and a decision for the next phase. Each phase ends with a student explanation of the scientific choices. No later phase can silently change the subject unit, baseline, endpoint or primary comparison. Hours are student effort including the corresponding learning exercises. Time waiting for access, supervision or peer review is extra.

```text
0 Foundations → 1 Evidence → 2 Verification → 3 Cohort → 4 Features → 5 Baselines
                                │                          │              │
                       endpoint failure                    ├─→ 6 Reproduction
                                ↓                          └─→ 7 Transfer gate
                    audit and simulation                                  ↓
           8 Selection design → 9 Proposed rule on simulations → freeze → 10 Validation
                          └────────── primary comparison only ──────────┘      │
                                                              11 Paper ←──────┤
                                                              12 Demo  ←──────┘
```

Phases 6 and 7 are separable. Neither blocks a valid simple-model benchmark. Phase 8 specifies and tests the acquisition engine on toy data before Phase 9. If Phase 9 starts after seeing the primary comparison, all new-method results are explicitly exploratory.

### Phase 0 — Scientific background and foundational learning · 14–22 h

| Brief field | Assignment |
|---|---|
| Objective | Understand why a pre-event specimen, patient-level outcome and censoring determine what can be predicted. |
| Required knowledge | Basic calculus, vectors, conditional probability and introductory programming. Learn the terminology of Section 2. |
| Prerequisites | This plan, paper access and a notebook for hand calculations. No biological files needed. |
| Dependencies | None. |
| Technical tasks | Draw oral and bronchial timelines. Define normal, dysplastic, in situ and invasive tissue. Work out five small survival records by hand. Compare microarray, bulk RNA and single-cell units. Explain the logit, Cox risk set and difference between prediction and mechanism. |
| Proposed files | `docs/biology.md`, `docs/decisions/000-scope.md`, `notebooks/00_hand_examples.md`. |
| Expected outputs | Glossary, annotated timeline, patient-unit decision and solved examples. |
| Likely challenges | Confusing lesion progression with person-level cancer, or censoring with absence of disease. |
| Tests | Have another person change an event time and check that the student updates horizon labels and comparable pairs unaided. |
| Measurable criterion | Correctly classify all five hand examples and justify exclusion of cell-level prediction in under three minutes. |
| Completion | Student can explain every variable in the primary estimand and distinguish observed biology from a proxy. |
| Go/no-go | If time zero or censoring is unclear, repeat the worked examples before defining data contracts. |

### Phase 1 — Literature review and gap verification · 12–20 h

| Brief field | Assignment |
|---|---|
| Objective | Verify that the proposed contribution answers an unresolved, measurable question. |
| Required knowledge | Searching PubMed, reading Methods and supplements, distinguishing internal and external validation. |
| Prerequisites | The matrices in Section 3, hypotheses in Section 4 and a citation manager. |
| Dependencies | Phase 0 concepts. |
| Technical tasks | Rerun each search family. Trace forward and backward citations from Saintigny, Guo, Teixeira, Sathasivam, active Cox and budgeted follow-up work. Extract time origin, selection mechanism, patient count, outcome cost and external evidence. Collapse preprint/journal duplicates. Build a map of studies sharing patients. Write the strongest alternative explanation for each proposed contribution. |
| Proposed files | `docs/evidence.csv`, `docs/search_log.md`, `paper/references.bib`, `docs/decisions/001-gap.md`. |
| Expected outputs | Screened evidence matrix and a one-page claim with explicit falsifiers. |
| Likely challenges | Similar titles, recycled cohorts, absent protocols and apparent gains on surrogate tasks. |
| Tests | Check article identifiers against publisher records and every numerical claim used to justify the main experiment against its source table. |
| Measurable criterion | At least five closest methods compared on the same seven fields, and one documented reason each does or does not already answer the question. |
| Completion | A reader can identify the closest precedent, one primary contrast and the unsupported claims. |
| Go/no-go | If a direct duplicate exists, prioritize independent reproduction, censoring stress tests or a documented discrepancy. Drop any unsupported novelty claim. |

### Phase 2 — Dataset verification and feasibility · 10–18 h

| Brief field | Assignment |
|---|---|
| Objective | Establish a defensible cohort and permitted analysis before acquiring expression matrices for modelling. |
| Required knowledge | GEO structure, metadata joins, clinical timelines, ethics review and sampling bias. |
| Prerequisites | Data source register, the audit counts in Section 5 and proposed scope. |
| Dependencies | Phases 0–1. |
| Technical tasks | Inspect current series and platform records. Reproduce baseline/month-three and event tables from metadata. Confirm observation origin and timing against the paper. Check that published patient and sample counts coincide for the oral study. Investigate UCL supplementary IDs, respiratory outcome linkage and UK archive availability. Decide the review and data-use route with a supervisor. Draft the endpoint, fallback and acquisition rules. |
| Proposed files | `data/sources.tsv`, `configs/cohort.yaml`, `docs/data_card.md`, `reports/feasibility.md`. |
| Expected outputs | Accession hierarchy, field dictionary, missing-link register and explicit go/no-go memo. |
| Likely challenges | Ambiguous titles, sample names containing labels, absent patient keys or inconsistent clinical definitions. |
| Tests | Independently reconcile the 86 records, the 62/24 time split and the 21/41 baseline event split. Verify that 138 lung assays are never interpreted as 138 people. |
| Measurable criterion | Every proposed primary record has a defensible person, biopsy time and event/censor interpretation, or a recorded exclusion. Revisit design if fewer than 15 baseline events or fewer than five per planned test fold remain. |
| Completion | Eligibility, permitted use and primary time zero have a written basis. Counts match or discrepancies are resolved before locking. |
| Go/no-go | Unresolved origin or grouping blocks prognosis. Follow Section 5.4. The event floor addresses feasibility. It cannot establish adequate statistical power. |

### Phase 3 — Data acquisition and exploratory analysis · 10–16 h

| Brief field | Assignment |
|---|---|
| Objective | Produce a reproducible, versioned and auditable study population. |
| Required knowledge | Tab-separated files, compression, schemas, checksum verification, missingness and descriptive plots. |
| Prerequisites | Accepted Phase 2 decision and permitted storage. |
| Dependencies | Phase 2. |
| Technical tasks | Initialize the minimal repository and environments. Retrieve only approved public data. Hash inputs. Parse accession columns by key, create opaque IDs, separate features and follow-up, document raw fields and units. Plot distributions of observation time and missingness. Compare composition by scheduled biopsy time. Review duplicates, gross anomalies and processing provenance. Avoid screening gene associations. |
| Proposed files | `pyproject.toml`, `uv.lock`, `.gitignore`, `src/oncopredict/{provenance,cohort}.py`, `tests/test_cohort.py`, `notebooks/03_cohort.ipynb`, `reports/figures/flow.svg`. |
| Expected outputs | Immutable manifest, private keyed cohort, data quality report and participant flow. |
| Likely challenges | Multiple annotation rows sharing a header, mixed numeric encodings, transcription errors and changing upstream releases. |
| Tests | Reject duplicate joins, negative durations, event after recorded censoring and missing required fields. Confirm later events are known negatives at earlier horizons. Rebuild from a clean local cache. |
| Measurable criterion | Zero unmatched retained samples, one primary row per person, totals identical on repeat and no patient data staged in Git. |
| Completion | A reviewer can account for every retained and excluded participant from accession to model input. |
| Go/no-go | Stop if incorrect sample linkage could change outcome assignments. Resolve discrepancies before studying model performance. |

### Phase 4 — Preprocessing and feature engineering · 16–28 h

| Brief field | Assignment |
|---|---|
| Objective | Create frozen feature transformations and verifiable patient boundaries. |
| Required knowledge | Matrix orientation, gene annotation, normalization, rank statistics and train/test separation. |
| Prerequisites | Cohort manifest, permission to use chosen sets, explicit normalization path. |
| Dependencies | Phases 2–3. |
| Technical tasks | Pin probe mapping, unmapped and duplicated counts, coverage and rank algorithm. Freeze eligibility, split hashes and master seeds. Implement training-only transformations and held-out application. Compare a processed-matrix workflow with a raw, frozen preprocessing route when supported. Check quality/batch associations at the appropriate stage. Amend the data card. |
| Proposed files | `configs/{features,protocol}.yaml`, `src/oncopredict/splits.py`, `src/oncopredict/features/{mapping,ranks,transforms}.py`, `tests/test_leakage.py`, optional `r/{renv.lock,preprocess_arrays.R}`. |
| Expected outputs | Two-score feature table, feature mapping ledger, disjoint folds, normalization qualification and leakage tests. |
| Likely challenges | Renamed symbols, missing pathways, panel bias and dependence among jointly normalized samples. |
| Tests | Introduce extreme synthetic test values and verify training parameters stay identical after the fixed input boundary. Reordering samples or permuting outcomes must leave fixed scores unchanged. Check tied ranks and constant columns. |
| Measurable criterion | 100% disjoint patient sets, no nonfinite inputs, both gene sets pass frozen thresholds and hand scores match to numerical tolerance. |
| Completion | Each feature has an availability date, definition and provenance. External transformations have a declared support level. |
| Go/no-go | If coverage fails, investigate mapping independently of outcomes. If only joint preprocessing works, keep a retrospective benchmark and drop the independent-processing claim. |

### Phase 5 — Baseline machine learning · 18–30 h

| Brief field | Assignment |
|---|---|
| Objective | Demonstrate correct prediction and evaluation with the smallest reasonable models. |
| Required knowledge | Penalized likelihood, proportional hazards, binary classification and cross-validation. |
| Prerequisites | Frozen features, patient folds, labels isolated from fitting until authorized, and draft protocol. |
| Dependencies | Phase 4. |
| Technical tasks | Build constant and grade controls, ridge Cox, three-year logistic regression, then capacity comparators if supported. Implement strict-pair C and horizon scoring. Match loss scaling on a known example. Freeze primary choices before viewing real outcome scores. Keep an evaluator separate from training. Record every failure. |
| Proposed files | `configs/models.yaml`, `src/oncopredict/models/{reference,cox,binary,neural}.py`, `src/oncopredict/evaluation/metrics.py`, `tests/test_metrics.py`, `r/reference_survival.R`. |
| Expected outputs | Tested wrappers, full-budget reference predictions and a model comparison table. |
| Likely challenges | Reversed hazard direction, survival tie conventions, overly flexible models and unstable calibration. |
| Tests | Perfect, reverse and tied toy risks must give 1, 0 and 0.5 when pairs exist. Compare a small fit with a second implementation under equivalent penalties. Check prediction row order. |
| Measurable criterion | All fixtures pass, repeated fixed runs agree within declared tolerance, and every held-out prediction traces to a permitted training split. |
| Completion | Baseline results are reproducible with no dependence on manual notebook execution or score-based model changes. |
| Go/no-go | A weak baseline does not authorize searching the test folds for a different endpoint. Debug unexpected perfection or leakage before any biological interpretation. |

### Phase 6 — Reproduce a published analysis · 12–24 h

| Brief field | Assignment |
|---|---|
| Objective | Learn what can and cannot be recovered from the published study, including the impact of its population definition. |
| Required knowledge | CoxBoost or penalized Cox, reporting conventions, external validation and reproducibility. |
| Prerequisites | Study Methods, supplements, source sample register and historical preprocessing description. |
| Dependencies | Phases 1, 3 and 4. Compare model results after Phase 5. |
| Technical tasks | Reconstruct the Saintigny inclusion flow and 35/51 outcome distribution. Locate the 29-transcript mapping and published error definition. Attempt one prespecified figure or error calculation only if weights, time scale and evaluation procedure are available. Compare all-86 and baseline-only settings as distinct experiments. Audit Guo's selection and resampling description. |
| Proposed files | `src/oncopredict/experiments/reproduce.py`, `configs/reproduction.yaml`, `reports/reproduction.md` and a separate reference run manifest. |
| Expected outputs | Original versus recovered table with units, deviations, numerical tolerances and reasons for non-reproduction. |
| Likely challenges | Missing coefficients, incompatible software, cohort reuse and incomplete reporting of fold generation. |
| Tests | Verify original sample numbers, identifier mapping, sign and scale of available weights. Check that no published signature developed on these people enters the primary predictor. |
| Measurable criterion | Reproduce the population table exactly or provide a verified discrepancy, and account for every ingredient needed for one targeted numerical result. |
| Completion | Assign each target “reproduced”, “approximate reanalysis” or “blocked” with evidence. |
| Go/no-go | Do not reverse-engineer parameters until a number matches. Missing materials justify a transparent partial reproduction. |

### Phase 7 — Transfer and foundation-model eligibility · 4–8 h review, optional 20–36 h integration

| Brief field | Assignment |
|---|---|
| Objective | Determine whether a pretrained representation is a valid and affordable comparator. |
| Required knowledge | Transfer learning, counts versus log intensities, tokenization, attention, gene vocabulary and donor pooling. |
| Prerequisites | Model cards, licence, training data descriptions, feature contract, compute cap and a simple head. |
| Dependencies | Phases 1, 4 and 5. |
| Technical tasks | Assess MultiPLIER, BulkFormer, scGPT, Geneformer and scFoundation against actual inputs. Pin model revisions. Check for target-study overlap. For an eligible model, verify preprocessing on a documented example, freeze it, cache embeddings per permitted fold and reduce dimensions using training profiles only. Compare with PCA and frozen random features. If only the atlas fits, keep the exercise separate. |
| Proposed files | `docs/decisions/007-transfer.md`, optionally `configs/transfer.yaml`, `src/oncopredict/features/transfer.py` and `tests/test_transfer.py`. |
| Expected outputs | Eligibility matrix and, only if justified, an independently reproducible representation comparison. |
| Likely challenges | Input shift, absent checkpoints, prohibitive memory, nonredistributable artefacts and hidden pretraining overlap. |
| Tests | Check feature alignment, deterministic inference, missing-token fractions, reasonable memory use, documented pooling and independence from test labels. |
| Measurable criterion | Every considered model has a supported/rejected/unknown decision and a source. Every executed model passes its input contract and has a matched simple comparator. |
| Completion | Written decision plus resource measurement if executed. A well-supported rejection completes this phase. |
| Go/no-go | No direct use of single-cell encoders on array vectors without independent evidence for that mapping. Move to Phase 8 regardless. |


### Phase 8 — Data-efficient learning experiments · 18–30 h

| Brief field | Assignment |
|---|---|
| Objective | Build a fair retrospective record-review simulation and its controls. |
| Required knowledge | Sampling without replacement, finite-population reasoning, entropy, distances, reproducible random numbers and submodularity. |
| Prerequisites | Tested fixed model, explicit cost unit, sealed evaluator and query-budget table. |
| Dependencies | Phases 4–5. Phase 7 is optional. |
| Technical tasks | Implement the oracle and immutable acquisition ledger, common prefixes, random, coverage, diversity and uncertainty rules. Enforce exactly one charge per newly reviewed record. Test small-budget failures and checkpoint boundaries. Implement simple synthetic scenarios and matched random pathways. Freeze the primary protocol before releasing curves to the researcher. |
| Proposed files | `src/oncopredict/oracle.py`, `src/oncopredict/acquisition/{random,coverage,uncertainty}.py`, `src/oncopredict/experiments/{replay,simulate}.py`, `configs/{acquisition,simulation}.yaml` and `tests/test_acquisition.py`. |
| Expected outputs | Verified simulation engine, example ledger, primary comparison manifest and compute forecast. |
| Likely challenges | Accidentally revealing follow-up length, overspending when censored, and unstable fitting with very few labels. |
| Tests | Mutate all still-hidden outcomes while holding the split fixed. The next query must stay identical. Verify unique acquisitions, common prefixes, exact sizes, no test IDs, unchanged hidden feature order and identical fixed-model full-budget results. |
| Measurable criterion | Zero violations on every test scenario, all seven budgets accounted for, and each policy produces a complete row or explicit failure reason at each checkpoint. |
| Completion | A second person can reconstruct every label cost and every decision allowed by the protocol. |
| Go/no-go | If the oracle leaks, discard affected comparisons and correct the boundary. Do not interpret adaptive results from corrupted runs. |

### Phase 9 — Develop and challenge the mathematical hypothesis · 20–36 h

| Brief field | Assignment |
|---|---|
| Objective | Determine whether estimated order information adds value beyond coverage. |
| Required knowledge | Conditional probability, expected information gain, censoring distributions, greedy optimization and algorithmic complexity. |
| Prerequisites | Closest-method comparison, synthetic data generator and benchmark policies. |
| Dependencies | Phases 1 and 8. No real primary comparison need be viewed. |
| Technical tasks | Derive the rule in Section 7 and check independence assumptions. Compare exact and greedy solutions on tiny pools. Simulate no signal, strong signal, censoring dependence, enrichment, rare groups and non-proportionality. Freeze parameters on design scenarios. Reserve new scenarios for evaluation. Implement fallback counters, committee diagnostics and ablations. |
| Proposed files | `docs/derivation.md`, `src/oncopredict/acquisition/order_utility.py`, `tests/test_order_utility.py` and `reports/tables/simulation_design.csv`. |
| Expected outputs | Derivation, prior-art comparison, falsifiable predictions, stress-test plan and locked experimental variant. |
| Likely challenges | Too few event anchors, bootstrap instability, untested conditional independence and methods that collapse to the same order. |
| Tests | Verify probability sums and ranges, hand example, monotonic coverage, diminishing returns, identical committee limit, tie convention and marginal-gain calculations. Compare empirical and predicted resolvability on synthetic data. |
| Measurable criterion | Every predeclared edge case passes. Report fraction of active decisions, agreement with coverage, and uncertainty for each synthetic scenario. |
| Completion | A reviewer can reproduce the mathematics and identify exactly when the rule reduces to a baseline. |
| Go/no-go | If an equivalent method already exists, relabel as replication. If no credible proxy can be estimated, present the failed mechanism and retain the main benchmark. |

### Phase 10 — Experimental validation and statistical analysis · 24–42 h

| Brief field | Assignment |
|---|---|
| Objective | Produce one auditable estimate with uncertainty and determine its scope. |
| Required knowledge | Resampling, censored evaluation, model selection bias, multiplicity and external validation. |
| Prerequisites | Locked protocol, intact test evaluator, versioned features and audited acquisition engine. |
| Dependencies | Phases 5 and 8. Include 6, 7 and 9 only where eligible. |
| Technical tasks | Run locked comparisons, collect predictions before scoring, aggregate strict-pair counts and integrate curves. Estimate the primary interval, assess coverage in simulations and check controls, exclusions, calibration, batch, influence, event yield and pipeline cost. Perform independent validation once, if admissible. Rebuild one full run from a clean environment. |
| Proposed files | `src/oncopredict/evaluation/{resampling,robustness,calibration}.py`, `src/oncopredict/reporting/figures.py`, `reports/tables/primary.csv`, `reports/validation.md`, `docs/model_card.md`. |
| Expected outputs | Paired effect, interval and its assumptions, complete learning curves, uncertainty, negative controls, sensitivity matrix and exclusion log. |
| Likely challenges | Few independent events, inconclusive intervals, unavailable external outcomes and long resampling runs. |
| Tests | Verify bootstrap duplicate handling, overlap, control statistics and full-budget agreement. Compare regenerated tables with saved hashes or numeric tolerances. |
| Measurable criterion | Every registered comparison is reported or explicitly unavailable. All claims have a denominator, reference run and uncertainty qualification. |
| Completion | Independent review of patient separation, budget fairness, estimates and calibration limits. |
| Go/no-go | If assumptions fail, retain descriptive estimates, omit formal significance and document why stronger inference is unavailable. |

### Phase 11 — Research paper development · 16–30 h

| Brief field | Assignment |
|---|---|
| Objective | Convert verified evidence into an appropriate poster, report or submission. |
| Required knowledge | Scientific writing, prior-art attribution, reporting checklists and transparent uncertainty. |
| Prerequisites | Completed validation report, reproducible tables, data-use decision and evidence matrix. |
| Dependencies | Phases 1, 6 and 10, including a documented blocked reproduction where applicable. |
| Technical tasks | Rerun the literature search. Specify the claim in one sentence. Match the endpoint to every figure and table. Draft a paper only after evidence review. Complete reporting and bias checklists, verify references and author contributions, and request supervisor critique. |
| Proposed files | `paper/{outline.md,references.bib,reporting.md,claims.csv}`, later `paper/manuscript.md`, `CITATION.cff` and `README.md`. |
| Expected outputs | Claim-to-evidence table, internally reviewed report and publication decision. |
| Likely challenges | Overstated novelty, cohort reuse, pressure to report only favourable runs and inappropriate clinical wording. |
| Tests | Every numerical statement reconciles to a versioned artifact. Ask a reader to identify the endpoint, patient count, sampling process, negative findings and principal limitation from the abstract alone. |
| Measurable criterion | Zero untraceable performance claims, all applicable checklist items addressed or justified, and at least one independent technical critique before submission. |
| Completion | A report suitable for its chosen audience, with limitations and an explicit record of approvals still needed. |
| Go/no-go | Submit for review only when Section 14 criteria are met. Otherwise produce an undergraduate research report with reproducible appendices. |

### Phase 12 — Interactive research demonstration · 12–24 h

| Brief field | Assignment |
|---|---|
| Objective | Make the question, mathematics and uncertainty understandable on nipuns.dev. |
| Required knowledge | Static data interfaces, TypeScript, visualization, disclosure control and accessibility. |
| Prerequisites | Approved aggregate artifacts, synthetic examples, data-use review and stable study version. |
| Dependencies | Phase 10 and a claims review from Phase 11. Independent of journal acceptance. |
| Technical tasks | Inspect site conventions. Produce a versioned allowlist of public fields. Create the smallest useful learning-curve explorer, cohort flow and toy acquisition animation or stepper. Add accessible table equivalents and visible limitations. Test a local preview and draft release notes. |
| Proposed files | `src/oncopredict/reporting/export.py`, `release/{schema.json,summary.json,manifest.json}`, `web/` components in the site's conventions and `tests/test_release.py`. |
| Expected outputs | Static research demonstration ready for owner review. |
| Likely challenges | Inferring private cases from filters, misleading personalised probabilities and metrics drifting from the report. |
| Tests | Inspect exported assets and network requests for patient data. Verify keyboard navigation, narrow screens, accessible labels, reduced motion and numerical agreement with the report. |
| Measurable criterion | Zero record-level clinical exports, no place to submit health data, and all displayed real metrics trace to the approved manifest. |
| Completion | A reviewer can explain the study without mistaking the demonstration for a medical service. |
| Go/no-go | If release terms or interpretations are uncertain, publish no real data. Retain a local synthetic-only preview until approved. |


## 12. Personal learning roadmap

Aim to explain each step from data to conclusion without opening the code. Allocate roughly a quarter of core hours to reading, pencil-and-paper work and teaching the idea back. Your mathematics background is particularly useful for checking what a method estimates, proving the coverage property and explaining when the estimates fail.

### 12.1 Seven parallel subjects

| Subject | Learn in this order | Resource and practical exercise | Mastery check |
|---|---|---|---|
| Mathematics | Vectors, dot products, orthogonal projection, eigenvalues, singular values, gradients, convexity, greedy optimization. | [MIT 18.06](https://ocw.mit.edu/courses/18-06-linear-algebra-spring-2010/) and [Wei et al.](https://proceedings.mlr.press/v37/wei15.html). For four synthetic vectors calculate cosine, radial similarity, PCA direction and the first two coverage choices. | Explain how high-dimensional correlation limits identifiability. Prove diminishing returns without referring to code. |
| Statistics | Conditional probabilities, sampling distributions, bootstrap, selection bias, censoring, Kaplan–Meier, Cox likelihood, concordance, calibration, uncertainty and missingness. | [Harvard Stat 110](https://stat110.hsites.harvard.edu/), [Introduction to Statistical Learning](https://www.statlearning.com/) survival and resampling chapters, and [survival evaluation examples](https://scikit-survival.readthedocs.io/en/stable/user_guide/evaluating-survival-models.html). Work a five-person life table by hand. | Derive a partial-likelihood contribution and explain how loss to follow-up changes the pairs that can be compared. |
| Artificial intelligence | Train/test separation, inductive bias, regularization, margin learning, ensembles, acquisition, information theory and model evaluation. | [ISLP](https://www.statlearning.com/), [Gal et al.](https://proceedings.mlr.press/v70/gal17a.html) and [BatchBALD](https://proceedings.neurips.cc/paper_files/paper/2019/hash/95323660ed2124450caaac2c46b5ed90-Abstract.html). Compute entropy and model disagreement for two committees with the same mean. | Explain why selecting the least certain patients can repeatedly buy almost identical information. |
| Deep learning | Forward pass, chain rule, backpropagation, optimization, overfitting, embeddings, attention, pretraining, freezing and adaptation. | [PyTorch fundamentals](https://docs.pytorch.org/tutorials/beginner/basics/intro.html) and [Deep Learning](https://www.deeplearningbook.org/). Differentiate a two-input neuron. Later reproduce a tiny model's gradient by finite differences on toy data. | Count trainable parameters and justify a neural comparator relative to 14 training events. Explain why pretraining might hurt. |
| Genetics and oncology | DNA, RNA, coding and regulation, somatic change, tissue architecture, clonal evolution, field effects and invasion. | [NHGRI](https://www.genome.gov/genetics-glossary/Gene-Expression), [NCI](https://www.cancer.gov/about-cancer/understanding/what-is-cancer) and [Teixeira et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7614970/). Draw a biopsy with several cell populations and two competing explanations for a signal. | Distinguish an expression change from a mutation and a later cancer diagnosis from proof of cellular ancestry. |
| Computational biology | Probe annotation, gene identifiers, read counts, depth normalization, batch structure, tissue mixture, donor grouping, pseudobulk and lineage limits. | [Bioconductor RNA-seq workflow](https://bioconductor.org/packages/release/bioc/html/rnaseqGene.html), [single-sample scoring](https://pubmed.ncbi.nlm.nih.gov/30400809/) and [HLCA](https://data.humancellatlas.org/hca-bio-networks/lung/atlases/lung-v1-0). Manually map six hypothetical probes to three genes and pool regions by patient. | Identify exactly which preprocessing steps can share information across samples and why library-size normalization does not apply to RMA arrays. |
| Scientific methodology | Specific estimands, causal versus predictive claims, source criticism, preregistration, reproducibility, reporting bias and authorship. | [TRIPOD+AI](https://www.bmj.com/content/385/bmj-2023-078378) and [PROBAST+AI](https://pubmed.ncbi.nlm.nih.gov/40127903/). Critique one paper against both and write a claim you would retract if a falsifier occurred. | Explain the difference between an exploratory finding, an internal test and independent validation. |

### 12.2 Student checkpoint before each handoff

| Phase | Exercise the student should complete independently |
|---|---|
| 0 | Draw one cell, one lesion, two biopsies and one patient. State what each can and cannot tell you. |
| 1 | Give a five-minute explanation of the two nearest competitors and why each one's endpoint matters. |
| 2 | Reconstruct the clinical timeline and count how many baseline and later samples can support each target. |
| 3 | Explain a failed many-to-many join and demonstrate how it could duplicate outcomes. |
| 4 | Compute an expression midrank score with a tie. Show how a single held-out outlier can change a global scaler. |
| 5 | Write the Cox denominator for an event at time two with one earlier censor. Derive the gradient of binary cross-entropy with respect to the logit. |
| 6 | Find a reported metric's denominator, units, cohort and fold procedure. Identify the first missing detail required to reproduce it. |
| 7 | Trace one sample through an encoder's input contract and count how many biological units its output actually represents. |
| 8 | Design a test that reveals an oracle using an unpaid follow-up time. Compute the probability of no initial events. |
| 9 | Derive the pair score and greedy bound. Construct an example where all informative-looking patients belong to one biased batch. |
| 10 | Explain why 150 replay trajectories cannot be treated as 150 clinical cohorts. Interpret intervals consistent with improvement and harm. |
| 11 | Present one result, one limitation and one alternative explanation to a skeptical reader. Support every number without relying on an AI summary. |
| 12 | Explain one curve to a first-year student and a statistician, including uncertainty and why it should not guide care. |

### 12.3 Technical interview and oral defence questions

1. How would the target change if a lesion regressed locally but a cancer appeared elsewhere two years later?
2. Why is the 86-patient cohort unsuitable for directly estimating population incidence? Why does selecting only baseline biopsies not fully correct this?
3. Work out $P(\text{zero events})$ in nine draws without replacement. Why would balancing those draws using the hidden labels invalidate the experiment?
4. What changes when the prediction is made three months after enrolment? Define landmark analysis and delayed entry.
5. Why do two patients with identical expression ranks but different absolute abundance receive the same rank score? When is that undesirable?
6. Derive the partial likelihood for three observed event times, including one tied time. Why is there no separately identifiable intercept in the Cox score?
7. When could a model have a good C-index but poor calibration? What happens to AP when event prevalence changes?
8. Compare random forests, boosting, a linear SVM and a small MLP when independent events are scarce. Which inductive bias would you prefer and why?
9. What is the difference between the entropy of the mean prediction and the mean entropy? Can a model be confidently wrong due to domain shift?
10. How do mutation, inflammation and an altered cell mixture each generate an apparent expression signature?
11. Why might an atlas of half a million cells contribute zero labels for a new study of 62 people?
12. Which parts of preprocessing, tuning or pretraining can reveal the future or information from another fold?
13. Which part of the greedy approximation proof breaks after the next model update? Does a higher surrogate value imply better discrimination?
14. What are the sampling units in a confidence interval for two active learning policies? What uncertainty is missed if predictions are held fixed?
15. If a proposed rule wins in simulation and loses on the real cohort, what claims are still defensible? What evidence would change your mind?

**AI assistance rule.** Attempt each derivation and design test yourself first. Ask an AI assistant for counterexamples, test ideas and review. Keep a small log of suggested changes, accepted reasoning and verification. Rebuild the oracle, one metric and the simple predictor on toy data without assistance before authorizing a complex extension. If you cannot explain a module, it is unfinished.

## 13. Risk register

Likelihood and severity are qualitative judgments before mitigation. **H** high, **M** medium, **L** low. Reassess after Phases 2, 5 and 10. A high-severity issue about validity or participant data overrides schedule goals.

| Risk | Likelihood | Severity | Early warning and mitigation | Contingency |
|---|---|---|---|---|
| No true future cell labels | H | H | Audit for lineage and dated outcomes before counting cells. | Keep the patient endpoint. Explicitly retire individual-cell forecasting from this release. |
| Inadequate longitudinal linkage | M | H | Reconcile each event, time origin and baseline specimen. Check for outcome-selected visits. | Restrict to verified cases or switch to a documented simulation and feasibility report. |
| Limited novelty | H | M | Repeat the forward-citation search and compare formulas, exact query objects and assumptions. | Make replication, bias or boundary conditions the research contribution. |
| Insufficient independent events | H | H | Tabulate events per fold, expected yield and comparable pairs. Simulate attainable precision. | Drop low-budget comparisons and high-capacity models. Do not increase sample size by duplicating tissue. |
| Overfitting and researcher flexibility | H | H | Lock one estimand, two scores, one main contrast and negative controls. | Separate all post-hoc experiments and report the initial result. |
| Patient, timing or feature leakage | M | H | Test participant intersections, future columns, preprocessing boundaries, adaptive masking and pretraining provenance. | Invalidate contaminated outputs, repair and rerun. If no untouched evaluation remains, mark exploratory. |
| Batch or site predicts outcome | H | H | Record platform, quality and collection proxies. Compare quality-only models and within-batch results. | If perfectly confounded, abandon biological attribution and seek external replication. |
| Selective follow-up and outcome enrichment | H | H | Inspect censor distributions, analyst-defined eligibility, failed reviews and weighting assumptions. | Restrict interpretation to the observed study, add missingness scenarios, withhold absolute-risk estimates. |
| Poor generalization | H | H | Test assay shift, endpoint compatibility and site or exposure differences before transport. | Leave results explicitly internal. Publish negative transfer or a failed mapping. |
| Biological misunderstanding | M | H | Get an oral pathology or oncology review of the outcome dictionary, tissue interpretation and discussion. | Revise scope or remove mechanistic statements. Never describe a coefficient as an intervention target. |
| Model incompatibility or compute limits | M | M | Gate any foundation model on input compatibility, licences, memory and a timing profile. | Retain simple features and CPU results. Use synthetic demonstrations for the model concepts. |
| Invalid significance or selective reporting | H | H | Model patient dependence, avoid fold-level tests, separate uncertainty sources and list the full experiment inventory. | Withhold nominal p-values, report uncertainty descriptively and seek statistical review. |
| Acquisition causes unequal representation | M | H | Compare selection frequency, dropout and follow-up opportunity by available baseline groups. Avoid interpreting tiny subgroups. | Present the imbalance, add random exploration sensitivity, and reject operational deployment. |
| Reproducibility failure | M | H | Pin inputs, environments, seeds and report scripts. Schedule an independent clean rerun. | Reduce the matrix to a reliably executable subset and mark unavailable results. |
| Access or confidentiality breach | L | H | Review rights before linkage, keep keys isolated, use synthetic CI and audit the export allowlist. | Stop release, restrict access and follow applicable institutional procedures with the supervisor. |
| Clinical misinterpretation | M | H | No case intake, traffic-light decisions, patient-facing probabilities or treatment advice. Test the wording with a new reader. | Withdraw or replace confusing views with synthetic examples only. |
| Excessive reliance on generated code | M | H | Require derivations, hand fixtures, code review and student explanations before each gate. | Pause automation, rebuild a minimal transparent version and retest. |
| Workload conflicts with first-year studies | H | M | Plan exam-week slack and one weekly deliverable. Compare actual hours with Section 16. | Protect the endpoint audit and paired primary comparison. Drop the advanced model, paper submission and website first. |


## 14. Publication and supervision

### 14.1 Find reviewers before scaling the experiment

Prioritize three perspectives. A statistician should question censoring, sampling and confidence intervals. A computational biologist should question preprocessing, gene mapping and transfer. An oral pathologist or clinician should check the definition of transformation, specimen timing and limits of the outcome. One person need not cover all three.

| Opportunity | Verified fit and constraint | Next action when ready |
|---|---|---|
| Waterloo Applied Mathematics and Statistics | [Applied Mathematics undergraduate research](https://uwaterloo.ca/applied-mathematics/current-undergraduates/undergraduate-research-opportunities), the [Kohandel Lab](https://uwaterloo.ca/kohandel-lab/) and [biostatistics research](https://uwaterloo.ca/statistics-and-actuarial-science/research/research-strengths) offer relevant subject areas. [Richard Cook's profile](https://uwaterloo.ca/statistics-and-actuarial-science/profiles/richard-j-cook) illustrates expertise in event histories. No openings have been confirmed. | Bring a one-page cohort flow and a specific question on the implications of outcome enrichment. Ask for methodological criticism before proposing broad collaboration. |
| [Mathematics Undergraduate Research Award](https://uwaterloo.ca/math/research-innovation/mathematics-undergraduate-research-award-mura) | Faculty page lists first-year requirements or two academic terms completed, at least 80% cumulative average, an eligible agreed Math supervisor and full-time research, among other criteria. Subject matter must fit the NSERC mandate. The 2027 spring column lists Jan 8 co-op and Apr 7 final central deadlines, with earlier departmental deadlines. | As a first-year student, verify the term at which eligibility is assessed and the project remit with the department. Do not rely on spring funding. Consider a later term and discuss NSERC USRA eligibility separately. |
| [Cheriton School undergraduate assistantship](https://cs.uwaterloo.ca/current-undergraduate-students/research-opportunities/ura) | Ten-week part-time program. Normal criteria include Math enrollment, 3A or higher, at least 80% and no co-op that term. The page permits earlier participation at a supervisor's discretion without the school top-up. Winter 2027 is listed with a Jan 31 deadline. | Seek an appropriate faculty project only if a supervisor can support that route. An independent first-term study remains viable without it. |
| Oral pathology collaboration | [University of Toronto group studying progressing oral dysplasia](https://pubmed.ncbi.nlm.nih.gov/42808889/) has relevant biological expertise. No access or supervision agreement is implied. | Through a supervisor, explore endpoint definitions and a possible independent validation plan. Do not request patient files by email. |
| Undergraduate presentation | Start with a group meeting or supervised poster. The [2026 AMATH mini-conference](https://uwaterloo.ca/applied-mathematics/events/amath-graduate-mini-conference-0) included senior undergraduate research. | Revisit as a senior undergraduate if a future call invites participation. |
| Methods and health ML review | The [2026 ML4H call](https://ml4h.ahli.cc/submit/call-for-papers/) distinguishes non-archival Findings and archival Proceedings. [Bioinformatics Advances](https://academic.oup.com/bioinformaticsadvances/pages/About) covers computational biology. | Check the next live call. Prefer a methods poster or Findings-style venue for early rigorous work. A journal submission needs broader evidence, reusable methods and a plan for any [open access charge](https://academic.oup.com/bioinformaticsadvances/pages/author-guidelines). |

Program information is a December 2026 snapshot. Recheck dates, supervisor eligibility, compensation, department procedures and venue rules before applying. No message, submission or funding application is part of this plan.

### 14.2 Paper architecture, to be used after validation

**Possible titles**

- *Selecting follow-up records for time-to-oral-cancer prediction under limited review budgets*
- *How censoring and outcome-enriched sampling affect label-efficient learning in oral premalignancy*
- *Does expression-based coverage improve active survival learning? A patient-level benchmark and simulation study*

| Manuscript component | Evidence it should contain |
|---|---|
| Structured abstract | Background and gap, cohort and time origin, exact unit of cost, locked contrast, measured effect with interval, and key limitation. Leave results blank until the locked analysis finishes. |
| Introduction | Explain why follow-up ascertainment can limit research, why diagnosis differs from forecasting and why a scarce-label study matters. |
| Related work | Distinguish direct prognostic studies, transfer, active survival selection and cell-state tasks. Identify reused participants and the closest competing methods. |
| Mathematical foundations | Define the oracle and rank estimand, derive coverage and optional order utility, state all assumptions, show the fixed-batch proof and a failure example. |
| Methods | Data sources, rights, flow, exclusions, treatment setting, timing, normalization, grouping, masking, budgets, preprocessing, comparisons, seeds, uncertainty and deviations. |
| Results | Participant flow first, then controls, primary difference with interval, full curves, event yield, sensitivity analyses, ablations, computation and transport if eligible. Include failed runs. |
| Discussion | Compare with same-endpoint evidence. Explain uncertainty, what extra review information was useful and where simpler approaches sufficed. |
| Limitations | Event count, sampling enrichment, possible informative censoring, platform, pretraining overlap, missing external validation, retrospective review assumption, absence of cell lineage. |
| Conclusion | Answer only the registered question. Distinguish exploratory from replicated evidence. State which observation would change the conclusion. |
| Supplements | Reproduction ledger, model/data cards, synthetic settings, complete comparison inventory, fold policy, software versions, code licence, attribution and available artifacts. |

**Submission gate**

- [ ] Independent statistical and biological critique, documented ethics and data-use decisions, contributor roles and corresponding supervisor agreement where relevant.
- [ ] One clear finding or demonstrated limitation beyond merely using another model. For a method claim, include closest controls, held-out simulation regimes, uncertainty, mechanism and ablations. One tiny real cohort alone rarely supports a broad algorithm claim.
- [ ] All cohorts, events, time origins, censoring, expenditures and excluded runs trace to original sources or a reproducible artifact. A clean rerun reproduces the main table.
- [ ] Compare reporting to [TRIPOD+AI](https://www.bmj.com/content/385/bmj-2023-078378) and risk of bias to [PROBAST+AI](https://pubmed.ncbi.nlm.nih.gov/40127903/). Explain inapplicable items. Neither checklist validates a model.
- [ ] Provide a versioned code release and lawful acquisition instructions only after a rights review. Report use of AI tools under institutional and venue rules. Never list an AI system as an accountable author.
- [ ] Claim multi-site generalization only after matching external evaluation. Delay clinical claims pending adequate prospective studies, independent calibration and evidence of benefit. Publication is neither promised nor the requirement for a successful undergraduate project.

## 15. Interactive research platform

**Proposed route** — `nipuns.dev/research/oncopredict` if consistent with the site's routing. Present the scientific question and study population before any score. The first release should be static, read-only, and understandable without reproducing the analysis.

> **Research demonstration only.** This study uses selected historical cohorts and synthetic examples. It has not been validated to predict an individual's cancer risk. Do not use it for diagnosis, screening or treatment decisions.

| View | Interaction | Data and safeguards |
|---|---|---|
| Study timeline and cohort | Move between the 86-person source population, 62 baseline samples and horizon definitions. Explain why a late biopsy changes time zero. | Approved aggregate counts and a textual flow diagram. Disable cross-filters that could reveal small identifiable groups. |
| Expression explorer | Switch from a gene to a gene set, compare relative ranks, and inspect how different cell proportions can change a bulk signal. | Prefer synthetic distributions and public annotations. For real data, show reviewed aggregate summaries only, with denominators and units. |
| Review-budget experiment | Select a budget and policy, toggle the random reference and reveal the number of reviews, events and failures. | Paired uncertainty bands, actual realized budgets, honest axis ranges and an accessible table. Unavailable comparisons are visibly marked. |
| Experimental predictions | Step through two fictional biopsies to see how model scores order them and when censoring prevents assessment. | Synthetic records only. Display relative scores, no real patient records, personal risk calculator, action thresholds or instructions about care. |
| Uncertainty and performance | Switch between C, AUROC, AP, calibration and compute. Hover or focus to see numerator, denominator, endpoint and uncertainty method. | Separate within-study estimates from simulation and external evidence. Distinguish seed spread, sampling intervals and model disagreement. |
| Mathematics lab | Move synthetic points and step through one greedy selection. Vary disagreement and the probability of a usable comparison. | Explain why uncertainty can be high but information low. Show equations, plain-language equivalents and keyboard controls. |
| Reproducibility | Link the paper or report when available, version, data card, study limitations and source references. | Link to permitted public artifacts only. Do not expose internal experiment trackers or raw outputs. |

```text
private analyses → allowlisted aggregate export → disclosure review → versioned JSON
                                                                         ↓
fictional examples → browser calculations only ──────────────→ static site module
```

**Publication flow.** Validate a schema containing release version, source, endpoint, cohort denominator, metric definition, policy, budget, estimate, bounds, interval type, status and approved citation. Reject row identifiers, dates, free text, paths, raw arrays and individual predictions. A minimum-cell display rule alone is insufficient because adjacent totals can disclose differences. Review each view and combination. Use synthetic values for small strata. Ensure language, colours and text alternatives communicate uncertainty without implying a medical decision.

**Release checks.** Test mobile and desktop widths, keyboard focus, contrast, table alternatives, no dependence on colour, empty results, missing confidence intervals and unit conversions. Compare every plotted point to a release manifest. Preview locally, obtain site-owner approval, publish an immutable release only when authorized and retain a rollback version. Recheck broken references and model cards after any result change. No clinical service, personal upload, live inference or ongoing patient monitoring is planned.

## 16. Timeline and resources

The complete base set of phase estimates totals **186–328 hours**, including the Phase 7 suitability review but excluding its optional 20–36 hours of integration. The ranges estimate effort. Calendar time depends on coursework, access and reviewers. The three schedules are alternatives starting from this plan. They are not cumulative. Dollar amounts are estimated USD out-of-pocket compute for a student who already owns a laptop. They exclude publication charges, travel and labour.

| Path | Weekly commitment and total | Skills and compute | Expected deliverable | Deliberately deferred |
|---|---|---|---|---|
| Accelerated winter-break prototype | 12 focused days over about 2–3 weeks at 4 h/day, **48 h**. Protect rest and exam days. | Basic Python, algebra, survival concepts and metadata joins. Local CPU, 8–16 GB RAM, 5–10 GB disk. **USD 0**. | Cohort audit, eligibility decision, toy tests, draft registration and a small baseline rehearsal if supported. | Formal inference, claims of superiority, full reproduction, complex ML and a public demo. |
| Three-month research project | 12 working weeks at 12 h/week, **144 h**. Allow a spare calendar week for midterms. | Statistical modelling, reliable Python, Git and basic R. CPU and 10–20 GB. **USD 0 locally**, optional **USD 10–25** for permitted extra compute. | Reproducible, scoped primary benchmark with simple controls, a reproduction audit, selected simulations, uncertainty and a short technical report. | Extended acquisition method, broad transfer, external collaboration as a dependency and interactive deployment. |
| Six-month comprehensive project | 26 weeks averaging 10 h/week, **260 h** including a seven-hour buffer. | Survival modelling, resampling, information theory, optional PyTorch and web skills. CPU, 16 GB preferred. **USD 0 locally**, optional **USD 20–60** for additional compute. | Full study design, controlled stress tests, original rule evaluation, critical review, report or submission decision and approved demonstration preview. | Independent cohort or foundation integration only with verified access and additional time or an explicit trade. |

### Winter-break allocation

| Work block | Hours | Finish with |
|---|---:|---|
| Days 1–3 | 12 | Target timeline, hand examples and closest-study notes from Phases 0–1. |
| Days 4–6 | 12 | Phase 2 metadata and usage decision, censoring audit and draft split plan. |
| Days 7–9 | 12 | Limited Phases 3–4 after approval. Keyed cohort and a feature-contract test, or synthetic fixtures if blocked. |
| Days 10–12 | 12 | A constant and simple Cox rehearsal, ledger test and one-page report explaining what remains. |

This accelerated option compresses the learning phases. If any prerequisite fails, spend the remaining time on the audit and toy models. A winter-break prototype cannot establish medical validity.

### Three-month allocation

| Weeks | Hours | Critical deliverable |
|---|---:|---|
| 1–3 | 36 | Phases 0–2 at minimum scope, selected question and gate memo. |
| 4–5 | 24 | Acquisition, manifest, cohort checks and most fixed preprocessing. |
| 6–7 | 24 | Finish features, test baseline scores, compare against the source population and start reproduction. |
| 8–9 | 24 | Complete the limited reproduction, assess transfer eligibility, begin selection tests. |
| 10–11 | 24 | Freeze acquisition, execute core paired replays and null or bias simulations, start validation. |
| 12 | 12 | Interpret intervals, document missing evidence, finalize an internally reviewed report. |

Restrict this schedule to one cohort and the primary comparison if compute or supervision is delayed. A short report is feasible without completing the entire manuscript phase.

### Six-month allocation

| Milestone | Effort budget | Decision |
|---|---:|---|
| Month 1 | 47 h for Phases 0–2 | Resolve the endpoint, closest prior work, rights and sampling mechanism. |
| Month 2 | 46 h for Phases 3–4 and first half of 5 | Freeze features, grouping, test boundaries and reference implementation. |
| Month 3 | 44 h for the rest of 5, Phases 6–7 and start of 8 | Decide reproducibility and transfer eligibility. Audit oracle on synthetic records. |
| Month 4 | 42 h for the rest of 8 and Phase 9 | Lock the primary protocol and candidate utility before viewing comparative results. |
| Month 5 | 40 h for Phase 10 and first review of 11 | Quantify effects, uncertainty, bias sensitivity and external feasibility. |
| Month 6 | 41 h for Phases 11–12 and buffer | Complete a reviewed report, presentation and demonstration preview. Decide whether to submit. |

**Critical path** — endpoint and use rights → verified patient/time linkage → feature and split contract → reference model and scorer → masked review simulator → locked comparison → uncertainty review → claims and release decision. No GPU, website, data-access negotiation or custom architecture should block this sequence. If behind schedule, cut optional integration first, then the public interface, then the new heuristic. Preserve patient grouping, matched budgets, failure reporting and uncertainty.

**Resource control.** Review hours spent and remaining tasks weekly. Protect at least one study block per week for independent mathematics and critical reading. Before longer runs estimate total compute from a pilot and apply a spending cap. A 20–36 h encoder extension does not fit the seven-hour buffer alone. Extend the calendar, replace another optional deliverable or skip it.

## 17. Final recommendation

| Decision | Recommendation |
|---|---|
| Research question | At equal follow-up review budgets, does choosing baseline oral biopsies that cover diverse expression profiles improve held-out ranking of time to oral cancer compared with random review? |
| Strongest defensible gap | The reliability of this advantage under real censoring, outcome enrichment and few independent events remains uncertain. Test the mechanism and its failures. Combining familiar methods alone cannot establish priority. |
| Data | [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549), baseline specimens only, with 62 people and 21 recorded events in the metadata audit. Keep the UK and spatial oral cohorts as conditional replication leads. Treat the lung studies as distinct endpoints. |
| Model | Two external, fixed rank-based expression scores and ridge Cox regression, with grade and constant controls. Three-year logistic regression is secondary. |
| Mathematical contribution | Investigate whether uncertainty about observable pair order, discounted for likely censoring and combined with coverage, adds value over simpler policies. Demonstrate the fixed-batch property, identify failure regimes and test prior equivalence. |
| Minimum viable research | Verified cohort, locked time definition, random versus coverage with equal costs, repeated held-out evaluation, basic bias simulation, uncertainty and a reproducible report. |
| Ideal completed research | A critically reviewed, rerunnable study with an independent matched cohort, realistic cost analysis, mathematical ablations and robust negative controls. Public materials explain what can and cannot be inferred. |
| Feasibility | Good for a careful undergraduate benchmark. Limited for resolving small differences with only 21 baseline events. Conditional for true cross-site validation. Unsupported for predicting the fate of individual human cells with the records reviewed. |

### First week checklist

- [ ] **Day 1** — Explain the difference between event, censoring, grade progression and clone fate. Solve the three-person example in Section 2.
- [ ] **Day 2** — Read Saintigny and Guo side by side. List exactly what would differ in a baseline-only benchmark.
- [ ] **Day 3** — Recheck the GEO fields and draw the $162\rightarrow153\rightarrow141\rightarrow86\rightarrow62$ selection flow. Explain why every arrow matters.
- [ ] **Day 4** — Compare the oral estimand with Teixeira's same-site outcome and Beane's composite. Write one sentence that would be scientifically wrong for each dataset.
- [ ] **Day 5** — Calculate the first nine-review event expectation and work a toy acquisition order. List all information the selector may see.
- [ ] **Day 6** — Prepare the one-page question, design diagram and three uncertainties for a Waterloo supervisor. Prioritize time origin, retrospective sampling and the proper unit for inference.
- [ ] **Day 7** — Decide whether the cohort is defensible enough to advance to formal verification. Record the decision, remaining blockers and the smallest project worth executing.

**The first milestone is a correct, independently explainable study design.** If the final experiment shows that random review is competitive, report where and why. If better selection survives fair comparisons, the next scientific step is independent validation in comparable patients. Either outcome can advance the original goal of understanding how to learn responsibly from scarce biological labels.

