# OncoPredict

[![checks](https://github.com/NipunS08/OncoPredict/actions/workflows/checks.yml/badge.svg)](https://github.com/NipunS08/OncoPredict/actions/workflows/checks.yml)

**An AI model that ranks people with oral precancerous lesions by how soon they are likely to develop oral cancer, using gene expression from a biopsy. The project also tests whether the model can be trained well from fewer patient follow-up records.**

> Research and learning project. It is not a medical device and must not be used for decisions about anyone's health.

[Study summary](reports/SUMMARY.md) · [Methods report](reports/METHODS.md) · [Technical write-up](manuscript/manuscript.md) · [Interactive demo](web/index.html) · [Simulation explorer](reports/OncoPredict.html) · [Data statement](docs/data_statement.md)

## What it does

**The model.** Its input is one gene expression profile from an oral lesion biopsy. It returns a risk-ranking score, where a higher score means an earlier expected cancer. It turns the profile into two biological signals, the activity of the E2F cell-cycle genes and of inflammatory response genes. It then combines them with a regularized Cox survival model. Each gene is ranked within its own profile, so the score does not depend on the lab's measurement scale and can be applied to other array or sequencing platforms.

**The data.** It was trained on 62 people from a published oral cancer prevention study ([GEO GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549)), of whom 21 later developed oral cancer. Everything is public and de-identified.

**The question.** Training a survival model needs each person's follow-up record: whether and when cancer appeared. Retrieving those records is slow and costly. If gene expression is already available for everyone, can an active learning strategy choose *which* records to review, and still train a model that ranks future cancers as well as one trained on every record?

## Results

**The model ranks future cancers better than chance, but choosing records did not reliably save any.** All results come from held-out data within the one available cohort.

| Question | Result |
|---|---|
| How well does the model rank future cancers? | Concordance 0.7011 on held-out people: about 7 in 10 comparable pairs ordered correctly. In a permutation test, 5 of 999 shuffled datasets did as well. |
| Does choosing records by molecular coverage beat random review at the same cost? | +0.0193 (−0.0237 to +0.0500). Positive on average, but the interval includes zero. |
| Can 60% of the records match all of them? | +0.0024 (−0.0585 to +0.0360). A loss of almost 6 correct orderings per 100 pairs cannot be ruled out. |
| Does a smarter active learning rule beat coverage? | +0.00372 (−0.00065 to +0.00810) in simulation. Not established. |
| Do adaptive, outcome-aware selectors help? | Gain over a simpler pooled rule +0.00002 (−0.00027 to +0.00031) in simulation. |
| Do neural survival models beat linear Cox? | No. A ranking loss scored −0.00097 (−0.00170 to −0.00025), and the best neural hybrid −0.00053 (−0.00098 to −0.00008). |
| Does self-supervised pretraining help? | No. PCA beat a masked autoencoder by 0.02023 on average across training sizes. |
| Does a pretrained gene expression foundation model transfer? | It failed the compatibility criteria before any outcome test: 861 of 4,764 axes passed, and 2,382 were required. |

Intervals are 95%. Rows marked "in simulation" use generated data with a known answer. Every comparison had its success criterion fixed in advance.

**Why the differences are so small.** When most of a small cohort must be reviewed anyway, different strategies end up choosing the same records. At 38 of 62 reviews, 4,905 of 9,600 matched simulated comparisons picked identical sets.

**Conclusion.** The simple approach held up throughout: two pathway scores, linear Cox and coverage or random selection. More complex models and selection rules never beat it by a meaningful margin. Settling the label-saving question needs an independent cohort. A conclusive test needs about 40–60 observed cancers; the largest public lead found has 15.

## Use the model

The trained model is frozen in [reports/frozen_model.json](reports/frozen_model.json). A standalone script that needs only Python and NumPy applies it to new data.

```sh
python scripts/frozen_score.py --model reports/frozen_model.json \
    --expression expression.tsv --scores scores.tsv
```

- **`expression.tsv`**: tab-separated. The header row starts with any label, followed by sample IDs. Each later row is a gene symbol with one value per sample. Use log or linear values, or TPM for RNA sequencing.
- **`--outcomes outcomes.tsv`** (optional): columns `sample`, `time`, `event`. With this the script also reports concordance and a bootstrap interval.
- The script prints aggregate results only. Per-person scores are written only to the file named by `--scores`.

The script checks its inputs strictly. It refuses an altered model file, malformed tables, or too few of the model's genes in the expression data.

## How it was built

- **Features.** Within-profile rank means over the MSigDB Hallmark E2F targets (194 genes) and inflammatory response (193 genes) sets.
- **Model.** Ridge-penalized Cox proportional hazards with Efron ties, written from scratch with NumPy and checked against statsmodels.
- **Evaluation.** Ten repeated three-fold splits, 150 paired runs per strategy, held-out Harrell concordance and 1,000 paired bootstrap draws that redo selection and fitting each time.
- **Strategies compared.** Random review, molecular coverage, farthest-first, committee disagreement, uncertainty-based active learning, adaptive outcome-aware selection and blends of these.
- **Models compared.** Linear Cox, pairwise ranking loss, neural Cox, a Cox-plus-neural hybrid, a masked autoencoder, PCA and pretrained GenomicSuperSignature axes.
- **Rigor.** Every experiment's protocol and settings were locked by SHA-256 before it ran. Each has an independent script that recounts its reported numbers. `make claims` checks that the headline numbers in this README and the reports match their source tables.
- **Reproducibility.** A fresh clone rebuilt every real-data result from public downloads. GitHub Actions reruns the tests, audits, claims check and a privacy check on every push.

The [methods report](reports/METHODS.md) covers the real-data study in detail, and the [technical write-up](manuscript/manuscript.md) covers the whole project.

## Explore

- [Interactive demo](web/index.html): performance by review budget and the uncertainty of each strategy. Open it in a browser; no server needed.
- [Simulation explorer](reports/OncoPredict.html): a single offline HTML file comparing selection strategies across 12 simulated conditions.
- [Synthetic practice data](docs/synthetic.md): 13,062 fictional profiles for experimenting without any real data. Generate them with `make synthetic`.

## Detailed reports

| Topic | Reports |
|---|---|
| Real-data study | [Main experiment](reports/RESULTS.md) · [Smaller review budget](reports/BUDGET.md) · [Shared gene reference](reports/COMPATIBILITY.md) · [Model comparisons](reports/comparators.md) · [Endpoint audit](reports/CLINICAL_CLAIMS.md) |
| Active learning in simulation | [Uncertainty-based selection](reports/ORDERING.md) · [Active selection](reports/ACTIVE.md) · [When adaptivity helps](reports/ADAPTIVITY.md) · [Why it lost accuracy](reports/ABLATION.md) · [Individual forecasts](reports/FORECAST.md) · [Final blend](reports/BLEND.md) · [What the average hides](reports/DECOMPOSITION.md) |
| Deep learning in simulation | [Pretraining and transfer](reports/TRANSFER.md) · [Self-supervised learning](reports/PRETRAINING.md) · [Ranking losses](reports/RANKING.md) · [Neural hybrid](reports/HYBRID.md) · [Foundation-model axes](reports/FOUNDATION.md) · [Removing the expression shift](reports/CENTERED.md) |
| Statistics and validation | [Interval methods](reports/STATISTICAL_VALIDATION.md) · [Validation rehearsal](reports/VALIDATION_REHEARSAL.md) · [External test planning](reports/FROZEN.md) · [Reproducibility audit](reports/REPRODUCIBILITY.md) · [Cohort search](reports/LEADS.md) |
| Overview | [Study summary](reports/SUMMARY.md) · [Execution record](docs/status.md) · [Model card](docs/model_card.md) |

## Reproduce locally

You need a POSIX shell with Make and [uv](https://docs.astral.sh/uv/). Python 3.12 is installed from the lockfile. A CPU is enough.

```sh
make setup          # locked environment
make fetch          # download public inputs and verify their SHA-256
make test lint      # unit tests and style
make claims         # check headline numbers against their sources
make reproduce      # rerun the real-data study (about 11 minutes)
make help           # list every experiment, verify and audit target
```

Each experiment has a run target, a `-verify` target that replays it, and an `-audit` target that recounts its numbers from exported tables. `make release-check` confirms that no private data, personal details or credentials are tracked. Real-data run ledgers stay out of version control because they contain per-person predictions. The only files tracked under `runs/` are synthetic records the audits need.

## Limitations

- One small cohort: 62 people and 21 cancers. Every real-data interval is wide.
- The source study deliberately over-sampled people who developed cancer, so performance may differ in an unselected population.
- No external validation. The model has never been tested on independent patients.
- The time origin of the deposited follow-up durations is unconfirmed.
- The score ranks people; it is not a calibrated probability of cancer.

## License and data

Code is released under the [MIT License](LICENSE). Data come from GEO GSE26549 ([Saintigny et al., 2011](https://doi.org/10.1158/1940-6207.CAPR-10-0155)). Gene sets come from [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/) ([Liberzon et al., 2015](https://doi.org/10.1016/j.cels.2015.12.004)) under CC BY 4.0; see the [data statement](docs/data_statement.md). To cite this project, use [CITATION.cff](CITATION.cff).
