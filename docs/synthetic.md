# OncoPredict synthetic survival data · v1

**13,062 fictional profiles · 64 input features · zero patient records**

Use this dataset to ask whether a neural network can reuse what it learned from a large simulation when only 62 examples are available for the target task. It also supports experiments trained on the small cohort alone.

Every value is simulated. The generator never reads the oral cancer study. It uses eight hidden factors to make groups of measurements vary together. The feature names have no mapping to genes, tissue, cells or molecular pathways. Event times use arbitrary units. A result on these files establishes behaviour under a mathematical model only.

## Start with 62 profiles

Open `target_train/features.csv` and `target_train/nonlinear.csv`. Match rows using `synthetic_id`. The two tables separate measurements available before review from the follow-up revealed by review. In the default draw the nonlinear task has 21 observed events and 41 censored records. The event count comes from random sampling and can change with a different seed.

| File in each split | Fields | Use |
|---|---|---|
| `features.csv` | `synthetic_id`, `sim_01` through `sim_64` | Only the 64 numbered columns are model inputs. Each group of eight consecutive measurements shares a factor. |
| `nonlinear.csv` | `synthetic_id`, `observed_time`, `event` | Two factors act additively and two interact. This is the main practice problem. |
| `linear.csv` | Same follow-up fields | Only the additive terms affect the underlying log rate. |
| `null.csv` | Same follow-up fields | All features are independent of the outcome by construction. This helps test for leakage. |

An event flag of 1 means the simulated event was observed. A flag of 0 means follow-up ended first. Later event status is unknown in the exported table. Use duration and event flag together for survival modelling. Exclude both from the input features.

**Pick one outcome per experiment.** Each split uses the same profiles in three alternative scenarios. Counting the scenarios as separate people would triple the apparent sample size. Never use the other outcomes as predictors or to choose records for review.

## Which files can a model see?

| Folder | Profiles | Intended use |
|---|---:|---|
| `source_train` | 10,000 | Optional pretraining. Feature-only pretraining can use just `features.csv`. Supervised pretraining consumes an additional 10,000 synthetic labels and should be reported separately. |
| `source_valid` | 1,000 | Choose pretraining settings or a stopping point before the target experiment. Report any labels used here too. |
| `target_train` | 62 | Train from scratch or adapt a pretrained model using the same target review budget. |
| `target_test` | 2,000 | Evaluate the frozen comparison on independently generated target profiles. Keep both features and labels out of tuning and preprocessing fits. |

For an initial comparison, use the same 62 target examples for a penalized Cox model, a small neural survival model trained from scratch, and the same network initialized from pretraining. Retain the same target records across methods when studying pretraining. Freeze each model before reading target test data. A useful follow-up is to vary how many target labels are revealed. For active selection, keep unpaid times and event indicators behind the project's review interface. A censored record costs one review.

Use comparable-pair concordance on the held-out sample. Expect the null task to fluctuate around 0.5 across independent repetitions. If the model consistently exceeds chance there, check for leakage before interpreting other results. Repeating training on the same 62 rows only changes the optimization or selection. Use new dataset seeds to measure how much results change with the training cohort.

## How to load the data

From the OncoPredict project root after environment setup, run `make synthetic`. It creates `data/synthetic/v1/` and `data/synthetic/v1.zip`. The archive contains only these fictional CSVs, this guide and a manifest with the seed and SHA-256 digests. `make synthetic-verify` regenerates the expected contents in memory and checks every CSV, the guide and the manifest against both copies.

In a Python session with `src` on the module path, use the provided reader. It checks the CSV digests, column names and row identifiers, then returns the input matrix, durations and Boolean event flags separately.

```python
from oncopredict.synthetic import load_split

x, time, event = load_split("target_train", "nonlinear")
assert x.shape == (62, 64)
assert time.shape == event.shape == (62,)
```

For fresh simulations, `generate("target_train", seed=931702)` from the same module returns the full-precision matrix and a dictionary of outcomes. Use the same seed across splits within one experiment. Split-specific random streams keep the samples distinct. For a complete new export without replacing the default files, run the following.

```sh
PYTHONPATH=src .venv/bin/python -m oncopredict.synthetic --seed 931702
```

This example writes `data/synthetic/v1-seed-931702/` and its ZIP. Pass that folder as `folder=` to `load_split`. For a stand-alone copy of the ZIP, extract it and use any standard CSV reader. The CSV measurements are rounded to seven decimal places.

## Mathematical construction

Each profile has eight independent standard normal factors $Z_1,\ldots,Z_8$. For each factor $j$, the eight observed features in its group are

$$
X_{jk}=aZ_j+\sqrt{1-a^2}\,\epsilon_{jk},
\qquad \epsilon_{jk}\sim N(0,1)
$$

with independent noise. Source profiles use $a=0.8$ and target profiles use $a=0.7$. The expected within-group correlations before rounding are 0.64 and 0.49 respectively. The change makes the target measurements noisier. Groups five through eight carry no outcome signal.

The three log event rates are

$$
\begin{aligned}
\eta_\mathrm{linear}&=0.7Z_1-0.4Z_2,\\
\eta_\mathrm{nonlinear}&=\eta_\mathrm{linear}+b\tanh(Z_3)\tanh(Z_4),\\
\eta_\mathrm{null}&=0.
\end{aligned}
$$

Use $b=1$ for the source and $b=0.8$ for the target. The additive effect and interacting groups were chosen to make a testable learning problem. They encode no claim about what causes oral cancer.

Draw fresh independent unit exponential variables $E$ and $F$ for each scenario. The simulated event time is $T=E\exp(-\eta)$ and censoring time is $C=0.45F$. The exported outcome is $(\min(T,C), \mathbf{1}[T\le C])$. The unobserved times and hidden factors stay out of the files.

The generator uses NumPy random streams keyed by the dataset seed, split index and variable group. The default seed is 931701. There is no fitting to real patients, resampling of human profiles or matching of observed event counts. The simple censoring model, shared signal structure and known shift between datasets can make transfer easier here than in real studies. A positive result cannot establish generalization to patients or predict the fate of individual cells.
