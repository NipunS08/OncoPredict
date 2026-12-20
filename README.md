# OncoPredict

**Can we learn a useful ranking of future oral cancer events with fewer follow-up records?** This local research prototype tests that question on previously collected molecular profiles. Each training participant can be reviewed once. Reviewing a record reveals the time to an observed oral cancer or the last follow-up without a recorded cancer. A censored record still costs one review.

[Study summary for reviewers](reports/SUMMARY.md) · [Methods report](reports/METHODS.md) · [Interactive demo](web/index.html) · [Review checklist](docs/review_checklist.md) · [Study results](reports/RESULTS.md) · [60% review experiment](reports/BUDGET.md) · [Original research plan](PROJECT_PLAN.md) · [Model card](docs/model_card.md) · [Reproduction audit](reports/reproduction.md)

## [Step 27 · Publication materials](docs/release_checklist.md)

**The repository is prepared for release, but the release decisions are yours.** A citation file, a data statement and a release checklist are in place. A new privacy gate checks every tracked file and every path in git history on each push. It finds no raw data, real-data ledgers, personal details or credentials. The license, author names, ethics determination, public visibility and archive DOI remain owner decisions. Nothing has been made public.

[Release checklist](docs/release_checklist.md) · [Data statement](docs/data_statement.md) · [Citation](CITATION.cff) · [Privacy gate](scripts/check_release.py)

## [Step 25 · Draft manuscript](manuscript/manuscript.md)

**A methods and feasibility paper reports the results as inconclusive.** It covers the real-data comparison, the locked simulation studies, the frozen model and the event count an external test needs. All 18 references were checked against PubMed, Crossref or the publisher. The claims check ties the manuscript's numbers to their sources. Author details, the ethics determination, funding and a baseline table remain to be added before submission.

[Manuscript](manuscript/manuscript.md) · [TRIPOD+AI checklist](manuscript/tripod_ai_checklist.md)

## [Step 24 · Reproducibility audit](reports/STEP24.md)

**A fresh clone reproduces the real-data results, and every push rechecks the record.** Starting only from GitHub and public downloads, the analyses gave the same values as the originals; only recorded run times differed. Each push reruns lint, tests, eleven offline audits, the frozen-model check and a test that ties 29 headline numbers to their source tables. The independent human reviews remain open.

[Locked decisions](reports/STEP24.md#4-locked-decisions-across-the-project) · [Claims check](scripts/check_claims.py) · [Continuous checks](.github/workflows/checks.yml) · [Review packet](docs/review_checklist.md)

## [Step 23 · Preparing an independent test](reports/STEP23.md)

**The model is frozen and a scoring kit is ready, but no cohort is large enough yet.** A data holder can run the NumPy-only kit on their own data and send back aggregate counts only. Simulations show that a useful test needs about 40–60 observed cancers. The best public lead reports 15, without per-person follow-up. Outreach drafts are prepared, and none has been sent.

[Protocol](docs/step23_protocol.md) · [Frozen model](reports/step23_model.json) · [Scoring kit](scripts/step23_score.py) · [Precision](reports/step23_precision.csv) · [Outreach drafts](docs/step23_outreach.md)

## [Step 21 · Do frozen expression axes help once the overall shift is removed?](reports/STEP21.md)

**Not enough to justify a dedicated study.** We removed each fictional profile's average expression and planted signals that the shift could not mimic. Shuffled gene weights then ranked at chance. With 38 of 62 records reviewed, centered RAVs scored **0.6770** under a signal built from checkpoint columns the encoder never saw. That beat PCA by 0.0384, but the saving relative to full review missed its margin. Under a Hallmark pathway signal, Hallmark scores beat RAVs by 0.0257. Neither setting met all four locked criteria. All data were simulated.

[Learning curves](reports/step21_curves.svg) · [Eight locked contrasts](reports/step21_contrasts.csv) · [Shift challenge](reports/step21_shifts.csv) · [Protocol](docs/step21_protocol.md)

## [Step 20 · Can a pretrained expression model transfer to this study?](reports/STEP20.md)

**Keep the current patient benchmark.** The GenomicSuperSignature checkpoint passed its example tests. Only 861 of 4,764 expression patterns retained enough weight on the source gene list. The minimum was 2,382, so we stopped before fitting to patient outcomes.

In a separate simulation, shuffling gene assignments still produced high scores. A follow-up on 100 fresh fictional cohorts showed why. Removing each profile’s average expression dropped the shuffled control from 0.6843 to 0.5008 concordance. This finding concerns the simulator. The patient benefit of transfer remains unknown.

[Platform coverage](reports/step20_platform.svg) · [Simulation results](reports/step20_simulations.svg) · [17 paired comparisons](reports/step20_contrasts.csv) · [Evidence and reproduction](docs/step20_sources.md) · [Original study screen](reports/STEP20_SCREEN.md)

## [Step 19 · Can a neural correction improve on Cox?](reports/STEP19.md)

After 100 development simulations, we chose a two-layer network that adds a correction to a linear Cox score. In 400 new simulations at 38 reviews, the hybrid reached **0.57962** concordance. It improved on the original network by **0.00604** and trailed Cox alone by **0.00053**. Stronger weight regularization helped the original network. The tested early-stopping rule hurt performance. Keep Cox as the reference for the next comparison. These results describe simulated follow-up only.

[Paired comparisons](reports/step19_comparisons.svg) · [Review budgets and stopping rules](reports/step19_support.svg) · [Methods and prior work](docs/step19_sources.md) · [Protocol](docs/step19_protocol.md) · [Frozen choice](reports/step19_selection.json)

## [Step 18 · Does training on event order help?](reports/STEP18.md)

In 400 new simulations, each model learned from the same reviewed records. With 38 of 62 records reviewed, linear Cox had the highest mean concordance at **0.58141**. Giving each eligible event equal weight in a ranking loss reached **0.58044**. Switching the small neural network from Cox to ranking raised its score from **0.57193 to 0.57409**. The evidence for saving reviews remains inconclusive. These are synthetic results. The independent patient validation question is still open.

[Comparison chart](reports/step18_ranking.svg) · [Worked example](docs/step18_sources.md) · [Protocol](docs/step18_protocol.md) · [All 11 comparisons](reports/step18_contrasts.csv) · [Learning curves](reports/step18_curves.csv)

## [Explore the simulation study offline](reports/OncoPredict.html)

Open the linked HTML file in a browser. It includes the plots and aggregate results, works without a server, and makes no network requests. Compare five ways to choose follow-up records, switch between complete and observed event times, and test how the conclusions depend on the review budget. The decision criteria stay fixed as you explore the 12 conditions. All examples in this explorer are fictional.

**[Step 17 · What does the average hide?](reports/STEP17.md)** At 38 reviews, the blend and pooling chose different records in 4,695 of 9,600 matched comparisons. Across all comparisons the mean absolute change in concordance was 0.00388. The net gain was only +0.00002 because losses nearly offset gains. This analysis describes the original simulations. [Figure](reports/step17_balance.svg) · [Worked example](docs/step17_math.md) · [All 39 estimates](reports/step17_decomposition.csv)

**[Step 16 · Independent cohort search](reports/STEP16.md)** expanded the search to 196 unique GEO series. We reviewed 23 additional matrix headers and checked two linked supplementary tables from a Malaysian study. No new cohort established the timing, measurement and access requirements for independent survival validation. [Aggregate audit](reports/step16_audit.json) · [Tissue studies](docs/step16_tissue.md) · [Spatial studies](docs/step16_spatial.md) · [Other leads](docs/step16_new_leads.md)

## Evidence from earlier experiments

**[Step 15 · Testing the blend on fresh simulations](reports/STEP15.md)** compared five review strategies across 800 new draws and 12 matched conditions. At 38 reviews, the blend scored 0.57784 concordance and pooling scored 0.57782. The simultaneous 95% interval for the difference was −0.00027 to +0.00031, well short of the +0.005 target. The blend improved on the older individual forecast under short selective follow-up. The evidence still favours keeping the simpler benchmarks and leaves the proposed review savings unproven. [Figure](reports/step15_validation.svg) · [Protocol](docs/step15_protocol.md) · [Evidence and assumptions](docs/step15_sources.md) · [Learning curves](reports/step15_curves.csv)

**[Step 14 · Learning when to use individual forecasts](reports/STEP14.md)** tested whether better estimates of observing an event help choose follow-up records. In 800 synthetic draws, forecasts from the simulator found more events yet reduced ranking accuracy relative to pooling in two of three settings. In a separate 200-draw pilot the new blend gained 0.01058 concordance over individual weighting under short selective follow-up. Its difference from pooling was +0.00005 with a 95% interval of −0.00125 to +0.00135. Keep pooling and feature-only selection as benchmarks. [Figure](reports/step14_comparison.svg) · [Protocol](docs/step14_protocol.md) · [Example and proof](docs/step14_math.md) · [Prior work](docs/step14_sources.md)

**[Step 13 · Why did adaptive selection lose accuracy?](reports/STEP13.md)** On 800 fresh synthetic draws, the main negative contribution came from giving each record its own estimated chance of revealing an event. Under short selective follow-up, replacing that estimate with a common probability raised mean concordance from 0.57170 to 0.57756. The feature-only selector scored 0.57674. Its difference from the pooled rule remains uncertain. [Component chart](reports/step13_contrasts.svg) · [Protocol](docs/step13_protocol.md) · [Mathematics and sources](docs/step13_sources.md)

**[Step 12 · When does adaptive selection help?](reports/STEP12.md)** In 800 synthetic draws across eight conditions, no condition supported the target gain of 0.005 over feature-only selection at 38 reviews. Under short, selective follow-up the adaptive rule ranked events less accurately in all four comparisons. Another 800 draws left the role of selective versus independent shortening unresolved. Step 12 scores complete simulated event times first, then reports the observed follow-up metric used in Step 11. [Chart](reports/step12_contrasts.svg) · [Protocol](docs/step12_protocol.md) · [Additional control](docs/step12_followup.md) · [Methods](docs/step12_sources.md)

**[Step 11 · Active selection](reports/STEP11.md)** compared eight ways to select follow-up records. In 400 new nonlinear simulations, the proposed rule reached 0.62419 concordance at 38 reviews, compared with 0.61687 for random selection and 0.63634 for all 62. Neither preset performance criterion was established. A simpler selector using features alone reached 0.62404. [Figure](reports/step11_contrasts.svg) · [Method](docs/step11_method.md) · [Protocol](docs/step11_protocol.md) · [Prior work](docs/step11_prior_art.md)

**[Steps 9–10 · Self-supervised learning and label budgets](reports/STEP9.md)** tested eight methods at seven review budgets on synthetic data. With 62 target labels, the masked autoencoder scored 0.61085 versus 0.54562 for untrained features and 0.63356 for PCA. All three used zero source follow-up labels. The autoencoder showed no clear advantage over raw-feature ridge Cox. [Learning curves](reports/step9_learning.svg) · [Protocol](docs/step9_protocol.md) · [Research context](docs/step9_sources.md)

**[Deep learning experiment · Synthetic data only](reports/TRANSFER.md)** compares a network trained from scratch on 62 fictional profiles with the same network pretrained on 10,000 additional labelled profiles and selected on 1,000 validation profiles. In 100 fresh nonlinear simulations, mean test concordance rose from 0.59325 to 0.67000. The unchanged pretrained network reached 0.68714. Fine-tuning hurt its test score in 96 runs. The simplest large-sample comparison, linear Cox on the synthetic source, reached 0.68871. [Graph](reports/transfer_comparison.svg) · [Protocol](docs/transfer_protocol.md) · [Study context](docs/transfer_sources.md)

**[Step 8 · Choosing the next record](reports/STEP8.md)** tests whether reducing uncertainty about the order of two people's event rates improves molecular coverage. In 400 simulations with heavy censoring, the new rule gained 0.00372 concordance at 60% review. Its 95% Monte Carlo interval ran from −0.00065 to +0.00810. On the previously studied cohort the rule scored 0.70468 versus 0.70480 for coverage under the same tie convention. **The evidence supports keeping the simpler reference methods.** [Derivation](docs/step8_derivation.md) · [Prior work](docs/step8_prior_art.md) · [Nine simulation settings](reports/step8_contrasts.svg)

**[Step 7 · Statistical validation](reports/STATISTICAL_VALIDATION.md)** separates uncertainty when retraining from uncertainty when evaluating fixed models. The [development simulations](reports/STEP7_DEVELOPMENT.md) repeat the entire selection and fitting procedure. The [independent test-size simulations](reports/VALIDATION_SIZE.md) estimate how many new observations would measure a frozen comparison to a chosen precision. Both studies use generated data only. [Statistical references and assumptions](docs/statistical_sources.md)

**Step 6 is ready for human review.** The [endpoint audit](reports/CLINICAL_CLAIMS.md) and [statistical review](reports/STATISTICAL_REVIEW.md) document the limits of the claims. A [separate recount](reports/RECOUNT.md) matched 56 concordance estimates. Repeating the main analyses in a clean environment on this machine reproduced eight files byte for byte and four numerical summaries. Independent human assessment and evaluation in another cohort remain open. The preview is local and no materials have been sent or published.

## Progress and next steps

[Step 1](reports/COHORT_SEARCH.md) documents the search for independent oral-lesion cohorts. [Step 2](reports/FOLLOWUP_AUDIT.md) checked 392 BioSample records, verified 39 Taiwan patient groups and recovered provisional follow-up fields in other studies. **No independent survival cohort qualified.** The [cohort assignments](configs/cohort_roles.tsv) keep all external outcomes separate from the original benchmark.

[Step 3](reports/COMPATIBILITY.md) fixed a common reference of 11,879 genes and repeated the comparison on the original 62 participants. Full-review concordance changed from 0.7011 to 0.7078. The paired 95% interval for the change was −0.0238 to +0.0394. At 60% review the two references led the coverage policy to select different sets in all 150 paired runs. Their mean overlap was 83.6%. Taiwan supplied gene availability and aggregate expression checks only. Its [conditional status-only study](docs/status_only_protocol.md) remains unrun.

[Step 4](reports/BUDGET.md) compared four ways to select 25 or 26 follow-up records instead of all 41 or 42 in each training fold. Coverage reached 0.7035 and full review reached 0.7011. The paired 95% interval for the difference was −0.0585 to +0.0360. **None of the four methods ruled out a performance loss greater than 0.020.** The [simulations](reports/BUDGET_SIMULATION.md) show why a small average difference can conceal substantial losses on individual datasets. The [committee sensitivity check](reports/BUDGET_COMMITTEE.md) examines how much the original order heuristic depends on repeated patients in its internal samples.

**The real Step 5 test remains open.** The [readiness check](reports/VALIDATION_READINESS.md) found no eligible independent time-to-event group among the 13 reviewed. The [synthetic rehearsal](reports/VALIDATION_REHEARSAL.md) tested the procedure by freezing models before generating independent test cohorts. We checked the paired intervals against a [population calculation](docs/rehearsal_math.md) and repeated the experiment with 20 additional synthetic training pools. These checks support software verification only. A separate study of recorded status would answer a narrower question. See the [six-step sequence](reports/COHORT_SEARCH.md#what-to-do-in-order).

## What the first study found

On 62 baseline profiles with 21 events, matching the training pool's molecular diversity by greedy coverage gave **0.6994** versus **0.6801** for random review. These are mean concordance values integrated over the 40%, 60% and 80% review budgets. The paired difference of **+0.0193** has an exploratory 95% bootstrap interval of **−0.0237 to +0.0500**. Random review may still be as good or better. No number of saved labels or monetary savings has been established.

| Question | Where to look | Main observation |
|---|---|---|
| Did the more complicated selection method help? | [Main comparison and ablations](reports/RESULTS.md) | Adding order disagreement scored 0.6972, slightly below plain coverage. |
| Are both pathways necessary? | [Model comparisons](reports/comparators.md) | At full review, E2F alone reached 0.711 and two training-derived principal components reached 0.730, versus 0.701 for the two fixed scores. These are exploratory comparisons. |
| Do the results depend on the population? | [Simulation study](reports/simulation.md) | Across 26 controlled settings, coverage minus random ranged from −0.0006 to +0.0106. |
| Does resampling behave as expected? | [Null stress test](reports/interval_check.md) | 60/60 reduced-design intervals included zero. Their width limits conclusions about realistic effect sizes. |
| Do grade and cost matter? | [Grade and treatment controls](reports/strata.md) and [review costs](reports/costs.md) | A grade-proportional shuffle scored similarly to random. Changing synthetic costs changes the question. |
| Can we validate it elsewhere? | [Eligibility and data audit](reports/reproduction.md) | The independent spatial panel covered 59/200 and 114/200 required pathway genes. Neither reached the 70% requirement. |

The [historical study](https://doi.org/10.1158/1940-6207.CAPR-10-0155) preferentially sampled people who later developed cancer. The deposited arrays were processed jointly. All comparisons are internal to this selected sample. The clinical outcome is a recorded cancer in the participant. A bulk tissue profile cannot tell us whether an individual cell or even the sampled lesion produced that cancer. No individual risk estimate, diagnosis or treatment advice is supported.

## Try the demo

Open [web/index.html](web/index.html) in a browser, with its neighbouring files in place. The first chart shows performance by budget. The [60% comparison](web/index.html#evidence) shows uncertainty for four strategies and two gene lists. Change the tolerated loss to see why the point estimates alone cannot support a smaller budget. The review exercise uses fictional data. No server, patient input or API is needed. See [keyboard controls](web/README.md) and [fresh setup](docs/review_checklist.md#3-independent-computational-review) for both generated demo inputs.

## Synthetic data for learning

The [synthetic data guide](docs/synthetic.md) describes a separate practice dataset of 13,062 fictional profiles. It includes a 62-profile training cohort, a larger pretraining set and a held-out synthetic test set. Each profile has 64 simulated features with three alternative follow-up scenarios. The [generator](src/oncopredict/synthetic.py) uses random numbers only. Run `make synthetic` after setup to produce CSV files and `data/synthetic/v1.zip`. Run `make synthetic-verify` to check both. No downloads are needed once the environment is installed.

## Reproduce locally

This workspace already contains the locked environment, checked inputs, private run artifacts and generated demo. Use a POSIX shell with Make and [uv](https://docs.astral.sh/uv/). Run commands at the project root. The default environment uses Python 3.12. A CPU suffices.

```sh
make setup
make fetch
make test lint
make audit
make pilot
```

The pilot runs all ten main policies on one partition and one start and writes separate pilot artifacts. It provides a plumbing check. For the complete study, run the following after setup.

```sh
make -j3 reproduce
make verify
```

Use `make reproduce WORKERS=2` for lighter CPU use. The parallel option schedules several independent modules at once. The bootstrap worker count is separate. Expect several minutes on a modern laptop. No GPU or paid cloud service was used. The original benchmark uses roughly 12 MiB of input files and about 300 MiB for the virtual environment, with additional download cache and private run files. The subsequent cohort studies have separate Make targets. Step 3 needs the three source inputs and a single additional expression file.

| Command | Work performed |
|---|---|
| `make fetch` | Fetch missing files from [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/) and [MSigDB](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/) and verify SHA-256. Refuse changed bytes. |
| `make audit` | Recompute cohort counts, follow-up estimates and the independent panel check. |
| `make screen-fetch` and `make screen` | Fetch the Step 1 candidate files once, then repeat the compatibility screen offline. |
| `make followup-fetch` and `make followup` | Prepare the optional Step 2 inputs and HDF5 reader, then verify grouping and outcome availability offline. See the [audit](reports/FOLLOWUP_AUDIT.md) for the manual UK transcription and snapshot limitations. |
| `make compatibility-fetch` and `make compatibility` | Check the four Step 3 inputs, then rerun the five source comparisons and 1,000 paired draws. No target clinical table is required. |
| `make compatibility-verify` | Rebuild the shared gene reference, replay the five source ledgers, check all intervals and refit three saved draws offline. |
| `make budget WORKERS=5` | Run Step 4 after Step 3. Refit the four policies on both gene lists, run paired bootstrap experiments, repeat the committee check, generate simulations and verify the reports. |
| `make budget-verify` | Recount the 1,200 source trajectories, recompute the paired intervals, check all 4,800 synthetic rows and repeat selected fits offline. |
| `make readiness` | Read the current cohort assignments and confirm that real external evaluation remains disabled. No participant files are opened. |
| `make rehearsal` and `make rehearsal-verify` | Generate the synthetic training and test cohorts, check frozen scores and interval coverage, and verify the resulting report. The rehearsal can run after setup without downloading any biological data. |
| `make review` | After the original benchmark and Steps 3–4, export only the eight aggregate 60% comparisons after matching the original demo and study summaries. |
| `make review-verify` | After the rehearsal, run the isolated recount, check both demo inputs and verify the budget and synthetic rehearsal outputs offline. |
| `make review-replay WORKERS=2` | In a fresh temporary directory and cached locked environment, refit the benchmark and principal budget analyses. Compare to existing artifacts and record digests locally. |
| `make review-replay-verify` | Check the saved replay record against current inputs and outputs without fitting again. |
| `make review-browser` | With Node 20+ and Chromium installed, test the local preview at five widths using a disposable profile. |
| `make step7 WORKERS=5` | From the locked environment and a local C++17 compiler, run both synthetic statistical studies and check their reports. No biological downloads or GPU needed. |
| `make step7-engine` | Build the local accelerator under the ignored cache. Compare it against the Python implementation on synthetic cohorts, ties, participant copies, sparse events and a difficult optimizer case. |
| `make step7-development` | Build, check, then run the 62-person interval study and the 124- and 248-person training-size comparison. `make step7-report` regenerates only the development report and figure from complete blocks. |
| `make validation-size` and `make validation-size-verify` | Generate or check the separate precision study of fixed models on independent synthetic test cohorts. Only Python is required. |
| `make step7-audit` | Recount both sets of saved results without the project package or native compiler. |
| `make step7-verify` | Verify manifests, interval and sample-size calculations, selected refits, generated reports and the independent numerical recount. Requires both runs and the compiled engine. |
| `make step8 WORKERS=5` | After setup, fetch and primary, compare twelve policies in 3,600 paired simulations and on the original cohort. Generate and verify the report, plot and CSV. |
| `make step8-simulation` | Run only the generated-data experiment after setup. `make step8-source` requires that experiment and the original benchmark. |
| `make step8-report` and `make step8-verify` | Rebuild or verify Step 8 from saved ledgers. Verification replays selected trials and runs `make step8-audit` for a separate arithmetic check. |
| `make transfer WORKERS=6` | After setup, train all six synthetic comparisons in three scenarios on the saved example and 100 fresh draws. Save weights, validation histories and the results report. |
| `make transfer-report` and `make transfer-verify` | Regenerate the report from saved weights or recheck the study. Verification includes nine retraining checks and `make transfer-audit`, which independently recounts the example and the three paired summaries. |
| `make step9 WORKERS=6` | Train the masked autoencoder, compare all seven budgets and verify Steps 9 and 10 together. Uses only the generator and the saved aggregate comparison CSV after setup. |
| `make step9-report` and `make step9-verify` | Rebuild reports from saved results or reload all 101 sets of model weights, check the scores, refit selected draws and run `make step9-audit` for an independent recount. |
| `make step11 WORKERS=6` | Run the active selection comparison on fresh synthetic data. Generate 400 PCA experiments and matched controls on the first 100 simulations. No real cohort or saved model is required. |
| `make step11-report` and `make step11-verify` | Regenerate outputs or rescore the saved models, verify the review histories and run `make step11-audit` to recount the paired contrasts. |
| `make step12 WORKERS=6` | Run and verify eight matched synthetic conditions plus a separate follow-up control. Uses the locked environment and CPU only. The two training stages are `make step12-train` and `make step12-control`, in that order. |
| `make step12-report` and `make step12-verify WORKERS=6` | Regenerate the report or replay the control, rescore all primary fits and verify the local outputs. `make step12-audit` checks the four exported CSVs with the Python standard library. |
| `make step13 WORKERS=6` | Run all 16 combinations and five controls under three follow-up conditions. Save review histories, models and forecasts, generate the report and verify the experiment offline. |
| `make step13-report` and `make step13-verify WORKERS=6` | Rebuild the report from the ledgers or verify every saved score and forecast, replay selected draws and run `make step13-audit` for an independent recount of the 15 primary contrasts. |
| `make step14 WORKERS=6` | Run the 800-draw simulator diagnostic and 200-draw development pilot in sequence. Rebuild the report and verify the saved results. Run stages separately with `make step14-oracle` and `make step14-pilot`. |
| `make step14-report` and `make step14-verify WORKERS=6` | Rebuild from saved ledgers or rescore every fit, replay all blend purchases and check the quadrature. `make step14-audit` independently checks the paired estimates and online weights from the exported CSVs. |
| `make step15 WORKERS=6` | Run the frozen selector on 800 fresh synthetic draws, generate the tables and figure, then verify the saved fits. `make step15-train` runs the simulation alone. |
| `make step15-report` and `make step15-verify WORKERS=6` | Rebuild from the saved results or verify all 182,400 scores and replay five full draws. `make step15-audit` independently recomputes the nine comparisons from the exported tables. |
| `make step16` and `make step16-verify` | Rebuild or verify the aggregate metadata audit offline. `make step16-fetch` checks missing public files against the archived hashes. |
| `make step17` and `make step17-verify` | Recount the Step 15 score differences, check them against the original estimates and generate or verify the figure and report. |
| `make step18 WORKERS=6` | Fit the five models and compare them at seven review budgets on synthetic data. Generate the tables and report and verify the run. `make step18-train` runs only the experiment. |
| `make step18-report` and `make step18-verify WORKERS=6` | Rebuild from the archived results or replay the 624,000 scores, refit five draws and check all exports. `make step18-audit` independently recounts the 11 comparisons from two CSV files. |
| `make step19 WORKERS=6` | Select one neural method on 100 development draws, freeze the choice, evaluate on 400 new draws and verify. Run `make step19-development` before `make step19-evaluation` to execute separately. |
| `make step19-report` and `make step19-verify WORKERS=6` | Rebuild the report and figures or verify both stages, including eight full refits. `make step19-audit` independently reconstructs selection and 13 comparisons from three CSVs. |
| `make step20-screen-verify` and `make step20-screen-fetch` | Check the cached GenomicSuperSignature study metadata or retrieve missing metadata and verify the crosswalk. `make step20-screen` rebuilds the exported screen. |
| `make step20-audit` | Independently recount 55,000 aggregate rows, 210 curve points and 17 paired comparisons offline. No model download needed. |
| `make step20-env`, `make step20-fetch` and `make step20-check` | After the [source and reference prerequisites](docs/step20_sources.md#reproduce-locally), add the isolated R data reader, fetch the pinned model and verify platform compatibility. |
| `make step20 WORKERS=4` and `make step20-verify WORKERS=4` | Rebuild and independently replay both fictional transfer studies. `make step20-report` regenerates tables and figures from saved counts. |
| `make step21-audit` | Independently recount 16,800 aggregate rows, 616 curve points, 280 shift points and eight locked contrasts offline. No model download needed. |
| `make step21 WORKERS=5` and `make step21-verify WORKERS=5` | Run or replay the centered-expression and shift study on fictional profiles, after the Step 20 inputs are in place. `make step21-report` rebuilds the tables and figure from saved counts. |
| `make step23` and `make step23-verify` | Freeze the full-review model from source data and simulate external-test precision, or reproduce both byte for byte. |
| `make claims` | Check headline numbers in this README, the study summary, the status page and the draft manuscript against their source tables. Claims that need local real-data ledgers are skipped when those are absent. |
| `make release-check` | Check every tracked file and every path in git history for private data, personal details and credentials. Add `--release` to the script to fail on open owner decisions as well. |
| `make lab-portable` and `make lab-portable-verify` | Rebuild the single HTML explorer from verified Step 15 outputs and the Step 17 recount, or verify it byte for byte. See the [browser checks](web/README.md#simulation-explorer). |
| `make primary` | Generate paired random and coverage orders, fits, predictions and checkpoint logs. |
| `make adaptive` | Repeat the reference policies alongside eight alternatives using identical starts. |
| `make sensitivity` | Test penalty strength, splitting and a six-month landmark. |
| `make uncertainty` | After primary, run 1,000 paired patient bootstraps, 62 deletion checks and 999 outcome permutations. |
| `make comparators` | Run model, input and three-year classification comparisons. |
| `make simulation interval-check` | Run the synthetic stress tests and the separate interval diagnostic. |
| `make costs strata` | After adaptive, evaluate review composition, variable costs, grade and restricted shuffling. |
| `make report` | After primary, adaptive, sensitivity and uncertainty, recount saved predictions and regenerate the report and aggregate demo input. |
| `make verify` | Run source checks, synthetic tests, audit and report checks on existing results. |

Use `make setup` after a dependency change. If a source hash fails, compare the new upstream release with the [input manifest](data/sources.tsv) or [panel specification](src/oncopredict/reproduction.py) before accepting any change. If a study fingerprint changes, rerun the full workflow. The configuration, protocol, lockfile, input manifest and four core Python modules are hashed together. Hashes help detect drift. They do not establish an independent preregistration.

## Read the implementation

1. [Protocol](docs/protocol.md) and [configuration](configs/protocol.json) set the cost, budgets, seeds, threshold and main contrast. [Source review](docs/source_review.md) explains what the historical study did.
2. [Cohort](src/oncopredict/cohort.py) checks the study files and builds features. [Survival](src/oncopredict/survival.py) fits the ridge Cox model with Efron ties and counts strict comparable test pairs.
3. [Acquisition](src/oncopredict/acquisition.py) separates the paid records from unreviewed outcomes. [Benchmark](src/oncopredict/benchmark.py) handles held-out splits, shared starts and scoring.
4. [Resampling](src/oncopredict/resampling.py) repeats the primary calculation at patient level. [Reporting](src/oncopredict/report.py) checks both private ledgers against each other and recomputes the curves. [Tests](tests/) include independent numerical checks against statsmodels.
5. [Execution status](docs/status.md) maps the work to the plan, records deviations and identifies the evidence still needed before publication.
6. [Methods report](reports/METHODS.md) brings the results together. The [review packet](docs/review_checklist.md) includes separate instructions for independent reproduction and verification of this workspace.

### Local-use boundaries

Keep `data/raw/` and the real-data run ledgers private. Those ledgers include row indices, acquisition orders and individual predictions. They are excluded from version control, together with the local environment and generated demo input. The only tracked files under `runs/` are synthetic records the offline audits read, and `make release-check` enforces that allowlist on every push. See the [data statement](docs/data_statement.md) and [release checklist](docs/release_checklist.md). The public-facing folder needs only the files described in [web/README.md](web/README.md). Review [GEO use guidance](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html), [MSigDB terms](https://gsea-msigdb.org/gsea/msigdb_license_terms.jsp) and [Waterloo research ethics guidance](https://uwaterloo.ca/research-ethics/research-human-participants/does-my-data-collection-activity-require-ethics-review) before institutional reuse, sharing or publication. This educational run did not obtain an ethics determination, publish a site or submit a manuscript.
