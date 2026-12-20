# OncoPredict local study preview

Open [index.html](index.html) directly in a browser with JavaScript enabled. Keep `style.css`, `app.js`, `evidence.js` and the generated `results.js` and `review-data.js` alongside it. The dashboard works offline without a server or account. The report links use the neighbouring `reports/` directory. The three research references lead to external websites only when selected.

## Simulation explorer

Open [OncoPredict.html](../reports/OncoPredict.html) for a self-contained, offline copy. No installation is needed to use that file. The [source page](lab.html) also links to the project reports. The two pages use the same 818 aggregate rows from [Step 15](../reports/BLEND.md) and [Step 17](../reports/DECOMPOSITION.md). Neither reads patient files. The decision panel always uses the prespecified complete-time comparison at 38 reviews. The trade-offs section follows the selected condition and budget while keeping the comparator and endpoint fixed.

After generating the Step 15 results and Step 17 summaries, run `make lab-portable` to refresh both versions. Run `make lab-verify lab-portable-verify` to compare the saved assets with the source experiment. The [exporter](../src/oncopredict/lab.py) only allows the defined numeric summaries and planned study keys. The [packager](../src/oncopredict/portable_lab.py) embeds those aggregates, styles and scripts with an offline content security policy.

Use `make lab-browser lab-portable-browser` with Node 20+ and Chrome or Chromium. The [lab checks](../scripts/check_lab.mjs) exercise all 390 numerical comparisons at desktop width, sample the narrower layouts, and verify the keyboard controls, reset, missing data behaviour and standalone navigation. This is an internal demonstration and has not been published.

The page compares strategies for reviewing historical follow-up. It offers no personal prediction or clinical guidance. The measured results all come from one development cohort. The selection lab uses fictional profiles.

## Explore

1. **Learning curves.** Select a budget with the mouse or Tab and the arrow keys. Space toggles comparisons. Expand the table for concordance, event counts and failed fits. Shared starts through 20% and full review at 100% should agree across policies.
2. **[60% comparison](index.html#evidence).** Switch between the original and shared gene lists. Each of the four dots shows concordance at 60% minus concordance at full review. A positive value favours partial review. The interval shows the uncertainty around that change. All four intervals reach into the shaded loss region at every listed tolerance. Moving the boundary leaves the estimates unchanged. Use Tab to move between groups and arrow keys to change options. Expand the explanation to inspect the numerical table.
3. **Follow-up.** Compare three years, five years and all recorded follow-up. Censoring can leave a later outcome unknown. See the [endpoint audit](../reports/CLINICAL_CLAIMS.md).
4. **Selection lab.** Change the policy and review a fictional record. Both policies start with A and B. Coverage measures representation on two invented axes. It differs from predictive concordance. Undo hides the last outcome again. Restart returns to the initial pair.

## Read the evidence

The [original comparison](../reports/RESULTS.md) averages coverage minus random review over the 40%, 60% and 80% budgets. The [later comparison](../reports/BUDGET.md) asks how each method at 60% compares with full review. These intervals answer different questions. Resampling changes the number of distinct profiles available for selection. See the [methods report](../reports/METHODS.md) and [human review checklist](../docs/review_checklist.md).

## Refresh and check

From the project root after completing the [required studies](../docs/review_checklist.md#3-independent-computational-review), run the following.

```sh
make report
make review
make review-verify
```

The [original exporter](../src/oncopredict/report.py) and [60% exporter](../src/oncopredict/review.py) verify their sources and copy an allowlisted set of aggregates. Both generated files execute as scripts. Use only trusted local outputs. A missing aggregate leaves its dependent results unavailable. The fiction-based lab and cohort counts remain available.

For a browser check, use Node 20+ and an installed Chrome or Chromium. Override `NODE` or set `CHROMIUM_BIN` if the programs are outside their usual paths. No npm install is needed.

```sh
make review-browser
node scripts/check_demo.mjs --screenshots
```

The [browser test](../scripts/check_demo.mjs) uses a disposable profile and a private debugging pipe. It checks widths of 320, 390, 768, 1024 and 1440 pixels, keyboard controls, panel values, layout and missing-data behaviour. The optional screenshots go to `.cache/`. Automated checks do not replace screen-reader or independent accessibility review.

Keep participant data, raw files, cache contents and run ledgers outside this directory. The page has no upload, inference service, telemetry or local storage. This preview is for local review only. No public release has been approved.
