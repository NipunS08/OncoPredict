"""Exploratory controls for the baseline study, evaluated on the main partitions."""

import json
import warnings
from collections import defaultdict

import numpy as np
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.neural_network import MLPClassifier
from sklearn.svm import LinearSVC
from threadpoolctl import threadpool_limits

from .benchmark import SPEC, permutation, sizes, split_indices
from .cohort import ROOT, horizon, load, require
from .survival import concordance_counts, fit, risk_design, standardize, strict_pairs

N_CONTROLS = 50
MOLECULAR = "Both pathways"
SVM = "Linear SVM"
STEPS = 120


def strata(x):
    """Cross rank abundance and rank SD quintiles estimated within training."""

    def bins(values):
        return np.searchsorted(np.quantile(values, [0.2, 0.4, 0.6, 0.8]), values)

    return 5 * bins(x.mean(axis=0)) + bins(x.std(axis=0))


def matched_sets(train, sets, seed, count=N_CONTROLS):
    """One mapping of the union keeps both sizes and cross-set overlap fixed."""
    bins = strata(train)
    genes = np.unique(np.concatenate(sets))
    positions = [np.searchsorted(genes, group) for group in sets]
    eligible = np.ones(train.shape[1], bool)
    eligible[genes] = False
    pools = []
    for group in np.unique(bins[genes]):
        dest = np.flatnonzero(bins[genes] == group)
        pool = np.flatnonzero(eligible & (bins == group))
        require(len(pool) >= len(dest), "Insufficient matched genes")
        pools.append((dest, pool))
    rng = np.random.default_rng(seed)
    for _ in range(count):
        mapping = np.empty_like(genes)
        for dest, pool in pools:
            mapping[dest] = rng.choice(pool, len(dest), replace=False)
        yield [mapping[idx] for idx in positions]


def project(train, test):
    """Principal components via a small training Gram matrix."""
    center = train.mean(axis=0)
    x = train - center
    eig, vec = np.linalg.eigh(x @ x.T)
    require(eig[-2] > 1e-12, "Need two identifiable training components")
    basis = (x.T @ vec[:, -2:]) / np.sqrt(eig[-2:])
    return x @ basis, (test - center) @ basis


def cox_loss(params, x, design, event, penalty=0.05):
    """Four tanh units and an Efron negative partial log likelihood per event."""
    w = params.reshape(x.shape[1] + 2, 4)
    h = np.tanh(x @ w[:-2] + w[-2])
    eta = h @ w[-1]
    shift = eta.max()
    mass = design * np.exp(eta - shift)
    sums = mass.sum(axis=1)
    loss = np.log(sums).mean() + shift - eta[event].mean()
    delta = (mass / sums[:, None]).mean(axis=0) - event / event.sum()
    dh = np.outer(delta, w[-1]) * (1 - h**2)
    grad = np.vstack((x.T @ dh, dh.sum(axis=0), delta @ h))
    return loss + penalty * (params @ params) / 2, grad.ravel() + penalty * params


def cox_mlp(train, test, time, event, seed):
    design = risk_design(time, event)
    w = np.random.default_rng(seed).normal(0, 0.5, size=(train.shape[1] + 2, 4))
    for _ in range(STEPS):
        _, grad = cox_loss(w.ravel(), train, design, event)
        w -= 0.05 * grad.reshape(w.shape)
    return np.tanh(test @ w[:-2] + w[-2]) @ w[-1]


def baseline_inputs(data, tr, te):
    z = data.features
    labels = np.unique(data.arm[tr])
    arm = (data.arm[:, None] == labels).astype(float)
    yield "Constant", np.zeros_like(z[tr, :1]), np.zeros_like(z[te, :1])
    for name, x in [
        ("Histology", z[:, 2:]),
        ("E2F only", z[:, :1]),
        ("Inflammatory only", z[:, 1:2]),
        (MOLECULAR, z[:, :2]),
        ("Pathways + histology", z),
        ("Intensity median and SD", data.quality),
        ("Treatment arm", arm),
    ]:
        yield name, x[tr], x[te]
    yield "Two principal components", *project(data.ranks[tr], data.ranks[te])
    weights = np.random.default_rng(62661).normal(size=(data.ranks.shape[1], 2))
    yield "Two Gaussian projections", data.ranks[tr] @ weights, data.ranks[te] @ weights


def signal(data, tr, te, seed, fold):
    """Fit and evaluate all full-review survival controls on the same fold."""
    t, d = data.time[tr], data.event[tr]
    pairs = strict_pairs(data.time[te], data.event[te])

    def evaluate(a, b, penalty):
        x, xt = standardize(a, b)
        model = fit(x, t, d, penalty)
        require(not model.reason, f"Full-budget fit failed: {model.reason}")
        return concordance_counts(model.predict(xt), pairs)

    measures = {}
    for name, a, b in baseline_inputs(data, tr, te):
        measures[name] = evaluate(a, b, SPEC["ridge"])
        if name == MOLECULAR:
            for penalty in [0.1, 10.0]:
                measures[f"Both, ridge {penalty:g}"] = evaluate(a, b, penalty)
    for j, sets in enumerate(matched_sets(data.ranks[tr], data.gene_sets, [seed, fold, 774])):
        scores = np.column_stack([data.ranks[:, idx].mean(axis=1) for idx in sets])
        measures[f"Matched {j}"] = evaluate(scores[tr], scores[te], SPEC["ridge"])
    return measures


def classifiers(x, labels, xt, seed):
    """Only paid status is passed. Early censoring is charged but absent from loss."""
    known = labels >= 0
    y = labels[known]
    counts = np.bincount(y, minlength=2)
    prior = (counts[1] + 1) / (len(y) + 2)
    models = {
        "Logistic": LogisticRegression(max_iter=1000),
        SVM: LinearSVC(C=1.0, dual=False, random_state=seed),
        "Forest": RandomForestClassifier(
            n_estimators=200, max_depth=2, min_samples_leaf=5, random_state=seed, n_jobs=1
        ),
        "Boosted stumps": GradientBoostingClassifier(
            n_estimators=25, learning_rate=0.05, max_depth=1, random_state=seed
        ),
        "Binary MLP": MLPClassifier(
            hidden_layer_sizes=(4,),
            activation="tanh",
            alpha=1.0,
            learning_rate_init=0.01,
            max_iter=STEPS,
            solver="adam",
            batch_size=len(y) or 1,
            n_iter_no_change=STEPS + 1,
            random_state=seed,
        ),
    }
    forecasts = {"Smoothed prior": np.full(len(xt), prior)}
    fallback = min(counts) < 5
    for name, estimator in models.items():
        if fallback:
            forecasts[name] = np.full(len(xt), prior - 0.5 if name == SVM else prior)
            continue
        with warnings.catch_warnings():
            if name == "Binary MLP":
                # Fixed updates, independent of test set or convergence diagnostics.
                warnings.filterwarnings(
                    "ignore",
                    category=ConvergenceWarning,
                    message="Stochastic Optimizer: Maximum iterations.*",
                )
            estimator.fit(x[known], y)
        if name == SVM:
            forecasts[name] = estimator.decision_function(xt)
        else:
            forecasts[name] = estimator.predict_proba(xt)[:, 1]
    return forecasts, bool(fallback)


def classification_counts(target, score, margin=False):
    """Within-fold ranks, confusion and probability loss. Never rank across folds."""
    known = target >= 0
    y, score = target[known], score[known]
    require(np.isfinite(score).all(), "Nonfinite classification score")
    n, p = np.bincount(y, minlength=2)
    auc = ap = 0.0
    if n * p:
        auc, ap = roc_auc_score(y, score), average_precision_score(y, score)
    flagged = score >= (0 if margin else 0.5)
    tp = np.sum(flagged & (y == 1))
    fp = np.sum(flagged & (y == 0))
    return np.array(
        [
            auc * n * p,
            n * p,
            ap * p,
            p if n else 0,
            tp,
            fp,
            n - fp,
            p - tp,
            0 if margin else ((score - y) ** 2).sum(),
        ]
    )


def divide(a, b):
    return float(a / b) if b else None


def classification_metrics(row, margin=False):
    auc, pairs, ap, positives, tp, fp, tn, fn, sse = row
    return {
        "AUROC": divide(auc, pairs),
        "AP": divide(ap, positives),
        "Precision": divide(tp, tp + fp),
        "Recall": divide(tp, tp + fn),
        "Specificity": divide(tn, tn + fp),
        "F1": divide(2 * tp, 2 * tp + fp + fn),
        "Brier": None if margin else divide(sse, tp + fp + tn + fn),
        "counts": [int(v) for v in (tp, fp, tn, fn)],
    }


def random_ap(negative, positive):
    """Expected AP over all untied random rankings, with fixed class counts."""
    if not negative or not positive:
        return None
    m = negative + positive
    # Conditional on a positive at rank k, (k-1) earlier positions sample m-1 records.
    k = np.arange(1, m + 1)
    return float(np.mean((1 + (k - 1) * (positive - 1) / (m - 1)) / k))


def calibration_bins(labels, probabilities):
    known = labels >= 0
    p = probabilities[known]
    idx = np.searchsorted([0.2, 0.5], p, side="right")
    return np.column_stack(
        [
            np.bincount(idx, minlength=3),
            np.bincount(idx, weights=p, minlength=3),
            np.bincount(idx, weights=labels[known], minlength=3),
        ]
    )


def run(data):
    survival = defaultdict(list)
    binary, capacity = [], []
    y = horizon(data.time, data.event)
    support = defaultdict(list)
    for seed in SPEC["partitions"]:
        full = defaultdict(lambda: np.zeros(2))
        splits = list(split_indices(data.event, seed))
        for fold, (tr, te) in enumerate(splits):
            for name, counts in signal(data, tr, te, seed, fold).items():
                full[name] += counts
        for name, (wins, pairs) in full.items():
            survival[name].append(float(wins / pairs))
        for budget in (80, 100):
            for start in SPEC["starts"] if budget == 80 else [SPEC["starts"][0]]:
                totals = defaultdict(lambda: np.zeros(9))
                cox = defaultdict(lambda: np.zeros(2))
                calibration = np.zeros((3, 3))
                for fold, (tr, te) in enumerate(splits):
                    x, xt = standardize(data.features[tr, :2], data.features[te, :2])
                    order = permutation(len(tr), seed, start, fold)
                    n = int(sizes(len(tr))[SPEC["budgets"].index(budget)])
                    idx = np.sort(order[:n])
                    train = tr[idx]
                    t, d = data.time[train], data.event[train]
                    model = fit(x[idx], t, d, SPEC["ridge"])
                    require(not model.reason, f"High-budget fit failed: {model.reason}")
                    init = 100 * seed + fold
                    scores = cox_mlp(x[idx], xt, t, d, init)
                    forecasts, fallback = classifiers(x[idx], y[train], xt, init)
                    pairs = strict_pairs(data.time[te], data.event[te])
                    cox["Cox"] += concordance_counts(model.predict(xt), pairs)
                    cox["Cox MLP"] += concordance_counts(scores, pairs)
                    for name, prediction in forecasts.items():
                        totals[name] += classification_counts(y[te], prediction, name == SVM)
                    calibration += calibration_bins(y[te], forecasts["Logistic"])
                    support[budget].append(
                        {
                            "seed": seed,
                            "start": start,
                            "fold": fold,
                            "paid": n,
                            "train": np.bincount(y[train] + 1, minlength=3).tolist(),
                            "test": np.bincount(y[te] + 1, minlength=3).tolist(),
                            "fallback": fallback,
                        }
                    )
                key = {"seed": seed, "start": start, "budget": budget}
                capacity.append({**key, "scores": {k: float(v[0] / v[1]) for k, v in cox.items()}})
                binary.append(
                    {
                        **key,
                        "calibration": calibration.tolist(),
                        "scores": {
                            k: classification_metrics(v, k == SVM) for k, v in totals.items()
                        },
                    }
                )
    return {"full": survival, "capacity": capacity, "binary": binary, "support": support}


def describe(values):
    return f"{np.mean(values):.3f} ({min(values):.3f}–{max(values):.3f})"


def report(results):
    full = results["full"]
    reference = np.mean(full[MOLECULAR])
    matched = [np.mean(v) for k, v in full.items() if k.startswith("Matched")]
    lines = [
        "# OncoPredict model comparisons",
        "",
        (
            "Exploratory internal evaluation on 62 baseline specimens from "
            "[GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549). "
            "Each specimen is assumed to represent a different trial participant. "
            "The selected cohort contains 21 observed cancer events. "
            "Joint RMA processing predates our splits. The estimates cannot establish "
            "performance in new clinics or absolute individual risk."
        ),
        "",
        "## Full-review time-to-event models",
        "",
        (
            f"With all training records reviewed, the two pathway scores gave mean concordance "
            f"**{reference:.3f}**. The E2F score alone gave **{np.mean(full['E2F only']):.3f}** "
            f"and two principal components gave **{np.mean(full['Two principal components']):.3f}**. "
            "There is little evidence here that the particular pair of pathways is essential. "
            "The comparisons share patients and serve as checks on the original choice of inputs."
        ),
        "",
        "| Ridge Cox inputs | Mean C (partition range) |",
        "|---|---:|",
    ]
    for name, values in full.items():
        if not name.startswith("Matched"):
            lines.append(f"| {name} | {describe(values)} |")
    lines.extend(
        [
            "",
            (
                "C counts strict time orderings with the earlier event observed and gives half credit "
                "for tied scores. We sum correct and comparable counts across the three held-out folds "
                "before division, then average over ten event-stratified partitions. Ranges summarize "
                "sensitivity to partitioning. They have no confidence-interval interpretation."
            ),
            "",
            (
                "Per-specimen E2F targets and inflammatory response scores use mean within-array ranks. "
                "All models use training-pool scaling and an event-averaged Efron loss with ridge 1 "
                "unless shown. Histology distinguishes dysplasia from hyperplasia. Treatment arm is a "
                "one-hot diagnostic only. Median and standard deviation of mapped intensities are weak "
                "proxies for assay quality. These controls cannot rule out batch or composition effects. "
                "Principal components use centered training ranks and the Gaussian projection uses a "
                "single fixed draw on the same gene universe."
            ),
            "",
            "### Matched gene controls",
            "",
            (
                f"Across **{len(matched)}** matched control replicates, mean C was **{describe(matched)}** "
                f"with **{sum(c >= reference for c in matched)}** reaching the observed two-pathway C. "
                "Each training fold defines 25 strata by crossing quintiles of mean rank and rank SD "
                "across its profiles. Within each stratum we sample alternative genes without replacement, "
                "excluding both original pathways and preserving their sizes and shared membership. "
                "Control draws are deterministic within each fold and change across folds to keep matching "
                "independent of held-out profiles."
            ),
            "",
            (
                "Averaging over fold-specific draws narrows the range relative to using a single fixed "
                "signature. This is a descriptive check. It supplies neither a permutation p-value nor "
                "proof of biological specificity. Matching omits coexpression and cellular composition."
            ),
            "",
            "## Model capacity at two review budgets",
            "",
            (
                "Both survival models use the same two pathway scores, random paid subsets and held-out "
                "patients. The 80% budget buys 33–34 reviews with five starts per partition. "
                "The 100% budget buys 41–42 reviews and needs one fit per fold. Every duration and "
                "censoring indicator purchased enters the survival loss."
            ),
            "",
            "| Budget | Ridge Cox, mean C (range) | Neural Cox, mean C (range) |",
            "|---|---:|---:|",
        ]
    )
    for b in (80, 100):
        rows = [v["scores"] for v in results["capacity"] if v["budget"] == b]
        lines.append(
            f"| {b}% | {describe([v['Cox'] for v in rows])} | "
            f"{describe([v['Cox MLP'] for v in rows])} |"
        )
    lines.extend(
        [
            "",
            (
                "The neural Cox model has four tanh units and a linear output. It uses 120 full-batch "
                "gradient steps at 0.05 with an L2 penalty coefficient of 0.05. Both neural models use "
                "one initialization per fold shared across budgets. Model settings were fixed for "
                "these exploratory runs without an inner search. Single initializations and small "
                "training sets limit the interpretation of model differences."
            ),
            "",
            "## Three-year classification",
            "",
            (
                "Of 62 baseline records, **12** have events by year three and **45** are known event-free "
                "through that time, including later events. The **5** earlier censored records still cost "
                "one review each when selected, and contribute to neither binary loss nor scoring. "
                "These complete-status estimates may be biased by informative censoring. Observed "
                "prevalence among evaluable records is 12/57 (21.1%)."
            ),
            "",
            (
                "Training uses the two pathway scores. The controls are L2 logistic regression and "
                "linear SVM (C = 1), a 200-tree random forest (depth 2, minimum leaf size 5), "
                "25 gradient-boosted stumps (rate 0.05), and a four-unit tanh MLP (120 full-batch Adam "
                "steps, learning rate 0.01, alpha 1). Fewer than five paid examples of either class "
                "triggers the same smoothed training prior for every classifier, (positives + 1) / "
                "(known + 2). All reported means retain those fits."
            ),
            "",
            "| Budget | Paid positives | Prior fallback folds | Single-class test folds | Expected AP under random ranking |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for b, rows in results["support"].items():
        positive = [x["train"][2] for x in rows]
        fallback = sum(v["fallback"] for v in rows)
        ap = [random_ap(*x["test"][1:]) for x in rows]
        keep = [i for i, v in enumerate(ap) if v is not None]
        baseline = np.average([ap[i] for i in keep], weights=[rows[i]["test"][2] for i in keep])
        lines.append(
            f"| {b}% | {min(positive)}–{max(positive)} | {fallback}/{len(rows)} | "
            f"{len(rows) - len(keep)}/{len(rows)} | {baseline:.3f} |"
        )
    lines.extend(
        [
            "",
            (
                "AUROC uses positive–negative pair counts as fold weights and noninterpolated average "
                "precision (AP) uses positive counts. Single-class test folds contribute to neither. "
                "Random AP averages over all possible untied orders at each fold’s class counts. "
                "A tied constant forecast instead yields each fold’s prevalence. Thresholds are ≥0.5 "
                "for probabilities and ≥0 for SVM margins. The Brier score is mean squared probability "
                "error, with no probability conversion for the SVM."
            ),
            "",
            "| Budget | Model | AUROC | AP | Precision | Recall | Specificity | F1 | Brier | TP / FP / TN / FN, first split |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|---|",
        ]
    )
    for b in (80, 100):
        rows = [v["scores"] for v in results["binary"] if v["budget"] == b]
        for name in rows[0]:
            cells = []
            for metric in ("AUROC", "AP", "Precision", "Recall", "Specificity", "F1", "Brier"):
                values = [v[name][metric] for v in rows if v[name][metric] is not None]
                suffix = f" ({len(values)}/{len(rows)})" if len(values) < len(rows) else ""
                cells.append(f"{np.mean(values):.3f}{suffix}" if values else "—")
            counts = " / ".join(map(str, rows[0][name]["counts"]))
            lines.append(f"| {b}% | {name} | {' | '.join(cells)} | {counts} |")
    lines.extend(
        [
            "",
            (
                "Threshold metrics pool predictions across folds within each partition and start. "
                "We then average defined values across runs. A dash means unavailable or undefined. "
                "Parentheses indicate the fraction of runs with a defined value when some are missing. "
                "The final column shows counts for the first prespecified partition and start only. "
                "Every run evaluates the same 57 known outcomes. Repeated splits add no patients."
            ),
            "",
            "### Logistic calibration at full review",
            "",
            (
                "The first partition contributes one held-out prediction per evaluable patient. "
                "With only 12 events, these descriptive bins cannot establish calibration."
            ),
            "",
            "| Forecast bin | Count | Mean forecast | Observed fraction |",
            "|---|---:|---:|---:|",
        ]
    )
    cal = next(v["calibration"] for v in results["binary"] if v["budget"] == 100)
    for label, (n, total, events) in zip(["[0, 0.2)", "[0.2, 0.5)", "[0.5, 1]"], cal):
        cells = f"{total / n:.3f} | {events / n:.3f}" if n else "— | —"
        lines.append(f"| {label} | {int(n)} | {cells} |")
    lines.extend(
        [
            "",
            (
                "A model can rank many pairs correctly yet miss most events at a fixed threshold. "
                "Thresholds here are research diagnostics only. This small, outcome-enriched trial "
                "sample cannot resolve which algorithm would work best on independent patients."
            ),
            "",
            (
                "Run `PYTHONPATH=src .venv/bin/python -m oncopredict.comparators` after data acquisition "
                "to regenerate this report and local aggregate results in `runs/comparators.json`. "
                "See the [analysis specification](../docs/protocol.md) and [project plan](../PROJECT_PLAN.md)."
            ),
            "",
        ]
    )
    return "\n".join(lines)


def main():
    with threadpool_limits(limits=1):
        results = run(load())
    for directory in ("reports", "runs"):
        (ROOT / directory).mkdir(exist_ok=True)
    (ROOT / "runs/comparators.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    (ROOT / "reports/comparators.md").write_text(report(results))
    print("Wrote reports/comparators.md")


if __name__ == "__main__":
    main()
