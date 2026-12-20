"""How many events does an external test need? Simulated precision of Harrell's C."""

import argparse
import csv
import io

import numpy as np

from .cohort import ROOT, require
from .frozen import PLAN, verify_scope

PRECISION = ROOT / "reports/frozen_precision.csv"
CALIBRATION_N = 4000


def event_probability(b, mu, s):
    """Exact P(T < C) given scores: hazard exp(b s) against censoring rate mu."""
    rate = np.exp(b * s)
    return float(np.mean(rate / (rate + mu)))


def censor_rate(b, s, fraction):
    lo, hi = 1e-6, 1e6
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if event_probability(b, mid, s) > fraction:
            lo = mid
        else:
            hi = mid
    return np.sqrt(lo * hi)


def sample(rng, n, b, mu):
    s = rng.standard_normal(n)
    t = rng.exponential(np.exp(-b * s))
    c = rng.exponential(1 / mu, n)
    return s, np.minimum(t, c), t <= c


def harrell(s, t, d):
    i, j = np.nonzero(d[:, None] & (t[:, None] < t[None, :]))
    if not len(i):
        return np.nan
    delta = s[i] - s[j]
    return ((delta > 0).sum() + 0.5 * (delta == 0).sum()) / len(i)


def calibrate(target, fraction, seed):
    """Choose b, then mu, so a large censored sample has the target C and event fraction."""
    rng = np.random.default_rng([seed, 0])
    s0 = rng.standard_normal(CALIBRATION_N)
    u = rng.exponential(size=CALIBRATION_N)
    v = rng.exponential(size=CALIBRATION_N)

    def c_for(b):
        mu = censor_rate(b, s0, fraction)
        t = u * np.exp(-b * s0)
        c = v / mu
        return harrell(s0, np.minimum(t, c), t <= c), mu

    lo, hi = 0.0, 5.0
    for _ in range(40):
        mid = (lo + hi) / 2
        if c_for(mid)[0] < target:
            lo = mid
        else:
            hi = mid
    b = (lo + hi) / 2
    achieved, mu = c_for(b)
    require(abs(achieved - target) < 0.002, "Calibration failed")
    return b, mu


def table():
    verify_scope()
    fraction = PLAN["precision_event_fraction"]
    rows = [["true_c", "nominal_events", "participants", "mean_events", "mean_c", "sd_c"]]
    rows[0] += ["half_width", "undefined"]
    for k, target in enumerate(PLAN["precision_true_c"]):
        b, mu = calibrate(target, fraction, PLAN["precision_seed"] + k)
        for events in PLAN["precision_events"]:
            n = round(events / fraction)
            rng = np.random.default_rng([PLAN["precision_seed"], k, events])
            values, counts = [], []
            for _ in range(PLAN["precision_replicates"]):
                s, t, d = sample(rng, n, b, mu)
                values.append(harrell(s, t, d))
                counts.append(d.sum())
            values = np.array(values)
            ok = values[np.isfinite(values)]
            sd = ok.std(ddof=1)
            rows.append(
                [target, events, n, float(np.mean(counts)), float(ok.mean()), float(sd)]
                + [float(1.96 * sd), int(len(values) - len(ok))]
            )
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    for row in rows:
        writer.writerow(f"{x:.6f}" if isinstance(x, float) else x for x in row)
    return out.getvalue()


def minimum(text):
    rows = list(csv.DictReader(io.StringIO(text)))
    result = {}
    for target in PLAN["precision_true_c"]:
        for width in PLAN["precision_half_widths"]:
            hits = [
                int(r["nominal_events"])
                for r in rows
                if float(r["true_c"]) == target and float(r["half_width"]) <= width
            ]
            result[target, width] = min(hits) if hits else None
    return result


def run(verify):
    text = table()
    if verify:
        require(PRECISION.read_text() == text, "Precision table does not reproduce")
    else:
        PRECISION.write_text(text)
    for (target, width), events in minimum(text).items():
        shown = events if events else f"> {max(PLAN['precision_events'])}"
        print(f"True C {target:.2f}: half-width <= {width:.3f} needs {shown} events")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    run(cli.parse_args().verify)
