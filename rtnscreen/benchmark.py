"""Split-calibrate a frozen score, then evaluate independent labelled panels.

    python -m rtnscreen.benchmark --jobs 4 --out run

For every negative family take its 25th largest of 2499 calibration scores.
Raise an alert only if the score is strictly greater than their maximum.
Every comparator receives its own calibration under the same rule.
"""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import beta, rankdata

from .screen import measure
from .simulate import NEGATIVE, POSITIVE, STRESS, simulate

PANEL = NEGATIVE + POSITIVE + STRESS
METHODS = ("score", "persistent_split", "split_snr", "max_jump")
CALIBRATION = 2499
RANK = 25
SEEDS = {"calibration": 861511, "test": 972822}


def sample(job):
    phase, name, size = job
    rng = np.random.default_rng([SEEDS[phase], PANEL.index(name)])
    out = np.zeros((size, len(METHODS) + 3))
    for i in range(size):
        x, amp, times = simulate(name, rng)
        ev = measure(x, locations=bool(amp))
        out[i, : len(METHODS)] = [getattr(ev, m) for m in METHODS]
        out[i, -3] = ev.line_fraction >= 0.38
        if amp:
            out[i, -2] = abs(ev.amplitude / amp - 1)
            if ev.edges:
                out[i, -1] = np.mean(
                    np.min(np.abs(np.subtract.outer(ev.edges, times)), axis=1) <= 3
                )
    return name, out


def save_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def limits(k, n):
    """Marginal two-sided Clopper-Pearson confidence interval within one panel."""
    lo = 0.0 if k == 0 else beta.ppf(0.025, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(0.975, k + 1, n - k)
    return round(float(lo), 7), round(float(hi), 7)


def calibrate(cal):
    critical = np.array(
        [np.sort(cal[k][:, : len(METHODS)], axis=0)[-RANK] for k in NEGATIVE]
    )
    cut = np.max(critical, axis=0)
    data = {
        "seed": SEEDS["calibration"],
        "n_per_family": CALIBRATION,
        "upper_rank": RANK,
        "families": list(NEGATIVE),
        "thresholds": dict(zip(METHODS, cut.tolist())),
        "binding": {
            m: NEGATIVE[i] for m, i in zip(METHODS, np.argmax(critical, axis=0))
        },
    }
    return data


def auc(neg, pos):
    n = len(pos)
    return float(
        (rankdata(np.r_[pos, neg])[:n].sum() - n * (n + 1) / 2) / (len(neg) * n)
    )


def evaluate(test, params, dest):
    records, summaries, estimation = [], [], []
    for name, arr in test.items():
        group = (
            "null" if name in NEGATIVE else "target" if name in POSITIVE else "stress"
        )
        for j, m in enumerate(METHODS):
            hits = arr[:, j] > params["thresholds"][m]
            k = int(hits.sum())
            lo, hi = limits(k, len(arr))
            records.append(
                {
                    "panel": group,
                    "case": name,
                    "method": m,
                    "n": len(arr),
                    "flagged": k,
                    "fraction": round(k / len(arr), 7),
                    "lo95": lo,
                    "hi95": hi,
                    "regular": int(arr[:, -3].sum()),
                }
            )
            if name in POSITIVE and m == "score" and k:
                err = arr[hits, -2]
                estimation.append(
                    {
                        "case": name,
                        "flagged": k,
                        "median_relative_error": round(float(np.median(err)), 7),
                        "p90_relative_error": round(float(np.quantile(err, 0.90)), 7),
                        "witness_precision_3bins": round(
                            float(arr[hits, -1].mean()), 7
                        ),
                        "all_four_3bins": round(float((arr[hits, -1] == 1).mean()), 7),
                    }
                )
    for j, m in enumerate(METHODS):
        no = np.concatenate([test[k][:, j] for k in NEGATIVE])
        yes = np.concatenate([test[k][:, j] for k in POSITIVE])
        cut = params["thresholds"][m]
        summaries.append(
            {
                "method": m,
                "n_negative": len(no),
                "false_alerts": int((no > cut).sum()),
                "n_positive": len(yes),
                "missed": int((yes <= cut).sum()),
                "auroc": round(auc(no, yes), 7),
            }
        )
    save_rows(dest / "panels.csv", records)
    save_rows(dest / "benchmark.csv", summaries)
    save_rows(dest / "estimation.csv", estimation)
    return summaries


def execute(jobs, dest):
    dest.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        cal = dict(
            pool.map(sample, [("calibration", k, CALIBRATION) for k in NEGATIVE])
        )
        params = calibrate(cal)
        (dest / "thresholds.json").write_text(
            json.dumps(params, indent=2) + "\n", encoding="utf-8"
        )
        print(params["thresholds"], flush=True)
        tasks = [
            ("test", k, 3000 if k in NEGATIVE else 2000 if k in POSITIVE else 1000)
            for k in PANEL
        ]
        test = dict(pool.map(sample, tasks))
    for row in evaluate(test, params, dest):
        print(row, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--jobs", type=int, default=2)
    cli.add_argument("--out", type=Path, default=Path("run"))
    args = cli.parse_args()
    execute(args.jobs, args.out)
