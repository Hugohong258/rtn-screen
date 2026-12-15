"""Optional low-alert operating point with a simultaneous tolerance guarantee.

Use a separate calibration and holdout stream. The guarantee concerns the
ten specified simulation laws only. It does not extend to unseen hardware.
"""

import json
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from math import comb
from pathlib import Path

import numpy as np

from .benchmark import PANEL, limits, save_rows
from .screen import measure, thresholds
from .simulate import NEGATIVE, POSITIVE, simulate

N_CAL = 19999
N_NULL = 10000
N_TARGET = 2000
RANK = 10
INVERSE_ALPHA = 1000
SEED_CAL = 88146037
SEED_TEST = 31370204
DEFAULT = Path(__file__).resolve().with_name("strict.json")


def failure(n=N_CAL, k=RANK, t=INVERSE_ALPHA):
    """Union bound on failure of the tolerance guarantee. Integer proof."""
    numerator = len(NEGATIVE) * sum(comb(n, j) * (t - 1) ** (n - j) for j in range(k))
    denominator = t**n
    if 20 * numerator > denominator:
        raise ArithmeticError("Simultaneous confidence below 95 percent")
    return numerator / denominator


def cutoff():
    return json.loads(DEFAULT.read_text(encoding="utf8"))["cutoff"]


def simulate_panel(job):
    name, seed, n = job
    rng = np.random.default_rng([seed, PANEL.index(name)])
    scores = np.fromiter(
        (measure(simulate(name, rng)[0]).score for _ in range(n)), float, count=n
    )
    return name, scores


def calibrate(pool):
    upper = failure()
    cal = pool.map(simulate_panel, [(k, SEED_CAL, N_CAL) for k in NEGATIVE])
    cuts = {case: float(np.partition(scores, -RANK)[-RANK]) for case, scores in cal}
    limit = max([thresholds()["score"], *cuts.values()])
    return {
        "n_per_family": N_CAL,
        "rank": RANK,
        "seed_cal": SEED_CAL,
        "seed_holdout": SEED_TEST,
        "target": 1 / INVERSE_ALPHA,
        "failure_upper": upper,
        "cutoff": limit,
        "by_family": cuts,
    }


def execute(dest, jobs):
    dest.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        spec = calibrate(pool)
        print(spec, flush=True)
        (dest / "strict.json").write_text(
            json.dumps(spec, indent=2) + "\n", encoding="utf8"
        )
        tests = pool.map(
            simulate_panel,
            [
                (
                    k,
                    SEED_TEST,
                    N_NULL if k in NEGATIVE else N_TARGET if k in POSITIVE else 1000,
                )
                for k in PANEL
            ],
        )
        rows = []
        for name, scores in tests:
            group = (
                "null"
                if name in NEGATIVE
                else "target"
                if name in POSITIVE
                else "stress"
            )
            primary = int((scores > thresholds()["score"]).sum())
            strict = int((scores > spec["cutoff"]).sum())
            lo, hi = limits(strict, len(scores))
            rows.append(
                {
                    "group": group,
                    "panel": name,
                    "n": len(scores),
                    "primary": primary,
                    "strict": strict,
                    "strict_lo95": lo,
                    "strict_hi95": hi,
                }
            )
            print(name, len(scores), primary, strict, flush=True)
        save_rows(dest / "strict_panels.csv", rows)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("run"))
    cli.add_argument("--jobs", type=int, default=2)
    a = cli.parse_args()
    execute(a.out, a.jobs)
