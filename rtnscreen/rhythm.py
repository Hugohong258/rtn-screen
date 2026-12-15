"""Sensitivity analysis for periodic signals with random phase wander.

Optional warning only. The primary scores, calibrated thresholds and
published counts are unchanged. The 0.25 warning level was chosen on a
pilot panel. New seeds and additional jitter strengths test its limits.
"""

import argparse
from pathlib import Path

import numpy as np

from .benchmark import save_rows
from .dataset import records
from .screen import measure, thresholds
from .simulate import POSITIVE, N, T, background, impulse, simulate, unit
from .strict import cutoff

LEVEL = 0.25
SEED = 210587949


def warning(ev, threshold=None):
    return ev.decision(threshold) == "review" and ev.line_fraction >= LEVEL


def phase_null(rng, scale):
    phase = (
        rng.uniform(5, 25) * T
        + rng.random()
        + scale * unit(np.cumsum(rng.normal(size=N)))
    )
    x = background(rng) + 6.0 * ((phase % 1) < rng.uniform(0.27, 0.73))
    impulse(x, rng)
    return x


def evaluate(name, generator, limits):
    counts = np.zeros((2, 2), dtype=int)
    n = 0
    for x in generator:
        ev = measure(x)
        if ev.status != "ok":
            raise ArithmeticError("Expected an eligible capture")
        n += 1
        for j, t in enumerate(limits):
            counts[j] += int(ev.decision(t) == "review"), int(warning(ev, t))
    a, b, c, d = map(int, counts.ravel())
    return {
        "case": name,
        "n": n,
        "primary": a,
        "primary_warning": b,
        "primary_unwarned": a - b,
        "strict": c,
        "strict_warning": d,
        "strict_unwarned": c - d,
    }


def run(dest):
    limits = [thresholds()["score"], cutoff()]
    rows = []
    for j, scale in enumerate((0, 0.06, 0.12, 0.24, 0.48)):
        rng = np.random.default_rng([SEED, j])
        n = 10000 if scale == 0.12 else 2500
        seq = (phase_null(rng, scale) for _ in range(n))
        rows.append(evaluate(f"phase_sd_{scale:.2f}", seq, limits))
    for j, name in enumerate(POSITIVE, 10):
        rng = np.random.default_rng([SEED, j])
        rows.append(
            evaluate(name, (simulate(name, rng)[0] for _ in range(2000)), limits)
        )
    measured = (x for r, x in records() if x is not None and measure(x).status == "ok")
    rows.append(evaluate("chip4", measured, limits))
    dest.mkdir(exist_ok=True, parents=True)
    save_rows(dest / "rhythm.csv", rows)
    for row in rows:
        print(row)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("run"))
    run(cli.parse_args().out)
