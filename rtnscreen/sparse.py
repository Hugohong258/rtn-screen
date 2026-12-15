"""Separate inspection queue for large, infrequent changes.

One excursion can be a step, a pulse or a censored long dwell. This routine
does not change any primary decision or convert unknown causes to RTN.
"""

import argparse
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter

from .benchmark import save_rows
from .screen import measure, runs
from .simulate import simulate


def sparse_location(x, ev):
    """Locate one well-supported long-duration change among below-cut records."""
    if (
        ev.decision() != "below"
        or ev.split_snr < 4.0
        or not 0.025 <= ev.low_share <= 0.975
    ):
        return None
    best, t = 0.70, None
    for a, b in runs(np.isfinite(x)):
        if b - a < 66:
            continue
        u = (median_filter(x[a:b], 5, mode="reflect") - ev.low) / ev.amplitude
        z = np.r_[0.0, np.cumsum(np.clip(u, -0.5, 1.5))]
        i = np.arange(32, b - a - 31)
        p = (z[i - 2] - z[i - 32]) / 30
        q = (z[i + 32] - z[i + 2]) / 30
        sharp = abs((z[i - 3] - 2 * z[i] + z[i + 3]) / 3)
        quality = np.minimum(
            sharp, 1 - np.maximum(abs(np.minimum(p, q)), abs(np.maximum(p, q) - 1))
        )
        k = int(np.argmax(quality))
        if quality[k] > best:
            best, t = quality[k], a + int(i[k])
    return t


def diagnostic(dest):
    rows = []
    for j, name in enumerate(
        ("rare", "one_step", "one_pulse", "short_bursts", "spikes", "ar", "pink")
    ):
        rng = np.random.default_rng([482066, j])
        extra = primary = 0
        for _ in range(1000):
            x, _, _ = simulate(name, rng)
            ev = measure(x)
            extra += int(sparse_location(x, ev) is not None)
            primary += int(ev.decision() == "review")
        rows.append(
            {"case": name, "n": 1000, "primary": primary, "extra_review": extra}
        )
    dest.mkdir(exist_ok=True, parents=True)
    save_rows(dest / "sparse_queue.csv", rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("run"))
    diagnostic(cli.parse_args().out)
