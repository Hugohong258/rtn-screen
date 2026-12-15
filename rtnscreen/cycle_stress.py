"""Timing-level intervention. Inject missed and extra cycles before binning."""

import argparse
from pathlib import Path

import numpy as np

from .benchmark import save_rows
from .cycles import BINS, rebin
from .screen import measure
from .simulate import states


def trial(rng, positive, sd):
    """~32 cycles/bin. No cycle labels are supplied to the detector."""
    n = BINS * 32
    latent, _ts = states(rng)
    # Markov state is generated in cycle index here. Compress the time
    # occupied by faster cycles by deriving t from the periods themselves.
    state = (np.repeat(latent, 32) > 0.5).astype(float)
    rate = 50.0e6 * (1 + 0.035 * state * int(positive))
    period = 1 / rate * np.exp(rng.normal(0, sd, n))
    t = np.r_[0.0, np.cumsum(period)]
    clean = rebin(t, np.r_[1 / period, 1 / period[-1]])
    # Separate the single edits, keeping their location independent of state.
    pos = rng.choice(np.arange(12, n - 12, 29), 12, replace=False)
    missing, extra = pos[:6], pos[6:]
    after = np.ones(n + 1, dtype=bool)
    after[missing] = False
    mid = 0.5 * (t[extra] + t[extra + 1])
    bad = np.sort(np.r_[t[after], mid])
    dt = np.diff(bad)
    distorted = rebin(bad, np.r_[1 / dt, 1 / dt[-1]])
    # A verified intervention is one where every bin touched by the
    # modified period is actually hidden in the scored waveform.
    starts = np.r_[t[missing - 1], t[extra]]
    ends = np.r_[t[missing + 1], t[extra + 1]]
    grid = np.linspace(0, t[-1], BINS + 1)
    mask = np.isnan(distorted.hz)
    caught = sum(
        bool(np.all(mask[(grid[:-1] < b) & (grid[1:] > a)]))
        for a, b in zip(starts, ends)
    )
    return [
        int(measure(clean.hz).decision() == "review"),
        int(measure(distorted.hz).decision() == "review"),
        caught,
        int(mask.sum()),
    ]


def run(dest, count=250):
    dest.mkdir(exist_ok=True, parents=True)
    rows = []
    for idx, sd in enumerate((0.02, 0.05)):
        for positive in (False, True):
            rng = np.random.default_rng([487214, idx, int(positive)])
            data = np.array([trial(rng, positive, sd) for _ in range(count)])
            rows.append(
                {
                    "positive": int(positive),
                    "log_period_sd": sd,
                    "n": count,
                    "clean_review": int(data[:, 0].sum()),
                    "corrupt_review": int(data[:, 1].sum()),
                    "lost": int(np.sum(data[:, 0] > data[:, 1])),
                    "gained": int(np.sum(data[:, 0] < data[:, 1])),
                    "raw_edits": count * 12,
                    "all_affected_bins_masked": int(data[:, 2].sum()),
                    "median_masked_bins": float(np.median(data[:, 3])),
                }
            )
    save_rows(dest / "cycle_stress.csv", rows)
    print(rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("run"))
    run(cli.parse_args().out)
