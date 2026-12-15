"""Seeded stress panels. The clean state process is defined before adding noise."""

import numpy as np
from scipy.signal import lfilter

from .cycles import BINS

N = BINS
T = np.arange(N) / N
NEGATIVE = (
    "white",
    "ar",
    "pink",
    "walk",
    "drift",
    "spikes",
    "one_step",
    "one_pulse",
    "short_bursts",
    "periodic",
)
POSITIVE = ("snr3", "snr4", "snr5", "snr6", "snr8")
STRESS = ("rare", "fast", "two_sources", "missing", "quantized", "periodic_jitter")


def unit(x):
    return (x - x.mean()) / x.std()


def colored(rng, rho):
    z = rng.normal(size=N + 256)
    return unit(lfilter([1], [1, -rho], z)[-N:])


def flicker(rng):
    v = np.fft.rfft(rng.normal(size=N))
    v[0] = 0
    v[1:] /= np.arange(1, len(v)) ** rng.uniform(0.40, 0.60)
    return unit(np.fft.irfft(v, n=N))


def background(rng):
    """Random mixture of white, short-range correlated and 1/f-like components."""
    a = rng.uniform(0.15, 1.0)
    b = rng.uniform(0, 0.75)
    return unit(
        rng.normal(size=N)
        + a * colored(rng, rng.uniform(0.25, 0.95))
        + b * flicker(rng)
    )


def impulse(x, rng, many=False):
    """Short additive glitches. Durations are one bin for this routine."""
    count = rng.integers(12, 55) if many else rng.integers(0, 6)
    i = rng.choice(N, count, replace=False)
    x[i] += rng.choice([-1.0, 1.0], count) * rng.uniform(6, 25, count)


def states(rng, mode="usual"):
    """Exact bin means of continuous alternating exponential dwells.

    In the primary panel condition on enough internal transitions and duty
    cycle. Never use an observed, noise-corrupted detector output for selection.
    """
    for _ in range(300):
        if mode == "rare":
            dwell = rng.uniform(330, 1200)
        elif mode == "fast":
            dwell = rng.uniform(1.2, 4.0)
        else:
            dwell = np.exp(rng.uniform(np.log(20), np.log(147)))
        p = rng.uniform(0.18, 0.82)
        means = np.array([2 * dwell * (1 - p), 2 * dwell * p])
        first = int(rng.random() < p)
        # Continue the process until it crosses the record boundary.
        m = max(32, int(2 * N / dwell))
        while True:
            ts = np.cumsum(rng.exponential(means[(first + np.arange(m)) % 2]))
            if ts[-1] >= N:
                break
            m *= 2
        ts = ts[ts < N]
        jumps = (1 - 2 * first) * (1 - 2 * (np.arange(len(ts)) % 2))
        idx = ts.astype(int)
        delta = np.bincount(idx, weights=jumps, minlength=N)
        frac = np.bincount(idx, weights=jumps * (ts - idx), minlength=N)
        s = first + np.cumsum(delta) - frac
        gaps = np.diff(np.r_[0.0, ts, N])
        backed = (gaps[1:] >= 10) & (gaps[:-1] >= 10)
        if mode == "usual" and (backed.sum() < 6 or not 0.08 <= s.mean() <= 0.92):
            continue
        if mode == "rare" and not (1 <= len(ts) <= 3):
            continue
        return s, ts
    raise ArithmeticError("Could not draw a latent path")


def simulate(kind, rng):
    """Return observation, actual level gap (if defined), latent edge times."""
    amp = 0.0
    times = np.array([])
    if kind == "white":
        x = rng.normal(size=N)
    elif kind == "ar":
        x = colored(rng, rng.uniform(0.4, 0.995))
    elif kind == "pink":
        x = flicker(rng)
    elif kind == "walk":
        x = unit(rng.normal(size=N).cumsum()) * rng.uniform(1, 6) + rng.normal(size=N)
    elif kind == "drift":
        x = background(rng)
        x += rng.uniform(2, 8) * np.sin(
            2 * np.pi * (rng.uniform(0.4, 15) * T + rng.random())
        )
        x += rng.uniform(-7, 7) * (T - 0.5)
    elif kind == "spikes":
        x = background(rng)
        impulse(x, rng, many=True)
    elif kind == "one_step":
        x = background(rng)
        x[rng.integers(40, N - 40) :] += rng.choice([-1.0, 1.0]) * rng.uniform(3, 15)
    elif kind == "one_pulse":
        x = background(rng)
        i = rng.integers(16, N - 160)
        x[i : rng.integers(i + 12, N - 10)] += rng.choice([-1.0, 1.0]) * rng.uniform(
            3, 15
        )
    elif kind == "short_bursts":
        x = background(rng)
        height = rng.uniform(3, 12)
        for i in rng.integers(0, N - 4, size=rng.integers(8, 65)):
            x[i : i + rng.integers(1, 5)] += height
    elif kind == "periodic":
        phase = rng.uniform(5, 25) * T + rng.random()
        x = background(rng) + rng.uniform(3, 12) * (
            (phase % 1) < rng.uniform(0.27, 0.73)
        )
    elif kind == "periodic_jitter":
        phase = (
            rng.uniform(5, 25) * T
            + rng.random()
            + 0.12 * unit(np.cumsum(rng.normal(size=N)))
        )
        x = background(rng) + 6.0 * ((phase % 1) < rng.uniform(0.27, 0.73))
    elif kind == "two_sources":
        x = background(rng) + 5 * states(rng)[0] + 4 * states(rng)[0]
    elif kind in POSITIVE or kind in ("rare", "fast", "missing", "quantized"):
        x = background(rng)
        amp = float(kind[3:]) if kind.startswith("snr") else 6.0
        s, times = states(rng, kind if kind in ("rare", "fast") else "usual")
        x += amp * (s - 0.5)
        if kind == "missing":
            for t in rng.integers(0, N - 25, size=4):
                x[t : t + 20] = np.nan
        if kind == "quantized":
            x = np.round(x)
    else:
        raise ValueError(kind)
    if kind != "spikes":
        impulse(x, rng)
    return x, amp, times
