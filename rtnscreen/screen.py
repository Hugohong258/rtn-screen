"""Evidence for recurrent two-level structure in a 2048-bin frequency trace.

A positive screen is a reason to inspect a capture. A recurrent periodic
two-level interferer can pass. The score is not a posterior probability.
"""

import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter

from .cycles import BINS


@lru_cache(None)
def thresholds():
    path = Path(__file__).with_name("thresholds.json")
    return json.loads(path.read_text(encoding="utf-8"))["thresholds"]


def runs(ok):
    """Half-open intervals. A nonfinite bin always splits a run."""
    indices = np.flatnonzero(np.diff(np.r_[False, ok, False]))
    return list(zip(indices[::2].tolist(), indices[1::2].tolist()))


def partition(x):
    """Optimal 1-D two-means cut on winsorized values, then median levels."""
    u = np.sort(x)
    n = len(u)
    k = max(1, n // 100)
    v = np.clip(u, u[k], u[-1 - k])
    v = v - np.median(v)
    s = np.cumsum(v)
    idx = np.arange(1, n)
    gain = (n * s[:-1] - idx * s[-1]) ** 2 / (idx * (n - idx))
    cut = 1 + int(np.argmax(gain))
    return float(np.median(u[:cut])), float(np.median(u[cut:])), cut / n


def edge_quality(u):
    """Directional step qualities at cut i (between bins i-1 and i).

    u is expressed in units of the fitted level gap. Two long flanks
    must be close to opposite fitted levels, with most of the transition
    already visible within the two short flanks.
    """
    v = np.clip(u, -0.5, 1.5)
    cv = np.r_[0.0, np.cumsum(v)]
    i = np.arange(11, len(v) - 10)
    left = (cv[i - 1] - cv[i - 9]) / 8
    right = (cv[i + 9] - cv[i + 1]) / 8
    fast = (cv[i + 3] - 2 * cv[i] + cv[i - 3]) / 3
    up = np.minimum(1 - np.maximum(abs(left), abs(right - 1)), fast)
    down = np.minimum(1 - np.maximum(abs(right), abs(left - 1)), -fast)
    # Look beyond the immediate jump to avoid short bursts.
    outer_left = (cv[i - 5] - cv[i - 11]) / 6
    outer_right = (cv[i + 11] - cv[i + 5]) / 6
    up = np.minimum(up, 1.12 - np.maximum(abs(outer_left), abs(outer_right - 1)))
    down = np.minimum(down, 1.12 - np.maximum(abs(outer_right), abs(outer_left - 1)))
    return np.clip(np.stack([up, down]), 0.0, 1.0)


def recurrence(quality, gap=12, count=4):
    """Maximum weakest-link quality for count alternating, separated cuts.

    At ending cut i, keep the best possible minimum of a chain of length j.
    The running maximum makes this O(count * number of bins).
    """
    p = quality
    for _ in range(1, count):
        if p.shape[1] <= gap:
            return 0.0
        prev = np.maximum.accumulate(p[::-1, :-gap], axis=1)
        p = np.minimum(quality[:, -prev.shape[1] :], prev)
    return float(np.max(p)) if p.size else 0.0


def witness(q, level, gap=12, count=4):
    """A deterministic chain attaining the maximin quality, indices local to a run."""
    if level <= 0:
        return ()
    for direction in (0, 1):
        edges = []
        i = 0
        for j in range(count):
            a = np.flatnonzero(q[direction ^ (j % 2), i:] >= level)
            if not len(a):
                break
            t = i + int(a[0])
            edges.append(t + 11)
            i = t + gap
        if len(edges) == count:
            return tuple(edges)
    raise ArithmeticError("Missing recurrence witness")


def line_fraction(x):
    """Oversampled sinusoidal line power above four cycles per trace."""
    valid = np.isfinite(x)
    a = np.where(valid, x - np.nanmean(x), 0.0)
    energy = np.dot(a, a)
    if not energy:
        return 0.0
    peaks = np.abs(np.fft.rfft(a, n=4 * len(x))[17:-4])
    return float(2 * peaks.max() ** 2 / (len(x) * energy))


def sustained(u):
    """Baseline: four alternations among runs of at least ten bins each."""
    high = u > 0.5
    boundaries = np.r_[0, np.flatnonzero(np.diff(high)) + 1, len(high)]
    starts = boundaries[:-1][np.diff(boundaries) >= 10]
    lens = np.diff(boundaries)
    long = lens >= 10
    share = [int(lens[long & (high[boundaries[:-1]] == s)].sum()) for s in (0, 1)]
    return np.count_nonzero(np.diff(high[starts])) >= 4, share


@dataclass(frozen=True)
class Evidence:
    status: str
    score: float = 0.0
    split_snr: float = 0.0
    max_jump: float = 0.0
    quality: float = 0.0
    low: float = 0.0
    high: float = 0.0
    low_share: float = 0.0
    edges: tuple = ()
    persistent_split: float = 0.0
    line_fraction: float = 0.0

    @property
    def amplitude(self):
        return self.high - self.low

    def decision(self, threshold=None):
        if self.status != "ok":
            return "abstain"
        if self.line_fraction >= 0.38:
            return "regular"
        if threshold is None:
            threshold = thresholds()["score"]
        return "review" if self.score > threshold else "below"


def measure(values, *, locations=False):
    """One trace with arbitrary offset and positive units. Preserve NaN gaps."""
    x = np.asarray(values, dtype=float)
    if x.shape != (BINS,):
        raise ValueError(f"Expected {BINS} equal-duration bins")
    ok = np.isfinite(x)
    if ok.mean() < 0.90:
        return Evidence("masked")
    spans = runs(ok)
    if max(b - a for a, b in spans) < 256:
        return Evidence("fragmented")
    if len(spans) == 1 and ok.all():
        smooth = median_filter(x, 5, mode="reflect")
        dx = np.diff(x)
    else:
        smooth = np.full_like(x, np.nan)
        for a, b in spans:
            smooth[a:b] = median_filter(x[a:b], 5, mode="reflect")
        dx = np.diff(x)[ok[1:] & ok[:-1]]
    finite = smooth[ok]
    center = np.median(finite)
    low, high, share = partition(finite - center)
    low, high = low + center, high + center
    span = high - low
    noise = np.median(np.abs(dx)) / 0.9538725524
    floor = max(np.max(np.abs(finite)) * 1e-12, np.finfo(float).tiny)
    jump = float(np.max(abs(dx)) / max(noise, floor))
    if span <= floor:
        return Evidence("ok", max_jump=jump, low=float(center), high=float(center))
    dist = np.minimum(np.abs(x[ok] - low), np.abs(x[ok] - high))
    scale = max(float(np.median(dist) / 0.67448975), noise * 0.7, floor)
    sep = float(span / scale)
    best = 0.0
    regularity = line_fraction(smooth - center)
    persistent = 0.0
    occupancy = np.zeros(2, dtype=int)
    edges = ()
    if 0.06 <= share <= 0.94:
        for a, b in spans:
            if b - a < 58:
                continue
            u = (smooth[a:b] - low) / span
            recurring, lengths = sustained(u)
            occupancy += lengths
            if recurring:
                persistent = sep
            q = edge_quality(u)
            quality = recurrence(q)
            if quality > best:
                best = quality
                if locations:
                    edges = tuple(a + i for i in witness(q, best))
    score = min(sep, 8.0) * best**2 if min(occupancy) >= 64 else 0.0
    if regularity >= 0.38:
        score = persistent = 0.0
    return Evidence(
        "ok",
        score,
        sep,
        jump,
        best,
        float(low),
        float(high),
        share,
        edges,
        persistent,
        regularity,
    )
