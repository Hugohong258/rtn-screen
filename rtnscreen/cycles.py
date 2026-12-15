"""Map cycle-timed CSV data to equal-duration bins with explicit gaps."""

import io
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import median_filter


@dataclass
class Trace:
    hz: np.ndarray
    bin_seconds: float
    cycles: int
    suspect_periods: int
    max_clock_error: float


BINS = 2048


def rebin(t, f, bins=BINS):
    """Use each valid cycle only on its own [t_i, t_{i+1}) support.

    A fractional count at a boundary is well-defined inside a valid cycle.
    Bins touched by an invalid or outlying cycle are removed in their entirety.
    Adjacent finite *runs* stay separate downstream.
    """
    t = np.asarray(t, dtype=np.float64)
    f = np.asarray(f, dtype=np.float64)
    if t.ndim != 1 or t.shape != f.shape or len(t) < 2:
        raise ValueError("invalid_shape")
    if not np.all(np.isfinite(t)) or not np.all(np.diff(t) > 0):
        raise ValueError("invalid_clock")
    if not isinstance(bins, int) or bins < 1:
        raise ValueError("invalid_bins")
    t = t - t[0]
    period = np.diff(t)
    local = median_filter(period, size=11, mode="reflect")
    ratio = period / local
    residual = np.abs(period * f[:-1] - 1)
    invalid = ~np.isfinite(f[:-1]) | (f[:-1] <= 0) | (residual > 1e-6)
    # Conservative flags for long/short isolated cycles, not inferred causes.
    suspect = invalid | (ratio >= 1.70) | (ratio <= 0.55)
    if np.mean(invalid) > 0.05:
        raise ValueError("inconsistent_clock")
    edges = np.linspace(0, t[-1], bins + 1)
    # For a flagged interval i, every bin j with edges[j]<t[i+1] and
    # edges[j+1]>t[i] must be masked. Difference array also handles overlaps.
    left = np.searchsorted(edges, t[:-1][suspect], side="right") - 1
    right = np.searchsorted(edges, t[1:][suspect], side="left")
    cover = np.zeros(bins + 1, dtype=np.int64)
    np.add.at(cover, left, 1)
    np.add.at(cover, right, -1)
    ok = np.cumsum(cover)[:-1] == 0
    dt = t[-1] / bins
    j = np.searchsorted(t, edges, side="right") - 1
    j = np.minimum(j, len(period) - 1)
    count = j + (edges - t[j]) / period[j]
    hz = np.full(bins, np.nan)
    hz[ok] = np.diff(count)[ok] / dt
    valid_error = float(residual[~invalid].max())
    return Trace(hz, float(dt), len(period), int(suspect.sum()), valid_error)


def parse_csv(raw, bins=BINS):
    if not raw.strip():
        raise ValueError("empty")
    if b"#" in raw:
        raise ValueError("instrument_nonfinite")
    try:
        x = np.loadtxt(io.BytesIO(raw), delimiter=";", ndmin=2, comments=None)
    except ValueError as exc:
        raise ValueError("malformed_csv") from exc
    if x.shape[1] != 2:
        raise ValueError("invalid_columns")
    return rebin(x[:, 0], x[:, 1], bins)
