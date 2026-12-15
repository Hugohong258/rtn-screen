"""A1 controls: blind additive switching injection and Fourier-phase surrogates."""

import argparse
import hashlib
from pathlib import Path

import numpy as np

from .benchmark import save_rows
from .dataset import DATA, records
from .screen import measure
from .simulate import states


def phase_scramble(x, rng):
    """Preserve the periodogram, including DC and Nyquist."""
    z = np.fft.rfft(x)
    z[1:-1] *= np.exp(2j * np.pi * rng.random(len(z) - 2))
    return np.fft.irfft(z, n=len(x))


def aligned(ev, times, gap):
    if ev.decision() != "review" or abs(ev.amplitude / gap - 1) > 0.20:
        return False
    return np.sum(np.min(abs(np.subtract.outer(ev.edges, times)), axis=1) <= 3) >= 3


def test_on_background(key, x):
    seed = int.from_bytes(hashlib.sha256(key.encode()).digest()[:8], "little")
    rng = np.random.default_rng([617402, seed])
    base = measure(x, locations=True)
    trace, ts = states(rng)
    placebo = (ts + len(x) / 2) % len(x)
    scrambled = measure(phase_scramble(x, rng))
    result = []
    for ppm in [2500, 5000, 10000, 20000]:
        gap = ppm * 1e-6 * np.median(x)
        trial = x + gap * (trace - 0.5)
        ev = measure(trial, locations=True)
        result.append(
            {
                "key": key,
                "ppm": ppm,
                "original": base.decision(),
                "surrogate": scrambled.decision(),
                "injected": ev.decision(),
                "recovered": int(aligned(ev, ts, gap)),
                "shifted_match": int(aligned(ev, placebo, gap)),
            }
        )
    return result


def run(dest, folder=DATA):
    dest.mkdir(exist_ok=True, parents=True)
    data = []
    for row, x in records(folder, ("A1",)):
        if x is not None and np.all(np.isfinite(x)):
            data.extend(test_on_background(row["key"], x))
    save_rows(dest / "injections.csv", data)
    summary = []
    for kind in ("all", "below"):
        for ppm in (2500, 5000, 10000, 20000):
            r = [
                z
                for z in data
                if (kind == "all" or z["original"] == "below") and z["ppm"] == ppm
            ]
            summary.append(
                {
                    "background": kind,
                    "ppm": ppm,
                    "n": len(r),
                    "original_review": sum(x["original"] == "review" for x in r),
                    "surrogate_review": sum(x["surrogate"] == "review" for x in r),
                    "injected_review": sum(x["injected"] == "review" for x in r),
                    "gap_and_time_match": sum(x["recovered"] for x in r),
                    "shifted_match": sum(x["shifted_match"] for x in r),
                }
            )
    save_rows(dest / "injection_summary.csv", summary)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("run"))
    run(cli.parse_args().out)
