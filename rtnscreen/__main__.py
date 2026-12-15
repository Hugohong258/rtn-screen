"""Run the primary screen on one oscilloscope CSV or equal-time trace."""

import argparse
import json
from pathlib import Path

import numpy as np

from .cycles import parse_csv
from .dataset import DATA, manifest
from .rhythm import warning
from .screen import measure, thresholds
from .sparse import sparse_location


def describe(x, dt, threshold=None):
    if threshold is None:
        threshold = thresholds()["score"]
    ev = measure(x, locations=True)
    where = sparse_location(x, ev)
    tag = ev.decision(threshold)
    doc = {
        "decision": tag,
        "status": ev.status,
        "finite": int(np.isfinite(x).sum()),
        "score": round(ev.score, 5),
        "threshold": round(threshold, 5),
        "rhythm_warning": warning(ev, threshold),
        "strongest_line_fraction": round(ev.line_fraction, 5),
        "separate_review_bin": where,
    }
    if tag == "review":
        doc.update(witness_bins=list(ev.edges), amplitude=ev.amplitude)
        if dt is not None:
            doc["witness_seconds_from_start"] = [dt * i for i in ev.edges]
    if dt is not None:
        doc["bin_seconds"] = dt
    return doc


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument(
        "--example", metavar="KEY", help="a packaged capture, e.g. pre_600_2_A0"
    )
    g.add_argument(
        "--cycles", type=Path, help="two numeric columns, seconds;Hz, no header"
    )
    g.add_argument(
        "--binned", type=Path, help="2048 values, one per line; nan for missing bins"
    )
    p.add_argument("--plot", type=Path, help="optionally save a diagnostic plot")
    p.add_argument(
        "--strict", action="store_true", help="use the optional low-alert cutoff"
    )
    opts = p.parse_args()
    from .strict import cutoff

    threshold = cutoff() if opts.strict else thresholds()["score"]
    dt = None
    if opts.example:
        key = opts.example
        row = next((r for r in manifest() if r["key"] == key), None)
        if not row:
            p.error("Unknown capture key")
        if row["status"] != "ok":
            print(json.dumps({"decision": "abstain", "status": row["status"]}))
            return
        with np.load(DATA / (key[-2:] + ".npz"), allow_pickle=False) as data:
            x = data[key].astype(float)
        dt = float(row["bin_seconds"])
    elif opts.cycles:
        try:
            tr = parse_csv(opts.cycles.read_bytes())
        except ValueError as e:
            print(json.dumps({"decision": "abstain", "status": str(e)}))
            return
        x, dt = tr.hz, tr.bin_seconds
    else:
        x = np.loadtxt(opts.binned, ndmin=1)
    doc = describe(x, dt, threshold)
    print(json.dumps(doc, indent=2))
    if opts.plot:
        from .figures import single

        single(x, dt, opts.plot, threshold)


if __name__ == "__main__":
    main()
