"""Load the derived matrix or rebuild selected records from public ZIP ranges."""

import argparse
import csv
import hashlib
from itertools import groupby
from pathlib import Path

import numpy as np

from .archive import batch_members
from .cycles import BINS, parse_csv

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
CAPTURES = ("A0", "A1", "A2", "A3", "A4")


def manifest(folder=DATA):
    with (folder / "sources.csv").open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def digest(y):
    return hashlib.sha256(np.asarray(y, dtype="<f4").tobytes()).hexdigest()


def records(folder=DATA, captures=CAPTURES):
    """Iterate over all records. Invalid and duplicate rows have no vector."""
    rows = manifest(folder)
    for capture in captures:
        rr = [r for r in rows if r["key"].endswith("_" + capture)]
        with np.load(folder / (capture + ".npz"), allow_pickle=False) as data:
            if set(data.files) != {r["key"] for r in rr if r["status"] == "ok"}:
                raise ValueError(f"Unexpected trace keys for {capture}")
            for row in rr:
                if row["status"] != "ok":
                    yield row, None
                    continue
                x = data[row["key"]]
                if x.shape != (BINS,) or digest(x) != row["bins_sha256"]:
                    raise ValueError(f"Invalid binned frequencies for {row['key']}")
                yield row, x.astype(float)


def verify(original, raw, packaged):
    """Rebuild every selected record, including rejected instrument exports."""
    try:
        tr = parse_csv(raw)
    except ValueError as exc:
        if str(exc) != original["status"]:
            raise
        return
    if original["status"] == "duplicate":
        if digest(tr.hz) != original["bins_sha256"]:
            raise ValueError("inconsistent duplicate")
        return
    if original["status"] != "ok":
        raise ValueError("unexpected success")
    if (
        tr.cycles != int(original["cycles"])
        or tr.suspect_periods != int(original["suspect_periods"])
        or abs(tr.bin_seconds / float(original["bin_seconds"]) - 1) > 1e-12
    ):
        raise ValueError("different timing or quality flags")
    np.testing.assert_allclose(tr.hz, packaged, rtol=2e-7, atol=0, equal_nan=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group()
    g.add_argument(
        "--fetch", metavar="KEY", nargs="+", help="download only named entries"
    )
    g.add_argument(
        "--fetch-all", action="store_true", help="redownload about 10 GB and verify"
    )
    args = p.parse_args()
    wanted = set(args.fetch or [])
    rows = list(records())
    print(
        f"Verified {sum(x is not None for _, x in rows)} unique, parseable waveforms offline."
    )
    if not wanted and not args.fetch_all:
        return
    if wanted - {r["key"] for r, x in rows}:
        p.error("Unknown key")
    import requests

    sel = [r for r, x in rows if args.fetch_all or r["key"] in wanted]
    bins = {r["key"]: x for r, x in rows}
    sel.sort(key=lambda r: (r["key"][:-3], r["key"][-2:]))
    with requests.Session() as session:
        n = 0
        for _, items in groupby(sel, lambda r: r["key"][:-3]):
            group = list(items)
            for first in range(0, len(group), 3):
                for row, raw in batch_members(group[first : first + 3], session):
                    verify(row, raw, bins[row["key"]])
                    n += 1
                    if n % 100 == 0:
                        print(n, flush=True)
    print(f"Verified {n} original CSV members from TU Graz.")


if __name__ == "__main__":
    main()
