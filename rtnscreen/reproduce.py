"""Recompute and compare all results that do not require external files.

The optional external panel is included only when --external-cache points
to a previously populated cache. This entry point never downloads files.
"""

import csv
import json
import subprocess
import sys
from argparse import ArgumentParser
from math import isclose
from pathlib import Path

from .dataset import ROOT


def same(a, b):
    if a == b:
        return True
    if isinstance(a, dict) and isinstance(b, dict):
        return set(a) == set(b) and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    try:
        return isclose(float(a), float(b), abs_tol=1.0e-11, rel_tol=1.0e-11)
    except (ValueError, TypeError):
        return False


def read(p):
    with p.open(encoding="utf8", newline="") as f:
        return json.load(f) if p.suffix == ".json" else list(csv.reader(f))


def run(out, jobs, quick, external_cache=None):
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("Choose an empty output directory")
    out.mkdir(exist_ok=True, parents=True)
    out = out.resolve()

    def invoke(module, *args):
        print("Running", module, flush=True)
        subprocess.run(
            [sys.executable, "-m", "rtnscreen." + module, *map(str, args)],
            check=True,
            cwd=ROOT,
        )

    invoke("dataset")
    invoke("analyze", "--out", out)
    invoke("robustness", "--out", out, "--source", out)
    invoke("operating_points", "--out", out)
    invoke("inject", "--out", out)
    if not quick:
        for task in ["benchmark", "strict"]:
            invoke(task, "--jobs", jobs, "--out", out)
        for task in ["sparse", "cycle_stress", "rhythm"]:
            invoke(task, "--out", out)
    if external_cache:
        invoke("external", "--cache", external_cache.resolve(), "--out", out)
    expected = {
        p.name: p for p in (ROOT / "results").iterdir() if p.suffix in (".csv", ".json")
    }
    expected["thresholds.json"] = ROOT / "rtnscreen" / "thresholds.json"
    expected["strict.json"] = ROOT / "rtnscreen" / "strict.json"
    if not external_cache:
        expected.pop("external.csv")
    if quick:
        for name in [
            "thresholds.json",
            "strict.json",
            "panels.csv",
            "benchmark.csv",
            "estimation.csv",
            "cycle_stress.csv",
            "rhythm.csv",
            "strict_panels.csv",
            "sparse_queue.csv",
        ]:
            expected.pop(name, None)
    actual = {p.name for p in out.iterdir() if p.suffix in (".csv", ".json")}
    if actual != set(expected):
        raise ValueError(f"File list mismatch {actual ^ set(expected)}")
    for file, baseline in expected.items():
        if not same(read(out / file), read(baseline)):
            raise ArithmeticError(f"Different results in {file}")
    print(f"Checked {len(expected)} output tables and parameter files.", flush=True)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--jobs", type=int, default=2)
    cli.add_argument("--quick", action="store_true", help="omit the simulation suites")
    cli.add_argument("--external-cache", type=Path)
    args = cli.parse_args()
    run(args.out, args.jobs, args.quick, args.external_cache)
