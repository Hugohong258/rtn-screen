"""Create an offline blinded review page, or score an independently filled CSV.

Only give reviewers review.html. The key stays with the coordinator.
Neither a decision nor a reference label is stored in the HTML data.
"""

import argparse
import csv
import hashlib
import json
import random
from pathlib import Path

import numpy as np

from .benchmark import limits, save_rows
from .dataset import CAPTURES, DATA, records
from .screen import measure


def make(dest, count=60, seed=740202, capture="A2", folder=DATA):
    cases = []
    for row, x in records(folder, (capture,)):
        if x is None:
            continue
        ev = measure(x)
        if ev.status == "ok":
            cases.append((row, x, ev))
    if not 1 <= count <= len(cases):
        raise ValueError(f"Choose between 1 and {len(cases)} traces")
    random.Random(seed).shuffle(cases)
    data = []
    key = []
    for j, (r, x, ev) in enumerate(cases[:count], 1):
        y = (x / np.nanmedian(x) - 1) * 100
        uid = hashlib.sha256(f"{seed}:{r['key']}:{j}".encode("ascii")).hexdigest()[:10]
        data.append(
            {
                "uid": uid,
                "dt": 1.0e3 * float(r["bin_seconds"]),
                "y": [round(float(z), 6) if np.isfinite(z) else None for z in y],
            }
        )
        key.append({"sample_id": uid, "key": r["key"], "decision": ev.decision()})
    html = Path(__file__).with_name("review.html").read_text(encoding="utf-8")
    dest.mkdir(parents=True, exist_ok=True)
    if (dest / "key.csv").exists() or (dest / "review.html").exists():
        raise FileExistsError(
            "Choose a new review directory to preserve the existing key"
        )
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    (dest / "review.html").write_text(
        html.replace("__TRACES__", payload), encoding="utf-8"
    )
    save_rows(dest / "key.csv", key)


def load(path, field):
    with path.open(encoding="utf-8-sig", newline="") as f:
        table = list(csv.DictReader(f))
    ids = {r["sample_id"]: r[field] for r in table}
    if not table or len(ids) != len(table):
        raise ValueError("Empty CSV or duplicate sample_id")
    return ids


def assess(key, labels):
    ref = load(labels, "label")
    pred = load(key, "decision")
    if set(ref) != set(pred):
        raise ValueError("Review export and key do not match")
    if set(ref.values()) - {"yes", "no", "unsure", ""}:
        raise ValueError("Unknown label")
    result = {
        "sampled": len(ref),
        "unsure": sum(x == "unsure" for x in ref.values()),
        "unfinished": sum(x == "" for x in ref.values()),
    }
    for name, label in [("sensitivity", "yes"), ("specificity", "no")]:
        sub = [i for i in ref if ref[i] == label]
        correct = sum((pred[i] == "review") == (label == "yes") for i in sub)
        result[name] = {
            "correct": correct,
            "n": len(sub),
            "fraction": correct / len(sub) if sub else None,
            "interval95": limits(correct, len(sub)) if sub else None,
        }
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    a = sub.add_parser("make")
    a.add_argument("--count", type=int, default=60)
    a.add_argument("--seed", type=int, default=740202)
    a.add_argument("--capture", choices=CAPTURES, default="A2")
    a.add_argument("--out", type=Path, required=True)
    b = sub.add_parser("score")
    b.add_argument("--key", type=Path, required=True)
    b.add_argument("--labels", type=Path, required=True)
    opts = p.parse_args()
    if opts.action == "make":
        make(opts.out, opts.count, opts.seed, opts.capture)
    else:
        print(json.dumps(assess(opts.key, opts.labels), indent=2))
