"""A0 versus A2--A4 replication endpoint and sensitivity analyses.

Use only folders with A0 and all three late records eligible. A1 is not
used. Re-pair an entire triple, never three independently sampled traces.
The leave-one-folder-ID-out and metadata subsets are descriptive checks.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

from .benchmark import save_rows
from .dataset import ROOT

# Transcribed from Metadata.pdf ("Indexes in CHIP4 include").
# The deposited directory names are the primary identifiers in this project.
LISTED = {
    2,
    11,
    17,
    20,
    29,
    30,
    39,
    47,
    54,
    55,
    57,
    63,
    64,
    65,
    66,
    74,
    75,
    79,
    93,
    94,
    108,
    115,
    117,
}
CAPS = ("A0", "A2", "A3", "A4")


def complete(table):
    groups = defaultdict(dict)
    seen = defaultdict(set)
    for row in table:
        osc = int(row["oscillator"])
        seen[osc].add(row["group"])
        if row["status"] != "ok" or row["capture"] not in CAPS:
            continue
        key = (row["group"], osc)
        cap = row["capture"]
        if cap in groups[key]:
            raise ValueError("Duplicate capture")
        groups[key][cap] = (
            float(row["relative_gap"]) if row["decision"] == "review" else None
        )
    by_id = []
    for osc in sorted(set(seen) | LISTED):
        z = [v for (g, i), v in groups.items() if i == osc and len(v) == 4]
        yes = [v for v in z if v["A0"] is not None]
        by_id.append(
            {
                "oscillator": osc,
                "listed": int(osc in LISTED),
                "groups": len(seen[osc]),
                "eligible": len(z),
                "anchors": len(yes),
                "late_majority": sum(majority(v) for v in yes),
            }
        )
    return {k: v for k, v in groups.items() if len(v) == 4}, by_id


def majority(item, ref=None, tolerance=0.2):
    return int(
        sum(
            item[c] is not None and (ref is None or abs(item[c] / ref - 1) <= tolerance)
            for c in CAPS[1:]
        )
        >= 2
    )


def summarize(entries, name, tolerance=0.20):
    alternatives = defaultdict(list)
    for (g, i), z in entries.items():
        alternatives[g].append((i, z))
    a = b = ay = by = gap = matched = 0
    ref_hits = ref_matches = 0.0
    for (g, i), v in entries.items():
        x = v["A0"]
        if x is None:
            b += 1
            by += majority(v)
            continue
        a += 1
        ay += majority(v)
        gap += majority(v, x, tolerance)
        alts = [z for j, z in alternatives[g] if j != i]
        if alts:
            matched += 1
            ref_hits += sum(majority(z) for z in alts) / len(alts)
            ref_matches += sum(majority(z, x, tolerance) for z in alts) / len(alts)
    return {
        "subset": name,
        "tolerance": tolerance,
        "a0_review": a,
        "late_majority": ay,
        "late_majority_gap": gap,
        "a0_other": b,
        "other_late_majority": by,
        "repairable": matched,
        "expected_majority": round(ref_hits, 4),
        "expected_majority_gap": round(ref_matches, 4),
    }


def run(src, dest):
    with (src / "screens.csv").open(encoding="utf8") as f:
        data, ids = complete(list(csv.DictReader(f)))
    rows = [summarize(data, "all", t) for t in (0.1, 0.2, 0.3)]

    def subset(keep):
        return {k: v for k, v in data.items() if k[1] in keep}

    rows.append(summarize(subset(LISTED), "metadata_list"))
    repeated = {r["oscillator"] for r in ids if r["groups"] >= 2}
    rows.append(summarize(subset(repeated), "multiple_conditions"))
    available = {i for g, i in data}
    drops = [summarize(subset(available - {i}), f"omit_{i}") for i in sorted(available)]
    if any(r["repairable"] != r["a0_review"] for r in rows + drops):
        raise ArithmeticError("Missing other-oscillator control")
    dest.mkdir(exist_ok=True, parents=True)
    save_rows(dest / "oscillators.csv", ids)
    save_rows(dest / "replication.csv", rows + drops)
    print(
        "Eligible late triples",
        len(data),
        "of",
        len(available),
        "distinct directory IDs",
    )
    print(rows[1])
    for k in ["late_majority", "late_majority_gap"]:
        frac = [a[k] / a["a0_review"] for a in drops]
        print("omit one ID", k, min(frac), max(frac))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, default=ROOT / "results")
    cli.add_argument("--out", type=Path, default=Path("run"))
    args = cli.parse_args()
    run(args.source, args.out)
