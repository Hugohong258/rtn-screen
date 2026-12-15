"""Evaluate all usable captures, preserving rejected and duplicate entries."""

import argparse
import json
from collections import Counter
from pathlib import Path
from statistics import median

from .benchmark import save_rows
from .dataset import CAPTURES, DATA, records
from .screen import measure
from .sparse import sparse_location


def screen_all(folder, captures):
    out = []
    for row, x in records(folder, captures):
        key = row["key"]
        dose, mv, osc, cap = key.split("_")
        r = {
            "key": key,
            "condition": key[:-3],
            "group": dose + "_" + mv,
            "oscillator": osc,
            "capture": cap,
            "status": row["status"],
            "decision": "abstain",
            "score": "",
            "quality": "",
            "separation": "",
            "line_fraction": "",
            "relative_gap": "",
            "low_hz": "",
            "high_hz": "",
            "low_share": "",
            "bin_seconds": row["bin_seconds"],
            "masked_bins": row["masked_bins"],
            "witness_bins": "",
            "extra_review_bin": "",
        }
        if x is not None:
            ev = measure(x, locations=True)
            if ev.status != "ok":
                r["status"] = ev.status
            else:
                tag = ev.decision()
                t = sparse_location(x, ev)
                r.update(
                    decision=tag,
                    score=round(ev.score, 7),
                    quality=round(ev.quality, 7),
                    separation=round(ev.split_snr, 6),
                    line_fraction=round(ev.line_fraction, 7),
                    extra_review_bin=t if t is not None else "",
                )
                if tag == "review" or t is not None:
                    r.update(
                        relative_gap=round(2 * ev.amplitude / (ev.low + ev.high), 10),
                        low_hz=round(ev.low, 3),
                        high_hz=round(ev.high, 3),
                        low_share=round(ev.low_share, 6),
                    )
                if tag == "review":
                    r["witness_bins"] = " ".join(map(str, ev.edges))
        out.append(r)
    return out


def flag(r):
    return r["decision"] == "review"


def match(a, b):
    return (
        flag(a) and flag(b) and abs(b["relative_gap"] / a["relative_gap"] - 1) <= 0.20
    )


def grouped(records, field):
    return {
        v: [r for r in records if r[field] == v]
        for v in sorted({r[field] for r in records})
    }


def repeatability(rows, captures):
    """One row per A0-anchored folder. Late replication uses only A2 through A4."""
    usable = [a for a in rows if a["status"] == "ok"]
    grouped_by_key = grouped(usable, "condition")
    pairs = []
    for key, items in grouped_by_key.items():
        ix = {r["capture"]: r for r in items}
        if "A0" not in ix:
            continue
        a = ix["A0"]
        targets = [v for k, v in ix.items() if k != "A0"]
        late = [b for b in targets if b["capture"] not in ("A0", "A1")]
        b = ix.get("A1")
        pairs.append(
            {
                "condition": key,
                "group": a["group"],
                "anchor": int(flag(a)),
                "anchor_gap": a["relative_gap"] if flag(a) else "",
                "a1": int(flag(b)) if b is not None else "",
                "a1_gap": b["relative_gap"] if b is not None and flag(b) else "",
                "a1_agrees_gap": int(match(a, b)) if b is not None and flag(a) else "",
                "late_n": len(late),
                "late_hits": sum(flag(v) for v in late),
                "late_matches": sum(match(a, v) for v in late) if flag(a) else "",
                "repeats": len(targets),
                "repeat_hits": sum(flag(v) for v in targets),
            }
        )
    both = [p for p in pairs if p["a1"] != ""]
    pos = [p for p in both if p["anchor"]]
    neg = [p for p in both if not p["anchor"]]
    joint = [p for p in pos if p["a1"]]
    groups = grouped(both, "group")
    # Expected counts under re-pairing within the same dose/voltage and
    # excluding the true partner. Descriptive benchmark, not a p-value.
    null_n = 0
    null_hit = null_gap = 0.0
    for p in pos:
        pool = [q for q in groups[p["group"]] if q["condition"] != p["condition"]]
        if pool:
            null_n += 1
            null_hit += sum(q["a1"] for q in pool) / len(pool)
            null_gap += sum(
                q["a1"] and abs(q["a1_gap"] / p["anchor_gap"] - 1) <= 0.20 for q in pool
            ) / len(pool)
    diffs = [abs(p["a1_gap"] / p["anchor_gap"] - 1) for p in joint]
    report = {
        "total": len(rows),
        "by_status": dict(Counter(r["status"] for r in rows)),
        "by_decision": dict(Counter(r["decision"] for r in rows)),
        "separate_queue": sum(r["extra_review_bin"] != "" for r in rows),
        "distinct_conditions": len({r["condition"] for r in rows}),
        "usable_conditions": len(grouped_by_key),
        "paired": len(both),
        "a0_yes": len(pos),
        "a0_no": len(neg),
        "a1_yes_given_a0_no": sum(p["a1"] for p in neg),
        "both_yes": len(joint),
        "gap_within_20": sum(v <= 0.20 for v in diffs),
        "median_relative_gap_change": round(median(diffs), 7) if diffs else None,
        "re_pairable": null_n,
        "other_oscillators_expected_hits": round(null_hit, 3),
        "other_oscillators_expected_matches": round(null_gap, 3),
    }
    if len(captures) == 5:
        subset = [p for p in pairs if p["late_n"] == 3]
        for i in (0, 1):
            rr = [p for p in subset if p["anchor"] == i]
            report["all_three_late_given_a0_" + str(i)] = {
                "n": len(rr),
                "any": sum(p["late_hits"] >= 1 for p in rr),
                "majority": sum(p["late_hits"] >= 2 for p in rr),
                "all": sum(p["late_hits"] == 3 for p in rr),
            }
            if i == 1:
                report["all_three_late_given_a0_1"].update(
                    any_gap_match=sum(p["late_matches"] >= 1 for p in rr),
                    majority_gap_match=sum(p["late_matches"] >= 2 for p in rr),
                )
    return pairs, report


def run(dest, folder=DATA, captures=CAPTURES):
    dest.mkdir(exist_ok=True, parents=True)
    rows = screen_all(folder, captures)
    pairs, report = repeatability(rows, captures)
    summary = []
    for name, group in grouped(rows, "capture").items():
        counts = Counter(r["decision"] for r in group)
        summary.append(
            {
                "capture": name,
                "total": len(group),
                "abstain": counts["abstain"],
                "review": counts["review"],
                "below": counts["below"],
                "regular": counts["regular"],
                "extra_review": sum(r["extra_review_bin"] != "" for r in group),
            }
        )
    save_rows(dest / "screens.csv", rows)
    save_rows(dest / "captures.csv", summary)
    save_rows(dest / "repeatability.csv", pairs)
    s = json.dumps(report, indent=2)
    print(s)
    (dest / "real.json").write_text(s + "\n", encoding="utf-8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("run"))
    run(cli.parse_args().out)
