import csv
import json
import unittest
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from rtnscreen.benchmark import save_rows
from rtnscreen.dataset import ROOT, records
from rtnscreen.external import aggregate
from rtnscreen.review import assess
from rtnscreen.robustness import complete, summarize
from rtnscreen.screen import Evidence, measure
from rtnscreen.strict import cutoff, failure


def table(name):
    with (ROOT / "results" / name).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


class TestRelease(unittest.TestCase):
    def test_integrity(self):
        rows = list(records())
        self.assertEqual(len(rows), 2895)
        unique = {r["sha256"] for r, x in rows if x is not None}
        self.assertEqual(len(unique), 2887)
        index = {r["key"]: r for r, x in rows}
        self.assertEqual(len(index), len(rows))
        for r, x in rows:
            if r["status"] == "duplicate":
                source = index[r["duplicate_of"]]
                self.assertEqual(r["sha256"], source["sha256"])
                self.assertEqual(r["bins_sha256"], source["bins_sha256"])
            if x is not None:
                self.assertEqual(np.isnan(x).sum(), int(r["masked_bins"]))
        self.assertEqual(set(index), {r["key"] for r in table("screens.csv")})

    def test_all_decisions_are_accounted_for(self):
        rows = table("screens.csv")
        summary = json.loads((ROOT / "results" / "real.json").read_text())
        self.assertEqual(Counter(z["decision"] for z in rows), summary["by_decision"])
        for row in rows:
            bins = list(map(int, row["witness_bins"].split()))
            if row["decision"] == "review":
                self.assertEqual(len(bins), 4)
                self.assertTrue(min(np.diff(bins)) >= 12)
                self.assertGreater(float(row["relative_gap"]), 0)
                self.assertFalse(row["extra_review_bin"])
            else:
                self.assertEqual(bins, [])
            if row["extra_review_bin"]:
                self.assertEqual(row["decision"], "below")

    def test_repeated_capture_key(self):
        rows = table("screens.csv")
        groups, _ = complete(rows)
        late = summarize(groups, "all")
        self.assertEqual(
            (late["a0_review"], late["late_majority"], late["late_majority_gap"]),
            (78, 56, 52),
        )
        self.assertLess(late["expected_majority_gap"], late["late_majority_gap"])
        self.assertEqual(len(groups), 562)
        self.assertEqual(groups, complete([r for r in rows if r["capture"] != "A1"])[0])

    def test_strict_threshold(self):
        self.assertLess(failure(), 0.05)
        self.assertEqual(Evidence("ok", score=cutoff()).decision(cutoff()), "below")
        self.assertEqual(
            Evidence("ok", score=np.nextafter(cutoff(), 10)).decision(cutoff()),
            "review",
        )
        strict = table("strict_panels.csv")
        self.assertEqual(
            sum(int(r["n"]) for r in strict if r["group"] == "null"), 100000
        )
        self.assertTrue(all(int(r["strict"]) <= int(r["primary"]) for r in strict))
        tests = table("operating_points.csv")
        self.assertLessEqual(int(tests[1]["review"]), int(tests[0]["review"]))

    def test_aggregate(self):
        raw = np.arange(50000) * 0.5
        binned = aggregate(raw)
        self.assertEqual(len(binned), 2048)
        self.assertAlmostEqual(binned.mean(), raw.mean(), 10)
        np.testing.assert_allclose(
            aggregate(np.repeat(np.arange(2048), 3)), np.arange(2048)
        )

    def test_review_scoring(self):
        with TemporaryDirectory() as tmp:
            key = Path(tmp) / "key.csv"
            labels = Path(tmp) / "l.csv"
            save_rows(
                key,
                [
                    {"sample_id": str(i), "decision": v}
                    for i, v in enumerate(["review", "below", "review", "below"])
                ],
            )
            tags = [
                {"sample_id": str(i), "label": v}
                for i, v in enumerate(["yes", "no", "unsure", ""])
            ]
            save_rows(labels, tags)
            result = assess(key, labels)
            self.assertEqual(result["sensitivity"]["n"], 1)
            self.assertEqual(result["specificity"]["correct"], 1)
            self.assertEqual((result["unsure"], result["unfinished"]), (1, 1))
            save_rows(labels, tags[:-1])
            with self.assertRaises(ValueError):
                assess(key, labels)

    def test_actual_example(self):
        item = next(
            x for row, x in records(captures=("A0",)) if row["key"] == "pre_600_2_A0"
        )
        ev = measure(item, locations=True)
        self.assertEqual(ev.decision(), "review")
        self.assertEqual(ev.edges, (424, 1425, 1839, 1859))
