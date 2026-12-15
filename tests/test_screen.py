import itertools
import unittest

import numpy as np

from rtnscreen.cycles import parse_csv, rebin
from rtnscreen.inject import phase_scramble
from rtnscreen.screen import measure, recurrence, runs, witness
from rtnscreen.simulate import states
from rtnscreen.sparse import sparse_location


class TestTiming(unittest.TestCase):
    def test_count_conservation(self):
        t = np.arange(301) * 0.01
        r = rebin(t, np.full_like(t, 100.0), bins=19)
        np.testing.assert_allclose(r.hz, 100.0)
        self.assertEqual(r.cycles, 300)
        self.assertEqual(r.suspect_periods, 0)

    def test_explicit_gaps_and_inconsistent_clock(self):
        # A doubled period reported at its reciprocal still satisfies dt*f=1.
        t = np.arange(101, dtype=float)
        t[36:] += 1.0
        f = np.r_[1 / np.diff(t), 1.0]
        tr = rebin(t, f, 101)
        self.assertEqual(tr.suspect_periods, 1)
        self.assertEqual(np.flatnonzero(np.isnan(tr.hz)).tolist(), [35, 36])
        np.testing.assert_allclose(tr.hz[np.isfinite(tr.hz)], 1.0)
        with self.assertRaisesRegex(ValueError, "inconsistent_clock"):
            rebin(t, 3 * f, 100)

    def test_bad_timestamp_and_empty(self):
        with self.assertRaisesRegex(ValueError, "invalid_clock"):
            rebin([0, 1, 1], [1, 1, 1], 2)
        with self.assertRaisesRegex(ValueError, "empty"):
            parse_csv(b"")
        with self.assertRaisesRegex(ValueError, "instrument_nonfinite"):
            parse_csv(b"1;1.#QNAN0")

    def test_fractional_support(self):
        t = np.arange(257, dtype=float)
        f = np.ones(257)
        f[63] = np.nan
        f[64] = 0.0
        y = rebin(t, f, 32).hz
        self.assertEqual(np.flatnonzero(np.isnan(y)).tolist(), [7, 8])


class TestScreen(unittest.TestCase):
    def test_dp_against_enumeration(self):
        rng = np.random.default_rng(1541)
        for _ in range(16):
            q = rng.integers(0, 10, (2, 14)) / 10
            for count in (2, 3, 4):
                chains = [
                    c
                    for c in itertools.combinations(range(14), count)
                    if min(b - a for a, b in itertools.pairwise(c)) >= 3
                ]
                best = max(
                    min(q[(r + j) % 2, i] for j, i in enumerate(c))
                    for c in chains
                    for r in (0, 1)
                )
                self.assertEqual(recurrence(q, 3, count), best)
                if best > 0:
                    ii = np.array(witness(q, best, 3, count)) - 11
                    self.assertTrue(np.all(np.diff(ii) >= 3))
                    self.assertTrue(
                        any(
                            all(q[(j + r) % 2, i] >= best for j, i in enumerate(ii))
                            for r in (0, 1)
                        )
                    )

    def test_recurrence_and_affine_transforms(self):
        rng = np.random.default_rng(3812)
        x = states(rng)[0] * 7 + rng.normal(size=2048)
        e = measure(x, locations=True)
        self.assertEqual(e.decision(), "review")
        self.assertEqual(len(e.edges), 4)
        self.assertAlmostEqual(e.amplitude, 7.0, delta=0.5)
        for scale in (7.0, -3.0):
            other = measure(x * scale + 31)
            self.assertEqual(e.decision(), other.decision())
            self.assertAlmostEqual(e.score, other.score, places=8)

    def test_gap_separates_short_chains(self):
        x = np.repeat([0.0, 1.0, 0.0, 1.0, 0.0], [203, 205, 402, 582, 656])
        self.assertEqual(measure(x).decision(), "review")
        x[600:610] = np.nan
        self.assertEqual(measure(x).decision(), "below")
        self.assertEqual(runs(np.isfinite(x)), [(0, 600), (610, 2048)])
        x[:300] = np.nan
        self.assertEqual(measure(x).decision(), "abstain")
        x = np.ones(2048)
        x[::128] = np.nan
        self.assertEqual(measure(x).status, "fragmented")

    def test_controls_and_secondary_queue(self):
        x = np.ones(2048)
        self.assertEqual(measure(x).decision(), "below")
        x[::55] = 200.0
        self.assertEqual(measure(x).decision(), "below")
        x = np.r_[np.zeros(768), np.ones(1280)]
        self.assertEqual(measure(x).decision(), "below")
        self.assertIsNotNone(sparse_location(x, measure(x)))
        y = (np.arange(2048) % 128 < 64).astype(float)
        self.assertEqual(measure(y).decision(), "regular")
        with self.assertRaisesRegex(ValueError, "2048"):
            measure(x[:-1])

    def test_surrogate_preserves_spectrum(self):
        g = np.random.default_rng(19)
        x = g.normal(size=2048)
        y = phase_scramble(x, g)
        np.testing.assert_allclose(abs(np.fft.rfft(x)), abs(np.fft.rfft(y)), atol=1e-8)


if __name__ == "__main__":
    unittest.main()
