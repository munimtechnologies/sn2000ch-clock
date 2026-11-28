# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Unit tests for the frozen sn2000ch-clock grader, on synthetic light curves (stdlib only)."""
import math
import random
import unittest

import sn_grade as G

G.N_BOOT = 300  # faster in tests; the real job uses the frozen 2000


def synth(amp_ctrl=150.0, amp_test=150.0, shift_test=0.0, lead=-40.0, width=25.0, noise=8.0,
          t_end=60950.0, step=4.0, seed=1):
    rng = random.Random(seed)
    keys = [("100_1_1_zr", 0.0), ("200_5_3_zr", -15.0), ("100_1_1_zg", 5.0)]
    centres = []
    for n in range(30, 50):
        c = G.ephem(n) + lead
        if c >= G.SPLIT_MJD - 30:
            centres.append((c + shift_test, amp_test))
        else:
            centres.append((c, amp_ctrl))
    ep = []
    t = 58200.0
    while t < t_end:
        if abs(((t - 58355.0 + 182.6) % 365.25) - 182.6) > 50:      # seasonal gap around late August
            for k, off in keys:
                f = off + sum(a * math.exp(-0.5 * ((t - c) / width) ** 2) for c, a in centres)
                f += rng.gauss(0.0, noise)
                ep.append({"mjd": t + 0.3, "filter": k[-2:], "key": k, "flux": f, "err": noise})
        t += step
    return ep


class Ephemeris(unittest.TestCase):
    def test_numbers(self):
        self.assertAlmostEqual(G.ephem(41), 59973.64, places=2)       # 2023-02-06, the paper's Jan/Feb 2023
        self.assertAlmostEqual(G.SPLIT_MJD, 59873.29, places=2)
        self.assertAlmostEqual(G.phase(G.ephem(43)), 0.0, places=9)
        self.assertEqual(G.cycle_number(9731.7 + 49999.5), 40)        # paper's outburst 23
        self.assertEqual(G.cycle_number(4746.6 + 49999.5), 15)        # paper's outburst 5
        self.assertEqual(G.cycle_of(G.ephem(41) - 0.2 * G.P0), 41)
        self.assertEqual(G.cycle_of(G.ephem(41) + 0.7 * G.P0), 41)


class Grading(unittest.TestCase):
    def test_kept(self):
        r = G.grade(synth())
        g = r["filters"]["zr"]
        self.assertEqual(r["outcome"], "CLOCK_KEPT", g.get("why"))
        self.assertTrue(abs(g["delta_c"] - (-40)) <= 10, g["delta_c"])
        self.assertGreaterEqual(g["test_on"]["n_covered"], 3)

    def test_shifted(self):
        r = G.grade(synth(shift_test=90.0))
        self.assertEqual(r["outcome"], "CLOCK_SHIFTED")
        g = r["filters"]["zr"]
        self.assertTrue(abs((g["delta_t"] - g["delta_c"]) - 90) <= 14, (g["delta_t"], g["delta_c"]))

    def test_stopped(self):
        self.assertEqual(G.grade(synth(amp_test=0.0))["outcome"], "OUTBURSTS_STOPPED")

    def test_control_fail(self):
        self.assertEqual(G.grade(synth(amp_ctrl=0.0))["outcome"], "CONTROL_FAIL")

    def test_coverage(self):
        r = G.grade(synth(t_end=G.SPLIT_MJD + 160))
        self.assertEqual(r["outcome"], "INCONCLUSIVE_COVERAGE")

    def test_forecast_and_peaks(self):
        g = G.grade(synth())["filters"]["zr"]
        self.assertTrue(g["forecast"][0]["n"] >= 48)
        for d in g["control_peak_vs_paper"]:
            self.assertIn("diff", d)
        self.assertTrue(all(n >= 41 for n, _ in g["test_peaks"]))


class PeriodFit(unittest.TestCase):
    def test_quadratic(self):
        ns = list(range(10, 30))
        ts = [5.0 + 200.0 * n + 0.5 * 0.4 * n * n for n in ns]
        q = G.polyfit(ns, ts, 2)
        self.assertAlmostEqual(2 * q["coef"][2], 0.4, places=6)

    def test_paper_only(self):
        p = G.period_fit([])
        self.assertTrue(195 < p["linear"]["P"] < 206, p["linear"])
        self.assertIn("quadratic", p)


if __name__ == "__main__":
    unittest.main()
