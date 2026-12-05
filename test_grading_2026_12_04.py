# Copyright 2026 MV2, Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""Hand checks of GRADING-2026-12-04.md against the saved job output (results/2026-12-02/results.json).

Re-derives the positive-control verdict in both bands, the window counts, the agreement of ZTF control peaks with
the published peaks, and the period-change significances. Standard library only.
Made with AI agents working in MV2's name.
"""
import json
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "results", "2026-12-02", "results.json")


class GradingTests(unittest.TestCase):
    R = None

    @classmethod
    def setUpClass(cls):
        with open(RESULTS, encoding="utf-8") as f:
            cls.R = json.load(f)

    def band(self, name):
        return self.R["filters"][name]

    def test_outcome_is_control_fail(self):
        self.assertEqual(self.R["outcome"], "CONTROL_FAIL")
        for name in ("zr", "zg"):
            self.assertEqual(self.band(name)["outcome"], "CONTROL_FAIL")
            self.assertFalse(self.band(name)["control_ok"])

    def test_control_r(self):
        b = self.band("zr")
        c = b["control"]
        self.assertEqual(b["delta_c"], -26)
        self.assertAlmostEqual(c["C"] / c["sigma"], c["S"], places=9)
        self.assertLess(abs(c["S"] - 2.24), 0.01)
        self.assertLess(c["S"], 5.0)
        self.assertGreater(c["sigma_boot"], 10.0 * c["sigma_an"])
        self.assertEqual((b["control_on"]["n_covered"], b["control_on"]["n_detected"]), (6, 6))
        self.assertEqual((b["control_off"]["n_covered"], b["control_off"]["n_detected"]), (7, 1))

    def test_control_g(self):
        b = self.band("zg")
        self.assertEqual(b["delta_c"], -50)
        self.assertLess(abs(b["control"]["S"] - 0.97), 0.01)
        self.assertEqual((b["control_on"]["n_covered"], b["control_on"]["n_detected"]), (5, 4))

    def test_only_the_significance_gate_failed(self):
        for name in ("zr", "zg"):
            on = self.band(name)["control_on"]
            self.assertGreaterEqual(on["n_covered"], 3)
            self.assertGreaterEqual(on["n_detected"] / on["n_covered"], 0.5)
            self.assertLess(self.band(name)["control"]["S"], 5.0)

    def test_test_windows(self):
        r, g = self.band("zr"), self.band("zg")
        self.assertEqual((r["test_on"]["n_covered"], r["test_on"]["n_detected"]), (5, 2))
        self.assertEqual((r["test_off"]["n_covered"], r["test_off"]["n_detected"]), (5, 2))
        self.assertEqual((g["test_on"]["n_covered"], g["test_on"]["n_detected"]), (3, 2))
        self.assertEqual((g["test_off"]["n_covered"], g["test_off"]["n_detected"]), (4, 0))
        self.assertEqual([p[0] for p in r["test_peaks"]], [41, 43])
        self.assertEqual([p[0] for p in g["test_peaks"]], [43, 45])
        self.assertEqual((r["delta_t"], g["delta_t"]), (-58, -58))

    def test_ztf_control_peaks_match_the_paper(self):
        rows = self.band("zr")["control_peak_vs_paper"]
        self.assertEqual([x["n"] for x in rows], [34, 36, 37, 38, 39, 40])
        self.assertTrue(all(abs(x["diff"]) < 6.0 for x in rows))
        self.assertEqual(sum(1 for x in rows if abs(x["diff"]) < 0.05), 4)

    def test_period_change(self):
        qr = self.band("zr")["period"]["quadratic"]
        qg = self.band("zg")["period"]["quadratic"]
        sr = abs(qr["dP_dn"]) / qr["dP_dn_err"]
        sg = abs(qg["dP_dn"]) / qg["dP_dn_err"]
        self.assertLess(abs(sr - 2.76), 0.01)
        self.assertLess(abs(sg - 3.39), 0.01)
        self.assertLess(sr, 3.0)
        self.assertGreater(sg, 3.0)
        self.assertLess(qr["dP_dn"], 0.0)
        self.assertLess(qg["dP_dn"], 0.0)
        self.assertFalse(self.band("zr")["period"]["period_change"])
        self.assertLess(abs(self.band("zr")["period"]["linear"]["P"] - 198.70), 0.01)
        self.assertLess(abs(self.band("zg")["period"]["linear"]["P"] - 198.23), 0.01)
        self.assertEqual(self.band("zr")["period"]["linear"]["n"], 21)


if __name__ == "__main__":
    unittest.main()
