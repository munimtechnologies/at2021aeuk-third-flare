# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Checks results/xrt-v0.2.0/xray_posthoc.csv (hand-written) against xray_posthoc.py run on the frozen job's
xrt_visits.csv, checks the exact Mann-Whitney machinery against closed forms, and re-derives the frozen verdict
(X_UNGRADABLE) with xrt_grade.py. Standard library only.
"""
import csv
import math
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import xray_posthoc as xp  # noqa: E402


def _find(name):
    roots = [HERE, os.getcwd(), os.path.dirname(HERE), os.path.dirname(os.getcwd())]
    for root in roots:
        cand = os.path.join(root, "results", "xrt-v0.2.0", name)
        if os.path.exists(cand):
            return cand
    for root in roots:
        for d, _, files in os.walk(root):
            if name in files:
                return os.path.join(d, name)
    raise FileNotFoundError(name)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-15)


class TestMannWhitney(unittest.TestCase):
    def test_total_is_binomial(self):
        for m, r in ((5, 2), (23, 11), (31, 19), (62, 11)):
            self.assertEqual(sum(xp.gaussian_binomial(m, r)), math.comb(m, r))

    def test_small_case(self):
        # [4 choose 2]_q = 1 + q + 2q^2 + q^3 + q^4
        self.assertEqual(xp.gaussian_binomial(4, 2), [1, 1, 2, 1, 1])

    def test_complete_separation(self):
        u, p, total = xp.mann_whitney_low([1.0, 2.0], [3.0, 4.0, 5.0])
        self.assertEqual(u, 0)
        self.assertAlmostEqual(p, 1.0 / math.comb(5, 2))


class TestTable(unittest.TestCase):
    def setUp(self):
        self.visits = xp.load_visits(_find("xrt_visits.csv"))
        self.want = {r["key"]: r for r in xp.analyse(self.visits)}
        with open(_find("xray_posthoc.csv"), newline="") as f:
            self.got = {r["key"]: r for r in csv.DictReader(f)}

    def test_keys(self):
        self.assertEqual(set(self.got), set(self.want))

    def test_values(self):
        for k, w in self.want.items():
            g = self.got[k]
            if k.startswith(("n_", "U_")):
                self.assertEqual(float(g["value"]), float(w["value"]), k)
                continue
            self.assertLess(rel(float(g["value"]), float(w["value"])), 2e-3, k)
            if w["err"] != "":
                self.assertLess(rel(float(g["err"]), float(w["err"])), 2e-3, k)

    def test_closed_forms(self):
        self.assertLess(rel(self.want["p_W_vs_B1"]["value"], 1.0 / math.comb(23, 11)), 1e-9)
        self.assertLess(rel(self.want["p_CX_vs_B1"]["value"], 1.0 / math.comb(31, 12)), 1e-9)
        # U = 4: partitions of 0..4 into at most 11 parts (1 + 1 + 2 + 3 + 5 = 12)
        self.assertLess(rel(self.want["p_W_vs_ref"]["value"], 12.0 / math.comb(62, 11)), 1e-9)

    def test_finding(self):
        """Every 2026 visit is fainter than every 2025 visit, and 2026 is consistent with the 2023 dip."""
        self.assertLess(self.want["max_rate_W"]["value"], self.want["min_rate_B1"]["value"])
        self.assertLess(self.want["max_rate_CX"]["value"], self.want["min_rate_B1"]["value"])
        r, e = self.want["W_over_CX"]["value"], self.want["W_over_CX"]["err"]
        self.assertLess(abs(r - 1.0), 2.0 * e)
        self.assertLess(self.want["D_W_upper3sigma"]["value"], 0.25)


class TestFrozenVerdict(unittest.TestCase):
    def test_x_ungradable(self):
        try:
            import xrt_grade
        except ImportError:
            self.skipTest("xrt_grade.py not importable here")
        rows = []
        with open(_find("xrt_visits.csv"), newline="") as f:
            for r in csv.DictReader(f):
                rows.append({"mjd": float(r["mjd"]), "ns": int(r["ns"]), "nb": int(r["nb"]),
                             "expo": float(r["expo"])})
        out = xrt_grade.grade(rows)
        self.assertEqual(out["outcome"], "X_UNGRADABLE")
        self.assertAlmostEqual(out["z_CX"], 2.734, delta=0.01)


if __name__ == "__main__":
    unittest.main()
