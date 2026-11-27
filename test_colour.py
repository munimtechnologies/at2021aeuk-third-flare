# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Checks the hand-written results/colour-v0.1.0/*.csv against colour.py run on group_means.csv.

The article's colour table reads these CSVs; if any number in them is wrong, this test fails and the commit is
refused. Also checks the blackbody model itself (Rayleigh-Jeans and Wien limits) and the qualitative finding.
Standard library only.
"""
import csv
import math
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import colour  # noqa: E402


def _find(sub, name):
    roots = [HERE, os.getcwd(), os.path.dirname(HERE), os.path.dirname(os.getcwd())]
    for root in roots:
        cand = os.path.join(root, "results", sub, name)
        if os.path.exists(cand):
            return cand
    for root in roots:
        for d, _, files in os.walk(root):
            if name in files:
                return os.path.join(d, name)
    raise FileNotFoundError(name)


def _read(sub, name):
    with open(_find(sub, name), newline="") as f:
        return list(csv.DictReader(f))


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-12)


class TestModel(unittest.TestCase):
    def test_rayleigh_jeans_and_wien(self):
        a, b = "UVW1", "UVW2"
        rj = (colour.c_rest(a) / colour.c_rest(b)) ** 2
        self.assertLess(rel(colour.bb_ratio(1e8, a, b), rj), 1e-3)
        t = 3000.0
        wien = (colour.c_rest(a) / colour.c_rest(b)) ** 3 * math.exp((colour.c_rest(b) - colour.c_rest(a)) / t)
        self.assertLess(rel(colour.bb_ratio(t, a, b), wien), 1e-6)

    def test_solve_inverts(self):
        for t in (5000.0, 9000.0, 15000.0, 40000.0):
            r = colour.bb_ratio(t, "U", "UVW1")
            self.assertLess(rel(colour.solve_t(r, "U", "UVW1"), t), 1e-6)

    def test_rest_frame(self):
        self.assertAlmostEqual(colour.c_rest("UVW1"), 68264.5, delta=1.0)
        self.assertAlmostEqual(colour.ujy_per_rate("UVW1"), 95.4993, delta=1e-3)


class TestTables(unittest.TestCase):
    def setUp(self):
        self.groups = colour.load_groups(_find("uvot-v0.1.0", "group_means.csv"))
        self.rows = colour.colour_rows(self.groups)
        self.table = _read("colour-v0.1.0", "colour.csv")
        self.summary = {r["key"]: r for r in _read("colour-v0.1.0", "colour_summary.csv")}

    def test_colour_csv(self):
        self.assertEqual(len(self.table), len(self.rows))
        for got, want in zip(self.table, self.rows):
            for k in ("colour", "band_a", "band_b", "baseline", "year", "group"):
                self.assertEqual(got[k], want[k])
            for k in ("f_a_uJy", "f_b_uJy", "ratio"):
                self.assertLess(rel(float(got[k]), want[k]), 3e-3, (got["colour"], got["year"], k))
            for k in ("f_a_err", "f_b_err", "ratio_err"):
                self.assertLess(rel(float(got[k]), want[k]), 2e-2, (got["colour"], got["year"], k))
            for k in ("T_K", "T_lo_K", "T_hi_K"):
                self.assertLess(rel(float(got[k]), want[k]), 3e-2, (got["colour"], got["year"], k))

    def test_summary_csv(self):
        want = colour.summary(self.groups, self.rows)
        self.assertEqual(set(want), set(self.summary))
        for k, (v, e) in want.items():
            if k.startswith("z_change_"):
                self.assertAlmostEqual(float(self.summary[k]["value"]), v, delta=0.05, msg=k)
            else:
                self.assertLess(rel(float(self.summary[k]["value"]), v), 3e-2, k)
            if e is not None:
                self.assertLess(rel(float(self.summary[k]["err"]), e), 3e-2, k)

    def test_finding(self):
        """Every colour is redder (cooler) in 2026 than in 2023."""
        by = {(r["colour"], r["year"]): r for r in self.rows}
        for name, _, _, _ in colour.COLOURS:
            self.assertGreater(by[(name, "2026")]["ratio"], by[(name, "2023")]["ratio"], name)
            self.assertLess(by[(name, "2026")]["T_K"], by[(name, "2023")]["T_K"], name)


if __name__ == "__main__":
    unittest.main()
