# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Checks the hand-written results/uvot-v0.1.0/group_means.csv against the job's own light curve.

Recomputes, from results/uvot-v0.1.0/lightcurve_target.csv, the inverse-variance weighted mean count rate of
every (filter, group), its error, the AB magnitude (Breeveld et al. 2011 zero points), the excess over the 2025
baseline B1 and the ratio R to the flare-2 amplitude, and compares with the table the article reads. If any
number in the table is wrong, this test fails and the commit is refused. Standard library only.
"""
import csv
import math
import os
import unittest

ZP = {"UVW1": 18.95, "UVW2": 19.11, "UVM2": 18.54, "U": 19.36}
NAMES = ("lightcurve_target.csv", "group_means.csv")


def _find(name):
    here = os.path.dirname(os.path.abspath(__file__))
    roots = [here, os.getcwd(), os.path.dirname(here), os.path.dirname(os.getcwd())]
    for root in roots:
        cand = os.path.join(root, "results", "uvot-v0.1.0", name)
        if os.path.exists(cand):
            return cand
    for root in roots:
        for d, _, files in os.walk(root):
            if name in files:
                return os.path.join(d, name)
    raise FileNotFoundError(name)


def _read(name):
    with open(_find(name), newline="") as f:
        return list(csv.DictReader(f))


def wmean(rows):
    w = [1.0 / float(r["rate_err"]) ** 2 for r in rows]
    sw = sum(w)
    return sum(wi * float(r["rate"]) for wi, r in zip(w, rows)) / sw, 1.0 / math.sqrt(sw)


class TestGroupMeans(unittest.TestCase):
    def setUp(self):
        self.lc = _read("lightcurve_target.csv")
        self.table = _read("group_means.csv")
        self.assertEqual(len(self.table), 15)

    def groups(self, filt):
        out = {}
        for r in self.lc:
            if r["filter"] == filt and r["group"]:
                out.setdefault(r["group"], []).append(r)
        for k in out:
            out[k].sort(key=lambda r: float(r["mjd"]))
        return out

    def test_every_row(self):
        for filt in ("UVW1", "UVW2", "UVM2", "U"):
            g = self.groups(filt)
            means = {k: wmean(v) for k, v in g.items()}
            b1 = means.get("B1")
            a2 = (means["C"][0] - b1[0]) if b1 else None
            rows = [r for r in self.table if r["filter"] == filt]
            self.assertEqual(sorted(r["group"] for r in rows), sorted(g.keys()), filt)
            for r in rows:
                sel = g[r["group"]]
                m, e = means[r["group"]]
                self.assertEqual(int(r["n"]), len(sel), (filt, r["group"]))
                self.assertAlmostEqual(float(r["mjd_first"]), float(sel[0]["mjd"]), delta=0.002)
                self.assertAlmostEqual(float(r["mjd_last"]), float(sel[-1]["mjd"]), delta=0.002)
                self.assertAlmostEqual(float(r["rate_mean"]), m, delta=1e-3, msg=(filt, r["group"]))
                self.assertAlmostEqual(float(r["rate_err"]), e, delta=1e-3, msg=(filt, r["group"]))
                mag = ZP[filt] - 2.5 * math.log10(m)
                self.assertAlmostEqual(float(r["mag_ab"]), mag, delta=0.006, msg=(filt, r["group"]))
                if b1 is None:
                    self.assertEqual(r["excess_over_B1"], "")
                    self.assertEqual(r["R"], "")
                else:
                    ex = m - b1[0]
                    self.assertAlmostEqual(float(r["excess_over_B1"]), ex, delta=1e-3, msg=(filt, r["group"]))
                    self.assertAlmostEqual(float(r["R"]), ex / a2, delta=0.01, msg=(filt, r["group"]))

    def test_headline(self):
        """The pre-registered outcome: R_W >= 0.8 in every UV filter (AS_STRONG), biggest in UVW1."""
        rw = {r["filter"]: float(r["R"]) for r in self.table if r["group"] == "W" and r["R"]}
        self.assertEqual(set(rw), {"UVW1", "UVW2", "UVM2"})
        for f, v in rw.items():
            self.assertGreaterEqual(v, 0.8, f)
        self.assertGreater(rw["UVW1"], rw["UVW2"])
        self.assertGreater(rw["UVW2"], rw["UVM2"])
        self.assertAlmostEqual(rw["UVW1"], 2.902, delta=0.005)


if __name__ == "__main__":
    unittest.main()
