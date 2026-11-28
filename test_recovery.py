# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Tests for recovery.py (frozen 2026-11-28): forecast.json matches the code, the 2023 controls pass on the
committed visit table, the state at freeze is NOT_YET, and every outcome is reachable with synthetic visits.
Standard library only.
"""
import datetime
import json
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import recovery as R  # noqa: E402
import xray_posthoc as xp  # noqa: E402


def _find(name, sub=None):
    roots = [HERE, os.getcwd(), os.path.dirname(HERE), os.path.dirname(os.getcwd())]
    for root in roots:
        cand = os.path.join(root, *(sub or []), name)
        if os.path.exists(cand):
            return cand
    for root in roots:
        for d, _, files in os.walk(root):
            if name in files:
                return os.path.join(d, name)
    raise FileNotFoundError(name)


def mjd_to_date(mjd):
    return (datetime.datetime(1858, 11, 17) + datetime.timedelta(days=mjd)).date().isoformat()


def mk(mjd, ns, nb, expo=1500.0):
    return {"obsid": "synthetic", "mjd": mjd, "ns": ns, "nb": nb, "expo": expo,
            "rate": (ns - xp.A * nb) / expo}


def bright(mjds):
    return [mk(m, 20, 2) for m in mjds]


def dark(mjds):
    return [mk(m, 1, 3) for m in mjds]


class Base(unittest.TestCase):
    def setUp(self):
        self.visits = xp.load_visits(_find("xrt_visits.csv", ["results", "xrt-v0.2.0"]))

    def run_with(self, extra):
        return R.grade([dict(v) for v in self.visits] + extra)


class TestForecastFile(unittest.TestCase):
    def test_constants(self):
        self.assertAlmostEqual(R.REC_OFFSET, 153.755, places=6)
        self.assertEqual(R.P_OPT_2026, 61294.0)
        with open(_find("forecast.json", ["results", "recovery-v0.1.0"])) as f:
            fc = json.load(f)
        w = R.windows()
        self.assertAlmostEqual(fc["predicted_recovery_mjd"], w["T_R"], places=6)
        for k in ("L", "M", "R"):
            self.assertAlmostEqual(fc["window_%s_mjd" % k][0], w[k][0], places=6)
            self.assertAlmostEqual(fc["window_%s_mjd" % k][1], w[k][1], places=6)
        self.assertEqual(fc["predicted_recovery_date"], mjd_to_date(w["T_R"]))
        self.assertEqual(fc["window_L_dates"], [mjd_to_date(w["L"][0]), mjd_to_date(w["L"][1])])
        self.assertEqual(fc["window_R_dates"], [mjd_to_date(w["R"][0]), mjd_to_date(w["R"][1])])
        self.assertGreaterEqual(fc["grade_on_or_after_mjd"], w["R"][1])
        self.assertEqual(fc["grader"], "recovery.py v" + R.VERSION)


class TestCommittedData(Base):
    def test_state_at_freeze(self):
        res = self.run_with([])
        self.assertEqual(res["n_B1"], 12)
        self.assertEqual(res["n_dark_ref"], 11)
        self.assertEqual(res["G1_dip_2023"], "DARK")
        self.assertEqual(res["G2_recovery_2023"], "BRIGHT")
        self.assertEqual(res["L"]["state"], "NO_DATA")
        self.assertEqual(res["R"]["state"], "NO_DATA")
        self.assertEqual(res["outcome"], "NOT_YET")
        self.assertLess(res["latest_visit_mjd"], R.windows()["L"][0])

    def test_2023_passage(self):
        res = R.grade([dict(v) for v in self.visits], peak=R.P_OPT_2023)
        self.assertEqual(res["R"]["n"], 9)
        self.assertEqual(res["R"]["state"], "BRIGHT")
        self.assertEqual(res["L"]["state"], "NO_DATA")
        self.assertEqual(res["outcome"], "RECOVERED_ON_SCHEDULE")
        self.assertEqual(res["strength"], "WEAK")
        with open(_find("forecast.json", ["results", "recovery-v0.1.0"])) as f:
            ctl = json.load(f)["control_2023"]
        self.assertEqual(ctl["outcome_if_applied_to_2023"], res["outcome"])
        self.assertEqual(ctl["strength"], res["strength"])

    def test_bracket_2023(self):
        by_mjd = {round(v["mjd"], 2): v["rate"] for v in self.visits}
        b1_min = min(v["rate"] for v in self.visits if R.B1[0] <= v["mjd"] < R.B1[1])
        self.assertLess(by_mjd[R.LAST_DARK_2023], b1_min)
        self.assertGreater(by_mjd[R.FIRST_BRIGHT_2023], b1_min)
        between = [v for v in self.visits if R.LAST_DARK_2023 < v["mjd"] < R.FIRST_BRIGHT_2023]
        self.assertEqual(between, [])


class TestOutcomes(Base):
    def test_on_schedule_strong(self):
        res = self.run_with(dark([61360, 61370, 61380]) + bright([61490, 61500, 61510]))
        self.assertEqual(res["L"]["state"], "DARK")
        self.assertEqual(res["R"]["state"], "BRIGHT")
        self.assertEqual(res["outcome"], "RECOVERED_ON_SCHEDULE")
        self.assertEqual(res["strength"], "STRONG")

    def test_early(self):
        res = self.run_with(bright([61360, 61370, 61380]) + bright([61490, 61500, 61510]))
        self.assertEqual(res["outcome"], "RECOVERED_EARLY")

    def test_still_dark(self):
        res = self.run_with(dark([61490, 61500, 61510]))
        self.assertEqual(res["outcome"], "STILL_DARK")

    def test_unclear(self):
        res = self.run_with(bright([61490]) + dark([61500, 61510]))
        self.assertEqual(res["R"]["state"], "MIXED")
        self.assertEqual(res["outcome"], "UNCLEAR")

    def test_too_few_visits(self):
        res = self.run_with(bright([61490, 61500]))
        self.assertEqual(res["outcome"], "NOT_YET")
        res = self.run_with(bright([61490, 61500]) + bright([61600]))
        self.assertEqual(res["outcome"], "NO_DATA")

    def test_middle_window_not_graded(self):
        res = self.run_with(bright([61430, 61440, 61450]))
        self.assertEqual(res["M"]["state"], "BRIGHT")
        self.assertEqual(res["outcome"], "NOT_YET")

    def test_short_exposure_window(self):
        res = self.run_with([mk(m, 20, 2, expo=900.0) for m in (61490, 61500, 61510)])
        self.assertEqual(res["R"]["state"], "NO_DATA")


if __name__ == "__main__":
    unittest.main()
