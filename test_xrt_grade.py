# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Tests of the frozen X-ray dip rules (stdlib only)."""
import math
import unittest

import xrt_grade as X


def visits(mjd0, n, ns, nb, step=2.0, expo=2000.0):
    return [{"mjd": mjd0 + i * step, "ns": ns, "nb": nb, "expo": expo} for i in range(n)]


BASE = visits(60810.0, 6, 40, 11)      # net 0.018 ct/s
DIP = visits(60010.0, 5, 13, 11)       # net 0.0045 ct/s (D = 0.25)


class Projection(unittest.TestCase):
    def test_centre(self):
        xi, eta = X.tan_project(243.2, 42.3, 243.2, 42.3)
        self.assertAlmostEqual(xi, 0.0, places=12)
        self.assertAlmostEqual(eta, 0.0, places=12)

    def test_north_offset(self):
        xi, eta = X.tan_project(243.2, 42.3 + 1 / 60.0, 243.2, 42.3)
        self.assertAlmostEqual(xi, 0.0, places=9)
        self.assertAlmostEqual(eta, 1 / 60.0, places=6)

    def test_east_is_lower_x(self):
        wcs = {"crval1": 243.2, "crval2": 42.3, "crpix1": 500.5, "crpix2": 500.5,
               "cdelt1": -0.000654911, "cdelt2": 0.000654911}
        x0, y0 = X.sky_to_pixel(243.2, 42.3, wcs)
        self.assertAlmostEqual(x0, 500.5, places=6)
        x1, _ = X.sky_to_pixel(243.2 + 0.01, 42.3, wcs)
        self.assertLess(x1, x0)
        # 0.01 deg of RA at dec 42.3 is 0.01*cos(42.3) deg = 11.3 pixels
        self.assertAlmostEqual(x0 - x1, 0.01 * math.cos(math.radians(42.3)) / 0.000654911, delta=0.05)


class Regions(unittest.TestCase):
    def test_counts(self):
        xs = [100.0, 110.0, 155.0, 100.0, 100.0]
        ys = [100.0, 100.0, 100.0, 100.0, 100.0]
        pis = [100, 100, 100, 10, 2000]   # last two outside 0.3-10 keV
        ns, nb = X.count_regions(xs, ys, pis, 100.0, 100.0)
        self.assertEqual((ns, nb), (2, 1))

    def test_area_ratio(self):
        self.assertAlmostEqual(X.area_ratio(), 400.0 / 1100.0)

    def test_visit_rate(self):
        r, e = X.visit_rate(40, 11, 2000.0)
        self.assertAlmostEqual(r, (40 - 11 * 400 / 1100) / 2000.0)
        self.assertGreater(e, 0)


class Grade(unittest.TestCase):
    def test_dip_seen(self):
        res = X.grade(BASE + DIP + visits(61290.0, 8, 40, 11) + visits(61316.0, 4, 13, 11))
        self.assertTrue(res["gate_g1x"])
        self.assertAlmostEqual(res["D_CX"], 0.25, places=6)
        self.assertEqual(res["outcome"], "X_DIP_SEEN")
        self.assertTrue(res["windows"]["WB"]["dip"])
        self.assertFalse(res["windows"]["WA"]["dip"])

    def test_no_dip(self):
        res = X.grade(BASE + DIP + visits(61290.0, 8, 40, 11) + visits(61316.0, 4, 40, 11))
        self.assertEqual(res["outcome"], "X_NO_DIP")
        self.assertAlmostEqual(res["windows"]["WB"]["D"], 1.0, places=6)

    def test_rise(self):
        res = X.grade(BASE + DIP + visits(61290.0, 8, 80, 11) + visits(61316.0, 4, 40, 11))
        self.assertEqual(res["outcome"], "X_RISE")

    def test_control_fails(self):
        res = X.grade(BASE + visits(60010.0, 5, 40, 11) + visits(61290.0, 8, 13, 11))
        self.assertFalse(res["gate_g1x"])
        self.assertEqual(res["outcome"], "X_UNGRADABLE")

    def test_too_few_baseline(self):
        res = X.grade(BASE[:3] + DIP)
        self.assertEqual(res["outcome"], "X_UNGRADABLE")

    def test_inconclusive_when_late_half_missing(self):
        res = X.grade(BASE + DIP + visits(61290.0, 8, 40, 11) + visits(61316.0, 2, 40, 11))
        self.assertFalse(res["windows"]["WB"]["gradable"])
        self.assertEqual(res["outcome"], "X_INCONCLUSIVE")

    def test_short_exposures_ignored(self):
        short = visits(61316.0, 4, 13, 11, expo=50.0)
        res = X.grade(BASE + DIP + visits(61290.0, 8, 40, 11) + short)
        self.assertFalse(res["windows"]["WB"]["gradable"])

    def test_scatter_inflates_error(self):
        noisy = [{"mjd": 60810.0 + i, "ns": n, "nb": 11, "expo": 2000.0}
                 for i, n in enumerate([20, 60, 25, 55, 30, 50])]
        self.assertGreater(X.intrinsic_scatter(noisy), 0.0)
        self.assertEqual(X.intrinsic_scatter(BASE), 0.0)


if __name__ == "__main__":
    unittest.main()
