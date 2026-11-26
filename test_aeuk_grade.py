# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Tests for the frozen AT2021aeuk grader (stdlib) and, when numpy/astropy are present, the UVOT photometry."""
import math
import unittest

import aeuk_grade as G

try:
    import numpy  # noqa: F401
    import astropy  # noqa: F401
    HAVE_NP = True
except ImportError:
    HAVE_NP = False

B1_MJDS = [60810.0 + 10.0 * i for i in range(10)]
C_MJDS = [59980.0 + 3.0 * i for i in range(9)]
W_MJDS = [61291.85, 61292.03, 61300.12, 61300.63, 61303.32, 61310.26, 61312.54, 61317.63, 61322.41,
          61327.31, 61332.32]


def mk(star, mjds, level, err=0.02, jitter=0.0, filt="UVW1"):
    out = []
    for i, t in enumerate(mjds):
        lv = level[i] if isinstance(level, (list, tuple)) else level
        out.append({"obsid": "%011d" % int(round(t * 100)), "mjd": t, "filter": filt, "star": star,
                    "rate": lv + jitter * ((i % 3) - 1), "rate_err": err, "ok": True})
    return out


def base_rows(c_level=2.0):
    return (mk(G.TARGET_NAME, B1_MJDS, 1.0, jitter=0.01) +
            mk(G.TARGET_NAME, C_MJDS, c_level, jitter=0.01))


class TestTemplate(unittest.TestCase):
    def test_shape(self):
        t2 = G.TEMPLATES["flare2"]
        t1 = G.TEMPLATES["flare1"]
        self.assertAlmostEqual(G.template(100.0, 100.0, t2), 1.0)
        self.assertAlmostEqual(G.template(100.0 - 31.9, 100.0, t2), math.exp(-0.5))
        self.assertAlmostEqual(G.template(100.0 + 355.9, 100.0, t2), 2.0 ** -3.4)
        self.assertAlmostEqual(G.template(100.0 + 20.0, 100.0, t1), 1.0)
        self.assertAlmostEqual(G.template(100.0 + 40.2 + 323.9, 100.0, t1), 2.0 ** -2.2)

    def test_prediction_date(self):
        self.assertAlmostEqual(G.T_PRED3, 61294.2, places=6)

    def test_ranges(self):
        self.assertEqual(G.ranges({5, 1, 2, 3, 7}), [[1, 3], [5, 5], [7, 7]])


class TestGrade(unittest.TestCase):
    def test_flare_seen(self):
        res = G.grade(base_rows() + mk(G.TARGET_NAME, W_MJDS, 1.6))
        self.assertEqual(res["outcome"], "FLARE3_SEEN")
        self.assertEqual(res["strength"], "WEAKER")
        p = res["filters"]["UVW1"]
        self.assertTrue(p["gate_g1"])
        self.assertAlmostEqual(p["R_W"], 0.6, delta=0.01)

    def test_flare_absent_and_exclusion(self):
        res = G.grade(base_rows() + mk(G.TARGET_NAME, W_MJDS, 1.0))
        self.assertEqual(res["outcome"], "FLARE3_ABSENT")
        p = res["filters"]["UVW1"]
        self.assertLess(abs(p["R_W"]), 0.01)
        for f in ("1.0", "0.25"):
            self.assertTrue(p["exclusion_both_templates"][f]["pred_date_excluded"])
            self.assertTrue(p["exclusion"]["flare2"][f]["pred_date_excluded"])
        rng = p["exclusion_both_templates"]["0.25"]["excluded_ranges"]
        self.assertTrue(rng)
        self.assertLess(rng[-1][1], 61500)   # a peak in late December 2026 or later is not excluded
        frac = p["exclusion"]["flare2"]["1.0"]["period_pm10_fraction_excluded"]
        self.assertGreater(frac, 0.5)
        self.assertLess(frac, 1.0)
        self.assertEqual(res["secondary_outcomes"]["UVW2"], "UNGRADABLE")

    def test_late_rise_seen(self):
        lv = [1.0] * 8 + [1.7] * 3
        res = G.grade(base_rows() + mk(G.TARGET_NAME, W_MJDS, lv))
        p = res["filters"]["UVW1"]
        self.assertLess(p["R_W"], G.R_SEEN)
        self.assertGreater(p["R_late"], 0.6)
        self.assertEqual(res["outcome"], "FLARE3_SEEN")
        self.assertEqual(res["strength"], "WEAKER")

    def test_uv_dip(self):
        res = G.grade(base_rows() + mk(G.TARGET_NAME, W_MJDS, 0.6))
        self.assertEqual(res["outcome"], "UV_DIP")

    def test_control_fails(self):
        res = G.grade(base_rows(c_level=1.02) + mk(G.TARGET_NAME, W_MJDS, 1.0))
        self.assertEqual(res["outcome"], "UNGRADABLE")
        self.assertFalse(res["filters"]["UVW1"]["gate_g1"])

    def test_too_few_window_points(self):
        res = G.grade(base_rows() + mk(G.TARGET_NAME, W_MJDS[:3], 1.0))
        self.assertEqual(res["outcome"], "UNGRADABLE")
        self.assertFalse(res["filters"]["UVW1"]["gate_g0"])

    def test_bad_rows_ignored(self):
        rows = base_rows() + mk(G.TARGET_NAME, W_MJDS, 1.0)
        rows.append({"obsid": "x", "mjd": 61300.0, "filter": "UVW1", "star": G.TARGET_NAME,
                     "rate": float("nan"), "rate_err": float("nan"), "ok": False})
        rows.append({"obsid": "y", "mjd": 61301.0, "filter": "UVW1", "star": G.TARGET_NAME,
                     "rate": 50.0, "rate_err": 0.0, "ok": True})
        self.assertEqual(G.grade(rows)["outcome"], "FLARE3_ABSENT")

    def test_calibration_normalises(self):
        all_mjds = B1_MJDS + C_MJDS + W_MJDS
        comp_levels = [5.0] * (len(B1_MJDS) + len(C_MJDS)) + [3.5] * len(W_MJDS)
        rows = base_rows() + mk(G.TARGET_NAME, W_MJDS, 0.7)
        rows += mk("C1", all_mjds, comp_levels, err=0.05)
        rows += mk("C2", all_mjds, [x * 2.0 for x in comp_levels], err=0.05)
        res = G.grade(rows)
        p = res["filters"]["UVW1"]
        self.assertFalse(p["calibration"]["ok"])
        self.assertAlmostEqual(p["calibration"]["median_ratio"], 0.7, places=6)
        self.assertTrue(p["normalised"])
        self.assertLess(p["raw_before_normalising"]["R_W"], -0.25)
        self.assertEqual(res["outcome"], "FLARE3_ABSENT")

    def test_calibration_passes(self):
        all_mjds = B1_MJDS + C_MJDS + W_MJDS
        rows = base_rows() + mk(G.TARGET_NAME, W_MJDS, 1.6)
        rows += mk("C1", all_mjds, 5.0, err=0.05)
        rows += mk("C2", all_mjds, 9.0, err=0.05)
        res = G.grade(rows)
        p = res["filters"]["UVW1"]
        self.assertTrue(p["calibration"]["ok"])
        self.assertFalse(p["normalised"])
        self.assertEqual(res["outcome"], "FLARE3_SEEN")


@unittest.skipUnless(HAVE_NP, "numpy/astropy not installed")
class TestPhotometry(unittest.TestCase):
    def _image(self, n=201, sig=1.2, total=1000.0, bkg=0.5, x0=100.0, y0=100.0):
        import numpy as np
        yy, xx = np.mgrid[0:n, 0:n]
        return bkg + total * np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * sig * sig)) / (
            2 * math.pi * sig * sig)

    def _header(self, ra, dec, expo=1000.0):
        from astropy.io import fits
        h = fits.Header()
        h["CTYPE1"] = "RA---TAN"
        h["CTYPE2"] = "DEC--TAN"
        h["CRVAL1"] = ra
        h["CRVAL2"] = dec
        h["CRPIX1"] = 101.0
        h["CRPIX2"] = 101.0
        h["CDELT1"] = -1.0 / 3600.0
        h["CDELT2"] = 1.0 / 3600.0
        h["CUNIT1"] = "deg"
        h["CUNIT2"] = "deg"
        h["EXPOSURE"] = expo
        return h

    def test_point_source(self):
        import numpy as np
        import uvotphot as U
        ra, dec = 243.25, 42.33
        img = self._image()
        r = U.measure_ext(img, self._header(ra, dec), np.full(img.shape, 1000.0), ra, dec, [])
        self.assertEqual(r["status"], "ok")
        self.assertAlmostEqual(r["bkg_pp"], 0.5, places=3)
        self.assertLess(r["shift_arcsec"], 0.05)
        c = U.combine([r], "UVW1")
        self.assertGreater(c["rate"], 0.97)
        self.assertLess(c["rate"], 1.05)
        self.assertAlmostEqual(c["mag_ab"], 18.95, delta=0.05)

    def test_offset_source_recentred(self):
        import numpy as np
        import uvotphot as U
        ra, dec = 243.25, 42.33
        img = self._image(x0=101.2, y0=99.5)
        r = U.measure_ext(img, self._header(ra, dec), np.full(img.shape, 1000.0), ra, dec, [])
        self.assertEqual(r["status"], "ok")
        self.assertGreater(r["shift_arcsec"], 0.8)
        c = U.combine([r, dict(r)], "UVW1")
        self.assertGreater(c["rate"], 0.95)
        self.assertLess(c["rate"], 1.05)
        self.assertEqual(c["n_ext_ok"], 2)

    def test_low_exposure_skipped(self):
        import numpy as np
        import uvotphot as U
        ra, dec = 243.25, 42.33
        img = self._image()
        r = U.measure_ext(img, self._header(ra, dec), np.full(img.shape, 100.0), ra, dec, [])
        self.assertEqual(r["status"], "low_exposure")

    def test_coi(self):
        import uvotphot as U
        self.assertAlmostEqual(U.coi_correct(0.0), 0.0)
        self.assertGreater(U.coi_correct(10.0), 10.0)
        self.assertLess(U.coi_correct(0.1) / 0.1, 1.01)


if __name__ == "__main__":
    unittest.main()
