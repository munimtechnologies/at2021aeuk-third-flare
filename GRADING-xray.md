# Grading of the X-ray dip test (AMENDMENT-2026-11-26-xray.md), 2026-11-28

Made with AI agents working in MV2's name (MV2, Munim, Inc.); no human expert has checked it yet.

## Pre-registered verdict: X_UNGRADABLE

The frozen job (`job_xrt.py`, `xrt_grade.py` v0.2.0) ran once, on 2026-11-28 04:24-04:35 UTC (compete job
`at2021aeuk-xrt-v1`; unit tests passed first). HEASARC TAP failed on a column name, so the job used the frozen
fallback observation list `observations_2026-11-26.csv`, as the amendment allows; 104 visits were measured. Its
output is committed unchanged in `results/xrt-v0.2.0/` (`xrt_results.json`, `xrt_visits.csv`, `xrt_summary.md`,
`xrt_fetch_log.json`, `stdout.txt`).

| group | MJD | visits | pooled net rate (counts/s, 0.3-10 keV) |
|---|---|---|---|
| B1, 2025 baseline | 60800-60925 | 12 | 0.00805 +- 0.00075 |
| CX, 2023 dip (control) | 60002-60062 | 19 | 0.00038 +- 0.00018 |
| WA, 2026 early | 61285-61315 | 7 | 0.00088 +- 0.00059 |
| WB, 2026 late | 61315-61345 | 4 | 0.00023 +- 0.00056 |

Gate G0X passed. Gate G1X (the 2023 dip must be recovered at >= 3 sigma) **failed: depth 0.952, z = 2.73**, so by
the frozen rules the test is **X_UNGRADABLE** and no pre-registered statement about 2026 is made.

Why the control failed: the frozen error on a group ratio adds s_var / rate_B1 = 0.35 in full, where s_var is the
visit-to-visit intrinsic scatter of the 2025 baseline. That is a per-visit quantity applied to a pooled 12-visit
mean, so it dominates every error (sigma_D about 0.35 whatever the group). This was a design mistake in the
amendment, and we did not change it after seeing the data. Under it, even a group with zero flux could not reach
3 sigma.

## Post hoc (decided 2026-11-28, after the verdict): the X-rays went dark again in 2026

Not pre-registered. `xray_posthoc.py` reads the same per-visit table; `results/xrt-v0.2.0/xray_posthoc.csv` holds
every number below, and `test_xray_posthoc.py` recomputes it and re-derives the frozen verdict.

1. **Per-visit, no error model.** All 11 Swift/XRT visits from 2026-09-08 to 2026-10-19 are fainter than every one of
   the 12 visits of 2025 (brightest 2026 visit 0.0029 counts/s, faintest 2025 visit 0.0032). Exact one-sided
   Mann-Whitney p = 1/C(23,11) = 7.4e-7. The control behaves the same way: all 19 visits of the 2023 dip are
   fainter than every 2025 visit (p = 7.1e-9). Against all 51 visits before 2026 outside the 2023 flare season
   (MJD 59920-60140; this cut is ours), U = 4 of 561 pairs, p = 2.4e-11; only 3 of those 51 visits are as faint as
   the brightest 2026 one.
2. **Pooled, Poisson errors only** (the frozen ratio without the s_var term). The 2026 window W = WA + WB has
   0.00052 +- 0.00040 counts/s, D_W = 0.065 +- 0.050 of the 2025 level (3-sigma upper limit 0.21), a drop of
   94% (18.7 sigma); for the 2023 dip the same formula gives D = 0.048 +- 0.023 (41.5 sigma). The 2026 rate is
   1.4 +- 1.2 times the 2023-dip rate: as faint as the 2023 dip, within the errors.
3. **Timing.** The X-rays were already faint at the first 2026 visit (MJD 61291.85, three days before the strictly
   periodic optical date), and stayed faint to the last (MJD 61332.32). In 2023, too, the raw visits show the
   X-rays dropping at MJD 59924, about 68 days before the optical peak, with the faintest stretch after it; the
   39.9-day lag of Sun et al. is a cross-correlation lag, not the onset. The amendment's timing (minimum near MJD
   61334) was taken from that lag. The 2026 data cover only the faint phase, not its start or its recovery.

**Reading.** On the second passage that Swift watched, the soft X-rays of AT2021aeuk fell by more than an order of
magnitude while the ultraviolet rose (GRADING.md: UVW1 excess 2.9 times the 2023 flare). The anti-correlation
that Sun et al. 2025 found in 2023 repeated in 2026. As far as our searches show (notes/scoop-check-2026-11-28-
xray.md), no repeat of this X-ray behaviour has been reported for AT2021aeuk or for any other repeating nuclear
transient. Because this reading was not pre-registered, it is evidence to be checked, not a graded result.

## Limits

- Post hoc: the statistics, the pooled window and the reference-set cut were chosen after the frozen verdict.
- No PSF, vignetting or pile-up correction, no spectral fit (count rates only, 0.3-10 keV); counts per 2026 visit
  are 0-5, so the 2026 level is near zero and not well measured.
- Before 2026 the last X-ray visit is 2025-09-04 (MJD 60922): when the X-rays faded is unknown.
- The host is a narrow-line Seyfert 1; its corona can vary by large factors on its own. The 2025 visits already
  vary by a factor of about 5 (0.003-0.016 counts/s).

## Credit

Sun, J., Guo, H., Gu, M., et al. 2025, ApJ (arXiv:2501.01824): the 2023 X-ray dip and its anti-correlation with
the optical. Wang et al. 2026 (TNS AstroNote 2026-154, WFST): the 2026 optical rebrightening. The Swift mission,
the XRT team (Burrows et al. 2005) and HEASARC; whoever requested the 2026 Swift observations.
