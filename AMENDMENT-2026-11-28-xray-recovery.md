# Amendment, frozen 2026-11-28: when do AT2021aeuk's X-rays come back?

Made with AI agents working in MV2's name (MV2, Munim, Inc., mv2@munimtech.com); no human expert has checked it
yet. Code Apache-2.0; text CC BY 4.0.

## Why

In 2023 the soft X-rays of AT2021aeuk fell into a deep dip while the optical and UV flare rose (Sun et al. 2025,
[arXiv:2501.01824](https://arxiv.org/abs/2501.01824)). In 2026 the third flare came on schedule, and post hoc the
X-rays were dark again during every Swift visit from 2026-09-08 to 2026-10-19 ([GRADING-xray.md](GRADING-xray.md)).
Because the 2026 X-ray result is post hoc, and the 2026 data cover only the dark phase, the strongest test left is
a forecast frozen **before** the data exist: if the dark phase is set by each pericentre passage, the X-rays should
come back on the 2023 schedule.

**State at freezing.** HEASARC `swiftmastr` was queried on 2026-11-28 (cone 0.2 deg around RA 243.2493,
Dec 42.3279, start_time > MJD 61300): the last Swift observation is 00049502115 at MJD 61332.32 (2026-10-19). No
X-ray data exist after that date, and none had been seen by us when these rules were written.

## The 2023 schedule (from the committed table `results/xrt-v0.2.0/xrt_visits.csv`)

- 2023 optical/UV peak used in this repository: MJD 59992; period 1302 d, so the strictly periodic 2026 peak is
  MJD 61294 (2026-09-11).
- 2023 X-ray visits: bright on MJD 59910.22 (0.0124 counts/s), dark from 59924.26 (0.0011), and still dark on
  60141.19 and 60142.19 (0.0025, 0.0022; the faintest 2025 visit is 0.0032). Back up on 60149.32 (0.0124), and
  bright on every visit from 60208 on. No visits fall between 60142.19 and 60149.32.
- So in 2023 the X-rays came back 150.2-157.3 days after the optical peak; midpoint REC_OFFSET = 153.755 d.

## Forecast

Recovery near **MJD 61447.8 (2027-02-11)** = 61294 + 153.755.

Windows (MJD, start inclusive, end exclusive), all relative to the 2026 peak:

| window | MJD | dates | role |
|---|---|---|---|
| L (predicted still dark) | 61345.0 - 61417.755 | 2026-11-01 to 2027-01-12 | graded |
| M (transition, +-30 d) | 61417.755 - 61477.755 | 2027-01-12 to 2027-03-13 | reported only |
| R (predicted recovered) | 61477.755 - 61569.755 | 2027-03-13 to 2027-06-13 | graded |

## Measurement

The unchanged `job_xrt.py` and `xrt_grade.py` (v0.2.0) make the per-visit table (0.3-10 keV counts in the
20-pixel, 47-arcsecond source circle and the 50-60 pixel background annulus, exactly as frozen in
AMENDMENT-2026-11-26-xray.md).
If the HEASARC TAP query fails again, the observation list is taken by hand from `swiftmastr` (obsid, start_time)
and saved as a new dated `observations_<date>.csv`; that is a data step, not a rule change. Visits under 100 s
are dropped. The frozen grader is `recovery.py` v0.1.0 (standard library; tested by `test_recovery.py`).

## Rules

A window is classified only if it has at least 3 visits and at least 3,000 s of XRT exposure; otherwise NO_DATA.

- **BRIGHT**: its visits are brighter than the 11 dark visits of 2026 (exact one-sided Mann-Whitney p <= 0.01)
  **and** its pooled net rate is at least 0.4 of the pooled 2025 baseline (12 visits, MJD 60800-60925).
- **DARK**: its visits are fainter than the 12 visits of 2025 (exact one-sided Mann-Whitney p <= 0.01) **and** its
  pooled rate is below 0.4 of the 2025 baseline.
- **MIXED**: neither.

Gates (else UNGRADABLE): G1, the 2023 dip (MJD 60002-60062) must classify DARK; G2, the same windows placed on the
2023 passage (peak 59992) must find R BRIGHT. Both pass on the committed data (`test_recovery.py`); the G2 check is
circular by construction (REC_OFFSET comes from 2023), so it checks the code, not the forecast.

Outcomes, in this order:

1. **RECOVERED_EARLY**: L is BRIGHT (the X-rays were back more than 30 d before the forecast).
2. **RECOVERED_ON_SCHEDULE**: R is BRIGHT and L is not. STRONG if L is DARK, WEAK if L is MIXED or NO_DATA.
3. **STILL_DARK**: R is DARK (still dark more than 30 d after the forecast).
4. **UNCLEAR**: R is MIXED.
5. **NO_DATA** if R has too few visits and there are visits after its end; **NOT_YET** while no visit has reached
   the end of R. The state at freezing is NOT_YET.

**When graded.** Once, with the first job run on or after MJD 61570 (2027-06-14). Earlier runs may report the
windows descriptively, but only the full-window run gives the verdict. If Swift does not observe the target in R,
the outcome is NO_DATA and we say so.

## What each outcome would mean

- RECOVERED_ON_SCHEDULE: the dark phase lasted as long after the peak as in 2023, though the 2026 UV flare was
  about 2.9 times stronger: a clock tied to each passage, not to how much light the flare made.
- STILL_DARK: the dark phase scales with the flare (2026 was stronger and redder), or the corona did not rebuild.
- RECOVERED_EARLY: the 2026 dark phase was shorter than in 2023; with the post-hoc 2026 dip this would weaken a
  passage-locked reading.
- None of these alone proves a tidal disruption: the host is a narrow-line Seyfert 1 whose corona varies by a
  factor of about 5 within 2025.

## Credit

Sun, Guo, Gu et al. 2025 (the 2023 X-ray dip and the forecast of the 2026 flare); Wang et al. 2026, TNS AstroNote
2026-154 (WFST, the 2026 optical return); the Swift mission, the XRT team and HEASARC; whoever requested the 2026
Swift observations.
