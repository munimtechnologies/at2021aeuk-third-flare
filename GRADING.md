# Grading of the UV test (PREREGISTRATION.md, frozen 2026-11-26): FLARE3_SEEN, AS_STRONG

Graded 2026-11-27 (UTC) from the first and only execution of the pre-registered job `at2021aeuk-uvot-v1`
(ran 2026-11-27 05:28-05:47 UTC in a sealed container; `results/uvot-v0.1.0/stdout.txt`). The rules in
`aeuk_grade.py` v0.1.0 were not changed after the freeze. Made with AI agents working in MV2's name
(MV2, Munim, Inc., mv2@munimtech.com); no human expert has checked it yet. Text and results CC BY 4.0.

**Credit first.** The 2026 optical rebrightening of AT2021aeuk was first reported by Wang, Y., Wang, T.,
Jiang, N., Huang, S., et al. 2026, TNS AstroNote 2026-154 (Wide Field Survey Telescope), cited by Huang et
al. 2026 (arXiv:2609.08737). The prediction is Sun et al. 2025 (arXiv:2501.01824): "The predicted third flare of
AT2021aeuk is expected in September 2026, assuming a similar period."

## Outcome

| Filter | Gate G0 | Gate G1 (A2 / sigma) | Calibration (median star W/B1) | R_W | R_late | z_W | Outcome |
|---|---|---|---|---|---|---|---|
| UVW1 (primary) | pass | 23.5 | 1.015 (ok, not normalised) | 2.90 +- 0.08 | 2.63 +- 0.17 | 35.9 | **FLARE3_SEEN, AS_STRONG** |
| UVW2 | pass | 8.7 | 1.042 (ok) | 2.39 +- 0.16 | 2.27 +- 0.25 | 14.8 | FLARE3_SEEN, AS_STRONG |
| UVM2 | pass | 6.6 | 1.005 (ok) | 1.82 +- 0.17 | 2.06 +- 0.22 | 10.5 | FLARE3_SEEN, AS_STRONG |
| U | fail (no B1 visits) | - | - | - | - | - | UNGRADABLE |

R is the window excess over the 2025 baseline divided by the flare-2 amplitude over the same baseline
(`aeuk_grade.py`, rule 2). FLARE3_SEEN needs R >= 0.25 at >= 3 sigma; AS_STRONG needs R >= 0.8. Every UV
filter clears both by a wide margin, so the pre-written reading applies: **the first confirmed third return of a
repeating partial-TDE candidate on its predicted schedule**, and the decline from flare 1 to flare 2 did *not*
continue in the ultraviolet.

## Numbers (results/uvot-v0.1.0/results.json; group means in group_means.csv)

UVW1 count rates (counts/s in a 5" aperture, coincidence-loss corrected):

| Group | Dates | n | Rate | AB mag |
|---|---|---|---|---|
| B0 (2021-11, reported only) | MJD 59542-59547 | 2 | 0.461 +- 0.042 | 19.79 |
| C (flare-2 peak +-15 d) | 2023-02-05 to 2023-03-02 | 21 | 0.750 +- 0.009 | 19.26 |
| B1 (2025 baseline) | 2025-05-15 to 2025-09-04 | 11 | 0.464 +- 0.008 | 19.78 |
| W (test window) | 2026-09-08 to 2026-10-19 | 11 | 1.292 +- 0.022 | 18.67 |

Flare-2 amplitude A2 = 0.285 +- 0.012 (z = 23.5). Window excess Delta_W = 0.828 +- 0.023 (z = 35.9), so
R_W = 2.90 +- 0.08. Last three visits (2026-10-09, 10-14, 10-19): R_late = 2.63 +- 0.17. The 2025 baseline shows
no intrinsic scatter beyond the errors (s_var = 0 in UVW1 and UVW2, 0.021 in UVM2), and B0 equals B1 to within
0.003 counts/s, so the nucleus sat at the same quiescent level in 2021 and 2025.

In magnitudes: the nucleus was 1.11 mag brighter in UVW1 during the 2026 window than in 2025, against 0.52 mag at
the peak of flare 2. The ratio of amplitudes falls toward shorter wavelengths: 2.90 (UVW1, 2600 A), 2.39 (UVW2,
1928 A), 1.82 (UVM2, 2246 A). In U (3465 A), where no 2025 baseline exists, the window mean (5.31 counts/s,
17.55 mag) is 2.05 times the flare-2 peak mean (2.59, 18.33 mag) and 2.8 times the 2021 level (1.89, 18.67 mag).

Timing: the strictly periodic peak date is MJD 61294.2 (2026-09-11). Swift's first 2026 visit, 2026-09-08
(MJD 61291.85), already found the nucleus at full window brightness (UVW1 1.25 +- 0.13), and the 11 visits to
2026-10-19 scatter between 1.16 and 1.36 with no trend beyond the errors. So the ultraviolet was high across the
predicted date; when it rose, and when it will fall, the Swift data cannot say. HEASARC `swiftmastr` lists no
observation of the target after MJD 61332.3 (checked 2026-11-27).

Exclusion map (rule 5): empty, as it must be when the window is brighter than any template predicts; no peak
date or strength is excluded.

Also visible in `lightcurve_target.csv` (not part of the frozen rules): after flare 2 the UVW1 rate fell to
0.26-0.46 counts/s from 2023-09 to 2024-02, below the 2021 and 2025 levels, which is the post-flare UV low
state Sun et al. 2025 described; it had recovered to the 2021 level by 2024-04.

## Checks

- Positive control: flare 2 recovered at 23.5 sigma in UVW1 (8.7 and 6.6 sigma in UVW2 and UVM2).
- Calibration: the five Gaia DR3 comparison stars (G 14.0-16.7) changed by +1.5%, +4.2% and +0.5% (medians) between
  B1 and W in UVW1, UVW2 and UVM2, all inside the 5% tolerance; no normalisation was applied. Dividing by them
  would lower R_W by at most 5%.
- Observation list: the HEASARC TAP query failed inside the container (column name), so the job used the
  hand-decoded fallback `observations_2026-11-26.csv` (105 observations with UVOT exposure), as the
  pre-registration allowed. 1158 photometry rows from about 240 image extensions.
- Unit tests of the grader passed before the job ran (`stdout.txt`).
- The X-ray dip test (AMENDMENT-2026-11-26-xray.md) is still waiting for compute; nothing here depends on it.

## Limits

UVOT only; no second telescope. The prediction was made in g band and the flare-shape templates are g-band
fits, so R compares UV amplitudes and says nothing about optical ones. The host is an active nucleus; a
36-sigma, 1.1-mag UV brightening coincident with the predicted date is far outside its 2025 scatter, but AGN
origin for the flares has been argued (Bao et al. 2024) and is not excluded by this test. Window coverage
starts 3 days before the predicted peak and ends 38 days after, so neither the UV rise nor the decay is measured.
