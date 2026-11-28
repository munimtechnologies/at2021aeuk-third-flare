# at2021aeuk-third-flare

**Did the repeating nuclear flare AT2021aeuk come back in 2026 as predicted, and did its X-ray dip come back
with it?**

AT2021aeuk, in the nucleus of a narrow-line Seyfert 1 galaxy at z = 0.234, flared in 2019 and again in early 2023,
1302 days apart. Sun et al. 2025 ([arXiv:2501.01824](https://arxiv.org/abs/2501.01824)) proposed a star on an
eccentric orbit being partly torn apart at each pass, and predicted a third flare in September 2026 (a strictly
periodic return peaks on MJD 61294, 2026-09-11). In 2023 the X-rays also made a "V-shaped" dip, anti-correlated
with the optical flare, which they tied to colliding debris streams.

**The 2026 optical rebrightening was first reported by Wang et al. (TNS AstroNote 2026-154, WFST)**, cited in
[Huang et al. 2026, arXiv:2609.08737](https://arxiv.org/abs/2609.08737) and in the review of
[Arcavi & Wevers 2026, arXiv:2609.33809](https://arxiv.org/abs/2609.33809)
([notes/scoop-check-2026-11-26b.md](notes/scoop-check-2026-11-26b.md)). Seeing the return first is theirs.

## Result 1 (graded 2026-11-27): FLARE3_SEEN, AS_STRONG, in every ultraviolet filter

The pre-registered Swift/UVOT test ([PREREGISTRATION.md](PREREGISTRATION.md), frozen 2026-11-26; graded in
[GRADING.md](GRADING.md); data in `results/uvot-v0.1.0/`) finds the nucleus 1.1 magnitudes brighter in UVW1
during 2026-09-08 to 2026-10-19 than in its 2025 baseline, an excess 2.90 +- 0.08 times the amplitude of the 2023
flare at its peak (36 sigma). UVW2 gives 2.39 +- 0.16 and UVM2 1.82 +- 0.17; five comparison stars were steady to
within 4%. The third flare came on the predicted schedule and, in the ultraviolet, came back stronger than the
second, not weaker as the flare-1 to flare-2 decline suggested.

## Result 1b (post hoc, 2026-11-27): the 2026 flare is redder than the 2023 flare

Not pre-registered ([notes/colour-2026-11-27.md](notes/colour-2026-11-27.md); `colour.py`, `test_colour.py`,
`results/colour-v0.1.0/`). All three colours of the flare excess are redder in 2026: UVW1/UVM2 rose from
1.23 +- 0.11 to 1.96 +- 0.13 (4.3 sigma), UVW1/UVW2 from 3.24 to 3.93 (1.4 sigma) and U/UVW1 from 1.65 to 2.82
(2.4 sigma, 2021 baseline). As single blackbodies at z = 0.2336 the colour temperatures fall from 11,500-16,900 K
(2023; Sun et al. fitted about 10^4 K) to 9,000-10,500 K (2026).

## Result 2 (2026-11-28): X-ray test X_UNGRADABLE as frozen; post hoc, the X-rays went dark again

[AMENDMENT-2026-11-26-xray.md](AMENDMENT-2026-11-26-xray.md) was frozen before any 2026 X-ray data were seen.
Graded in [GRADING-xray.md](GRADING-xray.md); job output unchanged in `results/xrt-v0.2.0/`.

- **Pre-registered verdict: X_UNGRADABLE.** The 2023 dip control reached only z = 2.73 (gate: 3), because the frozen
  error model added the full per-visit scatter of the 2025 baseline to every pooled ratio. That design mistake is
  ours and was not changed after the fact.
- **Post hoc** (`xray_posthoc.py`, `test_xray_posthoc.py`, `results/xrt-v0.2.0/xray_posthoc.csv`): all 11 Swift/XRT
  visits of 2026 are fainter than all 12 of 2025 (exact Mann-Whitney p = 7.4e-7), the pooled 2026 rate is
  0.065 +- 0.050 of the 2025 level (a 94% drop), and it matches the 2023 dip (ratio 1.4 +- 1.2). The X-ray/UV
  anti-correlation of 2023 repeated in 2026. Not a graded result; evidence to be checked.

## Open forecast (frozen 2026-11-28): the X-rays should come back near 2027-02-11

[AMENDMENT-2026-11-28-xray-recovery.md](AMENDMENT-2026-11-28-xray-recovery.md), frozen when the last Swift visit
was 2026-10-19 and no later data existed. In 2023 the X-rays returned 150.2-157.3 days after the optical peak. If
the dark phase is locked to each passage, the 2026 X-rays return near MJD 61447.8 (2027-02-11): dark through
2027-01-12, bright from 2027-03-13 to 2027-06-13. Graded once, on or after 2027-06-14, by `recovery.py` v0.1.0
(`test_recovery.py`; windows and dates in `results/recovery-v0.1.0/forecast.json`). Outcomes: RECOVERED_EARLY,
RECOVERED_ON_SCHEDULE (STRONG/WEAK), STILL_DARK, UNCLEAR, NO_DATA. State at freezing: NOT_YET.

## Files

- `aeuk_grade.py`, `uvotphot.py`, `job.py`, `test_aeuk_grade.py`: UV test (grader stdlib-only; photometry numpy +
  astropy). `results/uvot-v0.1.0/`: `results.json` (all statistics), `lightcurve_target.csv` (every visit, every
  filter), `photometry.csv` (nucleus and comparison stars), `group_means.csv` (table checked by
  `test_group_means.py`), `exclusion_uvw1.csv`, `fetch_log.json`, `stdout.txt`.
- `colour.py`, `test_colour.py`, `results/colour-v0.1.0/` (`colour.csv`, `colour_summary.csv`): post-hoc colours
  and blackbody temperatures, standard library only.
- `xrt_grade.py`, `job_xrt.py`, `test_xrt_grade.py`: X-ray test (grader stdlib-only; event files read with astropy).
  `results/xrt-v0.2.0/`: `xrt_results.json`, `xrt_visits.csv` (every visit), `xrt_summary.md`, `xrt_fetch_log.json`,
  `stdout.txt`; `xray_posthoc.csv` (post hoc, from `xray_posthoc.py`, checked by `test_xray_posthoc.py`).
- `recovery.py`, `test_recovery.py`, `results/recovery-v0.1.0/forecast.json`: frozen X-ray recovery forecast.
- `stars.csv`; `observations_2026-11-26.csv` (fallback copy of the Swift observation log); `notes/`.

Made with AI agents working in MV2's name (MV2, Munim, Inc., mv2@munimtech.com); no human expert has checked
it yet. Code Apache-2.0 (see LICENSE); text and results CC BY 4.0. Credit: Sun et al. 2025; Wang et al. 2026
(AstroNote 2026-154); Huang et al. 2026; Arcavi & Wevers 2026; Bao et al. 2024
([arXiv:2311.16726](https://arxiv.org/abs/2311.16726)); Hinkle et al. 2026
([arXiv:2606.06578](https://arxiv.org/abs/2606.06578)); the Swift mission and HEASARC, and whoever requested the
2026 Swift observations.
