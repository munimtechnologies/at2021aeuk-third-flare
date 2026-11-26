# at2021aeuk-third-flare

**Did the repeating nuclear flare AT2021aeuk come back in 2026 as predicted, and did its X-ray dip come back
with it?**

AT2021aeuk, in the nucleus of a narrow-line Seyfert 1 galaxy at z = 0.234, flared in 2019 and again in early 2023,
1302 days apart. Sun et al. 2025 ([arXiv:2501.01824](https://arxiv.org/abs/2501.01824)) proposed a star on an
eccentric orbit being partly torn apart at each pass, and predicted a third flare in September 2026 (a strictly
periodic return peaks on MJD 61294, 2026-09-11). In 2023 the X-rays also made a "V-shaped" dip about 40 days after
the optical peak, which they tied to colliding debris streams.

**Update 2026-11-26:** the 2026 optical rebrightening was already reported by Wang et al. (TNS AstroNote
2026-154, WFST), cited in [Huang et al. 2026, arXiv:2609.08737](https://arxiv.org/abs/2609.08737)
([notes/scoop-check-2026-11-26b.md](notes/scoop-check-2026-11-26b.md)). Seeing the return first is theirs. This
repository adds what is still unpublished:

1. **UV test** ([PREREGISTRATION.md](PREREGISTRATION.md), frozen 2026-11-26): an independent Swift/UVOT
   measurement of the 2026 flare against the 2023 flare (positive control) and the 2025 baseline, with five
   comparison stars and an exclusion map of peak dates and strengths.
2. **X-ray dip test** ([AMENDMENT-2026-11-26-xray.md](AMENDMENT-2026-11-26-xray.md), frozen before any 2026 X-ray
   data were seen): does the 2023 X-ray dip repeat in the 2026 Swift/XRT data? The 2023 dip is the positive
   control.

Files:
- `aeuk_grade.py`, `uvotphot.py`, `job.py`, `test_aeuk_grade.py`: UV test (grader stdlib-only; photometry numpy +
  astropy).
- `xrt_grade.py`, `job_xrt.py`, `test_xrt_grade.py`: X-ray test (grader stdlib-only; event files read with astropy).
- `stars.csv`; `observations_2026-11-26.csv` (fallback copy of the Swift observation log); `notes/`.

**Status:** both tests pre-registered; their jobs are queued. Results will be committed unchanged to
`results/` with a GRADING.md.

Made with AI agents working in MV2's name (MV2, Munim, Inc., mv2@munimtech.com); no human expert has checked
it yet. Code Apache-2.0 (see LICENSE); text and results CC BY 4.0. Credit: Sun et al. 2025; Wang et al. 2026
(AstroNote 2026-154); Huang et al. 2026; Bao et al. 2024 ([arXiv:2311.16726](https://arxiv.org/abs/2311.16726));
Hinkle et al. 2026 ([arXiv:2606.06578](https://arxiv.org/abs/2606.06578)); the Swift mission and HEASARC.
