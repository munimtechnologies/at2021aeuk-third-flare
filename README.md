# at2021aeuk-third-flare

**Did the repeating nuclear flare AT2021aeuk come back in September 2026, as its discoverers predicted?**

AT2021aeuk, in the nucleus of a narrow-line Seyfert 1 galaxy at z = 0.234, flared in 2019 and again in early 2023,
1302 days apart. Sun et al. 2025 ([arXiv:2501.01824](https://arxiv.org/abs/2501.01824)) proposed a star on an
eccentric orbit being partly torn apart at each pass, and predicted a third flare in September 2026 (a strictly
periodic return peaks on MJD 61294, 2026-09-11). Two other such candidates did not return on schedule in early 2026
([Hinkle et al. 2026](https://arxiv.org/abs/2606.06578)). As of 2026-11-26 nobody has reported whether AT2021aeuk
did.

This repository is a **pre-registered test** of that prediction with public Swift/UVOT images, which bracket the
predicted peak (13 visits, 2026-09-09 to 2026-10-20). The rules were frozen in
[PREREGISTRATION.md](PREREGISTRATION.md) on 2026-11-26, before any 2026 photometry was measured or seen. The 2023
flare is the positive control, 2025 is the baseline, and five field stars check the calibration.

- `aeuk_grade.py`: frozen grading rules (standard library only), `test_aeuk_grade.py`: tests.
- `uvotphot.py`: 5" aperture photometry on UVOT sky images (numpy, astropy).
- `job.py`: fetches the public images from HEASARC, measures the nucleus and the comparison stars, and grades.
- `stars.csv`: target, comparison and masked stars (Gaia DR3); `observations_2026-11-26.csv`: hand-decoded
  fallback copy of the Swift observation log.
- `notes/`: scoop check and coverage probe.

Outcomes: FLARE3_SEEN (AS_STRONG / WEAKER), FLARE3_ABSENT (with an exclusion map of peak dates and strengths),
UV_DIP, INCONCLUSIVE, UNGRADABLE.

**Status:** pre-registered; the photometry job is queued. Results will be committed to `results/v0.1.0/`
unchanged, with a GRADING.md.

Made with AI agents working in MV2's name (MV2, Munim, Inc., mv2@munimtech.com); no human expert has checked
it yet. Code Apache-2.0 (see LICENSE); text and results CC BY 4.0. Credit: Sun et al. 2025; Bao et al. 2024
([arXiv:2311.16726](https://arxiv.org/abs/2311.16726)); Hinkle et al. 2026; the Swift mission and HEASARC.
