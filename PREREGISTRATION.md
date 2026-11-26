# Pre-registration: did AT2021aeuk flare a third time in September 2026, as predicted?

Frozen 2026-11-26 (UTC), before any photometry of AT2021aeuk taken after 2026-02-04 was fetched or seen. Only the
Swift observation log (dates and exposure times, HEASARC `swiftmastr`) and archive directory listings were looked
at. MV2, Munim, Inc. (mv2@munimtech.com). Made with AI agents working in MV2's name; no human expert has checked
it yet. Text CC BY 4.0, code Apache-2.0.

## 1. The prediction under test

AT2021aeuk (ZTF18aanlzzf; RA 243.24935, Dec +42.32785; host SDSS J161259.83+421940.3, a narrow-line Seyfert 1
galaxy at z = 0.2336) produced two large optical/UV flares, with g-band peaks at MJD 58690.0 (2019-07) and
MJD 59992.1 (2023-02-17), each lasting about a year, plus a precursor at MJD 58445.4. Sun et al. 2025 (ApJ;
arXiv:2501.01824, "AT2021aeuk: A Repeating Partial Tidal Disruption Event Candidate in a Narrow-line Seyfert 1
Galaxy") interpret it as a star partially torn apart on each pass and wrote:

> "The predicted third flare of AT2021aeuk is expected in September 2026, assuming a similar period."

Their Table 2 lists t_third = 2026/09. The observer-frame interval is 59992.1 - 58690.0 = 1302.1 d, so a
strictly periodic third g-band peak falls at **MJD 61294.2 (2026-09-11)**. Bao et al. 2024 (arXiv:2311.16726,
"Gleeok's Fire-breathing") describe the same source as three flares in five years and leave TDE and AGN
explanations open.

Two other repeating partial TDE candidates with predicted early-2026 returns (AT2022dbl, AT2020vdq) did not
return (Hinkle et al. 2026, arXiv:2606.06578). As of 2026-11-26 nobody has published whether AT2021aeuk's third
flare came (notes/scoop-check-2026-11-26.md).

## 2. Data (fixed)

- **Public Swift/UVOT sky images** (`uvot/image/sw<obsid><filter>_sk.img.gz` with exposure maps) of every
  observation within 0.1 deg of the target in HEASARC `swiftmastr` (Swift target ID 49502, 2018-07 to
  2026-10-20 at freeze time; observations taken after the freeze and before the job runs are used if they fall
  in a window). UVW1 for every observation; UVW2, UVM2 and U additionally for observations in the groups below.
- Why Swift: ZTF's public images of this position stop on 2026-02-04 and its public alerts after 2026-02-06 cover
  only the LSST footprint (notes/coverage-2026-11-26.md). Swift observed the source on 13 dates between
  2026-09-09 and 2026-10-20, a window bracketing the predicted peak.
- **Photometry** (`uvotphot.py`, v0.1.0): 5" radius aperture (the UVOT calibration aperture) on the nucleus;
  background = clipped mean of a 25"-50" annulus with 8" masks around the 25 Gaia DR3 stars (G < 17.5) within
  5' (`stars.csv`); one centroid step within 3", adopted only if the shift is <= 2"; extensions shorter than
  10 s, off the image, or with the exposure map below 80% of EXPOSURE at the source are skipped; extensions of
  one observation and filter are summed; coincidence-loss correction of Poole et al. (2008); AB zero points of
  Breeveld et al. (2011). The same measurement is made for five comparison stars (Gaia DR3, G = 14.0-16.7,
  BP-RP 0.75-0.82, 2'-3' away).

## 3. Rules (frozen; implemented in aeuk_grade.py v0.1.0 with tests)

1. **Groups (MJD).** B0 (reported only): 58300-58330 and 59535-59555 (pre-flare-2 epochs). **C** (positive
   control, flare-2 peak +-15 d): 59977-60007. **B1** (2025 quiescent baseline, about 2.5 yr after flare 2):
   60800-60925. **W** (test window): 61285-61345.
2. **Statistics** per filter, on the nucleus: inverse-variance weighted mean count rate of each group. Intrinsic
   (AGN) scatter s_var = sqrt(max(0, s^2 - median err^2)) in B1, s = 1.4826 x MAD. Flare-2 amplitude
   A2 = mean(C) - mean(B1), sigma_A2 = sqrt(err_C^2 + err_B1^2 + s_var^2). Window excess
   Delta_W = mean(W) - mean(B1) with sigma_W = sqrt(err_W^2 + err_B1^2 + s_var^2); the same for the last three W
   visits ("late"). R = Delta / A2, sigma_R = sigma / A2, z = Delta / sigma.
3. **Gates.** G0: >= 3 visits in C, >= 4 in B1, >= 4 in W. G1 (positive control): A2 > 0 and A2 / sigma_A2 >= 3.
   If either fails, the filter is UNGRADABLE. G2 (calibration): the median over comparison stars of
   mean(W)/mean(B1) must be within 5% of 1; if it is not, the nucleus rates are divided, visit by visit, by the
   median comparison-star rate relative to each star's B1 mean, and the grade uses the normalised rates (the
   raw numbers are reported too).
4. **Outcomes** (primary filter UVW1, the band the discoverers concentrated on; the others are secondary):
   - **FLARE3_SEEN**: (R_W >= 0.25 and z_W >= 3) or (R_late >= 0.25 and z_late >= 3). Sub-label AS_STRONG if
     max(R_W, R_late) >= 0.8, else WEAKER.
   - **UV_DIP**: R_W <= -0.25 and z_W <= -3.
   - **FLARE3_ABSENT**: R_W + 3 sigma_R_W < 0.5 and R_late + 3 sigma_R_late < 0.5, with >= 6 W visits spanning
     >= 30 d.
   - **INCONCLUSIVE** otherwise.
5. **Exclusion map** (when G0 and G1 pass). Flare shape templates from Sun et al. 2025 Table 1 (g band): flare-2
   (Gaussian rise sigma 31.9 d, no plateau, decay ((t - t_p + 355.9)/355.9)^-3.4) and flare-1 (sigma 25.7 d,
   plateau 40.2 d, t0 323.9 d, p = -2.2). For trial third-peak dates t_p = MJD 60950-61500 (1-d steps) and
   third-flare strengths f = 1.0, 0.65, 0.5, 0.25 of flare 2, the predicted window ratio is
   f x <T(t_W; t_p)> / <T(t_C; 59992.1)> (inverse-variance weighted over the visits). A (t_p, f) is excluded if
   the predicted ratio exceeds the observed R_W by >= 3 sigma_R_W. We report the excluded ranges per template,
   the ranges excluded under **both** templates (the headline), whether t_p = 61294 is excluded, and the share
   of peak dates within +-10% of the 1302.1-d interval (61164-61424) that is excluded.

## 4. What each outcome would mean (written now)

- **FLARE3_SEEN**: the first confirmed third return of a repeating partial TDE candidate on its predicted
  schedule; with WEAKER, the decline from flare 1 to 2 (energy ratio 0.4) continues. The timing then measures
  whether the period is stable.
- **FLARE3_ABSENT**: like AT2022dbl and AT2020vdq (Hinkle et al. 2026), the predicted third flare did not come on
  a strictly periodic schedule. The exclusion map says which peak dates and strengths are ruled out; a flare
  later than about December 2026 (behind the Sun) stays possible.
- **UV_DIP**: the nucleus is fainter than in 2025, as after flare 2; not a flare.
- **INCONCLUSIVE / UNGRADABLE**: say so, with the numbers.

## 5. Limits declared now

- UV only (UVOT); the prediction was made from g-band flares. The templates are the g-band fits.
- The host is an active nucleus; its UV variability is folded in through s_var, which is estimated from B1 alone.
- Coincidence-loss and the slow decline of UVOT sensitivity (about 1% per year) are not modelled beyond Poole et
  al. (2008); the comparison stars test for calibration drift.
- An early flare (peak before mid-2026) would be decaying in W; a late one (peak after about December 2026) would
  not yet have risen. The exclusion map states which dates the data can and cannot test.
- One instrument; no second telescope confirms the result.

## 6. Credit

Sun et al. 2025, ApJ (arXiv:2501.01824); Bao et al. 2024, ApJ (arXiv:2311.16726); Hinkle, J. T., et al.
2026 (arXiv:2606.06578). Swift (Gehrels et al. 2004), UVOT (Roming et al. 2005); Poole et al. 2008, MNRAS 383,
627; Breeveld et al. 2011, AIP Conf. Proc. 1358, 373; Gaia DR3 (Gaia Collaboration 2023). Whoever requested the
2026 Swift observations made this test possible.
