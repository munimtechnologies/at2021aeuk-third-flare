# Amendment 2026-11-26: does the X-ray dip come back with the third flare?

Frozen 2026-11-26 (UTC), before any Swift/XRT data of AT2021aeuk taken after 2025 were downloaded, measured or
seen (only the observation log and one archive directory listing, file names and sizes). Added after learning
that the 2026 optical rebrightening was already reported by Wang et al. (TNS AstroNote 2026-154, WFST;
notes/scoop-check-2026-11-26b.md). The UVOT test in PREREGISTRATION.md is unchanged and still runs. MV2,
Munim, Inc. Made with AI agents working in MV2's name; no human expert has checked it yet.

## 1. The prediction

Sun et al. 2025 (ApJ 982, 150; arXiv:2501.01824) found that during flare 2 the Swift/XRT 0.3-10 keV light curve
made a "V-shaped" dip, strongly anti-correlated with the UV/optical (ICCF r_max ~ -0.8), with the optical flare
leading the X-ray dip by 39.9 (+15.2/-15.0) days and recovery to the pre-flare level within 150 days. They
explain the dip with debris-stream collisions in a partial tidal disruption. If that mechanism is a property of
each passage, flare 3 should bring the dip back: with an optical peak near the strictly periodic date
(MJD 61294), the X-ray minimum falls near MJD 61334 (2026-10-21), at the end of the 2026 Swift visits
(MJD 61291.9-61332.3). Nobody has published the 2026 X-ray light curve (scoop check b).

## 2. Data and measurement (job_xrt.py, xrt_grade.py v0.2.0, tested)

- Every Swift observation within 0.1 deg in HEASARC `swiftmastr` with XRT exposure; cleaned photon-counting
  event files `xrt/event/sw<obsid>xpcw?po_cl.evt.gz` (windowed-timing data are not used).
- Source: circle of 20 XRT pixels (47") on RA 243.24935, Dec +42.32785; background: annulus 50-60 pixels; both
  as in Sun et al. 2025. Energy 0.3-10 keV (PI 30-1000). Sky pixel from the event-column TAN WCS. Exposure: the
  EVENTS header EXPOSURE. Visits under 100 s are dropped. No PSF, vignetting or pile-up correction: every rule
  below is a ratio of the same source in the same aperture.
- Per group, pooled net rate = sum(N_src - a N_bkg) / sum(T), a = 400/1100, error sqrt(N_src + a^2 N_bkg + 1)/T.

## 3. Rules (frozen)

1. **Groups (MJD):** B1 = 60800-60925 (2025 baseline, same as the UV test); **CX** = 60002-60062 (positive
   control: flare-2 optical peak 59992.1 + 39.9 d lag, +-30 d); **WA** = 61285-61315 and **WB** = 61315-61345
   (2026 window, early and late halves).
2. D = rate(group) / rate(B1). Its error adds the group error, the B1 error and the B1 intrinsic scatter
   s_var = sqrt(max(0, s^2 - median err^2)), s = 1.4826 MAD of the B1 per-visit rates.
3. **Gates:** G0X: >= 4 visits in B1 and >= 3 in CX, and a positive B1 net rate. G1X (control): the flare-2 dip
   is recovered, depth_C = 1 - D_CX > 0 at >= 3 sigma. If either fails: **X_UNGRADABLE**. A W half needs >= 3
   visits to be graded.
4. **Outcomes:**
   - **X_DIP_SEEN**: in WA or WB, 1 - D >= depth_C / 2 and (1 - D)/sigma >= 3.
   - **X_RISE** (if no dip): in WA or WB, D - 1 >= 0.5 at >= 3 sigma.
   - **X_NO_DIP**: both halves graded and in each D - 3 sigma > 1 - depth_C / 2 (a dip half as deep as in 2023
     is excluded).
   - **X_INCONCLUSIVE** otherwise.

## 4. What each outcome means (written now)

- X_DIP_SEEN with the UV flare seen: the anti-correlated X-ray dip repeats on a second passage (as far
  as our searches show, no repeat of this signature has been reported in any repeating nuclear transient), and support for a mechanism tied to each
  pericentre passage.
- X_NO_DIP with the UV flare seen: the 2023 dip was not a fixed property of each passage; either the dip is
  later than 2026-10-20 (if the optical peak was later than about 2026-09-10, the data stop before the expected
  minimum: the UVOT timing will tell), or the stream-collision picture needs another ingredient.
- X_RISE: X-rays brightened instead, which neither the 2023 behaviour nor the stream-collision picture predicts.
- The timing caveat is real: the 2026 visits end about 38 days after the strictly periodic optical peak, so a
  dip lagging by the full 39.9 d would be only starting in WB. X_INCONCLUSIVE is a likely honest outcome.

## 5. Credit

Sun et al. 2025 (the dip and the lag); Wang et al. 2026, TNS AstroNote 2026-154 (the 2026 optical
rebrightening, WFST); Huang et al. 2026 (arXiv:2609.08737); Bao et al. 2024 (arXiv:2311.16726); Swift/XRT
(Burrows et al. 2005) and HEASARC. The 2026 Swift observations were requested by others; their data are public.
