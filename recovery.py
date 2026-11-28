# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Frozen grader for the AT2021aeuk X-ray RECOVERY test (AMENDMENT-2026-11-28-xray-recovery.md), written
2026-11-28, before any Swift data after 2026-10-19 exist (the last XRT visit is MJD 61332.32).

Question: the X-rays went dark during the 2023 flare and again during the 2026 flare. In 2023 they came back
between 150.2 and 157.3 days after the optical peak. If the dark phase is tied to each pericentre passage, the
2026 X-rays should come back about 153.8 days after the 2026 peak (MJD 61294), i.e. near MJD 61447.8
(2027-02-11), and not long before or after.

Input: a per-visit table with the columns of results/xrt-v0.2.0/xrt_visits.csv (obsid, mjd, ns, nb, expo), made
by the unchanged job_xrt.py. Standard library only; reuses the counting and exact Mann-Whitney code of
xray_posthoc.py.

    python recovery.py results/<new run>/xrt_visits.csv
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import xray_posthoc as xp  # noqa: E402

VERSION = "0.1.0"

# Frozen constants -------------------------------------------------------------------------------------------
P_OPT_2023 = 59992.0            # 2023 optical/UV flare peak used throughout this repository
PERIOD = 1302.0                 # flare-1 to flare-2 separation (Sun et al. 2025)
P_OPT_2026 = P_OPT_2023 + PERIOD  # 61294.0, strictly periodic 2026 peak
LAST_DARK_2023 = 60142.19       # last 2023 visit still in the dark phase (rate 0.0022 counts/s)
FIRST_BRIGHT_2023 = 60149.32    # first 2023 visit back up (rate 0.0124 counts/s)
REC_OFFSET = 0.5 * ((LAST_DARK_2023 - P_OPT_2023) + (FIRST_BRIGHT_2023 - P_OPT_2023))  # 153.755 d
TOL = 30.0                      # days either side of the predicted recovery that are not graded
L_START_OFFSET = 51.0           # L starts 51 d after the peak (2026: MJD 61345, after the last graded 2026 visit)
R_SPAN = 92.0                   # length of the recovered window R
MIN_VISITS = 3                  # visits of >= 100 s (xp.MIN_EXPOSURE_S) needed to classify a window
MIN_EXPO_TOTAL = 3000.0         # seconds of XRT exposure needed to classify a window
P_MAX = 0.01                    # exact one-sided Mann-Whitney threshold
D_SPLIT = 0.4                   # pooled rate / 2025 baseline rate separating bright from dark
B1 = (60800.0, 60925.0)         # 2025 baseline (12 visits)
DARK_REF = (61285.0, 61345.0)   # 2026 dark visits (11 visits)
CX = (60002.0, 60062.0)         # 2023 dip (19 visits), control


def windows(peak=P_OPT_2026):
    tr = peak + REC_OFFSET
    return {"T_R": tr,
            "L": (peak + L_START_OFFSET, tr - TOL),
            "M": (tr - TOL, tr + TOL),
            "R": (tr + TOL, tr + TOL + R_SPAN)}


def select(visits, lo_hi):
    return [v for v in visits if lo_hi[0] <= v["mjd"] < lo_hi[1]]


def pooled(vs):
    ns = sum(v["ns"] for v in vs)
    nb = sum(v["nb"] for v in vs)
    t = sum(v["expo"] for v in vs)
    return {"n": len(vs), "expo": t, "rate": (ns - xp.A * nb) / t, "err": math.sqrt(ns + xp.A * xp.A * nb + 1.0) / t}


def classify(visits, lo_hi, b1_vs, dark_vs):
    vs = select(visits, lo_hi)
    out = {"lo": lo_hi[0], "hi": lo_hi[1], "n": len(vs), "expo": sum(v["expo"] for v in vs),
           "visits": [[v["mjd"], round(v["rate"], 6)] for v in vs]}
    if len(vs) < MIN_VISITS or out["expo"] < MIN_EXPO_TOTAL:
        out["state"] = "NO_DATA"
        return out
    pool = pooled(vs)
    d, s = xp.ratio_poisson(pool, pooled(b1_vs))
    rates = [v["rate"] for v in vs]
    u_b, p_b, _ = xp.mann_whitney_low([v["rate"] for v in dark_vs], rates)  # window brighter than 2026 dark
    u_d, p_d, _ = xp.mann_whitney_low(rates, [v["rate"] for v in b1_vs])    # window fainter than 2025 baseline
    out.update({"rate": pool["rate"], "rate_err": pool["err"], "D": d, "sigma_D": s,
                "U_brighter_than_dark": u_b, "p_brighter_than_dark": p_b,
                "U_fainter_than_B1": u_d, "p_fainter_than_B1": p_d})
    if p_b <= P_MAX and d >= D_SPLIT:
        out["state"] = "BRIGHT"
    elif p_d <= P_MAX and d < D_SPLIT:
        out["state"] = "DARK"
    else:
        out["state"] = "MIXED"
    return out


def decide(L, R, latest_mjd):
    if L["state"] == "BRIGHT":
        return "RECOVERED_EARLY"
    if R["state"] == "BRIGHT":
        return "RECOVERED_ON_SCHEDULE"
    if R["state"] == "DARK":
        return "STILL_DARK"
    if R["state"] == "MIXED":
        return "UNCLEAR"
    return "NOT_YET" if latest_mjd < R["hi"] else "NO_DATA"


def grade(visits, peak=P_OPT_2026):
    """visits: dicts with mjd, ns, nb, expo (and rate); visits shorter than 100 s must already be removed."""
    for v in visits:
        if "rate" not in v:
            v["rate"] = (v["ns"] - xp.A * v["nb"]) / v["expo"]
    b1_vs, dark_vs = select(visits, B1), select(visits, DARK_REF)
    res = {"version": VERSION, "peak": peak, "windows": windows(peak), "n_B1": len(b1_vs), "n_dark_ref": len(dark_vs)}
    # Gate G1: the 2023 dip must classify DARK under these rules.
    g1 = classify(visits, CX, b1_vs, dark_vs)
    # Gate G2: the same rules applied to the 2023 passage must find the 2023 recovery (R BRIGHT).
    w23 = windows(P_OPT_2023)
    g2 = classify(visits, w23["R"], b1_vs, dark_vs)
    res["G1_dip_2023"] = g1["state"]
    res["G2_recovery_2023"] = g2["state"]
    w = windows(peak)
    L = classify(visits, w["L"], b1_vs, dark_vs)
    M = classify(visits, w["M"], b1_vs, dark_vs)
    R = classify(visits, w["R"], b1_vs, dark_vs)
    res["L"], res["M"], res["R"] = L, M, R
    latest = max(v["mjd"] for v in visits)
    res["latest_visit_mjd"] = latest
    if len(b1_vs) < MIN_VISITS or len(dark_vs) < MIN_VISITS or g1["state"] != "DARK" or g2["state"] != "BRIGHT":
        res["outcome"] = "UNGRADABLE"
    else:
        res["outcome"] = decide(L, R, latest)
    if res["outcome"] == "RECOVERED_ON_SCHEDULE":
        res["strength"] = "STRONG" if L["state"] == "DARK" else "WEAK"
    return res


def main(argv):
    path = argv[1] if len(argv) > 1 else xp.find_visits()
    res = grade(xp.load_visits(path))
    json.dump(res, sys.stdout, indent=1, default=str)
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
