# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Frozen grading rules for the AT2021aeuk third-flare test (PREREGISTRATION.md, 2026-11-26).

Input: per-observation Swift/UVOT aperture photometry rows (see job.py / uvotphot.py), as dicts with
keys obsid, mjd, filter, star, rate, rate_err, ok. Standard library only.
"""
import math

VERSION = "0.1.0"
TARGET_NAME = "AT2021aeuk"

# ---------------------------------------------------------------- frozen numbers (PREREGISTRATION.md section 3)
T_PEAK1 = 58690.0          # MJD, g-band peak of flare 1 (Sun et al. 2025, Table 1)
T_PEAK2 = 59992.1          # MJD, g-band peak of flare 2 (2023-02-17)
INTERVAL = T_PEAK2 - T_PEAK1          # 1302.1 d, observer frame
T_PRED3 = T_PEAK2 + INTERVAL          # 61294.2 = 2026-09-11, "expected in September 2026"

GROUPS = {
    "B0": [(58300.0, 58330.0), (59535.0, 59555.0)],   # pre-flare-2 epochs (reported only)
    "C": [(59977.0, 60007.0)],                        # flare-2 peak +-15 d (positive control)
    "B1": [(60800.0, 60925.0)],                       # 2025 quiescent baseline
    "W": [(61285.0, 61345.0)],                        # 2026 test window
}
PRIMARY = "UVW1"
FILTERS = ("UVW1", "UVW2", "UVM2", "U")
MIN_N = {"C": 3, "B1": 4, "W": 4}

Z_GATE = 3.0         # G1: flare-2 amplitude must be >= 3 sigma
Z_SEEN = 3.0
R_SEEN = 0.25        # excess >= 25% of the flare-2 amplitude
R_STRONG = 0.8       # SEEN sub-label: AS_STRONG if R >= 0.8, else WEAKER
R_ABSENT_UP = 0.5    # ABSENT: R + 3 sigma_R < 0.5 (full window and last 3 visits)
K_UP = 3.0
N_W_ABSENT = 6
SPAN_W_ABSENT = 30.0
LATE_N = 3
CAL_TOL = 0.05       # G2: median comparison-star W/B1 ratio within 5% of 1
K_EXCL = 3.0         # exclusion map: predicted R - observed R >= 3 sigma_R

TEMPLATES = {
    # Sun et al. 2025, Table 1 (g band): Gaussian rise sigma, plateau, power-law decay ((t-tp-plat+t0)/t0)^p
    "flare2": {"sigma": 31.9, "plateau": 0.0, "t0": 355.9, "p": -3.4},
    "flare1": {"sigma": 25.7, "plateau": 40.2, "t0": 323.9, "p": -2.2},
}
SCAN = (60950, 61500)
FRACTIONS = (1.0, 0.65, 0.5, 0.25)
PERIOD_PM = 0.10


# ---------------------------------------------------------------- helpers
def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return None
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def _ok(r):
    ok = r.get("ok", True)
    if isinstance(ok, str):
        ok = ok.strip().lower() in ("1", "true", "yes")
    if not ok:
        return False
    try:
        e = float(r["rate_err"])
        v = float(r["rate"])
    except (TypeError, ValueError, KeyError):
        return False
    return e > 0 and math.isfinite(e) and math.isfinite(v)


def in_group(mjd, name):
    return any(lo <= mjd <= hi for lo, hi in GROUPS[name])


def select(rows, star, filt, group):
    sel = [r for r in rows if r["star"] == star and r["filter"] == filt and _ok(r)
           and in_group(float(r["mjd"]), group)]
    return sorted(sel, key=lambda r: float(r["mjd"]))


def wmean(sel):
    if not sel:
        return None
    w = [1.0 / (float(r["rate_err"]) ** 2) for r in sel]
    sw = sum(w)
    return {"mean": sum(wi * float(r["rate"]) for wi, r in zip(w, sel)) / sw,
            "err": 1.0 / math.sqrt(sw), "n": len(sel),
            "mjd_first": float(sel[0]["mjd"]), "mjd_last": float(sel[-1]["mjd"])}


def intrinsic_sd(sel):
    """Extra (source) scatter in a group: sqrt(max(0, s^2 - median err^2)), s = 1.4826 MAD."""
    if len(sel) < 4:
        return 0.0
    rates = [float(r["rate"]) for r in sel]
    m = median(rates)
    s = 1.4826 * median([abs(x - m) for x in rates])
    mv = median([float(r["rate_err"]) ** 2 for r in sel])
    return math.sqrt(max(0.0, s * s - mv))


def template(t, tp, tpl):
    if t < tp:
        return math.exp(-0.5 * ((t - tp) / tpl["sigma"]) ** 2)
    if t <= tp + tpl["plateau"]:
        return 1.0
    return ((t - tp - tpl["plateau"] + tpl["t0"]) / tpl["t0"]) ** tpl["p"]


def wtemplate(sel, tp, tpl):
    w = [1.0 / (float(r["rate_err"]) ** 2) for r in sel]
    sw = sum(w)
    return sum(wi * template(float(r["mjd"]), tp, tpl) for wi, r in zip(w, sel)) / sw


def ranges(ints):
    out = []
    for x in sorted(ints):
        if out and x == out[-1][1] + 1:
            out[-1][1] = x
        else:
            out.append([x, x])
    return out


# ---------------------------------------------------------------- analysis
def analyse_filter(rows, star, filt):
    g = {k: select(rows, star, filt, k) for k in GROUPS}
    m = {k: wmean(v) for k, v in g.items()}
    res = {"filter": filt, "star": star, "groups": m}
    if not (m["C"] and m["B1"] and m["W"]) or any(m[k]["n"] < MIN_N[k] for k in MIN_N):
        res["gate_g0"] = False
        return res, g
    res["gate_g0"] = True
    s_var = intrinsic_sd(g["B1"])
    b = m["B1"]["mean"]
    a2 = m["C"]["mean"] - b
    s_a2 = math.sqrt(m["C"]["err"] ** 2 + m["B1"]["err"] ** 2 + s_var ** 2)
    late = wmean(g["W"][-LATE_N:])
    d_w = m["W"]["mean"] - b
    s_w = math.sqrt(m["W"]["err"] ** 2 + m["B1"]["err"] ** 2 + s_var ** 2)
    d_l = late["mean"] - b
    s_l = math.sqrt(late["err"] ** 2 + m["B1"]["err"] ** 2 + s_var ** 2)
    res.update({
        "baseline_B1": b, "intrinsic_sd_B1": s_var,
        "A2": a2, "sigma_A2": s_a2, "z_A2": (a2 / s_a2) if s_a2 > 0 else None,
        "gate_g1": bool(a2 > 0 and s_a2 > 0 and a2 / s_a2 >= Z_GATE),
        "delta_W": d_w, "sigma_W": s_w, "z_W": (d_w / s_w) if s_w > 0 else None,
        "delta_late": d_l, "sigma_late": s_l, "z_late": (d_l / s_l) if s_l > 0 else None,
        "late_mjds": [float(r["mjd"]) for r in g["W"][-LATE_N:]],
        "n_W": m["W"]["n"], "span_W": m["W"]["mjd_last"] - m["W"]["mjd_first"],
    })
    if a2 > 0:
        res.update({"R_W": d_w / a2, "sigma_R_W": s_w / a2,
                    "R_late": d_l / a2, "sigma_R_late": s_l / a2})
    if m["B0"]:
        res["B0_minus_B1"] = m["B0"]["mean"] - b
    return res, g


def classify(a):
    if not a.get("gate_g0"):
        return "UNGRADABLE"
    if not a.get("gate_g1"):
        return "UNGRADABLE"
    r, sr, z = a["R_W"], a["sigma_R_W"], a["z_W"]
    rl, srl, zl = a["R_late"], a["sigma_R_late"], a["z_late"]
    if (r >= R_SEEN and z >= Z_SEEN) or (rl >= R_SEEN and zl >= Z_SEEN):
        return "FLARE3_SEEN"
    if r <= -R_SEEN and z <= -Z_SEEN:
        return "UV_DIP"
    if (r + K_UP * sr < R_ABSENT_UP and rl + K_UP * srl < R_ABSENT_UP
            and a["n_W"] >= N_W_ABSENT and a["span_W"] >= SPAN_W_ABSENT):
        return "FLARE3_ABSENT"
    return "INCONCLUSIVE"


def strength(a):
    return "AS_STRONG" if max(a["R_W"], a["R_late"]) >= R_STRONG else "WEAKER"


def predicted_r(g, tp, tpl, frac):
    return frac * wtemplate(g["W"], tp, tpl) / wtemplate(g["C"], T_PEAK2, tpl)


def exclusion(a, g, tpl):
    r, sr = a["R_W"], a["sigma_R_W"]
    lo_p = T_PEAK2 + (1.0 - PERIOD_PM) * INTERVAL
    hi_p = T_PEAK2 + (1.0 + PERIOD_PM) * INTERVAL
    pm = [tp for tp in range(SCAN[0], SCAN[1] + 1) if lo_p <= tp <= hi_p]
    out = {}
    for f in FRACTIONS:
        exc = {tp for tp in range(SCAN[0], SCAN[1] + 1)
               if predicted_r(g, tp, tpl, f) - r >= K_EXCL * sr}
        out[str(f)] = {
            "excluded": exc,
            "excluded_ranges": ranges(exc),
            "pred_date_excluded": int(round(T_PRED3)) in exc,
            "period_pm10_fraction_excluded": (sum(1 for tp in pm if tp in exc) / len(pm)) if pm else None,
        }
    return out


def exclusion_table(a, g):
    """Rows (tp, template, fraction, predicted_R, excluded) for the chart CSV."""
    rows = []
    for name, tpl in TEMPLATES.items():
        for f in FRACTIONS:
            for tp in range(SCAN[0], SCAN[1] + 1):
                p = predicted_r(g, tp, tpl, f)
                rows.append((tp, name, f, p, int(p - a["R_W"] >= K_EXCL * a["sigma_R_W"])))
    return rows


def calibration(rows, comps, filt):
    per = {}
    for c in comps:
        b = wmean(select(rows, c, filt, "B1"))
        w = wmean(select(rows, c, filt, "W"))
        if b and w and b["mean"] > 0:
            per[c] = w["mean"] / b["mean"]
    if len(per) < 2:
        return {"ok": None, "median_ratio": None, "per_star": per}
    med = median(list(per.values()))
    return {"ok": abs(med - 1.0) <= CAL_TOL, "median_ratio": med, "per_star": per}


def normalise(rows, comps, filt):
    ref = {c: wmean(select(rows, c, filt, "B1")) for c in comps}
    by_obs = {}
    for r in rows:
        if r["filter"] == filt and r["star"] in comps and _ok(r):
            rf = ref.get(r["star"])
            if rf and rf["mean"] > 0:
                by_obs.setdefault(r["obsid"], []).append(float(r["rate"]) / rf["mean"])
    out = []
    for r in rows:
        if r["filter"] == filt and r["star"] == TARGET_NAME and _ok(r):
            fs = by_obs.get(r["obsid"])
            if not fs:
                continue
            k = median(fs)
            if not k or k <= 0:
                continue
            rr = dict(r)
            rr["rate"] = float(r["rate"]) / k
            rr["rate_err"] = float(r["rate_err"]) / k
            out.append(rr)
    return out


def grade_filter(rows, comps, filt):
    a, g = analyse_filter(rows, TARGET_NAME, filt)
    cal = calibration(rows, comps, filt)
    a["calibration"] = cal
    a["normalised"] = False
    if cal["ok"] is False:
        raw = {k: a.get(k) for k in ("A2", "R_W", "z_W", "R_late", "z_late")}
        a, g = analyse_filter(normalise(rows, comps, filt), TARGET_NAME, filt)
        a["calibration"] = cal
        a["normalised"] = True
        a["raw_before_normalising"] = raw
    a["outcome"] = classify(a)
    if a["outcome"] == "FLARE3_SEEN":
        a["strength"] = strength(a)
    if a.get("gate_g0") and a.get("gate_g1"):
        ex = {name: exclusion(a, g, tpl) for name, tpl in TEMPLATES.items()}
        both = {}
        for f in FRACTIONS:
            s = ex["flare2"][str(f)]["excluded"] & ex["flare1"][str(f)]["excluded"]
            both[str(f)] = {"excluded_ranges": ranges(s),
                            "pred_date_excluded": int(round(T_PRED3)) in s}
        for name in ex:
            for f in ex[name]:
                del ex[name][f]["excluded"]
        a["exclusion"] = ex
        a["exclusion_both_templates"] = both
    return a, g


def grade(rows):
    comps = sorted({r["star"] for r in rows if r["star"] != TARGET_NAME})
    out = {"version": VERSION, "target": TARGET_NAME,
           "prediction": {"t_peak1": T_PEAK1, "t_peak2": T_PEAK2, "interval_d": INTERVAL,
                          "t_pred3": T_PRED3},
           "comparison_stars": comps, "filters": {}}
    for filt in FILTERS:
        a, _ = grade_filter(rows, comps, filt)
        out["filters"][filt] = a
    p = out["filters"][PRIMARY]
    out["outcome"] = p["outcome"]
    if "strength" in p:
        out["strength"] = p["strength"]
    out["secondary_outcomes"] = {f: out["filters"][f]["outcome"] for f in FILTERS if f != PRIMARY}
    return out
