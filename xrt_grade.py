# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Frozen rules (AMENDMENT-2026-11-26-xray.md) for the AT2021aeuk X-ray dip test.

Pure standard library so the rules can be unit-tested anywhere. The job (job_xrt.py) supplies per-visit
source and background counts measured from public Swift/XRT photon-counting event files.
"""
import math

VERSION = "0.2.0"

# Groups (MJD, inclusive start, exclusive end)
GROUPS = {
    "B1": (60800.0, 60925.0),   # 2025 quiescent baseline (same as the UV test)
    "CX": (60002.0, 60062.0),   # flare-2 X-ray dip control: optical peak 59992.1 + 39.9 d lag, +-30 d
    "WA": (61285.0, 61315.0),   # test window, early half
    "WB": (61315.0, 61345.0),   # test window, late half (about 40 d after the predicted optical peak)
}
SRC_RADIUS_PX = 20.0      # XRT pixel 2.357 arcsec -> 47 arcsec (as in Sun et al. 2025)
BKG_INNER_PX = 50.0
BKG_OUTER_PX = 60.0
PI_MIN, PI_MAX = 30, 1000  # 0.3-10 keV
MIN_VISITS = {"B1": 4, "CX": 3, "WA": 3, "WB": 3}
MIN_EXPOSURE_S = 100.0


def in_group(mjd, key):
    lo, hi = GROUPS[key]
    return lo <= mjd < hi


def tan_project(ra, dec, ra0, dec0):
    """Gnomonic projection of (ra, dec) about (ra0, dec0); returns (xi, eta) in degrees."""
    r, d, r0, d0 = map(math.radians, (ra, dec, ra0, dec0))
    cos_c = math.sin(d0) * math.sin(d) + math.cos(d0) * math.cos(d) * math.cos(r - r0)
    xi = math.cos(d) * math.sin(r - r0) / cos_c
    eta = (math.cos(d0) * math.sin(d) - math.sin(d0) * math.cos(d) * math.cos(r - r0)) / cos_c
    return math.degrees(xi), math.degrees(eta)


def sky_to_pixel(ra, dec, wcs):
    """wcs: dict with crval1, crval2, crpix1, crpix2, cdelt1, cdelt2 (event-column TAN WCS)."""
    xi, eta = tan_project(ra, dec, wcs["crval1"], wcs["crval2"])
    return wcs["crpix1"] + xi / wcs["cdelt1"], wcs["crpix2"] + eta / wcs["cdelt2"]


def count_regions(xs, ys, pis, x0, y0):
    """Counts in the source circle and background annulus (0.3-10 keV)."""
    ns = nb = 0
    r2s, r2i, r2o = SRC_RADIUS_PX ** 2, BKG_INNER_PX ** 2, BKG_OUTER_PX ** 2
    for x, y, p in zip(xs, ys, pis):
        if p < PI_MIN or p > PI_MAX:
            continue
        d2 = (x - x0) ** 2 + (y - y0) ** 2
        if d2 <= r2s:
            ns += 1
        elif r2i <= d2 <= r2o:
            nb += 1
    return ns, nb


def area_ratio():
    return SRC_RADIUS_PX ** 2 / (BKG_OUTER_PX ** 2 - BKG_INNER_PX ** 2)


def visit_rate(ns, nb, expo, a=None):
    """Net rate and 1-sigma error for one visit (Poisson, +1 count floor in the variance)."""
    a = area_ratio() if a is None else a
    if expo <= 0:
        return float("nan"), float("nan")
    net = (ns - a * nb) / expo
    err = math.sqrt(ns + a * a * nb + 1.0) / expo
    return net, err


def _median(v):
    s = sorted(v)
    n = len(s)
    if n == 0:
        return float("nan")
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def group_stats(visits, key, a=None):
    """Pooled net rate of a group: sum(ns - a nb) / sum(expo)."""
    a = area_ratio() if a is None else a
    vs = [v for v in visits if in_group(v["mjd"], key) and v["expo"] >= MIN_EXPOSURE_S]
    if not vs:
        return {"n": 0}
    ns = sum(v["ns"] for v in vs)
    nb = sum(v["nb"] for v in vs)
    t = sum(v["expo"] for v in vs)
    rate = (ns - a * nb) / t
    err = math.sqrt(ns + a * a * nb + 1.0) / t
    return {"n": len(vs), "ns": ns, "nb": nb, "expo": t, "rate": rate, "err": err,
            "mjd_first": min(v["mjd"] for v in vs), "mjd_last": max(v["mjd"] for v in vs)}


def intrinsic_scatter(visits, key="B1", a=None):
    """s_var = sqrt(max(0, s^2 - median err^2)), s = 1.4826 MAD of per-visit rates in the group."""
    rates, errs = [], []
    for v in visits:
        if in_group(v["mjd"], key) and v["expo"] >= MIN_EXPOSURE_S:
            r, e = visit_rate(v["ns"], v["nb"], v["expo"], a)
            rates.append(r)
            errs.append(e)
    if len(rates) < 3:
        return 0.0
    m = _median(rates)
    s = 1.4826 * _median([abs(r - m) for r in rates])
    return math.sqrt(max(0.0, s * s - _median(errs) ** 2))


def ratio(g, b, s_var):
    """D = rate_g / rate_B1 with error including the B1 intrinsic scatter."""
    if g.get("n", 0) == 0 or b.get("n", 0) == 0 or b["rate"] <= 0:
        return None, None
    d = g["rate"] / b["rate"]
    rel = math.sqrt((g["err"] / b["rate"]) ** 2 + (d * b["err"] / b["rate"]) ** 2 + (s_var / b["rate"]) ** 2)
    return d, rel


def grade(visits):
    """visits: list of dicts with mjd, ns, nb, expo. Returns the outcome dict."""
    a = area_ratio()
    st = {k: group_stats(visits, k, a) for k in GROUPS}
    s_var = intrinsic_scatter(visits, "B1", a)
    out = {"version": VERSION, "groups": st, "s_var_B1": s_var, "area_ratio": a}
    g0 = st["B1"].get("n", 0) >= MIN_VISITS["B1"] and st["CX"].get("n", 0) >= MIN_VISITS["CX"]
    out["gate_g0x"] = g0
    if not g0 or st["B1"]["rate"] <= 0:
        out["outcome"] = "X_UNGRADABLE"
        out["why"] = "too few visits in B1 or CX, or no net B1 flux"
        return out
    d_c, s_c = ratio(st["CX"], st["B1"], s_var)
    depth_c = 1.0 - d_c
    z_c = depth_c / s_c if s_c else 0.0
    out.update({"D_CX": d_c, "sigma_D_CX": s_c, "depth_CX": depth_c, "z_CX": z_c})
    g1 = depth_c > 0 and z_c >= 3.0
    out["gate_g1x"] = g1
    if not g1:
        out["outcome"] = "X_UNGRADABLE"
        out["why"] = "flare-2 dip not recovered at >= 3 sigma in the control group"
        return out
    half = 0.5 * depth_c
    subs = {}
    for k in ("WA", "WB"):
        g = st[k]
        if g.get("n", 0) < MIN_VISITS[k]:
            subs[k] = {"gradable": False, "n": g.get("n", 0)}
            continue
        d, s = ratio(g, st["B1"], s_var)
        subs[k] = {"gradable": True, "n": g["n"], "D": d, "sigma_D": s,
                   "z_dip": (1.0 - d) / s if s else 0.0, "z_rise": (d - 1.0) / s if s else 0.0,
                   "dip": (1.0 - d) >= half and s > 0 and (1.0 - d) / s >= 3.0,
                   "rise": (d - 1.0) >= 0.5 and s > 0 and (d - 1.0) / s >= 3.0,
                   "half_dip_excluded": (d - 3.0 * s) > (1.0 - half)}
    out["windows"] = subs
    grad = [subs[k] for k in ("WA", "WB") if subs[k]["gradable"]]
    if any(w["dip"] for w in grad):
        out["outcome"] = "X_DIP_SEEN"
    elif any(w["rise"] for w in grad):
        out["outcome"] = "X_RISE"
    elif len(grad) == 2 and all(w["half_dip_excluded"] for w in grad):
        out["outcome"] = "X_NO_DIP"
    else:
        out["outcome"] = "X_INCONCLUSIVE"
    return out
