# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Post-hoc (NOT pre-registered) reading of the AT2021aeuk Swift/XRT visits, written 2026-11-28 after the frozen
test in AMENDMENT-2026-11-26-xray.md came back X_UNGRADABLE.

Why: the frozen error model added the full visit-to-visit scatter of the 2025 baseline (s_var, a per-visit
quantity) to every pooled group ratio, so even the unmistakable 2023 dip (19 visits, all fainter than every 2025
visit) failed the 3-sigma control gate (z = 2.73). Here we ask the same question two other ways and label both
post hoc:

1. Poisson-only errors on pooled group rates (the frozen ratio formula without the s_var term), with the 2026
   visits pooled into one window W = WA + WB.
2. Distribution-free: exact one-sided Mann-Whitney tests of per-visit net rates (no error model at all),
   (a) 2026 vs the 2025 baseline B1, (b) the 2023 dip CX vs B1 (control), and (c) 2026 vs every visit outside the
   2023 flare season (MJD 59920-60140) and before 2026.

Standard library only. Input: results/xrt-v0.2.0/xrt_visits.csv (the frozen job's per-visit table, unchanged).
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

A = 20.0 ** 2 / (60.0 ** 2 - 50.0 ** 2)  # source / background area ratio, as in xrt_grade.py
MIN_EXPOSURE_S = 100.0
GROUPS = {"B1": (60800.0, 60925.0), "CX": (60002.0, 60062.0), "WA": (61285.0, 61315.0),
          "WB": (61315.0, 61345.0), "W": (61285.0, 61345.0)}
FLARE2_SEASON = (59920.0, 60140.0)  # excluded from the out-of-flare reference set (post hoc choice)
W_START = 61285.0


def load_visits(path):
    out = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            v = {"obsid": r["obsid"], "mjd": float(r["mjd"]), "ns": int(r["ns"]), "nb": int(r["nb"]),
                 "expo": float(r["expo"])}
            if v["expo"] >= MIN_EXPOSURE_S:
                v["rate"] = (v["ns"] - A * v["nb"]) / v["expo"]
                out.append(v)
    return out


def in_range(mjd, lo_hi):
    return lo_hi[0] <= mjd < lo_hi[1]


def pooled(visits, key):
    vs = [v for v in visits if in_range(v["mjd"], GROUPS[key])]
    ns = sum(v["ns"] for v in vs)
    nb = sum(v["nb"] for v in vs)
    t = sum(v["expo"] for v in vs)
    return {"n": len(vs), "rate": (ns - A * nb) / t, "err": math.sqrt(ns + A * A * nb + 1.0) / t}


def ratio_poisson(g, b):
    d = g["rate"] / b["rate"]
    return d, math.sqrt((g["err"] / b["rate"]) ** 2 + (d * b["err"] / b["rate"]) ** 2)


def ratio_of(g, c):
    """rate_g / rate_c with both Poisson errors."""
    r = g["rate"] / c["rate"]
    return r, abs(r) * math.sqrt((g["err"] / g["rate"]) ** 2 + (c["err"] / c["rate"]) ** 2)


def gaussian_binomial(m, r):
    """Coefficients of the Gaussian binomial [m choose r]_q; c[k] = number of ways to reach Mann-Whitney U = k."""
    # rows[j] = polynomial for [i choose j]_q, built for i = 0..m
    rows = [[1]] + [[0] for _ in range(r)]
    for i in range(1, m + 1):
        new = [[1]]
        for j in range(1, r + 1):
            if j > i:
                new.append([0])
                continue
            a = rows[j - 1]
            b = rows[j] if j <= i - 1 else [0]
            n = max(len(a), len(b) + j)
            c = [0] * n
            for k, x in enumerate(a):
                c[k] += x
            for k, x in enumerate(b):
                c[k + j] += x
            new.append(c)
        rows = new
    out = list(rows[r])
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def mann_whitney_low(low, high):
    """Exact one-sided P(U <= U_obs) that `low` is stochastically lower than `high` (no ties in these data).
    U = number of (l, h) pairs with l > h."""
    u = sum(1 for x in low for y in high if x > y) + 0.5 * sum(1 for x in low for y in high if x == y)
    coeffs = gaussian_binomial(len(low) + len(high), len(low))
    total = sum(coeffs)
    k = int(math.floor(u))
    return u, sum(coeffs[: k + 1]) / total, total


def analyse(visits):
    g = {k: pooled(visits, k) for k in GROUPS}
    rows = []

    def add(key, value, err="", note=""):
        rows.append({"key": key, "value": value, "err": err, "note": note})

    for k in ("B1", "CX", "WA", "WB", "W"):
        add("n_" + k, g[k]["n"], "", "visits >= 100 s")
        add("rate_" + k, g[k]["rate"], g[k]["err"], "pooled net count rate, 0.3-10 keV, counts/s")
    for k in ("CX", "WA", "WB", "W"):
        d, s = ratio_poisson(g[k], g["B1"])
        add("D_" + k, d, s, "rate / rate_B1, Poisson-only error (frozen formula without s_var)")
        add("zdip_" + k, (1.0 - d) / s, "", "(1 - D) / sigma, Poisson-only")
    d_w, s_w = ratio_poisson(g["W"], g["B1"])
    add("D_W_upper3sigma", d_w + 3.0 * s_w, "", "Poisson-only 3-sigma upper limit on D_W")
    r, e = ratio_of(g["W"], g["CX"])
    add("W_over_CX", r, e, "2026 pooled rate / 2023 dip pooled rate")

    b1 = [v["rate"] for v in visits if in_range(v["mjd"], GROUPS["B1"])]
    cx = [v["rate"] for v in visits if in_range(v["mjd"], GROUPS["CX"])]
    w = [v["rate"] for v in visits if in_range(v["mjd"], GROUPS["W"])]
    ref = [v["rate"] for v in visits if v["mjd"] < W_START and not in_range(v["mjd"], FLARE2_SEASON)]
    for name, low, high in (("W_vs_B1", w, b1), ("CX_vs_B1", cx, b1), ("W_vs_ref", w, ref)):
        u, p, total = mann_whitney_low(low, high)
        add("U_" + name, u, "", "pairs where the first set's visit is brighter; of %d" % (len(low) * len(high)))
        add("p_" + name, p, "", "exact one-sided Mann-Whitney, %d vs %d visits" % (len(low), len(high)))
    add("n_ref", len(ref), "", "visits before 2026 outside MJD 59920-60140")
    add("max_rate_W", max(w), "", "brightest 2026 visit, counts/s")
    add("n_ref_le_max_W", sum(1 for x in ref if x <= max(w)), "", "reference visits as faint as the brightest 2026 one")
    add("min_rate_B1", min(b1), "", "faintest 2025 visit")
    add("max_rate_CX", max(cx), "", "brightest 2023-dip visit")
    return rows


def find_visits():
    roots = [HERE, os.getcwd(), os.path.dirname(HERE)]
    for root in roots:
        cand = os.path.join(root, "results", "xrt-v0.2.0", "xrt_visits.csv")
        if os.path.exists(cand):
            return cand
    for root in roots:
        for d, _, files in os.walk(root):
            if "xrt_visits.csv" in files:
                return os.path.join(d, "xrt_visits.csv")
    raise FileNotFoundError("xrt_visits.csv")


def main():
    rows = analyse(load_visits(find_visits()))
    w = csv.DictWriter(sys.stdout, fieldnames=["key", "value", "err", "note"])
    w.writeheader()
    for r in rows:
        w.writerow(r)


if __name__ == "__main__":
    main()
