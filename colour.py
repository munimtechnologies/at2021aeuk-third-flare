# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name (MV2, Munim, Inc., mv2@munimtech.com).
"""Colour of the 2023 and 2026 flares of AT2021aeuk from the Swift/UVOT group means (post hoc, NOT pre-registered).

Reads results/uvot-v0.1.0/group_means.csv (written from the job's light curve and checked by test_group_means.py),
turns each flare's excess over a quiescent baseline into a flux density with the Breeveld et al. (2011) AB zero
points, forms three colours, and fits each colour with a single blackbody at the host redshift z = 0.2336
(Sun et al. 2025). Galactic extinction is ignored (E(B-V) = 0.012, Schlafly & Finkbeiner 2011): it shifts the
temperatures by a few per cent and cancels in every 2026-versus-2023 comparison.

Colours:
  UVW1/UVM2 and UVW1/UVW2  excess over the 2025 baseline B1 (the frozen baseline of the graded test);
  U/UVW1                   excess over the 2021 visits B0, because Swift took no U images in 2025.
                           B0 equals B1 within 0.003 counts/s in UVW1 and UVW2 (group_means.csv).

Writes results/colour-v0.1.0/colour.csv and colour_summary.csv when run as a script. Standard library only.
"""
import csv
import math
import os
import sys

Z = 0.2336
ZP = {"UVW1": 18.95, "UVW2": 19.11, "UVM2": 18.54, "U": 19.36}      # AB zero points, Breeveld et al. 2011
LAM = {"UVW2": 1928.0, "UVM2": 2246.0, "UVW1": 2600.0, "U": 3465.0}  # observed central wavelengths, Angstrom
HC_K = 1.438777e8                                                     # h c / k in Angstrom Kelvin

COLOURS = [("UVW1/UVM2", "UVW1", "UVM2", "B1"),
           ("UVW1/UVW2", "UVW1", "UVW2", "B1"),
           ("U/UVW1", "U", "UVW1", "B0")]
YEARS = [("2023", "C"), ("2026", "W")]


def ujy_per_rate(band):
    """Flux density in microjansky of 1 count/s (AB: 23.9 mag = 1 uJy)."""
    return 10.0 ** (-0.4 * (ZP[band] - 23.9))


def c_rest(band):
    """h nu / k (Kelvin) at the rest-frame frequency the band samples."""
    return HC_K * (1.0 + Z) / LAM[band]


def bb_ratio(t, band_a, band_b):
    """f_nu(a) / f_nu(b) for a blackbody of temperature t (redshift only relabels frequencies)."""
    ca, cb = c_rest(band_a), c_rest(band_b)
    return (ca / cb) ** 3 * math.expm1(cb / t) / math.expm1(ca / t)


def solve_t(ratio, band_a, band_b, lo=2000.0, hi=1.0e6):
    """Colour temperature: band_a is the redder band, so the ratio falls as t rises."""
    if not (bb_ratio(hi, band_a, band_b) < ratio < bb_ratio(lo, band_a, band_b)):
        return float("nan")
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if bb_ratio(mid, band_a, band_b) > ratio:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def load_groups(path):
    out = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            out[(r["filter"], r["group"])] = (float(r["rate_mean"]), float(r["rate_err"]))
    return out


def excess(groups, band, grp, base):
    m, e = groups[(band, grp)]
    b, eb = groups[(band, base)]
    return m - b, math.hypot(e, eb)


def colour_rows(groups):
    rows = []
    for name, a, b, base in COLOURS:
        for year, grp in YEARS:
            xa, ea = excess(groups, a, grp, base)
            xb, eb = excess(groups, b, grp, base)
            fa, sa = xa * ujy_per_rate(a), ea * ujy_per_rate(a)
            fb, sb = xb * ujy_per_rate(b), eb * ujy_per_rate(b)
            r = fa / fb
            re = r * math.hypot(sa / fa, sb / fb)
            rows.append({"colour": name, "band_a": a, "band_b": b, "baseline": base, "year": year, "group": grp,
                         "f_a_uJy": fa, "f_a_err": sa, "f_b_uJy": fb, "f_b_err": sb, "ratio": r, "ratio_err": re,
                         "T_K": solve_t(r, a, b), "T_lo_K": solve_t(r + re, a, b),
                         "T_hi_K": solve_t(r - re, a, b)})
    return rows


def ratio_vs_b0(groups, band):
    """(W - B0) / (C - B0) with the shared B0 error propagated."""
    w, sw = groups[(band, "W")]
    c, sc = groups[(band, "C")]
    b, sb = groups[(band, "B0")]
    x, a = w - b, c - b
    r = x / a
    err = math.sqrt((sw / a) ** 2 + (sc * x / a ** 2) ** 2 + (sb * (x - a) / a ** 2) ** 2)
    return r, err


def summary(groups, rows):
    out = {}
    out["R_U_vs_B0"] = ratio_vs_b0(groups, "U")
    out["R_UVW1_vs_B0"] = ratio_vs_b0(groups, "UVW1")
    by = {(r["colour"], r["year"]): r for r in rows}
    for name, _, _, _ in COLOURS:
        r23, r26 = by[(name, "2023")], by[(name, "2026")]
        z = (r26["ratio"] - r23["ratio"]) / math.hypot(r23["ratio_err"], r26["ratio_err"])
        out["z_change_" + name] = (z, None)
    # Blackbody reading of the UVW1 amplitude ratio with the UVW1/UVW2 temperatures (the bands Sun et al. used).
    t23, t26 = by[("UVW1/UVW2", "2023")]["T_K"], by[("UVW1/UVW2", "2026")]["T_K"]
    xw26, _ = excess(groups, "UVW1", "W", "B1")
    xc23, _ = excess(groups, "UVW1", "C", "B1")
    c = c_rest("UVW1")
    area = (xw26 / xc23) * math.expm1(c / t26) / math.expm1(c / t23)
    out["area_ratio_2026_2023"] = (area, None)
    out["lum_ratio_2026_2023"] = (area * (t26 / t23) ** 4, None)
    return out


def main(argv):
    here = os.path.dirname(os.path.abspath(__file__))
    src = argv[1] if len(argv) > 1 else os.path.join(here, "results", "uvot-v0.1.0", "group_means.csv")
    dst = argv[2] if len(argv) > 2 else os.path.join(here, "results", "colour-v0.1.0")
    groups = load_groups(src)
    rows = colour_rows(groups)
    os.makedirs(dst, exist_ok=True)
    cols = ["colour", "band_a", "band_b", "baseline", "year", "group", "f_a_uJy", "f_a_err", "f_b_uJy", "f_b_err",
            "ratio", "ratio_err", "T_K", "T_lo_K", "T_hi_K"]
    with open(os.path.join(dst, "colour.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in rows:
            w.writerow([r[k] if isinstance(r[k], str) else round(r[k], 4) for k in cols])
    with open(os.path.join(dst, "colour_summary.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["key", "value", "err"])
        for k, (v, e) in summary(groups, rows).items():
            w.writerow([k, round(v, 4), "" if e is None else round(e, 4)])
    for r in rows:
        print("%-10s %s  ratio %.4f +- %.4f  T %.0f K (%.0f-%.0f)" % (
            r["colour"], r["year"], r["ratio"], r["ratio_err"], r["T_K"], r["T_lo_K"], r["T_hi_K"]))


if __name__ == "__main__":
    main(sys.argv)
