# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Aperture photometry on Swift/UVOT sky images (*_sk.img.gz) for the AT2021aeuk third-flare test.

Frozen choices (PREREGISTRATION.md section 2): 5" source aperture (the UVOT calibration aperture),
background = clipped mean of a 25"-50" annulus with 8" masks around catalogued stars, one centroid step
within 3" (adopted only if the shift is <= 2"), coincidence-loss correction of Poole et al. (2008),
AB zero points of Breeveld et al. (2011). Extensions shorter than 10 s, off the image, or where the
exposure map is below 80% of EXPOSURE at the source are skipped. Needs numpy and astropy.
"""
import math
import warnings

import numpy as np

ZP_AB = {"UVW2": 19.11, "UVM2": 18.54, "UVW1": 18.95, "U": 19.36, "B": 18.98, "V": 17.88}
FILTER_CODES = {"uw1": "UVW1", "uw2": "UVW2", "um2": "UVM2", "uuu": "U"}

R_SRC = 5.0          # arcsec
R_BKG_IN = 25.0
R_BKG_OUT = 50.0
MASK_R = 8.0
SUB = 5              # sub-pixel sampling per axis for aperture weights
FRAMTIME = 0.0110322
ALPHA = 1.0 - 0.0155  # 1 - dead-time fraction (Poole et al. 2008)
COI_POLY = (0.066, -0.091, 0.029, 0.031)
CENTROID_R = 3.0
MAX_SHIFT = 2.0
MIN_EXPO = 10.0
EX_FRAC = 0.8
MIN_BKG_PIX = 50


def coi_correct(raw_rate, ft=FRAMTIME):
    """Coincidence-loss corrected count rate (Poole et al. 2008, eqs. 1-3)."""
    x = raw_rate * ft
    if x <= 0:
        return raw_rate
    if ALPHA * x >= 0.999:
        return float("nan")
    theory = -math.log(1.0 - ALPHA * x) / (ALPHA * ft)
    a1, a2, a3, a4 = COI_POLY
    return theory * (1.0 + a1 * x + a2 * x ** 2 + a3 * x ** 3 + a4 * x ** 4)


def _wcs(hdr):
    from astropy.wcs import WCS
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return WCS(hdr)


def pixel_scale_arcsec(w):
    from astropy.wcs.utils import proj_plane_pixel_scales
    sc = proj_plane_pixel_scales(w)
    return 3600.0 * 0.5 * (abs(float(sc[0])) + abs(float(sc[1])))


def world_to_pix(w, ra, dec):
    x, y = w.all_world2pix([[ra, dec]], 0)[0]
    return float(x), float(y)


def ap_weights(x0, y0, r, shape):
    """(slices, weights) of a circular aperture of radius r pixels centred on 0-based (x0, y0)."""
    ny, nx = shape
    xlo = max(int(math.floor(x0 - r)) - 1, 0)
    xhi = min(int(math.ceil(x0 + r)) + 1, nx - 1)
    ylo = max(int(math.floor(y0 - r)) - 1, 0)
    yhi = min(int(math.ceil(y0 + r)) + 1, ny - 1)
    ys, xs = np.mgrid[ylo:yhi + 1, xlo:xhi + 1]
    offs = (np.arange(SUB) + 0.5) / SUB - 0.5
    w = np.zeros(xs.shape, dtype=float)
    for dy in offs:
        for dx in offs:
            w += (((xs + dx - x0) ** 2 + (ys + dy - y0) ** 2) <= r * r)
    w /= float(SUB * SUB)
    return (slice(ylo, yhi + 1), slice(xlo, xhi + 1)), w


def clipped_mean(v, iters=8):
    v = np.asarray(v, dtype=float)
    v = v[np.isfinite(v)]
    for _ in range(iters):
        if v.size == 0:
            return float("nan"), 0
        m = float(v.mean())
        keep = v <= m + 3.0 * math.sqrt(max(m, 0.0)) + 1.0
        if keep.all():
            break
        v = v[keep]
    if v.size == 0:
        return float("nan"), 0
    return float(v.mean()), int(v.size)


def centroid(data, x0, y0, bkg, r):
    sl, w = ap_weights(x0, y0, r, data.shape)
    ys, xs = np.mgrid[sl[0], sl[1]]
    v = np.clip((np.asarray(data[sl], dtype=float) - bkg) * w, 0.0, None)
    s = float(v.sum())
    if s <= 0:
        return None
    return float((v * xs).sum() / s), float((v * ys).sum() / s)


def _mjd_mid(hdr):
    try:
        ref = float(hdr["MJDREFI"]) + float(hdr.get("MJDREFF", 0.0))
        return ref + 0.5 * (float(hdr["TSTART"]) + float(hdr["TSTOP"])) / 86400.0
    except (KeyError, TypeError, ValueError):
        return None


def measure_ext(data, hdr, ex, ra, dec, mask_radec=()):
    """Photometry of one sky-image extension at (ra, dec). Returns a dict with a status."""
    expo = float(hdr.get("EXPOSURE", 0.0) or 0.0)
    if expo < MIN_EXPO:
        return {"status": "short"}
    w = _wcs(hdr)
    scale = pixel_scale_arcsec(w)
    x0, y0 = world_to_pix(w, ra, dec)
    ny, nx = data.shape
    rout = R_BKG_OUT / scale
    if not (rout + 1 <= x0 <= nx - 2 - rout and rout + 1 <= y0 <= ny - 2 - rout):
        return {"status": "off_image"}
    ix, iy = int(round(x0)), int(round(y0))
    if ex is not None:
        if ex.shape != data.shape:
            ex = None
        elif float(ex[iy, ix]) < EX_FRAC * expo:
            return {"status": "low_exposure"}
    k = int(rout) + 2
    sl = (slice(max(iy - k, 0), min(iy + k + 1, ny)), slice(max(ix - k, 0), min(ix + k + 1, nx)))
    ys, xs = np.mgrid[sl[0], sl[1]]
    d2 = (xs - x0) ** 2 + (ys - y0) ** 2
    ann = (d2 >= (R_BKG_IN / scale) ** 2) & (d2 <= rout ** 2)
    for mra, mdec in mask_radec:
        mx, my = world_to_pix(w, mra, mdec)
        ann &= ((xs - mx) ** 2 + (ys - my) ** 2) > (MASK_R / scale) ** 2
    if ex is not None:
        ann &= np.asarray(ex[sl], dtype=float) >= EX_FRAC * expo
    bkg, nb = clipped_mean(np.asarray(data[sl], dtype=float)[ann])
    if nb < MIN_BKG_PIX or not math.isfinite(bkg):
        return {"status": "no_background"}
    shift = None
    cen = centroid(data, x0, y0, bkg, CENTROID_R / scale)
    if cen is not None:
        sh = math.hypot(cen[0] - x0, cen[1] - y0) * scale
        if sh <= MAX_SHIFT:
            x0, y0 = cen
            shift = sh
    sl2, wts = ap_weights(x0, y0, R_SRC / scale, data.shape)
    counts = float((np.asarray(data[sl2], dtype=float) * wts).sum())
    area = float(wts.sum())
    return {"status": "ok", "counts": counts, "area": area, "bkg_pp": bkg, "n_bkg": nb,
            "expo": expo, "shift_arcsec": shift, "scale": scale,
            "aspcorr": str(hdr.get("ASPCORR", "")),
            "framtime": float(hdr.get("FRAMTIME", FRAMTIME) or FRAMTIME),
            "mjd": _mjd_mid(hdr)}


def combine(exts, filt):
    """Sum the extensions of one observation and filter into one coincidence-corrected net rate."""
    ok = [e for e in exts if e.get("status") == "ok"]
    if not ok:
        return None
    t = sum(e["expo"] for e in ok)
    n = sum(e["counts"] for e in ok)
    b = sum(e["bkg_pp"] * e["area"] for e in ok)
    var_b = sum((e["area"] ** 2) * max(e["bkg_pp"], 0.0) / e["n_bkg"] for e in ok)
    ft = ok[0]["framtime"]
    raw_tot = n / t
    raw_bkg = b / t
    tot = coi_correct(raw_tot, ft)
    net = tot - coi_correct(raw_bkg, ft)
    fac = (tot / raw_tot) if raw_tot > 0 else 1.0
    err = math.sqrt(max(n, 0.0) + var_b) / t * fac
    mjds = [e["mjd"] for e in ok]
    mjd = (sum(m * e["expo"] for m, e in zip(mjds, ok)) / t) if all(m is not None for m in mjds) else None
    shifts = [e["shift_arcsec"] for e in ok if e["shift_arcsec"] is not None]
    return {"filter": filt, "rate": net, "rate_err": err,
            "mag_ab": (ZP_AB[filt] - 2.5 * math.log10(net)) if (net > 0 and filt in ZP_AB) else None,
            "expo": t, "n_ext": len(exts), "n_ext_ok": len(ok), "mjd": mjd,
            "shift_max_arcsec": max(shifts) if shifts else None,
            "uncentred_ext": sum(1 for e in ok if e["shift_arcsec"] is None),
            "aspcorr": ";".join(sorted({e["aspcorr"] for e in ok}))}


def measure_file(sk_path, ex_path, targets, masks):
    """targets: [(name, ra, dec)]; masks: [(ra, dec)]. Returns {name: [extension results]}."""
    from astropy.io import fits
    out = {name: [] for name, _, _ in targets}
    exh = fits.open(ex_path, memmap=False) if ex_path else None
    try:
        ex_by_name = {}
        if exh is not None:
            for i, h in enumerate(exh):
                if i == 0 or h.data is None:
                    continue
                ex_by_name[str(h.header.get("EXTNAME", i))] = h.data
        with fits.open(sk_path, memmap=False) as hs:
            for i, h in enumerate(hs):
                if i == 0 or h.data is None or getattr(h.data, "ndim", 0) != 2:
                    continue
                name = str(h.header.get("EXTNAME", i))
                exdata = ex_by_name.get(name)
                for tn, ra, dec in targets:
                    try:
                        r = measure_ext(h.data, h.header, exdata, ra, dec, masks)
                    except Exception as exc:  # one bad extension must not stop the job
                        r = {"status": "error: %s" % exc}
                    r["ext"] = name
                    out[tn].append(r)
    finally:
        if exh is not None:
            exh.close()
    return out
