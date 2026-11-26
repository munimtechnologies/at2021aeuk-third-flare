# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""AT2021aeuk X-ray dip test: fetch public Swift/XRT photon-counting cleaned event files, count source and
background photons (0.3-10 keV) per visit, and grade with the frozen rules in xrt_grade.py.

    python job_xrt.py --data-dir /data --out-dir /out
"""
import argparse
import csv
import datetime
import io
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

import xrt_grade as X

HERE = os.path.dirname(os.path.abspath(__file__))
TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
ARCHIVE = "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs"
UA = {"User-Agent": "research-job/0.2"}
TARGET = (243.24935, 42.32785)  # AT2021aeuk (ZTF18aanlzzf)
T0 = time.time()


def log(*a):
    print("[%8.1fs]" % (time.time() - T0), *a, flush=True)


def http_get(url, tries=4, timeout=180):
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            last = e
        except Exception as e:  # network hiccup: retry
            last = e
        time.sleep(5 * (k + 1))
    raise RuntimeError("GET failed %s: %s" % (url, last))


def query_obs(ra, dec):
    q = ("SELECT obsid, start_time, xrt_exposure FROM swiftmastr WHERE "
         "CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.6f,%.6f,0.1))=1 ORDER BY start_time" % (ra, dec))
    url = TAP + "?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": q})
    data = http_get(url)
    from astropy.io.votable import parse_single_table
    t = parse_single_table(io.BytesIO(data)).to_table()
    cols = {c.lower(): c for c in t.colnames}
    out = []
    for r in t:
        oid = r[cols["obsid"]]
        if isinstance(oid, bytes):
            oid = oid.decode()
        try:
            xexp = float(r[cols["xrt_exposure"]])
        except (TypeError, ValueError):
            xexp = 0.0
        if not math.isfinite(xexp):
            xexp = 0.0
        out.append({"obsid": str(oid).strip().zfill(11), "start_mjd": float(r[cols["start_time"]]),
                    "xrt_exposure": xexp})
    return out


def fallback_obs():
    """Observation list frozen on 2026-11-26 (UVOT exposure column; XRT exposure unknown -> try all)."""
    out = []
    with open(os.path.join(HERE, "observations_2026-11-26.csv"), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out.append({"obsid": r["obsid"].zfill(11), "start_mjd": float(r["start_mjd"]),
                        "xrt_exposure": -1.0})
    return out


def month_dirs(mjd):
    d = datetime.datetime(1858, 11, 17) + datetime.timedelta(days=mjd)
    first = d.replace(day=1)
    prev = (first - datetime.timedelta(days=1)).replace(day=1)
    nxt = (first + datetime.timedelta(days=32)).replace(day=1)
    return [x.strftime("%Y_%m") for x in (first, prev, nxt)]


PC_RE = re.compile(r'(sw\d{11}xpcw\dpo_cl\.evt\.gz)')


def fetch_events(obs, data_dir):
    """Download the cleaned PC-mode event files of one observation; returns list of local paths."""
    oid = obs["obsid"]
    d = os.path.join(data_dir, "xrt", oid)
    os.makedirs(d, exist_ok=True)
    done = os.path.join(d, "done.json")
    if os.path.exists(done):
        with open(done, encoding="utf-8") as fh:
            return [os.path.join(d, n) for n in json.load(fh)]
    for m in month_dirs(obs["start_mjd"]):
        base = "%s/%s/%s/xrt/event/" % (ARCHIVE, m, oid)
        listing = http_get(base)
        if listing is None:
            continue
        names = sorted(set(PC_RE.findall(listing.decode("utf-8", "replace"))))
        got = []
        for n in names:
            blob = http_get(base + n)
            if blob is None:
                continue
            with open(os.path.join(d, n), "wb") as fh:
                fh.write(blob)
            got.append(n)
        with open(done, "w", encoding="utf-8") as fh:
            json.dump(got, fh)
        return [os.path.join(d, n) for n in got]
    with open(done, "w", encoding="utf-8") as fh:
        json.dump([], fh)
    return []


def measure(path):
    """Counts in source circle / background annulus and exposure for one cleaned PC event file."""
    from astropy.io import fits
    with fits.open(path, memmap=False) as hd:
        ev = hd["EVENTS"]
        h = ev.header
        idx = {}
        for i in range(1, int(h["TFIELDS"]) + 1):
            idx[str(h.get("TTYPE%d" % i, "")).strip().upper()] = i
        ix, iy = idx["X"], idx["Y"]
        wcs = {"crval1": float(h["TCRVL%d" % ix]), "crval2": float(h["TCRVL%d" % iy]),
               "crpix1": float(h["TCRPX%d" % ix]), "crpix2": float(h["TCRPX%d" % iy]),
               "cdelt1": float(h["TCDLT%d" % ix]), "cdelt2": float(h["TCDLT%d" % iy])}
        expo = float(h.get("EXPOSURE", h.get("LIVETIME", h.get("ONTIME", 0.0))) or 0.0)
        tstart, tstop = float(h.get("TSTART", 0.0)), float(h.get("TSTOP", 0.0))
        mjdref = float(h.get("MJDREFI", 51910)) + float(h.get("MJDREFF", 7.4287037e-4))
        x0, y0 = X.sky_to_pixel(TARGET[0], TARGET[1], wcs)
        data = ev.data
        xs = data["X"].astype(float).tolist()
        ys = data["Y"].astype(float).tolist()
        pis = data["PI"].astype(int).tolist()
    ns, nb = X.count_regions(xs, ys, pis, x0, y0)
    mid = mjdref + 0.5 * (tstart + tstop) / 86400.0 if tstop > 0 else None
    return {"ns": ns, "nb": nb, "expo": expo, "x0": x0, "y0": y0, "mjd_mid": mid, "n_events": len(xs)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    try:
        obs = query_obs(*TARGET)
        src = "HEASARC TAP swiftmastr"
    except Exception as exc:
        log("TAP failed (%s); using frozen observation list" % exc)
        obs = fallback_obs()
        src = "fallback observations_2026-11-26.csv"
    obs = [o for o in obs if o["xrt_exposure"] != 0]
    log("observations to try:", len(obs), "from", src)

    visits, flog = [], []
    for o in obs:
        try:
            paths = fetch_events(o, args.data_dir)
        except Exception as exc:
            flog.append({"obsid": o["obsid"], "status": "fetch error: %s" % exc})
            continue
        if not paths:
            flog.append({"obsid": o["obsid"], "status": "no PC cleaned event file"})
            continue
        tot = {"ns": 0, "nb": 0, "expo": 0.0}
        mids, ok = [], 0
        for p in paths:
            try:
                m = measure(p)
            except Exception as exc:
                flog.append({"obsid": o["obsid"], "file": os.path.basename(p), "status": "read error: %s" % exc})
                continue
            ok += 1
            tot["ns"] += m["ns"]
            tot["nb"] += m["nb"]
            tot["expo"] += m["expo"]
            if m["mjd_mid"]:
                mids.append(m["mjd_mid"])
            flog.append({"obsid": o["obsid"], "file": os.path.basename(p), "status": "ok",
                         "x0": round(m["x0"], 2), "y0": round(m["y0"], 2), "n_events": m["n_events"]})
        if ok == 0:
            continue
        mjd = o["start_mjd"]
        r, e = X.visit_rate(tot["ns"], tot["nb"], tot["expo"]) if tot["expo"] > 0 else (float("nan"),) * 2
        grp = [k for k in X.GROUPS if X.in_group(mjd, k)]
        visits.append({"obsid": o["obsid"], "mjd": mjd, "ns": tot["ns"], "nb": tot["nb"],
                       "expo": tot["expo"], "rate": r, "rate_err": e, "group": grp[0] if grp else "",
                       "mjd_mid": sum(mids) / len(mids) if mids else ""})
        if len(visits) % 20 == 0:
            log("progress:", len(visits), "visits measured")

    cols = ["obsid", "mjd", "mjd_mid", "group", "ns", "nb", "expo", "rate", "rate_err"]
    with open(os.path.join(args.out_dir, "xrt_visits.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for v in sorted(visits, key=lambda v: v["mjd"]):
            w.writerow(v)
    with open(os.path.join(args.out_dir, "xrt_fetch_log.json"), "w", encoding="utf-8") as fh:
        json.dump(flog, fh, indent=1)

    res = X.grade(visits)
    res["observation_list_source"] = src
    res["n_visits_measured"] = len(visits)
    with open(os.path.join(args.out_dir, "xrt_results.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, default=str)
    with open(os.path.join(args.out_dir, "xrt_summary.md"), "w", encoding="utf-8") as fh:
        fh.write("# AT2021aeuk X-ray dip test, v%s\n\nOutcome: **%s**\n\n" % (X.VERSION, res["outcome"]))
        for k in ("D_CX", "sigma_D_CX", "z_CX", "s_var_B1"):
            if k in res:
                fh.write("- %s = %s\n" % (k, res[k]))
        for k, w in res.get("windows", {}).items():
            fh.write("- %s: %s\n" % (k, json.dumps(w)))
    log("OUTCOME", res["outcome"], "D_CX=%s z_CX=%s" % (res.get("D_CX"), res.get("z_CX")),
        json.dumps(res.get("windows", {})))
    return 0


if __name__ == "__main__":
    sys.exit(main())
