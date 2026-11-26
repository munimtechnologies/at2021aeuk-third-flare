# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""AT2021aeuk third-flare test: fetch public Swift/UVOT sky images, measure the nucleus and comparison
stars, and grade with the frozen rules in aeuk_grade.py.

    python job.py --data-dir /data --out-dir /out
"""
import argparse
import csv
import datetime
import io
import json
import math
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

import aeuk_grade as G

HERE = os.path.dirname(os.path.abspath(__file__))
TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
ARCHIVE = "https://heasarc.gsfc.nasa.gov/FTP/swift/data/obs"
UA = {"User-Agent": "research-job/0.1"}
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


def read_stars():
    stars = []
    with open(os.path.join(HERE, "stars.csv"), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            stars.append({"name": r["name"], "ra": float(r["ra"]), "dec": float(r["dec"]),
                          "role": r["role"]})
    return stars


def query_obs(ra, dec):
    q = ("SELECT obsid, start_time, uvot_exposure FROM swiftmastr WHERE "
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
            uexp = float(r[cols["uvot_exposure"]])
        except (TypeError, ValueError):
            uexp = 0.0
        if not math.isfinite(uexp):
            uexp = 0.0
        out.append({"obsid": str(oid).strip().zfill(11), "start_mjd": float(r[cols["start_time"]]),
                    "uvot_exposure": uexp})
    return out


def fallback_obs():
    out = []
    with open(os.path.join(HERE, "observations_2026-11-26.csv"), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out.append({"obsid": r["obsid"].zfill(11), "start_mjd": float(r["start_mjd"]),
                        "uvot_exposure": float(r["uvot_exposure"])})
    return out


def month_dirs(mjd):
    d = datetime.datetime(1858, 11, 17) + datetime.timedelta(days=mjd)
    first = d.replace(day=1)
    prev = (first - datetime.timedelta(days=1)).replace(day=1)
    nxt = (first + datetime.timedelta(days=32)).replace(day=1)
    return [x.strftime("%Y_%m") for x in (first, prev, nxt)]


def in_any_group(mjd):
    return any(G.in_group(mjd, k) for k in G.GROUPS)


def fetch(obs, fc, data_dir, month_cache):
    """Download sk and ex images for one observation and filter code; returns (sk, ex) paths or None."""
    oid = obs["obsid"]
    d = os.path.join(data_dir, "swift", oid)
    os.makedirs(d, exist_ok=True)
    names = ["sw%s%s_sk.img.gz" % (oid, fc), "sw%s%s_ex.img.gz" % (oid, fc)]
    paths = [os.path.join(d, n) for n in names]
    missing_marker = os.path.join(d, "%s.missing" % fc)
    if all(os.path.exists(p) for p in paths):
        return paths
    if os.path.exists(missing_marker):
        return None
    months = [month_cache[oid]] if oid in month_cache else month_dirs(obs["start_mjd"])
    for m in months:
        base = "%s/%s/%s/uvot/image/" % (ARCHIVE, m, oid)
        sk = http_get(base + names[0])
        if sk is None:
            continue
        month_cache[oid] = m
        with open(paths[0], "wb") as fh:
            fh.write(sk)
        ex = http_get(base + names[1])
        if ex is not None:
            with open(paths[1], "wb") as fh:
                fh.write(ex)
            return paths
        return [paths[0], None]
    with open(missing_marker, "w") as fh:
        fh.write("not in archive under %s\n" % ",".join(months))
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    import uvotphot as U

    stars = read_stars()
    tgt = [s for s in stars if s["role"] == "target"][0]
    measured = [(s["name"], s["ra"], s["dec"]) for s in stars if s["role"] in ("target", "comp")]
    masks = [(s["ra"], s["dec"]) for s in stars]

    try:
        obs = query_obs(tgt["ra"], tgt["dec"])
        obs_source = "HEASARC TAP swiftmastr"
    except Exception as exc:
        log("TAP failed (%s); using hand-decoded fallback list" % exc)
        obs = fallback_obs()
        obs_source = "fallback observations_2026-11-26.csv"
    obs = [o for o in obs if o["uvot_exposure"] > 0]
    log("observations with UVOT exposure:", len(obs), "from", obs_source)

    rows, fetch_log, month_cache = [], [], {}
    for o in obs:
        codes = ["uw1"] + (["uw2", "um2", "uuu"] if in_any_group(o["start_mjd"]) else [])
        for fc in codes:
            try:
                p = fetch(o, fc, args.data_dir, month_cache)
            except Exception as exc:
                fetch_log.append({"obsid": o["obsid"], "filter": fc, "status": "error: %s" % exc})
                continue
            if p is None:
                fetch_log.append({"obsid": o["obsid"], "filter": fc, "status": "missing"})
                continue
            filt = U.FILTER_CODES[fc]
            try:
                res = U.measure_file(p[0], p[1], measured, masks)
            except Exception as exc:
                fetch_log.append({"obsid": o["obsid"], "filter": fc, "status": "read error: %s" % exc})
                continue
            fetch_log.append({"obsid": o["obsid"], "filter": fc, "status": "ok",
                              "ex_map": p[1] is not None})
            for name, exts in res.items():
                c = U.combine(exts, filt)
                statuses = ";".join(sorted({e.get("status", "?") for e in exts}))
                if c is None:
                    rows.append({"obsid": o["obsid"], "mjd": o["start_mjd"], "filter": filt, "star": name,
                                 "rate": float("nan"), "rate_err": float("nan"), "mag_ab": None,
                                 "expo": 0.0, "n_ext": len(exts), "n_ext_ok": 0, "ok": False,
                                 "ext_status": statuses, "shift_max_arcsec": None,
                                 "uncentred_ext": None, "aspcorr": ""})
                    continue
                rows.append({"obsid": o["obsid"], "mjd": c["mjd"] if c["mjd"] else o["start_mjd"],
                             "filter": filt, "star": name, "rate": c["rate"], "rate_err": c["rate_err"],
                             "mag_ab": c["mag_ab"], "expo": c["expo"], "n_ext": c["n_ext"],
                             "n_ext_ok": c["n_ext_ok"],
                             "ok": bool(c["rate_err"] > 0 and math.isfinite(c["rate"])),
                             "ext_status": statuses, "shift_max_arcsec": c["shift_max_arcsec"],
                             "uncentred_ext": c["uncentred_ext"], "aspcorr": c["aspcorr"]})
        if len(fetch_log) % 40 == 0:
            log("progress:", len(fetch_log), "files,", len(rows), "rows")

    cols = ["obsid", "mjd", "filter", "star", "rate", "rate_err", "mag_ab", "expo", "n_ext", "n_ext_ok",
            "ok", "ext_status", "shift_max_arcsec", "uncentred_ext", "aspcorr"]
    with open(os.path.join(args.out_dir, "photometry.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["star"], r["filter"], r["mjd"])):
            w.writerow(r)
    with open(os.path.join(args.out_dir, "fetch_log.json"), "w", encoding="utf-8") as fh:
        json.dump(fetch_log, fh, indent=1)

    res = G.grade(rows)
    res["observation_list_source"] = obs_source
    res["n_observations"] = len(obs)
    res["n_rows"] = len(rows)
    with open(os.path.join(args.out_dir, "results.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, default=str)

    # chart files
    with open(os.path.join(args.out_dir, "lightcurve_target.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["mjd", "filter", "rate", "rate_err", "mag_ab", "group"])
        for r in sorted(rows, key=lambda r: (r["filter"], r["mjd"])):
            if r["star"] != G.TARGET_NAME or not r["ok"]:
                continue
            grp = [k for k in G.GROUPS if G.in_group(r["mjd"], k)]
            w.writerow(["%.4f" % r["mjd"], r["filter"], "%.5f" % r["rate"], "%.5f" % r["rate_err"],
                        "" if r["mag_ab"] is None else "%.3f" % r["mag_ab"], grp[0] if grp else ""])
    p = res["filters"][G.PRIMARY]
    if p.get("gate_g0") and p.get("gate_g1"):
        prim_rows = rows if not p.get("normalised") else G.normalise(
            rows, res["comparison_stars"], G.PRIMARY)
        _, g = G.analyse_filter(prim_rows, G.TARGET_NAME, G.PRIMARY)
        with open(os.path.join(args.out_dir, "exclusion_uvw1.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["trial_peak_mjd", "template", "fraction_of_flare2", "predicted_R", "excluded"])
            for tp, name, f, pr, exc in G.exclusion_table(p, g):
                w.writerow([tp, name, f, "%.4f" % pr, exc])

    with open(os.path.join(args.out_dir, "summary.md"), "w", encoding="utf-8") as fh:
        fh.write("# AT2021aeuk third-flare test, v%s\n\n" % G.VERSION)
        fh.write("Outcome (UVW1, primary): **%s** %s\n\n" % (res["outcome"], res.get("strength", "")))
        for f, a in res["filters"].items():
            fh.write("- %s: %s; gate_g0=%s gate_g1=%s; A2=%s z_A2=%s; R_W=%s +- %s; R_late=%s +- %s; "
                     "calibration=%s; normalised=%s\n" % (
                         f, a["outcome"], a.get("gate_g0"), a.get("gate_g1"), a.get("A2"), a.get("z_A2"),
                         a.get("R_W"), a.get("sigma_R_W"), a.get("R_late"), a.get("sigma_R_late"),
                         a.get("calibration", {}).get("median_ratio"), a.get("normalised")))
    log("OUTCOME", res["outcome"], res.get("strength", ""), "secondary", res["secondary_outcomes"])
    pr = res["filters"][G.PRIMARY]
    log("UVW1 A2=%s z=%s R_W=%s+-%s R_late=%s+-%s" % (pr.get("A2"), pr.get("z_A2"), pr.get("R_W"),
                                                      pr.get("sigma_R_W"), pr.get("R_late"),
                                                      pr.get("sigma_R_late")))
    if "exclusion_both_templates" in pr:
        for f, e in pr["exclusion_both_templates"].items():
            log("excluded peak dates (both templates), fraction %s:" % f, e["excluded_ranges"],
                "pred_date_excluded=%s" % e["pred_date_excluded"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
