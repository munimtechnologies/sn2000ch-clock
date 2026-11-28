# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""sn2000ch-clock: forced PSF photometry on public ZTF difference images of SN 2000ch, then the
frozen grading in sn_grade.py.

1. Ask IRSA (IBE) for every public ZTF science exposure covering the position since 2018-03.
2. Download a 50-arcsecond cutout of each difference image and its PSF (retries with backoff).
3. Fit the PSF at the fixed Gaia DR3 position -> difference flux in microJansky.
4. Grade (r band primary, g band secondary) and write results.

python job.py --data-dir /data --out-dir /out
"""
import argparse
import csv
import io
import json
import math
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import sn_grade as G

IBE_SEARCH = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci"
IBE_DATA = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci"
UA = {"User-Agent": "mv2-research-job/1.0 (public-data science job)"}
CUTOUT_ARCSEC = 50
QUALITY_INFOBITS_MAX = 33554432
QUALITY_MAGLIM_MIN = 19.5
QUALITY_SEEING_MAX = 4.0


def get(url, tries=6, timeout=120):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            last = e
            if getattr(e, "code", None) in (403, 404):
                break
            time.sleep(min(60.0, 3.0 * (2 ** i)))
    raise last


def query_exposures(ra, dec):
    jd_min = G.ZTF_START + 2400000.5
    cols = "obsjd,filefracday,field,ccdid,qid,filtercode,imgtypecode,infobits,maglimit,seeing"
    url = f"{IBE_SEARCH}?POS={ra},{dec}&WHERE=obsjd%3E{jd_min}&COLUMNS={cols}&ct=csv"
    text = get(url, timeout=600).decode("utf-8", "replace")
    return list(csv.DictReader(io.StringIO(text))), url


def base_url(row):
    ffd = row["filefracday"].strip()
    y, md, frac = ffd[:4], ffd[4:8], ffd[8:]
    stem = (f"ztf_{ffd}_{int(row['field']):06d}_{row['filtercode'].strip()}_c{int(row['ccdid']):02d}"
            f"_{row['imgtypecode'].strip()}_q{int(row['qid'])}")
    return f"{IBE_DATA}/{y}/{md}/{frac}/{stem}", stem


def fetch(row, cache, ra, dec):
    burl, stem = base_url(row)
    dpath = os.path.join(cache, stem + "_diff_cut.fits")
    ppath = os.path.join(cache, stem + "_psf.fits")
    st = {"stem": stem}
    try:
        if not os.path.exists(dpath):
            b = get(f"{burl}_scimrefdiffimg.fits.fz?center={ra},{dec}&size={CUTOUT_ARCSEC}arcsec&gzip=false")
            with open(dpath, "wb") as fh:
                fh.write(b)
        if not os.path.exists(ppath):
            b = get(f"{burl}_diffimgpsf.fits")
            with open(ppath, "wb") as fh:
                fh.write(b)
        st["ok"] = True
    except Exception as e:  # noqa: BLE001
        st["ok"] = False
        st["error"] = f"{type(e).__name__}: {getattr(e, 'code', '')} {e}"[:200]
    return st, dpath, ppath


def psf_photometry(dpath, ppath, ra, dec):
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import shift as ndshift

    with fits.open(dpath) as hl:
        hdu = next(h for h in hl if h.data is not None and getattr(h.data, "ndim", 0) == 2)
        D = np.array(hdu.data, dtype=float)
        hdr = hdu.header
    with fits.open(ppath) as hl:
        P = np.array(next(h for h in hl if h.data is not None).data, dtype=float)
    magzp = float(hdr["MAGZP"])
    x, y = WCS(hdr).all_world2pix([[ra, dec]], 0)[0]
    ix, iy = int(round(x)), int(round(y))
    ph, pw = P.shape
    hy, hx = ph // 2, pw // 2
    if iy - hy < 0 or ix - hx < 0 or iy + hy + 1 > D.shape[0] or ix + hx + 1 > D.shape[1]:
        raise ValueError("target too close to cutout edge")
    P = P / P.sum()
    Ps = np.clip(ndshift(P, (y - iy, x - ix), order=3, mode="constant", cval=0.0), 0, None)
    Ps = Ps / Ps.sum()
    stamp = D[iy - hy: iy + hy + 1, ix - hx: ix + hx + 1]
    yy, xx = np.indices(D.shape)
    r = np.hypot(xx - x, yy - y)
    bkg_pix = D[(r >= 10) & np.isfinite(D)]
    if bkg_pix.size < 100:
        raise ValueError("too few background pixels")
    bkg = float(np.median(bkg_pix))
    sig = float(1.4826 * np.median(np.abs(bkg_pix - bkg)))
    good = np.isfinite(stamp)
    if Ps[~good].sum() > 0.10:
        raise ValueError("masked pixels under PSF")
    S = stamp - bkg
    den = float((Ps[good] ** 2).sum())
    fdn = float((Ps[good] * S[good]).sum()) / den
    edn = sig / math.sqrt(den)
    conv = 10.0 ** (-0.4 * (magzp - 23.9))
    return fdn * conv, edn * conv, magzp


def photometer(data_dir, workers):
    cache = os.path.join(data_dir, "ztf-sn2000ch")
    os.makedirs(cache, exist_ok=True)
    rows, qurl = query_exposures(G.RA, G.DEC)
    sel, rej = [], {"filter": 0, "infobits": 0, "maglimit": 0, "seeing": 0}
    for r in rows:
        f = r["filtercode"].strip()
        if f not in ("zg", "zr"):
            rej["filter"] += 1
        elif int(float(r["infobits"] or 0)) >= QUALITY_INFOBITS_MAX:
            rej["infobits"] += 1
        elif float(r["maglimit"] or 0) < QUALITY_MAGLIM_MIN:
            rej["maglimit"] += 1
        elif float(r["seeing"] or 99) > QUALITY_SEEING_MAX:
            rej["seeing"] += 1
        else:
            sel.append(r)
    print(f"IBE rows {len(rows)}, selected {len(sel)}, rejected {rej}", flush=True)
    with ThreadPoolExecutor(max_workers=workers) as ex:
        got = list(ex.map(lambda r: fetch(r, cache, G.RA, G.DEC), sel))
    retry = [i for i, (st, _, _) in enumerate(got) if not st["ok"]]
    if retry:
        time.sleep(120)
        for i in retry:
            got[i] = fetch(sel[i], cache, G.RA, G.DEC)
    log = {"query": qurl, "n_rows": len(rows), "rejected": rej, "n_selected": len(sel),
           "fetch_fail": 0, "phot_fail": 0, "errors": {}}
    epochs, out = [], []
    for r, (st, dp, pp) in zip(sel, got):
        if not st["ok"]:
            log["fetch_fail"] += 1
            m = st["error"][:60]
            log["errors"][m] = log["errors"].get(m, 0) + 1
            continue
        try:
            fl, er, zp = psf_photometry(dp, pp, G.RA, G.DEC)
        except Exception as e:  # noqa: BLE001
            log["phot_fail"] += 1
            m = f"phot {type(e).__name__}: {e}"[:60]
            log["errors"][m] = log["errors"].get(m, 0) + 1
            continue
        if not (math.isfinite(fl) and math.isfinite(er) and er > 0):
            log["phot_fail"] += 1
            continue
        mjd = float(r["obsjd"]) - 2400000.5
        f = r["filtercode"].strip()
        key = f"{int(r['field'])}_{int(r['ccdid'])}_{int(r['qid'])}_{f}"
        epochs.append({"mjd": mjd, "filter": f, "key": key, "flux": fl, "err": er})
        out.append([f"{mjd:.5f}", f, key, f"{fl:.4f}", f"{er:.4f}", f"{zp:.4f}",
                    r["maglimit"], r["seeing"], r["infobits"], st["stem"]])
    epochs.sort(key=lambda e: e["mjd"])
    out.sort(key=lambda x: float(x[0]))
    if epochs:
        log["first_mjd"], log["last_mjd"] = epochs[0]["mjd"], epochs[-1]["mjd"]
    return epochs, out, log


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    epochs, out, log = photometer(a.data_dir, a.workers)
    with open(os.path.join(a.out_dir, "epochs.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mjd", "filter", "key", "flux_ujy", "err_ujy", "magzp", "maglimit", "seeing", "infobits", "stem"])
        w.writerows(out)
    print(f"epochs {len(epochs)}; fetch_fail {log['fetch_fail']}; phot_fail {log['phot_fail']}", flush=True)
    res = G.grade(epochs)
    res["log"] = log
    base = res["keys"]
    for filt, r in res["filters"].items():
        bins = G.nightly_bins(epochs, filt, base)
        with open(os.path.join(a.out_dir, f"bins_{filt}.csv"), "w", newline="") as fh:
            cw = csv.writer(fh)
            cw.writerow(["mjd", "excess_ujy", "sigma_ujy", "n_exposures", "phase_paper", "cycle_paper"])
            for b in bins:
                cw.writerow([f"{b['t']:.5f}", f"{b['x']:.4f}", f"{b['s']:.4f}", b["n"],
                             f"{G.phase(b['t']):.4f}", G.cycle_number(b["t"])])
        for part in ("control", "test"):
            rows = r.get(f"windows_{part}", [])
            with open(os.path.join(a.out_dir, f"windows_{part}_{filt}.csv"), "w", newline="") as fh:
                cw = csv.writer(fh)
                cols = ["n", "kind", "start", "end", "n_bins", "span", "covered", "n_det_bins", "detected",
                        "peak_t", "peak_x", "peak_s"]
                cw.writerow(cols)
                for wrow in rows:
                    cw.writerow([wrow[c] for c in cols])
            sc = r.pop(f"scan_{part}", [])
            with open(os.path.join(a.out_dir, f"scan_{part}_{filt}.csv"), "w", newline="") as fh:
                cw = csv.writer(fh)
                cw.writerow(["delta_days", "contrast_ujy"])
                for s in sc:
                    cw.writerow([s["delta"], "" if s["C"] is None else f"{s['C']:.4f}"])
    with open(os.path.join(a.out_dir, "results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=float)
    lines = ["# sn2000ch-clock v0.1.0", "", f"primary outcome (r band): {res['outcome']}", ""]
    for filt, r in res["filters"].items():
        c, t = r.get("control", {}), r.get("test", {})
        lines.append(f"- {filt}: {r['outcome']} | delta_c {r.get('delta_c')} | control S {c.get('S')} "
                     f"on {r.get('control_on')} | test C {t.get('C')} S {t.get('S')} on {r.get('test_on')} "
                     f"off {r.get('test_off')} | delta_t {r.get('delta_t')} S_best {r.get('test_best', {}).get('S')} "
                     f"| R {r.get('R')} +- {r.get('R_err')}")
        p = r.get("period", {})
        lines.append(f"  period fit: linear {p.get('linear')} | quadratic {p.get('quadratic')}")
        lines.append(f"  test peaks {r.get('test_peaks')} | forecast {r.get('forecast')}")
    lines.append("")
    lines.append(f"log: {json.dumps(log)}")
    with open(os.path.join(a.out_dir, "summary.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
