# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""sn2000ch-clock: frozen grading rules (2026-11-28), Python standard library only.

Question: did the 200.7-day outburst clock of the supernova impostor SN 2000ch in NGC 3432
(Aghakhanloo et al. 2023, MNRAS 521, 1941; arXiv:2212.00113) keep time after the paper,
i.e. in the outbursts it predicted for 2023 onward, and is the period changing?

Input: forced PSF photometry on public ZTF difference images (job.py), one row per exposure:
{"mjd", "filter" ("zg"/"zr"), "key" (field_ccd_quad_filter), "flux" (uJy), "err" (uJy)}.
Everything below was fixed before any ZTF photometry of SN 2000ch was looked at.
"""
import math
import random

# --- the published ephemeris (paper's "red" lines, centre of activity), JD - 2450000 = 1745.44 + 200.7 n
T0_MJD = 51744.94                    # JD 2451745.44
P0 = 200.7                           # days
SPLIT_MJD = T0_MJD + P0 * 40 + P0 / 2  # 59873.29 = 2022-10-29; control before, test from here on
ZTF_START = 58194.0                  # 2018-03-17

# --- target: Gaia DR3 774731840144807168 (G = 20.14), 0.4" from the CBAT position J10524126+3640086
RA = 163.17188956883
DEC = 36.66917559337

# --- frozen constants
HALF = 0.25            # on-window = |phase| < 0.25 (+-50.2 d); off-window = the half cycle after it
A_MIN = 50.0           # uJy; ~0.6 mag above the ~19.5 mag quiescent level (outbursts were 1.1-3.6 mag)
DET_SIG = 5.0          # a detection bin needs x >= max(5 sigma, A_MIN); a window needs >= 2 such bins
MIN_KEY_EPOCHS = 15    # field/ccd/quadrant/filter keys with fewer epochs are dropped
COV_MIN_BINS = 6       # a window is covered with >= 6 nightly bins ...
COV_MIN_SPAN = 40.0    # ... spanning >= 40 d
DELTA_GRID = list(range(-100, 101, 2))  # phase offsets (d) scanned
N_BOOT = 2000
SEED = 20261128
CONTROL_MIN_S = 5.0
CONTROL_MIN_COVERED = 3
TEST_MIN_S = 3.0
SHIFT_MIN_S = 4.0
SHIFT_MIN_D = 25.0
FADE_R = 0.25
MIN_COVERED_ON = 3
ON_FRAC_MIN = 0.5
PERIOD_CHANGE_S = 3.0
PRIMARY = "zr"

# Aghakhanloo et al. 2023, Table 1, peak times (JD - 2450000) of outbursts 5-23 (2008 onward, the
# 200.7 d regime). Used only in the secondary period fit, together with new ZTF test-period peaks.
LIT_PEAKS_JD245 = [
    (5, 4746.6), (6, 4944.4), (7, 5163.7), (8, 5392.4), (9, 5576.8), (10, 5704.4), (11, 6013.4),
    (12, 6354.3), (13, 6777.7), (14, 7047.8), (15, 7827.8), (16, 8166.9), (17, 8534.9), (18, 8764.0),
    (19, 8939.7), (20, 9145.0), (21, 9341.7), (22, 9528.9), (23, 9731.7),
]


def ephem(n, delta=0.0):
    return T0_MJD + P0 * n + delta


def phase(t, delta=0.0):
    u = (t - T0_MJD - delta) / P0
    return u - math.floor(u + 0.5)          # in [-0.5, 0.5)


def cycle_of(t, delta=0.0):
    """Cycle n spans [E_n + delta - P/4, E_n + delta + 3P/4): its on-window and the off-window after it."""
    return int(math.floor((t - T0_MJD - delta) / P0 + HALF))


def cycle_number(t_mjd):
    return int(round((t_mjd - T0_MJD) / P0))


def _median(v):
    s = sorted(v)
    n = len(s)
    if n == 0:
        return float("nan")
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def _percentile(v, q):
    s = sorted(v)
    if not s:
        return float("nan")
    k = (len(s) - 1) * q / 100.0
    lo = int(math.floor(k))
    hi = min(lo + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (k - lo)


def baselines(epochs):
    """Per key: baseline = 25th percentile of its fluxes; floor s0 = 1.4826 MAD of its lower half."""
    by = {}
    for e in epochs:
        by.setdefault(e["key"], []).append(e["flux"])
    out = {}
    for k, f in by.items():
        if len(f) < MIN_KEY_EPOCHS:
            continue
        b = _percentile(f, 25)
        med = _median(f)
        lower = [x for x in f if x <= med]
        s0 = 1.4826 * _median([abs(x - b) for x in lower])
        out[k] = {"b": b, "s0": s0, "n": len(f)}
    return out


def nightly_bins(epochs, filt, base):
    nights = {}
    for e in epochs:
        if e["filter"] != filt or e["key"] not in base:
            continue
        bb = base[e["key"]]
        x = e["flux"] - bb["b"]
        s = math.sqrt(e["err"] ** 2 + bb["s0"] ** 2)
        if not (s > 0 and math.isfinite(x)):
            continue
        nights.setdefault(int(math.floor(e["mjd"])), []).append((e["mjd"], x, s))
    bins = []
    for _, rows in sorted(nights.items()):
        w = [1.0 / s ** 2 for _, _, s in rows]
        sw = sum(w)
        bins.append({"t": sum(wi * t for wi, (t, _, _) in zip(w, rows)) / sw,
                     "x": sum(wi * x for wi, (_, x, _) in zip(w, rows)) / sw,
                     "s": 1.0 / math.sqrt(sw), "n": len(rows)})
    return bins


def contrast(bins, delta):
    on = [b for b in bins if abs(phase(b["t"], delta)) < HALF]
    off = [b for b in bins if abs(phase(b["t"], delta)) >= HALF]
    if len(on) < 3 or len(off) < 3:
        return None
    c = sum(b["x"] for b in on) / len(on) - sum(b["x"] for b in off) / len(off)
    san = math.sqrt(sum(b["s"] ** 2 for b in on) / len(on) ** 2 + sum(b["s"] ** 2 for b in off) / len(off) ** 2)
    return {"C": c, "sigma_an": san, "n_on": len(on), "n_off": len(off)}


def boot_sigma(bins, delta, seed=None, n_boot=None):
    seed = SEED if seed is None else seed
    n_boot = N_BOOT if n_boot is None else n_boot
    cyc = {}
    for b in bins:
        cyc.setdefault(cycle_of(b["t"], delta), []).append(b)
    keys = sorted(cyc)
    if len(keys) < 2:
        return float("inf")
    rng = random.Random(seed)
    vals = []
    for _ in range(n_boot):
        pick = [b for k in (rng.choice(keys) for _ in keys) for b in cyc[k]]
        r = contrast(pick, delta)
        if r is not None:
            vals.append(r["C"])
    if len(vals) < 10:
        return float("inf")
    m = sum(vals) / len(vals)
    return math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1))


def significance(bins, delta):
    r = contrast(bins, delta)
    if r is None:
        return {"delta": delta, "C": None, "sigma": None, "S": None}
    sb = boot_sigma(bins, delta)
    sig = max(r["sigma_an"], sb)
    return {"delta": delta, "C": r["C"], "sigma": sig, "sigma_boot": sb, "sigma_an": r["sigma_an"],
            "S": r["C"] / sig if sig > 0 and math.isfinite(sig) else None, "n_on": r["n_on"], "n_off": r["n_off"]}


def scan(bins):
    rows = []
    for d in DELTA_GRID:
        r = contrast(bins, d)
        rows.append({"delta": d, "C": None if r is None else r["C"]})
    ok = [r for r in rows if r["C"] is not None]
    if not ok:
        return rows, None
    best = max(ok, key=lambda r: (r["C"], -abs(r["delta"])))
    return rows, best["delta"]


def windows(bins, delta, t_lo, t_hi):
    out = []
    if not bins:
        return out
    n_lo = cycle_of(t_lo, delta) - 1
    n_hi = cycle_of(t_hi, delta) + 1
    for n in range(n_lo, n_hi + 1):
        c = ephem(n, delta)
        for kind, a, z in (("on", c - HALF * P0, c + HALF * P0), ("off", c + HALF * P0, c + (1 - HALF) * P0)):
            if a < t_lo or z > t_hi:
                continue
            inside = [b for b in bins if a <= b["t"] < z]
            span = (max(b["t"] for b in inside) - min(b["t"] for b in inside)) if inside else 0.0
            det = [b for b in inside if b["x"] >= max(DET_SIG * b["s"], A_MIN)]
            pk = max(inside, key=lambda b: b["x"]) if inside else None
            out.append({"n": n, "kind": kind, "start": a, "end": z, "n_bins": len(inside), "span": span,
                        "covered": len(inside) >= COV_MIN_BINS and span >= COV_MIN_SPAN,
                        "n_det_bins": len(det), "detected": len(det) >= 2,
                        "peak_t": pk["t"] if pk else None, "peak_x": pk["x"] if pk else None,
                        "peak_s": pk["s"] if pk else None})
    return out


def frac(ws, kind):
    cov = [w for w in ws if w["kind"] == kind and w["covered"]]
    det = sum(1 for w in cov if w["detected"])
    return {"n_covered": len(cov), "n_detected": det, "frac": det / len(cov) if cov else None}


def _solve(A, b):
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i]))
        M[i], M[p] = M[p], M[i]
        if abs(M[i][i]) < 1e-300:
            raise ValueError("singular")
        for r in range(n):
            if r != i:
                f = M[r][i] / M[i][i]
                for c in range(i, n + 1):
                    M[r][c] -= f * M[i][c]
    return [M[i][n] / M[i][i] for i in range(n)]


def _inv(A):
    n = len(A)
    cols = []
    for j in range(n):
        e = [1.0 if i == j else 0.0 for i in range(n)]
        cols.append(_solve(A, e))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def polyfit(ns, ts, deg):
    """Least squares t = sum_k c_k (n - nbar)^k; errors scaled by the residual scatter."""
    nbar = sum(ns) / len(ns)
    X = [[(n - nbar) ** k for k in range(deg + 1)] for n in ns]
    XtX = [[sum(X[r][i] * X[r][j] for r in range(len(ns))) for j in range(deg + 1)] for i in range(deg + 1)]
    Xty = [sum(X[r][i] * ts[r] for r in range(len(ns))) for i in range(deg + 1)]
    c = _solve(XtX, Xty)
    res = [ts[r] - sum(c[k] * X[r][k] for k in range(deg + 1)) for r in range(len(ns))]
    dof = max(1, len(ns) - deg - 1)
    s2 = sum(v * v for v in res) / dof
    cov = _inv(XtX)
    err = [math.sqrt(max(0.0, s2 * cov[k][k])) for k in range(deg + 1)]
    return {"nbar": nbar, "coef": c, "err": err, "rms": math.sqrt(s2), "n": len(ns), "residuals": res}


def period_fit(test_peaks):
    """Secondary: paper's peaks 5-23 plus new ZTF test-period peaks -> P, and quadratic term q = dP/dn."""
    pts = [(cycle_number(jd + 49999.5), jd + 49999.5, "paper") for _, jd in LIT_PEAKS_JD245]
    pts += [(n, t, "ztf-test") for n, t in test_peaks]
    ns = [p[0] for p in pts]
    ts = [p[1] for p in pts]
    out = {"points": [{"n": n, "t": t, "src": s} for n, t, s in pts]}
    if len(set(ns)) >= 3:
        lin = polyfit(ns, ts, 1)
        out["linear"] = {"P": lin["coef"][1], "P_err": lin["err"][1], "rms": lin["rms"], "n": lin["n"]}
    if len(set(ns)) >= 4:
        q = polyfit(ns, ts, 2)
        qq = 2 * q["coef"][2]          # t = a + P m + (q/2) m^2  ->  dP/dn = q
        qe = 2 * q["err"][2]
        out["quadratic"] = {"P_at_nbar": q["coef"][1], "nbar": q["nbar"], "dP_dn": qq, "dP_dn_err": qe,
                            "Pdot": qq / P0, "Pdot_err": qe / P0, "S": abs(qq) / qe if qe > 0 else None,
                            "rms": q["rms"]}
        out["period_change"] = bool(qe > 0 and abs(qq) / qe >= PERIOD_CHANGE_S)
    return out


def grade_filter(epochs, filt, base=None):
    base = base if base is not None else baselines(epochs)
    bins = nightly_bins(epochs, filt, base)
    ctrl = [b for b in bins if ZTF_START <= b["t"] < SPLIT_MJD]
    test = [b for b in bins if b["t"] >= SPLIT_MJD]
    res = {"filter": filt, "n_bins_control": len(ctrl), "n_bins_test": len(test)}
    scan_c, dc = scan(ctrl)
    res["scan_control"] = scan_c
    if dc is None:
        res["outcome"] = "CONTROL_FAIL"
        res["why"] = "too few control bins"
        return res, bins
    res["delta_c"] = dc
    sc = significance(ctrl, dc)
    wc = windows(ctrl, dc, ZTF_START, SPLIT_MJD)
    onc, offc = frac(wc, "on"), frac(wc, "off")
    res.update({"control": sc, "control_on": onc, "control_off": offc, "windows_control": wc})
    control_ok = (sc["S"] is not None and sc["S"] >= CONTROL_MIN_S and onc["n_covered"] >= CONTROL_MIN_COVERED
                  and onc["frac"] is not None and onc["frac"] >= ON_FRAC_MIN)
    res["control_ok"] = control_ok
    t_end = (max(b["t"] for b in test) + 1.0) if test else SPLIT_MJD
    wt = windows(test, dc, SPLIT_MJD, t_end)
    ont, offt = frac(wt, "on"), frac(wt, "off")
    st = significance(test, dc)
    scan_t, dt = scan(test)
    stb = significance(test, dt) if dt is not None else {"S": None, "C": None}
    res.update({"test": st, "test_on": ont, "test_off": offt, "windows_test": wt, "scan_test": scan_t,
                "delta_t": dt, "test_best": stb})
    R = sR = None
    if st["C"] is not None and sc["C"]:
        R = st["C"] / sc["C"]
        sR = math.sqrt((st["sigma"] / sc["C"]) ** 2 + (st["C"] * sc["sigma"] / sc["C"] ** 2) ** 2)
    res["R"], res["R_err"] = R, sR
    any_det = any(w["detected"] for w in wt if w["covered"])
    if not control_ok:
        out = "CONTROL_FAIL"
    elif ont["n_covered"] < MIN_COVERED_ON:
        out = "INCONCLUSIVE_COVERAGE"
    elif st["S"] is not None and st["S"] >= TEST_MIN_S and ont["frac"] >= ON_FRAC_MIN:
        out = "CLOCK_KEPT"
    elif (stb.get("S") is not None and stb["S"] >= SHIFT_MIN_S and dt is not None
          and abs(dt - dc) > SHIFT_MIN_D):
        out = "CLOCK_SHIFTED"
    elif not any_det:
        out = "OUTBURSTS_STOPPED"
    elif R is not None and R + 3 * sR < FADE_R:
        out = "OUTBURSTS_FADED"
    elif any_det:
        out = "OUTBURSTS_UNPHASED"
    else:
        out = "INCONCLUSIVE"
    res["outcome"] = out
    test_peaks = [(w["n"], w["peak_t"]) for w in wt if w["kind"] == "on" and w["covered"] and w["detected"]]
    ctrl_peaks = [(w["n"], w["peak_t"]) for w in wc if w["kind"] == "on" and w["covered"] and w["detected"]]
    res["test_peaks"] = test_peaks
    lit = {cycle_number(jd + 49999.5): jd + 49999.5 for _, jd in LIT_PEAKS_JD245}
    res["control_peak_vs_paper"] = [{"n": n, "ztf": t, "paper": lit[n], "diff": t - lit[n]}
                                    for n, t in ctrl_peaks if n in lit]
    res["period"] = period_fit(test_peaks)
    # forecast of the next three on-windows, centred at E_n + delta_c
    last_n = cycle_of(t_end, dc)
    res["forecast"] = [{"n": n, "on_centre": ephem(n, dc), "on_start": ephem(n, dc) - HALF * P0,
                        "on_end": ephem(n, dc) + HALF * P0} for n in range(max(48, last_n + 1), max(48, last_n + 1) + 3)]
    return res, bins


def grade(epochs):
    base = baselines(epochs)
    out = {"keys": base, "filters": {}}
    for f in ("zr", "zg"):
        r, _ = grade_filter(epochs, f, base)
        out["filters"][f] = r
    out["outcome"] = out["filters"][PRIMARY]["outcome"]
    return out
