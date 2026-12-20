#!/usr/bin/env python3
"""Belt test, step 5: local-contrast (sideband) test of the belt band (a few minutes).

On each belt plate the candidates in the band |Delta| < w are compared with those in flanking sidebands on the same
plate (w = 0.05: sidebands 0.10-0.30 deg; w = 0.15: 0.25-0.65 deg), scaled by the band/sideband ratio that the same
plate's rotated positions give (keeps the plate's radial profile). This cancels broad structure in the plate frame.
Null distribution: the same statistic for rotated bands, pooled over plates (1000 rotations per plate).
Also reports, for reference, the band/sideband ratio of straight east-west chords at many plate-frame positions on all
plates (belt plates only where the chord is > 0.8 deg from their belt).
Output: results/belt/results_sideband.csv
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from beltlib import *

rng = np.random.default_rng(5); NR = 1000
CONF = [(0.05, 0.10, 0.30), (0.15, 0.25, 0.65)]
PL = plates(); order, S = analysed_plates()
res, ctrl = [], []
for xe in order:
    C0 = candidates(xe); ra0, de0, tm, exp = plate_info(xe, PL)
    C0["xi"], C0["eta"] = tanp(C0.ra.values, C0.dec.values, ra0, de0)
    th = rng.uniform(np.radians(20), np.radians(340), NR)
    isbelt = S.loc[xe, "role"] == "belt"
    for lev in levels_available(S, xe):
        C = C0[select(C0, lev)].reset_index(drop=True); n = len(C)
        if isbelt:
            d0, _ = belt_offset(C.ra.values, C.dec.values, tm)
            x2 = np.outer(np.cos(th), C.xi.values) - np.outer(np.sin(th), C.eta.values)
            y2 = np.outer(np.sin(th), C.xi.values) + np.outer(np.cos(th), C.eta.values)
            dr = np.zeros((NR, n))
            for k0 in range(0, NR if n else 0, 100):
                a, b = untan(x2[k0:k0 + 100].ravel(), y2[k0:k0 + 100].ravel(), ra0, de0)
                dr[k0:k0 + 100] = belt_offset(a, b, tm)[0].reshape(-1, n)
            for w, s1, s2 in CONF:
                bo = (np.abs(d0) < w).sum(); so = ((np.abs(d0) >= s1) & (np.abs(d0) < s2)).sum()
                br = (np.abs(dr) < w).sum(1); sr = ((np.abs(dr) >= s1) & (np.abs(dr) < s2)).sum(1)
                k = br.mean() / sr.mean()
                res.append(dict(plate=xe, level=lev, w=w, band=int(bo), side=int(so), k=k, exp=so * k, rot_band=br, rot_exp=sr * k))
        for c in np.round(np.arange(-1.5, 1.51, 0.1), 2):
            if isbelt:
                a, b = untan(np.zeros(1), np.array([c]), ra0, de0); dd, _ = belt_offset(a, b, tm)
                if abs(dd[0]) < 0.8:
                    continue
            for w, s1, s2 in CONF:
                e = C.eta.values - c
                ctrl.append(dict(plate=xe, level=lev, w=w, c=c, band=int((np.abs(e) < w).sum()),
                                 side=int(((np.abs(e) >= s1) & (np.abs(e) < s2)).sum()), k=w / (s2 - s1)))
    print(xe, "done", flush=True)
R = pd.DataFrame(res); K = pd.DataFrame(ctrl)
out = []
for lev in LEVEL_CODE:
    for w, s1, s2 in CONF:
        Sb = R[(R.level == lev) & (R.w == w)]
        if not len(Sb):
            continue
        ob = Sb.band.sum(); ex = Sb.exp.sum()
        nb = np.sum(np.vstack(Sb.rot_band.values), 0); ne = np.sum(np.vstack(Sb.rot_exp.values), 0)
        stat, nstat = ob - ex, nb - ne
        Kc = K[(K.level == lev) & (K.w == w)]
        out.append(dict(level=lev, halfwidth_deg=w, sideband_deg=f"{s1}-{s2}", plates=len(Sb), band_obs=int(ob), sideband_expected=round(ex, 1),
                        ratio=round(ob / ex, 3), p_excess=round(pval_ge(nstat, stat), 4), p_deficit=round(pval_le(nstat, stat), 4),
                        rot_ratio_mean=round(nb.sum() / ne.sum(), 3),
                        chord_ratio_all_plates=round(Kc.band.sum() / (Kc.side.sum() * Kc.k.mean()), 3), chords=len(Kc),
                        detectable95_excess=round(np.percentile(nstat, 95) - nstat.mean(), 1),
                        per_plate=";".join(f"{r.plate}:{r.band}/{r.exp:.1f}" for _, r in Sb.iterrows())))
O = pd.DataFrame(out); O.to_csv(f"{BRES}/results_sideband.csv", index=False); print(O.drop(columns="per_plate").to_string())
