#!/usr/bin/env python3
"""Belt test, step 8: aligned pairs conditional on the band counts, and the pooled belt-offset profile (~1 min).

Pairs: inside the band |Delta| < w on each belt plate, count pairs whose belt offsets agree within 3" (lined up along
the belt). Expected = sum over plates of C(n,2) x P(|U1-U2| < 3") for n uniform offsets in the band (n = that plate's
band count), so the plate-frame band excess does not inflate it. p from 20,000 simulations of uniform offsets.
Profile: candidates per 0.05-deg bin of Delta over +-0.8 deg, observed / rotation-null mean (200 rotations), pooled
separately over plates whose belt crosses within 0.5 deg of the plate centre and the others.
Outputs: results/belt/results_pairs_conditional.csv, results/belt/profile.csv
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from beltlib import *

PL = plates(); order, S = analysed_plates()
belt = [x for x in order if S.loc[x, "role"] == "belt"]
D3 = 3 / 3600
rng = np.random.default_rng(8); NSIM = 20000
rows = []
dobs = {}
for xe in belt:
    C = candidates(xe); ra0, de0, tm, exp = plate_info(xe, PL)
    dobs[xe] = (belt_offset(C.ra.values, C.dec.values, tm)[0], C.level.values)
for lev, code in LEVEL_CODE.items():
    for w in (0.05, 0.15, 0.5):
        pr = D3 / w - D3 * D3 / (4 * w * w)
        obs = 0; ns = []
        for xe in belt:
            if lev not in levels_available(S, xe):
                continue
            d, L = dobs[xe]; v = np.sort(d[(L >= code) & (np.abs(d) < w)])
            obs += int(sum(((v[i + 1:] - v[i]) < D3).sum() for i in range(len(v)))); ns.append(len(v))
        ns = np.array(ns); exp_ = float((ns * (ns - 1) / 2 * pr).sum())
        # simulation: pairs among n uniform offsets ~ for each plate, count via sorted gaps (exact pair count)
        sim = np.zeros(NSIM)
        for n in ns[ns > 1]:
            u_ = np.sort(rng.uniform(-w, w, (NSIM, n)), axis=1)
            for g in range(1, n):
                dd = u_[:, g:] - u_[:, :-g]
                m = (dd < D3).sum(1)
                if not m.any():
                    break
                sim += m
        rows.append(dict(level=lev, halfwidth_deg=w, plates=len(ns), band_cands=int(ns.sum()), pairs_obs=obs,
                         pairs_expected=round(exp_, 1), ratio=round(obs / exp_, 3), p_excess=round(pval_ge(sim, obs), 4)))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(f"{BRES}/results_pairs_conditional.csv", index=False)

rng = np.random.default_rng(2); NR = 200
bins = np.arange(-0.8, 0.81, 0.05); prof = []
for lev in ["vasco_like_noblue", "vasco_like", "strict"]:
    acc = {}
    for xe in belt:
        if lev not in levels_available(S, xe):
            continue
        C = candidates(xe); C = C[select(C, lev)]; ra0, de0, tm, exp = plate_info(xe, PL)
        xi, eta = tanp(C.ra.values, C.dec.values, ra0, de0); d, _ = belt_offset(C.ra.values, C.dec.values, tm)
        et = np.linspace(-1.5, 1.5, 3001); a, b = untan(np.zeros_like(et), et, ra0, de0); c = et[np.argmin(np.abs(belt_offset(a, b, tm)[0]))]
        th = rng.uniform(np.radians(20), np.radians(340), NR)
        x2 = np.outer(np.cos(th), xi) - np.outer(np.sin(th), eta); y2 = np.outer(np.sin(th), xi) + np.outer(np.cos(th), eta)
        a, b = untan(x2.ravel(), y2.ravel(), ra0, de0); dr, _ = belt_offset(a, b, tm)
        g = "belt_within_0.5deg_of_plate_centre" if abs(c) < 0.5 else "belt_off_centre"
        r = acc.setdefault(g, [0, 0, 0]); r[0] += np.histogram(d, bins)[0]; r[1] += np.histogram(dr, bins)[0] / NR; r[2] += 1
    for g, (o, n, k) in acc.items():
        for x, oo, nn in zip(bins[:-1] + 0.025, o, n):
            prof.append(dict(level=lev, group=g, plates=k, delta_deg=round(x, 3), obs=int(oo), rot_null=round(nn, 1), ratio=round(oo / max(nn, 1e-9), 3)))
P = pd.DataFrame(prof); P.to_csv(f"{BRES}/profile.csv", index=False)
for (lev, g), q in P.groupby(["level", "group"], sort=False):
    print(lev, g, q.plates.iloc[0], "plates:", " ".join(f"{r.delta_deg:+.2f}:{r.ratio:.2f}" for _, r in q.iterrows()))
