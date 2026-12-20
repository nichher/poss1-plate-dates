#!/usr/bin/env python3
"""Belt test, step 6: matched plate-position test (a few minutes).

The belt crosses each belt plate along a near east-west chord at plate-frame offset c (tangent-plane eta). Candidate
density depends on position in the plate frame, so the belt band is compared with the SAME chord (same c, same width w)
on the 20 control plates and on belt plates far from their belt (> 0.3 deg + w):
  expected(belt plate) = rotation-null count of its belt band x (obs / rotation-null) of matching chords elsewhere.
Uncertainty: bootstrap over the control plates (4000 resamples) plus the belt plates' rotation-null scatter.
Outputs: results/belt/matched_raw.csv.gz (per plate, level, chord), results/belt/results_matched.csv
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from beltlib import *

NR = 1000; rng = np.random.default_rng(11)
PL = plates(); order, S = analysed_plates()
CG = np.round(np.arange(-1.5, 1.51, 0.05), 2)
cs = {}
for xe in order:
    if S.loc[xe, "role"] != "belt":
        continue
    ra0, de0, tm, exp = plate_info(xe, PL)
    et = np.linspace(-1.5, 1.5, 3001); a, b = untan(np.zeros_like(et), et, ra0, de0)
    cs[xe] = et[np.argmin(np.abs(belt_offset(a, b, tm)[0]))]
rows = []
for xe in order:
    C0 = candidates(xe); ra0, de0, tm, exp = plate_info(xe, PL)
    C0["xi"], C0["eta"] = tanp(C0.ra.values, C0.dec.values, ra0, de0)
    th = rng.uniform(np.radians(20), np.radians(340), NR)
    cl = sorted(set(list(CG) + ([round(cs[xe], 3)] if xe in cs else [])))
    for lev in levels_available(S, xe):
        C = C0[select(C0, lev)]
        y2 = np.sort(np.outer(np.sin(th), C.xi.values) + np.outer(np.cos(th), C.eta.values), axis=1)
        flat = (y2 + 10.0 * np.arange(NR)[:, None]).ravel()      # rows offset so one searchsorted serves all rotations
        e = np.sort(C.eta.values)
        for c in cl:
            for w in (0.05, 0.15):
                o = int(np.searchsorted(e, c + w, "left") - np.searchsorted(e, c - w, "right"))
                off = 10.0 * np.arange(NR)
                n = np.searchsorted(flat, c + w + off, "left") - np.searchsorted(flat, c - w + off, "right")
                rows.append(dict(plate=xe, level=lev, c=c, w=w, obs=o, null=n.mean(), nullsd=n.std(),
                                 belt=bool(xe in cs and abs(c - cs[xe]) < 1e-6), near=bool(xe in cs and abs(c - cs[xe]) < 0.3 + w)))
    print(xe, "done", flush=True)
R = pd.DataFrame(rows)
R.to_csv(f"{BRES}/matched_raw.csv.gz", index=False, float_format="%.4f", compression={"method": "gzip", "mtime": 0})

rng = np.random.default_rng(1)
out = []
for (lev, w), Sx in R.groupby(["level", "w"], sort=False):
    Bt = Sx[Sx.belt]; ctrl = Sx[~Sx.near]
    if not len(Bt):
        continue
    cplates = ctrl.plate.unique(); cp = {p: i for i, p in enumerate(cplates)}
    O = np.zeros((len(Bt), len(cplates))); N = np.zeros_like(O)
    for j, (_, b) in enumerate(Bt.iterrows()):
        g = ctrl[np.abs(ctrl.c - b.c) <= 0.051].groupby("plate")[["obs", "null"]].sum()
        for p, r in g.iterrows():
            O[j, cp[p]] = r.obs; N[j, cp[p]] = r.null
    f = O.sum(1) / N.sum(1); pred = (Bt.null.values * f).sum(); obs = Bt.obs.sum()
    boot = []
    for it in range(4000):
        idx = rng.integers(0, len(cplates), len(cplates)); ff = O[:, idx].sum(1) / np.maximum(N[:, idx].sum(1), 1e-9)
        boot.append((Bt.null.values * ff).sum() + rng.normal(0, np.sqrt((Bt.nullsd.values ** 2).sum())))
    boot = np.array(boot)
    out.append(dict(level=lev, halfwidth_deg=w, belt_plates=len(Bt), obs=int(obs), rot_null=round(Bt.null.sum(), 1),
                    matched_pred=round(pred, 1), ratio=round(obs / pred, 3), pred_sd=round(boot.std(), 1),
                    p_excess=round(pval_ge(boot, obs), 4), p_deficit=round(pval_le(boot, obs), 4),
                    detectable95=round(np.percentile(boot, 95) - boot.mean(), 1), comparison_plates=len(cplates)))
O = pd.DataFrame(out); O.to_csv(f"{BRES}/results_matched.csv", index=False); print(O.to_string())
