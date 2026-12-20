#!/usr/bin/env python3
"""Belt test, step 7: the broad +-0.5 deg band against the same plate-frame strip on the 20 control plates (~1 min).

For each belt plate, the straight east-west chord at its belt offset c (width +-0.5 deg): obs / rotation-null on the
belt plate, and the same chord's obs / rotation-null summed over the control plates. matched_pred = belt-plate
rotation null x control ratio. Shows that the rotation-null "excess" in broad bands is a plate-frame effect.
Output: results/belt/results_broad_control.csv (per belt plate), totals printed and in the README.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from beltlib import *

rng = np.random.default_rng(3); NR = 1000; W = 0.5
PL = plates(); order, S = analysed_plates()
belt = [x for x in order if S.loc[x, "role"] == "belt"]; ctrl = [x for x in order if S.loc[x, "role"] != "belt"]
cs = {}
for xe in belt:
    ra0, de0, tm, exp = plate_info(xe, PL)
    et = np.linspace(-1.5, 1.5, 3001); a, b = untan(np.zeros_like(et), et, ra0, de0)
    cs[xe] = et[np.argmin(np.abs(belt_offset(a, b, tm)[0]))]
D = {}
for xe in belt + ctrl:
    C = candidates(xe); ra0, de0, tm, exp = plate_info(xe, PL)
    C["xi"], C["eta"] = tanp(C.ra.values, C.dec.values, ra0, de0); D[xe] = C
rows = []
for lev in ["strict", "vasco_like", "vasco_like_noblue"]:
    for xe in belt:
        c = cs[xe]; tot_o = tot_n = 0
        for k in [xe] + ctrl:
            if lev not in levels_available(S, k):
                continue
            C = D[k][select(D[k], lev)]; th = rng.uniform(np.radians(20), np.radians(340), NR)
            y2 = np.outer(np.sin(th), C.xi.values) + np.outer(np.cos(th), C.eta.values)
            o = (np.abs(C.eta - c) < W).sum(); n = (np.abs(y2 - c) < W).sum(1).mean()
            if k == xe:
                bo, bn = o, n
            else:
                tot_o += o; tot_n += n
        rows.append(dict(level=lev, plate=xe, c=round(c, 2), belt_obs=int(bo), belt_rot=round(bn, 1), belt_ratio=round(bo / bn, 3),
                         ctrl_ratio_same_chord=round(tot_o / tot_n, 3), matched_pred=round(bn * tot_o / tot_n, 1)))
R = pd.DataFrame(rows); R.to_csv(f"{BRES}/results_broad_control.csv", index=False)
T = R.groupby("level", sort=False).agg(obs=("belt_obs", "sum"), rot=("belt_rot", "sum"), pred=("matched_pred", "sum"))
T["ratio_vs_rotation"] = (T.obs / T.rot).round(3); T["ratio_vs_matched"] = (T.obs / T.pred).round(3); print(T)
