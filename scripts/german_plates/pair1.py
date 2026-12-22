import sys; sys.path.insert(0, sys.argv[1]); import numpy as np, pandas as pd
from load import *; from viz import cone
from scipy.spatial import cKDTree
A = pd.read_csv("tables/allow.csv").set_index("plate_id"); a, b = 16528, 16529; r = A.loc[a]
def xy(ra, de):
    p, q, p0, q0 = map(np.radians, (ra, de, r.ra, r.de)); den = np.sin(q)*np.sin(q0)+np.cos(q)*np.cos(q0)*np.cos(p-p0)
    return np.c_[np.cos(q)*np.sin(p-p0)/den, (np.sin(q)*np.cos(q0)-np.cos(q)*np.sin(q0)*np.cos(p-p0))/den]*206265
g = cone("I/355/gaiadr3", r.ra, r.de, 0, [], {}, f"dl/gaia_{a}.tsv.gz")
for c in g.columns: g[c] = pd.to_numeric(g[c], errors="coerce")
dt = (r.jd - 2451545)/365.25 - 16
g["ra"] = g.RA_ICRS + g.pmRA.fillna(0)*dt/3.6e6/np.cos(np.radians(g.DE_ICRS)); g["de"] = g.DE_ICRS + g.pmDE.fillna(0)*dt/3.6e6
G = xy(g.ra.values, g.de.values); TG = cKDTree(G); Rg = np.hypot(*G.T)/3600
P = {}
for pid in (a, b):
    d, _, _ = plate(pid); d = d[d.ra_icrs.notna()]
    d = d[(d.flag_clean == 1) & (d.dist_edge > 200)].reset_index(drop=True)
    X = xy(d.ra_icrs.values, d.dec_icrs.values); d["R"] = np.hypot(*X.T)/3600; P[pid] = (d, X, cKDTree(X))
for pid in (a, b):
    d, X, T = P[pid]; o = b if pid == a else a
    print("== plate", pid, "exp", A.loc[pid].exp_min, "lim", round(A.loc[pid].lim, 1))
    for lo, hi in [(0, .5), (.5, 1), (1, 1.5), (1.5, 2.3)]:
        row = []
        for g0, g1 in [(0, 14), (14, 15), (15, 16), (16, 17), (17, 18)]:
            m = (Rg >= lo) & (Rg < hi) & (g.Gmag >= g0).values & (g.Gmag < g1).values
            row.append((int(m.sum()), round(float((T.query(G[m])[0] < 8).mean()), 2) if m.sum() else None))
        print(f"completeness r {lo}-{hi}:", row)
    for name, mm in [("model>.9", d.model_prediction > 0.9), ("model>.9 flags0", (d.model_prediction > 0.9) & (d.sextractor_flags == 0)), ("model<.1", d.model_prediction < 0.1)]:
        x = X[mm.values]; m8 = TG.query(x)[0] < 8
        inpair = P[o][2].query(x)[0] < 8
        chance = P[o][2].query(x + [97, 61])[0] < 8
        print(f"{name}: n={mm.sum()} gaia8={m8.mean():.3f} on_partner={inpair.mean():.3f} (shifted {chance.mean():.3f}); of non-Gaia: on_partner={inpair[~m8].mean():.3f}; non-Gaia and not on partner={int((~m8 & ~inpair).sum())}")
