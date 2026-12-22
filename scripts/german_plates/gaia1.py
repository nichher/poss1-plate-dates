import sys; sys.path.insert(0, sys.argv[1]); import numpy as np, pandas as pd
from load import *; from viz import cone
from scipy.spatial import cKDTree
A = pd.read_csv("tables/allow.csv").set_index("plate_id"); pid = int(sys.argv[2]); r = A.loc[pid]
rad = np.hypot(r.f1, r.f2)/2 + 0.15
g = cone("I/355/gaiadr3", r.ra, r.de, rad, ["RA_ICRS","DE_ICRS","pmRA","pmDE","Gmag"], {"Gmag": "<20.5"}, f"dl/gaia_{pid}.tsv.gz")
for c in g.columns: g[c] = pd.to_numeric(g[c], errors="coerce")
year = 2000 + (r.jd - 2451545)/365.25; dt = year - 2016.0
g["ra"] = g.RA_ICRS + g.pmRA.fillna(0)*dt/3.6e6/np.cos(np.radians(g.DE_ICRS)); g["de"] = g.DE_ICRS + g.pmDE.fillna(0)*dt/3.6e6
d, _, _ = plate(pid); d = d[d.ra_icrs.notna()]
def xy(ra, de):
    a, b, a0, b0 = map(np.radians, (ra, de, r.ra, r.de)); den = np.sin(b)*np.sin(b0)+np.cos(b)*np.cos(b0)*np.cos(a-a0)
    return np.c_[np.cos(b)*np.sin(a-a0)/den, (np.sin(b)*np.cos(b0)-np.cos(b)*np.sin(b0)*np.cos(a-a0))/den]*206265
S = xy(d.ra_icrs.values, d.dec_icrs.values); G = xy(g.ra.values, g.de.values); T = cKDTree(G)
good = ((d.model_prediction > 0.9) & (d.flag_clean == 1) & (d.sextractor_flags < 4)).values
dist, j = T.query(S)
print("gaia", len(g), "g<18", int((g.Gmag < 18).sum()), "good", good.sum())
for t in (3, 6, 10, 20): print(t, "arcsec: frac", round((dist[good] < t).mean(), 3))
# offset histogram of all pairs within 60 arcsec, by quadrant and radius
bright = good & (d.natmag.values < 17)
m = d.natmag.values
print("good natmag q", np.nanquantile(m[good], [.05,.25,.5,.75,.95]).round(1))
pairs = T.query_ball_point(S[bright], 40)
GB = g.Gmag.values
R = np.hypot(*S.T)
for lo, hi in [(0, .5), (.5, 1), (1, 1.5), (1.5, 2.5)]:
    for q in range(4):
        sel = [k for k, i in enumerate(np.flatnonzero(bright)) if lo*3600 <= R[i] < hi*3600 and (S[i,0] > 0)*2 + (S[i,1] > 0) == q]
        if len(sel) < 8: continue
        off = np.concatenate([G[[j_ for j_ in pairs[k] if GB[j_] < 18]] - S[np.flatnonzero(bright)[k]] for k in sel] or [np.zeros((0,2))])
        if len(off) < 5: continue
        H, xe, ye = np.histogram2d(*off.T, bins=40, range=[[-40,40]]*2)
        i, k_ = np.unravel_index(H.argmax(), H.shape)
        print(f"r {lo}-{hi} q{q}: n={len(sel)} peak {H.max():.0f} at ({(xe[i]+1):.0f},{(ye[k_]+1):.0f}) mean-bin {H.mean():.1f}")
