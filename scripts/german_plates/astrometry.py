"""Re-fit plate astrometry: polynomial pixel -> tangent plane against Gaia DR3 at the plate epoch, grown outwards from
the centre (APPLAUSE DR4 positions are distorted by up to ~1 arcmin off axis on the Hamburg 1 m plates)."""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from viz import cone
def tan(ra, de, r0, d0):
    p, q, p0, q0 = map(np.radians, (ra, de, r0, d0)); den = np.sin(q)*np.sin(q0)+np.cos(q)*np.cos(q0)*np.cos(p-p0)
    return np.c_[np.cos(q)*np.sin(p-p0)/den, (np.sin(q)*np.cos(q0)-np.cos(q)*np.sin(q0)*np.cos(p-p0))/den]*206264.806
def gaia(pid, r):
    g = cone("I/355/gaiadr3", r.ra, r.de, np.hypot(r.f1, r.f2)/2 + 0.15, ["RA_ICRS","DE_ICRS","pmRA","pmDE","Gmag"], {"Gmag": "<19"}, f"dl/gaia_{pid}.tsv.gz", mx=600000)
    for c in g.columns: g[c] = pd.to_numeric(g[c], errors="coerce")
    dt = (r.jd - 2451545)/365.25 - 16.0
    g["ra"] = g.RA_ICRS + g.pmRA.fillna(0)*dt/3.6e6/np.cos(np.radians(g.DE_ICRS)); g["de"] = g.DE_ICRS + g.pmDE.fillna(0)*dt/3.6e6
    return g
def design(u, v, n): return np.stack([u**i * v**(k-i) for k in range(n+1) for i in range(k+1)], 1)
def refit(d, g, r):
    XY = tan(d.ra_icrs.fillna(r.ra).values, d.dec_icrs.fillna(r.de).values, r.ra, r.de)
    G = tan(g.ra.values, g.de.values, r.ra, r.de)
    u = (d.x_source.values - d.x_source.max()/2)/8000; v = (d.y_source.values - d.y_source.max()/2)/8000
    cen = np.hypot(u - 0, v - 0)
    usable = (d.ra_icrs.notna() & (d.flag_clean == 1)).values
    big = usable & (d.isoarea >= d.isoarea[usable].quantile(0.7)).values
    R = np.hypot(*XY.T)
    # start: centre, APPLAUSE positions, bright Gaia stars
    bs = np.flatnonzero((g.Gmag < 17).values); T = cKDTree(G[bs])
    st = big & (R < 1800)
    dist, j = T.query(XY[st]); ok = dist < 8
    idx = np.flatnonzero(st)[ok]; tgt = G[bs[j[ok]]]
    if len(idx) < 15: return None
    coef = np.linalg.lstsq(design(u[idx], v[idx], 1), tgt, rcond=None)[0]
    rp = np.hypot(u, v)
    for rmax, order, tol in [(0.25,1,30),(0.3,2,20),(0.4,3,20),(0.5,3,20),(0.6,3,20),(0.7,4,20),(0.8,4,20),(0.9,5,20),(1.0,5,20),(1.15,5,20),(1.3,6,20),(1.45,6,15),(1.45,7,12),(1.45,7,8),(1.45,7,6)]:
        sel = np.flatnonzero(big & (rp < rmax))
        for _ in range(3):
            pred = design(u[sel], v[sel], coef_order(coef)) @ coef
            dist, j = T.query(pred); ok = dist < tol
            if ok.sum() < 30: break
            A = design(u[sel][ok], v[sel][ok], order); tgt = G[bs[j[ok]]]; w = np.ones(ok.sum())
            for _ in range(4):
                c = np.linalg.lstsq(A*w[:,None], tgt*w[:,None], rcond=None)[0]
                res = np.hypot(*(A @ c - tgt).T); w = (res < max(3*np.median(res), 2.0)).astype(float)
            coef = c
    order = coef_order(coef)
    out = design(u, v, order) @ coef
    pred = out[big]; dist = T.query(pred)[0]
    stats = {"n_match6": int((dist < 6).sum()), "rms": float(np.sqrt(np.mean(dist[dist < 6]**2))) if (dist < 6).any() else np.nan, "nbig": int(big.sum())}
    return out, G, stats
def coef_order(c): return int((np.sqrt(8*len(c)+1) - 3)/2)
def untan(X, r0, d0):
    x, y = np.radians(X[:, 0]/3600*1.0), np.radians(X[:, 1]/3600*1.0); a0, q0 = np.radians(r0), np.radians(d0)
    den = np.cos(q0) - y*np.sin(q0)
    return np.degrees(a0 + np.arctan2(x, den)) % 360, np.degrees(np.arctan2(np.sin(q0) + y*np.cos(q0), np.hypot(x, den)))
