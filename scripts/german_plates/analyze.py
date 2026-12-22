"""Stage 1 on UNSHADOWED plates only: astrometry, cleaning cascade, controls. Writes tables/stage1_*.csv."""
import sys, os, glob; sys.path.insert(0, sys.argv[1]); import numpy as np, pandas as pd
from load import plate; from astrometry import *; from viz import cone
from scipy.spatial import cKDTree
A = pd.read_csv("tables/allow.csv").set_index("plate_id"); P = pd.read_csv("tables/pairs.csv").head(24)
rows, comp, astc, tim, shp, lft, dts, var = [], [], [], [], [], [], [], []
import pickle, time
os.makedirs("dl/res", exist_ok=True); T0 = time.time()
for a, b in P.values:
    ck = f"dl/res/{a}.pkl"
    if os.path.exists(ck):
        for L, x in zip((rows, comp, astc, tim, shp, lft, dts, var), pickle.load(open(ck, "rb"))): L.extend(x)
        continue
    if time.time() - T0 > 420: continue
    n0 = [len(x) for x in (rows, comp, astc, tim, shp, lft, dts, var)]
    if not all(os.path.exists(f"dl/src/{i}_{k}.csv.gz") for i in (a, b) for k in ("calib","raw")): continue
    assert a in A.index and b in A.index
    D = {}
    for pid in (a, b):
        r = A.loc[pid]; g = gaia(pid, r); d, _, _ = plate(pid); res = refit(d, g, r)
        if res is None: print("no astrometry", pid); continue
        X, G, st = res; D[pid] = (r, g, d, X, G, st)
    for pid, other in ((a, b), (b, a)):
        if pid not in D: continue
        r, g, d, X, G, st = D[pid]; R = np.hypot(*X.T)/3600
        TG = cKDTree(G); T = cKDTree(X)
        clean = ((d.flag_clean == 1) & (d.dist_edge > 200) & d.ra_icrs.notna()).values
        true = clean & (d.model_prediction > 0.9).values
        # Gaia completeness on the plate (stars should be there)
        Rg = np.hypot(*G.T)/3600; Tc = cKDTree(X[clean])
        for lo, hi in [(0,.5),(.5,1),(1,1.5),(1.5,2.3)]:
            for g0, g1 in [(8,14),(14,15),(15,16),(16,17),(17,18)]:
                m = (Rg >= lo) & (Rg < hi) & (g.Gmag >= g0).values & (g.Gmag < g1).values
                comp.append((pid, lo, g0, int(m.sum()), int((Tc.query(G[m])[0] < 6).sum())))
        # asteroids
        ast = pd.read_csv(f"dl/ast/{pid}.csv")
        if len(ast):
            S = tan(ast.ra.values, ast.dec.values, r.ra, r.de); ra_ = np.hypot(*S.T)/3600
            V = np.c_[ast.dra_h.values, ast.ddec_h.values]
            inbox = T.query(S)[0] < 400   # inside the imaged area
            for k in np.flatnonzero(inbox):
                star = TG.query(S[k])[0] < 8
                cl = T.query_ball_point(S[k], 8); ch = T.query_ball_point(S[k] + [67, -43], 8)
                astc.append((pid, ast.name[k], ast.V[k], ra_[k], int(any(clean[i] for i in cl)), bool(star), int(any(clean[i] for i in ch)), r.exp_min))
                sp = np.hypot(*V[k]); un = V[k]/sp
                if not star and sp > 15:
                    for i in T.query_ball_point(S[k], 3*sp):
                        off = X[i] - S[k]; along = off @ un; cross = off[0]*un[1] - off[1]*un[0]
                        if clean[i] and abs(cross) < 5 and TG.query(X[i])[0] > 6: dts.append((pid, ast.name[k], ast.V[k], ra_[k], along/sp, cross, sp))
                # time-offset test: a source (not a Gaia star) where the asteroid would be dt hours later
                for dt in [-24,-3,-2,-1,-.5,-.25,0,.25,.5,1,2,3,24]:
                    q = S[k] + V[k]*dt; near = [i for i in T.query_ball_point(q, 8) if clean[i] and TG.query(X[i])[0] > 6]
                    tim.append((pid, dt, int(len(near) > 0), float(ast.V[k]), float(ra_[k])))
        # variables
        vsx = cone("B/vsx/vsx", r.ra, r.de, np.hypot(r.f1, r.f2)/2, ["RAJ2000","DEJ2000","max"], {}, f"dl/vsx_{pid}.tsv.gz")
        if len(vsx):
            Vp = tan(pd.to_numeric(vsx.RAJ2000).values, pd.to_numeric(vsx.DEJ2000).values, r.ra, r.de)
        TV = cKDTree(Vp) if len(vsx) else None
        TA = cKDTree(S) if len(ast) else None
        # cascade
        o = D.get(other)
        Xo = o[3][(o[2].flag_clean == 1).values & o[2].ra_icrs.notna().values]; Xo = tan(*untan(Xo, o[0].ra, o[0].de), r.ra, r.de); To = cKDTree(Xo)
        gm = TG.query(X)[0] < 6; gch = TG.query(X + [47, 31])[0] < 6
        am = TA.query(X)[0] < 20 if TA else np.zeros(len(X), bool)
        vm = TV.query(X)[0] < 10 if TV else np.zeros(len(X), bool)
        pm = To.query(X)[0] < 6; pch = To.query(X + [47, 31])[0] < 6
        # star-likeness within the same plate and annulus: kNN against Gaia-matched images
        xc, yc = d.x_source.max()/2, d.y_source.max()/2
        dth = np.radians(d.theta_source.values) - np.arctan2(d.y_source.values - yc, d.x_source.values - xc)
        F = np.c_[np.log(d.isoarea.clip(1)), np.log(d.flux_max.clip(1e-3)), np.log(d.flux_radius.clip(.1)), (d.a_source/d.b_source.clip(.05)).clip(1,8)]
        orient = np.asarray(np.cos(2*dth)*(1 - (d.b_source/d.a_source).clip(0,1)))
        score = np.full(len(d), np.nan)
        for lo, hi in [(0,.5),(.5,1),(1,1.5),(1.5,3)]:
            m = true & (R >= lo) & (R < hi); star = m & gm
            if star.sum() < 30: continue
            mu, sd = F[m].mean(0), F[m].std(0) + 1e-9; Z = (F - mu)/sd
            Ts, Ta = cKDTree(Z[star]), cKDTree(Z[m]); k = 25
            ds = Ts.query(Z[m], k + 1)[0]; da = Ta.query(Z[m], k + 1)[0]
            isstar = star[m]
            rs = np.where(isstar, ds[:, k], ds[:, k-1]); ra2 = da[:, k]
            score[np.flatnonzero(m)] = 5*np.log(ra2/(rs + 1e-9)) + np.log(star.sum()/m.sum())
            thr = np.median(score[star])   # keeps half of the real stars
            left = m & ~gm & ~pm
            al = lambda s: float(np.mean(orient[s])) if s.sum() else np.nan
            sel = left & (score >= thr) & (R < 1.0)
            ra_s, de_s = untan(X[sel], r.ra, r.de)
            lft.extend(zip([pid]*sel.sum(), ra_s, de_s, R[sel], orient[sel], TG.query(X[sel])[0]))
            shp.append((pid, lo, int(star.sum()), int(left.sum()), int((left & (score >= thr)).sum()), int((left & (score >= np.quantile(score[star], .2))).sum()), al(star), al(left), al(left & (score >= thr))))
        if TV is not None:
            vmax = pd.to_numeric(vsx["max"], errors="coerce").values; Rv = np.hypot(*Vp.T)/3600
            Tc2 = cKDTree(X[clean])
            for k in np.flatnonzero((Rv < 1.0) & (vmax < 17)):
                var.append((pid, float(vmax[k]), float(Rv[k]), int(Tc2.query(Vp[k])[0] < 6), int(Tc2.query(Vp[k] + [67, -43])[0] < 6)))
        for zone, zm in (("r<0.5", R < .5), ("r 0.5-1", (R >= .5) & (R < 1)), ("r>1", R >= 1)):
            s0 = true & zm
            s1 = s0 & ~gm; s2 = s1 & ~am; s3 = s2 & ~vm; s4 = s3 & ~pm
            rows.append((pid, zone, r.exp_min, r.lim, st["rms"], st["n_match6"], int(s0.sum()), int(s1.sum()), int(s2.sum()), int(s3.sum()), int(s4.sum()), int((s0 & gm).sum()), int((s0 & gm & pm).sum()), int((s0 & pch).sum()), int((s0 & gch).sum())))
    pickle.dump([x[n:] for x, n in zip((rows, comp, astc, tim, shp, lft, dts, var), n0)], open(ck, "wb"))
    print("pair done", a, b, flush=True)
def out(x, cols, n): pd.DataFrame(x, columns=cols).to_csv(f"tables/stage1_{n}.csv", index=False)
out(rows, "plate zone exp lim rms nmatch true non_gaia non_ast non_var non_partner stars stars_on_partner chance_partner chance_gaia".split(), "cascade")
out(comp, "plate r g0 ngaia nfound".split(), "completeness")
out(astc, "plate name V r found on_star chance exp".split(), "asteroids")
out(lft, "plate ra dec r orient gaia_dist".split(), "leftovers"); out(dts, "plate name V r dt_h cross sp".split(), "dt"); out(var, "plate vmax r found chance".split(), "variables")
out(tim, "plate dt_h hit V r".split(), "timetest")
out(shp, "plate r nstar left left_starlike50 left_starlike80 align_star align_left align_left_starlike".split(), "shape")
