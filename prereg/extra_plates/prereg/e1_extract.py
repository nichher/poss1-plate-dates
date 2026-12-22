#!/usr/bin/env python3
"""Extra plates, step 1: extract flash candidates from the public DSS scan of one POSS-I plate (E or O).

Same detector, plate solution and cuts as scripts/belt (beltlib.detect, platepos, level_code). The blue-plate
check of the belt pipeline is left out and the shape cuts are applied before the catalogue match. Levels written: strict, strict_ir, vasco_like (see beltlib.LEVEL_CODE).
BLINDED: this script reads no umbra fraction and prints no counts. Output: <out>/<plate>.csv.gz (candidates), <plate>.json (quality).
Usage: python -I e1_extract.py PLATE RA0 DEC0 OUTDIR
"""
import os, sys, json, time, traceback
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "belt"))
from beltlib import *
from astropy.io import fits
STEP, RMAX = 0.95, 3.3


def rows_of(b):
    L = [l.rstrip("\n").split("\t") for l in b.decode("utf-8", "ignore").splitlines() if not l.startswith("#") and l.strip()]
    if len(L) < 3: return []
    return L[3:]


def box(src, cols, ra, dec, size, cons):
    for k in range(4):
        b = get(VIZIER_ASU, params={"-source": src, "-c.ra": f"{ra:.6f}", "-c.dec": f"{dec:.6f}", "-c.bm": f"{size}", "-out": cols, "-out.max": "unlimited", **cons}, timeout=300)
        if b"#INFO" in b and b"****" not in b: return rows_of(b)
        time.sleep(10 * (k + 1))
    raise RuntimeError("catalogue error " + src)


def near(cat, ra, dec):
    """Separation (arcsec) to the nearest catalogue position (999 if the catalogue box is empty)."""
    if not len(cat) or not len(ra): return np.full(len(ra), 999.)
    return np.degrees(cKDTree(uv(cat[:, 0], cat[:, 1])).query(uv(ra, dec))[0]) * 3600


def arr(R, n):
    return np.array([[float(v) if v.strip() else 99. for v in r[-n:]] for r in R if r[-n].strip()]).reshape(-1, n)


def main(plate, ra0, de0, out):
    band = plate[1]; survey = "poss1_red" if band == "E" else "poss1_blue"
    tmp = os.path.join(out, "tmp_" + plate); os.makedirs(tmp, exist_ok=True); t00 = time.time()
    rows, foot, metas, fails = [], [], [], []
    for i in range(-3, 4):
        for j in range(-3, 4):
            if np.hypot(i, j) * STEP > RMAX: continue
            tra, tde = untan(np.array([i * STEP]), np.array([j * STEP]), ra0, de0); tra, tde = float(tra[0]), float(tde[0])
            try:
                fn = dss_cutout(survey, tra, tde, 60, f"{tmp}/t.fits")
                with fits.open(fn) as f: h = f[0].header; im = f[0].data.astype(np.float32)
                os.remove(fn)
                m = dict(i=i, j=j, region=h.get("REGION"), date=h.get("DATE-OBS"), exp=h.get("EXPOSURE"), label=h.get("PLTLABEL"), emul=h.get("EMULSION")); metas.append(m)
                if h.get("REGION") != plate: continue
                b = 2 if h.get("XPIXELSZ", 25) < 20 else 1; m["pixel_um"] = h.get("XPIXELSZ")
                if b == 2:
                    H, Wd = im.shape[0] // 2 * 2, im.shape[1] // 2 * 2; im = im[:H, :Wd].reshape(H // 2, 2, Wd // 2, 2).mean(axis=(1, 3))
                d = detect(im)
                X = pd.DataFrame(d); px, py = X.x.values * b + (b - 1) / 2, X.y.values * b + (b - 1) / 2
                X["ra"], X["dec"] = platepos(h, px, py)
                gy, gx = np.mgrid[16:im.shape[0]:32, 16:im.shape[1]:32]; g = im[gy, gx] > 0
                foot.append(np.c_[platepos(h, gx[g] * float(b), gy[g] * float(b))])
                T = cKDTree(uv(X.ra.values, X.dec.values)); X["nn10"] = [len(v) - 1 for v in T.query_ball_point(uv(X.ra.values, X.dec.values), np.radians(10 / 3600))]
                X["edge"] = np.minimum.reduce([X.x, X.y, im.shape[1] - 1 - X.x, im.shape[0] - 1 - X.y])
                m["ndet"] = len(X); m["noise"] = float(X.noise.iloc[0]); m["fwhm_med"] = float(X.fwhm[(X.peak / X.noise > 25) & (X.elong < 1.2)].median())
                snr = X.peak / X.noise
                X = X[(X.nn10 == 0) & (X.npix >= 6) & (X.elong < 1.3) & (snr >= 8) & (X.fwhm >= 1.5) & (X.fwhm <= 5) & (X.edge > 30)].reset_index(drop=True)
                m["nshape"] = len(X)
                G = arr(box("I/355/gaiadr3", "RA_ICRS,DE_ICRS,Gmag", tra, tde, 68, {}), 3)
                P1 = arr(box("II/349/ps1", "RAJ2000,DEJ2000", tra, tde, 62, {}), 2)
                if len(G) < 100 or len(P1) < 100: raise RuntimeError("catalogue box nearly empty")
                X = X[(near(G, X.ra.values, X.dec.values) > 5) & (near(P1, X.ra.values, X.dec.values) > 5)].reset_index(drop=True)
                G = G[G[:, 2] < 14]
                if len(G) and len(X):
                    k = min(5, len(G)); dd, ii = cKDTree(uv(G[:, 0], G[:, 1])).query(uv(X.ra.values, X.dec.values), k=k); dd, ii = dd.reshape(len(X), k), ii.reshape(len(X), k)
                    X = X[~np.any(np.degrees(dd) * 3600 < np.clip(20 + 12 * (14 - G[:, 2][ii]), 20, 240), axis=1)].reset_index(drop=True)
                X["sw"] = near(arr(box("II/328/allwise", "RAJ2000,DEJ2000", tra, tde, 62, {}), 2), X.ra.values, X.dec.values)
                m["ok"] = True; m["t"] = round(time.time() - t00); rows.append(X)
            except Exception as e:
                fails.append([i, j, repr(e)[:200]])
    if not foot:
        json.dump(dict(plate=plate, status="no scan of this plate", metas=metas, fails=fails), open(f"{out}/{plate}.json", "w")); return 2
    X = pd.concat(rows, ignore_index=True).sort_values("edge", ascending=False).reset_index(drop=True)
    if len(X) > 1:
        X = X.drop(index=list({max(p) for p in cKDTree(uv(X.ra.values, X.dec.values)).query_pairs(np.radians(2 / 3600))}))
    xi, eta = tanp(X.ra.values, X.dec.values, ra0, de0); X = X[np.hypot(xi, eta) < RDISC]
    snr = X.peak / X.noise; ir = X.sw > 5
    X["level"] = np.where(ir & (snr >= 25) & (X.fwhm >= 2) & (X.fwhm <= 6), 3, np.where(ir, 2, 1)); X["snr"] = snr
    X[["ra", "dec", "level", "snr", "fwhm", "elong", "npix"]].to_csv(f"{out}/{plate}.csv.gz", index=False, float_format="%.6f")
    F = np.vstack(foot); fx, fy = tanp(F[:, 0], F[:, 1], ra0, de0); gx, gy = np.mgrid[-RDISC:RDISC:0.05, -RDISC:RDISC:0.05]; ind = np.hypot(gx, gy) < RDISC
    cov = float((cKDTree(np.c_[fx, fy]).query(np.c_[gx[ind], gy[ind]])[0] < 0.06).mean())
    json.dump(dict(plate=plate, status="complete" if not fails else "incomplete", coverage=cov, seconds=round(time.time() - t00), metas=metas, fails=fails), open(f"{out}/{plate}.json", "w"))
    try: os.rmdir(tmp)
    except OSError: pass
    print(plate, "complete" if not fails else f"incomplete ({len(fails)} tiles failed)", flush=True)
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]))
