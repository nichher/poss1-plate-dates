#!/usr/bin/env python3
"""Belt test, step 2: build candidate tables from the public DSS scans (slow, network-bound, resumable).

For each plate in results/belt/plates.csv (excluded |b|<10 plates are skipped unless --include-excluded):
  1. 37 POSS-I red (E) cutouts of 60' from STScI DSS on a 0.95-deg tangent-plane grid out to 3.3 deg. A cutout must come
     from the intended plate (header REGION == XE###), otherwise the tile is skipped and recorded.
  2. Detection on each cutout (4 sigma, >= 5 px), positions from the plate's own DSS AMD plate solution.
  3. Gaia DR3 and Pan-STARRS1 DR1 box queries (VizieR); nearest-neighbour separations; a mask around Gaia stars with
     G < 14 (radius 20-240"); isolation count (other detections within 10"). Only catalogue-unmatched rows are kept.
  4. AllWISE (VizieR II/328) separation for the kept rows.
  5. Same-night POSS-I blue (O) cutout: nearest detection (3 sigma) to each kept row.
Per-tile tables go to belt_work/XE###/ (git-ignored, about 4-5 MB per plate). A plate is COMPLETE when every tile has
all three passes. About 35 min per plate per worker, almost all of it downloading; 8 workers did the 72 plates in ~6 h.

Usage: python -I scripts/belt/b2_extract_plates.py [XE### ...] [--jobs N] [--include-excluded]
"""
import os, sys, glob, shutil, argparse
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from beltlib import *
from astropy.io import fits
from astropy.wcs import WCS

STEP, RMAX = 0.95, 3.3


def xyz(r, d):
    return uv(r, d)


def tile_pass(xe, ra0, de0):
    W = os.path.join(WORK, xe); tmp = os.path.join(WORK, "tmp_" + xe); os.makedirs(W, exist_ok=True); os.makedirs(tmp, exist_ok=True)
    nfail = 0
    for i in range(-3, 4):
        for j in range(-3, 4):
            if np.hypot(i, j) * STEP > RMAX:
                continue
            out = f"{W}/tile_{i:+d}_{j:+d}.npz"
            if os.path.exists(out):
                continue
            tra, tde = untan(np.array([i * STEP]), np.array([j * STEP]), ra0, de0); tra, tde = float(tra[0]), float(tde[0])
            try:
                fn = dss_cutout("poss1_red", tra, tde, 60, f"{tmp}/t.fits")
                with fits.open(fn) as f:
                    h = f[0].header; im = f[0].data.astype(np.float64)
            except Exception as e:
                print(xe, "dss fail", i, j, e, flush=True); nfail += 1; continue
            meta = dict(region=h.get("REGION"), date=h.get("DATE-OBS"), exp=h.get("EXPOSURE"), plate=h.get("PLATEID"),
                        label=h.get("PLTLABEL"), tra=tra, tde=tde, shape=im.shape)
            if h.get("REGION") != xe:
                np.savez(out, meta=json.dumps(meta), skip=1); print(xe, "tile from another plate", i, j, h.get("REGION"), flush=True)
                continue
            d = detect(im)
            ra, dec = platepos(h, d["x"], d["y"])
            gy, gx = np.mgrid[16:im.shape[0]:32, 16:im.shape[1]:32]; good = im[gy, gx] > 0   # tile footprint for coverage
            gra, gde = platepos(h, gx[good].astype(float), gy[good].astype(float))
            try:
                G, grow = vizier_box("I/355/gaiadr3", "RA_ICRS,DE_ICRS,Gmag", tra, tde, 64, f"{tmp}/g.tsv")
                P, _ = vizier_box("II/349/ps1", "RAJ2000,DEJ2000", tra, tde, 64, f"{tmp}/p.tsv")
            except Exception as e:
                print(xe, "catalogue fail", i, j, e, flush=True); nfail += 1; continue
            gm = np.array([float(r[2]) if len(r) > 2 and r[2].strip() else 99. for r in grow])
            U = xyz(ra, dec)
            sg = np.degrees(cKDTree(xyz(*G.T)).query(U)[0]) * 3600 if len(G) else np.full(len(ra), 999.)
            sp = np.degrees(cKDTree(xyz(*P.T)).query(U)[0]) * 3600 if len(P) else np.full(len(ra), 999.)
            br = gm < 14
            if br.sum():
                dd, ii = cKDTree(xyz(*G[br].T)).query(U, k=min(5, int(br.sum())))
                if dd.ndim == 1:
                    dd, ii = dd[:, None], ii[:, None]
                rad = np.clip(20 + 12 * (14 - gm[br][ii]), 20, 240)
                bright = np.any(np.degrees(dd) * 3600 < rad, axis=1)
            else:
                bright = np.zeros(len(ra), bool)
            nn10 = np.array([len(v) - 1 for v in cKDTree(U).query_ball_point(U, np.radians(10 / 3600))])
            keep = (sg > 5) & (sp > 5)
            edge = np.minimum.reduce([d["x"], d["y"], im.shape[1] - 1 - d["x"], im.shape[0] - 1 - d["y"]])
            meta["ndet"] = int(len(ra))
            np.savez(out, meta=json.dumps(meta), skip=0, ra=ra[keep], dec=dec[keep], sg=sg[keep], sp=sp[keep],
                     bright=bright[keep], edge=edge[keep], nn10=nn10[keep], gra=gra.astype(np.float32),
                     gde=gde.astype(np.float32), **{k: d[k][keep] for k in d})
            print(xe, "tile", i, j, len(ra), "unmatched", int(keep.sum()), flush=True)
    shutil.rmtree(tmp, ignore_errors=True)
    return nfail


def blue_sky(fn):
    with fits.open(fn) as f:
        h = f[0].header; im = f[0].data.astype(np.float32)
    b = 2 if h.get("XPIXELSZ", 25) < 20 else 1   # POSS-I O scans are 1"/px: bin 2x2 to match the E scans
    if b == 2:
        H, Wd = im.shape[0] // 2 * 2, im.shape[1] // 2 * 2; im = im[:H, :Wd].reshape(H // 2, 2, Wd // 2, 2).mean(axis=(1, 3))
    d = detect(im, nsig=3.0, minpix=3)
    if d is None:
        return np.zeros((0, 2)), h
    d["x"] = d["x"] * b + (b - 1) / 2.0; d["y"] = d["y"] * b + (b - 1) / 2.0
    if "AMDX1" in h:
        ra, dec = platepos(h, d["x"], d["y"])
    else:
        ra, dec = WCS(h).all_pix2world(d["x"], d["y"], 0)
    return np.c_[ra, dec], h


def side_passes(xe):
    W = os.path.join(WORK, xe); tmp = os.path.join(WORK, "tmp2_" + xe); os.makedirs(tmp, exist_ok=True)
    for f in sorted(glob.glob(f"{W}/tile_*.npz")):
        z = np.load(f, allow_pickle=True)
        if int(z["skip"]):
            continue
        m = json.loads(str(z["meta"]))
        o = f.replace("tile_", "wise_")
        if not os.path.exists(o):
            try:
                A, _ = vizier_box("II/328/allwise", "RAJ2000,DEJ2000", m["tra"], m["tde"], 64, f"{tmp}/w.tsv")
                sw = np.degrees(cKDTree(uv(*A.T)).query(uv(z["ra"], z["dec"]))[0]) * 3600 if len(A) else np.full(len(z["ra"]), 999.)
                np.savez(o, sw=sw)
            except Exception as e:
                print(xe, "allwise fail", os.path.basename(f), e, flush=True)
        o = f.replace("tile_", "ref_")
        if not os.path.exists(o):
            un = (z["sg"] > 5) & (z["sp"] > 5)
            try:
                S, h = blue_sky(dss_cutout("poss1_blue", m["tra"], m["tde"], 61, f"{tmp}/b.fits"))
            except Exception as e:
                print(xe, "blue fail", os.path.basename(f), e, flush=True); continue
            sep = np.full(len(z["ra"]), np.nan)
            if len(S):
                sep[un] = np.degrees(cKDTree(uv(*S.T)).query(uv(z["ra"][un], z["dec"][un]))[0]) * 3600
            if un.any() and np.isnan(sep[un]).all():
                print(xe, "blue incomplete", os.path.basename(f), flush=True); continue
            np.savez(o, sb=sep, meta=json.dumps(dict(poss1_blue_date=str(h.get("DATE-OBS")), poss1_blue_region=str(h.get("REGION")))))
    shutil.rmtree(tmp, ignore_errors=True)


def run(xe):
    P = plates(); r = P.loc[xe]; W = os.path.join(WORK, xe)
    if os.path.exists(f"{W}/COMPLETE"):
        return xe, "complete"
    if tile_pass(xe, r.ra0, r.de0):
        return xe, "incomplete (retry later)"
    side_passes(xe)
    tiles = [f for f in glob.glob(f"{W}/tile_*.npz") if not int(np.load(f, allow_pickle=True)["skip"])]
    if all(os.path.exists(f.replace("tile_", "wise_")) and os.path.exists(f.replace("tile_", "ref_")) for f in tiles):
        open(f"{W}/COMPLETE", "w").write(time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        return xe, "complete"
    return xe, "side passes incomplete (retry later)"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("plates", nargs="*"); ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--include-excluded", action="store_true")
    a = ap.parse_args()
    P = plates()
    todo = a.plates or [x for x in P.index if a.include_excluded or not isinstance(P.loc[x, "excluded"], str)]
    os.makedirs(WORK, exist_ok=True)
    if a.jobs > 1:
        with ProcessPoolExecutor(a.jobs) as ex:
            for xe, st in ex.map(run, todo):
                print(xe, st, flush=True)
    else:
        for xe in todo:
            print(*run(xe), flush=True)
