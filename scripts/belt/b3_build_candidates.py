#!/usr/bin/env python3
"""Belt test, step 3: per-plate candidate tables from the tiles of step 2.

Merges each plate's tiles (duplicates in tile overlaps within 2" are dropped, keeping the copy farthest from its tile
edge), keeps detections within RDISC = 2.9 deg of the plate centre that pass the `loose` cut, and records the highest
candidate level each one passes:
  loose              no Gaia DR3 / Pan-STARRS1 source within 5", not near a G<14 star, > 30 px from a tile edge
  strict             + isolated (no other detection within 10"), >= 6 px, elongation < 1.3, peak S/N >= 8, FWHM 1.5-5 px
  strict_ir          + no AllWISE source within 5"
  vasco_like         + peak S/N >= 25, FWHM 2-6 px
  vasco_like_noblue  + no detection on the same-night POSS-I blue plate within 5"
A level is used on a plate only if every tile has the data it needs (has_<level> in plate_summary.csv).

Outputs (both committed, so steps 4-8 can be rerun without the ~320 MB of tiles):
  results/belt/candidates.csv.gz   plate, ra, dec (J2000, deg), level (0-4)
  results/belt/plate_summary.csv   per plate: order, tiles, coverage of the analysis disc, DSS date and region, levels
"""
import os, sys, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from beltlib import *


def load_plate(xe):
    rows, foot, metas = [], [], []
    for f in sorted(glob.glob(f"{WORK}/{xe}/tile_*.npz")):
        z = np.load(f, allow_pickle=True); m = json.loads(str(z["meta"])); metas.append(m)
        if int(z["skip"]):
            continue
        d = {k: z[k] for k in ["ra", "dec", "sg", "sp", "bright", "edge", "npix", "flux", "peak", "fwhm", "elong", "noise"]}
        d["nn10"] = z["nn10"] if "nn10" in z.files else np.full(len(d["ra"]), -1)
        rf = f.replace("tile_", "ref_"); wf = f.replace("tile_", "wise_")
        d["sb"] = np.load(rf)["sb"] if os.path.exists(rf) else np.full(len(d["ra"]), np.nan)
        d["sw"] = np.load(wf)["sw"] if os.path.exists(wf) else np.full(len(d["ra"]), np.nan)
        rows.append(pd.DataFrame(d)); foot.append(np.c_[z["gra"], z["gde"]])
    if not rows:
        return None, None, metas
    X = pd.concat(rows, ignore_index=True); F = np.vstack(foot)
    X = X.sort_values("edge", ascending=False).reset_index(drop=True)
    pairs = cKDTree(uv(X.ra.values, X.dec.values)).query_pairs(np.radians(2 / 3600))
    X = X.drop(index=list(set(max(p) for p in pairs))).reset_index(drop=True)
    return X, F, metas


P = plates()
cands, summ = [], []
order = 0
for xe in P.index:
    if isinstance(P.loc[xe, "excluded"], str) or not os.path.exists(f"{WORK}/{xe}/COMPLETE"):
        print(xe, "skipped (excluded or not COMPLETE)"); continue
    X, F, metas = load_plate(xe)
    ra0, de0 = P.loc[xe, "ra0"], P.loc[xe, "de0"]
    xi, eta = tanp(X.ra.values, X.dec.values, ra0, de0)
    fxi, feta = tanp(F[:, 0], F[:, 1], ra0, de0)
    gx, gy = np.mgrid[-RDISC:RDISC:0.05, -RDISC:RDISC:0.05]; ind = np.hypot(gx, gy) < RDISC
    cov = (cKDTree(np.c_[fxi, feta]).query(np.c_[gx[ind], gy[ind]])[0] < 0.06).mean()
    X = X[np.hypot(xi, eta) < RDISC].reset_index(drop=True)
    has_ir = bool(np.isfinite(X.sw).all())
    has_blue = has_ir and bool(np.isfinite(X.sb[(X.sg > 5) & (X.sp > 5)]).all())
    lev = level_code(X)
    keep = lev >= 0
    cands.append(pd.DataFrame(dict(plate=xe, ra=X.ra.values[keep], dec=X.dec.values[keep], level=lev[keep])))
    summ.append(dict(plate=xe, order=order, role=P.loc[xe, "role"], tiles=len(metas), tiles_other_plate=sum(m["region"] != xe for m in metas),
                     coverage=round(cov, 3), dss_date=metas[0]["date"] if metas else "",
                     has_loose=True, has_strict=True, has_strict_ir=has_ir, has_vasco_like=has_ir, has_vasco_like_noblue=has_blue,
                     **{f"n_{k}": int((lev >= c).sum()) for k, c in LEVEL_CODE.items()}))
    order += 1
    print(xe, summ[-1]["n_loose"], summ[-1]["n_vasco_like_noblue"], "cov", summ[-1]["coverage"], flush=True)
C = pd.concat(cands, ignore_index=True)
C.to_csv(CANDS_CSV, index=False, float_format="%.9f", compression={"method": "gzip", "mtime": 0})
pd.DataFrame(summ).to_csv(SUMMARY_CSV, index=False)
print(len(C), "candidates on", len(summ), "plates ->", os.path.relpath(CANDS_CSV, ROOT), os.path.relpath(SUMMARY_CSV, ROOT))
