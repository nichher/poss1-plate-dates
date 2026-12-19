#!/usr/bin/env python3
"""Independent check of one plate's date with a minor planet that happens to be on the plate.

A bright asteroid moves 0.07-0.24 deg per day, so its position on the plate fixes the date without using the
logged hour angle. For one plate and one asteroid this script
  1. asks JPL Horizons where the asteroid was (Palomar, site 675) at the plate's mid-exposure time as
     PUBLISHED by SVO ("SVO date") and one day later ("SVO + 1 day"),
  2. downloads the POSS-I red scan of that plate from STScI DSS (and checks the header REGION is the same plate),
  3. reports the peak brightness (in units of robust sky noise) within 14 arcsec of each predicted position,
     plus the nearest detected source and its flux rank,
  4. optionally (--dss2) does the same on the second-epoch DSS2 red scan, where a moving object must be absent.

Example (about a minute):
    python scripts/03_asteroid_check.py --plate XE485 --asteroid 7
Interpretation: the plate was exposed when the asteroid is at the position with a large peak and a trail.
Plates that are NOT shifted (e.g. 1953 plates) show the asteroid at the SVO date.

Needs downloads/svo_plates.csv and downloads/vi25.tsv (run 01_download_public_data.py first).
Run with --list to see which plate/asteroid pairs used in this repository are in data/asteroid_checks.csv.
"""
import argparse, io, os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from common import *
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS


def plate_info(plate):
    svo = pd.read_csv(os.path.join(DL, "svo_plates.csv")).set_index("name")
    lines = [l for l in open(os.path.join(DL, "vi25.tsv")) if not l.startswith("#") and l.strip()]
    vi = pd.read_csv(io.StringIO("".join([lines[0]] + lines[3:])), sep="\t", dtype=str)
    vi.columns = [c.strip() for c in vi.columns]
    mlp = int(plate[2:]) + 1
    r = vi[vi.MLP.str.strip().astype(int) == mlp].iloc[0]
    exp = float(r.Eexp)
    t0 = pd.Timestamp(svo.loc[plate, "svo_time_utc"])
    return t0, exp


def horizons(asteroid, tmids):
    jds = " ".join(f"{Time(t.to_pydatetime(), scale='utc').jd:.6f}" for t in tmids)
    q = dict(format="text", COMMAND=f"'{asteroid};'", OBJ_DATA="'YES'", MAKE_EPHEM="'YES'", EPHEM_TYPE="'OBSERVER'",
             CENTER="'675'", TLIST=f"'{jds.replace(' ', chr(39)+' '+chr(39))}'", TLIST_TYPE="'JD'", QUANTITIES="'1,9'",
             ANG_FORMAT="'DEG'", CSV_FORMAT="'YES'")
    txt = get(HORIZONS, params=q).decode("utf-8", "ignore")
    if "$$SOE" not in txt:
        raise RuntimeError("Horizons gave no ephemeris:\n" + txt[:800])
    import re
    name = re.findall(r"Target body name:\s*(.+?)(?:\s{2,}|\{|$)", txt)
    rows = [[x.strip() for x in l.split(",")] for l in txt.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()]
    out = []
    for r in rows:
        mag = float(r[5]) if r[5] not in ("n.a.", "") else np.nan
        out.append((float(r[3]), float(r[4]), mag))
    return (name[0].strip() if name else str(asteroid)), out


def cutout(survey, ra, dec, fn, size=45):
    if not os.path.exists(fn):
        get(STSCI_DSS, params=dict(v=survey, r=f"{ra:.5f}", d=f"{dec:.5f}", e="J2000", h=size, w=size, f="fits", c="none"), out=fn)
    hd = fits.open(fn)
    return hd[0].data.astype(float), hd[0].header


def peak_sigma(img, h, ra, dec, box_arcsec=14.0):
    w = WCS(h)
    x, y = w.all_world2pix([[ra, dec]], 0)[0]
    xi, yi = int(round(x)), int(round(y))
    if not (10 < xi < img.shape[1] - 10 and 10 < yi < img.shape[0] - 10):
        return np.nan
    bg = np.median(img)
    sd = 1.4826 * np.median(np.abs(img - bg))
    pixas = abs(h.get("PLTSCALE", 67.2) * h.get("XPIXELSZ", 25.3) / 1000.0)
    r = max(1, int(round(box_arcsec / pixas)))
    return (img[yi - r:yi + r + 1, xi - r:xi + r + 1].max() - bg) / sd


def nearest_detection(img, h, ra, dec):
    det = detect(img, nsig=4.0, minpix=5)
    if det is None:
        return np.nan, np.nan
    dra, dde = platepos(h, det["x"], det["y"])
    d = angsep(dra, dde, ra, dec)
    k = int(np.argmin(d))
    rank = int(np.where(np.argsort(-det["flux"]) == k)[0][0] + 1)
    return d[k] * 3600, rank


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plate", help="SVO plate name, e.g. XE485")
    ap.add_argument("--asteroid", help="asteroid number, e.g. 7 (Iris)")
    ap.add_argument("--dss2", action="store_true", help="also check the DSS2 red second-epoch scan")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    if a.list:
        print(pd.read_csv(os.path.join(DATA, "asteroid_checks.csv")).to_string())
        return
    t0, exp = plate_info(a.plate)
    tm = t0 + pd.Timedelta(minutes=exp / 2)
    shifts = {"SVO date": 0, "SVO + 1 day": 1}
    name, eph = horizons(a.asteroid, [tm + pd.Timedelta(days=d) for d in shifts.values()])
    print(f"plate {a.plate}: SVO start {t0} UT, exposure {exp:.0f} min -> mid-exposure {tm} UT")
    print(f"asteroid {name}; V = {eph[0][2]:.1f}; positions differ by {angsep(eph[0][0], eph[0][1], eph[1][0], eph[1][1]):.3f} deg between the two dates")
    os.makedirs(os.path.join(DL, "dss"), exist_ok=True)
    fn = os.path.join(DL, "dss", f"{a.plate}_{a.asteroid}_poss1.fits")
    img, h = cutout("poss1_red", eph[1][0], eph[1][1], fn)
    reg = h.get("REGION")
    if reg != a.plate:
        print(f"WARNING: DSS served plate {reg}, not {a.plate}; the test is not valid for this plate/field.")
        return
    print(f"DSS header: REGION={reg} DATE-OBS={h.get('DATE-OBS')}  (no keyword says whether this is local or UT)")
    rows = []
    for (lab, d), (ra, de, mag) in zip(shifts.items(), eph):
        ps = peak_sigma(img, h, ra, de)
        off, rank = nearest_detection(img, h, ra, de)
        row = dict(position_for=lab, ra=round(ra, 4), dec=round(de, 4), poss1_peak_sigma=round(ps, 1),
                   nearest_source_arcsec=round(off, 1), source_flux_rank=rank)
        if a.dss2:
            fn2 = os.path.join(DL, "dss", f"{a.plate}_{a.asteroid}_{d}_dss2.fits")
            im2, h2 = cutout("poss2ukstu_red", ra, de, fn2)
            row["dss2_peak_sigma"] = round(peak_sigma(im2, h2, ra, de), 1)
        rows.append(row)
    R = pd.DataFrame(rows)
    print(R.to_string(index=False))
    best = R.loc[R.poss1_peak_sigma.idxmax(), "position_for"]
    print(f"\n=> a strong, trailed source (peak >> 5 sigma) is at the position for: {best}")
    print("   'SVO + 1 day' means the plate was really exposed one day after the published date.")


if __name__ == "__main__":
    main()
