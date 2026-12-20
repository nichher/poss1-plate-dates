#!/usr/bin/env python3
"""Fetch the DSS (STScI) POSS-I red-plate FITS header for each of the 635 SVO plates.

A tiny cutout (0.3') is requested at the mean position of each plate's transients, and a few header keywords are kept
(REGION, PLATEID, SCANNUM, DSCNDNUM, PLTLABEL, DATE-OBS, PLTGRADE, ...). Used only by 09 (cross-tabs) and 12 (plate
properties). Output: downloads/dss_headers/XE*.txt (git-ignored). Resumable: plates already fetched are skipped.

Needs: downloads/svo_transients/*.csv  (python scripts/01_download_public_data.py --positions)
Usage: python scripts/07_fetch_dss_headers.py [--threads 8]     (a few minutes)
"""
import argparse, glob, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from astropy.io import fits
sys.path.insert(0, os.path.dirname(__file__))
from common import *

KEYS = ["REGION", "PLATEID", "SCANNUM", "DSCNDNUM", "PLTLABEL", "DATE-OBS", "EXPOSURE", "PLTGRADE", "OBSHA", "OBSZD",
        "AIRMASS", "EMULSION", "FILTER", "PLATERA", "PLATEDEC"]
OUT = os.path.join(DL, "dss_headers")


def plate_centre(f):
    d = pd.read_csv(f)
    x = np.cos(np.radians(d.dec)) * np.cos(np.radians(d.ra)); y = np.cos(np.radians(d.dec)) * np.sin(np.radians(d.ra))
    z = np.sin(np.radians(d.dec)); X, Y, Z = x.mean(), y.mean(), z.mean(); n = np.sqrt(X*X + Y*Y + Z*Z)
    return np.degrees(np.arctan2(Y, X)) % 360, np.degrees(np.arcsin(Z / n))


def fetch(f):
    name = os.path.basename(f)[:-4]
    fo = os.path.join(OUT, name + ".txt")
    if os.path.exists(fo):
        return name, "cached"
    ra, dec = plate_centre(f)
    raw = get(STSCI_DSS, params=dict(v="poss1_red", r=f"{ra:.5f}", d=f"{dec:.5f}", e="J2000", h=0.3, w=0.3, f="fits", c="none"))
    h = fits.Header.fromstring(raw[:2880 * 40].split(b"END" + b" " * 77)[0].decode("ascii", "ignore") + "END" + " " * 77)
    with open(fo + ".tmp", "w") as fh:
        fh.write(f"REQ_RA={ra:.5f}\nREQ_DEC={dec:.5f}\n")
        for k in KEYS:
            fh.write(f"{k}={h.get(k)}\n")
    os.replace(fo + ".tmp", fo)
    return name, h.get("REGION")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--threads", type=int, default=8); a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    files = sorted(glob.glob(os.path.join(DL, "svo_transients", "XE*.csv")))
    if len(files) != 635:
        sys.exit("need downloads/svo_transients/ (run 01_download_public_data.py --positions first)")
    bad = 0
    with ThreadPoolExecutor(a.threads) as ex:
        for i, (name, reg) in enumerate(ex.map(fetch, files)):
            if reg not in ("cached", name):
                bad += 1; print("WARNING region mismatch", name, reg)
            if i % 100 == 0:
                print(f"  {i}/{len(files)} {name} {reg}", flush=True)
    print("headers in", OUT, ":", len(glob.glob(os.path.join(OUT, "XE*.txt"))), "| region mismatches:", bad)
