"""Shared helpers: paths, Palomar site, public-data download helpers, DSS plate solution."""
import os, re, time
import numpy as np
import requests
from scipy import ndimage as ndi

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DL = os.path.join(ROOT, "downloads")      # third-party data, git-ignored, fetched by 01_download_public_data.py
DATA = os.path.join(ROOT, "data")
RES = os.path.join(ROOT, "results")
for _d in (DL, DATA, RES):
    os.makedirs(_d, exist_ok=True)

# Palomar Observatory (POSS-I was taken with the 48-inch Oschin Schmidt). Local time during POSS-I was PST = UT-8.
PAL_LAT, PAL_LON, PAL_H = 33.3563, -116.8650, 1706.0
PST_OFFSET_H = 8

SVO_URL = "https://svocats.cab.inta-csic.es/vanish-bruehl26/index.php"
VIZIER_VI25 = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=VI/25/nposs"
               "&-out.max=unlimited&-out.all&-out.add=_RA,_DE")
# Doherty's public repository, pinned to the commit examined (2026-12-10 release of vasco_catalog_v2.0.0).
DOHERTY_COMMIT = "da491087de97de4e024bb6ba4f7dbe850118e64a"
DOHERTY_RAW = f"https://raw.githubusercontent.com/dca-doherty/VASCO-ML/{DOHERTY_COMMIT}/data/"
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
STSCI_DSS = "https://archive.stsci.edu/cgi-bin/dss_search"

HEADERS = {"User-Agent": "poss1-plate-dates/1.0 (research reproduction script)"}


def get(url, params=None, data=None, out=None, tries=4, timeout=180):
    """GET/POST with retries. Returns bytes; optionally writes to `out`."""
    last = None
    for k in range(tries):
        try:
            r = (requests.post(url, data=data, headers=HEADERS, timeout=timeout) if data is not None
                 else requests.get(url, params=params, headers=HEADERS, timeout=timeout))
            r.raise_for_status()
            if out:
                with open(out, "wb") as f:
                    f.write(r.content)
            return r.content
        except Exception as e:   # network hiccup: back off and retry
            last = e
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"download failed: {url}: {last}")


def hm_to_hours(s):
    h, m = str(s).strip().split(":")[:2]
    return int(h) + int(m) / 60.0


def angsep(r1, d1, r2, d2):
    """Great-circle separation in degrees (inputs in degrees)."""
    r1, d1, r2, d2 = map(np.radians, (r1, d1, r2, d2))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


# ---- DSS plate solution and a simple source detector (used by 03_asteroid_check.py) ----
C2R = 206264.8062470964


def platepos(h, x, y):
    """DSS header plate solution: 0-based pixel (x, y) -> (ra, dec) in degrees (follows WCSTools platepos.c)."""
    a = [h.get(f"AMDX{i}", 0.0) for i in range(1, 14)]
    b = [h.get(f"AMDY{i}", 0.0) for i in range(1, 14)]
    ra0 = 15 * (h["PLTRAH"] + h["PLTRAM"] / 60 + h["PLTRAS"] / 3600)
    d0 = h["PLTDECD"] + h["PLTDECM"] / 60 + h["PLTDECS"] / 3600
    d0 = -d0 if h["PLTDECSN"].strip() == "-" else d0
    xp = x + 1 + h["CNPIX1"] - 1.0 + 0.5
    yp = y + 1 + h["CNPIX2"] - 1.0 + 0.5
    xmm = (h["PPO3"] - xp * h["XPIXELSZ"]) / 1000.0
    ymm = (yp * h["YPIXELSZ"] - h["PPO6"]) / 1000.0
    x2, y2 = xmm * xmm, ymm * ymm
    r2 = x2 + y2
    xi = (a[0]*xmm + a[1]*ymm + a[2] + a[3]*x2 + a[4]*xmm*ymm + a[5]*y2 + a[6]*r2 + a[7]*xmm*x2
          + a[8]*x2*ymm + a[9]*xmm*y2 + a[10]*ymm*y2 + a[11]*xmm*r2 + a[12]*xmm*r2*r2)
    eta = (b[0]*ymm + b[1]*xmm + b[2] + b[3]*y2 + b[4]*xmm*ymm + b[5]*x2 + b[6]*r2 + b[7]*ymm*y2
           + b[8]*xmm*y2 + b[9]*x2*ymm + b[10]*xmm*x2 + b[11]*ymm*r2 + b[12]*ymm*r2*r2)
    xir, etar = xi / C2R, eta / C2R
    dec0 = np.radians(d0)
    ct, cc = np.tan(dec0), np.cos(dec0)
    raoff = np.arctan2(xir / cc, 1.0 - etar * ct)
    ra = (np.degrees(raoff) + ra0) % 360
    dec = np.degrees(np.arctan(np.cos(raoff) * ((etar + ct) / (1.0 - etar * ct))))
    return ra, dec


def detect(img, nsig=4.0, minpix=5):
    """Very simple source finder on a DSS cutout (brighter = higher). Returns dict of arrays or None."""
    im = img.astype(np.float32)
    f = 16
    H, W = im.shape
    hh, ww = H // f * f, W // f * f
    sm = np.median(im[:hh, :ww].reshape(hh // f, f, ww // f, f).transpose(0, 2, 1, 3).reshape(hh // f, ww // f, f * f), axis=2)
    sm = ndi.median_filter(sm, size=5)
    bg = ndi.zoom(sm, (H / sm.shape[0], W / sm.shape[1]), order=1)[:H, :W]
    r = im - bg
    sm_r = ndi.gaussian_filter(r, 1.0)
    smad = np.median(np.abs(sm_r)) * 1.4826
    m = sm_r > nsig * smad
    lab, n = ndi.label(m)
    if n == 0:
        return None
    idx = np.arange(1, n + 1)
    npix = ndi.sum(m, lab, idx)
    w = np.clip(r, 0, None)
    s = ndi.sum(w, lab, idx)
    s[s <= 0] = 1e-9
    yy, xx = np.indices(r.shape)
    cx = ndi.sum(w * xx, lab, idx) / s
    cy = ndi.sum(w * yy, lab, idx) / s
    peak = ndi.maximum(r, lab, idx)
    ok = npix >= minpix
    return dict(x=cx[ok], y=cy[ok], npix=npix[ok], flux=s[ok], peak=peak[ok])
