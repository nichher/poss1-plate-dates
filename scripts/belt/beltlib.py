"""Shared code for the geostationary-belt test (scripts/belt/).

Paths, plate list, DSS plate solution and detector, VizieR box queries, GEO-belt and Earth-shadow geometry,
and the candidate-level selection. All third-party data are downloaded at run time; nothing is bundled.
"""
import os, sys, io, json, time, warnings
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from common import ROOT, DL, RES, get, platepos  # noqa: E402

from astropy.utils import iers  # noqa: E402
iers.conf.auto_download = False
iers.conf.iers_degraded_accuracy = "warn"
from astropy.time import Time  # noqa: E402
from astropy.coordinates import EarthLocation, SkyCoord, FK5, get_sun  # noqa: E402
import astropy.units as u  # noqa: E402

BRES = os.path.join(RES, "belt")                                   # small result tables (committed)
WORK = os.environ.get("BELT_WORK", os.path.join(ROOT, "belt_work"))  # per-tile tables (~320 MB, git-ignored)
PLATES_CSV = os.path.join(BRES, "plates.csv")
CANDS_CSV = os.path.join(BRES, "candidates.csv.gz")
SUMMARY_CSV = os.path.join(BRES, "plate_summary.csv")
os.makedirs(BRES, exist_ok=True)

STSCI_DSS = "https://archive.stsci.edu/cgi-bin/dss_search"
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

# ---------------- geometry ----------------
pal = EarthLocation(lat=33.3563 * u.deg, lon=-116.8648 * u.deg, height=1712 * u.m)
RE = 6378.137; RG = 42164.0; AU = 1.495978707e8; ALPHA = (696000 - RE) / AU
_rho_eq = (RE + 1.712) * np.cos(np.radians(33.17)); _rho_z = (RE + 1.712) * np.sin(np.radians(33.17))  # geocentric lat ~33.17


def uv(r, d):
    r, d = np.radians(r), np.radians(d)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


def geo_topo(ha_geo_deg, incl_dec=0.0):
    """Topocentric (HA, Dec) of a GEO point at geocentric hour angle ha_geo (deg, from Palomar's meridian)."""
    h = np.radians(ha_geo_deg); d = np.radians(incl_dec)
    S = RG * np.c_[np.cos(d) * np.cos(h), -np.cos(d) * np.sin(h), np.sin(d) * np.ones_like(h)]
    L = S - np.array([_rho_eq, 0, _rho_z]); L /= np.linalg.norm(L, axis=1)[:, None]
    return np.degrees(np.arctan2(-L[:, 1], L[:, 0])), np.degrees(np.arcsin(L[:, 2]))


_hg = np.linspace(-120, 120, 4801); _ht, _dt = geo_topo(_hg)


def belt_dec_topo(ha_topo_deg):
    """Topocentric declination of the geostationary belt seen from Palomar at topocentric hour angle (deg)."""
    h = ((np.asarray(ha_topo_deg) + 180) % 360) - 180
    return np.interp(h, _ht, _dt)


def shadow_dirs(U, t):
    """U: (n,3) unit vectors; t: Time. True where the line of sight meets the GEO sphere inside Earth's umbra."""
    obs = pal.get_gcrs(t)
    O = np.array([obs.cartesian.x.to(u.km).value, obs.cartesian.y.to(u.km).value, obs.cartesian.z.to(u.km).value]).ravel()
    s = get_sun(t).cartesian; S = np.array([s.x.value, s.y.value, s.z.value]).ravel(); S /= np.linalg.norm(S)
    b = U @ O; cc = O @ O - RG ** 2; dd = -b + np.sqrt(b * b - cc); Pp = O[None, :] + dd[:, None] * U
    along = -(Pp @ S); perp = np.linalg.norm(Pp + along[:, None] * S[None, :], axis=-1)
    return (along > 0) & (perp < RE - along * ALPHA)


def tanp(ra, dec, ra0, de0):
    a, d, a0, d0 = map(np.radians, (ra, dec, ra0, de0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return (np.degrees(np.cos(d) * np.sin(a - a0) / c),
            np.degrees((np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / c))


def untan(xi, eta, ra0, de0):
    a0, d0 = np.radians(ra0), np.radians(de0); xi, eta = np.radians(xi), np.radians(eta)
    den = np.cos(d0) - eta * np.sin(d0)
    return (np.degrees(a0 + np.arctan2(xi, den)) % 360,
            np.degrees(np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den))))


def belt_offset(ra, dec, tm):
    """Delta = Dec(of date) - Dec_belt(HA) for J2000 positions at time tm; also returns the hour angle."""
    c = SkyCoord(ra * u.deg, dec * u.deg, frame="icrs").transform_to(FK5(equinox=tm))
    lst = tm.sidereal_time("apparent", longitude=pal.lon).deg
    ha = ((lst - c.ra.deg + 180) % 360) - 180
    return c.dec.deg - belt_dec_topo(ha), ha


# ---------------- plates ----------------
RDISC = 2.9   # analysis disc radius (deg) about the plate centre; tile coverage is complete inside it on every plate


def plates():
    return pd.read_csv(PLATES_CSV).set_index("xe")


def plate_info(xe, P=None):
    """(ra0, de0, mid-exposure Time, exposure min). Start time = corrected UT from results/belt/plates.csv."""
    r = (P if P is not None else plates()).loc[xe]
    return r.ra0, r.de0, Time(r.t_start_ut) + r.exp / 2 * u.min, float(r.exp)


# ---------------- candidate levels ----------------
# Nested levels: 0 loose < 1 strict < 2 strict_ir < 3 vasco_like < 4 vasco_like_noblue
LEVEL_CODE = {"loose": 0, "strict": 1, "strict_ir": 2, "vasco_like": 3, "vasco_like_noblue": 4}


def level_code(X):
    """Highest level each Gaia/PS1-unmatched detection passes (X: per-plate detection table from the tiles)."""
    un = (X.sg > 5) & (X.sp > 5) & (~X.bright.astype(bool)) & (X.edge > 30)
    if (X.nn10 >= 0).all():
        nn = X.nn10.values
    else:
        T = cKDTree(uv(X.ra.values, X.dec.values))
        nn = np.array([len(v) - 1 for v in T.query_ball_point(uv(X.ra.values, X.dec.values), np.radians(10 / 3600))])
    snr = X.peak / X.noise
    strict = un & (nn == 0) & (X.npix >= 6) & (X.elong < 1.3) & (snr >= 8) & (X.fwhm >= 1.5) & (X.fwhm <= 5)
    ir = strict & (X.sw > 5)
    vasco = ir & (snr >= 25) & (X.fwhm >= 2.0) & (X.fwhm <= 6)
    blue = vasco & (X.sb > 5)
    code = np.full(len(X), -1)
    for k, m in enumerate([un, strict, ir, vasco, blue]):
        code[m.values] = k
    return code


_CANDS = None


def candidates(xe):
    """Candidate table of one plate (r < RDISC), columns ra, dec, level, xi, eta."""
    global _CANDS
    if _CANDS is None:
        _CANDS = {k: g.reset_index(drop=True) for k, g in pd.read_csv(CANDS_CSV).groupby("plate", sort=False)}
    return _CANDS[xe].copy()


def summary():
    return pd.read_csv(SUMMARY_CSV).set_index("plate")


def analysed_plates():
    """Plates in analysis order (belt plates first, as in the run), with the levels each supports."""
    S = summary().sort_values("order")
    return list(S.index), S


def levels_available(S, xe):
    return [lv for lv in LEVEL_CODE if S.loc[xe, f"has_{lv}"]]


def select(C, level):
    return C.level.values >= LEVEL_CODE[level]


def pval_ge(null, obs):
    null = np.asarray(null); return (np.sum(null >= obs) + 1) / (len(null) + 1)


def pval_le(null, obs):
    null = np.asarray(null); return (np.sum(null <= obs) + 1) / (len(null) + 1)


# ---------------- downloads, detection ----------------
def dss_cutout(survey, ra, dec, size_arcmin, out):
    """STScI DSS cutout (FITS) to `out`. survey: poss1_red or poss1_blue."""
    get(STSCI_DSS, params=dict(v=survey, r=f"{ra:.5f}", d=f"{dec:.5f}", e="J2000", h=size_arcmin, w=size_arcmin,
                               f="fits", c="none"), out=out, timeout=300)
    if os.path.getsize(out) < 2000:
        raise RuntimeError("short DSS response")
    return out


def vizier_box(src, cols, ra, dec, box_arcmin, out):
    """VizieR box query; returns (n,2) array of the first two columns and the raw rows."""
    get(VIZIER_ASU, params={"-source": src, "-c.ra": f"{ra:.6f}", "-c.dec": f"{dec:.6f}", "-c.bm": f"{box_arcmin:.2f}",
                            "-out": cols, "-out.max": "unlimited"}, out=out, timeout=300)
    rows = [l.rstrip("\n").split("\t") for l in open(out) if not l.startswith("#") and l.strip()][3:]
    rows = [r for r in rows if len(r) >= 2 and r[0].strip() and r[1].strip()]
    a = np.array([[float(r[0]), float(r[1])] for r in rows]).reshape(-1, 2)
    return a, rows


def detect(img, nsig=4.0, minpix=5):
    """Simple source finder on a DSS cutout: median background, 1-px Gaussian smoothing, threshold, moments."""
    im = img.astype(np.float32)
    f = 16; H, W = im.shape; hh, ww = H // f * f, W // f * f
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
    s = ndi.sum(w, lab, idx); s[s <= 0] = 1e-9
    yy, xx = np.indices(r.shape)
    cx = ndi.sum(w * xx, lab, idx) / s; cy = ndi.sum(w * yy, lab, idx) / s
    xx2 = ndi.sum(w * xx * xx, lab, idx) / s - cx ** 2; yy2 = ndi.sum(w * yy * yy, lab, idx) / s - cy ** 2
    xy = ndi.sum(w * xx * yy, lab, idx) / s - cx * cy
    tr = xx2 + yy2; det = np.sqrt(np.clip(((xx2 - yy2) / 2) ** 2 + xy ** 2, 0, None))
    l1 = np.clip(tr / 2 + det, 1e-6, None); l2 = np.clip(tr / 2 - det, 1e-6, None)
    peak = ndi.maximum(r, lab, idx)
    ok = npix >= minpix
    return dict(x=cx[ok], y=cy[ok], npix=npix[ok], flux=s[ok], peak=peak[ok], fwhm=(2.3548 * np.sqrt((l1 + l2) / 2))[ok],
                elong=np.sqrt(l1 / l2)[ok], theta=(0.5 * np.degrees(np.arctan2(2 * xy, xx2 - yy2)))[ok],
                noise=np.full(ok.sum(), smad))
