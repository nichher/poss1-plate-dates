import numpy as np, warnings
warnings.filterwarnings("ignore")
from astropy.utils import iers
iers.conf.auto_download = False
iers.conf.auto_max_age = None
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_sun
import astropy.units as u
RE = 6378.137; AU = 1.495978707e8; ALPHA = (696000 - RE) / AU   # as run_shadow_recheck.py
RADII = {"42164": 42164.0, "20000": 20000.0, "8000": 8000.0}
PRE = {"42164": 30.0, "20000": 50.0, "8000": 100.0}   # prefilter: centre-to-antisolar angle minus half-diagonal

def uv(r, d):
    r, d = np.radians(r), np.radians(d)
    return np.stack([np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)], -1)

def flags(jd, lat, lon, height, ra, dec, a, b, n=11):
    """Does the field (tangent-plane rectangle, half-sides a,b in tan units, axes along RA/Dec) touch the umbra,
    seen from the site, at each radius? Only above-horizon field points count."""
    N = len(jd); out = {k: np.zeros(N, bool) for k in RADII}
    g = np.linspace(-1, 1, n); gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
    C = uv(ra, dec)
    E = np.stack([-np.sin(np.radians(ra)), np.cos(np.radians(ra)), np.zeros(N)], -1)
    Nn = np.cross(C, E)
    for s in range(0, N, 20000):
        sl = slice(s, min(s+20000, N))
        t = Time(jd[sl], format="jd", scale="utc")
        loc = EarthLocation(lat=lat[sl]*u.deg, lon=lon[sl]*u.deg, height=height[sl]*u.m)
        o = loc.get_gcrs(t).cartesian
        O = np.stack([o.x.to_value(u.km), o.y.to_value(u.km), o.z.to_value(u.km)], -1)
        sc = get_sun(t).cartesian
        S = np.stack([sc.x.value, sc.y.value, sc.z.value], -1); S /= np.linalg.norm(S, axis=-1, keepdims=True)
        sep = np.degrees(np.arccos(np.clip(-(C[sl]*S).sum(-1), -1, 1)))
        diag = np.degrees(np.arctan(np.hypot(a[sl], b[sl])))
        for k, RG in RADII.items():
            idx = np.nonzero(sep - diag < PRE[k])[0]
            # pass 1: field centre only; pass 2: the full n x n grid for fields whose centre is outside
            for pts_x, pts_y, chunk in [(np.zeros(1), np.zeros(1), 20000), (gx, gy, 2000)]:
                todo = idx[~out[k][idx + s]]
                for c0 in range(0, len(todo), chunk):
                    ii = todo[c0:c0+chunk]; gi = ii + s
                    U = C[gi][:, None, :] + (a[gi][:, None]*pts_x)[..., None]*E[gi][:, None, :] + (b[gi][:, None]*pts_y)[..., None]*Nn[gi][:, None, :]
                    U /= np.linalg.norm(U, axis=-1, keepdims=True)
                    Oi = O[ii][:, None, :]; Si = S[ii][:, None, :]
                    bb = (U*Oi).sum(-1); cc = (Oi**2).sum(-1) - RG**2
                    Pp = Oi + (-bb + np.sqrt(bb*bb - cc))[..., None]*U
                    along = -(Pp*Si).sum(-1); perp = np.linalg.norm(Pp + along[..., None]*Si, axis=-1)
                    out[k][gi] = ((along > 0) & (perp < RE - along*ALPHA) & (bb > 0)).any(-1)
    return out

def fraction(jd, lat, lon, height, ra, dec, a, b, RG=42164.0, n=21):
    """Fraction of the field (same rectangle) inside the umbra at radius RG."""
    N = len(jd); out = np.zeros(N); h = (np.arange(n) + 0.5)/n*2 - 1
    gx, gy = [v.ravel() for v in np.meshgrid(h, h)]
    C = uv(ra, dec); E = np.stack([-np.sin(np.radians(ra)), np.cos(np.radians(ra)), np.zeros(N)], -1); Nn = np.cross(C, E)
    t = Time(jd, format="jd", scale="utc")
    o = EarthLocation(lat=lat*u.deg, lon=lon*u.deg, height=height*u.m).get_gcrs(t).cartesian
    O = np.stack([o.x.to_value(u.km), o.y.to_value(u.km), o.z.to_value(u.km)], -1)
    sc = get_sun(t).cartesian; S = np.stack([sc.x.value, sc.y.value, sc.z.value], -1); S /= np.linalg.norm(S, axis=-1, keepdims=True)
    for c0 in range(0, N, 1000):
        i = slice(c0, c0+1000)
        U = C[i][:, None, :] + (a[i][:, None]*gx)[..., None]*E[i][:, None, :] + (b[i][:, None]*gy)[..., None]*Nn[i][:, None, :]
        U /= np.linalg.norm(U, axis=-1, keepdims=True)
        Oi = O[i][:, None, :]; Si = S[i][:, None, :]; bb = (U*Oi).sum(-1); cc = (Oi**2).sum(-1) - RG**2
        P = Oi + (-bb + np.sqrt(bb*bb - cc))[..., None]*U
        along = -(P*Si).sum(-1); perp = np.linalg.norm(P + along[..., None]*Si, axis=-1)
        out[i] = ((along > 0) & (perp < RE - along*ALPHA)).mean(-1)
    return out
