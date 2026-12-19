#!/usr/bin/env python3
"""Earth-shadow test: are there fewer transients where a sunlit object at geostationary distance (42,164 km) would be
inside Earth's umbra? Run with the published plate times and with the corrected times.

For every transient we intersect the topocentric line of sight (Palomar, mid-exposure) with a sphere of radius 42,164 km
and ask whether that point lies inside the umbral cone. The comparison is FAIR: we keep every plate's transient pattern
exactly as it is and only rotate it (random angle, independently per plate) about the plate centre, which preserves the
plate-edge concentration of transients and the distance of the shadow from the plate centre. Observed counts below the
rotation null mean a deficit.

Inputs : downloads/svo_transients/*.csv (01 --positions), results/hour_angle_check.csv, data/plate_times_corrected.csv
Outputs: results/shadow_test.csv (summary), results/shadow_test_per_plate.csv
Usage  : python scripts/06_shadow_test.py [--reps 5000]
"""
import argparse, os, sys, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from common import *
from astropy.utils import iers
iers.conf.auto_download = False
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_sun, SkyCoord
import astropy.units as u

ap = argparse.ArgumentParser()
ap.add_argument("--reps", type=int, default=5000)
args = ap.parse_args()

RE = 6378.137
AU = 1.495978707e8
ALPHA = (696000 - RE) / AU          # umbral cone half-angle (small-angle)
pal = EarthLocation(lat=PAL_LAT * u.deg, lon=PAL_LON * u.deg, height=PAL_H * u.m)


def uv(r, d):
    r, d = np.radians(r), np.radians(d)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


def in_umbra(U, O, S, R=42164.0):
    """U (...,3) unit vectors; O observer GCRS (km); S unit vector to the Sun."""
    b = U @ O
    cc = O @ O - R**2
    disc = b * b - cc
    d = -b + np.sqrt(np.maximum(disc, 0))
    Pp = O[None, :] + d[..., None] * U
    along = -(Pp @ S)
    perp = np.linalg.norm(Pp + along[..., None] * S[None, :], axis=-1)
    return (along > 0) & (perp < RE - along * ALPHA) & (disc > 0)


def rotmats(c, th):
    K = np.array([[0, -c[2], c[1]], [c[2], 0, -c[0]], [-c[1], c[0], 0]])
    return np.array([np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K for t in th])


def obs_sun(times, exp_min):
    t = Time([pd.Timestamp(x).to_pydatetime() for x in times], scale="utc") + (np.asarray(exp_min) / 2) * u.min
    o = pal.get_gcrs(t)
    O = np.vstack([o.cartesian.x.to(u.km).value, o.cartesian.y.to(u.km).value, o.cartesian.z.to(u.km).value]).T
    s = get_sun(t).cartesian
    S = np.vstack([s.x.value, s.y.value, s.z.value]).T
    return O, S / np.linalg.norm(S, axis=1)[:, None]


P = pd.read_csv(os.path.join(DATA, "plate_times_corrected.csv"))
H = pd.read_csv(os.path.join(RES, "hour_angle_check.csv")).set_index("name")
posdir = os.path.join(DL, "svo_transients")
Tg = {}
for n in P.plate:
    d = pd.read_csv(os.path.join(posdir, f"{n}.csv"))
    Tg[n] = uv(d.ra.values, d.dec.values)
cen = SkyCoord(H.loc[P.plate, "ra_centre_hms"].values, H.loc[P.plate, "dec_centre_dms"].values, unit=(u.hourangle, u.deg))
cen = uv(cen.ra.deg, cen.dec.deg)
exp_min = P.vi25_exposure_min.values.astype(float)
rng = np.random.default_rng(12345)
probe = np.linspace(0, 2 * np.pi, 360, endpoint=False)

summary, perplate = [], []
for lab, col in (("published", "svo_published_time_utc"), ("corrected", "corrected_time_utc")):
    O, S = obs_sun(P[col], exp_min)
    obs = np.array([in_umbra(Tg[n], O[i], S[i]).sum() for i, n in enumerate(P.plate)])
    cand = []
    for i, n in enumerate(P.plate):          # plates for which any rotation could put transients in the umbra
        if obs[i] > 0:
            cand.append(i); continue
        Pr = np.einsum("kij,nj->kni", rotmats(cen[i], probe), Tg[n])
        if in_umbra(Pr, O[i], S[i]).any():
            cand.append(i)
    null = np.zeros((len(cand), args.reps), int)
    for j, i in enumerate(cand):
        th = rng.uniform(0, 2 * np.pi, args.reps)
        for a in range(0, args.reps, 250):
            Pr = np.einsum("kij,nj->kni", rotmats(cen[i], th[a:a + 250]), Tg[P.plate[i]])
            null[j, a:a + 250] = in_umbra(Pr, O[i], S[i]).sum(1)
    nulltot = null.sum(0)
    tot = int(obs.sum())
    p_def = (1 + (nulltot <= tot).sum()) / (args.reps + 1)
    summary.append(dict(times=lab, radius_km=42164, observed_in_umbra=tot, rotation_null_mean=nulltot.mean(), rotation_null_sd=nulltot.std(),
                        ratio_obs_over_null=tot / nulltot.mean(), p_deficit_one_sided=p_def, plates_that_can_touch_umbra=len(cand), reps=args.reps))
    for j, i in enumerate(cand):
        perplate.append(dict(times=lab, plate=P.plate[i], n_transients=len(Tg[P.plate[i]]), observed=int(obs[i]), null_mean=null[j].mean(),
                             null_sd=null[j].std(), z=(obs[i] - null[j].mean()) / max(null[j].std(), 1e-9)))
    print(lab, summary[-1], flush=True)
pd.DataFrame(summary).round(4).to_csv(os.path.join(RES, "shadow_test.csv"), index=False)
pd.DataFrame(perplate).round(3).to_csv(os.path.join(RES, "shadow_test_per_plate.csv"), index=False)
