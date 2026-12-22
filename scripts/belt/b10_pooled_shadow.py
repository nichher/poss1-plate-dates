#!/usr/bin/env python3
"""Section 5e of scripts/shadow_recheck/run_shadow_recheck.py on its own (same code, seeds and order): pooled shadow test on the belt plates.
Usage: pooled_belt.py REPO_ROOT OUTDIR"""
import os,sys,numpy as np,pandas as pd,warnings; warnings.filterwarnings("ignore")
from astropy.utils import iers; iers.conf.auto_download=False
from astropy.time import Time
from astropy.coordinates import EarthLocation,get_sun
import astropy.units as u
ROOT,OUT=sys.argv[1:3]
# ------------------------------------------------------------------ geometry (umbra at geostationary distance)
pal = EarthLocation(lat=33.3563 * u.deg, lon=-116.8648 * u.deg, height=1712 * u.m)
RE = 6378.137; RG = 42164.0; AU = 1.495978707e8; ALPHA = (696000 - RE) / AU


def uv(r, d):
    r, d = np.radians(r), np.radians(d)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


def obs_sun(t):
    o = pal.get_gcrs(t)
    O = np.array([o.cartesian.x.to(u.km).value, o.cartesian.y.to(u.km).value, o.cartesian.z.to(u.km).value]).ravel()
    s = get_sun(t).cartesian
    S = np.array([s.x.value, s.y.value, s.z.value]).ravel(); S /= np.linalg.norm(S)
    return O, S


def shadow(U, O, S):
    """U (...,3) unit lines of sight; O observer (GCRS, km); S unit vector to the Sun. True inside the umbra at RG."""
    b = U @ O; cc = O @ O - RG ** 2; dd = -b + np.sqrt(b * b - cc); Pp = O[None, :] + dd[..., None] * U
    along = -(Pp @ S); perp = np.linalg.norm(Pp + along[..., None] * S[None, :], axis=-1)
    return (along > 0) & (perp < RE - along * ALPHA)


def rotmats(c, thetas):
    K = np.array([[0, -c[2], c[1]], [c[2], 0, -c[0]], [-c[1], c[0], 0]])
    return np.array([np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K for t in thetas])


def untan(x, y, ra0, de0):
    x, y = np.radians(x), np.radians(y); a0, d0 = np.radians(ra0), np.radians(de0)
    den = np.cos(d0) - y * np.sin(d0); ra = a0 + np.arctan2(x, den)
    dec = np.arctan2(np.sin(d0) + y * np.cos(d0), np.hypot(x, den))
    return np.degrees(ra) % 360, np.degrees(dec)


# ------------------------------------------------------------------ 5e. same pooled test on the geostationary-belt plates
BR = os.path.join(ROOT, "results", "belt")
PP = pd.read_csv(os.path.join(BR, "results_perplate.csv"))
BP = pd.read_csv(os.path.join(BR, "plates.csv")).set_index("xe")
SM = pd.read_csv(os.path.join(BR, "plate_summary.csv")).set_index("plate")
CAND = {k: g for k, g in pd.read_csv(os.path.join(BR, "candidates.csv.gz")).groupby("plate")}  # all within r < 2.9 deg
LEVEL = {"loose": 0, "strict": 1, "strict_ir": 2, "vasco_like": 3, "vasco_like_noblue": 4}
RDISC = 2.9
# Plates in the order of the first (local) belt run, so that the seeded random draws below fall on the same plates as
# in pooled_shadow_belt.csv; the order of results/belt/results_perplate.csv is that of the later public run.
ORDER = ("XE669 XE701 XE673 XE615 XE647 XE677 XE680 XE650 XE697 XE622 XE612 XE620 XE586 XE644 XE645 XE646 XE584 XE648 "
         "XE649 XE651 XE587 XE652 XE653 XE654 XE589 XE655 XE656 XE657 XE591 XE658 XE659 XE593 XE595 XE664 XE665 XE666 "
         "XE597 XE667 XE668 XE670 XE606 XE671 XE672 XE674 XE608 XE675 XE676 XE678 XE610 XE679 XE681 XE682 XE613 XE683 "
         "XE684 XE685 XE616 XE686 XE687 XE688 XE618 XE621 XE693 XE694 XE624 XE695 XE696 XE698 XE699 XE700 XE702 XE703").split()
assert sorted(ORDER) == sorted(PP.plate.unique())
PP = PP.assign(_o=PP.plate.map({p: i for i, p in enumerate(ORDER)})).sort_values("_o", kind="stable").drop(columns="_o")
rng = np.random.default_rng(5)
ctl = []
for xe in PP.plate.unique():
    r = BP.loc[xe]; tm = Time(r.t_start_ut) + r.exp / 2 * u.min       # corrected mid-exposure time
    dss = SM.loc[xe, "dss_date"]
    told = tm - 1 * u.day if str(dss)[:10] != tm.iso[:10] else tm     # published (DSS/SVO) date
    rr = RDISC * np.sqrt(rng.uniform(0, 1, 2000)); a = rng.uniform(0, 2 * np.pi, 2000)
    V = uv(*untan(rr * np.cos(a), rr * np.sin(a), r.ra0, r.de0))
    ctl.append(dict(plate=xe, tm=tm.iso, told=told.iso, f_new=shadow(V, *obs_sun(tm)).mean(), f_old=shadow(V, *obs_sun(told)).mean()))
K = pd.DataFrame(ctl).set_index("plate")
inold = {}
for xe in K.index[(K.f_new > 0) | (K.f_old > 0)]:
    X = CAND[xe]; Ot, St = obs_sun(Time(K.loc[xe, "told"]))
    for lev in PP[PP.plate == xe].level.unique():
        Cc = X[X.level.values >= LEVEL[lev]]
        inold[(xe, lev)] = int(shadow(uv(Cc.ra.values, Cc.dec.values), Ot, St).sum())
PPb = PP[PP.plate.isin(set(BP.index[BP.role == "belt"]))]
rng = np.random.default_rng(3); rows = []
for lev, d in PPb.groupby("level"):
    d = d.set_index("plate"); n = d.n.values.astype(float)
    for tc in ["new", "old"]:
        f = K.loc[d.index, "f_" + tc].values
        ins = np.array([d.loc[p, "all_inshadow"] if tc == "new" else inold.get((p, lev), 0) for p in d.index], float)
        NT, TS = n.sum(), ins.sum(); fT = TS / NT; fC = f.mean(); NC = 2000 * len(f); CS = fC * NC
        zP = (fC - fT) / np.sqrt(TS / NT ** 2 + CS / NC ** 2)
        bi = rng.integers(0, len(n), (4000, len(n)))
        dd = f[bi].mean(1) - ins[bi].sum(1) / n[bi].sum(1)
        stat = (n * f).sum(); perm = np.array([(n[rng.permutation(len(n))] * f).sum() for _ in range(20000)])
        rows.append(dict(level=lev, dates=tc, plates=len(n), N_T=int(NT), T_sh=int(TS), fT_pct=100 * fT, fC_pct=100 * fC,
                         ratio=fT / fC, z_poisson=zP, z_plate_boot=(fC - fT) / dd.std(), p_boot=(dd <= 0).mean(),
                         within_plate_ratio=TS / stat, plate_wide_ratio=stat / (NT * fC), p_platewide_perm=(perm <= stat).mean()))
RB = pd.DataFrame(rows); RB.to_csv(os.path.join(OUT, "pooled_shadow_belt_repo.csv"), index=False)

