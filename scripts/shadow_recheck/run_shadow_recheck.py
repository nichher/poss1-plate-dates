#!/usr/bin/env python3
"""Earth-shadow recheck: pooled-control test with plate-level errors, original and corrected plate times.

Single entry point that rebuilds every input from public sources and regenerates the results in
results/shadow_recheck/ (see the README there for what the numbers mean).

  1. Fetch (once) the full SVO 'vanish-bruehl26' list (107,875 transients on 635 plates) and its control sample
     'vanish-bruehl26-controlsample' (100 points per plate) as CSV from SVO's cone-search service, into
     downloads/svo_full/ (git-ignored), and check their SHA-256 against the files used for the published results.
  2. Build the per-plate table from committed repo files: plate centre and exposure from results/hour_angle_check.csv
     (VizieR VI/25), published start time = first ut_observation of each plate in the SVO list, corrected time from
     data/plate_times_corrected.csv, and the superseded '462-plate' shift set from
     data/shadow_recheck_superseded_shift_plates.csv (kept only for the comparison rows labelled t_new).
  3. Draw our own uniform control 'U': 180 points per plate, uniform in a 6 x 6 deg tangent-plane square about the
     plate centre (numpy default_rng seed 1, plates in name order).
  4. Flag every transient / control point whose line of sight from Palomar meets the 42,164 km sphere inside Earth's
     umbra, at exposure start and mid-exposure, for each set of times.
  5. Pooled test with Poisson and plate-bootstrap errors, plate-count permutations, leave-plates-out ratios, per-plate
     table, within-plate rotation null; and the same pooled test on the 52 testable geostationary-belt plates from
     the committed candidate tables in results/belt/.

Outputs (results/shadow_recheck/, or --out DIR):
  pooled_shadow_pilot_repo.csv, shadow_plates_pilot_repo.csv, shadow_plates_table_repo.csv,
  pooled_ratio_leave_out_repo.csv, rotation_null_pilot_repo.csv, pooled_shadow_belt_repo.csv

Usage:  python -I scripts/shadow_recheck/run_shadow_recheck.py [--out DIR] [--no-verify]
Runtime about 20 min on 2 CPUs (the permutation tests dominate); download ~15 MB the first time.
Requires numpy, pandas, astropy, requests (requirements.txt). Random seeds are fixed, so reruns are identical.
"""
import argparse, hashlib, io, os, sys, time, warnings
import numpy as np, pandas as pd
import requests

warnings.filterwarnings("ignore")
from astropy.utils import iers
iers.conf.auto_download = False
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_sun
import astropy.units as u

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DL = os.path.join(ROOT, "downloads", "svo_full")
ap = argparse.ArgumentParser()
ap.add_argument("--out", default=os.path.join(ROOT, "results", "shadow_recheck"))
ap.add_argument("--no-verify", action="store_true", help="skip the SHA-256 check of the SVO files")
args = ap.parse_args()
OUT = os.path.abspath(args.out)
os.makedirs(OUT, exist_ok=True)
T0 = time.time()

# ------------------------------------------------------------------ 1. SVO lists
SVO_CS = "https://svocats.cab.inta-csic.es/{cat}/cs.php?RA=180.000000&DEC=0.000000&SR=180.000000&VERB=2&format=ascii"
SVO_FILES = {  # catalogue -> (local file, SHA-256 of the copy used for the published results, downloaded 2026-12-18/20)
    "vanish-bruehl26": ("vanish-bruehl26.csv", "e7d62441aeeb5e5df9bbf54e176649252faa08345cfc1bbc05475481e337e7af"),
    "vanish-bruehl26-controlsample": ("vanish-bruehl26-controlsample.csv",
                                      "64c9115766ff04246648a757124b42478a20add360ad2aabe411830e682432fa"),
}


def fetch(cat):
    fn, sha = SVO_FILES[cat]
    path = os.path.join(DL, fn)
    if not os.path.exists(path):
        os.makedirs(DL, exist_ok=True)
        print("downloading", cat, "from SVO ...", flush=True)
        for k in range(4):
            try:
                r = requests.get(SVO_CS.format(cat=cat), timeout=600,
                                 headers={"User-Agent": "poss1-plate-dates/1.0 (research reproduction script)"})
                r.raise_for_status()
                break
            except Exception as e:
                if k == 3:
                    raise RuntimeError(f"download failed: {cat}: {e}")
                time.sleep(10 * (k + 1))
        with open(path + ".part", "wb") as f:
            f.write(r.content)
        os.replace(path + ".part", path)
    got = hashlib.sha256(open(path, "rb").read()).hexdigest()
    if got != sha and not args.no_verify:
        sys.exit(f"{path}: SHA-256 {got} differs from the published copy ({sha}). The SVO catalogue may have been "
                 f"updated; rerun with --no-verify to use it anyway (results may then differ).")
    df = pd.read_csv(path)
    df.columns = [c.lstrip("#") for c in df.columns]
    return df


T = fetch("vanish-bruehl26")
C = fetch("vanish-bruehl26-controlsample")
assert len(T) == 107875 and len(C) == 63500 and T.name.nunique() == 635, (len(T), len(C))
print(f"SVO list: {len(T)} transients, {len(C)} control points, {T.name.nunique()} plates")

# ------------------------------------------------------------------ 2. plate table
H = pd.read_csv(os.path.join(ROOT, "results", "hour_angle_check.csv"), index_col="name")
rp = pd.read_csv(os.path.join(ROOT, "data", "plate_times_corrected.csv"), index_col=0)
sup = set(pd.read_csv(os.path.join(ROOT, "data", "shadow_recheck_superseded_shift_plates.csv")).plate)


def sexa(s, deg=False):
    a = [float(x) for x in str(s).split()]
    sg = -1 if str(s).strip().startswith("-") else 1
    a[0] = abs(a[0]); val = a[0] + a[1] / 60 + a[2] / 3600
    return sg * val * (1 if deg else 15)


plates = np.array(sorted(T.name.unique()))
P = pd.DataFrame(index=pd.Index(plates, name="name"))
P["exp"] = H.vi25_exposure_min.reindex(plates).astype(float).values
P["ra0"] = H.ra_centre_hms.reindex(plates).map(sexa).values
P["de0"] = H.dec_centre_dms.reindex(plates).map(lambda s: sexa(s, True)).values
# The original pipeline passed the centres through two CSV files (pandas write/read); doing the same here makes the
# floats bit-identical (the change is ~1e-13 deg and does not affect any result, but keeps the check exact).
for _ in range(2):
    P = pd.read_csv(io.StringIO(P.to_csv()), index_col=0)
P["t_old"] = T.groupby("name").ut_observation.first().reindex(plates).values
P["t_new"] = [(Time(t) + 1 * u.day).iso if n in sup else Time(t).iso for n, t in zip(P.index, P.t_old)]
assert set(rp.index) == set(P.index) and len(sup) == 462
assert (pd.to_datetime(rp.svo_published_time_utc.reindex(P.index)) == pd.to_datetime(P.t_old)).all()
P["t_repo"] = [Time(t).iso for t in rp.corrected_time_utc.reindex(P.index)]
TIMES = ["t_old", "t_new", "t_repo"]
print("corrected (repo) times shift", int((rp.shift_days == 1).sum()), "plates by +1 day and change the month or year of", int((~rp.shift_days.isin([0, 1])).sum()), "; superseded set shifts", len(sup))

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


# ------------------------------------------------------------------ 3. uniform control U
rng = np.random.default_rng(1)
rows = []
for n, r in P.iterrows():
    x = rng.uniform(-3, 3, 180); y = rng.uniform(-3, 3, 180); a, b = untan(x, y, r.ra0, r.de0)
    rows.append(pd.DataFrame({"ra": a, "dec": b, "name": n}))
U = pd.concat(rows, ignore_index=True)


# ------------------------------------------------------------------ 4. umbra flags
def shadow_flags(df, racol, deccol, tcol, frac):
    out = np.zeros(len(df), bool)
    for n, ii in df.groupby("name").indices.items():
        O, S = obs_sun(Time(P.loc[n, tcol]) + frac * P.loc[n, "exp"] * u.min)
        out[ii] = shadow(uv(df[racol].values[ii], df[deccol].values[ii]), O, S)
    return out


res = {}
for tc in TIMES:
    for lab, fr in [("start", 0.0), ("mid", 0.5)]:
        res[(tc, lab, "T")] = shadow_flags(T, "RA", "DEC", tc, fr)
        res[(tc, lab, "C")] = shadow_flags(C, "RA", "DEC", tc, fr)
        res[(tc, lab, "U")] = shadow_flags(U, "ra", "dec", tc, fr)
print("SVO control flag agreement with our geometry (published times, start):",
      round((res[("t_old", "start", "C")] == C.in_earth_shadow.astype(bool)).mean(), 4))
print(f"flags done ({time.time() - T0:.0f} s)", flush=True)

# ------------------------------------------------------------------ 5a. pooled-control test, plate-aware errors
ip = {n: i for i, n in enumerate(plates)}
tp = T.name.map(ip).values; cp = {"C": C.name.map(ip).values, "U": U.name.map(ip).values}
nT = np.bincount(tp, minlength=len(plates)).astype(float)
expo = P.exp.values.astype(float); rate = nT / expo
decband = np.floor(P.de0.values / 10).astype(int)
rng = np.random.default_rng(7); B = 4000; NP = 20000
boot_idx = rng.integers(0, len(plates), (B, len(plates)))
rows = []; shp = []; perplate = {}
for tc in TIMES:
    for ep in ["start", "mid"]:
        tsh = np.bincount(tp, weights=res[(tc, ep, "T")], minlength=len(plates))
        for cs in ["C", "U"]:
            cc = cp[cs]; nC = np.bincount(cc, minlength=len(plates)).astype(float)
            csh = np.bincount(cc, weights=res[(tc, ep, cs)], minlength=len(plates))
            fp = csh / nC
            perplate[(tc, ep, cs)] = (fp, tsh)
            NT, NC, TS, CS = nT.sum(), nC.sum(), tsh.sum(), csh.sum()
            fT, fC = TS / NT, CS / NC
            zP = (fC - fT) / np.sqrt(TS / NT ** 2 + CS / NC ** 2)          # Poisson errors in quadrature
            bT = nT[boot_idx].sum(1); bTS = tsh[boot_idx].sum(1); bC = nC[boot_idx].sum(1); bCS = csh[boot_idx].sum(1)
            d = bCS / bC - bTS / bT                                           # plate-cluster bootstrap
            zB = (fC - fT) / d.std(); pB = (d <= 0).mean()
            Econd = (nT * fp).sum(); Epool = NT * fC; stat = Econd
            perm = np.array([(nT[rng.permutation(len(plates))] * fp).sum() for _ in range(NP)])
            ps = []
            for _ in range(NP):
                q = nT.copy()
                for b in np.unique(decband):
                    ii = np.where(decband == b)[0]; q[ii] = nT[rng.permutation(ii)]
                ps.append((q * fp).sum())
            ps = np.array(ps)
            pr = np.array([(rate[rng.permutation(len(plates))] * expo * fp).sum() for _ in range(NP)])
            rows.append(dict(times=tc, epoch=ep, control=cs, N_T=int(NT), T_sh=int(TS), fT_pct=100 * fT, N_C=int(NC),
                             C_sh=int(CS), fC_pct=100 * fC, ratio=fT / fC, deficit_pct=100 * (1 - fT / fC), z_poisson=zP,
                             z_plate_boot=zB, p_boot_no_deficit=pB, n_shadow_plates=int((fp > 0).sum()),
                             E_pooled=Epool, E_cond=Econd, within_plate_ratio=TS / Econd, plate_wide_ratio=Econd / Epool,
                             p_platewide_perm=(perm <= stat).mean(), p_platewide_perm_decstrata=(ps <= stat).mean(),
                             p_platewide_perm_rate=(pr <= stat).mean()))
            if cs == "C":
                for i in np.where(fp > 0)[0]:
                    shp.append(dict(times=tc, epoch=ep, plate=plates[i], t=P[tc].iloc[i], dec=round(P.de0.iloc[i], 1),
                                    f_ctrl=fp[i], n_tr=int(nT[i]), T_sh=int(tsh[i]), exp=expo[i],
                                    rate_per_min=round(nT[i] / expo[i], 2), rate_pctile=round(100 * (rate < rate[i]).mean(), 0)))
        print(f"  pooled test {tc} {ep} done ({time.time() - T0:.0f} s)", flush=True)
R = pd.DataFrame(rows); S = pd.DataFrame(shp)
R.to_csv(os.path.join(OUT, "pooled_shadow_pilot_repo.csv"), index=False)
S.to_csv(os.path.join(OUT, "shadow_plates_pilot_repo.csv"), index=False)

# ------------------------------------------------------------------ 5b. per-plate table (corrected times)
touch = set()
for ep in ["start", "mid"]:
    for cs in ["C", "U"]:
        touch |= set(plates[perplate[("t_repo", ep, cs)][0] > 0])
pt = []
for n in sorted(touch):
    i = ip[n]; r = rp.loc[n]
    pt.append(dict(plate=n, corrected_ut=P.t_repo.iloc[i], published_ut=P.t_old.iloc[i], shift_days=int(r.shift_days),
                   asteroid_confirmed=isinstance(r.asteroid_check, str), dec=round(P.de0.iloc[i], 1), exp_min=expo[i],
                   shadow_frac_start_C=round(perplate[("t_repo", "start", "C")][0][i], 3),
                   shadow_frac_start_U=round(perplate[("t_repo", "start", "U")][0][i], 3),
                   shadow_frac_mid_C=round(perplate[("t_repo", "mid", "C")][0][i], 3),
                   shadow_frac_mid_U=round(perplate[("t_repo", "mid", "U")][0][i], 3),
                   n_transients=int(nT[i]), T_in_umbra_start=int(perplate[("t_repo", "start", "C")][1][i]),
                   T_in_umbra_mid=int(perplate[("t_repo", "mid", "C")][1][i]),
                   rate_per_min=round(rate[i], 2), rate_pctile=round(100 * (rate < rate[i]).mean(), 0)))
PT = pd.DataFrame(pt); PT.to_csv(os.path.join(OUT, "shadow_plates_table_repo.csv"), index=False)

# ------------------------------------------------------------------ 5c. leave-plates-out ratios
up = U.name.map(ip).values; cpp = C.name.map(ip).values
out = []
for tc in TIMES:
    for ep in ["start", "mid"]:
        tsh = np.bincount(tp, weights=res[(tc, ep, "T")], minlength=len(plates))
        for cs, cc in [("C", cpp), ("U", up)]:
            nC = np.bincount(cc, minlength=len(plates)).astype(float)
            csh = np.bincount(cc, weights=res[(tc, ep, cs)], minlength=len(plates))
            for drop in [[], ["XE472", "XE532"], ["XE532"], ["XE472"], ["XE422"], ["XE415"]]:
                m = ~np.isin(plates, drop)
                fT = tsh[m].sum() / nT[m].sum(); fC = csh[m].sum() / nC[m].sum()
                out.append(dict(times=tc, epoch=ep, control=cs, dropped="+".join(drop) or "-", ratio=round(fT / fC, 3)))
O = pd.DataFrame(out).pivot_table(index=["times", "epoch", "control"], columns="dropped", values="ratio")
O.to_csv(os.path.join(OUT, "pooled_ratio_leave_out_repo.csv"))

# ------------------------------------------------------------------ 5d. within-plate rotation null
rng = np.random.default_rng(11); NR = 1000
th = rng.uniform(0, 2 * np.pi, (NR,))
rot = []
for tc in TIMES:
    for ep, fr in [("start", 0.0), ("mid", 0.5)]:
        obs_tot = 0; null = np.zeros(NR)
        for n, ii in T.groupby("name").indices.items():
            r = P.loc[n]
            Ov, S_ = obs_sun(Time(r[tc]) + fr * r.exp * u.min)
            c = uv(r.ra0, r.de0)[0]
            if np.degrees(np.arccos(np.clip(-S_ @ c, -1, 1))) > 25:   # no rotation can bring the umbra onto the plate
                continue
            V = uv(T.RA.values[ii], T.DEC.values[ii])
            obs_tot += shadow(V, Ov, S_).sum()
            VV = np.einsum("kij,nj->kni", rotmats(c, -th), V)        # rotating sources by -theta = mask by +theta
            null += shadow(VV, Ov, S_).sum(1)
        rot.append(dict(times=tc, epoch=ep, obs=int(obs_tot), null_mean=null.mean(), null_sd=null.std(),
                        ratio=obs_tot / null.mean(), p_deficit=(null <= obs_tot).mean()))
RO = pd.DataFrame(rot); RO.to_csv(os.path.join(OUT, "rotation_null_pilot_repo.csv"), index=False)
print(f"pilot part done ({time.time() - T0:.0f} s)", flush=True)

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

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(R[["times", "epoch", "control", "T_sh", "C_sh", "ratio", "deficit_pct", "z_poisson", "z_plate_boot", "n_shadow_plates"]].round(3).to_string())
print(PT[["plate", "corrected_ut", "shadow_frac_start_C", "shadow_frac_mid_C", "n_transients", "rate_pctile"]].to_string())
print(RB.round(3).to_string())
print(f"done in {time.time() - T0:.0f} s; outputs in {OUT}")
