#!/usr/bin/env python3
"""What drives transients per plate, and do plate properties explain the nuclear-window effect?

Builds a per-plate table (kept in downloads/derived/, not committed, because it carries VI/25 and DSS header values):
data/plate_times_corrected.csv + VI/25 row (matched by plate centre and night date: Galactic latitude, SAO star count,
seeing rating, start times) + DSS header (plate grade, PLATEID scan order) + Sun/Moon at mid-exposure (corrected UT,
astropy) + field altitude and local mid-exposure hour.

Pre-stated family: Spearman correlation of transients per plate with 12 properties, Holm-corrected over the 12.
Confound check: plate-level OLS of log(transients) on a window indicator (plate's UT day within the authors' +-1 day
window), raw and adjusted for the properties + year, HC3 standard errors, for published and corrected dates.

Needs: 01 (with --positions) and 07.  Inputs: downloads/vi25.tsv, downloads/svo_transients/, downloads/dss_headers/,
       downloads/merged_validation_data_2.csv, data/plate_times_corrected.csv
Outputs: results/plate_property_spearman.csv, results/plate_window_regression.csv, downloads/derived/plates_full.csv
"""
import glob, os, sys, warnings
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import statsmodels.formula.api as smf
from astropy.time import Time
from astropy.coordinates import EarthLocation, AltAz, get_body, get_sun, SkyCoord
import astropy.units as u
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from common import *


def build():
    P = pd.read_csv(os.path.join(DATA, "plate_times_corrected.csv"))
    lines = [l for l in open(os.path.join(DL, "vi25.tsv")) if not l.startswith("#") and l.strip()]
    hdr = lines[0].rstrip("\n").split("\t")
    V = pd.DataFrame([l.rstrip("\n").split("\t") for l in lines[3:]], columns=hdr)

    def sex2deg(s, ra):
        p = s.split(); v = abs(float(p[0])) + float(p[1]) / 60 + float(p[2]) / 3600
        return v * 15 if ra else (-v if s.strip().startswith("-") else v)
    V["ra"] = V["_RA.icrs"].map(lambda s: sex2deg(s, True)); V["de"] = V["_DE.icrs"].map(lambda s: sex2deg(s, False))
    V["Obs"] = pd.to_datetime(V.Obs.str.strip(), errors="coerce")
    cen = []
    for f in sorted(glob.glob(os.path.join(DL, "svo_transients", "XE*.csv"))):
        d = pd.read_csv(f)
        x = np.cos(np.radians(d.dec)) * np.cos(np.radians(d.ra)); y = np.cos(np.radians(d.dec)) * np.sin(np.radians(d.ra))
        z = np.sin(np.radians(d.dec)); X, Y, Z = x.mean(), y.mean(), z.mean(); r = np.sqrt(X*X + Y*Y + Z*Z)
        cen.append(dict(plate=os.path.basename(f)[:-4], cra=np.degrees(np.arctan2(Y, X)) % 360, cdec=np.degrees(np.arcsin(Z / r))))
    P = P.merge(pd.DataFrame(cen), on="plate")
    vx = np.cos(np.radians(V.de)) * np.cos(np.radians(V.ra)); vy = np.cos(np.radians(V.de)) * np.sin(np.radians(V.ra)); vz = np.sin(np.radians(V.de))
    idx = []
    for _, r in P.iterrows():
        px, py, pz = np.cos(np.radians(r.cdec)) * np.cos(np.radians(r.cra)), np.cos(np.radians(r.cdec)) * np.sin(np.radians(r.cra)), np.sin(np.radians(r.cdec))
        s = np.degrees(np.arccos(np.clip(vx*px + vy*py + vz*pz, -1, 1)))
        dd = (V.Obs - pd.Timestamp(r.vi25_night_date)).dt.days.abs()
        idx.append(int(np.argmin(np.where(dd.fillna(999) <= 0, s, s + 100))))
    Mv = V.iloc[idx].reset_index(drop=True)
    for c in ["POSS", "GLAT", "SAO", "Erate"]:
        P["vi_" + c] = Mv[c].values
    P["vi_GLAT"] = pd.to_numeric(P.vi_GLAT.astype(str).str.strip(), errors="coerce")
    P["vi_SAO"] = pd.to_numeric(P.vi_SAO.astype(str).str.strip(), errors="coerce")
    H = pd.DataFrame([dict(dict(l.rstrip("\n").split("=", 1) for l in open(f) if "=" in l), plate=os.path.basename(f)[:-4])
                      for f in sorted(glob.glob(os.path.join(DL, "dss_headers", "XE*.txt")))])
    assert len(H) == 635, "run 07_fetch_dss_headers.py first"
    P = P.merge(H[["plate", "PLATEID", "PLTGRADE"]].rename(columns={"PLATEID": "dss_PLATEID", "PLTGRADE": "dss_PLTGRADE"}), on="plate")
    loc = EarthLocation(lat=PAL_LAT * u.deg, lon=PAL_LON * u.deg, height=PAL_H * u.m)
    t = Time(pd.to_datetime(P.corrected_time_utc).dt.to_pydatetime()) + (P.vi25_exposure_min.fillna(50).values / 2) * u.min
    aa = AltAz(obstime=t, location=loc)
    P["sun_alt_mid"] = get_sun(t).transform_to(aa).alt.deg
    P["moon_alt_mid"] = get_body("moon", t, loc).transform_to(aa).alt.deg
    elong = get_sun(t).separation(get_body("moon", t, loc)).deg
    P["moon_illum"] = (1 - np.cos(np.radians(elong))) / 2
    P["field_alt_mid"] = SkyCoord(P.cra.values * u.deg, P.cdec.values * u.deg).transform_to(aa).alt.deg
    lh = pd.to_datetime(P.corrected_time_utc) - pd.Timedelta(hours=PST_OFFSET_H) + pd.to_timedelta(P.vi25_exposure_min.fillna(50) / 2, unit="min")
    h = lh.dt.hour + lh.dt.minute / 60
    P["local_mid_h_wrapped"] = np.where(h >= 12, h - 24, h)   # hours from local midnight
    os.makedirs(os.path.join(DL, "derived"), exist_ok=True)
    P.to_csv(os.path.join(DL, "derived", "plates_full.csv"), index=False)
    return P


P = build()
M = pd.read_csv(os.path.join(DL, "merged_validation_data_2.csv"), low_memory=False)
days = pd.DatetimeIndex(pd.to_datetime(M.Date)); W = M.Nuclear_Testing_YN_Window_Plus_Minus_1_Day.astype(int).values == 1


def ratemid(s):
    try: return np.mean([float(x) for x in str(s).split("-")])
    except Exception: return np.nan
P["seeing"] = P.vi_Erate.map(ratemid)
P["grade"] = pd.to_numeric(P.dss_PLTGRADE, errors="coerce")
P["pid36"] = P.dss_PLATEID.astype(str).str.strip().map(lambda s: int(s, 36))
P["abs_glat"] = P.vi_GLAT.abs(); P["logn"] = np.log(P.n_transients); P["exp"] = P.vi25_exposure_min
fam = [("seeing", "VI/25 seeing rating (1 best..5)"), ("exp", "exposure (min)"), ("abs_glat", "|Galactic latitude|"),
       ("vi_SAO", "SAO stars on plate (star density)"), ("grade", "DSS plate grade"), ("pid36", "DSS PLATEID scan order"),
       ("year", "year"), ("local_mid_h_wrapped", "local mid-exposure hour"), ("sun_alt_mid", "Sun altitude"),
       ("moon_alt_mid", "Moon altitude"), ("moon_illum", "Moon illumination"), ("field_alt_mid", "field altitude")]
rows = []
for c, lab in fam:
    ok = P[c].notna(); r, p = spearmanr(P.loc[ok, c], P.loc[ok, "n_transients"])
    rows.append(dict(variable=c, label=lab, n_plates=int(ok.sum()), spearman_rho=r, p=p))
F = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
m = len(F); F["holm_p"] = np.minimum(1, np.maximum.accumulate((m - np.arange(m)) * F.p.values))
F.to_csv(os.path.join(RES, "plate_property_spearman.csv"), index=False)
print(F.round(4).to_string(index=False))
print("median transients per plate by |b|:", P.groupby(pd.cut(P.abs_glat, [0, 10, 20, 40, 60, 90])).n_transients.median().to_dict())

cov = ("seeing + exp + abs_glat + np.log(vi_SAO) + C(year) + local_mid_h_wrapped + sun_alt_mid + moon_alt_mid"
       " + moon_illum + field_alt_mid")
res = []
for lab, col in [("published", "svo_published_time_utc"), ("corrected", "corrected_time_utc")]:
    di = pd.Index(days).get_indexer(pd.to_datetime(P[col]).dt.normalize())
    P["win"] = ((di >= 0) & W[np.clip(di, 0, len(W) - 1)]).astype(int)
    d = P[P.seeing.notna()].copy()
    m0 = smf.ols("logn ~ win", data=d).fit(cov_type="HC3")
    m1 = smf.ols("logn ~ win + " + cov, data=d).fit(cov_type="HC3")
    res.append(dict(dates=lab, plates=len(d), window_plates=int(d.win.sum()), ratio_raw=np.exp(m0.params["win"]), p_raw=m0.pvalues["win"],
                    ratio_adjusted=np.exp(m1.params["win"]), p_adjusted=m1.pvalues["win"], r2_adjusted=m1.rsquared))
R = pd.DataFrame(res); R.to_csv(os.path.join(RES, "plate_window_regression.csv"), index=False)
print(R.round(4).to_string(index=False))
