#!/usr/bin/env python3
"""Test of the published POSS-I plate times against the Palomar plate log (VizieR VI/25).

For each plate the log gives: night date (Obs), local start time (ObsE, PST = UT-8), start hour angle (EHA, E/W),
and the B1950 plate centre. We compute the sidereal time at Palomar for a candidate UT start time, subtract the
plate RA (precessed to the date) and compare with the logged hour angle. A one-day error in the date shows up as
a residual of 3.94 minutes of time (one solar day = 1.0027 sidereal days).

Inputs : downloads/vi25.tsv, downloads/svo_plates.csv      (from 01_download_public_data.py)
Output : results/hour_angle_check.csv
"""
import os, sys, io, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from common import *
from astropy.utils import iers
iers.conf.auto_download = False
iers.conf.iers_degraded_accuracy = "warn"
from astropy.time import Time
from astropy.coordinates import SkyCoord, FK4, FK5
import astropy.units as u

# --- read VI/25 (VizieR TSV: header line, units line, dashes line, data) ---
lines = [l for l in open(os.path.join(DL, "vi25.tsv")) if not l.startswith("#") and l.strip()]
vi = pd.read_csv(io.StringIO("".join([lines[0]] + lines[3:])), sep="\t", dtype=str)
vi.columns = [c.strip() for c in vi.columns]
for c in vi.columns:
    vi[c] = vi[c].str.strip()
vi["MLP"] = vi["MLP"].astype(int)

svo = pd.read_csv(os.path.join(DL, "svo_plates.csv"))
svo["MLP"] = svo.name.str[2:].astype(int) + 1        # SVO plate XE### is VI/25 'MLP' number minus 1 (checked below)
m = svo.merge(vi, on="MLP", how="left")
m["svo"] = pd.to_datetime(m.svo_time_utc)
assert m.Obs.notna().all(), "unmatched plates"

# sanity check of the name match: the UT time of day in SVO must equal VI/25 local start + 8 h (mod 24 h) within minutes
tod_vi = (m.ObsE.map(hm_to_hours) + PST_OFFSET_H) % 24
tod_svo = m.svo.dt.hour + m.svo.dt.minute / 60 + m.svo.dt.second / 3600
dt = ((tod_svo - tod_vi + 12) % 24 - 12) * 60
m["tod_mismatch_min"] = dt
print(f"name match check: |time-of-day mismatch| < 5 min for {(dt.abs() < 5).sum()} of {len(m)} plates")

# --- VI/25 'night start' UT time: local date is the Obs date if the start is in the evening, else Obs + 1 day ---
d0 = pd.to_datetime(m.Obs)
tloc = m.ObsE.map(hm_to_hours)
m["ut_night_convention"] = d0 + pd.to_timedelta((tloc < 12).astype(int), unit="D") + pd.to_timedelta(tloc + PST_OFFSET_H, unit="h")
m["ha_logged_h"] = m.EHA.map(hm_to_hours) * np.where(m.EHAew == "W", 1, -1)

cb = SkyCoord(m.RA1950.values, m.DE1950.values, unit=(u.hourangle, u.deg), frame=FK4(equinox="B1950"))
lon = PAL_LON * u.deg


def residual_min(times):
    """computed minus logged hour angle, in minutes of time, wrapped to +-12 h"""
    T = Time(list(times.dt.strftime("%Y-%m-%dT%H:%M:%S")), scale="utc")
    lst = T.sidereal_time("apparent", longitude=lon).hour
    ra = np.array([cb[i].transform_to(FK5(equinox=T[i])).ra.hour for i in range(len(T))])
    r = (lst - ra - m.ha_logged_h.values) * 60
    return (r + 720) % 1440 - 720


m["res_svo_min"] = residual_min(m.svo)
m["res_corrected_min"] = residual_min(m.svo + pd.Timedelta(days=1))
m["res_vi25_night_convention_min"] = residual_min(m.ut_night_convention)

# classification: residual ~0 -> published time fits the log; residual ~ -3.94 min -> published date is one day early
r = m.res_svo_min
m["ha_class"] = np.select([r.abs() < 1.8, (r + 3.94).abs() < 1.8], ["svo_ok", "svo_1day_early"], "unclear")
m["year"] = m.svo.dt.year
m["vi25_date_minus_svo_days"] = ((m.ut_night_convention - m.svo).dt.total_seconds() / 86400).round(2)

keep = ["name", "year", "svo_time_utc", "Obs", "ObsE", "EHA", "EHAew", "res_svo_min", "res_corrected_min",
        "res_vi25_night_convention_min", "vi25_date_minus_svo_days", "ha_class", "Eexp", "RA1950", "DE1950",
        "_RA.icrs", "_DE.icrs", "tod_mismatch_min", "n_transients"]
out = m[keep].rename(columns={"Obs": "vi25_night_date", "ObsE": "vi25_local_start_pst", "EHA": "vi25_start_hour_angle",
                              "EHAew": "vi25_hour_angle_ew", "Eexp": "vi25_exposure_min", "_RA.icrs": "ra_centre_hms", "_DE.icrs": "dec_centre_dms"})
out.to_csv(os.path.join(RES, "hour_angle_check.csv"), index=False)

print("\nhour-angle classification of the published (SVO) times:")
print(m.ha_class.value_counts().to_string())
print("\nby year (plates):")
print(pd.crosstab(m.year, m.ha_class).to_string())
print("\nmedian residual (min of time): published", round(m.res_svo_min.median(), 2),
      "| published + 1 day", round(m.res_corrected_min.median(), 2))
