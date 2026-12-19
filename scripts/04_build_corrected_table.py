#!/usr/bin/env python3
"""Build data/plate_times_corrected.csv: one row per plate with the published time, the corrected UT and the evidence.

Rule (see README):
  * a plate is shifted by +1 day when the logged start hour angle fits the published time only after adding one day
    (hour-angle residual of the published time = -3.94 +- 1.8 min of time);
  * the asteroid test overrides the hour angle where they disagree: XE464, XE468, XE471 (and XE472, exposed on the
    same nights) have the asteroid at the PUBLISHED date, so they are not shifted (their logged hour angle is off by a day);
  * XE026 has a marginal hour-angle residual (-1.98 min) but follows the VI/25 night-date convention exactly, so it is shifted;
  * plates whose hour angle fits the published time (all of 1953, a few others) stay as published.

Inputs : results/hour_angle_check.csv (02), data/asteroid_checks.csv, optionally downloads/vasco_catalog_v2.0.0.csv
Output : data/plate_times_corrected.csv
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from common import *

ha = pd.read_csv(os.path.join(RES, "hour_angle_check.csv"))
ast = pd.read_csv(os.path.join(DATA, "asteroid_checks.csv"))

UNSHIFT = {"XE464": "asteroids (385 Ilmatar, 270 Anahita, 659 Nestor, 274 Philagoria) are at the published date on XE464/468/471; XE472 taken the same nights. Logged hour angle is off by a day on these 1949 plates",
           "XE468": "asteroid at published date", "XE471": "asteroid at published date", "XE472": "same nights as XE464-471; not independently tested"}
FORCE_SHIFT = {"XE026": "hour-angle residual marginal (-1.98 min) but VI/25 night-date convention fits (+1.76 min)"}

ha["shift_days"] = (ha.ha_class == "svo_1day_early").astype(int)
ha["basis"] = np.where(ha.ha_class == "svo_ok", "hour angle fits published time",
               np.where(ha.ha_class == "svo_1day_early", "hour angle fits only after +1 day", "hour angle unclear"))
for p, why in UNSHIFT.items():
    i = ha.name == p
    ha.loc[i, "shift_days"] = 0
    ha.loc[i, "basis"] = "OVERRIDE (not shifted): " + why
for p, why in FORCE_SHIFT.items():
    i = ha.name == p
    ha.loc[i, "shift_days"] = 1
    ha.loc[i, "basis"] = "OVERRIDE (shifted): " + why

svo_t = pd.to_datetime(ha.svo_time_utc)
ha["corrected_time_utc"] = (svo_t + pd.to_timedelta(ha.shift_days, unit="D")).dt.strftime("%Y-%m-%d %H:%M:%S")

# asteroid evidence summary per plate
def summary(p):
    g = ast[(ast.plate == p) & (ast.method.str.startswith("B"))]
    s = []
    for _, r in g.iterrows():
        if r.verdict.startswith("not testable") or r.verdict.startswith("ambiguous"):
            continue
        s.append(f"{r.asteroid}: {r.verdict}")
    g = ast[(ast.plate == p) & (ast.method.str.startswith("A"))]
    for _, r in g.iterrows():
        s.append(f"asteroid {r.asteroid}: nearest source {r.offset_arcsec_at_corrected_date:.1f} arcsec (flux rank {int(r.flux_rank_at_corrected_date)}) at corrected-date position vs {r.offset_arcsec_at_published_date:.1f} arcsec (rank {int(r.flux_rank_at_published_date)}) at published-date position")
    return "; ".join(s)

ha["asteroid_check"] = ha.name.map(summary)

v2p = os.path.join(DL, "vasco_catalog_v2.0.0.csv")
if os.path.exists(v2p):
    v2 = pd.read_csv(v2p, usecols=["Name", "NEW_UT"])
    v2 = v2.groupby("Name").NEW_UT.first()
    ha["doherty_v2_new_ut"] = ha.name.map(v2)
    d = (pd.to_datetime(ha.doherty_v2_new_ut, format="ISO8601") - pd.to_datetime(ha.corrected_time_utc)).dt.total_seconds() / 60
    ha["doherty_v2_minus_corrected_min"] = d.round(1)
    ha["doherty_v2_agrees_within_30min"] = d.abs() <= 30

out = ha.rename(columns={"name": "plate", "svo_time_utc": "svo_published_time_utc", "res_svo_min": "ha_residual_published_min",
                         "res_corrected_min": "ha_residual_corrected_min"})
cols = ["plate", "year", "svo_published_time_utc", "corrected_time_utc", "shift_days", "basis", "ha_class",
        "ha_residual_published_min", "ha_residual_corrected_min", "vi25_night_date", "vi25_local_start_pst",
        "vi25_start_hour_angle", "vi25_hour_angle_ew", "vi25_exposure_min", "asteroid_check", "n_transients"]
if "doherty_v2_new_ut" in out:
    cols += ["doherty_v2_new_ut", "doherty_v2_minus_corrected_min", "doherty_v2_agrees_within_30min"]
out = out[cols].round(2)
out.to_csv(os.path.join(DATA, "plate_times_corrected.csv"), index=False)
n = int(out.shift_days.sum())
print(f"plates: {len(out)}; shifted +1 day: {n}; transients on shifted plates: {int(out.n_transients[out.shift_days == 1].sum())} of {int(out.n_transients.sum())}")
print(pd.crosstab(out.year, out.shift_days).to_string())
if "doherty_v2_agrees_within_30min" in out:
    print("Doherty v2.0.0 NEW_UT within 30 min of corrected time:", int(out.doherty_v2_agrees_within_30min.sum()), "of", len(out))
