#!/usr/bin/env python3
"""Build data/plate_times_corrected.csv: one row per plate with the published time, the corrected UT and the evidence.

Rule (see README):
  * VI/25 night-date rule: the SVO/DSS date equals the VI/25 night date ('Obs', the local evening date at Palomar)
    while the SVO time of day is UT (= VI/25 local start + 8 h). Where the SVO date equals the VI/25 night date, the true
    UT date is one day later, so the plate is shifted by +1 day. Where the SVO date is already the UT date (all of 1953
    and some 1949 and 1957 plates), it is left as published.
  * Five plates (XE098, XE128, XE217, XE498, XE603) have a wrong month or year in the DSS/SVO header (DATE_ERRORS below).
    Their UT start is taken from the VI/25 local start time and the night that keeps the plate-number sequence
    (script 14). For XE217, XE498 and XE603 VI/25 already prints that night; for XE128 and XE098 VI/25 itself misprints
    the year or the month. Version 1.0.0 had these five wrong ("decided by the hour angle"): the hour angle fixes only
    the sidereal time, so it cannot tell a wrong month with a clock time moved to match, or a wrong year.
  * Asteroids override the rule if they disagree. On all decisive asteroid plates (28 plates, three independent checks,
    including 1949, 1953 and 1957 controls) the rule and the asteroids agree, so no override is currently needed.
  * The hour-angle test (02) is reported for each plate but is NOT the primary basis: the logged VI/25 hour angle is off
    by one sidereal day on at least 5 plates whose date is otherwise known (XE464, XE468, XE471, XE472, XE584).

Inputs : results/hour_angle_check.csv (02), data/asteroid_checks.csv, optionally downloads/vasco_catalog_v2.0.0.csv
Output : data/plate_times_corrected.csv
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from common import *

ha = pd.read_csv(os.path.join(RES, "hour_angle_check.csv"))
ast = pd.read_csv(os.path.join(DATA, "asteroid_checks.csv"))

# decisive asteroid verdicts per plate (methods B and C; method A agrees but is a nearest-source test)
dec = ast[ast.method.str[:1].isin(["B", "C"])].copy()
dec["says"] = np.where(dec.verdict.str.contains(r"\+1 day"), 1, np.where(dec.verdict.str.startswith("asteroid at published"), 0, -1))
dec = dec[dec.says >= 0].groupby("plate").says.agg(["min", "max"])
assert (dec["min"] == dec["max"]).all(), "a plate has asteroids at both dates"
AST = dec["min"]

# plate: (night date, evening date at Palomar; why). Evidence: scripts/14_sequence_check.py, 15_asteroid_date_pairs.py
DATE_ERRORS = {
    "XE098": ("1955-05-16", "wrong month in DSS and VI/25 (March for May)"),
    "XE128": ("1953-02-13", "wrong year in DSS and VI/25 (1955 for 1953)"),
    "XE217": ("1950-05-15", "wrong date in DSS (that of plate E570)"),
    "XE498": ("1954-05-31", "wrong month in DSS (April 1 for June 1)"),
    "XE603": ("1953-12-31", "wrong year in DSS (1953-01-01 for 1954-01-01)"),
}

dd = ha.vi25_date_minus_svo_days.round(0)
assert set(ha.name[~dd.isin([0, 1])]) <= set(DATE_ERRORS), "a plate with an unexplained VI/25 date"
ha["shift_days"] = np.where(dd == 1, 1, 0)   # the five DATE_ERRORS plates are set below
ha["basis"] = np.where(dd == 1, "VI/25 night date = SVO date (SVO date is the local evening date; UT date is +1 day)",
              np.where(dd == 0, "SVO date is already the UT date of the VI/25 night (not shifted)",
                       ""))
ha["asteroid_says_shift"] = ha.name.map(AST)
dis = ha.asteroid_says_shift.notna() & (ha.asteroid_says_shift != ha.shift_days)
for i in ha.index[dis]:
    ha.loc[i, "shift_days"] = int(ha.loc[i, "asteroid_says_shift"])
    ha.loc[i, "basis"] = "OVERRIDE by asteroid evidence"
ok = ha.asteroid_says_shift.notna() & ~dis
ha.loc[ok, "basis"] = ha.loc[ok, "basis"] + "; confirmed by asteroids"
print(f"plates decided by asteroid methods B and C: {int(ha.asteroid_says_shift.notna().sum())}; disagreements with the night-date rule: {int(dis.sum())}")

svo_t = pd.to_datetime(ha.svo_time_utc)
new_t = svo_t + pd.to_timedelta(ha.shift_days, unit="D")
for p, (night, why) in DATE_ERRORS.items():
    i = ha.index[ha.name == p][0]
    h = hm_to_hours(ha.loc[i, "vi25_local_start_pst"])
    t = pd.Timestamp(night) + pd.Timedelta(hours=h + PST_OFFSET_H + (24 if h < 12 else 0))
    new_t[i] = t.round("s")
    ha.loc[i, "shift_days"] = (new_t[i].normalize() - svo_t[i].normalize()).days      # calendar days, not 0 or 1
    ha.loc[i, "basis"] = why + "; UT start from the VI/25 local start time on the night that keeps the plate sequence"
    # residual of the logged hour angle at the corrected time (1 minute of UT = 1.00274 minutes of sidereal time)
    r = ha.loc[i, "res_svo_min"] + (new_t[i] - svo_t[i]).total_seconds() / 60 * 1.00273791
    ha.loc[i, "res_corrected_min"] = (r + 720) % 1440 - 720
# XE389: the DSS time (07:00) is 24 min later than the log. The logged hour angle and the trail of asteroid 40431 fit the log.
i = ha.index[ha.name == "XE389"][0]; t = pd.Timestamp("1951-06-28 06:36:00")
ha.loc[i, "res_corrected_min"] = ha.loc[i, "res_svo_min"] + (t - svo_t[i]).total_seconds() / 60 * 1.00273791
ha.loc[i, "basis"] += "; start time from VI/25 (DSS time is 24 min late), confirmed by an asteroid"; new_t[i] = t
ha["corrected_time_utc"] = new_t.dt.strftime("%Y-%m-%d %H:%M:%S")

# asteroid evidence summary per plate
def summary(p):
    g = ast[(ast.plate == p) & (ast.method.str[:1].isin(["B", "C"]))]
    s = []
    for _, r in g.iterrows():
        if r.verdict.startswith("not testable") or r.verdict.startswith("ambiguous"):
            continue
        s.append(f"{r.asteroid}: {r.verdict}")
    for _, r in ast[(ast.plate == p) & ast.method.str.startswith("D")].iterrows():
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
cols = ["plate", "year", "svo_published_time_utc", "corrected_time_utc", "shift_days", "basis", "ha_class", "vi25_date_minus_svo_days",
        "ha_residual_published_min", "ha_residual_corrected_min", "vi25_night_date", "vi25_local_start_pst",
        "vi25_start_hour_angle", "vi25_hour_angle_ew", "vi25_exposure_min", "asteroid_check", "n_transients"]
if "doherty_v2_new_ut" in out:
    cols += ["doherty_v2_new_ut", "doherty_v2_minus_corrected_min", "doherty_v2_agrees_within_30min"]
out = out[cols].round(2)
out.to_csv(os.path.join(DATA, "plate_times_corrected.csv"), index=False)
one = out.shift_days == 1; other = ~out.shift_days.isin([0, 1])
print(f"plates: {len(out)}; shifted +1 day: {one.sum()} ({int(out.n_transients[one].sum())} of {int(out.n_transients.sum())} transients); "
      f"wrong month or year: {other.sum()} ({int(out.n_transients[other].sum())} transients)")
print(pd.crosstab(out.year, out.shift_days).to_string())
if "doherty_v2_agrees_within_30min" in out:
    print("Doherty v2.0.0 NEW_UT within 30 min of corrected time:", int(out.doherty_v2_agrees_within_30min.sum()), "of", len(out))
