#!/usr/bin/env python3
"""Descriptive. Which plates fall outside the 'strict' POSS-I date list in Doherty's VASCO-ML repository?

VASCO-ML (pinned commit, see common.py) restricts its ML decile analysis to transients on 'strict' POSS-I observation
dates (data/poss_i_observing_dates_strict.csv, 370 dates); its README says 107,875 minus "7,942 on 34 dates outside
the strict list". This script matches the published SVO plate dates against that list and reports which plates are
outside it, and which date convention (data/plate_times_corrected.csv shift_days) those plates carry. It only compares
public files; it does not use or infer anything from Doherty's analysis code.

Inputs: data/plate_times_corrected.csv; downloads/poss_i_observing_dates_strict.csv (downloaded here if missing)
Outputs: results/doherty_strict_dates_trace.csv (per plate outside the list), printed summary
"""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from common import *

SF = os.path.join(DL, "poss_i_observing_dates_strict.csv")
if not os.path.exists(SF):
    get(DOHERTY_RAW + "poss_i_observing_dates_strict.csv", out=SF)
strict = set(pd.to_datetime(pd.read_csv(SF).obs_date).dt.date)
P = pd.read_csv(os.path.join(DATA, "plate_times_corrected.csv"))
P["svo_date"] = pd.to_datetime(P.svo_published_time_utc).dt.date
out = P[~P.svo_date.isin(strict)].copy()
out["convention"] = out.shift_days.map({0: "UT date (correct)", 1: "night-of date"}).fillna("wrong month or year")
out[["plate", "year", "svo_date", "vi25_night_date", "shift_days", "convention", "n_transients"]].sort_values(["svo_date", "plate"]) \
    .to_csv(os.path.join(RES, "doherty_strict_dates_trace.csv"), index=False)
ut = P[P.shift_days == 0]
print(f"strict list: {len(strict)} dates")
print(f"SVO dates outside the strict list: {out.svo_date.nunique()} dates, {len(out)} plates, {out.n_transients.sum()} transients")
print("  their convention:", out.convention.value_counts().to_dict(), "| by year:", out.groupby("year").plate.size().to_dict())
print(f"all UT-dated (shift 0) plates: {len(ut)}; of these outside the strict list: {(~ut.svo_date.isin(strict)).sum()}")
print("UT-dated plates inside the strict list (their UT date happens to be another observing night):",
      ut[ut.svo_date.isin(strict)].groupby("year").plate.size().to_dict())
