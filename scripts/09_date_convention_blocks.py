#!/usr/bin/env python3
"""Descriptive / exploratory. Which plates carry a UT date and which a night-of date in the SVO/DSS times?

Leaves out the five plates whose DSS date has a wrong month or year (shift_days not 0 or 1), sorts the other 630 by VI/25 night date and lists the runs of the date convention (shift_days 0 = SVO date is already
the UT date; 1 = SVO date is the night-of date). Lists plates that break a block. If the DSS headers from 07 are
present, also cross-tabulates the convention against DSS scan order (PLATEID), plate grade and SCANNUM.

Inputs: data/plate_times_corrected.csv; optional downloads/dss_headers/ (07_fetch_dss_headers.py)
Outputs: results/date_convention_runs.csv, results/date_convention_exceptions.csv,
         results/date_convention_crosstabs.csv (only with headers)
"""
import glob, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from common import *

P = pd.read_csv(os.path.join(DATA, "plate_times_corrected.csv"))
W = P[~P.shift_days.isin([0, 1])]
print(f"left out, wrong month or year in the DSS date: {', '.join(W.plate)}")
P = P[P.shift_days.isin([0, 1])].copy()
P["night"] = pd.to_datetime(P.vi25_night_date)
P = P.sort_values(["night", "plate"]).reset_index(drop=True)
P["convention"] = np.where(P.shift_days.astype(int) == 1, "night-of date (UT date = +1 day)", "UT date (correct)")
run = (P.shift_days != P.shift_days.shift()).cumsum()
R = P.groupby(run).agg(first_night=("night", "min"), last_night=("night", "max"), convention=("convention", "first"),
                       plates=("plate", "size"), first_plate=("plate", "first"), last_plate=("plate", "last")).reset_index(drop=True)
R["first_night"] = R.first_night.dt.date; R["last_night"] = R.last_night.dt.date
R.to_csv(os.path.join(RES, "date_convention_runs.csv"), index=False)
print(f"runs of the convention in night-date order: {len(R)}"); print(R.to_string(index=False))
# exceptions: single-plate runs, i.e. plates that break a block
E = P[P.groupby(run).plate.transform("size") == 1]
cols = ["plate", "vi25_night_date", "svo_published_time_utc", "corrected_time_utc", "shift_days", "basis", "ha_class",
        "ha_residual_published_min", "ha_residual_corrected_min", "asteroid_check"]
E = E[cols]; E.to_csv(os.path.join(RES, "date_convention_exceptions.csv"), index=False)
print("\nplates that break a block (single-plate runs):"); print(E.to_string(index=False))
print("\nshifted / total by year:", P.groupby("year").shift_days.agg(lambda s: f"{int(s.sum())}/{len(s)}").to_dict())

HD = os.path.join(DL, "dss_headers")
if len(glob.glob(os.path.join(HD, "XE*.txt"))) == 635:
    H = pd.DataFrame([dict(dict(l.rstrip("\n").split("=", 1) for l in open(f) if "=" in l), plate=os.path.basename(f)[:-4])
                      for f in sorted(glob.glob(os.path.join(HD, "XE*.txt")))])
    Q = P.merge(H, on="plate")
    Q["pid36"] = Q.PLATEID.astype(str).str.strip().map(lambda s: int(s, 36))
    Q["PLTGRADE"] = Q.PLTGRADE.replace({"None": "blank", "": "blank"}).fillna("blank")
    Qs = Q.sort_values("pid36"); runs_pid = int((Qs.shift_days != Qs.shift_days.shift()).cumsum().max())
    print(f"\nruns of the convention in DSS scan (PLATEID) order: {runs_pid}")
    out = [dict(variable="runs_in_night_date_order", level="", shift0=len(R), shift1=""),
           dict(variable="runs_in_PLATEID_order", level="", shift0=runs_pid, shift1="")]
    for var in ["PLTGRADE", "SCANNUM"]:
        ct = pd.crosstab(Q[var].astype(str).str.strip(), Q.shift_days)
        print(f"\n{var} x shift_days\n", ct)
        for lev, r in ct.iterrows():
            out.append(dict(variable=var, level=lev, shift0=int(r.get(0, 0)), shift1=int(r.get(1, 0))))
    pd.DataFrame(out).to_csv(os.path.join(RES, "date_convention_crosstabs.csv"), index=False)
else:
    print("\n(DSS headers not found; run 07_fetch_dss_headers.py for the scan-order and plate-grade cross-tabs)")
