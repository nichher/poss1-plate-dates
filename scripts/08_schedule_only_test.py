#!/usr/bin/env python3
"""POST HOC. The nuclear-window test on the observing calendar alone (no transient data), with two day labels.

Follows Watters et al. 2026 (arXiv:2601.21946, Sec. 6.3): POSS-I observing days of plates not fully in the south
(VI/25 plate centre dec + 3.3 deg < 0 excluded; survey plates MLP <= 937) against the authors' own +-1 day window flags
from merged_validation_data_2.csv. A day is 'observed' if any such plate was taken. Two labels for the same nights:
  * night-of date  = VI/25 'Obs' (the local evening date; what DSS DATE-OBS mostly carries)
  * UT date        = night-of date + 1 day (every POSS-I exposure started between dusk and dawn, PST = UT-8)
Reports RR (95% CI), chi-square p, a calendar-shift (circular) null p, and the lag profile RR(L) for 'observing day =
test day + L', L = -3..+3. This was chosen after seeing the transient lag profiles, so it is post hoc.

Inputs: downloads/vi25.tsv, downloads/merged_validation_data_2.csv (01_download_public_data.py)
Outputs: results/schedule_only_test.csv, results/schedule_only_lags.csv
"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency
sys.path.insert(0, os.path.dirname(__file__))
from common import *

M = pd.read_csv(os.path.join(DL, "merged_validation_data_2.csv"), low_memory=False)
days = pd.DatetimeIndex(pd.to_datetime(M.Date))
W = M.Nuclear_Testing_YN_Window_Plus_Minus_1_Day.astype(int).values == 1
T = M.Nuclear_Testing_YN.astype(int).values == 1
lines = [l for l in open(os.path.join(DL, "vi25.tsv")) if not l.startswith("#") and l.strip()]
hdr = lines[0].rstrip("\n").split("\t")
V = pd.DataFrame([l.rstrip("\n").split("\t") for l in lines[3:]], columns=hdr)
V["MLP"] = pd.to_numeric(V.MLP, errors="coerce"); V = V[V.MLP <= 937]
V["Obs"] = pd.to_datetime(V.Obs.str.strip(), errors="coerce")
# two misprinted nights in VI/25 (wrong year, wrong month; see script 14): XE128 = MLP 129, XE098 = MLP 99
for mlp, printed, right in ((129, "1955-02-13", "1953-02-13"), (99, "1955-03-16", "1955-05-16")):
    k = V.MLP == mlp
    assert (V.Obs[k] == pd.Timestamp(printed)).all()
    V.loc[k, "Obs"] = pd.Timestamp(right)
V["de"] = V["_DEB1950"].astype(float)
north_nights = set(V[~(V.de + 3.3 < 0)].Obs.dropna())

rows, lagrows = [], []
for lab, dset in [("night-of date (VI/25 Obs)", north_nights),
                  ("UT date (night-of date + 1 day)", {d + pd.Timedelta(days=1) for d in north_nights})]:
    obs = np.isin(days, pd.DatetimeIndex(sorted(dset)))
    a = np.array([[(~obs & ~W).sum(), (obs & ~W).sum()], [(~obs & W).sum(), (obs & W).sum()]])
    rr = obs[W].mean() / obs[~W].mean(); se = np.sqrt(1/a[1, 1] - 1/a[1].sum() + 1/a[0, 1] - 1/a[0].sum())
    p = chi2_contingency(a, correction=False)[1]
    circ = np.array([obs[np.roll(W, k)].mean() / obs[~np.roll(W, k)].mean() for k in range(7, len(days) - 6)])
    lag = {L: obs[np.roll(T, L)].mean() / obs[~np.roll(T, L)].mean() for L in range(-3, 4)}
    peak = max(lag, key=lag.get)
    rows.append(dict(day_label=lab, observing_days=int(obs.sum()), observing_days_in_window=int(obs[W].sum()),
                     RR=round(rr, 3), RR_lo95=round(rr*np.exp(-1.96*se), 3), RR_hi95=round(rr*np.exp(1.96*se), 3),
                     chi2_p=round(p, 4), calendar_shift_p=round(float(np.mean(circ >= rr)), 4), peak_lag_days=peak,
                     peak_lag_RR=round(lag[peak], 3)))
    for L, v in lag.items():
        lagrows.append(dict(day_label=lab, lag_days=L, RR=round(v, 3)))
R = pd.DataFrame(rows); R.to_csv(os.path.join(RES, "schedule_only_test.csv"), index=False)
pd.DataFrame(lagrows).to_csv(os.path.join(RES, "schedule_only_lags.csv"), index=False)
print(R.to_string(index=False))
print(pd.DataFrame(lagrows).pivot(index="day_label", columns="lag_days", values="RR").to_string())
