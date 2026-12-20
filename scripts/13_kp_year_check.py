#!/usr/bin/env python3
"""POST HOC, APPROXIMATE. Does a geomagnetic (Kp) association with 'transient days' survive control for year?

Approximates Cann 2026 (arXiv:2604.04950): Kp = max daily Kp over days d-2..d (the file's Kp_max column), all 2,718
days, no lunar-bin exclusion. Logistic models of 'any transient that day' with the nuclear-window flag, Kp, moon
illumination (+ square), without and with calendar-year fixed effects; Cochran-Armitage trend over Kp bins (<5,5,6,7,8-9).
Not Cann's pipeline; treat as a pointer only.

Inputs: data/plate_times_corrected.csv, downloads/merged_validation_data_2.csv
Output: results/kp_year_check.csv
"""
import os, sys, warnings
import numpy as np, pandas as pd
from scipy.stats import norm
import statsmodels.formula.api as smf
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from common import *

M = pd.read_csv(os.path.join(DL, "merged_validation_data_2.csv"), low_memory=False)
days = pd.DatetimeIndex(pd.to_datetime(M.Date)); D = len(days)
W = M.Nuclear_Testing_YN_Window_Plus_Minus_1_Day.astype(int).values == 1
kp02 = pd.Series(M.Kp_max.astype(float).values).rolling(3, min_periods=1).max().values
bins = np.digitize(np.floor(kp02 + 1e-9), [5, 6, 7, 8])
P = pd.read_csv(os.path.join(DATA, "plate_times_corrected.csv"))


def ca_trend(y, g):
    k = np.unique(g); n = np.array([(g == i).sum() for i in k]); x = np.array([y[g == i].sum() for i in k]); s = k.astype(float)
    N = n.sum(); pb = x.sum() / N
    z = np.sum(s * (x - n * pb)) / np.sqrt(pb * (1 - pb) * (np.sum(n * s * s) - np.sum(n * s) ** 2 / N))
    return z, 2 * norm.sf(abs(z))


rows = []
for lab, col in [("published", "svo_published_time_utc"), ("corrected", "corrected_time_utc")]:
    di = pd.Index(days).get_indexer(pd.to_datetime(P[col]).dt.normalize()); ok = di >= 0
    cnt = np.zeros(D); np.add.at(cnt, di[ok], P.n_transients.values[ok])
    d = pd.DataFrame(dict(y=(cnt > 0).astype(int), w=W.astype(int), kp=kp02, moon=M.moon_illumination.astype(float).values, year=days.year))
    z, pz = ca_trend(d.y.values, bins)
    m1 = smf.logit("y ~ w", d).fit(disp=0)
    m2 = smf.logit("y ~ w + kp + moon + I(moon**2)", d).fit(disp=0)
    m3 = smf.logit("y ~ w + kp + moon + I(moon**2) + C(year)", d).fit(disp=0)
    rows.append(dict(dates=lab, CA_trend_z=z, CA_trend_p=pz, nuclear_OR_alone=np.exp(m1.params["w"]), nuclear_p_alone=m1.pvalues["w"],
                     Kp_OR_per_unit=np.exp(m2.params["kp"]), Kp_p=m2.pvalues["kp"],
                     Kp_OR_per_unit_yearFE=np.exp(m3.params["kp"]), Kp_p_yearFE=m3.pvalues["kp"],
                     nuclear_OR_yearFE=np.exp(m3.params["w"]), nuclear_p_yearFE=m3.pvalues["w"]))
R = pd.DataFrame(rows); R.to_csv(os.path.join(RES, "kp_year_check.csv"), index=False)
print(R.round(4).T.to_string())
print("fraction of days observed by year (published):", d.assign(y=(np.isin(np.arange(D), pd.Index(days).get_indexer(
    pd.to_datetime(P.svo_published_time_utc).dt.normalize())))).groupby("year").y.mean().round(3).to_dict())
print("mean daily Kp_max by year:", pd.Series(M.Kp_max.astype(float).values).groupby(days.year).mean().round(2).to_dict())
