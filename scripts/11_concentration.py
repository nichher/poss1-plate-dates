#!/usr/bin/env python3
"""How concentrated is the nuclear-window excess? Published vs corrected dates.

Pre-stated (descriptive): leave-one-plate-out (LOPO) and leave-one-observing-day-out (LONO) RR and chi-square p for the
binary 'any transient that day' test with the authors' +-1 day window flags; greedy count of in-window observing days
(most influential first) that must be dropped to lose p < 0.05 and to reach RR <= 1; Gini of transients per plate and
per observing day. Count-based (not pre-stated, labelled): ratio of mean daily transient counts in vs out of the window
with the k largest window plates removed, and negative-binomial fits with dispersion fixed at 1 vs estimated.

Inputs: data/plate_times_corrected.csv, downloads/merged_validation_data_2.csv
Outputs: results/concentration_summary.csv, results/concentration_count_drops.csv,
         results/concentration_lopo_{published,corrected}.csv, results/concentration_lono_{published,corrected}.csv
"""
import os, sys, warnings
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency, mannwhitneyu
import statsmodels.api as sm
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from common import *

M = pd.read_csv(os.path.join(DL, "merged_validation_data_2.csv"), low_memory=False)
days = pd.DatetimeIndex(pd.to_datetime(M.Date)); D = len(days); DI = pd.Index(days)
W = M.Nuclear_Testing_YN_Window_Plus_Minus_1_Day.astype(int).values == 1
P = pd.read_csv(os.path.join(DATA, "plate_times_corrected.csv"))


def stats(has, w, keep=None):
    if keep is not None:
        has, w = has[keep], w[keep]
    a = np.array([[(~has & ~w).sum(), (has & ~w).sum()], [(~has & w).sum(), (has & w).sum()]])
    return has[w].mean() / has[~w].mean(), chi2_contingency(a, correction=False)[1]


def gini(x):
    x = np.sort(np.asarray(x, float)); n = len(x); c = np.cumsum(x)
    return (n + 1 - 2 * np.sum(c) / c[-1]) / n


summ, drops = [], []
for lab, col in [("published", "svo_published_time_utc"), ("corrected", "corrected_time_utc")]:
    di = DI.get_indexer(pd.to_datetime(P[col], format="ISO8601").dt.normalize()); ok = di >= 0
    cnt = np.zeros(D); np.add.at(cnt, di[ok], P.n_transients.values[ok])
    has = cnt > 0; rr0, p0 = stats(has, W)
    npl = np.zeros(D, int); np.add.at(npl, di[ok], 1)
    L = []
    for i in np.where(ok)[0]:
        c2 = cnt.copy(); c2[di[i]] -= P.n_transients.values[i]
        r, p = stats(c2 > 0, W); L.append((P.plate[i], days[di[i]].date(), bool(W[di[i]]), int(npl[di[i]]), r, p))
    L = pd.DataFrame(L, columns=["plate", "day", "in_window", "plates_that_day", "RR", "p"]); L["dRR"] = L.RR - rr0
    L.round(5).to_csv(os.path.join(RES, f"concentration_lopo_{lab}.csv"), index=False)
    N = []
    for d in np.where(has)[0]:
        keep = np.ones(D, bool); keep[d] = False
        r, p = stats(has, W, keep); N.append((days[d].date(), bool(W[d]), int(npl[d]), int(cnt[d]), r, p))
    N = pd.DataFrame(N, columns=["day", "in_window", "plates", "transients", "RR", "p"]); N["dRR"] = N.RR - rr0
    N.round(5).to_csv(os.path.join(RES, f"concentration_lono_{lab}.csv"), index=False)
    keep = np.ones(D, bool); k = 0; kp = kr = None
    for d in N[N.in_window].sort_values("dRR").day.values:
        keep[DI.get_loc(pd.Timestamp(d))] = False; k += 1
        r, p = stats(has, W, keep)
        if kp is None and p > 0.05: kp = k
        if r <= 1.0: kr = k; break
    pw = P[ok & W[np.clip(di, 0, D - 1)]].sort_values("n_transients", ascending=False)
    summ.append(dict(dates=lab, RR=rr0, chi2_p=p0, window_obs_days=int((W & has).sum()), out_obs_days=int((~W & has).sum()),
                     window_plates=len(pw), lopo_RR_min=L.RR.min(), lopo_RR_max=L.RR.max(), lopo_p_min=L.p.min(), lopo_p_max=L.p.max(),
                     lono_RR_min=N.RR.min(), lono_RR_max=N.RR.max(), lono_p_min=N.p.min(), lono_p_max=N.p.max(),
                     window_days_dropped_to_lose_p05=kp if p0 < 0.05 else "already >= 0.05", window_days_dropped_to_RR1=kr,
                     gini_per_plate=gini(P.n_transients), gini_per_obsday=gini(cnt[has]),
                     top5_plates_share_all=P.n_transients.nlargest(5).sum() / P.n_transients.sum(),
                     top5_plates_share_window=pw.n_transients.head(5).sum() / pw.n_transients.sum()))
    print(f"== {lab}: RR {rr0:.3f} p {p0:.4f}; LOPO RR {L.RR.min():.3f}-{L.RR.max():.3f} p {L.p.min():.3f}-{L.p.max():.3f}; "
          f"LONO RR {N.RR.min():.3f}-{N.RR.max():.3f} p {N.p.min():.3f}-{N.p.max():.3f}; drop to lose p<.05: {kp}, to RR<=1: {kr}")
    print("   top window plates:", pw[["plate", "n_transients"]].head(5).values.tolist())
    # count-based (not pre-stated)
    X = sm.add_constant(W.astype(float))
    for k in [0, 1, 3, 5]:
        c = np.zeros(D); kp_ = ok.copy()
        if k: kp_[pw.index[:k]] = False
        np.add.at(c, di[kp_], P.n_transients.values[kp_])
        g = sm.GLM(c, X, family=sm.families.NegativeBinomial(alpha=1.0)).fit()
        try:
            nb = sm.NegativeBinomial(c, X).fit(disp=0); irr2, p2 = np.exp(nb.params[1]), nb.pvalues[1]
        except Exception:
            irr2, p2 = np.nan, np.nan
        drops.append(dict(dates=lab, top_window_plates_removed=k, removed=";".join(pw.plate.values[:k]),
                          mean_count_ratio=c[W].mean() / c[~W].mean(), IRR_alpha1=np.exp(g.params[1]), p_alpha1=g.pvalues[1],
                          IRR_alpha_est=irr2, p_alpha_est=p2, MWU_p=mannwhitneyu(c[W], c[~W]).pvalue))
S = pd.DataFrame(summ); S.to_csv(os.path.join(RES, "concentration_summary.csv"), index=False)
C = pd.DataFrame(drops); C.to_csv(os.path.join(RES, "concentration_count_drops.csv"), index=False)
print(C.round(4).to_string(index=False))
