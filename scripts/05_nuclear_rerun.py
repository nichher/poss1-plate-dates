#!/usr/bin/env python3
"""Re-run the published nuclear-test association on the authors' own daily file, with original and corrected plate dates.

Inputs
  downloads/merged_validation_data_2.csv   Bruehl & Villarroel's daily file (2,718 days, nuclear-window flags, covariates),
                                           from Doherty's public VASCO-ML repo (pinned commit, see common.py)
  data/plate_times_corrected.csv           this repository (published and corrected plate times, transients per plate)
  downloads/vasco_catalog_v2.0.0.csv       (optional) Doherty's own corrected times (NEW_UT) for comparison
  downloads/svo_transients/*.csv           (optional, from 01 --positions) for the 'sunlit-only' model

Method: the daily number of transients is the sum of transients on the plates exposed that (UT) day. The published
daily counts are rebuilt first and must equal the authors' file day for day. Then the same counts are rebuilt with the
corrected plate dates and every statistic is recomputed with the authors' own window flags. Tests: 2x2 chi-square of
'any transient that day' vs 'day within +-1 day of a test'; relative risk with 95% CI; Mann-Whitney on daily counts;
10,000 day-label shuffles (seed 42); 10,000 block shuffles (30/60/90 d); calendar-shift (circular) null that keeps both
calendars intact; offsets -2..+2 days; season-matched nulls; a post-hoc [0,+2] window; a local-evening date label;
and a negative-binomial GLM (alpha fixed at 1 as statsmodels does by default, and with alpha estimated) with UFOCAT,
moon, cloud, precipitation covariates (the file's cloud column and, if downloaded, the NOAA San Diego series).
Outputs: results/nuclear_rerun_tests.csv, results/nuclear_rerun_sensitivity.csv, results/nuclear_rerun_nb.csv,
         results/nuclear_rerun_nb_circular.csv
Run time: a few minutes.
"""
import os, sys, warnings
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency, mannwhitneyu
import statsmodels.api as sm
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(__file__))
from common import *

M = pd.read_csv(os.path.join(DL, "merged_validation_data_2.csv"), low_memory=False)
M["Date"] = pd.to_datetime(M.Date)
days = pd.DatetimeIndex(M.Date)
P = pd.read_csv(os.path.join(DATA, "plate_times_corrected.csv"))

def counts_by_date(times, n):
    d = pd.to_datetime(times, format="ISO8601").dt.normalize()
    return pd.Series(n.values, index=d.values).groupby(level=0).sum().reindex(days, fill_value=0)

NSHIFT = int(P.shift_days.sum())
CORR = f"corrected UT dates ({NSHIFT} plates +1 day)"
variants = {
    "published (SVO) dates": P.svo_published_time_utc,
    CORR: P.corrected_time_utc,
}
if "doherty_v2_new_ut" in P:
    variants["Doherty v2.0.0 NEW_UT"] = P.doherty_v2_new_ut
cnt = {k: counts_by_date(v, P.n_transients) for k, v in variants.items()}
same = (cnt["published (SVO) dates"].values == M.Total_Transients.values)
print(f"daily counts rebuilt from the SVO list equal the authors' file on {same.sum()} of {len(M)} days "
      f"(transients in range: {cnt['published (SVO) dates'].sum()} vs {int(M.Total_Transients.sum())})")

W = M.Nuclear_Testing_YN_Window_Plus_Minus_1_Day.astype(int).values == 1
print("test days flagged:", int(M.Nuclear_Testing_YN.astype(int).sum()), "| days in +-1 day window:", int(W.sum()))
offcols = {"2 days before": "Two_Days_BEFORE_Nuclear_Testing_YN", "1 day before": "One_Day_BEFORE_Nuclear_Testing_YN",
           "same day": "Nuclear_Testing_YN", "1 day after": "One_Day_AFTER_Nuclear_Testing_YN",
           "2 days after": "Two_Days_AFTER_Nuclear_Testing_YN"}
offsets = {k: M[c].fillna(0).astype(float).values == 1 for k, c in offcols.items()}
rng = np.random.default_rng(42)

def rr(has, w):
    return has[w].mean() / has[~w].mean()

def table(has, w):
    a = np.array([[(~has & ~w).sum(), (has & ~w).sum()], [(~has & w).sum(), (has & w).sum()]])
    return a, chi2_contingency(a, correction=False)

rows = []
for lab, c in cnt.items():
    has = c.values > 0
    a, (c2, p, _, _) = table(has, W)
    r = rr(has, W)
    se = np.sqrt(1/a[1, 1] - 1/a[1].sum() + 1/a[0, 1] - 1/a[0].sum())
    mw = mannwhitneyu(c.values[W], c.values[~W]).pvalue
    iid = np.array([rr(has, rng.permutation(W)) for _ in range(10000)])
    circ = np.array([rr(has, np.roll(W, k)) for k in range(7, len(days) - 6)])
    bl = {}
    for b in (30, 60, 90):
        nb_ = int(np.ceil(len(W) / b))
        B = [W[i*b:(i+1)*b] for i in range(nb_)]
        bl[b] = np.mean(np.array([rr(has, np.concatenate([B[j] for j in rng.permutation(nb_)])) for _ in range(10000)]) >= r)
    row = dict(timestamps=lab, transient_days=int(has.sum()), in_window_days_with_transient=int(a[1, 1]),
               window_days=int(W.sum()), pct_in_window=100*a[1, 1]/a[1].sum(), pct_out_of_window=100*a[0, 1]/a[0].sum(),
               RR=r, RR_lo=r*np.exp(-1.96*se), RR_hi=r*np.exp(1.96*se), chi2=c2, p_chi2=p, p_mann_whitney=mw,
               p_day_shuffle=np.mean(iid >= r), p_block30=bl[30], p_block60=bl[60], p_block90=bl[90], p_calendar_shift=np.mean(circ >= r))
    for k, f in offsets.items():
        row[f"RR {k}"] = rr(has, f)
        row[f"p {k}"] = chi2_contingency(np.array([[(~has & ~f).sum(), (has & ~f).sum()], [(~has & f).sum(), (has & f).sum()]]), correction=False)[1]
    rows.append(row)
    print(lab, "RR %.3f (%.2f-%.2f) p_chi2 %.4f p_shuffle %.4f p_calendar_shift %.3f" % (r, row["RR_lo"], row["RR_hi"], p, row["p_day_shuffle"], row["p_calendar_shift"]), flush=True)
pd.DataFrame(rows).to_csv(os.path.join(RES, "nuclear_rerun_tests.csv"), index=False)

# ---- sensitivity: season-matched nulls, a post-hoc [0,+2] window, and a local-evening ('night-of') date label ----
# Season-matched nulls compare the +-1 day window with nearby days of the same season, which respects the Moon/weather
# cycle of the observing schedule better than a whole-calendar shift. 'local band D': window days vs days 2..D days from
# the nearest test (2x2 chi-square). 'shift 5-60': the window flags moved by 5..60 days either way (p = rank of observed).
T_ = M.Nuclear_Testing_YN.astype(int).values == 1
tdays = np.where(T_)[0]
dist = np.array([np.min(np.abs(tdays - i)) for i in range(len(days))])
w02 = np.zeros(len(days), bool)
for k in (0, 1, 2):
    w02[np.clip(tdays + k, 0, len(days) - 1)] = True
sens_variants = dict(cnt)
sens_variants["local evening ('night-of') date for every plate"] = counts_by_date(
    (pd.to_datetime(P.corrected_time_utc) - pd.Timedelta(days=1)).dt.strftime("%Y-%m-%d %H:%M:%S"), P.n_transients)
srows = []
for lab, c in sens_variants.items():
    has = c.values > 0
    a, (c2, p, _, _) = table(has, W)
    r = rr(has, W)
    se = np.sqrt(1/a[1, 1] - 1/a[1].sum() + 1/a[0, 1] - 1/a[0].sum())
    row = dict(timestamps=lab, RR=r, RR_lo=r*np.exp(-1.96*se), RR_hi=r*np.exp(1.96*se), p_chi2=p,
               p_calendar_shift=np.mean(np.array([rr(has, np.roll(W, k)) for k in range(7, len(days) - 6)]) >= r))
    for D in (7, 15, 30):
        band = (dist >= 2) & (dist <= D)
        row[f"RR_vs_local_band_2_{D}d"] = has[W].mean() / has[band].mean()
        row[f"p_local_band_2_{D}d"] = chi2_contingency(np.array([[has[W].sum(), (~has[W]).sum()], [has[band].sum(), (~has[band]).sum()]]), correction=False)[1]
    ks = [k for k in range(-60, 61) if abs(k) >= 5]
    vals = np.array([rr(has, np.roll(W, k)) for k in ks])
    row["p_shift_5_60d"] = (np.sum(vals >= r) + 1) / (len(vals) + 1)
    # post-hoc window [test day, +2 days] (chosen after seeing the lag profile; reported only to show its size)
    a2, (_, p2, _, _) = table(has, w02)
    row["RR_window_0_to_plus2_posthoc"] = rr(has, w02)
    row["p_chi2_window_0_to_plus2_posthoc"] = p2
    row["p_calendar_shift_window_0_to_plus2_posthoc"] = np.mean(np.array([rr(has, np.roll(w02, k)) for k in range(7, len(days) - 6)]) >= rr(has, w02))
    srows.append(row)
SENS = pd.DataFrame(srows)
SENS.to_csv(os.path.join(RES, "nuclear_rerun_sensitivity.csv"), index=False)
print(SENS.round(4).T.to_string())

# ---- negative-binomial models ----
pp = M.precip_probability.astype(float)
cov = pd.DataFrame({"U": M.Independent_UFOCAT_Sightings_Per_Date.astype(float), "M": M.moon_illumination.astype(float),
                    "C": M.cloud_cover_estimate.astype(float), "P": pp})
# The file's cloud_cover_estimate is a monthly seasonal mean plus small seeded noise; Doherty's repo also holds the real
# NOAA San Diego daily series, used here as an alternative covariate ("R").
noaa = os.path.join(DL, "san_diego_daily_cloud_cover_1949_1957.csv")
if os.path.exists(noaa):
    sd = pd.read_csv(noaa, parse_dates=["date"]).set_index("date").cloud_cover
    rc = sd.reindex(days).values.astype(float)
    cov["R"] = np.where(np.isnan(rc), np.nanmean(rc), rc)
cov = (cov - cov.mean()) / cov.std()      # precipitation is a seasonal probability (0.01-0.35), used continuously

def nbfit(y, cols, est=False):
    X = sm.add_constant(pd.concat([pd.Series(W.astype(float), name="W"), cov[cols].reset_index(drop=True)], axis=1))
    if est:
        f = sm.NegativeBinomial(y, X).fit(disp=0, maxiter=500)
        return np.exp(f.params["W"]), np.exp(f.params["W"]-1.96*f.bse["W"]), np.exp(f.params["W"]+1.96*f.bse["W"]), f.pvalues["W"], f.params["alpha"]
    f = sm.GLM(y, X, family=sm.families.NegativeBinomial(alpha=1.0)).fit()
    return np.exp(f.params["W"]), np.exp(f.params["W"]-1.96*f.bse["W"]), np.exp(f.params["W"]+1.96*f.bse["W"]), f.pvalues["W"], 1.0

# optional: sunlit-only counts (Doherty's rule: geocentric antisolar point, 8.5 deg)
sunlit = {}
posdir = os.path.join(DL, "svo_transients")
if os.path.isdir(posdir) and len(os.listdir(posdir)) >= 600:
    from astropy.time import Time
    from astropy.coordinates import get_sun
    T = pd.concat([pd.read_csv(os.path.join(posdir, f)) for f in sorted(os.listdir(posdir))])
    for lab, times in variants.items():
        tp = pd.Series(pd.to_datetime(times, format="ISO8601").values, index=P.plate.values)
        s = get_sun(Time([t.strftime("%Y-%m-%dT%H:%M:%S") for t in tp]))
        asol = pd.DataFrame({"ra": (s.ra.deg + 180) % 360, "de": -s.dec.deg}, index=tp.index)
        A = asol.loc[T.name]
        shadow = angsep(T.ra.values, T.dec.values, A.ra.values, A.de.values) < 8.5
        nsh = pd.Series(shadow, index=T.name.values).groupby(level=0).sum()
        sunlit[lab] = (P.n_transients.values - nsh.reindex(P.plate).fillna(0).values, int(shadow.sum()))
        print(f"{lab}: {int(shadow.sum())} of {len(T)} transients within 8.5 deg of the antisolar point")

nbrows = []
for lab, times in variants.items():
    for samp in ("all", "sunlit only"):
        if samp == "sunlit only" and lab not in sunlit:
            continue
        n = P.n_transients if samp == "all" else pd.Series(sunlit[lab][0], index=P.index)
        y = counts_by_date(times, n).values
        for mlab, cols, est in [("GLM NB alpha=1 (statsmodels default), window+UFOCAT+moon+cloud+precip", ["U", "M", "C", "P"], False),
                                ("NB alpha estimated, window+UFOCAT+moon+cloud+precip", ["U", "M", "C", "P"], True)]
                               + ([("GLM NB alpha=1, window+UFOCAT+moon+NOAA cloud+precip", ["U", "M", "R", "P"], False),
                                   ("NB alpha estimated, window+UFOCAT+moon+NOAA cloud+precip", ["U", "M", "R", "P"], True)] if "R" in cov else [])
                               + [("NB alpha estimated, window only", [], True),
                                  ("GLM NB alpha=1, window only", [], False)]:
            i, lo, hi, p, al = nbfit(y, cols, est)
            nbrows.append(dict(timestamps=lab, sample=samp, model=mlab, IRR=i, lo=lo, hi=hi, p=p, alpha=al,
                               n_in_shadow=sunlit[lab][1] if lab in sunlit else np.nan))
NB = pd.DataFrame(nbrows)
NB.to_csv(os.path.join(RES, "nuclear_rerun_nb.csv"), index=False)
print(NB.round(3).to_string())

def irr_a1(y, w):
    X = np.column_stack([np.ones(len(w)), w.astype(float), cov[["U", "M", "C", "P"]].values])
    return np.exp(sm.GLM(y, X, family=sm.families.NegativeBinomial(alpha=1.0)).fit().params[1])
out = []
for lab in ("published (SVO) dates", CORR):
    y = cnt[lab].values
    obs = irr_a1(y, W)
    null = np.array([irr_a1(y, np.roll(W, k)) for k in range(7, len(days) - 6, 3)])
    out.append(dict(timestamps=lab, IRR_alpha1_with_covariates=obs, p_calendar_shift=np.mean(null >= obs),
                    null_median=np.median(null), null_95th_percentile=np.quantile(null, .95)))
pd.DataFrame(out).to_csv(os.path.join(RES, "nuclear_rerun_nb_circular.csv"), index=False)
print(pd.DataFrame(out).round(3).to_string())
