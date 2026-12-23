"""Day-level analysis: arXiv:2604.04950's Table 1 rebuilt, then repeated on the plate log alone.
Writes outputs/calendar_*.csv, outputs/kp8_9_days.csv, outputs/plates_not_in_list.csv and outputs/1_calendar.txt (stdout)."""
from common_geo import *

# ---- 1. how much of the survey is in the list?
key = lambda d, h: pd.Series(d).astype(str).str.strip().values + " " + pd.Series(h).astype(str).str.strip().values
nk, pk = key(NORTH.Obs, NORTH.ObsE), key(P.vi25_night_date, P.vi25_local_start_pst)
listed = np.isin(nk, pk)
assert len(set(pk)) == 635 and len(set(nk)) == 644 and listed.sum() == 635      # one to one
print(f"survey fields in the log {len(LOG)}, not wholly southern {len(NORTH)}, in the public list {listed.sum()}")
un = NORTH[~listed].copy()
e = un.ut + pd.to_timedelta(un.Eexp, unit="m")
un["Kp_max_72h"] = [KP[s - 23:s + 1].max().round(2) for s in slot(e)]
un["other_listed_plates_that_night"] = [int((NORTH.night[listed] == n).sum()) for n in un.night]
un[["POSS", "MLP", "_DEB1950", "GLAT", "night", "ObsE", "Kp_max_72h", "other_listed_plates_that_night"]].to_csv(os.path.join(OUT, "plates_not_in_list.csv"), index=False)
print(f"nights with a survey plate {NORTH.night.nunique()}, with a listed plate {NORTH.night[listed].nunique()}")
print(f"fewest list entries on any plate: {P.n_transients.min()}")

# ---- 2. trend tests
K = kpwin(0, 2); G = cls(K); SC = np.array([0, 5, 6, 7, 8.5])          # SC reproduces the published Z = -3.391
Y = {"published transient days": (TR > 0) * 1.0,
     "plate log, evening date": onday(NORTH.night),
     "transient days, corrected dates": onday(P.ut),
     "plate log, UT date": onday(NORTH.ut)}
yr = DAYS.year.values; ym = yr * 100 + DAYS.month.values
rng = np.random.default_rng(1)

def strat(y, s, k, st):                                                # trend within strata
    a = b = 0
    for u in np.unique(st[k]):
        q = k & (st == u); yy, ss = y[q], s[q]
        if yy.std() and ss.std():
            a += np.sum((ss - ss.mean()) * yy); b += np.sum((ss - ss.mean()) ** 2) * np.sum((yy - yy.mean()) ** 2) / (q.sum() - 1)
    return a / np.sqrt(b)

def month_shuffle(y, k, n=2000):                                       # whole months of Kp exchanged within each year
    s = SC[G]; z0 = trend(y[k], s[k]); hit = 0
    blocks = {u: [np.where(ym == m)[0] for m in np.unique(ym[yr == u])] for u in np.unique(yr)}
    for _ in range(n):
        t = s.copy()
        for bl in blocks.values():
            t[np.concatenate(bl)] = s[np.concatenate([bl[i] for i in rng.permutation(len(bl))])]
        hit += trend(y[k], t[k]) <= z0
    return (hit + 1) / (n + 1)

bins, tests = [], []
for name, y in Y.items():
    for cut, k in (("near-full-moon bins dropped, as published", MOON_OK), ("all 2,718 days", np.ones(ND, bool))):
        n = [int((k & (G == i)).sum()) for i in range(5)]; x = [int(y[k & (G == i)].sum()) for i in range(5)]
        for c, a, b in zip(("Kp <5", "Kp 5", "Kp 6", "Kp 7", "Kp 8-9"), n, x):
            bins.append(dict(days=cut, outcome=name, kp_class=c, n_days=a, n_positive=b, percent=round(100 * b / a, 1)))
        z = trend(y[k], SC[G][k]); z4 = trend(y[k & (G < 4)], SC[G][k & (G < 4)])
        circ = np.array([trend(y[k], np.roll(SC[G], s)[k]) for s in range(30, ND - 29)])
        loc = np.array([trend(y[k], SC[cls(kpwin(0, 2, s))][k]) for s in range(-60, 61) if abs(s) >= 10])
        t = dict(days=cut, outcome=name, z=z, p_nominal=pval(z), z_scores_0to4=trend(y[k], G[k]), z_without_kp8_9=z4, p_without_kp8_9=pval(z4),
                 z_within_year=strat(y, SC[G], k, yr), z_within_year_month=strat(y, SC[G], k, ym), sd_of_z_when_kp_is_shifted=circ.std(),
                 p_kp_shifted_two_sided=(1 + np.sum(abs(circ) >= abs(z))) / (1 + len(circ)),
                 share_of_10_60_day_shifts_as_negative=np.mean(loc <= z), p_months_shuffled_within_year_one_sided=month_shuffle(y, k))
        k4 = kpwin(0, 4) >= 5; a, b = y[k & k4], y[k & ~k4]; p0 = y[k].mean()
        t.update(rate_0to4d_after_storm=100 * a.mean(), rate_other=100 * b.mean(), z_0to4d=(a.mean() - b.mean()) / np.sqrt(p0 * (1 - p0) * (1 / len(a) + 1 / len(b))))
        tests.append(t)
B = pd.DataFrame(bins); T = pd.DataFrame(tests).round(4)
B.to_csv(os.path.join(OUT, "calendar_bins.csv"), index=False); T.to_csv(os.path.join(OUT, "calendar_tests.csv"), index=False)
print("\n", B[B.days != "all 2,718 days"].assign(v=lambda d: d.n_positive.astype(str) + "/" + d.n_days.astype(str) + " " + d.percent.astype(str) + "%").pivot(index="outcome", columns="kp_class", values="v")[["Kp <5", "Kp 5", "Kp 6", "Kp 7", "Kp 8-9"]].to_string())
for cut, t in T.groupby("days"): print(f"\n{cut}\n", t.drop(columns="days").set_index("outcome").T.to_string())

# ---- 3. other Kp windows for the day-level trend (a plate log knows nothing of transients)
rows = []
for a, b in ((0, 0), (0, 1), (0, 2), (0, 3), (0, 4), (1, 3)):
    s = SC[cls(kpwin(a, b))]
    rows.append(dict(kp_days_before=f"{a}-{b}", **{n: round(trend(y[MOON_OK], s[MOON_OK]), 2) for n, y in Y.items()}))
pd.DataFrame(rows).to_csv(os.path.join(OUT, "calendar_windows.csv"), index=False); print("\ntrend z for other Kp windows\n", pd.DataFrame(rows).to_string(index=False))

# ---- 4. does the presence of a listed plate depend on Kp once a plate was taken?
y, o = Y["transient days, corrected dates"], Y["plate log, UT date"]; k = MOON_OK & (o > 0)
z = trend(y[k], SC[G][k]); print(f"\ndays with a survey plate {k.sum()}, of these with a listed plate {int(y[k].sum())}; trend z {z:.2f}, p {pval(z):.2f}")

# ---- 5. the 41 days at Kp 8-9
q = np.where(MOON_OK & (G == 4))[0]
E = pd.DataFrame(dict(day=DAYS[q].date, kp_max_day_and_2_before=K[q].round(2), published_transients=TR[q],
                      survey_plate_evening_date=Y["plate log, evening date"][q].astype(int), survey_plate_ut_date=o[q].astype(int)))
E.to_csv(os.path.join(OUT, "kp8_9_days.csv"), index=False)
runs = 1 + int((np.diff(q) > 3).sum()); print(f"Kp 8-9: {len(q)} days in {runs} separate episodes; days with a survey plate: {E.survey_plate_evening_date.sum()} (evening date), {E.survey_plate_ut_date.sum()} (UT date)")
base = Y["plate log, evening date"][MOON_OK & (G < 4)].mean()
print(f"expected number of plate days among 41 at the rate of all other days: {41 * base:.1f} (evening date), {41 * o[MOON_OK & (G < 4)].mean():.1f} (UT date)")

# ---- 6. why the log has a trend: survey activity and storms by year
print("\nyear, % of days with highest Kp (day and 2 before) >= 5, % of days with a survey plate (UT date)")
for u in np.unique(yr):
    print(u, round(100 * (K[yr == u] >= 5).mean(), 1), round(100 * o[yr == u].mean(), 1))

# ---- 7. the same argument for the nuclear-test window of Bruehl & Villarroel (2025), all 2,718 days
print("\nnuclear window (within 1 day of a test), all days: relative risk (95% CI), chi-square p, share of calendar shifts with as high a ratio")
rows = []
for name, y in Y.items():
    w = W == 1; a, b, c, d = y[w].sum(), w.sum(), y[~w].sum(), (~w).sum(); rr = a / b / (c / d); se = np.sqrt(1 / a - 1 / b + 1 / c - 1 / d)
    p = stats.chi2_contingency([[a, b - a], [c, d - c]], correction=False)[1]
    sh = np.array([y[np.roll(w, s)].mean() / y[~np.roll(w, s)].mean() for s in range(7, ND - 6)])
    rows.append(dict(outcome=name, rr=rr, lo=rr * np.exp(-1.96 * se), hi=rr * np.exp(1.96 * se), chi2_p=p, calendar_shift_p=np.mean(sh >= rr)))
N = pd.DataFrame(rows).round(3); N.to_csv(os.path.join(OUT, "nuclear_calendar.csv"), index=False); print(N.to_string(index=False))

# ---- 8. the rise on days 25-45 after isolated storms (arXiv:2604.06234), split into plates per day and entries per plate
print(f"\nrise after {len(ISOLATED)} isolated storms: {RISE.sum()} days against {RISE_QUIET.sum()} quiet days, {(DAILY[D0:D0 + ND][RISE_QUIET] >= 5).sum()} of which have Kp >= 5")
rows = []
for dn, t in (("published", P["pub"]), ("corrected", P.ut)):
    i = dayno(t) - D0; ok = (i >= 0) & (i < ND)
    c, n = np.zeros(ND), np.zeros(ND); np.add.at(c, i[ok], P.n_transients.values[ok]); np.add.at(n, i[ok], 1)
    a, b = RISE, RISE_QUIET
    rows.append(dict(dates=dn, entries_per_day=c[a].mean(), entries_per_quiet_day=c[b].mean(), ratio=c[a].mean() / c[b].mean(),
                     p_wilcoxon=stats.mannwhitneyu(c[a], c[b], alternative="greater").pvalue, plates_per_day_ratio=n[a].mean() / n[b].mean(),
                     entries_per_plate_ratio=(c[a].sum() / n[a].sum()) / (c[b].sum() / n[b].sum())))
F = pd.DataFrame(rows).round(5); F.to_csv(os.path.join(OUT, "rise_split.csv"), index=False); print(F.round(4).to_string(index=False))
