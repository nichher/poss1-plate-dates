"""Plate-level analysis: do plates taken in or after storms show fewer entries? Every variant tried is written out.
Writes outputs/per_plate_variants.csv, outputs/per_plate_contrasts.csv, outputs/detectable_drop.csv, outputs/nuclear_per_plate.csv."""
import warnings
import statsmodels.api as sm
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body
from astropy.time import Time
from astropy.utils import iers
import astropy.units as u
from common_geo import *
iers.conf.auto_download = False; iers.conf.iers_degraded_accuracy = "ignore"
warnings.filterwarnings("ignore")

# ---- plate properties from the log and the sky
key = lambda d, h: d.astype(str).str.strip() + " " + h.astype(str).str.strip()
L = NORTH.assign(k=key(NORTH.Obs, NORTH.ObsE)).set_index("k").loc[key(P.vi25_night_date, P.vi25_local_start_pst)]
P["glat"], P["dec"], P["ra"], P["seeing"], P["expo"] = [L[c].values for c in ("GLAT", "_DEB1950", "_RAB1950", "seeing", "Eexp")]
P["night"] = L.night.dt.strftime("%Y-%m-%d").values; P["yr"] = P.ut.dt.year
P["end"] = P.ut + pd.to_timedelta(P.expo, unit="m")
loc = EarthLocation(lat=33.3563 * u.deg, lon=-116.8650 * u.deg, height=1706 * u.m)
t = Time((P.ut + (P.end - P.ut) / 2).dt.to_pydatetime())
fr = AltAz(obstime=t, location=loc); moon, sun = get_body("moon", t, loc), get_body("sun", t, loc)
P["moon_alt"] = moon.transform_to(fr).alt.deg; P["moon_ill"] = (1 - np.cos(moon.separation(sun).rad)) / 2
P["alt"] = SkyCoord(P.ra.values * u.deg, P["dec"].values * u.deg, frame="fk4").transform_to(fr).alt.deg
f = os.path.join(OUT, "plate_area.csv"); P["area"] = pd.read_csv(f).set_index("plate").hull_area_deg2.reindex(P.plate).values

def controls(d):
    ph = 2 * np.pi * d.ut.dt.dayofyear.values / 365.25; b = np.abs(d.glat.values) / 30
    X = [np.cos(ph), np.sin(ph), np.cos(2 * ph), np.sin(2 * ph), b, b * b, d.seeing.fillna(d.seeing.median()).values, d.expo.values / 50,
         d["dec"].values / 30, d.moon_ill.values, d.moon_alt.values / 30, d["alt"].values / 30]
    yy = d.yr.values; n = {a: np.sum(yy == a) for a in np.unique(yy)}   # years with under 5 plates share a level with the neighbour
    yy = np.array([a if n[a] >= 5 else (1956 if a >= 1956 else 1950) for a in yy])
    return np.column_stack(X + [(yy == a) * 1.0 for a in np.unique(yy)[1:]])

# ---- Kp measures: highest 3-hourly Kp in the h hours to the end of the exposure; and during the exposure
def kmax(d, h, start="ut"):
    s0 = slot(d[start]); s1 = slot(d[start] + pd.to_timedelta(d.expo, unit="m"))
    if h == 0:
        return np.maximum(KP[s0], KP[s1])
    return np.max([KP[s1 - j] for j in range(h // 3)], 0)

def fit(d, x, model, y):
    """Effect of x on the count y of each plate. Returns ratio per unit of x, 95% interval, p. Errors clustered by night."""
    g = pd.factorize(d.night)[0]; ck = dict(cov_type="cluster", cov_kwds=dict(groups=g))
    if model == "log count, no controls":
        m = sm.OLS(np.log(y), sm.add_constant(x)).fit(**ck)
    elif model == "log count, controls":
        m = sm.OLS(np.log(y), sm.add_constant(np.c_[x, controls(d)])).fit(**ck)
    elif model.startswith("negative binomial"):
        X = sm.add_constant(np.c_[x, controls(d)] if "no controls" not in model else np.c_[x])
        s = sm.GLM(y, X, family=sm.families.NegativeBinomial(alpha=0.8)).fit()
        m = sm.NegativeBinomial(y, X).fit(start_params=np.r_[s.params, 0.8], method="bfgs", maxiter=2000, gtol=1e-4, disp=0, **ck)
        assert np.isfinite(m.bse[1])
    elif model == "ranks, controls":                                # change in rank (as a share of all plates); not a count ratio
        m = sm.OLS(stats.rankdata(y) / len(y), sm.add_constant(np.c_[stats.rankdata(x) / len(x), controls(d)])).fit(**ck)
        ci = np.asarray(m.conf_int())[1]; return m.params[1], ci[0], ci[1], m.pvalues[1]
    p = np.asarray(m.params); ci = np.asarray(m.conf_int())[1]
    return np.exp(p[1]), np.exp(ci[0]), np.exp(ci[1]), np.asarray(m.pvalues)[1]

MODELS = ["log count, no controls", "log count, controls", "negative binomial, no controls", "negative binomial, controls", "ranks, controls"]
WINDOWS = (0, 24, 48, 72, 120)
samples = {"all plates": (P, "ut"), "|b| > 30": (P[P.glat.abs() > 30], "ut"), "|b| > 50": (P[P.glat.abs() > 50], "ut"),
           "published dates": (P, "pub")}
k72 = kmax(P, 72); samples["without Kp 8-9"] = (P[k72 < 8], "ut"); samples["without the 5 largest and 5 smallest"] = (P[P.n_transients.rank(method="first").between(6, 630)], "ut")
rows = []
for sn, (d, start) in samples.items():
    for cn in ("as listed", "without ordinary stars", "per square degree"):
        for h in WINDOWS:
            for mo in MODELS:
                q = d; y = d.n_transients.values.astype(float)
                if cn == "without ordinary stars": y = d.n_clean.values.astype(float)
                if cn == "per square degree":
                    if mo.startswith("neg"): continue               # an area-corrected count is not an integer
                    q = d[d.area.notna()]; y = q.n_transients.values / q.area.values
                r, lo, hi, p = fit(q, kmax(q, h, start), mo, y)
                rows.append(dict(sample=sn, count=cn, kp_window_h=h, model=mo, plates=len(q), nights=q.night.nunique(), effect_per_kp_unit=r, lo95=lo, hi95=hi, p=p))
R = pd.DataFrame(rows).round(4); R.to_csv(os.path.join(OUT, "per_plate_variants.csv"), index=False)
main = R[(R["sample"] == "all plates") & (R["count"] == "as listed") & (R.kp_window_h == 72)]; print("main variant and other models, 72 h\n", main.to_string(index=False))
c = R[~R.model.str.startswith("ranks")]; s = R[R.p < 0.05]
print(f"\nvariants: {len(R)} (they overlap heavily and are not independent). Ratio per Kp unit (without rank models) {c.effect_per_kp_unit.min():.3f} to {c.effect_per_kp_unit.max():.3f}; p < 0.05 in {len(s)} (smallest {R.p.min():.4f})")
print("by window: smallest p, range of ratio\n", c.groupby("kp_window_h").agg(p=("p", "min"), lo=("effect_per_kp_unit", "min"), hi=("effect_per_kp_unit", "max")).to_string())
if len(s): print(s.to_string(index=False))
print("median ratio per Kp unit over the count models:", round(c.effect_per_kp_unit.median(), 3), " share below 1:", round((c.effect_per_kp_unit < 1).mean(), 2))
# main variant again with the Kp record moved along the calendar by 30 days or more (wrapping at the ends)
A = np.c_[np.ones(len(P)), controls(P)]; Q = np.linalg.qr(A)[0]; res = lambda v: v - Q @ (Q.T @ v)
yr_ = res(np.log(P.n_transients.values.astype(float))); r72 = pd.Series(KP).rolling(24, min_periods=1).max().values
span = len(KP) - 8 * D0                                               # 19 Nov 1949 to 31 Dec 1957, holds every plate
e0 = slot(P.end) - 8 * D0; sl = lambda s: (lambda r: r @ yr_ / (r @ r))(res(r72[8 * D0 + (e0 - 8 * s) % span]))
b0 = sl(0); null = np.array([sl(s) for s in range(30, span // 8 - 29)]); print(f"main variant: ratio {np.exp(b0):.4f}, share of shifted Kp records with an effect as large: {(1 + np.sum(abs(null) >= abs(b0))) / (1 + len(null)):.2f}")
sp = [stats.spearmanr(k72, P.n_transients), stats.spearmanr(P.assign(k=k72).groupby("night").k.median(), P.assign(l=np.log(P.n_transients)).groupby("night").l.mean())]
print("Spearman, plates:", [round(float(x), 3) for x in sp[0]], " nights:", [round(float(x), 3) for x in sp[1]])

# ---- storm plates against quiet plates
rows = []
for cn, col in (("as listed", "n_transients"), ("without ordinary stars", "n_clean")):
    for h in WINDOWS:
        for th in (5, 6, 7):
            k = kmax(P, h); q = P[(k >= th) | (k < 5)]; x = (kmax(q, h) >= th) * 1.0
            if q.night[x > 0].nunique() < 10: continue              # too few storm nights for an error estimate
            for mo in MODELS[:4]:
                r, lo, hi, p = fit(q, x, mo, q[col].values.astype(float))
                rows.append(dict(count=cn, kp_window_h=h, storm=f"Kp >= {th}", model=mo, storm_plates=int(x.sum()), storm_nights=q.night[x > 0].nunique(), quiet_plates=int((x == 0).sum()), ratio=r, lo95=lo, hi95=hi, p=p))
C = pd.DataFrame(rows).round(4); C.to_csv(os.path.join(OUT, "per_plate_contrasts.csv"), index=False)
print("\nstorm against quiet plates, 72 h, as listed\n", C[(C.kp_window_h == 72) & (C["count"] == "as listed")].to_string(index=False)); print(f"variants {len(C)}, p < 0.05 in {(C.p < 0.05).sum()}, smallest {C.p.min()}"); print(C[C.p < 0.05].to_string(index=False))
i = cls(k72); print("\nclass, plates, nights, median count:", [(n, int((i == j).sum()), P.night[i == j].nunique(), float(P.n_transients[i == j].median())) for j, n in enumerate(("<5", "5", "6", "7", "8-9"))])
print(P[i == 4][["plate", "corrected_time_utc", "n_transients"]].to_string(index=False))

# ---- what drop could have been seen? Inject one into the storm plates and redraw whole nights with replacement
rng = np.random.default_rng(3); X = controls(P); ly = np.log(P.n_transients.values.astype(float)); st = (k72 >= 5) * 1.0
nn = pd.factorize(P.night)[0]; members = [np.where(nn == j)[0] for j in range(nn.max() + 1)]
base = sm.OLS(ly, sm.add_constant(np.c_[st, X])).fit(); ly0 = ly - base.params[1] * st           # real scatter, no storm difference
patt = np.log(np.array([1, 11.6, 14.7, 11.5, 2.4]) / np.array([1, 17.4, 17.4, 17.4, 17.4]))[i]   # Table 1 rates put into the counts
def power(add, x, y0, n=600):
    hit = 0
    for _ in range(n):
        pick = [members[j] for j in rng.integers(0, len(members), len(members))]; ix = np.concatenate(pick); g = np.repeat(np.arange(len(pick)), [len(a) for a in pick])
        m = sm.OLS((y0 + add)[ix], sm.add_constant(np.c_[x, X][ix], has_constant="add")).fit(cov_type="cluster", cov_kwds=dict(groups=g)); hit += (m.pvalues[1] < 0.05) and (m.params[1] < 0)
    return hit / n
rows = [dict(injected=f"{d}% fewer entries on plates after Kp >= 5", chance_of_p_below_0_05=power(np.log(1 - d / 100) * st, st, ly0)) for d in (0, 10, 15, 20, 25, 30, 35, 40, 50)]
b2 = sm.OLS(ly, sm.add_constant(np.c_[k72, X])).fit(); rows.append(dict(injected="Table 1 pattern of arXiv:2604.04950, slope on Kp", chance_of_p_below_0_05=power(patt, k72, ly - b2.params[1] * k72)))
D = pd.DataFrame(rows).round(3); D.to_csv(os.path.join(OUT, "detectable_drop.csv"), index=False); print("\n", D.to_string(index=False))
m = sm.OLS(ly + patt, sm.add_constant(np.c_[k72, X])).fit(cov_type="cluster", cov_kwds=dict(groups=nn)); print(f"Table 1 pattern put into the real counts: ratio per Kp unit {np.exp(m.params[1]):.3f}, p {m.pvalues[1]:.1e}")
m = sm.OLS(ly, sm.add_constant(np.c_[st, X])).fit(cov_type="cluster", cov_kwds=dict(groups=nn)); print(f"drop detectable with 80% power from the standard error: {100 * (1 - np.exp(-2.80 * m.bse[1])):.0f}%")

# ---- the same per plate for the nuclear-test window
wd = {a: b for a, b in zip(DAYS.normalize(), W)}; rows = []
for dn, col in (("corrected dates", "ut"), ("published dates", "pub")):
    d = P.assign(yr=P[col].dt.year, w=[wd.get(a, np.nan) for a in P[col].dt.normalize()]).dropna(subset=["w"])   # plates after the daily file ends are left out
    x = d.w.values
    for cn, cc in (("as listed", "n_transients"), ("without ordinary stars", "n_clean")):
        for mo in MODELS[:4]:
            r, lo, hi, p = fit(d, x, mo, d[cc].values.astype(float)); rows.append(dict(dates=dn, count=cn, model=mo, plates=len(d), window_plates=int(x.sum()), ratio=r, lo95=lo, hi95=hi, p=p))
N = pd.DataFrame(rows).round(3); N.to_csv(os.path.join(OUT, "nuclear_per_plate.csv"), index=False); print("\nnuclear window, entries per plate inside / outside\n", N.to_string(index=False))

# ---- days 25-45 after isolated storms (arXiv:2604.06234): entries per plate against its quiet days, corrected dates
i = dayno(P.ut) - D0; ok = (i >= 0) & (i < ND); d = P[ok]; a, b = RISE[i[ok]], RISE_QUIET[i[ok]]; q = d[a | b]; x = a[a | b] * 1.0
rows = [dict(model=mo, rise_plates=int(x.sum()), rise_nights=q.night[x > 0].nunique(), quiet_plates=int((x == 0).sum()), **dict(zip(("ratio", "lo95", "hi95", "p"), fit(q, x, mo, q.n_transients.values.astype(float))))) for mo in MODELS[:4]]
F = pd.DataFrame(rows).round(3); F.to_csv(os.path.join(OUT, "rise_per_plate.csv"), index=False); print("\ndays 25-45 after isolated storms, entries per plate\n", F.to_string(index=False))
