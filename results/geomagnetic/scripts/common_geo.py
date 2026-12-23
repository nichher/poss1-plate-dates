"""Shared loading code for results/geomagnetic. Run 0_fetch.py first."""
import os
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
DL = os.path.join(REPO, "downloads")
os.makedirs(OUT, exist_ok=True)

# ---------- Kp (GFZ Potsdam, CC BY 4.0, Matzka et al. 2021): 3-hourly, 1949-1957 ----------
_k = [l.split() for l in open(os.path.join(DL, "Kp_ap_since_1932.txt")) if l[0] != "#" and "1949" <= l[:4] <= "1957"]
T0 = pd.Timestamp("1949-01-01")
KP = np.array([float(r[7]) for r in _k])
assert len(KP) == 8 * (pd.Timestamp("1958-01-01") - T0).days and KP.min() >= 0
DAILY = KP.reshape(-1, 8).max(1)                                    # highest Kp of each UT day

def slot(t):                                                        # index of the 3-hour slot holding time t
    return ((pd.DatetimeIndex(t) - T0).total_seconds().values // 10800).astype(int)

def dayno(t):
    return (pd.DatetimeIndex(t).normalize() - T0).days.values

# ---------- Bruehl & Villarroel's daily file: 2,718 days ----------
M = pd.read_csv(os.path.join(DL, "merged_validation_data_2.csv"), low_memory=False)
DAYS = pd.DatetimeIndex(pd.to_datetime(M.Date)); D0 = dayno(DAYS[:1])[0]; ND = len(DAYS)
assert (np.diff(dayno(DAYS)) == 1).all()
W = M.Nuclear_Testing_YN_Window_Plus_Minus_1_Day.astype(int).values # their window: within 1 day of a test
TR = M.Total_Transients.values

def kpwin(a, b, shift=0):                                           # highest daily Kp over days d-b..d-a
    ix = D0 + np.arange(ND) - shift
    return np.max([DAILY[ix - j] for j in range(a, b + 1)], 0)

def cls(k):                                                         # classes: <5, 5, 6, 7, 8-9
    return np.digitize(k, [5, 6, 7, 8])

# Two of eight lunar-phase bins (near full Moon) are dropped in arXiv:2604.04950. This phase zero gives his day counts.
_jd = (DAYS - pd.Timestamp(2000, 1, 1)).days.values + 2451544.5
MOON_OK = ~np.isin((((_jd - 2451550.26 - 16.65) % 29.53059) / 29.53059 * 8).astype(int) % 8, [6, 7])

def onday(t):                                                       # 1 for each of the 2,718 days that has an entry in t
    i = dayno(t) - D0; i = i[(i >= 0) & (i < ND)]
    y = np.zeros(ND); y[i] = 1
    return y

def trend(y, s):                                                    # Cochran-Armitage z
    s = np.asarray(s, float); p = y.mean()
    return np.sum(s * (y - p)) / np.sqrt(p * (1 - p) * (np.sum(s * s) - s.sum() ** 2 / len(y)))

def pval(z):
    return 2 * stats.norm.sf(abs(z))

# ---------- Palomar plate log, VizieR VI/25 ----------
_l = [l.rstrip("\n").split("\t") for l in open(os.path.join(DL, "vi25.tsv")) if l.strip() and l[0] != "#"]
LOG = pd.DataFrame(_l[3:], columns=_l[0])
for c in ("MLP", "_RAB1950", "_DEB1950", "GLAT", "Eexp"):
    LOG[c] = pd.to_numeric(LOG[c], errors="coerce")
LOG["POSS"] = LOG.POSS.str.strip()
LOG = LOG[LOG.MLP <= 937].copy()                                    # the 937 fields of the survey proper
LOG["night"] = pd.to_datetime(LOG.Obs.str.strip(), errors="coerce")
for mlp, right in ((129, "1953-02-13"), (99, "1955-05-16")):        # two misprinted nights, see main README, "Corrections"
    LOG.loc[LOG.MLP == mlp, "night"] = pd.Timestamp(right)
_h = LOG.ObsE.str.strip().str.extract(r"(\d+):(\d+)").astype(float)
_h = _h[0] + _h[1] / 60
LOG["ut"] = LOG.night + pd.to_timedelta(_h + 8 + np.where(_h < 12, 24, 0), unit="h")
LOG["seeing"] = LOG.Erate.str.strip().apply(lambda s: np.mean([float(x) for x in s.split("-")]) if s else np.nan)
NORTH = LOG[~(LOG["_DEB1950"] + 3.3 < 0)].copy()                    # fields not wholly south of the equator

# ---------- the 635 plates of the public list, corrected UT start times ----------
P = pd.read_csv(os.path.join(REPO, "data", "plate_times_corrected.csv"))
P["ut"] = pd.to_datetime(P.corrected_time_utc); P["pub"] = pd.to_datetime(P.svo_published_time_utc)
c = pd.read_csv(os.path.join(REPO, "results", "misplaced_stars", "per_plate.csv")).set_index("plate")
P["n_clean"] = c.rows_left.reindex(P.plate).values                  # without misplaced and moved ordinary stars
assert (c.rows.reindex(P.plate).values == P.n_transients.values).all()

# ---------- arXiv:2604.06234: days 25-45 after isolated storms, and its quiet days ----------
_s = np.where(DAILY >= 5)[0]
ISOLATED = np.array([d for i, d in enumerate(_s) if i and d - _s[i - 1] > 25 and D0 <= d < D0 + ND])   # no storm day in the 25 days before
_o = D0 + np.arange(ND)
RISE = np.zeros(ND, bool)
for d in ISOLATED: RISE |= (_o >= d + 25) & (_o <= d + 45)
RISE_QUIET = np.abs(_o[:, None] - ISOLATED[None]).min(1) > 50
