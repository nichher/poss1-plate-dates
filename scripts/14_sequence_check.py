#!/usr/bin/env python3
"""Do the plate dates keep the plate-number sequence of the Palomar log? (added in 1.0.1 after issue 1 by anthonymerx)

POSS-I plates were numbered in the order they were taken (VI/25 column POSS, for example E1079). Each plate's UT start is
compared with the log times of its neighbours: it must not be earlier than the median of the four plates before it, or
later than the median of the four plates after it (0.02 day allowed). The plate itself is left out, so a misprint in its
own log row does not hide it. Three sets of dates are tested for the 635 plates of the list: this repository, Doherty's
v2.0.0 NEW_UT (if downloaded) and VI/25 as printed. VI/25 as printed is also tested for every plate in VI/25.
Power: the same test is repeated with every (v2.0.0) date moved by 1, 30 and 365 days.

Limit: it finds a wrong month or year. It misses most one-day errors, because the survey often skipped nights.
Inputs : downloads/vi25.tsv, data/plate_times_corrected.csv
Output : results/sequence_check.csv (plates outside their neighbours, per date set), results/sequence_check_power.csv
"""
import io, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from common import *

L = [l for l in open(os.path.join(DL, "vi25.tsv")) if not l.startswith("#") and l.strip()]
V = pd.read_csv(io.StringIO("".join([L[0]] + L[3:])), sep="\t", dtype=str)
V.columns = [c.strip() for c in V.columns]
V = V.apply(lambda s: s.str.strip())
V = V[V.POSS.str.fullmatch(r"\d+") & V.ObsE.str.contains(":", na=False)].copy()     # survey plates with a red start time
V["no"] = V.POSS.astype(int)
V["plate"] = (V.MLP.astype(int) - 1).map("XE{:03d}".format)
h = V.ObsE.map(hm_to_hours)
V["log_ut"] = pd.to_datetime(V.Obs) + pd.to_timedelta(h + PST_OFFSET_H + np.where(h < 12, 24, 0), unit="h")
V = V.sort_values(["no", "log_ut"]).reset_index(drop=True)
P = pd.read_csv(os.path.join(DATA, "plate_times_corrected.csv"))
T0 = pd.Timestamp("1949-01-01")
day = lambda t: (pd.to_datetime(t, format="ISO8601") - T0) / pd.Timedelta(days=1)
no, log = V.no.values, day(V.log_ut).values
lo = np.array([np.median(log[no < k][-4:]) if (no < k).any() else -np.inf for k in no])
hi = np.array([np.median(log[no > k][:4]) if (no > k).any() else np.inf for k in no])


def outside(x):
    """days outside the neighbours' range; 0 = in sequence, NaN = no date"""
    return np.where(np.isnan(x), np.nan, np.where(x < lo - .02, x - lo, np.where(x > hi + .02, x - hi, 0.)))


listed = V.plate.isin(P.plate).values
assert listed.sum() == len(P) == 635
sets = {"this repository": day(V.plate.map(P.set_index("plate").corrected_time_utc)).values}
if "doherty_v2_new_ut" in P:
    sets["Doherty v2.0.0 NEW_UT"] = day(V.plate.map(P.set_index("plate").doherty_v2_new_ut)).values
sets["VI/25 as printed, listed plates"] = np.where(listed, log, np.nan)
sets["VI/25 as printed, all plates"] = log
rows = []
for name, x in sets.items():
    o = outside(x); bad = np.flatnonzero(np.nan_to_num(o) != 0)
    print(f"{name}: {len(bad)} of {np.isfinite(x).sum()} plates out of sequence", ", ".join(V.plate[bad]))
    rows += [dict(dates=name, plate=V.plate[i], poss_number=f"E{no[i]}", vi25_night=V.Obs[i], vi25_start_pst=V.ObsE[i],
                  date_tested=str((T0 + pd.Timedelta(days=x[i])).round("min")), days_outside=round(o[i], 1)) for i in bad]
pd.DataFrame(rows, columns=["dates", "plate", "poss_number", "vi25_night", "vi25_start_pst", "date_tested", "days_outside"]) \
    .to_csv(os.path.join(RES, "sequence_check.csv"), index=False)
x = sets["this repository"]
W = pd.DataFrame([dict(dates_moved_by_days=s, plates_flagged=int((np.nan_to_num(outside(x + s)) != 0).sum()), plates=635)
                  for s in (-365, -30, -1, 1, 30, 365)])
W.to_csv(os.path.join(RES, "sequence_check_power.csv"), index=False); print(W.to_string(index=False))
