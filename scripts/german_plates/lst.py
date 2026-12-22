"""Independent time check (metadata only): recompute UT from the logbook's local sidereal time and evening date."""
import sys, warnings; warnings.filterwarnings("ignore"); import numpy as np, pandas as pd
from astropy.utils import iers; iers.conf.auto_download = False; iers.conf.auto_max_age = None
from astropy.time import Time
e = pd.read_pickle("../archives/dl/applause/applause_flagged.pkl"); e = e[(e.archive_id == "103") & (e.jd < 2431456.5)].drop_duplicates("plate_id").copy()
t = e.time_orig_start.fillna("")
print("plates", len(e), "time_orig patterns", t.str.replace(r"\d", "9", regex=True).value_counts().head(5).to_dict())
m = t.str.match(r"^\d\d:\d\d:\d\d$") & e.date_orig_start.notna(); e = e[m].copy()
lst = e.time_orig_start.str.split(":").map(lambda x: int(x[0]) + int(x[1])/60 + int(x[2])/3600).values
lon = e.site_longitude.values.astype(float)
noon = Time(list(e.date_orig_start.astype(str) + "T12:00:00"), scale="ut1").jd
g0 = Time(noon, format="jd", scale="ut1").sidereal_time("mean", "greenwich", model="IAU1982").hour if False else (18.697374558 + 24.06570982441908*(noon - 2451545.0)) % 24
dh = ((lst - lon/15 - g0) % 24) / 1.00273790935    # hours after local noon UT 12h
ut = noon + dh/24
ut_db = (pd.to_datetime(e.ut_start) - pd.Timestamp("2000-01-01T12:00")).dt.total_seconds().values/86400 + 2451545.0
diff = (ut_db - ut)*24
print("checked", len(e), "median diff h", round(float(np.median(diff)), 4))
for th in (0.02, 0.1, 0.5, 2, 12): print(f"|diff|>{th} h:", int((np.abs(diff) > th).sum()))
e["lst_diff_h"] = diff
e[["plate_id","ut_start","time_orig_start","date_orig_start","lst_diff_h"]].to_csv("tables/time_lst_check.csv", index=False)
a = pd.read_csv("tables/allow.csv")
print("allowed plates failing 0.1 h:", int(e[e.plate_id.isin(a.plate_id)].lst_diff_h.abs().gt(0.1).sum()), "of", int(e.plate_id.isin(a.plate_id).sum()))
