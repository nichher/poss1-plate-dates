"""Allowlist: Hamburg 1 m (archive 103) pre-1945, single-exposure plates that stay outside the 10,000 km umbra even with
the field enlarged 1.3x and the time shifted by up to +-2 h. Everything else (any doubt) is excluded and never queried."""
import sys; sys.path.insert(0, sys.argv[1]); import numpy as np, pandas as pd
import geom; from geom import *
d, out = sys.argv[2], sys.argv[3]
e = pd.read_pickle(d+"/applause_flagged.pkl")
e = e[(e.archive_id == "103") & (e.jd < 2431456.5)].copy()
all_e = pd.read_pickle(d+"/exposure.pkl"); nexp = all_e.groupby("plate_id").size()
e = e[(e.plate_id.map(nexp) == 1) & (e.numexp.fillna(1) == 1) & e.flag_time.fillna(" ").str.strip().eq("")]
s = pd.read_pickle(d+"/solution.pkl"); ns = s.groupby("plate_id").size()
for c in ["ra_icrs","dec_icrs","fov1","fov2"]: s[c] = s[c].astype(float)
sm = s.groupby("plate_id")[["ra_icrs","dec_icrs","fov1","fov2"]].first()
e = e[e.plate_id.map(ns) == 1].copy()
for c, src in [("ra","ra_icrs"),("de","dec_icrs"),("f1","fov1"),("f2","fov2")]: e[c] = e.plate_id.map(sm[src])
# logbook pointing and solved centre must agree, else the plate identity or time is doubtful
C1, C2 = uv(e.ra_icrs.values, e.dec_icrs.values), uv(e.ra.values, e.de.values)
e["coord_diff"] = np.degrees(np.arccos(np.clip((C1*C2).sum(-1), -1, 1))); e = e[e.coord_diff < 2].copy()
geom.RADII.clear(); geom.RADII.update({"10000": 10000.0}); geom.PRE.clear(); geom.PRE.update({"10000": 110.0})
h = np.full(len(e), 200.0); r = np.radians
diag = np.hypot(e.f1, e.f2).values/2
a = np.tan(r(diag*1.3)); b = a    # square of half-side = 1.3 x half-diagonal
touch = np.zeros(len(e), bool)
for dt in np.arange(-2, 2.01, 0.5):
    touch |= flags(e.jd.values + dt/24, e.site_latitude.values.astype(float), e.site_longitude.values.astype(float), h, e.ra.values, e.de.values, a, b)["10000"]
e["outside"] = ~touch
ok = e[e.outside].copy()
ok["night"] = np.floor(ok.jd + ok.site_longitude.astype(float)/360).astype(int)
# same-night same-field partners inside the allowlist
ok["partner"] = ""
for _, g in ok.groupby("night"):
    U = uv(g.ra.values, g.de.values)
    for i, (idx, row) in enumerate(g.iterrows()):
        sep = np.degrees(np.arccos(np.clip(U @ U[i], -1, 1)))
        m = (sep < 0.25*min(row.f1, row.f2)) & (g.plate_id != row.plate_id) & (np.abs(g.jd - row.jd)*1440 >= 0.8*(g.exp_min + row.exp_min)/2)
        if m.any():
            c = g[m]; ok.loc[idx, "partner"] = c.plate_id.iloc[np.argmin(np.abs(c.jd.values - row.jd))]
cols = ["plate_id","jd","exp_min","ra","de","f1","f2","lim","night","partner","time_orig_start","ut_start","date_orig_start","site_latitude","site_longitude"]
ok[cols].to_csv(out+"/allow.csv", index=False)
print("1m pre-1945 usable single-exposure:", len(e), "touching 10,000 km (never queried):", int(touch.sum()), "allowed:", len(ok), "with allowed partner:", int((ok.partner != "").sum()))
q = ok[ok.partner != ""]
print(q[["exp_min","lim","f1","f2"]].describe().round(2).to_string())
print(np.floor((q.jd-2415020.5)/365.25+1900).value_counts().sort_index().to_dict())
