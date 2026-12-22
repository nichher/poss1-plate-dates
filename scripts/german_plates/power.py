"""Stage 1f: geometry/metadata only for umbra plates (no sources); counts only from the 18 allowlisted plates."""
import sys; sys.path.insert(0, "scripts")
import numpy as np, pandas as pd, geom
from geom import uv
d = "/home/claude/vasco/archives/dl/applause"
e = pd.read_pickle(d+"/applause_flagged.pkl"); e = e[(e.archive_id == "103") & (e.jd < 2431456.5)].copy()
nexp = pd.read_pickle(d+"/exposure.pkl").groupby("plate_id").size()
e = e[(e.plate_id.map(nexp) == 1) & (e.numexp.fillna(1) == 1) & e.flag_time.fillna(" ").str.strip().eq("")]
s = pd.read_pickle(d+"/solution.pkl"); ns = s.groupby("plate_id").size()
for c in ["ra_icrs","dec_icrs"]: s[c] = s[c].astype(float)
sm = s.groupby("plate_id")[["ra_icrs","dec_icrs"]].first()
e = e[e.plate_id.map(ns) == 1].copy()
e["ra"], e["de"] = e.plate_id.map(sm.ra_icrs), e.plate_id.map(sm.dec_icrs)
C1, C2 = uv(e.ra_icrs.values, e.dec_icrs.values), uv(e.ra.values, e.de.values)
e = e[np.degrees(np.arccos(np.clip((C1*C2).sum(-1), -1, 1))) < 2].copy()
t = pd.read_csv("tables/time_lst_check.csv"); bad = set(t[t.lst_diff_h.abs() > 0.1].plate_id.astype(int))
n0 = len(e); e = e[~e.plate_id.astype(int).isin(bad)].copy(); print("usable", n0, "after time check", len(e))
a = np.full(len(e), np.tan(np.radians(0.886)))   # square of the same area as the r<1 deg disk
arg = [e.jd.values, e.site_latitude.values.astype(float), e.site_longitude.values.astype(float), np.full(len(e), 200.), e.ra.values, e.de.values, a, a]
e["f42"] = geom.fraction(*arg, RG=42164.0); e["f10"] = geom.fraction(*arg, RG=10000.0)
e["rabin"] = (e.ra // 30).astype(int)
rows = []
for lab, m in [("all usable", e.lim.notna() | e.lim.isna()), ("limit>16.5", e.lim.astype(float) > 16.5)]:
    q = e[m]; ctrl = q[q.f10 == 0].groupby("rabin").size()
    sh = q[(q.f42 > 0) & (q.rabin.map(ctrl).fillna(0) >= 10)]
    rows.append(dict(sample=lab, plates=len(q), shadow_any=int((q.f42 > 0).sum()), shadow_half=int((q.f42 >= .5).sum()), E_plate_equiv=round(q.f42.sum(), 1),
                     E_with_RA_matched_controls=round(sh.f42.sum(), 1), controls=int((q.f10 == 0).sum())))
E = pd.DataFrame(rows); E.to_csv("tables/power_exposure.csv", index=False); print(E.to_string(index=False))

L = pd.read_csv("tables/stage1_leftovers.csv"); plates = sorted(pd.read_csv("tables/stage1_cascade.csv").plate.unique())
B = L.groupby("plate").size().reindex(plates, fill_value=0).values.astype(float)
print("plates", len(B), "per-plate counts", sorted(B.astype(int)))
cv = lambda v: v.std(ddof=1)/v.mean()
cvs = {"observed scatter": cv(B), "worst plate dropped": cv(np.sort(B)[:-1]), "counts capped at 3x median": cv(np.minimum(B, 3*np.median(B))), "Poisson floor (ideal matching)": B.mean()**-.5}
n = E.E_with_RA_matched_controls.iloc[-1]
out = []
for k, c in cvs.items():
    se = c/np.sqrt(n)
    out.append(dict(scatter=k, CV=round(c, 2), SE_ratio=round(se, 3), **{f"phi_needed_d{int(d_*100)}": round(2.49*se/d_, 2) for d_ in (.2, .4, .6)}))
P = pd.DataFrame(out); P.to_csv("tables/power.csv", index=False); print("n_eff", n); print(P.to_string(index=False))
