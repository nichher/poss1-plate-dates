import pandas as pd, numpy as np
c = pd.read_csv("tables/stage1_cascade.csv"); print("plates", c.plate.nunique(), "rms median", round(c.rms.median(),1))
g = c.groupby("zone")[["true","non_gaia","non_ast","non_var","non_partner","stars","stars_on_partner","chance_partner","chance_gaia"]].sum(); print(g.T.to_string())
m = c.groupby(["plate","zone"]).non_partner.sum().unstack(); print(m.describe().round(0).to_string())
k = pd.read_csv("tables/stage1_completeness.csv").groupby(["r","g0"])[["ngaia","nfound"]].sum(); print((k.nfound/k.ngaia).unstack().round(2).to_string())
a = pd.read_csv("tables/stage1_asteroids.csv"); a = a[~a.on_star]; a["vb"] = pd.cut(a.V, [0,14,15,16,17,19]); a["rz"] = pd.cut(a.r, [0,.5,1,3])
print("asteroids predicted on imaged area", len(a)); print(a.groupby(["rz","vb"], observed=True)[["found","chance"]].agg(["size","sum"]).iloc[:, [0,1,3]].to_string())
t = pd.read_csv("tables/stage1_dt.csv"); h = np.histogram(t.dt_h, bins=np.arange(-3, 3.01, .25))[0]; print("dt hist -3..3 h step .25", h.tolist())
x = t[t.dt_h.abs() < .5].dt_h; bg = (t.dt_h.abs() > 1).sum()/4.0; print("n |dt|<0.5", len(x), "expected background", round(bg, 1), "median", round(x.median(), 3), "robust se", round(1.48*(x - x.median()).abs().median()*1.25/np.sqrt(len(x)), 3))
for lo in (0, 1):
    y = t[(t.r < [1, .5][lo]) & (t.V < [17, 16][lo]) & (t.dt_h.abs() < .5)]; print(" bright subset", lo, len(y), round(y.dt_h.median(), 3), [round(v,2) for v in y.dt_h])
v = pd.read_csv("tables/stage1_variables.csv"); v["vb"] = pd.cut(v.vmax, [0,14,15,16,17]); v["rz"] = pd.cut(v.r, [0,.5,1]); print("variables"); print(v.groupby(["rz","vb"], observed=True)[["found","chance"]].mean().round(2).join(v.groupby(["rz","vb"], observed=True).size().rename("n")).to_string())
s = pd.read_csv("tables/stage1_shape.csv"); w = s.groupby("r")[["nstar","left","left_starlike50","left_starlike80"]].sum(); w["frac50"] = w.left_starlike50/w.left; w["frac80"] = w.left_starlike80/w.left; print(w.round(3).to_string())
for c_ in ["align_star","align_left","align_left_starlike"]: print(c_, s.groupby("r")[c_].mean().round(3).to_dict())
