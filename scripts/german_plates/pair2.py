import sys; sys.path.insert(0, sys.argv[1]); import numpy as np, pandas as pd
from load import plate; from astrometry import *
from scipy.spatial import cKDTree
A = pd.read_csv("tables/allow.csv").set_index("plate_id"); a, b = 16528, 16529; r = A.loc[a]
g = gaia(a, r); P = {}
for pid in (a, b):
    d, _, _ = plate(pid); X, G, st = refit(d, g, r); print(pid, st)
    P[pid] = (d, X)
TG = cKDTree(G); Rg = np.hypot(*G.T)/3600
for pid in (a, b):
    d, X = P[pid]; o = b if pid == a else a; R = np.hypot(*X.T)/3600
    T = cKDTree(X); base = (d.flag_clean == 1) & (d.dist_edge > 200)
    print("== plate", pid)
    for lo, hi in [(0, .5), (.5, 1), (1, 1.5), (1.5, 2.3)]:
        row = []
        for g0, g1 in [(0, 14), (14, 15), (15, 16), (16, 17), (17, 18)]:
            m = (Rg >= lo) & (Rg < hi) & (g.Gmag >= g0).values & (g.Gmag < g1).values
            row.append(round(float((T.query(G[m])[0] < 6).mean()), 2))
        sel = base.values & (R >= lo) & (R < hi) & (d.model_prediction > 0.9).values
        x = X[sel]; m6 = TG.query(x)[0] < 6
        do = P[o][0]; Xo = P[o][1][((do.flag_clean == 1)).values]; To = cKDTree(Xo); ip = To.query(x)[0] < 6; ch = To.query(x + [47, 31])[0] < 6
        print(f"r {lo}-{hi}: compl {row} | model>.9 n={sel.sum()} gaia6={m6.mean():.2f} (chance {(TG.query(x+[47,31])[0]<6).mean():.2f}) partner={ip.mean():.2f} (shift {ch.mean():.2f}) | non-Gaia on partner={ip[~m6].mean():.3f} left={int((~m6&~ip).sum())}")
