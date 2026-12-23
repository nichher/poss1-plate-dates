#!/usr/bin/env python3
"""Figure for version 1.0.1: one asteroid per plate at the corrected date and one at the other candidate date, POSS-I and POSS-II.

Positions at start, middle and end of the exposure come from JPL Horizons (Palomar, site 675). Two parallel lines, 8" either
side of the predicted track, show where the trail must be and how long it must be. Output: results/asteroid_date_pairs.png
"""
import importlib.util, os, sys, warnings
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from common import *
from astropy.wcs import WCS
sp = importlib.util.spec_from_file_location("ac", os.path.join(HERE, "03_asteroid_check.py"))
ac = importlib.util.module_from_spec(sp); sp.loader.exec_module(ac)
W = os.path.join(DL, "asteroid_pairs"); os.makedirs(W, exist_ok=True)
ROWS = [("XE498", 45, ("4436", "1954-06-01 04:48", "corrected date"), ("6915", "1954-04-01 08:48", "version 1.0.0 date")),
        ("XE128", 40, ("53431", "1953-02-14 09:14", "corrected date"), ("51541", "1955-02-14 09:14", "version 1.0.0 date")),
        ("XE603", 45, ("27822", "1954-01-01 08:43", "corrected date"), ("28753", "1953-01-01 08:43", "version 1.0.0 date")),
        ("XE389", 50, ("40431", "1951-06-28 06:36", "table date"), ("40431", "1951-06-29 06:36", "one day later"))]
fig, ax = plt.subplots(4, 4, figsize=(11, 11.6))
for i, (plate, exp, *two) in enumerate(ROWS):
    for j, (ast, t, lab) in enumerate(two):
        t0 = pd.Timestamp(t); _, e = ac.horizons(ast, [t0 + pd.Timedelta(minutes=exp * k / 2) for k in range(3)])
        for k, (sv, nm, px) in enumerate((("poss1_red", "POSS-I", 1.7), ("poss2ukstu_red", "POSS-II", 1.0))):
            im, h = ac.cutout(sv, e[1][0], e[1][1], os.path.join(W, f"fig_{plate}_{ast}_{t[:10]}_{k}.fits"), 4)
            if k == 0:
                assert str(h["REGION"]).strip() == plate, "STScI served another plate"
            q = WCS(h).all_world2pix([[x[0], x[1]] for x in e], 0); d = q[2] - q[0]; o = np.array([-d[1], d[0]]) / np.hypot(*d) * 8 / px
            m = np.median(im); s = 1.4826 * np.median(np.abs(im - m)); a = ax[i, 2 * j + k]
            a.imshow(im, origin="lower", cmap="gray_r", vmin=m - 3 * s, vmax=m + 15 * s)
            for z in (o, -o):
                a.plot(q[[0, 2], 0] + z[0], q[[0, 2], 1] + z[1], "-", color="#d62728", lw=1.2)
            a.set_xlim(q[1, 0] - 55 / px, q[1, 0] + 55 / px); a.set_ylim(q[1, 1] - 55 / px, q[1, 1] + 55 / px); a.set_xticks([]); a.set_yticks([])
            a.set_title(f"{plate}, {lab}\n({ast}) V {e[1][2]:.1f}, {t[:10]}, {nm}", fontsize=8.5)
plt.tight_layout(); plt.savefig(os.path.join(RES, "asteroid_date_pairs.png"), dpi=75)
