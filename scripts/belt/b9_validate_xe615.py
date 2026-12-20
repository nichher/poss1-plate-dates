#!/usr/bin/env python3
"""Belt test, check: how many published VASCO/SVO transients on control plate XE615 our candidate lists recover.

Uses the SVO per-plate transient positions downloaded by `scripts/01_download_public_data.py --positions` and the
committed candidate table. Counts SVO transients inside the analysis disc that have one of our candidates within 3",
at each candidate level.
Output: results/belt/validation_xe615.csv
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from beltlib import *

src = os.path.join(DL, "svo_transients", "XE615.csv")
if not os.path.exists(src):
    sys.exit("missing downloads/svo_transients/XE615.csv: run scripts/01_download_public_data.py --positions")
T = pd.read_csv(src)
PL = plates(); ra0, de0 = PL.loc["XE615", "ra0"], PL.loc["XE615", "de0"]
xi, eta = tanp(T.ra.values, T.dec.values, ra0, de0); T = T[np.hypot(xi, eta) < RDISC]
C = candidates("XE615")
d, i = cKDTree(uv(C.ra.values, C.dec.values)).query(uv(T.ra.values, T.dec.values)); d = np.degrees(d) * 3600
rows = [dict(level=lev, svo_transients_in_disc=len(T), recovered_within_3arcsec=int(((d < 3) & (C.level.values[i] >= code)).sum()),
             our_candidates_in_disc=int((C.level.values >= code).sum())) for lev, code in LEVEL_CODE.items()]
R = pd.DataFrame(rows); R["recovered_frac"] = (R.recovered_within_3arcsec / R.svo_transients_in_disc).round(3)
R.to_csv(f"{BRES}/validation_xe615.csv", index=False); print(R.to_string(index=False))
