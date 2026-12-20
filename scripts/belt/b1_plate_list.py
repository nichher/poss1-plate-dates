#!/usr/bin/env python3
"""Belt test, step 1: the plate list.

Belt plates: every POSS-I red (E) plate whose J2000 centre lies between Dec -8.5 and -3.5 deg (the B1950 -6 deg row).
Seen from Palomar the geostationary belt sits at topocentric Dec -5.1 to -5.4 deg, so it crosses all of them.
Controls: 20 plates near Dec 0 deg with no belt in the field (fixed list, chosen before the test).

Start times are corrected UT, using the rule of this repository (see the README, "The rule used"): the VI/25 `Obs`
column is the local night ("night of") date, every plate was started between dusk and dawn, so
    UT start = (Obs + 1 day) at (local start time ObsE + 8 h) mod 24 h.
Plates at |b| < 10 deg are marked excluded (see README). Also records the share of the belt inside Earth's shadow
at GEO distance at mid-exposure.

Input : downloads/vi25.tsv (scripts/01_download_public_data.py)
Output: results/belt/plates.csv
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from beltlib import *

CONTROLS = ["XE615", "XE622", "XE612", "XE620", "XE586", "XE584", "XE587", "XE589", "XE591", "XE593",
            "XE595", "XE597", "XE606", "XE608", "XE610", "XE613", "XE616", "XE618", "XE621", "XE624"]

src = os.path.join(DL, "vi25.tsv")
if not os.path.exists(src):
    sys.exit("missing downloads/vi25.tsv: run scripts/01_download_public_data.py first")
v = pd.read_csv(src, sep="\t", comment="#", dtype=str).iloc[2:].reset_index(drop=True)


def sexa(s, hours):
    s = str(s).strip(); sg = -1 if s.startswith("-") else 1
    a = [abs(float(x)) for x in s.replace("+", "").replace("-", "").split()]
    return sg * (a[0] + a[1] / 60 + a[2] / 3600) * (15 if hours else 1)


v["xe"] = v.MLP.astype(int).map(lambda m: f"XE{m - 1:03d}")   # DSS REGION XE### = MLP - 1
v = v.drop_duplicates("xe").set_index("xe")
v["ra0"] = v["_RA.icrs"].map(lambda s: sexa(s, True)); v["de0"] = v["_DE.icrs"].map(lambda s: sexa(s, False))
belt = list(v.index[(v.de0 > -8.5) & (v.de0 < -3.5)])
rows = []
for xe in belt + CONTROLS:
    r = v.loc[xe]
    night = pd.Timestamp(r.Obs.strip())
    hh, mm = [int(x) for x in r.ObsE.strip().split(":")[:2]]
    t0 = night + pd.Timedelta(days=1) + pd.Timedelta(hours=(hh + 8) % 24, minutes=mm)
    exp = float(r.Eexp)
    tm = Time(t0.to_pydatetime(), scale="utc") + exp / 2 * u.min
    isbelt = xe in belt
    sh = np.nan
    if isbelt:   # share of the belt chord across the plate (+-3 deg in RA) inside the umbra at GEO distance
        ras = r.ra0 + np.linspace(-3, 3, 61) / np.cos(np.radians(r.de0))
        ha = tm.sidereal_time("apparent", longitude=pal.lon).deg - ras
        sh = shadow_dirs(uv(ras, belt_dec_topo(ha)), tm).mean()
    glat = float(r.GLAT)
    rows.append(dict(xe=xe, role="belt" if isbelt else "control", ra0=r.ra0, de0=r.de0, glat=glat, glon=float(r.GLON),
                     night_date=r.Obs.strip(), local_start_pst=r.ObsE.strip(), exp=exp,
                     t_start_ut=str(t0), belt_shadow_frac_mid=sh,
                     excluded=("|b|<10: crowded field, method cannot find candidates" if isbelt and abs(glat) < 10 else "")))
P = pd.DataFrame(rows)
P.to_csv(PLATES_CSV, index=False, float_format="%.6f")
print(f"{(P.role == 'belt').sum()} belt plates ({(P.excluded != '').sum()} excluded at |b|<10), "
      f"{(P.role == 'control').sum()} controls -> {os.path.relpath(PLATES_CSV, ROOT)}")
print(P[P.belt_shadow_frac_mid > 0][["xe", "t_start_ut", "belt_shadow_frac_mid"]].to_string(index=False))
