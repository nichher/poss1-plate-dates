#!/usr/bin/env python3
"""Asteroid test of two candidate dates for the plates with a wrong month or year (added in 1.0.1 after issue 1 by anthonymerx).

For each plate and each candidate date: every asteroid SkyBoT (IMCCE) predicts on the plate at mid-exposure, seen from
Palomar (observer 675), down to the same magnitude limit. At each place the POSS-I red scan and the POSS-II red scan are
measured with peak_sigma() of script 03. The two dates get the same limit, boxes and thresholds.
  rule 1: POSS-I peak >= 7 sigma within 8", and POSS-II < 5 sigma within 14"   (set before any scan was looked at)
  rule 2: the same, but POSS-II < 5 sigma within 8" (the issue's rule; added afterwards, because rule 1 throws out
          almost every place in a crowded field)
"box" means +-8" or +-14" around the place. "Testable" places are those that are empty on POSS-II.
Controls: 20 random places 1-6 arcmin from each prediction, same rules, give the false-hit rate.
Also run: XE389 and XE113, where the question is one day.

Needs: internet (SkyBoT, STScI). About 25 minutes, one request at a time. Resumable; scans are deleted after use.
Outputs: results/asteroid_date_pairs.csv (every prediction), results/asteroid_date_pairs_summary.csv
"""
import importlib.util, os, sys, time, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from common import *
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u
sp = importlib.util.spec_from_file_location("ac", os.path.join(HERE, "03_asteroid_check.py"))
ac = importlib.util.module_from_spec(sp); sp.loader.exec_module(ac)

SKYBOT = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
CASES = {  # plate: (V limit, {label: UT start})
    "XE498": (18.6, {"version 1.0.0": "1954-04-01 08:48:00", "corrected": "1954-06-01 04:48:00"}),
    "XE128": (18.6, {"version 1.0.0": "1955-02-14 09:13:48", "corrected": "1953-02-14 09:14:00"}),
    "XE603": (18.6, {"version 1.0.0": "1953-01-01 08:43:12", "corrected": "1954-01-01 08:43:00"}),
    "XE217": (20.0, {"version 1.0.0": "1952-08-22 05:31:48", "corrected": "1950-05-16 05:03:00"}),
    "XE098": (20.0, {"version 1.0.0": "1955-03-17 11:15:00", "corrected": "1955-05-17 07:15:00"}),
    "XE389": (18.6, {"table": "1951-06-28 07:00:00", "table + 1 day": "1951-06-29 07:00:00"}),
    "XE113": (18.6, {"table - 1 day": "1954-01-03 02:07:12", "table": "1954-01-04 02:07:12"}),
}
WORK = os.path.join(DL, "asteroid_pairs"); os.makedirs(WORK, exist_ok=True)
H = pd.read_csv(os.path.join(RES, "hour_angle_check.csv")).set_index("name")


def skybot(plate, label, t):
    """all objects within 4.6 deg of the plate centre; SkyBoT sometimes answers with an error or nothing, so check the flag"""
    fn = os.path.join(WORK, f"{plate}_{t[:10]}.txt")
    c = SkyCoord(H.ra_centre_hms[plate], H.dec_centre_dms[plate], unit=(u.hourangle, u.deg))
    jd = Time(t).jd + H.vi25_exposure_min[plate] / 2 / 1440
    for k in range(6):
        if os.path.exists(fn) and open(fn).read(9) == "# Flag: 1":
            return c, fn
        get(SKYBOT, params={"-ep": f"{jd:.6f}", "-ra": f"{c.ra.deg:.5f}", "-dec": f"{c.dec.deg:.5f}", "-rd": 4.6, "-mime": "text",
                            "-output": "object", "-observer": "675", "-filter": 120, "-objFilter": 100, "-from": "poss1-plate-dates"},
            out=fn, timeout=400)
        time.sleep(3 + 10 * k)
    raise RuntimeError(f"no valid SkyBoT answer for {plate} {t}")


raw = os.path.join(WORK, "measurements.csv")
done = set(pd.read_csv(raw).key) if os.path.exists(raw) else set()
npred = {}
for plate, (vlim, dates) in CASES.items():
    for label, t in dates.items():
        c, fn = skybot(plate, label, t); n = 0
        for l in open(fn):
            f = [x.strip() for x in l.split("|")]
            if l.startswith("#") or len(f) < 7 or float(f[5]) > vlim or float(f[6]) > 3:      # position error <= 3 arcsec
                continue
            s = SkyCoord(f[2], f[3], unit=(u.hourangle, u.deg)); dx, dy = c.spherical_offsets_to(s)
            if max(abs(dx.deg), abs(dy.deg)) > 3.2:
                continue
            n += 1; name = f[0] if f[0] != "-" else f[1]; key = f"{plate}|{label}|{name}"
            if key in done:
                continue
            a, b = (os.path.join(WORK, x) for x in ("p1.fits", "p2.fits"))
            im1, h1 = ac.cutout("poss1_red", s.ra.deg, s.dec.deg, a, 14); os.remove(a); time.sleep(.5)
            reg = str(h1.get("REGION")).strip(); m = []
            if reg == plate:                                      # near the edge STScI may serve the neighbouring plate
                im2, h2 = ac.cutout("poss2ukstu_red", s.ra.deg, s.dec.deg, b, 14); os.remove(b); time.sleep(.5)
                rng = np.random.default_rng(int(s.ra.deg * 1e4)); th = rng.uniform(0, 2 * np.pi, 20); r = rng.uniform(60, 360, 20) / 3600
                pts = [(s.ra.deg, s.dec.deg)] + list(zip(s.ra.deg + r * np.cos(th) / np.cos(s.dec.rad), s.dec.deg + r * np.sin(th)))
                m = [(i, ac.peak_sigma(im1, h1, *q, 8), ac.peak_sigma(im2, h2, *q, 8), ac.peak_sigma(im2, h2, *q, 14)) for i, q in enumerate(pts)]
            else:
                m = [(0, np.nan, np.nan, np.nan)]
            d = pd.DataFrame(m, columns=["i", "poss1_8", "poss2_8", "poss2_14"])
            for k, v in (("dec", s.dec.deg), ("ra", s.ra.deg), ("V", float(f[5])), ("asteroid", name), ("served_plate", reg), ("date_set", label), ("ut_start", t), ("plate", plate), ("key", key)):
                d.insert(0, k, v)
            d.to_csv(raw, mode="a", header=not os.path.exists(raw), index=False)
            print(key, f[5], reg, [round(float(x), 1) for x in m[0][1:]], flush=True)
        npred[(plate, label)] = n

D = pd.read_csv(raw, dtype={"asteroid": str}); D = D[D.served_plate == D.plate].copy()
for k, col in (("1", "poss2_14"), ("2", "poss2_8")):
    D["testable" + k] = D[col] < 5; D["hit" + k] = D["testable" + k] & (D.poss1_8 >= 7)
S = []
for plate, (vlim, dates) in CASES.items():
    for label, t in dates.items():
        g = D[(D.plate == plate) & (D.date_set == label)]; a, q = g[g.i == 0], g[g.i > 0]
        S.append(dict(plate=plate, date_set=label, ut_start=t, V_limit=vlim, predicted=npred[(plate, label)], on_this_plates_scan=len(a),
                      **{f"{w}_rule{k}": int(x[z + k].sum()) for k in "12" for w, x, z in (("testable", a, "testable"), ("hits", a, "hit"), ("control_testable", q, "testable"), ("control_hits", q, "hit"))}))
S = pd.DataFrame(S); S.to_csv(os.path.join(RES, "asteroid_date_pairs_summary.csv"), index=False); print(S.to_string(index=False))
D[D.i == 0].drop(columns=["i", "key", "served_plate"]).round({"ra": 4, "dec": 4, "poss1_8": 1, "poss2_8": 1, "poss2_14": 1}) \
    .to_csv(os.path.join(RES, "asteroid_date_pairs.csv"), index=False)
