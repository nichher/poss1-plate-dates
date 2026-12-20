#!/usr/bin/env python3
"""Download the public inputs into ./downloads (git-ignored; third-party data are not redistributed here).

  * VizieR VI/25 (Palomar POSS-I plate log: night, local start time, start hour angle, exposure, plate centre)
  * SVO 'vanish-bruehl26' list: per-plate UT start time (as published) and number of transients
        (optionally with --positions: every transient position, needed only for 06_shadow_test.py)
  * Doherty's public repo VASCO-ML (pinned commit): merged_validation_data_2.csv (Bruehl & Villarroel's daily file)
        and vasco_catalog_v2.0.0.csv (his corrected NEW_UT times), plus san_diego_daily_cloud_cover_1949_1957.csv
        (the NOAA San Diego cloud series, used as an alternative covariate in 05)

Usage:  python scripts/01_download_public_data.py [--positions] [--skip-doherty]
Takes a few minutes (635 small queries to SVO).
"""
import argparse, os, re, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from common import *

ap = argparse.ArgumentParser()
ap.add_argument("--positions", action="store_true", help="also download every transient position (about 108k rows)")
ap.add_argument("--skip-doherty", action="store_true")
args = ap.parse_args()

# 1. VI/25
out = os.path.join(DL, "vi25.tsv")
if not os.path.exists(out):
    print("VizieR VI/25 ...")
    get(VIZIER_VI25, out=out)

# 2. SVO plate list: the search form lists every plate name
form = get(SVO_URL, params={"action": "search"}).decode("utf-8", "ignore")
names = sorted(set(re.findall(r'<option value="(XE\d+)"', form)))
print(len(names), "plates in the SVO list")
posdir = os.path.join(DL, "svo_transients")
os.makedirs(posdir, exist_ok=True)
rows = []
for i, n in enumerate(names):
    want_all = args.positions
    fn = os.path.join(posdir, f"{n}.csv")
    if want_all and os.path.exists(fn):
        df = pd.read_csv(fn)
        rows.append((n, df.time.iloc[0], len(df)))
        continue
    html = get(SVO_URL, data=dict(action="search", boton="Search", nres="all" if want_all else "10", VERB="2",
                                  name=n, nocoor="1")).decode("utf-8", "ignore")
    nfound = int(re.search(r"\((\d+) found\)|(\d+) found", html).group(0).strip("() found")) if re.search(r"(\d+) found", html) else None
    # table rows: RA(deg) DEC(deg) RA(hms) DEC(dms) Name Time Prob ID
    recs = re.findall(r"<TR><TD[^>]*>([\d.]+)</TD><TD[^>]*>(-?[\d.]+)</TD><TD[^>]*>[^<]*</TD><TD[^>]*>[^<]*</TD>"
                      r"<TD[^>]*>(XE\d+)</TD><TD[^>]*>([\d-]+ [\d:]+)</TD><TD[^>]*>([\d.eE-]+)</TD><TD[^>]*>(\d+)</TD>", html)
    if not recs:
        raise RuntimeError(f"could not parse SVO page for {n}")
    df = pd.DataFrame(recs, columns=["ra", "dec", "name", "time", "prob", "id"]).astype({"ra": float, "dec": float, "prob": float, "id": int})
    assert (df.name == n).all()
    if want_all:
        assert nfound is None or len(df) == nfound, (n, len(df), nfound)
        df.to_csv(fn, index=False)
    rows.append((n, df.time.iloc[0], nfound if nfound is not None else len(df)))
    if i % 50 == 0:
        print(f"  {i}/{len(names)} {n} {df.time.iloc[0]}", flush=True)
pl = pd.DataFrame(rows, columns=["name", "svo_time_utc", "n_transients"])
pl.to_csv(os.path.join(DL, "svo_plates.csv"), index=False)
print("SVO plates:", len(pl), "transients:", pl.n_transients.sum())

# 3. Doherty's public files (pinned commit)
if not args.skip_doherty:
    for f in ("merged_validation_data_2.csv", "vasco_catalog_v2.0.0.csv", "san_diego_daily_cloud_cover_1949_1957.csv"):
        out = os.path.join(DL, f)
        if not os.path.exists(out):
            print("downloading", f)
            get(DOHERTY_RAW + f, out=out)
print("done")
