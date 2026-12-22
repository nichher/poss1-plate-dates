#!/usr/bin/env python3
"""Extra plates, step 2: Gaia DR3 stars with proper motion > 20 mas/yr within 4.3 deg of a plate centre (their 1950s positions differ from the
catalogue by more than 5 arcsec, so they pass the cross-match). Usage: e2_hpm.py PLATE RA0 DEC0 OUTDIR"""
import sys, os, requests, time
p, ra, de, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
f = f"{out}/{p}_hpm.tsv"
for k in range(4):
    try:
        r = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": "I/355/gaiadr3", "-c": f"{ra:.5f} {de:+.5f}", "-c.rd": "4.3", "PM": ">20", "Gmag": "<20.5", "-out": "RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag", "-out.max": "unlimited"}, timeout=600)
        if r.ok and "#INFO" in r.text and "****" not in r.text: open(f, "w").write(r.text); print(p, "hpm ok"); sys.exit(0)
    except requests.RequestException: pass
    time.sleep(15)
sys.exit(1)
