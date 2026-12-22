#!/usr/bin/env python3
"""Run e1_extract on every n-th plate of the queue, two at a time. Prints plate names and status only (no counts)."""
import csv, subprocess, sys, os, time
from concurrent.futures import ThreadPoolExecutor
q, k, n, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rows = list(csv.DictReader(open(q)))[k::n]; t0 = time.time(); here = os.path.dirname(os.path.abspath(__file__))
def go(r):
    if time.time() - t0 > 5.0 * 3600: print(r["plate"], "not started (time)", flush=True); return
    cmd = [sys.executable, "-I", f"{here}/e1_extract.py", r["plate"], r["ra0"], r["de0"], out]
    if r["set"] == "control": cmd = [sys.executable, "-I", f"{here}/e3_extract_control.py", r["plate"], r["ra0"], r["de0"], out, r["survey"]]
    for k in range(3):
        if subprocess.run(cmd).returncode != 1: break
with ThreadPoolExecutor(2) as ex: list(ex.map(go, rows))
