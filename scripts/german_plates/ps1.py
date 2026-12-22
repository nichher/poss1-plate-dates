"""Star-like single-plate leftovers against Gaia DR3 / PS1 / AllWISE (6 arcsec), one polite cone query per position; shifted
positions for every third one give the chance rate. Resumable."""
import subprocess, time, pandas as pd, os, json
L = pd.read_csv("tables/stage1_leftovers.csv"); ck = "dl/xm.json"
R = json.load(open(ck)) if os.path.exists(ck) else {}
import numpy as np
rng = np.random.default_rng(1)
S = sorted(set(np.where(L.r < .5)[0]) | set(rng.choice(np.where(L.r >= .5)[0], 100, replace=False)))
jobs = [(f"r{i}", L.ra[i], L.dec[i]) for i in S] + [(f"s{i}", L.ra[i], L.dec[i] + 60/3600) for i in S[::2]]
t0 = time.time()
for k, a, b in jobs:
    if k in R: continue
    if time.time() - t0 > 560: break
    res = {}
    res = {"rows": 0}; ok = True
    for cat in ["II/349/ps1", "I/355/gaiadr3", "II/328/allwise"]:   # stop at first match
        p = subprocess.run(["curl","-sS","-m","60","-G","https://vizier.cfa.harvard.edu/viz-bin/asu-tsv","--data-urlencode",f"-source={cat}",
            "--data-urlencode",f"-c={a:.6f} {b:+.6f}","--data-urlencode","-c.rs=6","--data-urlencode","-out.max=3","--data-urlencode","-out=_r"], capture_output=True, text=True)
        if p.returncode or "#INFO" not in p.stdout: ok = False; break
        n = sum(1 for l in p.stdout.split("\n") if l.strip().replace(".", "", 1).isdigit())
        time.sleep(0.2)
        if n: res = {"rows": n, "cat": cat}; break
    if not ok: time.sleep(5); continue
    R[k] = res; json.dump(R, open(ck, "w"))
print(len(R), "of", len(jobs))
if all(k in R for k, _, _ in jobs):
    for p_ in "rs":
        for lab, sel in [("central", L.r < .5), ("mid", L.r >= .5)]:
            v = [R[k]["rows"] > 0 for k, _, _ in jobs if k[0] == p_ and sel[int(k[1:])]]
            print("matched any of Gaia/PS1/AllWISE", p_, lab, sum(v), "of", len(v))
    u = L.iloc[[i for i in S if R[f"r{i}"]["rows"] == 0]]
    print("unmatched", len(u), "central", int((u.r < .5).sum()), "orient", round(u.orient.mean(), 3), "+-", round(u.orient.std()/len(u)**.5, 3))
