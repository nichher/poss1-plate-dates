#!/usr/bin/env python3
"""Rerun round 3 of the shadow work from a fresh clone with one command:

    python -I scripts/shadow_round3/run_shadow_round3.py [--skip-usnob]

It downloads any missing public inputs (scripts 01, 07 and 12 of this repository; D. Doherty's VASCO-ML files at the pinned commit), then runs the
code cells of vasco_round3.ipynb unchanged, in order, in downloads/shadow_round3_work/, and compares every table with results/shadow_round3/.
Needs the packages in requirements.txt and a C compiler (gcc). About 15 minutes for the downloads and 30 for the computation.
"""
import argparse,json,os,subprocess,sys,numpy as np,pandas as pd
HERE=os.path.dirname(os.path.abspath(__file__)); R=os.path.abspath(os.path.join(HERE,"..",".."))+"/"; W=R+"downloads/shadow_round3_work/"; sys.path.insert(0,R+"scripts")
ap=argparse.ArgumentParser(); ap.add_argument("--skip-usnob",action="store_true",help="skip the USNO-B plate-depth query (NOIRLab Data Lab)"); a=ap.parse_args()
def sh(*c): print("+"," ".join(c),flush=True); subprocess.run(c,check=True)
py=[sys.executable,"-I"]; D=R+"downloads/"
if not(os.path.exists(D+"vi25.tsv") and os.path.exists(D+"svo_plates.csv") and os.path.isdir(D+"svo_transients") and os.path.exists(D+"merged_validation_data_2.csv")): sh(*py,R+"scripts/01_download_public_data.py","--positions")
if not os.path.exists(D+"derived/plates_full.csv"): sh(*py,R+"scripts/07_fetch_dss_headers.py"); sh(*py,R+"scripts/12_plate_properties.py")
from common import DOHERTY_RAW,get
V=W+"dl/VASCO-ML/data/"; [os.makedirs(d,exist_ok=True) for d in(V,W+"scripts",W+"dl/usnob")]
for f in("merged_validation_data_2.csv","nuclear_tests_1949_1957.csv","poss_i_observing_dates_strict.csv"):
    if not os.path.exists(V+f): get(DOHERTY_RAW+f,out=V+f)
put=lambda s:s.replace("BASE_DIR/",W).replace("REPO_DIR/",R)
if not a.skip_usnob and not os.path.exists(W+"dl/usnob/usnob.txt"): open(W+"usnob.py","w").write(put(open(HERE+"/usnob.py").read())); sh(*py,W+"usnob.py")
cells=json.load(open(HERE+"/vasco_round3.ipynb"))["cells"]; bad=[]
for k,c in enumerate(cells):
    s="".join(c["source"])
    if c["cell_type"]!="code" or (a.skip_usnob and "usnob.txt" in s): continue
    f=f"{W}cell{k:02d}.py"; open(f,"w").write(put(s)); print("cell",k,flush=True)
    r=subprocess.run([*py,f],stdout=open(f+".log","w"),stderr=subprocess.STDOUT)
    if r.returncode: bad.append(k); print("  failed, see",f+".log")
print("\ncomparison with results/shadow_round3/")
for f in sorted(os.listdir(R+"results/shadow_round3")):
    if not f.endswith(".csv"): continue
    if not os.path.exists(W+f): print(f"  {f}: not produced"); continue
    x,y=pd.read_csv(R+"results/shadow_round3/"+f),pd.read_csv(W+f)
    if x.shape!=y.shape: print(f"  {f}: shape {x.shape} -> {y.shape}"); continue
    n=x.select_dtypes("number").columns; d=np.nanmax(np.abs(x[n].values-y[n].values)/np.maximum(1e-9,np.abs(x[n].values))) if len(n) else 0
    print(f"  {f}: "+("same" if d<1e-9 else f"largest relative difference {d:.2g}"))
sys.exit(1 if bad else 0)
