#!/usr/bin/env python3
"""Positive control, step 1: plate, epoch and exposure of second-epoch Schmidt plates on a 5-deg grid, |Dec|<=20 (1' cutouts, header only)."""
import io,time,numpy as np,pandas as pd,requests
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
pts=[(s,ra+.5,de+.3) for s in("poss2ukstu_red","poss2ukstu_blue") for de in range(-20,21,5) for ra in range(0,360,5)]
def one(p):
    s,r,d=p
    for k in range(3):
        try:
            q=requests.get("https://archive.stsci.edu/cgi-bin/dss_search",params=dict(v=s,r=f"{r:.4f}",d=f"{d:.4f}",e="J2000",h=1,w=1,f="fits"),timeout=60)
            if q.content[:6]!=b"SIMPLE": m="nofits"; continue
            h=fits.getheader(io.BytesIO(q.content)); g=lambda a:h.get(a,0)
            sg=-1 if str(g("PLTDECSN")).strip()=="-" else 1
            return dict(survey=s,region=g("REGION"),label=g("PLTLABEL"),date_obs=g("DATE-OBS"),exp=g("EXPOSURE"),tel=g("TELESCOP"),emul=g("EMULSION"),filt=g("FILTER"),px=g("XPIXELSZ"),ra0=15*(g("PLTRAH")+g("PLTRAM")/60+g("PLTRAS")/3600),de0=sg*(g("PLTDECD")+g("PLTDECM")/60+g("PLTDECS")/3600))
        except Exception as e: time.sleep(3)
    return None
with ThreadPoolExecutor(4) as ex: out=[x for x in ex.map(one,pts) if x]
D=pd.DataFrame(out).drop_duplicates(["survey","region"]); D.to_csv("tables/second_epoch_plates.csv",index=False); print(len(out),len(D))
