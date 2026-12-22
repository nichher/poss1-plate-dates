#!/usr/bin/env python3
"""Belt test, correction step b3b: remove ordinary stars that moved since the 1950s from the committed candidate table.

The original cross-match used Gaia DR3 positions at epoch 2016 and Pan-STARRS1 at ~2012, so a star with a proper motion above roughly
80 mas/yr has moved more than 5" since the plate was taken and passes as "unmatched". Here Gaia DR3 stars with proper motion > 20 mas/yr and G < 20.5 are moved
back to the plate date; the plate's median offset to them (stars within 6") is taken out; candidates within 4" of a moved-back star are removed.
Control for chance matches: the same with the proper motions reversed (star positions carried the wrong way in time).
Star lists come from the ESA Gaia archive (72 cones of 4.3 deg, about 25 minutes the first time, kept in downloads/gaia_belt/).
Usage: python -I scripts/belt/b3b_remove_moved_stars.py    -> results/belt_moved_stars_removed/candidates.csv.gz and moved_star_fractions.csv
To rerun steps 4-8 on the cleaned table: work in a copy of the repository, replace results/belt/candidates.csv.gz with the cleaned file, run b4-b8.
"""
import sys,os,io,time,requests,numpy as np,pandas as pd
from scipy.spatial import cKDTree
R=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..")); HD=R+"/downloads/gaia_belt"; O_=R+"/results/belt_moved_stars_removed"; OC,OF=O_+"/candidates.csv.gz",O_+"/moved_star_fractions.csv"
os.makedirs(HD,exist_ok=True); os.makedirs(O_,exist_ok=True)
uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
C=pd.read_csv(f"{R}/results/belt/candidates.csv.gz",dtype={'ra':str,'dec':str}); P=pd.read_csv(f"{R}/results/belt/plates.csv").set_index("xe"); LV=["loose","strict","strict_ir","vasco_like","vasco_like_noblue"]
def fetch(p):
    f=f"{HD}/{p}_hpm.tsv"
    if os.path.exists(f): return
    q=f"SELECT ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE pm>20 AND phot_g_mean_mag<20.5 AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{P.ra0[p]:.5f},{P.de0[p]:.5f},4.3))"
    r=requests.post("https://gea.esac.esa.int/tap-server/tap/async",data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",PHASE="RUN",MAXREC="3000000",QUERY=q),timeout=100); r.raise_for_status(); j=r.url; st=""
    while st not in("COMPLETED","ERROR","ABORTED"): time.sleep(4); st=requests.get(j+"/phase",timeout=60).text
    if st!="COMPLETED": raise SystemExit("Gaia query failed: "+j)
    pd.read_csv(io.BytesIO(requests.get(j+"/results/result",timeout=600).content)).to_csv(f,sep="\t",index=False,float_format="%.8f"); print(p,"stars fetched",flush=True)


def hpm(f):
    H=[]
    for l in open(f):
        try: H.append([float(v) for v in l.split("\t")])
        except ValueError: pass
    return np.array(H)
def match(H,ra,de,yr,sign):
    dt=sign*(yr-2016); d=H[:,1]+H[:,3]*dt/3.6e6; a=H[:,0]+H[:,2]*dt/3.6e6/np.cos(np.radians(H[:,1])); K=cKDTree(uv(a,d)); cd=np.cos(np.radians(de))
    return K,a,d,cd
out=[]; keep=np.ones(len(C),bool)
for p,ix in C.groupby("plate",sort=False).indices.items():
    fetch(p); ra,de=C.ra.values[ix].astype(float),C.dec.values[ix].astype(float); lev=C.level.values[ix]; t=pd.Timestamp(P.t_start_ut[p]); yr=t.year+t.dayofyear/365.25; H=hpm(f"{HD}/{p}_hpm.tsv")
    K,a,d,cd=match(H,ra,de,yr,1); s,i=K.query(uv(ra,de)); ok=(np.degrees(s)*3600<6)&(lev>=1); w=((ra-a[i]+180)%360-180)*cd; ox,oy=np.median(w[ok]),np.median((de-d[i])[ok]); U=uv(ra-ox/cd,de-oy)
    star=np.degrees(K.query(U)[0])*3600<4; Kr=match(H,ra,de,yr,-1)[0]; rev=np.degrees(Kr.query(U)[0])*3600<4; keep[ix]=~star
    r=dict(plate=p,role=P.role[p],offset_arcsec=round(float(np.hypot(ox,oy)*3600),2))
    for k,n in enumerate(LV):
        m=lev>=k; r.update({f"n_{n}":int(m.sum()),f"stars_{n}":int((m&star).sum()),f"reversed_{n}":int((m&rev).sum())})
    out.append(r)
C[keep].to_csv(OC,index=False,compression={"method":"gzip","mtime":0}); O=pd.DataFrame(out); O.to_csv(OF,index=False)
for role,g in O.groupby("role"):
    for n in LV: q=g[f"stars_{n}"]/g[f"n_{n}"]; print(role,n,int(g[f"n_{n}"].sum()),"stars %.1f%%"%(100*g[f"stars_{n}"].sum()/g[f"n_{n}"].sum()),"reversed control %.1f%%"%(100*g[f"reversed_{n}"].sum()/g[f"n_{n}"].sum()),"per plate median %.0f%% range %.0f-%.0f%%"%(100*q.median(),100*q.min(),100*q.max()))
