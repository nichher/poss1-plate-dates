#!/usr/bin/env python3
"""Ordinary stars that moved since the 1950s in the public transient list (SVO vanish-bruehl26). One command, about 15 minutes, mostly downloads:

    python -I scripts/moving_stars/run_moving_stars.py [--out DIR]

1. Downloads (once) the SVO list and Gaia DR3 stars with proper motion > 45 mas/yr, G < 20.5, Dec > -4 (~2 million rows, ESA archive).
2. Moves the stars back to each plate's date and matches them to the list (2-5 arcsec). Controls: proper motions reversed; list positions shifted by 40 arcsec.
3. Splits the matches by declination and by ML probability.
4. Asks which stars survive in the list, against the error that a proper-motion correction without the cos(Dec) factor in RA would leave, and tests other explanations.
Outputs go to results/moving_stars/. Needs numpy, pandas, scipy, requests.
"""
import argparse,glob,hashlib,os,time,numpy as np,pandas as pd,requests
from scipy.spatial import cKDTree
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..")); ap=argparse.ArgumentParser(); ap.add_argument("--out",default=os.path.join(ROOT,"results","moving_stars")); OUT=ap.parse_args().out
DL=os.path.join(ROOT,"downloads","gaia_pm45"); SV=os.path.join(ROOT,"downloads","svo_full","vanish-bruehl26.csv"); [os.makedirs(d,exist_ok=True) for d in(OUT,DL,os.path.dirname(SV))]
SHA="e7d62441aeeb5e5df9bbf54e176649252faa08345cfc1bbc05475481e337e7af"; TAP="https://gea.esac.esa.int/tap-server/tap/async"
if not os.path.exists(SV):
    r=requests.get("https://svocats.cab.inta-csic.es/vanish-bruehl26/cs.php?RA=180.000000&DEC=0.000000&SR=180.000000&VERB=2&format=ascii",timeout=600); r.raise_for_status(); open(SV,"wb").write(r.content)
if hashlib.sha256(open(SV,"rb").read()).hexdigest()!=SHA: print("warning: the SVO list differs from the copy used for the published numbers")
B=[-4,2,8,14,20,26,32,38,44,50,58,66,76,90.01]
for a,b in zip(B[:-1],B[1:]):
    f=f"{DL}/g_{a}_{b}.csv"
    if os.path.exists(f): continue
    print("Gaia DR3, Dec",a,"to",b,flush=True)
    q=f"SELECT ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE pm>45 AND phot_g_mean_mag<20.5 AND dec>={a} AND dec<{b}"
    r=requests.post(TAP,data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",PHASE="RUN",MAXREC="3000000",QUERY=q),timeout=100); r.raise_for_status(); j=r.url; s=""
    while s not in("COMPLETED","ERROR","ABORTED"): time.sleep(10); s=requests.get(j+"/phase",timeout=60).text
    if s!="COMPLETED": raise SystemExit("Gaia query failed: "+j)
    open(f+".part","wb").write(requests.get(j+"/results/result",timeout=900).content); os.replace(f+".part",f)
uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
arc=lambda x:np.degrees(x)*3600
T=pd.read_csv(SV); T.columns=[c.lstrip("#") for c in T.columns]; G=np.vstack([np.loadtxt(f"{DL}/g_{a}_{b}.csv",delimiter=",",skiprows=1) for a,b in zip(B[:-1],B[1:])]); KG=cKDTree(uv(G[:,0],G[:,1]))
T["sep"]=np.nan; per=[]; A=[]
for p,X in T.groupby("name"):
    t=pd.Timestamp(X.ut_observation.iloc[0]); dt=t.year+t.dayofyear/365.25-2016; ra,de=X.RA.values,X.DEC.values; cd=np.cos(np.radians(de)); m=uv(ra,de).mean(0); m/=np.linalg.norm(m); rad=np.degrees(np.arccos(np.clip(uv(ra,de)@m,-1,1))).max()+.2
    g=G[KG.query_ball_point(m,2*np.sin(np.radians(rad)/2))]; c=np.cos(np.radians(g[:,1]))
    sky=lambda s:uv(g[:,0]+s*g[:,2]*dt/3.6e6/c,g[:,1]+s*g[:,3]*dt/3.6e6); K,Kr=cKDTree(sky(1)),cKDTree(sky(-1)); s=arc(K.query(uv(ra,de))[0]); rv=arc(Kr.query(uv(ra,de))[0]); T.loc[X.index,"sep"]=s
    sh=[arc(K.query(uv(ra+x/3600/cd,de+y/3600))[0]) for x,y in((40,0),(-40,0),(0,40),(0,-40))]; r=dict(plate=p,n=len(X))
    for x in(2,3,4,5): r.update({f"moved{x}":int((s<x).sum()),f"reversed{x}":int((rv<x).sum()),f"shifted{x}":np.mean([(z<x).sum() for z in sh])})
    per.append(r)
    if np.degrees(np.arcsin(m[2]))>=30:
        mv=np.hypot(g[:,2],g[:,3])*abs(dt)/1000; k=(g[:,4]>13.5)&(g[:,4]<17.5)&(mv>6)&(uv(g[:,0],g[:,1])@m>np.cos(np.radians(2.8))); inl=arc(cKDTree(uv(ra,de)).query(sky(1)[k])[0])<3; e=np.abs(g[k,2]*dt/1000)
        A.append(pd.DataFrame(dict(resid=e*(1-c[k]),resid2=e*(1-c[k]**2),moved=mv[k],in_dec=np.abs(g[k,3]*dt/1000),ep=np.hypot(g[k,2],g[k,3])*.016,inl=inl)))
O=pd.DataFrame(per); O.to_csv(f"{OUT}/per_plate.csv",index=False); N=len(T); rng=np.random.default_rng(1); S=[]
for x in(2,3,4,5):
    f=lambda D:100*(D[f"moved{x}"].sum()-D[f"reversed{x}"].sum())/D.n.sum(); b=[f(O.iloc[rng.integers(0,len(O),len(O))]) for _ in range(1000)]
    S.append(dict(radius_arcsec=x,entries=N,moved=O[f"moved{x}"].sum(),reversed=O[f"reversed{x}"].sum(),shifted_mean=round(O[f"shifted{x}"].sum(),1),net_pct=round(f(O),2),lo95=round(np.percentile(b,2.5),2),hi95=round(np.percentile(b,97.5),2)))
S=pd.DataFrame(S); S.to_csv(f"{OUT}/summary.csv",index=False); print(S.to_string())
T["moved"]=T.sep<3; T[T.moved][["id","name","RA","DEC","ut_observation","prob","sep"]].to_csv(f"{OUT}/moved_stars.csv",index=False,float_format="%.6f")
D=T.groupby(pd.cut(T.DEC,[-4,15,30,45,55,65,75,91]),observed=True).moved.agg(["size","sum","mean"]).reset_index(); D.to_csv(f"{OUT}/by_declination.csv",index=False); print(D.to_string())
Q=pd.DataFrame([dict(prob_above=x,entries=int(k.sum()),moved=int((k&T.moved).sum()),share_pct=round(100*T.moved[k].mean(),2),moved_kept_pct=round(100*(k&T.moved).sum()/T.moved.sum(),1),others_kept_pct=round(100*(k&~T.moved).sum()/(~T.moved).sum(),1)) for x in(0,.1,.2,.3,.4,.5,.6,.7,.8,.9) for k in[(T.prob>x) if x else T.prob.notna()]]); Q.to_csv(f"{OUT}/by_ml_probability.csv",index=False); print(Q.to_string())
A=pd.concat(A); C=A.groupby(pd.cut(A.resid,[-1,2,4,4.5,5,5.5,6,8,12,1e4]),observed=True).inl.agg(["size","sum","mean"]).reset_index(); C.columns=["residual_arcsec","stars","in_list","share"]; C.to_csv(f"{OUT}/cosdec_residual.csv",index=False); print(C.to_string()); lo=A.resid<4
R=pd.DataFrame([dict(explanation=n,stars=int(k.sum()),in_list=int(A.inl[k].sum())) for n,k in(("no correction at all (every star here should survive)",lo),("radius too small (long movers, any direction)",lo&(A.moved>20)),("wrong Gaia epoch, 2000 for 2016",lo&(A.ep>6)),("cos(Dec) applied twice",lo&(A.resid2>6)),("missing cos(Dec) in RA",A.resid>6))]); R.to_csv(f"{OUT}/explanations.csv",index=False); print(R.to_string())
