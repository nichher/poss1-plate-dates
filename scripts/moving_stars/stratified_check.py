#!/usr/bin/env python3
"""Moved stars: is the 5-arcsec step still there when the total motion is held fixed? Independent code (true sky separations, not the (1-cos Dec) formula).
Controls: 'sham' puts the factor on the Dec motion instead; 'shuf' shuffles the RA motions between stars. Run after run_moving_stars.py.
Usage: python -I scripts/moving_stars/stratified_check.py   -> results/moving_stars/stratified_*.csv"""
import os
import glob,numpy as np,pandas as pd
from scipy.spatial import cKDTree
B=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'))+'/'; OUT=B+'results/moving_stars/'
uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
T=pd.read_csv(B+'downloads/svo_full/vanish-bruehl26.csv');T.columns=[c.lstrip('#') for c in T.columns]
G=np.vstack([np.loadtxt(f,delimiter=',',skiprows=1) for f in sorted(glob.glob(B+'downloads/gaia_pm45/g_*.csv'))]);G=G[(G[:,4]>13.5)&(G[:,4]<17.5)]
K=cKDTree(uv(G[:,0],G[:,1]));L=pd.read_csv(B+'prereg/extra_plates/prereg/plate_list.csv').set_index('plate');rng=np.random.default_rng(3);A=[]
def sep(r1,d1,r2,d2): return np.degrees(2*np.arcsin(np.clip(np.linalg.norm(uv(r1,d1)-uv(r2,d2),axis=1)/2,0,1)))*3600
for p,X in T.groupby('name'):
    if L.de0[p]<30: continue
    t=pd.Timestamp(X.ut_observation.iloc[0]);dt=t.year+(t.dayofyear-1)/365.25-2016
    q=G[K.query_ball_point(uv([L.ra0[p]],[L.de0[p]])[0],2*np.sin(np.radians(2.8)/2))];c=np.cos(np.radians(q[:,1]))
    if not len(q): continue
    tr=(q[:,0]+q[:,2]*dt/3.6e6/c,q[:,1]+q[:,3]*dt/3.6e6); no=(q[:,0]+q[:,2]*dt/3.6e6,tr[1])
    inl=np.degrees(cKDTree(uv(X.RA.values,X.DEC.values)).query(uv(*tr))[0])*3600<3
    A.append(pd.DataFrame(dict(dec=q[:,1],mv=np.hypot(q[:,2],q[:,3])*abs(dt)/1000,res=sep(*tr,*no),sham=abs(q[:,3]*dt/1000)*(1-c),shuf=abs(rng.permutation(q[:,2])*dt/1000)*(1-c),half=np.hypot(q[:,2],q[:,3])*abs(dt)/2000,raonly=abs(q[:,2]*dt/1000),inl=inl)))
A=pd.concat(A);b=[-1,2,4,4.5,5,5.5,6,8,12,1e4]
M=A[A.mv.between(12,20)].copy();print('moved 12-20 arcsec: n',len(M))
M['db']=pd.cut(M.dec,[27,45,60,75,91]);M['rb']=pd.cut(M.res,b)
S=M.groupby(['db','rb'],observed=True).inl.agg(['size','sum','mean']).round(3); S.to_csv(OUT+'stratified_by_dec.csv'); print(S.to_string())
F=A[A.mv>6]
C=pd.concat([F.groupby(pd.cut(F[k],b),observed=True).inl.agg(['size','sum','mean']).round(3).rename_axis('arcsec').reset_index().assign(variable=k) for k in('res','sham','shuf')]); C.to_csv(OUT+'stratified_controls.csv',index=False); print(C.to_string())
D=F[(F.res<3)]; print('RA residual <3", and the same factor on the Dec motion instead would exceed 5":',D[D.sham>5].inl.agg(['size','sum']).tolist()); print('high dec>65 and res<3:',D[D.dec>65].inl.agg(['size','sum']).tolist())
