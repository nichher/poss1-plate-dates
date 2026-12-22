#!/usr/bin/env python3
"""Independent second path for the two primary tests (own reader, own regression, own shuffles; no pandas, no shadowstat). Counts come from the row file, not the plate table.
usage: second_confirmed.py --real | --shuffle SEED [shadow_deficit] [date_excess]"""
import csv,gzip,sys,math,os,numpy as np
H=os.path.dirname(os.path.abspath(__file__))+'/'; real=sys.argv[1]=='--real'; rd=lambda f:list(csv.DictReader(gzip.open(H+f,'rt') if f.endswith('gz') else open(H+f)))
n={}
for r in rd('copy2_status_v2.csv.gz'):
    if r['excluded']=='': n.setdefault(r['name'],[0,0,0])[{'counterpart':0,'no counterpart':1,'not covered':2}[r['copy2']]]+=1
geo={r['plate']:r for r in rd('umbra_fractions.csv')}; tim={r['plate']:r['corrected_time_utc'][:10] for r in rd('plate_times_corrected.csv')}; win={r['date'] for r in rd('test_windows.csv') if r['window']=='1'}
P=sorted(n); C=np.array([n[p][:2] for p in P]); f=np.array([float(geo[p]['f15000']) for p in P])
if not real:
    g=np.random.default_rng(int(sys.argv[2])); C=C[g.permutation(len(C))]; D,X=[float(v) for v in (sys.argv[3:5]+['0','0'])[:2]] if len(sys.argv)>=5 else (0,0)
    if D: C[:,0]=g.binomial(C[:,0],1-D*f)
    if X: C[:,0]+=g.poisson(C[:,0]*X*np.array([tim[p] in win for p in P]))
k=C.sum(1)>=10; y=np.array([math.log((b+.5)/(s+.5)) for b,s in C[k]]); Q=[p for p,v in zip(P,k) if v]; F=f[k]; bins=np.array([int(float(geo[p]['ra0'])//30) for p in Q]); cols=[(bins==b)*1. for b in sorted(set(bins))]+[np.array([abs(float(geo[p]['glat'])) for p in Q]),np.array([float(geo[p]['de0']) for p in Q])]
A=np.column_stack(cols+[F]); slope=np.linalg.lstsq(A,y,rcond=None)[0][-1]; N=np.column_stack(cols); ry=y-N@np.linalg.lstsq(N,y,rcond=None)[0]; rf=F-N@np.linalg.lstsq(N,F,rcond=None)[0]
g=np.random.default_rng(99); le=0; M=20000; groups=[np.flatnonzero(bins==b) for b in sorted(set(bins))]
for _ in range(M):
    z=np.empty_like(ry)
    for i in groups: z[i]=ry[g.permutation(i)]
    le+=(rf@z)/(rf@rf)<=slope
print('SHADOW plates',len(Q),'umbra',int((F>0).sum()),'ratio %.4f p %.4f'%(math.exp(slope),(le+1)/(M+1)))
E={}
for p,(b,s) in zip(P,C): v=E.setdefault(tim[p],[0,0]); v[0]+=b; v[1]+=s
T=[(d,math.log((b+.5)/(s+.5))) for d,(b,s) in sorted(E.items()) if b+s>=10]; v=np.array([q for _,q in T]); w=[d in win for d,_ in T]; m=len(T)
def diff(w): a=[q for q,z in zip(v,w) if z]; b=[q for q,z in zip(v,w) if not z]; return sum(a)/len(a)-sum(b)/len(b)
o=diff(w); hi=[diff(w[-j:]+w[:-j])>=o-1e-12 for j in range(5,m-4)]; print('DATES nights',m,'in window',sum(w),'ratio %.4f p %.4f'%(math.exp(o),(sum(hi)+1)/(len(hi)+1)))
