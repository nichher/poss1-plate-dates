"""Stars only: registration, match radius, completeness against A brightness. No marks are read here."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *
import pickle
out=[];regs={}
for n in RAND:
    if not (os.path.exists(f'{W}Bfull/{n}.npz') and os.path.exists(f'{W}gaia/{n}.npz')): continue
    a,nt=loadA(n)
    if a is None or nt<25: continue
    b,_=loadB(n); g=gaia(n); TB=cKDTree(b[['x','y']].values)
    ga=cKDTree(g[['x','y']].values); 
    # A -> Gaia offset (tie), then star flag
    d,i=ga.query(a[['x','y']].values); k=(d<4)&(g.G.values[i]<18.5)&g.iso.values[i]; q=g[['x','y']].values[i]-a[['x','y']].values
    RG=Reg(a.x.values[k],a.y.values[k],*q[k].T); o=RG(a.x.values,a.y.values); d,i=ga.query(a[['x','y']].values+o); star=(d<1.5)&g.iso.values[i]; a['G']=np.where(star,g.G.values[i],np.nan)
    s=a[star]; d,j=TB.query(s[['x','y']].values); k=(d<5); q=b[['x','y']].values[j]-s[['x','y']].values
    RB=Reg(s.x.values[k],s.y.values[k],*q[k].T); regs[n]=RB; p=s[['x','y']].values+RB(s.x.values,s.y.values); d,j=TB.query(p)
    r=s[['x','y','snr','peak','npix','fwhm','elong','G']].copy(); r['plate']=n; r['d']=d
    for c in ('R','area','cls','n01','blend','qual'): r[c]=b[c].values[j]
    inb=(p[:,0]>b.x.min()+60)&(p[:,0]<b.x.max()-60)&(p[:,1]>b.y.min()+60)&(p[:,1]<b.y.max()-60); rr,dd=untan_(p[:,0]/3600,p[:,1]/3600,P.ra0[n],P.de0[n]); r['inB']=inb&covered(n,rr,dd)
    for m,(sx,sy) in enumerate([(45,0),(-45,0),(0,45),(0,-45)]): r[f'c{m}']=TB.query(p+[sx,sy])[0]
    out.append(r); print(n,'A',len(a),'stars',len(s),'reg resid med',round(RB.rms,2),'offset amp',np.round(np.median(RB(s.x.values,s.y.values),0),2),flush=True)
r=pd.concat(out); r.to_pickle(W+'stars_r.pkl'); pickle.dump(regs,open(W+'regs_r.pkl','wb')); r=r[r.inB]
m5=(r.d<5).sum(); print('stars',len(r),'within5',m5/len(r)); 
for q in (1,1.5,2,2.5,3,4,5): print(q,'frac of <5 matches',round((r.d<q).sum()/m5,4),'all',round((r.d<q).mean(),4),'chance',round(np.mean([(r[f"c{m}"]<q).mean() for m in range(4)]),4))
r['bin']=np.floor(np.log10(r.snr)*4)/4; print(r.groupby('bin').agg(n=('d','size'),c15=('d',lambda v:(v<1.5).mean()),c25=('d',lambda v:(v<2.5).mean()),c5=('d',lambda v:(v<5).mean()),R=('R','median'),G=('G','median')).round(3))
print(r.groupby('plate').agg(n=('d','size'),c25=('d',lambda v:(v<2.5).mean()),med=('d','median')).round(3))
