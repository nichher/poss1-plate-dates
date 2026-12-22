"""Pilot marks (12 purity plates + random plates that are complete): star registration + catalogue match. Reads params.json."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; from s2_marks import fit,one,SH
import pickle
K=json.load(open('/home/claude/vasco/copies/params.json')); r0=K['r0']
regs=pickle.load(open(W+'regs_r.pkl','rb')); S=pd.read_pickle(W+'stars_r.pkl'); M=pd.read_csv(W+'marks.csv.gz')
mv=set(pd.read_csv('/home/claude/vasco/extra_plates/deliver/results/moving_stars/moved_stars.csv').id); rng=np.random.default_rng(20261222); o=[];st=[]
for n in regs:
    m=M[M.name==n].copy(); b,info=loadB(n); T=cKDTree(b[['x','y']].values)
    m2=one(n,m,'full').set_index('id')
    a,_=loadA(n); axy=a[['x','y']].values; TA=cKDTree(axy); m['x'],m['y']=tan(m.ra.values,m.dec.values,P.ra0[n],P.de0[n]); p=m[['x','y']].values
    c,A,k=fit(p,TA,axy); q=p+c+p/11700@A; d,i=TA.query(q); m['dA']=d; ok=d<2.5; pa=np.where(ok[:,None],axy[i],q)
    for col in ('snr','peak','npix','fwhm','elong','X','Y'): m['A_'+col]=np.where(ok,a[col].values[i],np.nan)
    t=pa+regs[n](pa[:,0],pa[:,1]); mo=m2.loc[m.id,['ox','oy']].values; t=np.where(ok[:,None],t,p+mo); m['tx'],m['ty']=t.T; d,j=T.query(t); m['d']=d
    for col in ('R','area','cls','n01','blend','qual'): m['b_'+col]=b[col].values[j]
    m['inB']=(t[:,0]>b.x.min()+60)&(t[:,0]<b.x.max()-60)&(t[:,1]>b.y.min()+60)&(t[:,1]<b.y.max()-60)&covered(n,*untan_(t[:,0]/3600,t[:,1]/3600,P.ra0[n],P.de0[n]))
    for s,(e,f) in enumerate(SH): m[f's{s}']=T.query(t+[e,f])[0]
    m['d_marksfit']=m2.d.reindex(m.id).values; m['nfit']=m2.nfit.reindex(m.id).values; m['Aoff']=np.hypot(*c); m['moved']=m.id.isin(mv); o.append(m)
    s=S[(S.plate==n)&S.inB].copy(); s['bin']=np.floor(np.log10(s.snr)*4); mb=np.floor(np.log10(m.A_snr)*4)
    for q_,cnt in mb.dropna().value_counts().items():
        g=s[s.bin==q_]; 
        if len(g): st.append(g.sample(int(cnt)*20,replace=True,random_state=int(rng.integers(1e9))).assign(w=1))
m=pd.concat(o); s=pd.concat(st); m.to_pickle(W+'rand_marks.pkl'); s.to_pickle(W+'rand_ctrl.pkl'); u=m[m.inB]
ch=np.mean([(u[f's{k}']<r0).mean() for k in range(8)]); print('marks',len(m),'inB',len(u),'A match',(u.dA<2.5).mean().round(3),'chance',ch.round(4))
def L(x): return f"n={len(x)} match r0 {(x.d<r0).mean():.3f} 5arcsec {(x.d<5).mean():.3f}"
print('ALL',L(u));print('not moved',L(u[~u.moved]));print('moved',L(u[u.moved]));print('stars matched in brightness',L(s))
print('marks-fit registration vs star registration: r0 rate',(u.d_marksfit<r0).mean().round(3),'agree',((u.d_marksfit<r0)==(u.d<r0)).mean().round(4))
u=u.assign(bin=np.floor(np.log10(u.A_snr)*4)/4,rad=np.hypot(u.x,u.y)/3600)
print(u[~u.moved].groupby('bin').agg(n=('d','size'),f=('d',lambda v:(v<r0).mean())).round(3)); print(u[~u.moved].groupby('name').agg(n=('d','size'),f=('d',lambda v:(v<r0).mean()),f5=('d',lambda v:(v<5).mean()),dA=('dA','median'),nA=('dA',lambda v:(v<2.5).mean()),off=('Aoff','first')).round(3))
