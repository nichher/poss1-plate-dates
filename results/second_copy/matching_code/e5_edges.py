"""True edges of scan B on 60 random plates (4 boxes each), then the outside unconfirmed share inside and outside the scanned area. resumable"""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; import sss,io,gzip,time; from astropy.io import fits
MP=pd.read_csv('/home/claude/vasco/plates_matched.csv',skipinitialspace=True).set_index('name').POSS; D=pd.read_pickle(W+'outside_all.pkl')
F=W+'edges.csv'; e=pd.read_csv(F).set_index('name') if os.path.exists(F) else pd.DataFrame(columns=list('EWNS')); T=np.random.default_rng(77).permutation(sorted(set(D.det_plate)))[:60]
for n in T:
    if n in e.index: continue
    o={}
    try:
        for k,(a,b) in dict(E=(3.1,0),W=(-3.1,0),N=(0,3.1),S=(0,-3.1)).items():
            r,d=untan_(a,b,P.ra0[n],P.de0[n]); _,h=sss.cat(float(r),float(d),60,P.de0[n]>2.6); t=fits.open(io.BytesIO(gzip.decompress(h)))[1].data; q=t['FIELD']==int(MP[n]); X,Y=tan(np.asarray(t['RA'][q],float),np.asarray(t['DEC'][q],float),P.ra0[n],P.de0[n]); u=dict(E=X,W=-X,N=Y,S=-Y)[k]/3600; o[k]=np.percentile(u,99.95) if len(u)>50 else np.nan; time.sleep(.5)
    except Exception as x: print(n,repr(x)[:80]); continue
    e.loc[n]=o; e.to_csv(F,index_label='name')
e=e.dropna(); g=D[D.det_plate.isin(e.index)].copy(); L=e.reindex(g.det_plate); ins=np.min([L.E.values-g.x,L.W.values+g.x,L.N.values-g.y,L.S.values+g.y],0); g['ins']=ins
print('plates',len(e),'edges median',e.median().round(3).to_dict(),'min',e.min().round(2).to_dict(),'max',e.max().round(2).to_dict()); print('rows',len(g),'unconfirmed',(~g.r1).mean().round(3))
rg=np.random.default_rng(1)
for nm,k in (('inside scan B',g.ins>0),('outside scan B',g.ins<=0),('inside by >0.05 deg',g.ins>.05)):
    q=g[k]; t=q.groupby('det_plate').r1.agg(['size','sum']).values; b=[1-(lambda z:z[:,1].sum()/z[:,0].sum())(t[rg.integers(0,len(t),len(t))]) for _ in range(1000)]; print(nm,len(q),'share of rows',round(len(q)/len(g),3),'unconfirmed',(~q.r1).mean().round(3),'(',*np.percentile(b,[2.5,97.5]).round(3),') share of all unconfirmed',round((~q.r1).sum()/(~g.r1).sum(),3))
