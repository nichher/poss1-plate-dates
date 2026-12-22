"""Verdicts on the pilot from catalogue match + forced photometry (rules of plan.md)."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; import pickle
K=json.load(open('/home/claude/vasco/copies/params.json')); r0=K['r0']
F=pd.DataFrame([r for f in sorted(glob.glob(W+'forced/*.pkl')) for r in pickle.load(open(f,'rb'))])
m=pd.read_pickle(W+'pilot_marks.pkl'); m=m[m.name.isin(F.plate.unique())].copy()
# expected B aperture sum against A peak S/N, per plate, from the stars inside the cutouts
co={}
for n,g in F.groupby('plate'):
    a=np.array([t[:2] for r in g.nbs if isinstance(r,list) for t in r]); k=(a[:,1]>0)&(a[:,0]<110); x,y=np.log10(a[k,0]),np.log10(a[k,1]); 
    for _ in range(4): c=np.polyfit(x,y,2); r=y-np.polyval(c,x); s=1.4826*np.median(abs(r)); q=abs(r)<max(3*s,.1); x,y=x[q],y[q]
    co[n]=(c,s,len(x))
med=m.groupby('name').A_snr.median()
F['A_use']=F.A_snr.where(F.A_snr.notna()&(F.A_snr>0),F.plate.map(med)); F['fexp']=[10**np.polyval(co[p][0],np.log10(min(v,110))) for p,v in zip(F.plate,F.A_use)]
F['sexp']=F.fexp/F.noise; F['frac']=F.f/F.fexp; F['ok']=F.own&F.sn.notna()
F['fconf']=F.ok&(F.sn>=5)&(F.frac>=.25); F['fno']=F.ok&(F.sexp>=8)&(F.sn<3)
F.drop(columns=['nbs']).to_pickle(W+'forced_all.pkl')
if __name__=='__main__':
    print('stars per plate used for the A->B relation',{k:(v[2],round(v[1],2)) for k,v in co.items()})
    print(F.groupby('kind').agg(n=('ok','size'),ok=('ok','mean'),conf=('fconf','sum'),no=('fno','sum'),sn=('sn','median'),sexp=('sexp','median'),frac=('frac','median')).round(2))
    o=F[F.ok]; print('of usable: ',o.groupby('kind')[['fconf','fno']].mean().round(3))
    u=F[F.kind=='mark_un'].drop_duplicates('id').set_index('id'); m=m[m.inB].copy(); i=m.id
    c=(m.d<r0).values; fc=u.fconf.reindex(i).fillna(False).values.astype(bool); fn=u.fno.reindex(i).fillna(False).values.astype(bool); ok=u.ok.reindex(i).fillna(False).values.astype(bool)
    m['verdict']=np.where(c,'confirmed (catalogue)',np.where(fc,'confirmed (pixels)',np.where(fn,'not confirmed','cannot tell'))); m['why']=np.where((m.verdict=='cannot tell')&~ok,'no own-plate pixels',''); m.to_pickle(W+'pilot_verdict.pkl')
    for nm,g in (('not moved',m[~m.moved]),('moved',m[m.moved])): print(nm,len(g),g.verdict.value_counts().to_dict(),(g.verdict.value_counts(normalize=True)*100).round(1).to_dict(),'cannot tell without pixels',(g.why!='').sum())
    g=m[~m.moved]; print(pd.crosstab(g.name,g.verdict))
    x=u.join(m.set_index('id')[['verdict','A_fwhm','moved']]); x=x[~x.moved&x.ok]; print(x[['A_snr','sexp','sn','frac','dB']].describe().round(2)); print('S/N histogram of pixel measurement, catalogue-unmatched marks',np.histogram(x.sn,[-99,-3,0,1,2,3,4,5,8,20,999])[0])
