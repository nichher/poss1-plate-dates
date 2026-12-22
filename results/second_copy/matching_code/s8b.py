"""pixel sample on the full list -> verdict fractions. Expected B aperture sum from the matched sample as a function of red_aperture_flux and red_fits_snr (published A features)."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; import pickle
r=pd.DataFrame([e for f in ([W+f'fsample/{sys.argv[1]}.pkl'] if len(sys.argv)>1 else glob.glob(W+'fsample/*.pkl')) for e in pickle.load(open(f,'rb'))]).drop_duplicates('id'); L=pd.read_pickle(W+'local.pkl').set_index('id'); M=pd.read_pickle(W+'marks_feat.pkl').set_index('id')
r['dl']=L.dl.reindex(r.id).values; r['votes']=L.votes.reindex(r.id).values
for c in ('red_fits_snr','red_aperture_flux','red_fits_fwhm'): r[c]=M[c].reindex(r.id).values
r['shift']=np.hypot(L.lx.reindex(r.id).values,L.ly.reindex(r.id).values)
ok=r.own&r.sn.notna(); print('sampled',len(r),'own-plate pixels',ok.mean().round(3)); q=r[ok].copy()
fit=q[(q.dl<1.5)&(q.f>0)&(q.red_aperture_flux>0)]; X=lambda d:np.c_[np.ones(len(d)),np.log10(d.red_aperture_flux.clip(2e3)),np.log10(d.red_fits_snr.clip(2))]; k=np.ones(len(fit),bool); y=np.log10(fit.f.values)
for _ in range(4): c=np.linalg.lstsq(X(fit)[k],y[k],rcond=None)[0]; e=y-X(fit)@c; k=abs(e)<3*1.48*np.median(abs(e))
print('A->B relation scatter dex',(1.48*np.median(abs(e))).round(2)); q['sexp']=10**(X(q)@c)/q.noise; q['frac']=q.f/10**(X(q)@c)
q['cat']=q.dl<1.5; q['v']=np.where(q.cat,'confirmed',np.where((q.sn>=5)&(q.frac>=.25),'confirmed pixels',np.where((q.sexp>=8)&(q.sn<3),'not confirmed','cannot tell')))
print(pd.crosstab([q.kind,q.cat],q.v)); u=q[~q.cat]; print(u[['sn','sexp','frac']].describe().round(2)); print('hist sn',np.histogram(u.sn,[-99,0,1,2,3,4,5,8,20,999])[0]); g=q[q.cat]; print('matched: pixel S/N>=5',(g.sn>=5).mean().round(3),'median',g.sn.median().round(1)); q.drop(columns=['st']).to_pickle(W+'fsample_v.pkl')
