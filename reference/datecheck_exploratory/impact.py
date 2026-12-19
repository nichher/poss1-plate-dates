import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0,'../pilot1_orbital_signatures')
import geom
from geom import *
from astropy.time import Time
import astropy.units as u
H=pd.read_csv('hacheck_all2.csv').set_index('name')
M=pd.read_csv('./work/plates_matched.csv').set_index('name')
hr=H.ObsE.str.split(':').str[0].astype(int)
truth=pd.to_datetime(H.Obs+' '+H.ObsE)+pd.to_timedelta((hr<12).astype(int),unit='D')+pd.Timedelta(hours=8)
H['t_corr_ha']=truth
H['svo_ts']=pd.to_datetime(H.svo)
ok=H['err_night-start-convention'].abs()<0.5*0.98565
# corrected time: HA-consistent night-start time where HA confirms it; otherwise leave SVO
H['t_fix']=np.where(ok,H.t_corr_ha,H.svo_ts); H['t_fix']=pd.to_datetime(H.t_fix)
bad=((H.t_fix-H.svo_ts).abs()>pd.Timedelta(days=1.5)); H.loc[bad,'t_fix']=H.loc[bad,'svo_ts']; print('VI/25 date typos left unchanged:',list(H.index[bad]))
H['shift_days']=((H.t_fix-H.svo_ts).dt.total_seconds()/86400).round(2)
print('plates:',len(H),' HA-confirmed:',ok.sum()); print(H.shift_days.value_counts().head(8))
T=pd.read_csv('./work/data/transients.txt').rename(columns={'#RA':'ra'}); C=pd.read_csv('./work/data/control.txt').rename(columns={'#RA':'ra'})
nuc=pd.read_csv('./work/nuclear_test_dates.csv',parse_dates=['date'])
nd=set(nuc.date.dt.normalize())
def inwin(d,w=1):
    d=pd.Timestamp(d).normalize(); return any((d+pd.Timedelta(days=k)) in nd for k in range(-w,w+1))
rows=[]
for n,h in H.iterrows():
    exp=M.loc[n,'Eexp']; 
    tt=T[T.name==n]; cc=C[C.name==n]
    r=dict(name=n,n_T=len(tt),n_C=len(cc),svo=h.svo_ts,fix=h.t_fix,shift=h.shift_days,exp=exp)
    for lab,t0 in (('svo',h.svo_ts),('fix',h.t_fix)):
        tm=Time(t0.to_pydatetime(),scale='utc')+(exp/2)*u.min
        obs=pal.get_gcrs(tm); O=np.array([obs.cartesian.x.to(u.km).value,obs.cartesian.y.to(u.km).value,obs.cartesian.z.to(u.km).value]).ravel()
        s=get_sun(tm).cartesian; S=np.array([s.x.value,s.y.value,s.z.value]).ravel(); S/=np.linalg.norm(S)
        for nm,df in (('T',tt),('C',cc)):
            if len(df)==0: r[f'{nm}_sh_{lab}']=0; continue
            r[f'{nm}_sh_{lab}']=int(geom.shadow(uv(df.ra.values,df.DEC.values),O,S).sum())
        r[f'win1_{lab}']=inwin(t0,1); r[f'win0_{lab}']=inwin(t0,0)
        # antisolar point RA/Dec
        r[f'as_ra_{lab}']=np.degrees(np.arctan2(-S[1],-S[0]))%360; r[f'as_de_{lab}']=np.degrees(np.arcsin(-S[2]))
    rows.append(r)
R=pd.DataFrame(rows); R.to_csv('impact_per_plate.csv',index=False)
sh=R[R['shift']!=0]
print('plates shifted:',len(sh),'transients on them:',sh.n_T.sum(),'of',R.n_T.sum())
for w in (0,1):
    a=R[f'win{w}_svo']; b=R[f'win{w}_fix']
    print(f'window ±{w}d: plates in-window SVO {a.sum()} corrected {b.sum()} | flips: lost {(a&~b).sum()} gained {(~a&b).sum()} | transients in-window SVO {R.n_T[a].sum()} corrected {R.n_T[b].sum()} | transients on flipped plates {R.n_T[a!=b].sum()}')
print('shadow (mid-exposure): T in shadow SVO',R.T_sh_svo.sum(),'fix',R.T_sh_fix.sum(),'| C in shadow SVO',R.C_sh_svo.sum(),'fix',R.C_sh_fix.sum(),'| N_T',R.n_T.sum(),'N_C',R.n_C.sum())
# per-plate expected via control fraction
for lab in ('svo','fix'):
    f=(R[f'C_sh_{lab}']/R.n_C.clip(lower=1)); exp_=(f*R.n_T).sum(); print(lab,'T_in_shadow',R[f'T_sh_{lab}'].sum(),'expected from controls',round(exp_,1),'ratio',round(R[f'T_sh_{lab}'].sum()/exp_,3))
fl=(R.T_sh_svo!=R.T_sh_fix); print('plates whose shadow count changes:',fl.sum(),' sum |dT_in_shadow|',(R.T_sh_svo-R.T_sh_fix).abs().sum())
d=((R.as_ra_fix-R.as_ra_svo+180)%360-180); print('antisolar RA shift deg (shifted plates): median',d[R['shift']!=0].median(),'; Dec shift median',(R.as_de_fix-R.as_de_svo)[R['shift']!=0].abs().median())
