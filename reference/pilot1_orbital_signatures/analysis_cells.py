# Pilot-1 analysis cells, extracted verbatim from the notebook in which they were run (cell numbers in comments).
# NOT a runnable script: cells share state, and they read intermediate files (objects.csv.gz, plates.csv, ...)
# produced by prep.py / match_plates.py. Paths below were machine-specific and have been replaced by ./work.

# ======== notebook cell 25 ========
import pandas as pd, numpy as np, json
import statsmodels.api as sm
D='./work'
P=pd.read_csv(f'{D}/plates.csv',index_col=0)
N=pd.read_csv(f'{D}/nuclear_test_dates.csv',parse_dates=['date'])
P['ud']=pd.to_datetime(P.utdate); P['ln']=pd.to_datetime(P.night)  # local (PST) night start date
tdays=N.date.values.astype('datetime64[D]').astype(int)
def labels(dates, shift=0):
    d=dates.values.astype('datetime64[D]').astype(int)
    T=np.sort(np.unique(tdays+shift))
    # signed day difference to nearest test on or before / after
    diff=d[:,None]-T[None,:]
    w0=(diff==0).any(1); w01=((diff>=0)&(diff<=1)).any(1); wpm1=(np.abs(diff)<=1).any(1)
    return {'same_day':w0,'day0_or_+1':w01,'within_pm1':wpm1}
rate=P.n_tr/P.exp
def stats(w):
    rr=(P.n_tr[w].sum()/P.exp[w].sum())/(P.n_tr[~w].sum()/P.exp[~w].sum())
    lr=np.log(rate[w]).mean()-np.log(rate[~w]).mean()
    return rr,lr
res={}
shifts=[k for k in range(-730,731) if abs(k)>=10]
for datecol in ['ln','ud']:
    L0=labels(P[datecol])
    for wn,w in L0.items():
        rr,lr=stats(w)
        null=np.array([stats(labels(P[datecol],s)[wn]) for s in shifts if labels(P[datecol],s)[wn].sum()>0])
        p_rr=(1+(null[:,0]>=rr).sum())/(1+len(null)); p_lr=(1+(null[:,1]>=lr).sum())/(1+len(null))
        # NB GLM with exposure offset
        X=sm.add_constant(w.astype(float)); m=sm.GLM(P.n_tr,X,family=sm.families.NegativeBinomial(alpha=1.0),offset=np.log(P.exp)).fit()
        # estimate alpha via method of moments quickly
        res[(datecol,wn)]=dict(n_plates_in=int(w.sum()),n_nights_in=int(P.loc[w,datecol].nunique()),rate_ratio=round(rr,3),p_shift_rr=round(p_rr,4),
              mean_lograte_diff=round(lr,3),ratio_geo=round(np.exp(lr),3),p_shift_lograte=round(p_lr,4),
              nb_irr=round(np.exp(m.params.iloc[1]),3),nb_p=round(m.pvalues.iloc[1],4), null_q95_rr=round(np.quantile(null[:,0],.95),3))
R=pd.DataFrame(res).T; print(R.to_string())
R.to_csv(f'{D}/results_dates.csv')
# 1952-07-19 and flap
r=rate.values
for nm in ['XE186','XE237','XE141']:
    x=rate[nm]; print(nm,P.loc[nm,'utdate'],P.loc[nm,'n_tr'],P.loc[nm,'exp'],'rate/min',round(x,2),'frac plates with >= rate',round((r>=x).mean(),3),'percentile',round((r<x).mean()*100,1))
print('median rate',np.median(r))

# ======== notebook cell 27 ========
import pandas as pd, numpy as np
import statsmodels.api as sm
D='./work'
P=pd.read_csv(f'{D}/plates.csv',index_col=0)
N=pd.read_csv(f'{D}/nuclear_test_dates.csv',parse_dates=['date'])
tdays=N.date.values.astype('datetime64[D]').astype(int)
dcols={'local_night':pd.to_datetime(P.night).values.astype('datetime64[D]').astype(int),'ut_date':pd.to_datetime(P.utdate).values.astype('datetime64[D]').astype(int)}
def labels(d, shift=0):
    T=np.unique(tdays+shift); diff=d[:,None]-T[None,:]
    return {'same_day':(diff==0).any(1),'day0_or_+1':((diff>=0)&(diff<=1)).any(1),'within_pm1':(np.abs(diff)<=1).any(1)}
rate=(P.n_tr/P.exp).values; n=P.n_tr.values; e=P.exp.values
def stats(w):
    return (n[w].sum()/e[w].sum())/(n[~w].sum()/e[~w].sum()), np.log(rate[w]).mean()-np.log(rate[~w]).mean()
shifts=[k for k in range(-730,731) if abs(k)>=10]
res={}
for dc,d in dcols.items():
    L0=labels(d); NL=[labels(d,s) for s in shifts]
    for wn,w in L0.items():
        rr,lr=stats(w)
        null=np.array([stats(L[wn]) for L in NL if L[wn].sum()>0])
        X=sm.add_constant(w.astype(float))
        m=sm.NegativeBinomial(n,X,offset=np.log(e)).fit(disp=0)
        res[(dc,wn)]=dict(plates_in=int(w.sum()),rate_ratio=rr,p_shift_rr=(1+(null[:,0]>=rr).sum())/(1+len(null)),
            geo_mean_ratio=np.exp(lr),p_shift_geo=(1+(null[:,1]>=lr).sum())/(1+len(null)),
            nb_irr=np.exp(m.params[1]),nb_p_two_sided=m.pvalues[1],null_rr_5_95=f'{np.quantile(null[:,0],.05):.2f}-{np.quantile(null[:,0],.95):.2f}',n_shifts=len(null))
R=pd.DataFrame(res).T
R['bonf_min_p_x12']=np.minimum(1,R[['p_shift_rr','p_shift_geo']].min(1).astype(float)*12)
pd.set_option('display.width',250); print(R.round(3).to_string()); R.to_csv(f'{D}/results_dates.csv')
for nm in ['XE186','XE237','XE141']:
    x=n[P.index==nm][0]/e[P.index==nm][0]
    print(nm,P.loc[nm,'utdate'],P.loc[nm,'n_tr'],P.loc[nm,'exp'],'rate',round(x,2),'P(rate>=)',round((rate>=x).mean(),3))
print('median rate',round(np.median(rate),2),'plates',len(P))
# flap window 1952-07-19..07-29 as one window, shift null
fl=np.arange(np.datetime64('1952-07-19').astype(int),np.datetime64('1952-07-30').astype(int))
d=dcols['ut_date']; w=np.isin(d,fl); rr,lr=stats(w)
null=[stats(np.isin(d,fl+s)) for s in shifts if np.isin(d,fl+s).sum()>0]; null=np.array(null)
print('flap window plates',w.sum(),'rate ratio',round(rr,3),'p',round((1+(null[:,0]>=rr).sum())/(1+len(null)),3),'geo',round(np.exp(lr),3),'p',round((1+(null[:,1]>=lr).sum())/(1+len(null)),3))

# ======== notebook cell 29 ========
code = r'''
import numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from astropy.utils import iers
iers.conf.auto_download=False
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_sun
import astropy.units as u
D='./work'
pal=EarthLocation(lat=33.3563*u.deg, lon=-116.8648*u.deg, height=1712*u.m)
RE=6378.137; RG=42164.0; AU=1.495978707e8; ALPHA=(696000-RE)/AU
def uv(r,d):
    r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
def load():
    X=pd.read_csv(f'{D}/objects.csv.gz')
    g=pd.read_csv(f'{D}/plates_matched.csv',index_col=0)
    P=pd.read_csv(f'{D}/plates.csv',index_col=0)
    P['t_start']=g.t_start; P['cra']=g.cra; P['cdec']=g.cdec
    return X,P
def plate_geom(P):
    t0=Time(list(P.t_start.values),scale='utc')
    out={}
    for lab,tt in [('s',t0),('m',t0+(P.exp.values/2)*u.min),('e',t0+P.exp.values*u.min)]:
        obs=pal.get_gcrs(tt)
        O=np.vstack([obs.cartesian.x.to(u.km).value,obs.cartesian.y.to(u.km).value,obs.cartesian.z.to(u.km).value]).T
        s=get_sun(tt).cartesian; S=np.vstack([s.x.value,s.y.value,s.z.value]).T; S/=np.linalg.norm(S,axis=1)[:,None]
        out[lab]=(O,S)
    return out
def shadow(U,O,S):
    b=U@O; cc=O@O-RG**2; dd=-b+np.sqrt(b*b-cc); Pp=O[None,:]+dd[...,None]*U
    along=-(Pp@S); perp=np.linalg.norm(Pp+along[...,None]*S[None,:],axis=-1)
    return (along>0)&(perp<RE-along*ALPHA)
def rotmats(c,thetas):
    K=np.array([[0,-c[2],c[1]],[c[2],0,-c[0]],[-c[1],c[0],0]])
    return np.array([np.eye(3)+np.sin(t)*K+(1-np.cos(t))*K@K for t in thetas])
'''
open('./work/scripts/geom.py','w').write(code)
exec(code)
X,P=load(); G=plate_geom(P)
# sanity: reproduce topo flags
names=list(P.index); idx={n:i for i,n in enumerate(names)}
T=X[X.set=='T']; C=X[X.set=='C']
ok=0;tot=0
for nm,grp in X.groupby('name'):
    i=idx[nm]; U=uv(grp.ra.values,grp.dec.values)
    f=shadow(U,*[G['m'][0][i],G['m'][1][i]]); ok+=(f==grp.topo_m.values.astype(bool)).sum(); tot+=len(grp)
print('agreement with stored topo_m',ok,tot)

# ======== notebook cell 31 ========
exec(open('./work/scripts/geom.py').read())
import time
X,P=load(); G=plate_geom(P); names=list(P.index); idx={n:i for i,n in enumerate(names)}
rng=np.random.default_rng(42); NR=1000
labs=['s','m','e']
obs={k:0 for k in labs+['all3']}; obsC={k:0 for k in labs+['all3']}
null={k:np.zeros(NR) for k in labs+['all3']}
expC={k:0.0 for k in labs+['all3']}
plates_used=0; per=[]
t1=time.time()
for nm,grp in X.groupby('name'):
    i=idx[nm]; Tg=grp[grp.set=='T']; Cg=grp[grp.set=='C']
    c=uv([P.cra[nm]],[P.cdec[nm]])[0]
    UT=uv(Tg.ra.values,Tg.dec.values); UC=uv(Cg.ra.values,Cg.dec.values)
    fl={k:shadow(UT,*[G[k][0][i],G[k][1][i]]) for k in labs}; fl['all3']=fl['s']&fl['m']&fl['e']
    flc={k:shadow(UC,*[G[k][0][i],G[k][1][i]]) for k in labs}; flc['all3']=flc['s']&flc['m']&flc['e']
    for k in fl: obs[k]+=fl[k].sum(); obsC[k]+=flc[k].sum(); expC[k]+=len(Tg)*flc[k].mean()
    # quick prefilter: ring of probe points at max radius
    rmax=np.degrees(np.arccos(np.clip(np.r_[UT,UC]@c,-1,1))).max()
    th=rng.uniform(0,2*np.pi,NR)
    probe=np.r_[UT,UC]
    anyhit=False
    for k in labs:
        # test whether shadow region intersects plate disk: sample disk points
        pass
    R=rotmats(c,th)                        # NR x3x3
    UR=np.einsum('rij,nj->rni',R,UT)       # NR x n x3
    fr={k:shadow(UR,*[G[k][0][i],G[k][1][i]]) for k in labs}; fr['all3']=fr['s']&fr['m']&fr['e']
    if any(fr[k].any() or fl[k].any() for k in labs):
        plates_used+=1
        per.append(dict(name=nm,n_tr=len(Tg),obs_m=int(fl['m'].sum()),null_mean_m=fr['m'].sum(1).mean(),ctrl_frac_m=flc['m'].mean()))
    for k in fr: null[k]+=fr[k].sum(1)
print('time',round(time.time()-t1,1),'plates touching shadow',plates_used)
out=[]
for k in labs+['all3']:
    nl=null[k]; o=obs[k]
    out.append(dict(epoch=k,T_in_shadow=o,rot_null_mean=nl.mean(),rot_null_sd=nl.std(),ratio_obs_to_null=o/nl.mean(),
        p_deficit=(1+(nl<=o).sum())/(1+NR),p_two=min(1,2*min((1+(nl<=o).sum())/(1+NR),(1+(nl>=o).sum())/(1+NR))),
        ctrl_based_expect=expC[k],ratio_obs_to_ctrl=o/expC[k],C_in_shadow=obsC[k]))
O=pd.DataFrame(out); print(O.round(4).to_string()); O.to_csv(f'{D}/results_shadow.csv',index=False)
pd.DataFrame(per).to_csv(f'{D}/.shadow_perplate.csv',index=False)
np.save(f'{D}/.shadow_null_m.npy',null['m'])

# ======== notebook cell 34 ========
exec(open('./work/scripts/geom.py').read())
from scipy.spatial import cKDTree
X,P=load()
t0=Time(list(P.t_start.values),scale='utc')
P['lst_s']=t0.sidereal_time('apparent',longitude=pal.lon).deg
P['lst_e']=(t0+P.exp.values*u.min).sidereal_time('apparent',longitude=pal.lon).deg
X=X.join(P[['lst_s','lst_e']],on='name')
X['pid']=X.name.map({n:i for i,n in enumerate(P.index)})
def wrap(a): return (a+180)%360-180
def geo_pairs(df, tol, side=0.5, lst_shift=None):
    # returns counts of cross-plate pairs: HA windows overlap and |ddec|<tol ; and sideband tol<|ddec|<side
    d=df.dec_date.values; pid=df.pid.values; w=df.w.values if 'w' in df else np.ones(len(df))
    ls=df.lst_s.values.copy(); le=df.lst_e.values.copy()
    if lst_shift is not None: ls=ls+lst_shift[pid]; le=le+lst_shift[pid]
    ha_s=wrap(ls-df.ra_date.values); width=(le-ls)%360
    tr=cKDTree(d[:,None]); pr=tr.query_pairs(side,output_type='ndarray')
    i,j=pr[:,0],pr[:,1]; m=pid[i]!=pid[j]; i,j=i[m],j[m]
    # interval overlap on circle: start diff within widths
    dd=wrap(ha_s[j]-ha_s[i]); ov=((dd>=0)&(dd<=width[i]))|((dd<0)&(-dd<=width[j]))
    ddec=np.abs(d[i]-d[j]); ww=w[i]*w[j]
    sig=ov&(ddec<tol); sb=ov&(ddec>=tol)
    return ww[sig].sum(), ww[sb].sum()*tol/(side-tol), (i[sig],j[sig])
T=X[X.set=='T'].reset_index(drop=True); C=X[X.set=='C'].reset_index(drop=True)
ntr=P.n_tr.values; C['w']=ntr[C.pid.values]/100.0
res=[]
rng=np.random.default_rng(1)
for tol in [0.003,0.01]:
    sT,sbT,(ii,jj)=geo_pairs(T,tol); sC,sbC,_=geo_pairs(C,tol)
    # sky separation of the T pairs: same sky position?
    UT=uv(T.ra.values,T.dec.values); sky=np.degrees(np.arccos(np.clip((UT[ii]*UT[jj]).sum(1),-1,1)))
    dnight=(T.night.values[ii]!=T.night.values[jj])
    nul=[geo_pairs(T,tol,lst_shift=rng.choice([-1,1],len(P))*rng.uniform(15,45,len(P)))[0] for _ in range(100)]
    nul=np.array(nul)
    res.append(dict(tol_deg=tol,T_pairs=sT,sideband_expect=sbT,ctrl_weighted_expect=sC,time_shift_null_mean=nul.mean(),time_shift_null_sd=nul.std(),
        p_shift=(1+(nul>=sT).sum())/101, frac_pairs_diff_night=dnight.mean(), n_pairs_same_sky_lt_5arcsec=int((sky<5/3600).sum()), n_pairs_sky_sep_gt_0p1=int((sky>0.1).sum())))
    if tol==0.003: np.save('./work/.geo_pairs_003.npy',np.c_[ii,jj])
R=pd.DataFrame(res); print(R.round(3).to_string()); R.to_csv('./work/results_geo_pairs.csv',index=False)

# ======== notebook cell 37 ========
exec(open('./work/scripts/geom.py').read())
from scipy.spatial import cKDTree
X,P=load()
t0=Time(list(P.t_start.values),scale='utc')
P['lst_s']=t0.sidereal_time('apparent',longitude=pal.lon).deg
P['lst_e']=(t0+P.exp.values*u.min).sidereal_time('apparent',longitude=pal.lon).deg
X=X.join(P[['lst_s','lst_e']],on='name'); X['pid']=X.name.map({n:i for i,n in enumerate(P.index)})
def wrap(a): return (a+180)%360-180
SIDE=0.05
def cand(df):
    d=df.dec_date.values; pid=df.pid.values
    pr=cKDTree(d[:,None]).query_pairs(SIDE,output_type='ndarray'); i,j=pr[:,0],pr[:,1]
    m=pid[i]!=pid[j]; return i[m],j[m]
def overlap(df,i,j,shift=None):
    pid=df.pid.values; ls=df.lst_s.values; le=df.lst_e.values
    if shift is not None: ls=ls+shift[pid]; le=le+shift[pid]
    ha_s=wrap(ls-df.ra_date.values); width=(le-ls)%360
    dd=wrap(ha_s[j]-ha_s[i]); return ((dd>=0)&(dd<=width[i]))|((dd<0)&(-dd<=width[j]))
T=X[X.set=='T'].reset_index(drop=True); C=X[X.set=='C'].reset_index(drop=True)
ntr=P.n_tr.values; wC=ntr[C.pid.values]/100.0
iT,jT=cand(T); iC,jC=cand(C); print('candidate pairs',len(iT),len(iC))
ovT=overlap(T,iT,jT); ovC=overlap(C,iC,jC)
ddT=np.abs(T.dec_date.values[iT]-T.dec_date.values[jT]); ddC=np.abs(C.dec_date.values[iC]-C.dec_date.values[jC])
UT=uv(T.ra.values,T.dec.values); sky=np.degrees(np.arccos(np.clip((UT[iT]*UT[jT]).sum(1),-1,1)))
rng=np.random.default_rng(1)
shifts=[rng.choice([-1,1],len(P))*rng.uniform(15,45,len(P)) for _ in range(200)]
nulls=np.array([overlap(T,iT,jT,s) for s in shifts])  # 200 x npairs bool
res=[]
for tol in [0.001,0.003,0.01]:
    sig=ovT&(ddT<tol); sb=ovT&(ddT>=tol)
    cw=(wC[iC]*wC[jC])[ovC&(ddC<tol)].sum()
    nl=(nulls&(ddT<tol)[None,:]).sum(1)
    res.append(dict(tol_deg=tol,T_pairs=int(sig.sum()),sideband_expect=sb.sum()*tol/(SIDE-tol),ctrl_weighted_expect=cw,
        timeshift_null_mean=nl.mean(),timeshift_null_sd=nl.std(),p_timeshift=(1+(nl>=sig.sum()).sum())/201,
        diff_night_frac=(T.night.values[iT][sig]!=T.night.values[jT][sig]).mean() if sig.sum() else np.nan,
        same_sky_lt5as=int((sig&(sky<5/3600)).sum())))
R=pd.DataFrame(res); print(R.round(3).to_string()); R.to_csv('./work/results_geo_pairs.csv',index=False)
# multi-plate Earth-fixed groups at tol 0.003: connected components
import scipy.sparse as sp, scipy.sparse.csgraph as cg
sig=ovT&(ddT<0.003)
A=sp.coo_matrix((np.ones(sig.sum()),(iT[sig],jT[sig])),shape=(len(T),len(T)))
nc,lab=cg.connected_components(A,directed=False); sz=np.bincount(lab); 
npl=pd.Series(T.pid.values).groupby(lab).nunique()
print('groups by number of distinct plates:',npl[npl>1].value_counts().sort_index().to_dict())
# same for one time-shift null to compare >=3-plate groups
def groups3(ov):
    s=ov&(ddT<0.003); A=sp.coo_matrix((np.ones(s.sum()),(iT[s],jT[s])),shape=(len(T),len(T)))
    _,lb=cg.connected_components(A,directed=False); n=pd.Series(T.pid.values).groupby(lb).nunique(); return int((n>=3).sum())
g3=[groups3(nulls[k]) for k in range(50)]
print('>=3-plate Earth-fixed groups: obs',int((npl>=3).sum()),'timeshift null mean',np.mean(g3),'sd',np.std(g3),'p',(1+(np.array(g3)>=(npl>=3).sum()).sum())/51)

# ======== notebook cell 40 ========
exec(open('./work/scripts/geom.py').read())
from scipy.spatial import cKDTree
X,P=load()
t0=Time(list(P.t_start.values),scale='utc')
P['lst_s']=t0.sidereal_time('apparent',longitude=pal.lon).deg
P['lst_e']=(t0+P.exp.values*u.min).sidereal_time('apparent',longitude=pal.lon).deg
X=X.join(P[['lst_s','lst_e']],on='name'); X['pid']=X.name.map({n:i for i,n in enumerate(P.index)})
def wrap(a): return (a+180)%360-180
T=X[X.set=='T'].reset_index(drop=True)
pid=T.pid.values; ha_s0=wrap(T.lst_s.values-T.ra_date.values); width=((T.lst_e-T.lst_s)%360).values
def stats(dec, ha_s, tol=0.003):
    pr=cKDTree(dec[:,None]).query_pairs(tol,output_type='ndarray'); i,j=pr[:,0],pr[:,1]
    m=pid[i]!=pid[j]; i,j=i[m],j[m]
    dd=wrap(ha_s[j]-ha_s[i]); ov=((dd>=0)&(dd<=width[i]))|((dd<0)&(-dd<=width[j])); i,j=i[ov],j[ov]
    # points linked to >=2 distinct other plates
    e=pd.DataFrame({'a':np.r_[i,j],'p':np.r_[pid[j],pid[i]]}).drop_duplicates()
    k=e.groupby('a').p.nunique()
    return len(i), int((k>=2).sum()), int((k>=4).sum())
dec0=T.dec_date.values
obs=stats(dec0,ha_s0); print('obs pairs, pts linked to >=2 other plates, >=4',obs)
rng=np.random.default_rng(7); NJ=[];NH=[]
hc=P.lst_s.values+0  # plate HA-centre permutation null
hp=wrap(((P.lst_s+P.lst_e)/2).values - P.ra0.values)
for k in range(60):
    s=rng.uniform(0.005,0.05,len(P))*rng.choice([-1,1],len(P))
    NJ.append(stats(dec0+s[pid],ha_s0))
    perm=rng.permutation(len(P)); dh=(hp[perm]-hp)
    NH.append(stats(dec0,wrap(ha_s0+dh[pid])))
NJ=np.array(NJ); NH=np.array(NH)
out=[]
for nm,Nl in [('dec_jitter_plate_preserving',NJ),('plate_HA_permutation',NH)]:
    for q,lab in enumerate(['pairs','pts_linked_ge2_plates','pts_linked_ge4_plates']):
        out.append(dict(null=nm,stat=lab,obs=obs[q],null_mean=Nl[:,q].mean(),null_sd=Nl[:,q].std(),ratio=obs[q]/Nl[:,q].mean(),
                        p_excess=(1+(Nl[:,q]>=obs[q]).sum())/(1+len(Nl)),z=(obs[q]-Nl[:,q].mean())/Nl[:,q].std()))
R=pd.DataFrame(out); print(R.round(3).to_string()); R.to_csv('./work/results_geo_links_nulls.csv',index=False)

# ======== notebook cell 43 ========
exec(open('./work/scripts/geom.py').read())
from scipy.spatial import cKDTree
X,P=load()
t0=Time(list(P.t_start.values),scale='utc')
P['lst_s']=t0.sidereal_time('apparent',longitude=pal.lon).deg
P['lst_e']=(t0+P.exp.values*u.min).sidereal_time('apparent',longitude=pal.lon).deg
X=X.join(P[['lst_s','lst_e']],on='name'); X['pid']=X.name.map({n:i for i,n in enumerate(P.index)})
def wrap(a): return (a+180)%360-180
T=X[X.set=='T'].reset_index(drop=True); pid=T.pid.values
ha_s0=wrap(T.lst_s.values-T.ra_date.values); width=((T.lst_e-T.lst_s)%360).values; dec=T.dec_date.values
pr=cKDTree(dec[:,None]).query_pairs(0.05,output_type='ndarray'); i,j=pr[:,0],pr[:,1]; m=pid[i]!=pid[j]; i,j=i[m],j[m]
dd_dec=np.abs(dec[i]-dec[j]); tight=dd_dec<0.003; band=dd_dec>=0.02
def ov(ha):
    dd=wrap(ha[j]-ha[i]); return ((dd>=0)&(dd<=width[i]))|((dd<0)&(-dd<=width[j]))
o=ov(ha_s0); obs=(o[tight].sum(),o[band].sum())
hp=wrap(((P.lst_s+P.lst_e)/2).values-P.ra0.values); rng=np.random.default_rng(7); r=[]
for k in range(20):
    perm=rng.permutation(len(P)); oo=ov(wrap(ha_s0+(hp[perm]-hp)[pid])); r.append((oo[tight].sum(),oo[band].sum()))
r=np.array(r).mean(0)
print('HA-perm ratio tight(<0.003deg):',round(obs[0]/r[0],3),' sideband(0.02-0.05deg):',round(obs[1]/r[1],3))
print('plate centre HA (deg) quantiles',np.percentile(hp,[5,25,50,75,95]).round(1))
print('corr plate HA vs dec', np.corrcoef(hp,P.de0)[0,1].round(3))

# ======== notebook cell 46 ========
exec(open('./work/scripts/geom.py').read())
import itertools, time
X,P=load()
P['ts']=pd.to_datetime(P.t_start); P['te']=P.ts+pd.to_timedelta(P.exp,unit='min')
ref=P.ts.min()
P['hs']=(P.ts-ref).dt.total_seconds()/3600; P['he']=(P.te-ref).dt.total_seconds()/3600
TOL=np.sin(np.radians(0.003)); VMAX=60.0
nights=P.groupby('night').filter(lambda g:len(g)>=3).groupby('night')
triples=[]
for nt,g in nights:
    g=g.sort_values('hs')
    for a,b,c in itertools.combinations(g.index,3):
        if P.he[a]<=P.hs[b] and P.he[b]<=P.hs[c]: triples.append((a,b,c))
print('plate triples',len(triples))
def pts(df,nm,rot=None):
    U=uv(df.ra.values,df.dec.values)
    if rot is not None: U=U@rot.T
    return U
def count(groups, rots=None, weights=None):
    tot=0.0
    for a,b,c in triples:
        UA=pts(groups[a],a,None if rots is None else rots[a]); UB=pts(groups[b],b,None if rots is None else rots[b]); UC=pts(groups[c],c,None if rots is None else rots[c])
        if len(UA)*len(UB)==0 or len(UC)==0: continue
        r1lo_t=P.he[b]-P.hs[a]; r1hi_t=P.hs[b]-P.he[a]; r2lo_t=P.he[c]-P.hs[b]; r2hi_t=P.hs[c]-P.he[b]
        for s in range(0,len(UA),400):
            A=UA[s:s+400]
            dab=np.arccos(np.clip(A@UB.T,-1,1))   # nA x nB rad
            okab=(np.degrees(dab)<=VMAX*r1lo_t)&(dab>1e-6)
            ia,ib=np.nonzero(okab)
            if len(ia)==0: continue
            a_=A[ia]; b_=UB[ib]; n=np.cross(a_,b_); n/=np.linalg.norm(n,axis=1)[:,None]
            nd=np.abs(n@UC.T)<TOL
            ip,ic=np.nonzero(nd)
            if len(ip)==0: continue
            a2=a_[ip]; c2=UC[ic]; n2=n[ip]; m_=np.cross(n2,a2)
            phc=np.arctan2((c2*m_).sum(1),(c2*a2).sum(1)); dab2=dab[ia,ib][ip]
            fwd=phc>dab2; dbc=phc-dab2
            r1=(np.degrees(dab2)/r1lo_t, np.degrees(dab2)/max(r1hi_t,1e-3)); r2=(np.degrees(dbc)/r2lo_t, np.degrees(dbc)/max(r2hi_t,1e-3))
            okr=fwd&(np.maximum(r1[0],r2[0])<=np.minimum(r1[1],r2[1]))&(np.maximum(r1[0],r2[0])<=VMAX)
            w=1.0 if weights is None else weights[a]*weights[b]*weights[c]
            tot+=okr.sum()*w
    return tot
t1=time.time()
GT={n:g for n,g in X[X.set=='T'].groupby('name')}; GC={n:g for n,g in X[X.set=='C'].groupby('name')}
obs=count(GT); print('observed triplets',obs, round(time.time()-t1),'s')
wC={n:P.n_tr[n]/100 for n in P.index}
ctrl=count(GC,weights=wC); print('control-weighted expectation',round(ctrl,1))
rng=np.random.default_rng(3); nl=[]
cent={n:uv([P.cra[n]],[P.cdec[n]])[0] for n in P.index}
for k in range(8):
    rots={n:rotmats(cent[n],[rng.uniform(0,2*np.pi)])[0] for n in P.index}
    nl.append(count(GT,rots)); print(k,nl[-1],round(time.time()-t1))
nl=np.array(nl)
pd.DataFrame([dict(tol_deg=0.003,vmax_deg_per_h=VMAX,plate_triples=len(triples),obs=obs,ctrl_weighted=ctrl,rot_null_mean=nl.mean(),rot_null_sd=nl.std(),
   p_excess=(1+(nl>=obs).sum())/(1+len(nl)),rot_null_values=';'.join(map(str,nl.astype(int))))]).to_csv('./work/results_tracks.csv',index=False)
print('rot null',nl.mean(),nl.std())

# ======== notebook cell 49 ========
import pandas as pd, numpy as np, statsmodels.api as sm
from scipy import stats as st
D='./work'
X=pd.read_csv(f'{D}/objects.csv.gz'); P=pd.read_csv(f'{D}/plates.csv',index_col=0)
names=list(P.index); pid=X.name.map({n:i for i,n in enumerate(names)}).values; X['pid']=pid
T=X[X.set=='T']; C=X[X.set=='C']
# plate centre HA from control mean
pc=C.groupby('pid').ha_mid.mean(); P['ha_c']=pc.values; P['alt_c']=C.groupby('pid').alt_mid.mean().values
print('plate centre HA quantiles',np.percentile(P.ha_c,[1,25,50,75,99]).round(1))
# (a) plate rate vs plate HA, NB with exposure offset
Z=pd.DataFrame({'ha':P.ha_c/15,'ha2':(P.ha_c/15)**2,'dec':P.de0/10}); Z=sm.add_constant(Z)
m=sm.NegativeBinomial(P.n_tr.values,Z,offset=np.log(P.exp.values)).fit(disp=0)
print(m.summary().tables[1])
Z2=sm.add_constant(pd.DataFrame({'ha':P.ha_c/15,'ha2':(P.ha_c/15)**2,'dec':P.de0/10,'secz':1/np.sin(np.radians(P.alt_c))}))
m2=sm.NegativeBinomial(P.n_tr.values,Z2,offset=np.log(P.exp.values)).fit(disp=0)
lr=2*(m.llf-sm.NegativeBinomial(P.n_tr.values,sm.add_constant(Z[['dec']]),offset=np.log(P.exp.values)).fit(disp=0).llf)
print('LR test HA terms (2 df): chi2',round(lr,2),'p',round(st.chi2.sf(lr,2),4)); print('with airmass:',m2.params.round(3).to_dict(),m2.pvalues.round(3).to_dict())
bins=pd.cut(P.ha_c,[-90,-20,-10,-5,0,5,10,20,90])
rb=P.groupby(bins,observed=True).apply(lambda g:pd.Series({'plates':len(g),'rate_per_min':g.n_tr.sum()/g.exp.sum(),'median_rate':np.median(g.n_tr/g.exp)}))
print(rb.round(2))
# (b) within-plate: T-mean minus C-mean HA offset, per plate, weighted by n_tr
dT=T.groupby('pid').ha_mid.mean(); dC=C.groupby('pid').ha_mid.mean(); nT=T.groupby('pid').size()
diff=(dT-dC.reindex(dT.index)); w=nT/nT.sum()
est=(diff*w).sum(); rng=np.random.default_rng(0); bs=[]
idx=np.arange(len(diff))
for _ in range(2000):
    s=rng.choice(idx,len(idx)); bs.append((diff.values[s]*nT.values[s]).sum()/nT.values[s].sum())
print('within-plate T-C mean HA offset (deg, n_tr weighted):',round(est,3),'95% CI',np.percentile(bs,[2.5,97.5]).round(3),'unweighted median',round(diff.median(),3))
# (c) Earth-fixed HA histogram, exposure weighted control expectation, plate bootstrap
edges=np.arange(-45,46,5)
def hist_by_plate(df): 
    h=np.zeros((len(names),len(edges)-1)); b=np.clip(np.digitize(df.ha_mid,edges)-1,0,len(edges)-2)
    np.add.at(h,(df.pid.values,b),1); return h
HT=hist_by_plate(T); HC=hist_by_plate(C); HCw=HC/HC.sum(1,keepdims=True)*P.n_tr.values[:,None]
def fr(s): o=HT[s].sum(0); e=HCw[s].sum(0); return o/o.sum()-e/e.sum()
d0=fr(np.arange(len(names))); B=np.array([fr(rng.choice(len(names),len(names))) for _ in range(2000)])
keep=(HT.sum(0)>200)
cov=np.cov(B[:,keep].T); dk=d0[keep]
# drop one bin for singularity (fractions sum to 0)
chi=dk[:-1]@np.linalg.solve(cov[:-1,:-1],dk[:-1]); df_=keep.sum()-1
print('HA histogram O-E fraction diffs (%):',dict(zip(edges[:-1][keep],(100*dk).round(2))))
print('plate-bootstrap chi2',round(chi,2),'df',df_,'p',round(st.chi2.sf(chi,df_),4))
naive=st.chisquare(HT.sum(0)[keep],HCw.sum(0)[keep]/HCw.sum(0)[keep].sum()*HT.sum(0)[keep].sum())
print('naive Poisson chi2 (ignores plate clustering):',round(naive.statistic,1),'p',naive.pvalue)
pd.DataFrame({'ha_lo':edges[:-1],'T_obs':HT.sum(0),'T_expect_exposure_weighted':HCw.sum(0)/HCw.sum()*HT.sum(),'frac_diff':d0,'boot_sd':B.std(0)}).to_csv(f'{D}/results_ha.csv',index=False)

# ======== notebook cell 52 ========
import pandas as pd, numpy as np, statsmodels.api as sm
D='./work'
X=pd.read_csv(f'{D}/objects.csv.gz'); P=pd.read_csv(f'{D}/plates.csv',index_col=0)
names=list(P.index); X['pid']=X.name.map({n:i for i,n in enumerate(names)}).values
T=X[X.set=='T']; C=X[X.set=='C']
hac=C.groupby('pid').ha_mid.mean(); nT=T.groupby('pid').size()
out={}
for col in ['ha_mid','dec_date']:
    diff=(T.groupby('pid')[col].mean()-C.groupby('pid')[col].mean()).reindex(nT.index)
    out[col]=diff
    print(col,'T-C within-plate mean offset: weighted',round((diff*nT).sum()/nT.sum(),3),'median',round(diff.median(),3),'frac plates >0',round((diff>0).mean(),3))
# regress HA offset on plate HA, weighted
d=pd.DataFrame({'off':out['ha_mid'],'hac':hac.reindex(nT.index),'n':nT})
m=sm.WLS(d.off,sm.add_constant(d.hac),weights=d.n).fit(cov_type='cluster',cov_kwds={'groups':np.arange(len(d))})
print('offset = a + b*plate_HA: a',round(m.params.iloc[0],3),'b',round(m.params.iloc[1],4),'p_b',round(m.pvalues.iloc[1],3))
# histogram feature: which plates drive bins -15..-5
top=nT.sort_values(ascending=False).head(5); print('largest plates',dict(zip([names[i] for i in top.index],top.values)), 'their centre HA',hac.reindex(top.index).round(1).values)
# repeat histogram test excluding plates with n_tr>1000
from scipy import stats as st
edges=np.arange(-45,46,5); rng=np.random.default_rng(0)
def hist_by_plate(df):
    h=np.zeros((len(names),len(edges)-1)); b=np.clip(np.digitize(df.ha_mid,edges)-1,0,len(edges)-2); np.add.at(h,(df.pid.values,b),1); return h
HT=hist_by_plate(T); HC=hist_by_plate(C); HCw=HC/HC.sum(1,keepdims=True)*P.n_tr.values[:,None]
for lab,sel in [('all',np.arange(len(names))),('n_tr<=1000',np.where(P.n_tr.values<=1000)[0])]:
    def fr(s): o=HT[s].sum(0); e=HCw[s].sum(0); return o/o.sum()-e/e.sum()
    d0=fr(sel); B=np.array([fr(rng.choice(sel,len(sel))) for _ in range(2000)])
    keep=HT[sel].sum(0)>200; cov=np.cov(B[:,keep].T); dk=d0[keep]
    chi=dk[:-1]@np.linalg.solve(cov[:-1,:-1],dk[:-1]); print(lab,'plates',len(sel),'chi2',round(chi,1),'df',keep.sum()-1,'p',st.chi2.sf(chi,keep.sum()-1), 'max |diff| %',round(100*np.abs(dk).max(),2),'at',edges[:-1][keep][np.argmax(np.abs(dk))])
# dec analogue histogram (plate-frame) for comparison: offsets relative to plate centre in dec and in HA
for col,cen in [('ha_mid',hac),('dec_date',C.groupby('pid').dec_date.mean())]:
    xt=T[col].values-cen.reindex(T.pid).values; xc=C[col].values-cen.reindex(C.pid).values
    wc=(P.n_tr.values/100)[C.pid.values]
    e2=np.arange(-4,4.01,0.5); ho=np.histogram(xt,e2)[0]; he=np.histogram(xc,e2,weights=wc)[0]
    print(col,'plate-frame offset O/E by 0.5deg bin:',(ho/ho.sum()/(he/he.sum())).round(2))

# ======== notebook cell 55 ========
import pandas as pd, numpy as np
D='./work'
X=pd.read_csv(f'{D}/objects.csv.gz'); P=pd.read_csv(f'{D}/plates.csv',index_col=0)
names=list(P.index); X['pid']=X.name.map({n:i for i,n in enumerate(names)}).values
T=X[X.set=='T']; C=X[X.set=='C']
hac=C.groupby('pid').ha_mid.mean().values
off=T.ha_mid.values-hac[T.pid.values]; pidT=T.pid.values
edges=np.arange(-45,46,5)
def H(centres): return np.histogram(off+centres[pidT],edges)[0]
obs=H(hac); rng=np.random.default_rng(11)
Nl=np.array([H(hac[rng.permutation(len(hac))]) for _ in range(2000)]); mu=Nl.mean(0); sd=Nl.std(0)
keep=mu>200
stat=lambda h:(((h-mu)/sd)[keep]**2).sum()
s0=stat(obs); sn=np.array([stat(h) for h in Nl])
print('pattern-swap null: stat',round(s0,1),'null mean',round(sn.mean(),1),'p',(1+(sn>=s0).sum())/(1+len(sn)))
print('O/E per 5deg HA bin:',dict(zip(edges[:-1][keep],(obs/mu)[keep].round(3))))
# same excluding the 4166-transient plate
m=pidT!=names.index('XE524')
def H2(c): return np.histogram((off+c[pidT])[m],edges)[0]
o2=H2(hac); N2=np.array([H2(hac[rng.permutation(len(hac))]) for _ in range(2000)]); mu2=N2.mean(0); sd2=N2.std(0); k2=mu2>200
st2=lambda h:(((h-mu2)/sd2)[k2]**2).sum(); s2=st2(o2); sn2=np.array([st2(h) for h in N2])
print('excluding XE524: stat',round(s2,1),'p',(1+(sn2>=s2).sum())/2001)
pd.DataFrame({'ha_lo':edges[:-1],'obs':obs,'pattern_swap_null_mean':mu,'null_sd':sd}).to_csv(f'{D}/results_ha_patternswap.csv',index=False)

# ======== notebook cell 58 ========
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
D='./work'
lat=np.radians(33.3563); h=1.712; RE=6378.137; f=1/298.257; RG=42164.0
# observer geocentric position (equatorial, HA frame): rho
C_=1/np.sqrt(np.cos(lat)**2+(1-f)**2*np.sin(lat)**2); S_=(1-f)**2*C_
rx=(RE*C_+h)*np.cos(lat); rz=(RE*S_+h)*np.sin(lat)
rows=[]
for inc in [0,1,2,3,4,5,6,8]:
    for lam in np.arange(-80,81,1.0):   # sub-satellite longitude relative to observer
        for dg in ([0] if inc==0 else np.linspace(-inc,inc,9)):
            s=RG*np.array([np.cos(np.radians(dg))*np.cos(np.radians(lam)),np.cos(np.radians(dg))*np.sin(np.radians(lam)),np.sin(np.radians(dg))])
            v=s-np.array([rx,0,rz]); d=np.degrees(np.arcsin(v[2]/np.linalg.norm(v))); ha=-np.degrees(np.arctan2(v[1],v[0]))
            alt=np.degrees(np.arcsin((v/np.linalg.norm(v))@np.array([np.cos(lat),0,np.sin(lat)])))
            rows.append((inc,lam,dg,ha,d,alt))
G=pd.DataFrame(rows,columns=['inc','dlon','geodec','ha','topodec','alt'])
g0=G[(G.inc==0)&(G.alt>20)]
print('geostationary from Palomar, alt>20: HA range',g0.ha.min().round(1),g0.ha.max().round(1),' topo dec range',g0.topodec.min().round(2),g0.topodec.max().round(2))
print('at meridian:',G[(G.inc==0)&(G.dlon==0)].topodec.round(2).values)
# max topocentric dec reached by geosync orbit of inclination i (alt>20)
mx=G[G.alt>20].groupby('inc').topodec.max().round(2); print('max topo dec by inclination:',mx.to_dict())
X=pd.read_csv(f'{D}/objects.csv.gz',usecols=['dec','set'])
for s in 'TC': d=X[X.set==s].dec; print(s,'min dec',round(d.min(),2),'n dec<-2',(d<-2).sum(),'n dec<0',(d<0).sum(),'of',len(d))
v=pd.read_csv(f'{D}/data/vi25.tsv',sep='\t',comment='#').iloc[2:]
def dms(s):
    s=str(s).strip(); sg=-1 if s.startswith('-') else 1; a=[abs(float(x)) for x in s.split()]; return sg*(a[0]+a[1]/60+a[2]/3600)
v['de']=v['_DE.icrs'].map(dms)
print('VI/25 rows',len(v),'plates with centre dec in [-9,-2] (field covers GEO belt at -5.4+-3.3):',((v.de>-9)&(v.de<-2)).sum(), ' centre dec < -2:',(v.de<-2).sum())
print(v.de.round().value_counts().sort_index().loc[-12:3].to_dict())

# ======== notebook cell 61 ========
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
D='./work'
X=pd.read_csv(f'{D}/objects.csv.gz',usecols=['ra','dec','name','set','night']); P=pd.read_csv(f'{D}/plates.csv',index_col=0)
def uv(r,d): r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
T=X[X.set=='T'].reset_index(drop=True); C=X[X.set=='C'].reset_index(drop=True)
out=[]
for r_as in [5,30]:
    rr=2*np.sin(np.radians(r_as/3600)/2)
    pr=cKDTree(uv(T.ra,T.dec)).query_pairs(rr,output_type='ndarray'); i,j=pr[:,0],pr[:,1]; m=T.name.values[i]!=T.name.values[j]
    # expected under uniform: for each control pair-of-plates overlap estimated with a 0.2deg radius count scaled by area ratio
    R2=0.2; rr2=2*np.sin(np.radians(R2)/2)
    UC=uv(C.ra,C.dec); prc=cKDTree(UC).query_pairs(rr2,output_type='ndarray'); a,b=prc[:,0],prc[:,1]; mm=C.name.values[a]!=C.name.values[b]
    w=(P.n_tr.reindex(C.name.values[a]).values/100)*(P.n_tr.reindex(C.name.values[b]).values/100)
    exp_=(w[mm]).sum()*(r_as/3600/R2)**2
    out.append(dict(radius_arcsec=r_as,T_cross_plate_pairs=int(m.sum()),same_night=int((T.night.values[i]==T.night.values[j])[m].sum()),uniform_expect_ctrl=exp_))
print(pd.DataFrame(out).round(2).to_string()); pd.DataFrame(out).to_csv(f'{D}/results_skyfixed.csv',index=False)
