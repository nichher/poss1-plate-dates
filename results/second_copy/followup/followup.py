#!/usr/bin/env python3
"""POST HOC follow-up to the preregistered second-copy test, asked for by an outside review (2026-12-22). Definitions fixed in this docstring before running.
Nights: B, S summed per date, nights with B+S>=10, as in the preregistration. Window: test days +-1 day.
Statistics (inside minus outside; one-sided p for an excess; effect = exp(difference)):
  A  ln((B+.5)/(S+.5))            the preregistered statistic
  B0 mean over the night's plates of ln(1+B)     absolute both-copy counts
  B1 same, after regressing ln(1+B) per plate on 30-deg RA bins, |b|, Dec, exposure time and year
  B2 like B1 for the both-copy marks in the top fifth of the list's machine-learning probability
  S1 like B1 for one-copy marks (control)
  D  risk ratio over ALL calendar days: share of days with >=1 both-copy mark, inside / outside (the original authors' kind of statistic)
Nulls: 'nights' = circular shift along observed nights (as preregistered); 'days' = circular shift of the window flags along the full daily calendar, 30 days or more;
  'season' = calendar shifts within 15 days of a whole number of years.
Shadow: shadowstat, 15,000 km, ln(1+count) of both-copy marks in the top fifth of probability; p one-sided for a deficit.
Table: copy status by tenth of probability."""
import sys,numpy as np,pandas as pd
P,ML,OUT=sys.argv[1:4]; sys.path.insert(0,P); from shadowstat import stat,perms
c=pd.read_csv(P+'/copy2_status_v2.csv.gz',keep_default_na=False,usecols=['id','name','excluded','copy2']); c=c[c.excluded==''].copy()
m=pd.read_csv(ML,usecols=['id','prob']).set_index('id').prob; c['prob']=c.id.map(m); assert c.prob.notna().all()
c['tenth']=pd.qcut(c.prob.rank(method='first'),10,labels=False)+1
t=c.groupby(['tenth','copy2']).size().unstack(fill_value=0); g=c.groupby('tenth').prob; t.insert(0,'prob_min',g.min()); t.insert(1,'prob_max',g.max()); t['both_share']=t.counterpart/(t.counterpart+t['no counterpart']); t.to_csv(OUT+'/copy_status_by_ml_tenth.csv',float_format='%.4f'); print(t.round(3).to_string())
n=c.groupby(['name','copy2']).size().unstack(fill_value=0); n['top']=c[(c.tenth>=9)&(c.copy2=='counterpart')].groupby('name').size(); n=n.fillna(0); n.columns=[{'counterpart':'B','no counterpart':'S'}.get(x,x) for x in n.columns]
Z=pd.read_csv(P+'/plate_times_corrected.csv').set_index('plate').reindex(n.index); U=pd.read_csv(P+'/umbra_fractions.csv').set_index('plate').reindex(n.index)
W=pd.read_csv(P+'/test_windows.csv',parse_dates=['date']).set_index('date').window; _d=pd.to_datetime(pd.concat([Z.corrected_time_utc,Z.svo_published_time_utc]).str[:10]); W=W.reindex(pd.date_range(min(W.index.min(),_d.min()),max(W.index.max(),_d.max())),fill_value=0); N=len(W)  # days outside the file = outside the window, as in the preregistered run
assert (np.diff(W.index)==np.timedelta64(1,'D')).all()
ex=Z.vi25_exposure_min.fillna(Z.vi25_exposure_min.median()).values; X=np.column_stack([pd.get_dummies((U.ra0//30).astype(int)).values.astype(float),pd.get_dummies(Z.year.astype(int)).values.astype(float)[:,1:],U.glat.abs().values,U.de0.values,ex])
res=lambda v:v-X@np.linalg.lstsq(X,v,rcond=None)[0]
L={'B0':np.log1p(n.B.values),'B1':res(np.log1p(n.B.values)),'B2':res(np.log1p(n.top.values)),'S1':res(np.log1p(n.S.values))}
R=[]
sh=np.arange(30,N-29); yr=sh[np.array([min(abs(s-365.25*k) for k in range(1,8))<=15 for s in sh])]
for which,col in (('corrected','corrected_time_utc'),('published','svo_published_time_utc')):
    d=pd.to_datetime(Z[col].str[:10]).values; f=pd.DataFrame(dict(d=d,B=n.B.values,S=n.S.values,**L)); q=f.groupby('d'); G=q[list(L)].mean(); G['B']=q.B.sum(); G['S']=q.S.sum(); full=W.index.isin(G.index[G.B>0]).astype(float); G=G[G.B+G.S>=10]; G['A']=np.log((G.B+.5)/(G.S+.5))
    pos=W.index.get_indexer(G.index); assert (pos>=0).all(); w=W.values.astype(bool); k=len(G)
    for s in ('A','B0','B1','B2','S1'):
        y=G[s].values; v=lambda z:y[z].mean()-y[~z].mean() if 0<z.sum()<k else np.nan; o=v(w[pos])
        nul={'nights':[v(np.roll(w[pos],j)) for j in range(5,k-4)],'days':[v(np.roll(w,j)[pos]) for j in sh],'season':[v(np.roll(w,j)[pos]) for j in yr]}
        R.append(dict(dates=which,stat=s,nights=k,inside=int(w[pos].sum()),effect=np.exp(o),**{'p_'+a:(np.sum(np.array(b)>=o)+1)/(np.sum(np.isfinite(b))+1) for a,b in nul.items()}))
    v=lambda z:full[z].mean()/full[~z].mean(); o=v(w); R.append(dict(dates=which,stat='D',nights=int(full.sum()),inside=int(full[w].sum()),effect=o,p_nights=np.nan,p_days=(sum(v(np.roll(w,j))>=o for j in sh)+1)/(len(sh)+1),p_season=(sum(v(np.roll(w,j))>=o for j in yr)+1)/(len(yr)+1)))
R=pd.DataFrame(R); R.to_csv(OUT+'/date_tests_absolute.csv',index=False,float_format='%.4f'); print(R.round(3).to_string(index=False)); print('shifts: days',len(sh),'season',len(yr))
ok=(n.B+n.S>=10).values; u=U[ok]; st=(u.ra0//30*30).astype(int).values; cv=np.c_[u.glat.abs(),u.de0]
for nm,x in (('top fifth both-copy',n.top),('all both-copy',n.B)):
    _,p,ratio,_=stat(x.values[ok].astype(float),u.f15000.values,st,cv,perms(st,19999,20261222)); print('SHADOW 15000 km',nm,'ratio %.3f p %.4f'%(ratio,p))
