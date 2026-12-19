# Match SVO plate names (XE###) to VI/25 POSS-I plate rows by centre position + date.
import pandas as pd, numpy as np, sys
D=sys.argv[1]
v=pd.read_csv(f'{D}/vi25.tsv',sep='\t',comment='#').iloc[2:].reset_index(drop=True)
def hms(s,deg=False):
    a=[float(x) for x in str(s).split()]
    sg=-1 if str(s).strip().startswith('-') else 1
    a[0]=abs(a[0]); val=a[0]+a[1]/60+a[2]/3600
    return sg*val*(1 if deg else 15)
v['ra0']=v['_RA.icrs'].map(hms); v['de0']=v['_DE.icrs'].map(lambda s:hms(s,True))
t=pd.read_csv(f'{D}/transients.txt'); c=pd.read_csv(f'{D}/control.txt')
# plate centre estimate from control (uniform randoms) -> use spherical mean
def cen(df):
    r=np.radians(df['#RA']); d=np.radians(df['DEC'])
    x,y,z=np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)
    X,Y,Z=x.mean(),y.mean(),z.mean()
    return pd.Series({'cra':np.degrees(np.arctan2(Y,X))%360,'cdec':np.degrees(np.arctan2(Z,np.hypot(X,Y))),
                      'rmax':0})
g=c.groupby('name').apply(cen)
g['t_start']=t.groupby('name').ut_observation.first().reindex(g.index)
g['t_ctrl']=c.groupby('name').ut_observation.first()
g['n_tr']=t.groupby('name').size()
# nearest VI25 centre
def sep(r1,d1,r2,d2):
    r1,d1,r2,d2=map(np.radians,(r1,d1,r2,d2))
    return np.degrees(np.arccos(np.clip(np.sin(d1)*np.sin(d2)+np.cos(d1)*np.cos(d2)*np.cos(r1-r2),-1,1)))
rows=[]
for n,r in g.iterrows():
    s=sep(r.cra,r.cdec,v.ra0.values,v.de0.values)
    i=np.argsort(s)[:3]
    rows.append(dict(name=n,vi=i[0],sep0=s[i[0]],sep1=s[i[1]]))
m=pd.DataFrame(rows).set_index('name')
g=g.join(m)
for col in ['POSS','MLP','Obs','ObsE','EHA','EHAew','Eexp','Erate','ra0','de0']:
    g[col]=v[col].values[g.vi]
# check date: ObsE is PST local start; UT = local+8h
loc=pd.to_datetime(g.Obs.str.strip()+' '+g.ObsE.str.strip(),errors='coerce')
ut=loc+pd.Timedelta(hours=8)
g['ut_vi25']=ut
g['dt_min']=(pd.to_datetime(g.t_start)-ut).dt.total_seconds()/60
g['ctrl_minus_start']=(pd.to_datetime(g.t_ctrl)-pd.to_datetime(g.t_start)).dt.total_seconds()/60
g.to_csv(f'{D}/../plates_matched.csv')
print(g[['cra','cdec','POSS','sep0','sep1','Obs','ObsE','dt_min','Eexp','ctrl_minus_start']].describe())
print((g.sep0<1).mean(), (g.dt_min.abs()<5).mean(), ((g.dt_min+1440).abs()<5).mean(),((g.dt_min-1440).abs()<5).mean())
print(g.sort_values('dt_min')[['POSS','Obs','ObsE','t_start','dt_min','Eexp','ctrl_minus_start']].head(8))
print(g.cdec.min(), g.cdec.round().value_counts().sort_index().head())
