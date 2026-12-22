import pandas as pd,numpy as np
W='/home/claude/vasco/extra_plates/'; A=pd.read_pickle('/home/claude/vasco/archives/dl/applause/applause_flagged.pkl')
sw=A.archive_name.isin(['Astrograph, Bamberg Northern Sky Patrol','Bamberg Southern Sky Patrol (Argentina)'])  # lat/lon swapped in APPLAUSE DR4
A.loc[sw,['site_latitude','site_longitude']]=A.loc[sw,['site_longitude','site_latitude']].values
L=pd.read_csv(W+'tables/plate_list.csv'); L=L[L.t_start_ut.notna()]
uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
jd=lambda t:(pd.to_datetime(t)-pd.Timestamp('2000-01-01T12:00')).dt.total_seconds()/86400+2451545.0
P=pd.DataFrame(dict(name=L.plate,site='Palomar',lat=33.36,lon=-116.86,ra=L.ra0,de=L.de0,exp=L.exp,half=3.2,lim=np.where(L.band=='E',20.,21.),src='POSS-I'))
P['jd']=(jd(L.t_start_ut)+L.exp/2880).values
B=pd.DataFrame(dict(name='A'+A.plate_id.astype(str),site=A.archive_name,lat=A.site_latitude.astype(float),lon=A.site_longitude.astype(float),ra=A.ra_icrs,de=A.dec_icrs,exp=A.exp_min,half=np.minimum(A.fl,A.fs)/2,lim=A.lim_filled,src='APPLAUSE',jd=A.jd))
X=pd.concat([P,B],ignore_index=True); X=X[(X.jd>2433239)&(X.jd<2436116)].sort_values('jd').reset_index(drop=True); print('exposures 1949-11-19..1957-10-03',len(X),X.groupby('src').size().to_dict())
U=uv(X.ra.values,X.de.values); j=X.jd.values; rows=[]
for i in range(len(X)):
    k=i+1
    while k<len(X) and j[k]-j[i]<.25:
        ov=min(j[i]+X.exp[i]/2880,j[k]+X.exp[k]/2880)-max(j[i]-X.exp[i]/2880,j[k]-X.exp[k]/2880)
        if ov*1440>=1:
            a,b=np.radians([X.lat[i],X.lon[i]]),np.radians([X.lat[k],X.lon[k]]); d=6371*np.arccos(np.clip(np.sin(a[0])*np.sin(b[0])+np.cos(a[0])*np.cos(b[0])*np.cos(a[1]-b[1]),-1,1))
            s=np.degrees(np.arccos(np.clip(U[i]@U[k],-1,1)))
            if d>100 and s<X.half[i]+X.half[k]: rows.append(dict(a=X.name[i],b=X.name[k],site_a=X.site[i],site_b=X.site[k],src=X.src[i]+'+'+X.src[k],km=round(d),sep=round(s,2),overlap_min=round(ov*1440,1),lim_a=X.lim[i],lim_b=X.lim[k],ut=str(pd.Timestamp('2000-01-01T12:00')+pd.Timedelta(days=j[i]-2451545.0))[:16]))
        k+=1
R=pd.DataFrame(rows); R.to_csv(W+'simult/pairs_poss_applause.csv',index=False); print(len(R)); 
if len(R): print(R.groupby(['src','site_a','site_b']).size()); print(R.head(20).to_string())
print(X[X.src=='APPLAUSE'].site.value_counts())
