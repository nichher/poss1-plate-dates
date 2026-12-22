"""Second path for the headline numbers: no astropy, no committed code. Own Sun (Astronomical Almanac low-precision), own sidereal time, own umbra (angle form), dense grid control, own 2x2 test. Row lists: path-1 rows (c,d) and path-2 rows (c2)."""
import pandas as pd,numpy as np,math,json
R='REPO/'; B='WORKDIR/'
T=pd.read_csv(R+'downloads/svo_full/vanish-bruehl26.csv').rename(columns={'#RA':'ra','DEC':'de'}); C=pd.read_csv(R+'data/plate_times_corrected.csv').set_index('plate'); D=pd.read_csv(R+'downloads/merged_validation_data_2.csv',low_memory=False); H=pd.read_csv(R+'results/hour_angle_check.csv').set_index('name')
hx=lambda s:(lambda a:(-1 if s.strip()[0]=='-' else 1)*(abs(a[0])+a[1]/60+a[2]/3600))([float(x) for x in s.split()])
mis=set(pd.read_csv(B+'misplaced_rows.csv').list_row_id); mv=set(pd.read_csv(R+'results/moving_stars/moved_stars.csv').id); m2=set(json.load(open(B+'work/path2_ids.json')))
V={'a':T,'b':T[T.name!='XE524'],'c':T[~T.id.isin(mis)],'d':T[~T.id.isin(mis|mv)],'c2':T[~T.id.isin(m2)]}
def jd(s,add): t=pd.Timestamp(s)+pd.Timedelta(minutes=add); return t.timestamp()/86400+2440587.5
def geom(j):
    n=j-2451545; L=math.radians(280.460+.9856474*n); g=math.radians(357.528+.9856003*n); l=L+math.radians(1.915*math.sin(g)+.020*math.sin(2*g)); e=math.radians(23.439-4e-7*n); pr=math.radians(-1.39697*n/36525)  # to J2000 longitude
    l+=pr; s=np.array([math.cos(l),math.cos(e)*math.sin(l),math.sin(e)*math.sin(l)]); th=math.radians((280.46061837+360.98564736629*n-116.865)%360)+math.radians(-(3.075+0)*15/3600*n/365.25); la=math.radians(33.3563); c=1/math.sqrt(math.cos(la)**2+.99330562*math.sin(la)**2); r=6378.137
    return s,np.array([(r*c+1.7)*math.cos(la)*math.cos(th),(r*c+1.7)*math.cos(la)*math.sin(th),(r*c*.99330562+1.7)*math.sin(la)])
def umbra(ra,de,s,o,RG):
    a,d=np.radians(ra),np.radians(de); u=np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],1); b=u@o; k=-b+np.sqrt(b*b-o@o+RG*RG); p=(o+k[:,None]*u)/RG; sep=np.arccos(np.clip(-(p@s),-1,1)); lim=math.asin(6378.137/RG)-math.atan((696000-6378.137)/1.495978707e8); return sep<lim
g=(np.arange(40)+.5)/40*6-3; X,Y=[np.radians(q.ravel()) for q in np.meshgrid(g,g)]; G={}
def grid(p):
    a0,d0=math.radians(15*hx(H.ra_centre_hms[p])),math.radians(hx(H.dec_centre_dms[p])); q=math.cos(d0)-Y*math.sin(d0); return np.degrees(a0+np.arctan2(X,q)),np.degrees(np.arctan2(math.sin(d0)+Y*math.cos(d0),np.hypot(X,q)))
F={};O={}
for p in C.index:
    d=T[T.name==p]; gr=grid(p)
    for tag,col,fr in (('pub_start','svo_published_time_utc',0),('cor_mid','corrected_time_utc',.5)):
        s,o=geom(jd(C[col][p],fr*float(C.vi25_exposure_min[p])))
        for h,RG in (('GEO',42164.),('15000',21378.137),('20200',26578.137)):
            if s@np.array([math.cos(math.radians(gr[1].mean()))*math.cos(math.radians(gr[0][820])),math.cos(math.radians(gr[1].mean()))*math.sin(math.radians(gr[0][820])),math.sin(math.radians(gr[1].mean()))])>-.5: F[p,tag,h]=0.; continue
            F[p,tag,h]=umbra(*gr,s,o,RG).mean(); O[p,tag,h]=set(d.id[umbra(d.ra.values,d.de.values,s,o,RG)])
W=(D.Nuclear_Testing_YN_Window_Plus_Minus_1_Day==1).values; day=D.Date.str[:10].values; out=[]
print('XE524 umbra fractions',{k[1:]:v for k,v in F.items() if k[0]=='XE524'})
ra0=pd.Series({p:15*hx(H.ra_centre_hms[p]) for p in C.index}); de0=pd.Series({p:hx(H.dec_centre_dms[p]) for p in C.index}); reg=set(C.index[(ra0.reindex(C.index)>100)&(ra0.reindex(C.index)<250)&(de0.reindex(C.index)>3)])
for v,L in V.items():
    n=L.groupby('name').size(); r=dict(list=v,rows=len(L),plates=len(n)); ids=set(L.id)
    for lab,col in (('pub','svo_published_time_utc'),('cor','corrected_time_utc')):
        c=n.groupby(C[col].str[:10].reindex(n.index).values).sum().reindex(day).fillna(0).values; h=c>0; a,b,x,y=(h&W).sum(),(~h&W).sum(),(h&~W).sum(),(~h&~W).sum(); N=a+b+x+y; chi=N*(a*y-b*x)**2/((a+b)*(x+y)*(a+x)*(b+y)); r[f'RR_{lab}'],r[f'p_{lab}'],r[f'count_ratio_{lab}']=(a/(a+b))/(x/(x+y)),math.erfc(math.sqrt(chi/2)),c[W].mean()/c[~W].mean()
    for tag in ('pub_start','cor_mid'):
        for h in ('15000','20200','GEO'):
            for z,S in (('',set(n.index)),('region_',reg)):
                k=[p for p in n.index if p in S]; t=sum(len(O.get((p,tag,h),set())&ids) for p in k); r[f'{z}{tag}_{h}']=t/n[k].sum()/np.mean([F[p,tag,h] for p in k]); r[f'{z}{tag}_{h}_T']=t
    out.append(r)
Q=pd.DataFrame(out).set_index('list').T; Q.to_csv(B+'second_path_headline.csv'); print(Q.round(4).to_string())
