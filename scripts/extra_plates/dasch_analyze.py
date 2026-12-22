import json,io,pandas as pd,numpy as np
W='/home/claude/vasco/extra_plates/'; L=pd.read_csv(W+'tables/plate_list.csv').set_index('plate'); out=[]
for l in open(W+'simult/dasch_rows.jsonl'):
    j=json.loads(l); 
    if len(j['rows'])<2: continue
    d=pd.read_csv(io.StringIO('\n'.join(j['rows']))); d=d[d.series!='poss']; p=j['plate']; t0=pd.Timestamp(L.t_start_ut[p]); t1=t0+pd.Timedelta(minutes=L.exp[p])
    for r in d.itertuples():
        m=pd.Timestamp(str(r.expdate)).tz_localize(None) if 'Z' in str(r.expdate) else pd.Timestamp(r.expdate); e=r.exptime if r.exptime==r.exptime else 0; a,b=m-pd.Timedelta(minutes=e/2),m+pd.Timedelta(minutes=e/2); ov=(min(b,t1)-max(a,t0)).total_seconds()/60
        if ov>=1 and str(r.expdate)[11:19]!='00:00:00': out.append(dict(plate=p,ut=str(t0),dasch=f'{r.series}{r.platenum}',series=r.series,mid=str(m),exp=e,overlap_min=round(ov,1),scanned=r.wcssource=='imwcs',edge_cm=r.edgedist,lim=r.limMagApass if r.limMagApass==r.limMagApass else r.limMagAtlas))
O=pd.DataFrame(out).drop_duplicates(['plate','dasch','mid']); O.to_csv(W+'simult/pairs_poss_dasch.csv',index=False)
print('POSS-I red plates with a simultaneous Harvard exposure on the field centre:',O.plate.nunique(),'of 937; pairs',len(O),'; scanned+solved',O[O.scanned].plate.nunique()); print(O.groupby('series').agg(n=('plate','size'),lim=('lim','median'),exp=('exp','median')).sort_values('n',ascending=False).head(14)); print(O.lim.describe()); print(O[O.lim>15].to_string())
# depth for a flash: same fluence on both plates; POSS E reaches ~20 in 50 min -> flash of star-equivalent mag m50 needs DASCH limit >= m50 + 2.5log10(T_dasch/50)
O['flash_lim50']=O.lim-2.5*np.log10(O.exp/50); print('deepest flash limit (50-min equivalent):',O.flash_lim50.describe())
