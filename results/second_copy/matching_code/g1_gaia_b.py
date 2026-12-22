"""Are confirmed marks ordinary Gaia stars once scan B's position is used? CDS XMatch, 8" (then proper motion to the plate epoch). Also list positions, and B positions shifted by 40" as chance."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; import requests,io,time
def xm(d):
    f=''.join('<FIELD name="%s" datatype="%s"/>'%(c,'long' if d[c].dtype.kind=='i' else 'double') for c in d.columns); b=''.join('<TR>'+''.join('<TD>%s</TD>'%v for v in r)+'</TR>' for r in d.itertuples(index=False))
    v='<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="t">%s<DATA><TABLEDATA>%s</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'%(f,b)
    q="SELECT u.id AS id,u.ra AS ra,u.de AS de,u.yr AS yr,g.ra AS ra_icrs,g.dec AS de_icrs,g.pmra AS pmra,g.pmdec AS pmde,g.phot_g_mean_mag AS gmag FROM tap_upload.t AS u JOIN gaiadr3.gaia_source AS g ON 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',u.ra,u.de,8./3600.))"
    for k in range(3):
        try:
            r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',UPLOAD='t,param:t',QUERY=q),files=dict(t=('t.vot',v,'application/x-votable+xml')),timeout=300); r.raise_for_status(); return pd.read_csv(io.StringIO(r.text))
        except Exception as e: err=e; print(repr(e)[:200],getattr(getattr(e,'response',None),'text','')[:300],flush=True); time.sleep(5)
    raise err
if __name__=='__main__':
    L=pd.read_pickle(W+'local.pkl'); M=pd.read_csv(W+'marks.csv.gz').set_index('id'); L['ra'],L['dec']=M.ra.reindex(L.id).values,M.dec.reindex(L.id).values; k=L[(L.dl<1.5)&L.votes.gt(0)]; k=pd.concat([k[k.name=='XE524'].sample(600,random_state=1),k[k.name!='XE524'].sample(3000,random_state=1)]); yr=k.name.map(P.tmid_iso.str[:4].astype(float)+.5).values
    S={'B':(k.bra.values,k.bde.values),'list':(k.ra.values,k.dec.values),'shift':(k.bra.values+40/3600/np.cos(np.radians(k.bde.values)),k.bde.values)}; out=k[['id','name']].copy()
    for nm,(a,e) in S.items():
        d=pd.DataFrame(dict(id=k.id.values,ra=np.round(a,7),de=np.round(e,7),yr=yr)); x=pd.concat([xm(d.iloc[i:i+1500]) for i in range(0,len(d),1500)])
        c={q.lower():q for q in x.columns}; gr=x[c.get('ra_icrs',c.get('raj2000','RA_ICRS'))] if 'ra_icrs' in c else x[c['ra.1']]; 
        if nm=='B': print(list(x.columns)[:40])
        gd=x[c['de_icrs']]; pr=x[c['pmra']].fillna(0); pd_=x[c['pmde']].fillna(0); dt=x.yr-2016
        ex=((gr-x.ra+180)%360-180)*3600*np.cos(np.radians(x.de))+pr*dt/1e3; ey=(gd-x.de)*3600+pd_*dt/1e3; x['sep']=np.hypot(ex,ey); x['G']=x[c['gmag']]
        x=x.sort_values('sep').drop_duplicates('id').set_index('id'); out['sep_'+nm]=x.sep.reindex(out.id).values; out['G_'+nm]=x.G.reindex(out.id).values; out['pm_'+nm]=np.hypot(pr,pd_).groupby(x.id if 'id' in x else x.index).first().reindex(out.id).values if 0 else np.nan
    out.to_pickle(W+'gaiaB.pkl'); mv=set(pd.read_csv('/home/claude/vasco/extra_plates/deliver/results/moving_stars/moved_stars.csv').id); q=~out.id.isin(mv)
    for nm,g in (('XE524',out[q&(out.name=='XE524')]),('others',out[q&(out.name!='XE524')]),('moved',out[~q])): print(nm,len(g),{s:{r:round((g['sep_'+s]<r).mean(),3) for r in (.5,1,2,5)} for s in S},'G med',round(g[g.sep_B<1].G_B.median(),1))
