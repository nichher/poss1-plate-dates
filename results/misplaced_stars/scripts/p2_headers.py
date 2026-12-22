"""Second path for the row list. No fitting and no scan: the expected position error of every row is ESO-header minus STScI-header solution; a row is a misplaced star if a Gaia star (G<19.5, moved to the epoch) lies within 1.5" of the predicted place, the prediction exceeds 3" and the star is > 4.2" from the listed place."""
import sys;sys.path.insert(0,'WORKDIR/scripts')
from c6_pred import *; from scipy.interpolate import RectBivariateSpline
from common import platepos
T=rows(); q=pairs(T); P=pd.read_csv('DATA/vasco/plates.csv').set_index('name'); C=pd.read_csv(REPO+'data/plate_times_corrected.csv').set_index('plate'); ql=q.r.values; r=[]; keep=[]
for p in P.index:
    if not(os.path.exists(W+f'hdr/eso_{p}.hdr') and os.path.exists(W+f'hdr/stsci_{p}.hdr')): r.append(dict(plate=p,headers='missing')); continue
    e,s=hd('eso',p),hd('stsci',p); d=T[(T.name==p)&~T.moved]; g=np.linspace(0,s['XPIXELS'],33); X,Y=np.meshgrid(g,g); H=[]
    for h in (e,s): h=dict(h); h['CNPIX1']=h['CNPIX2']=0; H.append(platepos(h,X.ravel(),Y.ravel()))
    u,v=tan(*H[0],P.ra0[p],P.de0[p]); dx=((H[1][0]-H[0][0]+180)%360-180)*3600*np.cos(np.radians(H[0][1])); dy=(H[1][1]-H[0][1])*3600
    x,y=tan(d.RA.values,d.DEC.values,P.ra0[p],P.de0[p]); n=lambda a,b:np.stack([a**i*b**j for i in range(6) for j in range(6-i)],1)/1.; m=(abs(u)<3.6)&(abs(v)<3.6); A=n(u[m]/3,v[m]/3); px,py=[n(x/3,y/3)@np.linalg.lstsq(A,z[m],rcond=None)[0] for z in (dx,dy)]
    S=np.hypot(px,py); k=q[np.isin(ql,d.index.values)]; l=pd.Series(np.arange(len(d)),index=d.index).reindex(k.r).values; far=np.hypot(k.x,k.y).values>4.2
    def hits(a,R=1.5): c,t=np.cos(np.radians(a)),np.sin(np.radians(a)); w=np.hypot(k.x-(px[l]*c-py[l]*t),k.y-(px[l]*t+py[l]*c)).values<R; o=np.zeros(len(d),bool); o[l[w&far]]=True; return o&(S>3)
    h=hits(0); keep+=list(d.id.values[h]); E=str(e['DATE-OBS']).strip(); E=pd.to_datetime(E,format='%d/%m/%y',errors='coerce'); E=E-pd.DateOffset(years=100) if pd.notna(E) and E.year>2000 else E
    sm=np.hypot(dx,dy)[m]; r.append(dict(plate=p,headers='ok',max_diff=sm.max().round(2),share_plate_gt5=(sm>5).mean().round(3),rows=len(d),rows_pred_gt5=int((S>5).sum()),matched=int(h.sum()),turned=np.mean([hits(a).sum() for a in (90,180,270)]).round(1),eso_date=str(E)[:10],stsci_date=str(s['DATE-OBS'])[:10],cubic_eso=e['AMDX8'],cubic_stsci=s['AMDX8']))
D=pd.DataFrame(r); C=C.reindex(D.plate); D['published_date']=C.svo_published_time_utc.str[:10].values; D['corrected_date']=C.corrected_time_utc.str[:10].values; D.to_csv(B+'header_solutions.csv',index=False)
M=pd.read_csv(B+'misplaced_rows.csv'); a,b=set(M.list_row_id),set(keep); n=pd.Series(M.plate.value_counts()); D['scan']=D.plate.map(n).fillna(0).astype(int)
ok=D[D.headers=='ok']; print('plates with both headers',len(ok),'| path 1 rows',len(a),'path 2 rows',len(b),'both',len(a&b),'only 1',len(a-b),'only 2',len(b-a),'| turned total',ok.turned.sum())
print(ok[(ok.matched>1)|(ok.scan>0)|(ok.share_plate_gt5>.01)].sort_values('scan',ascending=False).to_string())
print('ESO header date = corrected UT date',(ok.eso_date==ok.corrected_date).sum(),'= published date',(ok.eso_date==ok.published_date).sum(),'| STScI = published',(ok.stsci_date==ok.published_date).sum()); print(ok[ok.eso_date!=ok.corrected_date][['plate','eso_date','stsci_date','published_date','corrected_date']].to_string())
json=__import__('json'); json.dump([int(i) for i in keep],open(W+'path2_ids.json','w'))
