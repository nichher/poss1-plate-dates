import sys; sys.path.insert(0,'./work_belt/scripts')
from analyze_lib import *
NROT=int(sys.argv[1]) if len(sys.argv)>1 else 2000
out=[]; per=[]
LEV={'ir':'strict_ir',True:'strict',False:'loose','vasco':'vasco_like','vasco_blue':'vasco_like_noblue'}
plates=[l.split()[0] for l in open(f'{G}/queue_all.txt')]
for xe in plates:
    if not os.path.exists(f'{G}/work/{xe}/COMPLETE'): continue
    X,F,metas=load_plate(xe)
    if X is None: continue
    ra0,de0,tm,exp=plate_info(xe)
    xi,eta=tanp(X.ra.values,X.dec.values,ra0,de0); r=np.hypot(xi,eta)
    fxi,feta=tanp(F[:,0],F[:,1],ra0,de0); fr=np.hypot(fxi,feta)
    # coverage of disc: fraction of a uniform grid in disc within 0.05 deg of a footprint point
    gx,gy=np.mgrid[-RDISC:RDISC:0.05,-RDISC:RDISC:0.05]; ind=np.hypot(gx,gy)<RDISC
    cov=(cKDTree(np.c_[fxi,feta]).query(np.c_[gx[ind],gy[ind]])[0]<0.06).mean()
    X['xi'],X['eta'],X['r']=xi,eta,r
    X=X[r<RDISC].reset_index(drop=True)
    levels=[True,False]+(['ir','vasco'] if np.isfinite(X.sw).all() else [])+(['vasco_blue'] if np.isfinite(X.sw).all() and np.isfinite(X.sb[(X.sg>5)&(X.sp>5)]).all() else [])
    for strict in levels:
        sel=select(X,strict); C=X[sel].reset_index(drop=True)
        n=len(C)
        dobs,_=belt_offset(C.ra.values,C.dec.values,tm)
        # rotation null: rotate candidate positions by -theta about plate centre (== rotating the band by +theta)
        th=rng.uniform(np.radians(20),np.radians(340),NROT)
        RA=[];DE=[]
        for t in th:
            x2=C.xi.values*np.cos(t)-C.eta.values*np.sin(t); y2=C.xi.values*np.sin(t)+C.eta.values*np.cos(t)
            a,b=untan(x2,y2,ra0,de0); RA.append(a); DE.append(b)
        RA=np.array(RA); DE=np.array(DE)
        drot,_=belt_offset(RA.ravel(),DE.ravel(),tm) if n else (np.zeros(0),None)
        drot=drot.reshape(NROT,n)
        # mirror null: reflect about plate-centre E-W line (band at same |distance| on other side)
        am,bm=untan(C.xi.values,-C.eta.values,ra0,de0); dmir,_=belt_offset(am,bm,tm)
        # shadow at GEO distance (mid exposure), observed and with rotated sky positions
        sh=shadow_dirs(uv(C.ra.values,C.dec.values),tm) if n else np.zeros(0,bool)
        NS=min(NROT,500)
        shrot=np.array([shadow_dirs(uv(RA[k],DE[k]),tm) for k in range(NS)]) if n else np.zeros((NS,0),bool)
        rec=dict(plate=xe,strict=strict,n=n,coverage=round(cov,3),tmid=tm.iso,exp=exp,
                 shadow_frac_cand=float(sh.mean()) if n else np.nan,
                 meta_regions=','.join(sorted(set(str(m['region']) for m in metas))),
                 dss_date=metas[0]['date'] if metas else '')
        for w in (0.05,0.15,0.5):
            o=int((np.abs(dobs)<w).sum()); nr=(np.abs(drot)<w).sum(1); rec[f'band{w}_obs']=o; rec[f'band{w}_rot_mean']=nr.mean()
            rec[f'band{w}_mirror']=int((np.abs(dmir)<w).sum())
            rec[f'band{w}_rot']=nr  # kept for pooling
            # aligned pairs within band: |d1-d2|<3 arcsec (E-W along the belt), any separation
            def apairs(dd):
                m=np.abs(dd)<w; v=np.sort(dd[m]); 
                return int(sum(((v[i+1:]-v[i])<3/3600).sum() for i in range(len(v))))
            rec[f'pair{w}_obs']=apairs(dobs); rec[f'pair{w}_rot']=np.array([apairs(drot[k]) for k in range(min(NROT,500))])
            # shadow within band (observed) 
            rec[f'band{w}_inshadow']=int(((np.abs(dobs)<w)&sh).sum())
            rec[f'band{w}_inshadow_rotshadow']=((np.abs(dobs)<w)[None,:]&shrot).sum(1)
        rec['all_inshadow']=int(sh.sum()); rec['all_inshadow_rotshadow']=shrot.sum(1)
        out.append(rec)
        print(xe,LEV[strict],n,'cov',round(cov,3),{w:(rec[f'band{w}_obs'],round(rec[f'band{w}_rot_mean'],1),rec[f'band{w}_mirror']) for w in (0.05,0.15,0.5)},flush=True)
pd.to_pickle(out,f'{G}/analysis_raw.pkl')
