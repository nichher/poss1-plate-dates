# Local-contrast belt test: candidates in the narrow belt band vs flanking sidebands on the same plate (cancels broad plate-density
# structure), with chord-length/radial correction from the rotation means. Nulls: (i) same statistic for rotated bands (per plate,
# pooled); (ii) same statistic for straight chords at the same plate-frame position on non-belt plates.
import sys; sys.path.insert(0,'./work_belt/scripts')
from analyze_lib import *
rng=np.random.default_rng(5); NR=1000
LEVELS=[('loose',False),('strict',True),('strict_ir','ir'),('vasco_like','vasco'),('vasco_like_noblue','vasco_blue')]
CONF=[(0.05,0.10,0.30),(0.15,0.25,0.65)]  # (band halfwidth, sideband inner, outer)
plates=[l.split()[0] for l in open(f'{G}/queue_all.txt') if os.path.exists(f"{G}/work/{l.split()[0]}/COMPLETE")]
res=[]; ctrl=[]
for xe in plates:
    X,F,m=load_plate(xe); ra0,de0,tm,exp=plate_info(xe)
    xi,eta=tanp(X.ra.values,X.dec.values,ra0,de0); X['xi'],X['eta']=xi,eta; X=X[np.hypot(xi,eta)<RDISC].reset_index(drop=True)
    th=rng.uniform(np.radians(20),np.radians(340),NR)
    isbelt=xe in B.index
    for lev,key in LEVELS:
        if key=='vasco_blue' and not np.isfinite(X.sb[(X.sg>5)&(X.sp>5)]).all(): continue
        if key in ('ir','vasco') and not np.isfinite(X.sw).all(): continue
        C=X[select(X,key)].reset_index(drop=True); n=len(C)
        if isbelt:
            d0,_=belt_offset(C.ra.values,C.dec.values,tm)
            ca,sa=np.cos(th),np.sin(th)
            x2=np.outer(ca,C.xi.values)-np.outer(sa,C.eta.values); y2=np.outer(sa,C.xi.values)+np.outer(ca,C.eta.values)
            a,b=untan(x2.ravel(),y2.ravel(),ra0,de0); dr,_=belt_offset(a,b,tm); dr=dr.reshape(NR,n)
            for w,s1,s2 in CONF:
                bo=(np.abs(d0)<w).sum(); so=((np.abs(d0)>=s1)&(np.abs(d0)<s2)).sum()
                br=(np.abs(dr)<w).sum(1); sr=((np.abs(dr)>=s1)&(np.abs(dr)<s2)).sum(1)
                k=br.mean()/sr.mean()   # geometric band/sideband ratio for this plate (radial profile kept)
                res.append(dict(plate=xe,level=lev,w=w,band=int(bo),side=int(so),k=k,exp=so*k,rot_band=br,rot_exp=sr*k))
        # straight-chord controls at a grid of plate-frame positions (all plates; belt plates only far from their belt)
        for c in np.round(np.arange(-1.5,1.51,0.1),2):
            if isbelt:
                a,b=untan(np.zeros(1),np.array([c]),ra0,de0); dd,_=belt_offset(a,b,tm)
                if abs(dd[0])<0.8: continue
            for w,s1,s2 in CONF:
                e=C.eta.values-c; bo=(np.abs(e)<w).sum(); so=((np.abs(e)>=s1)&(np.abs(e)<s2)).sum()
                ctrl.append(dict(plate=xe,level=lev,w=w,c=c,band=int(bo),side=int(so),k=w/(s2-s1)))
R=pd.DataFrame(res); K=pd.DataFrame(ctrl)
out=[]
for lev,_ in LEVELS:
    for w,s1,s2 in CONF:
        S=R[(R.level==lev)&(R.w==w)]
        if not len(S): continue
        ob=S.band.sum(); ex=S.exp.sum()
        nb=np.sum(np.vstack(S.rot_band.values),0); ne=np.sum(np.vstack(S.rot_exp.values),0)
        stat=ob-ex; nstat=nb-ne
        Kc=K[(K.level==lev)&(K.w==w)]
        cr=(Kc.band.sum())/(Kc.side.sum()*Kc.k.mean()) if len(Kc) else np.nan
        out.append(dict(level=lev,halfwidth=w,plates=len(S),band_obs=int(ob),sideband_expected=round(ex,1),ratio=round(ob/ex,3),
             p_excess_rot=round((np.sum(nstat>=stat)+1)/(NR+1),4),p_deficit_rot=round((np.sum(nstat<=stat)+1)/(NR+1),4),
             rot_ratio_mean=round(nb.sum()/ne.sum(),3),ctrl_chord_ratio=round(cr,3),ctrl_chords=len(Kc),
             detectable95_excess=round(np.percentile(nstat,95)-nstat.mean(),1),
             per_plate=';'.join(f"{r.plate}:{r.band}/{r.exp:.1f}" for _,r in S.iterrows())))
O=pd.DataFrame(out); O.to_csv(f'{G}/results_sideband.csv',index=False); print(O.drop(columns='per_plate').to_string())
for _,r in O.iterrows(): print(r.level,r.halfwidth,r.per_plate)
