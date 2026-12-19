# Matched plate-position test for the belt: compare each belt plate's belt-chord excess over its rotation null with the
# excess of the SAME plate-frame chord (same signed eta offset c, width w) on plates/chords that do not contain the belt.
import sys; sys.path.insert(0,'./work_belt/scripts')
from analyze_lib import *
rng=np.random.default_rng(11); NR=1000
LEVELS=[('loose',False),('strict',True),('strict_ir','ir'),('vasco_like','vasco'),('vasco_like_noblue','vasco_blue')]
plates=[l.split()[0] for l in open(f'{G}/queue_all.txt') if os.path.exists(f"{G}/work/{l.split()[0]}/COMPLETE")]
cs={}
for xe in plates:
    if xe not in B.index: continue
    ra0,de0,tm,exp=plate_info(xe)
    et=np.linspace(-1.5,1.5,3001); a,b=untan(np.zeros_like(et),et,ra0,de0); d,_=belt_offset(a,b,tm); cs[xe]=et[np.argmin(np.abs(d))]
CG=np.round(np.arange(-1.5,1.51,0.05),2)
rows=[]
for xe in plates:
    X,F,m=load_plate(xe); ra0,de0,tm,exp=plate_info(xe)
    xi,eta=tanp(X.ra.values,X.dec.values,ra0,de0); X['xi'],X['eta']=xi,eta; X=X[np.hypot(xi,eta)<RDISC].reset_index(drop=True)
    th=rng.uniform(np.radians(20),np.radians(340),NR)
    for lev,key in LEVELS:
        if key=='vasco_blue' and not np.isfinite(X.sb[(X.sg>5)&(X.sp>5)]).all(): continue
        if key in ('ir','vasco') and not np.isfinite(X.sw).all(): continue
        C=X[select(X,key)]
        y2=np.outer(np.sin(th),C.xi.values)+np.outer(np.cos(th),C.eta.values)
        for c in sorted(set(list(CG)+([round(cs[xe],3)] if xe in cs else []))):
            for w in (0.05,0.15):
                o=int((np.abs(C.eta-c)<w).sum()); n=(np.abs(y2-c)<w).sum(1)
                isbelt = xe in cs and abs(c-cs[xe])<1e-6
                nearbelt = xe in cs and abs(c-cs[xe])<0.3+w
                rows.append(dict(plate=xe,level=lev,c=c,w=w,obs=o,null=n.mean(),nullsd=n.std(),belt=isbelt,near=nearbelt))
R=pd.DataFrame(rows); R.to_csv(f'{G}/matched_raw.csv',index=False)
out=[]
for lev,_ in LEVELS:
  for w in (0.05,0.15):
    S=R[(R.level==lev)&(R.w==w)]
    Bt=S[S.belt]
    if not len(Bt): continue
    ctrl=S[~S.near]
    pred=0; obs=Bt.obs.sum(); nul=Bt.null.sum(); var=0; boot=[]
    fr=[]
    for _,b in Bt.iterrows():
        k=ctrl[np.abs(ctrl.c-b.c)<=0.051]   # same plate-frame chord position (+-0.05 deg)
        f=(k.obs.sum()/k.null.sum()) if k.null.sum()>0 else 1.0
        fr.append((b.plate,round(b.c,2),len(k),round(f,3),b.obs,round(b.null,1)))
        pred+=b.null*f
    # uncertainty: plate-level variation of control ratios -> bootstrap control instances; plus Poisson-ish null sd of belt plates
    for it in range(2000):
        p=0
        for _,b in Bt.iterrows():
            k=ctrl[np.abs(ctrl.c-b.c)<=0.051]; kk=k.sample(len(k),replace=True,random_state=rng.integers(1e9))
            f=kk.obs.sum()/kk.null.sum() if kk.null.sum()>0 else 1
            p+=b.null*f+rng.normal(0,b.nullsd)
        boot.append(p)
    boot=np.array(boot)
    out.append(dict(level=lev,halfwidth=w,belt_plates=len(Bt),obs=obs,rot_null=round(nul,1),matched_pred=round(pred,1),
                    ratio_vs_matched=round(obs/pred,3),pred_sd=round(boot.std(),1),p_excess=round((np.sum(boot>=obs)+1)/(len(boot)+1),4),
                    p_deficit=round((np.sum(boot<=obs)+1)/(len(boot)+1),4),detectable95=round(np.percentile(boot,95)-boot.mean(),1),per_plate=fr))
O=pd.DataFrame(out); O.to_csv(f'{G}/results_matched.csv',index=False); print(O.drop(columns='per_plate').to_string())
for _,r in O.iterrows(): print(r.level,r.halfwidth,r.per_plate)
