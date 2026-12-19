# Broad (+-0.5 deg) band: belt-plate obs/rotation ratio vs the same straight plate-frame chord (signed eta offset c) on the 5 control plates.
import sys; sys.path.insert(0,'./work_belt/scripts')
from analyze_lib import *
rng=np.random.default_rng(3); NR=1000; W=0.5
Q=[l.split()[0] for l in open(f'{G}/queue_all.txt') if os.path.exists(f'{G}/work/{l.split()[0]}/COMPLETE')]; ctrl=[x for x in Q if x not in B.index]; belt=[x for x in Q if x in B.index]
cs={}
for xe in belt:
    ra0,de0,tm,exp=plate_info(xe); et=np.linspace(-1.5,1.5,3001); a,b=untan(np.zeros_like(et),et,ra0,de0); d,_=belt_offset(a,b,tm); cs[xe]=et[np.argmin(np.abs(d))]
def load(xe):
    X,F,m=load_plate(xe); ra0,de0,tm,exp=plate_info(xe); xi,eta=tanp(X.ra.values,X.dec.values,ra0,de0); X['xi'],X['eta']=xi,eta
    return X[np.hypot(xi,eta)<RDISC].reset_index(drop=True)
D={x:load(x) for x in belt+ctrl}
rows=[]
for lev in ['strict','vasco','vasco_blue']:
    for xe in belt:
        c=cs[xe]; tot_o=0; tot_n=0
        for k in [xe]+ctrl:
            X=D[k]
            if lev=='vasco_blue' and not np.isfinite(X.sb[(X.sg>5)&(X.sp>5)]).all(): continue
            if lev=='vasco' and not np.isfinite(X.sw).all(): continue
            C=X[select(X,lev)]; th=rng.uniform(np.radians(20),np.radians(340),NR)
            y2=np.outer(np.sin(th),C.xi.values)+np.outer(np.cos(th),C.eta.values)
            o=(np.abs(C.eta-c)<W).sum(); n=(np.abs(y2-c)<W).sum(1).mean()
            if k==xe: bo,bn=o,n
            else: tot_o+=o; tot_n+=n
        rows.append(dict(level=lev,plate=xe,c=round(c,2),belt_obs=int(bo),belt_rot=round(bn,1),belt_ratio=round(bo/bn,3),ctrl_ratio_same_chord=round(tot_o/tot_n,3) if tot_n else np.nan,matched_pred=round(bn*tot_o/tot_n,1) if tot_n else np.nan))
R=pd.DataFrame(rows); print(R.to_string())
S=R.groupby('level').agg(obs=('belt_obs','sum'),rot=('belt_rot','sum'),pred=('matched_pred','sum')); S['ratio_vs_matched']=(S.obs/S.pred).round(3); print(S)
R.to_csv(f'{G}/results_broad_control.csv',index=False)
