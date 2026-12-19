# Plate-frame control: count candidates in a straight E-W chord |eta-c|<w (plate tangent coords) vs rotation null, for every plate.
# Tests whether an E-W chord at the belt's plate position is special in the plate/scan frame regardless of the sky.
import sys; sys.path.insert(0,'./work_belt/scripts')
from analyze_lib import *
rng=np.random.default_rng(7); NR=2000
plates=[l.split()[0] for l in open(f'{G}/queue_all.txt') if os.path.exists(f"{G}/work/{l.split()[0]}/COMPLETE")]
# belt chord offsets c for each belt plate (eta of belt at plate centre RA)
cs={}
for xe in plates:
    if xe not in B.index: continue
    ra0,de0,tm,exp=plate_info(xe)
    et=np.linspace(-1.5,1.5,3001); a,b=untan(np.zeros_like(et),et,ra0,de0); d,_=belt_offset(a,b,tm); cs[xe]=et[np.argmin(np.abs(d))]
print('belt chord eta offsets:',{k:round(v,3) for k,v in cs.items()})
rows=[]
for xe in plates:
    X,F,m=load_plate(xe); ra0,de0,tm,exp=plate_info(xe)
    xi,eta=tanp(X.ra.values,X.dec.values,ra0,de0); X['xi'],X['eta']=xi,eta; X=X[np.hypot(xi,eta)<RDISC].reset_index(drop=True)
    for lev in (False,True):
        C=X[select(X,lev)]
        for c in sorted(set(round(v,2) for v in cs.values())):
            for w in (0.05,):
                o=(np.abs(C.eta-c)<w).sum(); th=rng.uniform(np.radians(20),np.radians(340),NR)
                y2=np.outer(np.sin(th),C.xi.values)+np.outer(np.cos(th),C.eta.values); n=(np.abs(y2-c)<w).sum(1)
                rows.append(dict(plate=xe,level='strict' if lev else 'loose',c=c,obs=o,null=round(n.mean(),1),p_exc=round((np.sum(n>=o)+1)/(NR+1),3)))
R=pd.DataFrame(rows); R.to_csv(f'{G}/results_chord_control.csv',index=False); print(R.to_string())
