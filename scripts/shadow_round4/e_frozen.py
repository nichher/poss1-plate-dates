"""Frozen new-plate test: size under RA-structured null counts taken from the OLD public list, and the frozen statistic applied to the old list. Reads no new-plate count."""
import sys; sys.path.insert(0,'prereg/extra_plates/prereg')
from common import *; import shadowstat as ss
D=W+'frozen_copy/'; E=pd.read_csv(D+'new_E_sample.csv',index_col=0); OO=pd.read_csv(D+'O_sample.csv',index_col=0); Ff=pd.read_csv(D+'f_disc.csv').set_index('plate')
n=np.bincount(Z['tp'],minlength=NP).astype(float); f1=f180(); fd=dense(); far=fd[:,6]==0
gl=pd.read_csv(REPO+'downloads/derived/plates_full.csv').set_index('plate').vi_GLAT.reindex(names).values
rng=np.random.default_rng(8); rows=[]; NS=2000
def setup(Sx,h): f=Ff[f'f{h}'].reindex(Sx.index).values; st=Sx.rab.values; cv=np.c_[Sx.glat.abs(),Sx.row]; return f,st,cv
def run(Sx,h,donf,lab,d=0.,NS=NS,pure=1.):
    f,st,cv=setup(Sx,h); P=ss.perms(st,999,5); X=ss.design(st,cv); H_=X@np.linalg.pinv(X); rf=f-H_@f; ps=[];g=[]
    dons=[donf(r) for r in Sx.itertuples()]
    for _ in range(NS):
        y=np.array([n[q[rng.integers(len(q))]] for q in dons]); y=rng.binomial(y.astype(int),1-d*pure*f).astype(float)
        ly=np.log1p(y); ry=ly-H_@ly; gg=(rf@ry)/(rf@rf); nul=(ry[P]@rf)/(rf@rf); ps.append((1+(nul<=gg).sum())/1000); g.append(gg)
    ps=np.array(ps); g=np.array(g); rows.append(dict(sample=lab[0],donors=lab[1],alt=h,deficit=d,P_p05=(ps<.05).mean(),P_p01=(ps<.01).mean(),median_ratio=np.exp(np.median(g)),sd_ln_ratio=g.std(),P_excess05=(ps>.95).mean()))
dr=lambda r:np.abs((ra-r.ra0+180)%360-180); db=lambda r:np.abs(np.abs(gl)-abs(r.glat))
def pick(*tests):
    def f(r):
        for t in tests:
            q=np.flatnonzero(far&t(r))
            if len(q)>=6: return q
        raise SystemExit('few donors %s'%r.Index)
    return f
D1=pick(lambda r:dr(r)<=10); D2=pick(lambda r:(dr(r)<=10)&(db(r)<=15),lambda r:(dr(r)<=15)&(db(r)<=25),lambda r:dr(r)<=15); D3=pick(lambda r:(dr(r)<=10)&(de<20),lambda r:(dr(r)<=15)&(de<30)); D0=lambda r:np.flatnonzero(far)
if __name__=='__main__':
    for h in (10000,15000,20200,35786):
        for lab,d_ in (('any far plate (no RA structure)',D0),('within 10 deg RA',D1),('10 deg RA and similar |b|',D2),('10 deg RA, Dec<20',D3)): run(E,h,d_,('new E',lab))
    for lab,d_ in (('any far plate (no RA structure)',D0),('within 10 deg RA',D1)): run(OO,15000,d_,('O region',lab))
    for d in (.4,): 
        for p in (1.,.7): run(E,15000,D1,('new E','within 10 deg RA'),d,1000,p); run(OO,15000,D1,('O region','within 10 deg RA'),d,1000,p)
    T=pd.DataFrame(rows); T.to_csv(W+'frozen_test_size.csv',index=False,float_format='%.4g'); pd.set_option('display.width',220); print(T.round(3).to_string())
    f,st,cv=setup(E,15000); X=ss.design(st,cv); rf=f-X@np.linalg.pinv(X)@f; print('leverage share by RA bin',pd.Series(rf**2/(rf@rf)).groupby(st).sum().round(3).to_dict()); w=rf/(rf@rf); print('effective umbra info: sum rf^2 %.2f'%(rf@rf))
    # expected bias from the old list's RA profile alone (medians of far plates within 5 deg)
    print('f=1 vs linear log: true 40%% deficit at f=.5 -> ln ratio %.3f, linear %.3f'%(np.log(1-.2),.5*np.log(.6)))
    out=[]
    for mode in ('in','out'):
        sel=~MOV if mode=='out' else np.ones(len(MOV),bool); m=np.bincount(Z['tp'][sel],minlength=NP).astype(float)
        for samp,S0,BB in (('full',np.ones(NP,bool),{'none':bins(0),'60':bins(60),'30':bins(30),'20':bins(20),'30 shifted 15':bins(30,15)}),('region',cut,{'none':bins(0),'50':bins(50,100),'25':bins(25,100),'15':bins(15,100),'25 shifted 12.5':bins(25,87.5)})):
            I=np.flatnonzero(S0)
            for bl,b in BB.items():
                for a in (6,7,8,11):
                    cvv=np.c_[np.abs(gl[I]),de[I]]; P=ss.perms(b[I],19999,1); g,p,r,_=ss.stat(m[I],fd[I,a],b[I],cvv,P); B=[]
                    for _ in range(500):
                        i=np.concatenate([rng.choice(np.flatnonzero(b[I]==u),(b[I]==u).sum()) for u in np.unique(b[I])]); 
                        if fd[I[i],a].var()>0: B.append(ss.stat(m[I[i]],fd[I[i],a],b[I[i]],cvv[i],np.arange(len(i))[None])[2])
                    out.append(dict(moved=mode,sample=samp,ra_bin=bl,alt=ALT[a],ratio=r,lo95=np.percentile(B,2.5),hi95=np.percentile(B,97.5),p=p))
    U=pd.DataFrame(out); U.to_csv(W+'frozen_statistic_on_old_list.csv',index=False,float_format='%.4g'); print(U.round(3).to_string())
