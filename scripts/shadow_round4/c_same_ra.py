from common import *
fd=dense(); f1=f180(); dR=np.abs((ra[:,None]-ra[None]+180)%360-180); dD=np.abs(de[:,None]-de[None]); rng=np.random.default_rng(6); R=40000; rows=[]
own_in=None
for mode in ('in','out'):
    K=Kget(mode); own=K[np.arange(NP),np.arange(NP)].astype(float); sel=~MOV if mode=='out' else np.ones(len(MOV),bool); n=np.bincount(Z['tp'][sel],minlength=NP).astype(float)
    for samp,S0 in (('full',np.ones(NP,bool)),('region',cut)):
        for a in (6,7,8,11):
            I1=np.flatnonzero((f1[:,a]>0)&S0); I=np.flatnonzero(((fd[:,a]>0)|(own[:,a]>0))&S0)
            old=(n[I1]*f1[I1,a]).sum(); act5=own[I1,a].sum(); act=own[I,a].sum()
            for w in ((8,12) if samp=='full' else (15,25,40)):
                for dl,D0 in (('all',np.ones(NP,bool)),('far only',(fd[:,6]==0)&(own[:,6]==0))):
                    ok=lambda i,x:np.flatnonzero((dR[i]<w)&D0&S0&((dD[i]<20) if samp=='region' else True))
                    t_old=sum(f1[i,a]*n[ok(i,0)].mean() for i in I1)
                    # exact: donor pattern placed at the umbra plate, counted in the umbra (keeps on-plate structure)
                    don=[ok(i,0) for i in I]; V=[K[d,i,a].astype(float) for d,i in zip(don,I)]; U=[n[d]*fd[i,a] for d,i in zip(don,I)]
                    mu=sum(v.mean() for v in V); muU=sum(u.mean() for u in U); T=np.zeros(R)
                    for v in V: T+=v[rng.integers(len(v),size=R)]
                    # 95% interval for the ratio: umbra plates resampled (with their donors)
                    e=np.array([v.mean() for v in V]); B=rng.integers(len(I),size=(R,len(I))); br=own[I,a][B].sum(1)/e[B].sum(1)
                    rows.append(dict(moved=mode,sample=samp,alt_km=ALT[a],ra_window=w,donors=dl,plates_f180=len(I1),plates_dense=len(I),sum_nf_old=old,actual_same_plates=act5,actual_all=act,ratio_published_method=old/t_old,ratio_kitty_fix=act5/t_old,
                      ratio_dense_uniform=act/muU,ratio_corrected=act/mu,ratio_to_median=act/np.median(T),lo95=np.percentile(br,2.5),hi95=np.percentile(br,97.5),null_lo=np.percentile(T/mu,2.5),null_hi=np.percentile(T/mu,97.5),p_deficit=(1+(T<=act).sum())/(R+1)))
D=pd.DataFrame(rows); D.to_csv(W+'same_ra.csv',index=False,float_format='%.5g'); pd.set_option('display.width',300); pd.set_option('display.max_columns',40); print(D.round(3).to_string())
i=[list(names).index(x) for x in ['XE369','XE415','XE422','XE472','XE532']]; K=Kget('in'); own=K[np.arange(NP),np.arange(NP)]
print('GEO plates with own shadowed transients or dense f>0:'); q=np.flatnonzero((fd[:,11]>0)|(own[:,11]>0)); print(pd.DataFrame(dict(p=names[q],f180=f1[q,11],fd=fd[q,11],Tsh=own[q,11],n=np.bincount(Z['tp'],minlength=NP)[q],cut=cut[q])).round(3).to_string())
print('sum f 180',f1[:,11].sum(),'dense',fd[:,11].sum(),'| 15000',f1[:,7].sum(),fd[:,7].sum())
