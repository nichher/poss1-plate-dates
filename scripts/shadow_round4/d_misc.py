from common import *
from scipy import stats
rng=np.random.default_rng(11); f=f180(); fd=dense(); K=Kget('in'); own=K[np.arange(NP),np.arange(NP)].astype(float); n=np.bincount(Z['tp'],minlength=NP).astype(float); fg=f[:,11]; um=fg>0
P=lambda *a:print(*a,flush=True)
P('## 1 bootstrap: cap, weights, FPR')
def boot(Wt,nn,ts):
    bC=Wt@fg/NP; D=bC[:,None]-(Wt@ts.T)/(Wt@nn.T); sd=D.std(0); fT=ts.sum(1)/nn.sum(1); return (fg.mean()-fT)/sd,(D<=0).mean(0),ts.sum(1)/nn.sum(1)/fg.mean()
pool=n[~um]; W0=[rng.multinomial(NP,np.ones(NP)/NP,1000).astype(float) for _ in range(12)]
P('cap: all shadowed removed, z =',[round(float(boot(w,np.where(um,n-own[:,11],n)[None],np.zeros((1,NP)))[0][0]),2) for w in W0[:6]],' sqrt((sum f)^2/sum f^2) = %.2f'%np.sqrt(fg.sum()**2/(fg**2).sum()),' effective umbra plates %.2f'%(fg.sum()**2/(fg**2).sum()))
w=W0[0]; bC=w@fg/NP; P('share of var(bootstrap control fraction) from the 5 umbra plates: by construction all, f=0 elsewhere. cv %.3f'%(bC.std()/bC.mean()))
SS=2000
def sim(d,draw): nn=draw(SS); ts=rng.binomial(nn.astype(int),fg); k=rng.binomial(ts,1-d); return (nn-ts+k).astype(float),k.astype(float)
iid=lambda s:rng.choice(pool,(s,NP))
fpr=[]; mx=[]
for w in W0:
    nn,ts=sim(0,iid); z,p,r=boot(w,nn,ts); fpr.append([(z>1.645).mean(),(p<.05).mean()]); mx.append(z.max())
P('FPR z>1.645 for 12 independent weight sets/survey sets: mean %.3f sd %.4f (binomial se %.4f); percentile bootstrap p<.05 FPR %.3f; largest z in 24,000 null surveys %.2f'%(np.mean(fpr,0)[0],np.std(fpr,0)[0],np.sqrt(.15*.85/2000),np.mean(fpr,0)[1],max(mx)))
nn,ts=sim(0,iid); P('same surveys, 12 weight sets: sd of FPR',np.std([(boot(w,nn,ts)[0]>1.645).mean() for w in W0]).round(4))
P('## 2 RA-aware null for section A (donors within +-10 deg RA, no umbra >=10,000 km)')
dR=np.abs((ra[:,None]-ra[None]+180)%360-180); far=(fd[:,6]==0)&(own[:,6]==0); don=[np.flatnonzero(far&(dR[i]<=10)) for i in range(NP)]
def raw_(s): return np.stack([n[d[rng.integers(len(d),size=s)]] for d in don],1)
obsr=own[:,11].sum()/n.sum()/fg.mean(); rowsA=[]
for lab,dr in (('iid (published)',iid),('RA-matched',raw_)):
    for d in (0,.2,.4,.6):
        N=20000; q=[]
        for _ in range(N//SS):
            nn,ts=sim(d,dr); z,p,r=boot(W0[0],nn,ts); zP=(fg.mean()-ts.sum(1)/nn.sum(1))/np.sqrt(np.maximum(ts.sum(1),1)/nn.sum(1)**2+fg.sum()*180/(NP*180.)**2); q.append(np.c_[r,zP,z,p])
        q=np.concatenate(q); 
        if d==0: crit=np.quantile(q[:,0],.05); r0=q[:,0]
        k=stats.gaussian_kde(q[:,0])(obsr)[0]
        if d==0:k0=k
        rowsA.append(dict(null=lab,deficit=d,median_ratio=np.median(q[:,0]),P_ratio_le_obs=(q[:,0]<=obsr).mean(),density_LR_vs_null=k/k0,P_poisson_z3=(q[:,1]>3).mean(),P_poisson_z76=(q[:,1]>7.6).mean(),P_boot_z1645=(q[:,2]>1.645).mean(),P_pboot05=(q[:,3]<.05).mean(),power_size_correct=(q[:,0]<=crit).mean()))
A=pd.DataFrame(rowsA); A.to_csv(W+'power_ra_matched.csv',index=False,float_format='%.4g'); pd.set_option('display.width',250); pd.set_option('display.max_columns',30); P(A.round(3).to_string())
P('## 3 RA strip'); ff=f[:,6]==0; s=(ra>38)&(ra<60); a=[(s&ff).sum(),(s&ff&(n<=15)).sum(),(~s&ff).sum(),(~s&ff&(n<=15)).sum()]
P(a,'fisher',stats.fisher_exact([[a[1],a[0]-a[1]],[a[3],a[2]-a[3]]])[1],'medians',np.median(n[s&ff]),np.median(n[~s&ff]))
b=pd.read_csv(REPO+'downloads/derived/plates_full.csv').set_index('plate').vi_GLAT.reindex(names).values
B=pd.DataFrame(dict(ra=(ra//20*20).astype(int),n=n,b=np.abs(b))) [ff]; G=B.groupby('ra').agg(plates=('n','size'),median=('n','median'),med_abs_b=('b','median')); P(G.T.round(0).to_string())
hb=ff&(np.abs(b)>25); B=pd.DataFrame(dict(ra=(ra//20*20).astype(int),n=n))[hb]; P('only |b|>25:',B.groupby('ra').n.agg(['size','median']).T.to_string())
P('cut median count %.0f mean %.0f; full list %.0f; outside cut %.0f; non-umbra cut plates %.0f'%(np.median(n[cut]),n[cut].mean(),np.median(n),np.median(n[~cut]),np.median(n[cut&(f[:,7]==0)])))
P('count spread: sd of ln(1+n): all %.2f; after 20-deg RA bins %.2f; region %.2f, after 25-deg bins %.2f'%tuple([np.log1p(n).std(),(np.log1p(n)-pd.Series(np.log1p(n)).groupby(ra//20).transform('mean')).std(),np.log1p(n[cut]).std(),(np.log1p(n[cut])-pd.Series(np.log1p(n[cut])).groupby(bins(25,100)[cut]).transform('mean')).std()]))
P('## 4 max-z mechanics'); 
for lab,idx in (('full',np.arange(NP)),('region',np.flatnonzero(cut))):
    X=swaps(K,idx,idx,np.zeros(len(idx)),100000,5).astype(float); mu,sd=X.mean(0),X.std(0); zn=(mu-X)/sd; obs=own[idx].sum(0); zo=(mu-obs)/sd
    P(lab); P(pd.DataFrame(dict(alt=ALT,obs=obs,mu=mu,sd=sd,z_max_possible=mu/sd,skew=stats.skew(X),z_obs=zo,p=(1+(X<=obs).sum(0))/100001,z_at_p05=np.quantile(zn,.95,0),z_at_p002=np.quantile(zn,.998,0),share_of_null_max=np.bincount(zn.argmax(1),minlength=NA)/1e5)).round(3).to_string(index=False))
    P('95%% point of null max-z %.2f; observed max %.2f'%(np.quantile(zn.max(1),.95),zo.max()))
P('plate with most transients',names[n.argmax()],n.max(),'in region?',cut[n.argmax()],'region max',n[cut].max())
pp=np.array([(1+np.random.default_rng(i).binomial(2000,.0018))/2001 for i in range(4000)]); P('2,000-swap estimates of p=0.0018: 5-95%%',np.quantile(pp,[.05,.95]).round(4))
P('## 5 nested umbrae: control points inside at h and outside at next lower altitude'); u=flags(Z['ul'],Z['up']).astype(bool); P([(int(ALT[a+1]),int((u[:,a+1]&~u[:,a]).sum()),int(u[:,a+1].sum())) for a in range(NA-1)])
P('## 6 region: plates touched vs centred'); ct=(Z['tra']>100)&(Z['tra']<250)&(Z['tde']>3); cu=(Z['ura']>100)&(Z['ura']<250)&(Z['ude']>3); tf=flags(Z['tl'],Z['tp'])
for a in (6,7,8,11): P(ALT[a],'transients-in-region ratio %.3f (T %d) | plate-centred ratio %.3f (T %d)'%(tf[ct,a].mean()/u[cu,a].mean(),tf[ct,a].sum(),own[cut,a].sum()/n[cut].sum()/f[cut,a].mean(),own[cut,a].sum()))
P('## 7 fake shadows'); FK=pd.read_csv(W3+'B_fake_shadows.csv'); q=FK[FK['sample']=='cut'].set_index('dRA'); P('r15 below true (%.3f):'%q.r15[0],q.r15[q.r15<q.r15[0]].round(3).to_dict(),'| r20 below true (%.3f):'%q.r20[0],q.r20[q.r20<q.r20[0]].round(3).to_dict()); P('-5..-50 r15',q.r15[-50:-5].round(2).tolist())
P('## 8 geometry variants and thresholds, region')
idx=np.flatnonzero(cut); J=np.arange(len(idx)); l,g,st=pts(np.ones(len(MOV),bool)); rr=[]
for t0 in ('t_repo','t_old'):
    for ep in ('mid','start'):
        O2,S2=np.ascontiguousarray(Z[f'{t0}_{ep}_O']),np.ascontiguousarray(Z[f'{t0}_{ep}_S']); K2=kmat(l,st,idx,NP,F,O2,S2); ob=K2[idx,J].astype(int).sum(0)
        for lab,b_ in (('none',bins(0)),('25',bins(25,100))): X=swaps(K2,J,idx,b_[idx],20000,3); p1,_,pz,pm,mn=tests(ob,X); rr.append(dict(times=t0,epoch=ep,ra_bin=lab,p15000=p1[7],pGEO=p1[11],maxz=pz,minp=pm))
R_=pd.DataFrame(rr); R_.to_csv(W+'region_time_variants.csv',index=False,float_format='%.4g'); P(R_.round(4).to_string())
TH=[0,.2,.3,.4,.5,.6,.7,.8]; rt=[]
for lab,b_ in (('none',bins(0)),('25',bins(25,100))):
    for mode in('in','out'):
        obsA=[];XA=[]
        for t in TH:
            sel=(Z['prob']>=t)&((~MOV) if mode=='out' else True); l2,g2,s2=pts(sel); K2=kmat(l2,s2,idx); obsA.append(K2[idx,J].astype(int).sum(0)); XA.append(swaps(K2,J,idx,b_[idx],10000,3))  # same seed = same swaps
        o=np.concatenate(obsA); X=np.concatenate(XA,1); mu,sd=X.mean(0),X.std(0); ok=sd>0; zz=((mu-o)[ok]/sd[ok]).max(); pz=(1+(((mu-X)[:,ok]/sd[ok]).max(1)>=zz).sum())/10001
        mn=np.ones(10001)
        for a in range(X.shape[1]): v=np.r_[o[a],X[:,a]]; c=np.cumsum(np.bincount(v)); mn=np.minimum(mn,c[v]/10001)
        rt.append(dict(ra_bin=lab,moved=mode,maxz_8x18=pz,minp_8x18=(mn<=mn[0]+1e-12).mean()))
R_=pd.DataFrame(rt); R_.to_csv(W+'region_thresholds_global.csv',index=False,float_format='%.4g'); P(R_.round(4).to_string())
