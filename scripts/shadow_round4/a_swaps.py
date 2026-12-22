from common import *
import sys,time
T0=time.time(); rows=[];glob=[]; RM,RGl=200000,20000
FULL=[('none',bins(0)),('90',bins(90)),('60',bins(60)),('45',bins(45)),('30 *',bins(30)),('20',bins(20)),('15',bins(15)),('30 shifted 15',bins(30,15)),('30 x Dec30',bins(30,0,30))]
CUT=[('none',bins(0)),('75',bins(75,100)),('50',bins(50,100)),('30',bins(30,100)),('25 *',bins(25,100)),('15',bins(15,100)),('25 shifted 12.5',bins(25,87.5)),('25 x Dec30',bins(25,100,30))]
fd=dense(); f1=f180()
for mode in ('in','out'):
    K=Kget(mode)
    l,g,st=pts(~MOV if mode=='out' else np.ones(len(MOV),bool)); n=np.diff(st).astype(float)
    own=K[np.arange(NP),np.arange(NP)].astype(float); chk=flags(l,g).sum(0); assert (own.sum(0)==chk).all(); 
    if mode=='in': print('own-plate sums',own.sum(0).astype(int))
    for samp,idx,BB in (('full',np.arange(NP),FULL),('region',np.flatnonzero(cut),CUT)):
        obs=own[idx].sum(0).astype(int)
        for k,(lab,b) in enumerate(BB):
            X=swaps(K,idx,idx,b[idx],RM,1000+k); p1=(1+(X<=obs).sum(0))/(RM+1)
            Xg=X[:RGl]; _,zo,pz,pm,mn=tests(obs,Xg)
            glob.append(dict(moved=mode,sample=samp,ra_bin=lab,strata=len(np.unique(b[idx])),min_marginal_p=p1.min(),alt_min=ALT[p1.argmin()],bonferroni18=min(1,18*p1.min()),p_global_maxz=pz,p_global_minp=pm,mc_se_minp=np.sqrt(pm*(1-pm)/RGl)))
            for a in range(NA): rows.append(dict(moved=mode,sample=samp,ra_bin=lab,alt_km=ALT[a],T=obs[a],swap_mean=X[:,a].mean(),ratio_to_swap_mean=obs[a]/X[:,a].mean(),ratio_to_swap_median=obs[a]/max(np.median(X[:,a]),1),ratio_uniform_dense=obs[a]/n[idx].sum()/fd[idx,a].mean(),ratio_uniform_180=obs[a]/n[idx].sum()/f1[idx,a].mean() if f1[idx,a].sum() else np.nan,p=p1[a],mc_se=np.sqrt(p1[a]/RM)))
    print(mode,round(time.time()-T0),'s',flush=True)
pd.DataFrame(rows).to_csv(W+'swaps_by_ra_bin.csv',index=False,float_format='%.5g'); G=pd.DataFrame(glob); G.to_csv(W+'global_p.csv',index=False,float_format='%.5g')
pd.set_option('display.width',250); print(G.round(4).to_string())
D=pd.DataFrame(rows); D=D[D.alt_km.isin([10000,15000,20200,25000,35786])]
print(D.pivot_table(index=['sample','ra_bin'],columns=['moved','alt_km'],values='p',sort=False).round(4).to_string())
print(D.pivot_table(index=['sample','ra_bin'],columns=['moved','alt_km'],values='ratio_to_swap_mean',sort=False).round(3).to_string())
print(D[D.ra_bin=='none'].round(3).to_string())
