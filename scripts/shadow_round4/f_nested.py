from common import *
# large-swap global p, and the observed global statistics ranked among RA-matched null surveys (outer level of a nested test)
rows=[]
for mode in ('in','out'):
    K=Kget(mode); own=K[np.arange(NP),np.arange(NP)].astype(int)
    for samp,idx,bb in (('full',np.arange(NP),(('none',bins(0)),('30',bins(30)))),('region',np.flatnonzero(cut),(('none',bins(0)),('25',bins(25,100))))):
        obs=own[idx].sum(0); ref={k:np.load(W+f'null_{samp}_{k}.npy') for k in ('N1','N2') if os.path.exists(W+f'null_{samp}_{k}.npy')}
        for q,(lab,b) in enumerate(bb):
            X=swaps(K,idx,idx,b[idx],200000,99); p1,zo,pz,pm,mn=tests(obs,X); r=dict(moved=mode,sample=samp,swaps=lab,p15000=p1[7],maxz=pz,minp=pm,min_marginal=mn,bonferroni=min(1,18*mn),eff_trials=np.log(1-pm)/np.log(1-mn) if pm<1 else np.nan)
            for k,A in ref.items(): r[f'maxz_vs_{k}']=(1+(A[:,4*q]<=pz).sum())/(len(A)+1); r[f'minp_vs_{k}']=(1+(A[:,4*q+1]<=pm).sum())/(len(A)+1)
            rows.append(r)
D=pd.DataFrame(rows); D.to_csv(W+'global_p_nested.csv',index=False,float_format='%.5g'); pd.set_option('display.width',250); pd.set_option('display.max_columns',30); print(D.round(4).to_string())
