import pickle, numpy as np, pandas as pd, glob, sys
out=[]; loo_rows=[]; pp_rows=[]
for fn in sorted(glob.glob('res_*.pkl')):
    var=fn[4:-4]; d=pickle.load(open(fn,'rb')); names=d['names']
    for hyp,r in d['res'].items():
        obs=r['obs']; cand=r['cand']; N=r['nullc']; nT=r['nT']; ctrl=r['ctrl']
        tot=obs.sum(); nulltot=N.sum(0); reps=N.shape[1]
        # plates with observed but not in cand impossible (cand includes obs>0)
        p_def=(1+(nulltot<=tot).sum())/(reps+1); p_two=min(1,2*min(p_def,(1+(nulltot>=tot).sum())/(reps+1)))
        ctrl_exp=(ctrl*nT).sum()
        sh=r['shiftc'].sum(0); p_sh=(1+(sh<=tot).sum())/(len(sh)+1)
        # per-plate-fraction control-based expectation with variance (binomial per plate on ctrl frac, n=100 ctrl): approximate by plate-level
        out.append(dict(variant=var,times=hyp,obs=tot,rot_null_mean=nulltot.mean(),rot_null_sd=nulltot.std(),obs_over_rotnull=tot/nulltot.mean(),p_deficit_rot=p_def,p_two_rot=p_two,
            ctrl_expect=ctrl_exp,obs_over_ctrl=tot/ctrl_exp if ctrl_exp else np.nan,dayshift_null_mean=sh.mean(),dayshift_null_sd=sh.std(),p_deficit_dayshift=p_sh,n_cand=len(cand)))
        # per plate
        for j,i in enumerate(cand):
            pp_rows.append(dict(variant=var,times=hyp,plate=names[i],nT=nT[i],obs=obs[i],null_mean=N[j].mean(),null_sd=N[j].std(),z=(obs[i]-N[j].mean())/max(N[j].std(),1e-9),p_def=(1+(N[j]<=obs[i]).sum())/(reps+1),ctrl_exp=ctrl[i]*nT[i]))
        # LOO
        for j,i in enumerate(cand):
            if obs[i]==0 and N[j].mean()<0.5: continue
            nt=nulltot-N[j]; o=tot-obs[i]
            loo_rows.append(dict(variant=var,times=hyp,dropped=names[i],obs=o,null_mean=nt.mean(),null_sd=nt.std(),ratio=o/nt.mean(),p_def=(1+(nt<=o).sum())/(reps+1),ctrl_exp=ctrl_exp-ctrl[i]*nT[i]))
        # drop-two (XE415+XE475) and drop-top
O=pd.DataFrame(out); L=pd.DataFrame(loo_rows); P=pd.DataFrame(pp_rows)
O.to_csv('summary.csv',index=False); L.to_csv('loo.csv',index=False); P.to_csv('perplate.csv',index=False)
pd.set_option('display.width',250); pd.set_option('display.max_columns',30); pd.set_option('display.max_rows',300)
print(O.round(3).to_string())
