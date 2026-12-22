"""Build one scratch copy of the public repo per list variant: only the input list (and the counts derived from it) differ, plus size assertions relaxed. usage: r1_variants.py a b c d"""
import sys,os,shutil,subprocess,re,json;sys.path.insert(0,'WORKDIR/scripts')
from lib import *
T=rows(); raw=pd.read_csv(REPO+'downloads/svo_full/vanish-bruehl26.csv'); C=pd.read_csv(REPO+'downloads/svo_full/vanish-bruehl26-controlsample.csv')
def sel(v):
    if v=='a': return np.ones(len(T),bool)
    if v=='b': return (T.name!='XE524').values
    mis=T.id.isin(set(pd.read_csv(B+'misplaced_rows.csv').list_row_id)).values
    return ~mis if v=='c' else ~mis&~T.moved.values
for v in sys.argv[1:]:
    D=W+f'runs/{v}/repo/'; shutil.rmtree(W+f'runs/{v}',ignore_errors=True); os.makedirs(D+'downloads/svo_transients'); os.makedirs(D+'downloads/svo_full')
    subprocess.run(f'git -C {REPO} archive HEAD scripts data results/hour_angle_check.csv results/shadow_recheck results/shadow_test.csv results/moving_stars results/belt/results_perplate.csv results/belt/plates.csv results/belt/plate_summary.csv results/belt/candidates.csv.gz | tar x -C {D}',shell=True,check=True)
    for f in os.listdir(REPO+'downloads'):
        if f not in('svo_full','svo_transients','svo_plates.csv','derived','dss'): os.symlink(REPO+'downloads/'+f,D+'downloads/'+f)
    k=sel(v); L=raw[k]; names=set(L.name); L.to_csv(D+'downloads/svo_full/vanish-bruehl26.csv',index=False); nc=[c for c in C.columns if 'name' in c.lower()][0]; C[C[nc].isin(names)].to_csv(D+'downloads/svo_full/vanish-bruehl26-controlsample.csv',index=False)
    keep=set(T.id[k]); n=T[k].groupby('name').size()
    for f in os.listdir(REPO+'downloads/svo_transients'):
        d=pd.read_csv(REPO+'downloads/svo_transients/'+f); d=d[d.id.isin(keep)]
        if len(d): d.to_csv(D+'downloads/svo_transients/'+f,index=False)
    q=pd.read_csv(D+'data/plate_times_corrected.csv',dtype=str,keep_default_na=False); q=q[q.plate.isin(names)]; q['n_transients']=n.reindex(q.plate).values; q.to_csv(D+'data/plate_times_corrected.csv',index=False)
    # assertions on list size only; the control draws stay the same for every plate that is kept
    f=D+'scripts/shadow_recheck/run_shadow_recheck.py'; s=open(f).read(); s=s.replace('assert len(T) == 107875 and len(C) == 63500 and T.name.nunique() == 635','assert len(T) > 0'); N=s.count('for n, r in P.iterrows():\n    x = rng'); assert N==1
    s=s.replace('for n, r in P.iterrows():\n    x = rng.uniform(-3, 3, 180); y = rng.uniform(-3, 3, 180); a, b','for n in sorted(H.index):\n    x = rng.uniform(-3, 3, 180); y = rng.uniform(-3, 3, 180)\n    if n not in P.index: continue\n    r = P.loc[n]; a, b').replace("CSV_SHA_CHECK",""); s=s.replace('if got != sha and not args.no_verify:','if False:'); open(f,'w').write(s)
    f=D+'scripts/06_shadow_test.py'
    print(v,'rows',len(L),'plates',len(names),flush=True)
