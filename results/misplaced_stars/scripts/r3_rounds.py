"""Round 3 cells and round 4 scripts for one variant. Code from the committed notebook and DATA/vasco/round4/scripts, unchanged except paths, number of plates and list-size assertions. r3_rounds.py a|b|c|d"""
import json,os,sys,subprocess,shutil,numpy as np,pandas as pd,time
v=sys.argv[1]; B='WORKDIR/work/runs/'+v+'/'; R=B+'repo/'; W=B+'r3/'; W4=B+'r4/'; OLD='DATA/vasco/round4/'; os.makedirs(W+'scripts',exist_ok=True); os.makedirs(W+'dl',exist_ok=True); os.makedirs(W4+'scripts',exist_ok=True)
NP=pd.read_csv(R+'data/plate_times_corrected.csv').plate.nunique(); N=len(pd.read_csv(R+'downloads/svo_full/vanish-bruehl26.csv'))
if not os.path.exists(W+'dl/VASCO-ML'): os.symlink('DATA/vasco/round3/dl/VASCO-ML',W+'dl/VASCO-ML')
if not os.path.exists(W+'dl/usnob'): os.symlink('DATA/vasco/round3/dl/usnob',W+'dl/usnob')
n=json.load(open('REPO/scripts/shadow_round3/vasco_round3.ipynb'))['cells']
def run(f,log,cwd=None,*a):
    t=time.time(); r=subprocess.run(['nice','-n','5',sys.executable,f,*a],capture_output=True,text=True,cwd=cwd); open(log,'w').write(r.stdout+'\n'+r.stderr); print(v,os.path.basename(f),'exit',r.returncode,round(time.time()-t),'s',r.stderr.strip()[-250:] if r.returncode else '',flush=True)
for k in (5,9,11,13,15,17,19,23):
    s=''.join(n[k]['source']).replace('BASE_DIR/',W).replace('REPO_DIR/',R).replace('NP=635',f'NP={NP}').replace('np.arange(635','np.arange(%d'%NP)
    f=W+f'cell{k}.py'; open(f,'w').write(s); run(f,W+f'cell{k}.log')
for f in os.listdir(OLD+'scripts'):
    if f.endswith('.py'):
        s=open(OLD+'scripts/'+f).read()
        if f=='common.py':
            import re
            a=s.index("W3="); l=s[a:].split('\n')[0]; s=s.replace(l,f"W3={W!r}; W={W4!r}; REPO={R!r}"); s=s.replace('NP=635',f'NP={NP}').replace('; assert MOV.sum()==2695','')
        open(W4+'scripts/'+f,'w').write(s)
    elif f=='kmat.so': shutil.copy(OLD+'scripts/'+f,W4+'scripts/')
if not os.path.exists(W4+'frozen_copy'): os.symlink(OLD+'frozen_copy',W4+'frozen_copy')
for f in ('a_swaps','c_same_ra','d_misc'): run(W4+f'scripts/{f}.py',W4+f+'.log',W4)
for f in os.listdir(W4):
    if f.startswith('K_'): os.remove(W4+f)
