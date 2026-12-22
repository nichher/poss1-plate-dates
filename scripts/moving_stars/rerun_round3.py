#!/usr/bin/env python3
"""Post hoc: rerun round-3 shadow and nuclear cells with and without the moved stars. Runs the committed notebook cells, only filtering the transient table.
Usage: rerun_round3.py REPO VASCO_ML_DIR MOVED.csv OUTDIR old|new"""
import json,os,sys,subprocess,shutil
R,V,MV,OUT,MODE=sys.argv[1:6]; R=os.path.abspath(R)+'/'; W=os.path.abspath(OUT)+f'/{MODE}/'; os.makedirs(W+'scripts',exist_ok=True); os.makedirs(W+'dl',exist_ok=True)
if not os.path.exists(W+'dl/VASCO-ML'): os.symlink(os.path.abspath(V),W+'dl/VASCO-ML')
n=json.load(open(R+'scripts/shadow_round3/vasco_round3.ipynb'))['cells']
flt=f"\nT=T[~T.id.isin(set(pd.read_csv({os.path.abspath(MV)!r}).id))].reset_index(drop=True); print('transients kept',len(T))\n" if MODE=='new' else "\n"
rd="T.columns=[c.lstrip('#') for c in T.columns]"
for k in (5,9,15,17,19):
    s=''.join(n[k]['source']).replace('BASE_DIR/',W).replace('REPO_DIR/',R)
    if k==5: assert 'exec(pre)' in s; s=s.replace('exec(pre)','exec(pre)'+flt)
    if k in(17,19): assert rd in s; s=s.replace(rd,rd+flt,1)
    f=W+f'cell{k}.py'; open(f,'w').write(s); r=subprocess.run(['nice','-n','5',sys.executable,'-I',f],capture_output=True,text=True); open(W+f'cell{k}.log','w').write(r.stdout+'\n'+r.stderr); print(MODE,'cell',k,'exit',r.returncode,r.stderr.strip()[-300:] if r.returncode else '',flush=True)
    if k==5 and not os.path.exists(W+'scripts/shadow.so'): subprocess.run(['gcc','-O3','-shared','-fPIC','-o',W+'scripts/shadow.so',W+'scripts/shadow.c','-lm'],check=True)
