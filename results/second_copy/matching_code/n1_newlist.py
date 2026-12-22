"""our own red list (extra_plates): marks table with clean flag + star flag (moving Gaia stars = positive control). -> work/new_marks.csv.gz, work/new_plates.csv"""
import sys;sys.path.insert(0,'/home/claude/vasco/extra_plates/prereg')
from cleanlib import *
R='/home/claude/vasco/extra_plates/'; L=pd.read_csv(R+'tables/plate_list.csv').set_index('plate'); C=pd.read_csv(R+'deliver/results/extra_plates/plate_counts.csv'); C=C[(C.set=='new red')&C.ok&(C.de0>-19.8)]; o=[]
for r in C.itertuples():
    X,J=load_new(R+'blind_counts/raw',r.plate); f=[q for q in (R+f'blind_counts/hpm/{r.plate}_hpm.tsv',R+f'blind_counts/hpm_all/{r.plate}_hpm.tsv') if os.path.exists(q)][0]; H=read_hpm(f); X=X.reset_index(drop=True)
    k,_=clean(X,H,int(r.t_start_ut[:4]),snr=30); k15,_=clean(X,H,int(r.t_start_ut[:4]),snr=15); X['clean30']=X.index.isin(k.index); X['clean15']=X.index.isin(k15.index)
    dt=int(r.t_start_ut[:4])-2016; de=H[:,1]+H[:,3]*dt/3.6e6; ra=H[:,0]+H[:,2]*dt/3.6e6/np.cos(np.radians(H[:,1])); X['star']=np.degrees(cKDTree(uv(ra,de)).query(uv(X.ra.values,X.dec.values))[0])*3600<3; X['name']=r.plate; assert X.clean30.sum()==r.n30; o.append(X)
X=pd.concat(o,ignore_index=True); X['id']=X.name+'_'+X.index.astype(str); W='/home/claude/vasco/copies/work/'; X.drop(columns=['ir']).to_csv(W+'new_marks.csv.gz',index=False)
C.set_index('plate')[['ra0','de0','t_start_ut']].join(L.poss.rename('E')).to_csv(W+'new_plates.csv'); print(len(C),len(X),X[['clean30','clean15','star']].sum().to_dict())
