import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *
r=pd.read_pickle(W+'props.pkl'); q=pd.read_csv(W+'edgeq.csv').drop_duplicates('id'); A=pd.read_csv(W+'marks.csv.gz')
L=2.85*3600; r['cov']=r.cov0&~r.id.isin(q.id[q.covered==0])
un=set(sys.argv[1].split(',')) if len(sys.argv)>1 else set(); un={int(x) for x in un}; r.loc[r.id.isin(un),'cov']=False; r.to_pickle(W+'props.pkl')
o=A[['id','name','ra','dec']].merge(r[['id','dl','cov','bra','bde','bR']],on='id',how='left'); o['cov']=o['cov'].fillna(False).astype(bool)
mv=set(pd.read_csv('/home/claude/vasco/extra_plates/deliver/results/moving_stars/moved_stars.csv').id); mp=set(pd.read_csv('/home/claude/vasco/badplates/misplaced_rows.csv').list_row_id); sp=set(pd.read_csv('/home/claude/vasco/badplates/suspect_rows_no_star.csv').list_row_id)
o['excluded']=np.select([o.id.isin(mv),o.id.isin(mp),o.id.isin(sp)],['moved star','misplaced star','suspect'],''); o['copy2']=np.where(~o['cov'],'not covered',np.where(o.dl<1.5,'counterpart','no counterpart')); old=pd.read_csv('/home/claude/vasco/copies/tables/copy2_status.csv.gz',keep_default_na=False).set_index('id').copy2
c=o.excluded==''; print(pd.crosstab(old.reindex(o.id[c]).values,o.copy2[c].values)); print(o[c].copy2.value_counts().to_dict())
o=o.rename(columns=dict(dl='sep_arcsec',bra='copy2_ra',bde='copy2_dec',bR='copy2_R')); o.loc[o.copy2!='counterpart',['copy2_ra','copy2_dec','copy2_R']]=np.nan; T='/home/claude/vasco/copies/tables/'
o[['id','name','ra','dec','excluded','copy2','sep_arcsec','copy2_ra','copy2_dec','copy2_R']].to_csv(T+'copy2_status_v2.csv.gz',index=False,float_format='%.6f',compression=dict(method='gzip',mtime=0)); o[c].groupby(['name','copy2']).size().unstack(fill_value=0).to_csv(T+'per_plate_counts_v2.csv')
