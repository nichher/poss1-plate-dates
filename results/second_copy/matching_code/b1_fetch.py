"""B catalogue (SuperCOSMOS POSS-I E) for one plate. usage: b1_fetch.py PLATE full|near
full: all detections on the plate -> work/Bfull/PLATE.npz ; near: only detections within 80 arcsec of list marks -> work/Bnear/PLATE.npz (+ n, density)"""
import sys,os,io,gzip,time,json,warnings;warnings.filterwarnings('ignore')
sys.path.insert(0,'/home/claude/vasco/copies/scripts')
import sss,numpy as np,pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
W='/home/claude/vasco/copies/work/'
P=pd.read_csv('/home/claude/vasco/plates.csv').set_index('name'); M=pd.read_csv('/home/claude/vasco/plates_matched.csv',skipinitialspace=True).set_index('name')
def untan(x,y,ra0,de0):
    x,y=np.radians(x),np.radians(y);d0=np.radians(de0);den=np.cos(d0)-y*np.sin(d0)
    return (ra0+np.degrees(np.arctan2(x,den)))%360,np.degrees(np.arctan2(np.sin(d0)+y*np.cos(d0),np.hypot(x,den)))
def xyz(ra,de): r,d=np.radians(ra),np.radians(de); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
COL=['RA','DEC','R_1','AREA','A_I','B_I','CLASS','N_0_1','BLEND','QUALITY']
def plate(name,ext=None):
    ra0,de0,E=P.ra0[name],P.de0[name],int(M.POSS[name]); out=[];nb=0;other={}
    for i in (-1,0,1):
        for j in (-1,0,1):
            r,d=untan(i*2.15,j*2.15,ra0,de0); 
            try: b=sss.cat(float(r),float(d),132,de0>2.6)
            except RuntimeError as e:
                if 'No objects' in str(e): print(name,'box',i,j,'not on scan B',flush=True); continue
                raise
            b=b[1]; nb+=len(b)
            t=fits.open(io.BytesIO(gzip.decompress(b)))[1].data; k=np.asarray(t['FIELD'])==E
            for f in np.unique(np.asarray(t['FIELD'])): other[int(f)]=other.get(int(f),0)+int((t['FIELD']==f).sum())
            if ext is not None and len(ext):
                q=np.c_[np.asarray(t['RA'],float),np.asarray(t['DEC'],float)]; s=2*np.sin(np.radians(12/3600)/2); near=np.zeros(len(q),bool); X=xyz(*q.T)
                for sh in (0,45): near|=cKDTree(xyz(ext[:,0]+sh/3600/np.cos(np.radians(ext[:,1])),ext[:,1])).query(X,distance_upper_bound=s)[0]<np.inf
                EX.append(np.c_[q[near],np.stack([np.asarray(t[c],float)[near] for c in ('R_1','AREA','CLASS','BLEND','QUALITY','FIELD')],1)])
            NT[0]+=int(k.sum())
            if MARK: k=k&(MARK[0].query(xyz(np.asarray(t['RA'],float),np.asarray(t['DEC'],float)),distance_upper_bound=2*np.sin(np.radians(80/3600)/2))[0]<np.inf)
            out.append(np.stack([np.asarray(t[c],float)[k] for c in COL],1)); del t,b; time.sleep(.5)
    a=np.concatenate(out); _,u=np.unique(np.round(a[:,:2]*3.6e5).astype(np.int64)@np.array([1,200000000])+0*0,return_index=True); a=a[u]
    return a,E,nb,other
EX=[];NT=[0];MARK=[]
if __name__=='__main__':
    n,mode=sys.argv[1:3]; o=f'{W}B{mode}/{n}.npz'; os.makedirs(os.path.dirname(o),exist_ok=True)
    if os.path.exists(o): sys.exit()
    t=time.time(); ext=None
    if mode=='near':
        g=pd.read_csv(W+'ext/primary_plate_flags.csv.gz',usecols=['src_id','det_plate']); c=pd.read_csv(W+'ext/stage_S0.csv.gz',usecols=['src_id','ra','dec']); ext=c[c.src_id.isin(g.src_id[g.det_plate==n])][['ra','dec']].values
        O=pd.read_csv(W+'marks.csv.gz'); O=O[O.name==n]; MARK.append(cKDTree(xyz(O.ra.values,O.dec.values)))
    a,E,nb,oth=plate(n,ext)
    if ext is not None and len(EX):
        z=np.concatenate(EX); z=z[np.unique(np.round(z[:,[0,1,7]]*3.6e5).astype(np.int64),axis=0,return_index=True)[1]]; os.makedirs(W+'Bext',exist_ok=True); np.savez_compressed(W+f'Bext/{n}.npz',pos=z[:,:2],v=z[:,2:].astype('f4'),E=E)
    info=dict(E=E,bytes=nb,ntot=NT[0],fields=oth)
    np.savez_compressed(o,pos=a[:,:2],v=a[:,2:].astype('f4'),info=json.dumps(info)); print(n,mode,round(time.time()-t),'s',info,len(a),flush=True)
