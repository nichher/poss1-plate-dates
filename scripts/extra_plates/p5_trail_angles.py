"""[post hoc] Are the excess E-W trails satellites (exactly E-W) or asteroids (along the ecliptic)? Uses plates where the two directions differ by >12 deg."""
import numpy as np,pandas as pd
from scipy.stats import mannwhitneyu
W='/home/claude/vasco/extra_plates/'; C=pd.read_csv(W+'tables/control_plates.csv').set_index('region'); r=[]
for p in C.index:
    X=pd.read_csv(f'{W}control/c/{p}.csv.gz'); t=X[(X.level>=2)&(X.snr>=15)&(X.elong>2.5)&(X.npix>=10)]
    s=np.degrees(np.arctan(np.tan(np.radians(23.44))*np.cos(np.radians(C.ra0[p]))))   # ecliptic slope, north per east
    th=(180-t.theta.values)%180   # pixel x runs west; angle north of east
    d=lambda c:int((np.abs((th-c+90)%180-90)<6).sum())
    r.append(dict(plate=p,ecl_angle=round(s,1),ecl=d(s),mirror=d(-s),EW=d(0),NS=d(90),n=len(t)))
R=pd.DataFrame(r); R.to_csv(W+'tables/control_trail_angles.csv',index=False); print(R.to_string()); q=R[R.ecl_angle.abs()>12]; print('plates with ecliptic >12 deg from E-W:',len(q),q[['ecl','mirror','EW','NS']].sum().to_dict(),'uniform would be',round(q.n.sum()*12/180))
O=pd.read_csv(W+'tables/control_result.csv'); u,s=O[O.role=='umbra'],O[O.role!='umbra']; print('one-sided p (umbra lower): points',mannwhitneyu(u.points,s.points,alternative='less').pvalue,'E-W trails',mannwhitneyu(u.trails_EW,s.trails_EW,alternative='less').pvalue)
