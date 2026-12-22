"""Integrate numbered/unnumbered asteroids (H<15, JPL SBDB elements) back to plate epochs; save those in each plate field.
RK4, Sun + 8 planets (astropy/ERFA builtin ephemeris). Usage: ast.py scripts epochs.csv outdir"""
import sys, json, os, time, warnings; sys.path.insert(0, sys.argv[1]); warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from astropy.utils import iers; iers.conf.auto_download = False; iers.conf.auto_max_age = None
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, EarthLocation
import astropy.units as u
E = pd.read_csv(sys.argv[2]); out = sys.argv[3]; os.makedirs(out, exist_ok=True)
d = json.load(open("dl/sbdb.json")); T = pd.DataFrame(d["data"], columns=d["fields"])
T = T[T.epoch == "2461200.5"].copy()
for c in ["e","a","i","om","w","ma","H","G"]: T[c] = pd.to_numeric(T[c])
T = T[(T.a > 0) & (T.e < 0.98)].reset_index(drop=True); T["G"] = T.G.fillna(0.15)
if os.environ.get("ONLY"): T = T[T.pdes.isin(os.environ["ONLY"].split(","))].reset_index(drop=True)
K = 0.01720209895; MU = K*K
e, a, inc, om, w, M = T.e.values, T.a.values, *[np.radians(T[c].values) for c in ["i","om","w","ma"]]
Ea = M.copy()
for _ in range(60): Ea -= (Ea - e*np.sin(Ea) - M)/(1 - e*np.cos(Ea))
x = a*(np.cos(Ea)-e); y = a*np.sqrt(1-e*e)*np.sin(Ea); r = a*(1-e*np.cos(Ea)); f = np.sqrt(MU*a)/r
vx = -f*np.sin(Ea); vy = f*np.sqrt(1-e*e)*np.cos(Ea)
cO, sO, cw, sw, ci, si = np.cos(om), np.sin(om), np.cos(w), np.sin(w), np.cos(inc), np.sin(inc)
P = np.stack([cO*cw - sO*sw*ci, sO*cw + cO*sw*ci, sw*si]); Q = np.stack([-cO*sw - sO*cw*ci, -sO*sw + cO*cw*ci, cw*si])
eps = np.radians(23.439291111); R = np.array([[1,0,0],[0,np.cos(eps),-np.sin(eps)],[0,np.sin(eps),np.cos(eps)]])
pos = (R @ (P*x + Q*y)); vel = (R @ (P*vx + Q*vy))    # equatorial, heliocentric, au, au/d
BODIES = ["mercury","venus","earth-moon-barycenter","mars","jupiter","saturn","uranus","neptune"]
GM = MU/np.array([6023600., 408523.7, 328900.56, 3098708., 1047.3486, 3497.898, 22902.98, 19412.24])
def planets(jds):
    t = Time(jds, format="jd", scale="tdb"); s = get_body_barycentric("sun", t).xyz.to_value(u.au)
    return np.stack([get_body_barycentric(b, t).xyz.to_value(u.au) - s for b in BODIES])   # (8,3,n)
def acc(p, pl):
    r2 = (p*p).sum(0); a_ = -MU*p/(r2*np.sqrt(r2))
    for k in range(8):
        q = pl[k][:, None]; d_ = q - p; s2 = (d_*d_).sum(0); q2 = (q*q).sum()
        a_ += GM[k]*(d_/(s2*np.sqrt(s2)) - q/q2**1.5)
    return a_
def rk4(p, v, h, pl):   # pl: planets at t, t+h/2, t+h
    k1v = acc(p, pl[:,:,0]); k1p = v
    k2v = acc(p + h/2*k1p, pl[:,:,1]); k2p = v + h/2*k1v
    k3v = acc(p + h/2*k2p, pl[:,:,1]); k3p = v + h/2*k2v
    k4v = acc(p + h*k3p, pl[:,:,2]); k4p = v + h*k3v
    return p + h/6*(k1p + 2*k2p + 2*k3p + k4p), v + h/6*(k1v + 2*k2v + 2*k3v + k4v)
targets = E.sort_values("jd", ascending=False).to_dict("records")
t = 2461200.5; STEP = 8.0; nstep = 0
ck = out + "/state.npz"
if os.path.exists(ck):
    z = np.load(ck); t, pos, vel = float(z["t"]), z["pos"], z["vel"]
def apparent(p, v, row):
    jd = row["jd"] + 24/86400    # UT -> TDB, 1920s
    tt = Time(jd, format="jd", scale="tdb")
    loc = EarthLocation(lat=row["lat"]*u.deg, lon=row["lon"]*u.deg, height=50*u.m)
    og = loc.get_gcrs_posvel(Time(row["jd"], format="jd", scale="utc"))[0].xyz.to_value(u.au)
    sun = get_body_barycentric("sun", tt).xyz.to_value(u.au)
    obs = get_body_barycentric("earth", tt).xyz.to_value(u.au) + og - sun     # heliocentric
    D = p - obs[:, None]; dist = np.sqrt((D*D).sum(0)); lt = dist*0.0057755183
    D = p - v*lt - obs[:, None]; dist = np.sqrt((D*D).sum(0))
    ra = np.degrees(np.arctan2(D[1], D[0])) % 360; de = np.degrees(np.arcsin(D[2]/dist))
    return ra, de, dist, obs
def mag(p, obs, dist):
    r_ = np.sqrt((p*p).sum(0)); ca = np.clip((r_**2 + dist**2 - (obs**2).sum())/(2*r_*dist), -1, 1); al = np.arccos(ca)
    th = np.tan(al/2); G = T.G.values
    phi = (1-G)*np.exp(-3.33*th**0.63) + G*np.exp(-1.87*th**1.22)
    return T.H.values + 5*np.log10(r_*dist) - 2.5*np.log10(np.clip(phi, 1e-6, None))
t0 = time.time()
def uv(r_, d_):
    r_, d_ = np.radians(r_), np.radians(d_); return np.array([np.cos(d_)*np.cos(r_), np.cos(d_)*np.sin(r_), np.sin(d_)])
for row in targets:
    fn = f"{out}/{int(row['plate_id'])}.csv"
    if os.path.exists(fn): continue
    while t - STEP > row["jd"]:
        n = min(100, int((t - row["jd"]) // STEP))
        pl = planets(t - STEP/2*np.arange(2*n+1))
        for j in range(n):
            pos, vel = rk4(pos, vel, -STEP, pl[:,:,2*j:2*j+3])
        t -= STEP*n; nstep += n
        if time.time() - t0 > 480:
            np.savez(ck, t=t, pos=pos, vel=vel); print("checkpoint", t, flush=True); sys.exit(3)
    h = row["jd"] - t
    p1, v1 = rk4(pos, vel, h, planets(np.array([t, t+h/2, row["jd"]])))
    ra, de, dist, obs = apparent(p1, v1, row); V = mag(p1, obs, dist)
    sep = np.degrees(np.arccos(np.clip(uv(row["ra"], row["de"]) @ uv(ra, de), -1, 1)))
    m = (sep < row["rad"]) & (V < 19)
    ra2, de2, _, _ = apparent(p1 + v1/24, v1, {**row, "jd": row["jd"] + 1/24})
    pd.DataFrame({"name": T.pdes[m], "ra": ra[m], "dec": de[m], "V": V[m], "dra_h": ((ra2-ra+180)%360-180)[m]*np.cos(np.radians(de[m]))*3600, "ddec_h": (de2-de)[m]*3600}).to_csv(fn, index=False)
    print(int(row["plate_id"]), row["jd"], int(m.sum()), flush=True)
np.savez(ck, t=t, pos=pos, vel=vel)
print("done", len(T), "asteroids", round(time.time()-t0), "s")
