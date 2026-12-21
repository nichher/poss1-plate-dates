# Re-run of the 2026-12-20 Earth-shadow recheck (notebook cells 160, 162, 164, 170) with one
# change: a third time set 't_repo' = corrected_time_utc from the public repo's
# poss1-plate-dates/data/plate_times_corrected.csv (474 plates shifted +1 d, asteroid-checked).
# The old 't_new' set (+1 d for the 462 hour-angle-flagged plates) is kept for comparison only.
# Old outputs are untouched; new files carry a _repo suffix.
# RNG seeds and loop order are as in the original cells, with 't_repo' appended last, so the
# t_old/t_new rows must reproduce the original CSVs exactly (checked at the end).
import sys, numpy as np, pandas as pd
sys.path.insert(0, '/home/claude/vasco/scripts'); import geom
from astropy.time import Time; import astropy.units as u

D = '/home/claude/vasco'; OUT = f'{D}/shadow_recheck'
REPO = '/home/claude/poss1-plate-dates/data/plate_times_corrected.csv'
TIMES = ['t_old', 't_new', 't_repo']

T = pd.read_csv(f'{D}/data/transients.txt'); T.columns = [c.lstrip('#') for c in T.columns]
C = pd.read_csv(f'{D}/data/control.txt'); C.columns = [c.lstrip('#') for c in C.columns]
z = pd.read_pickle(f'{OUT}/flags.pkl'); res, U, P = dict(z['res']), z['U'], z['P'].copy()
rp = pd.read_csv(REPO, index_col=0)
assert set(rp.index) == set(P.index)
assert (pd.to_datetime(rp.svo_published_time_utc.reindex(P.index)) == pd.to_datetime(P.t_old)).all()
P['t_repo'] = [Time(t).iso for t in rp.corrected_time_utc.reindex(P.index)]
print('repo plates shifted:', int(rp.shift_days.sum()),
      '| differ from 462-flag set:', int((pd.to_datetime(P.t_repo) != pd.to_datetime(P.t_new)).sum()))
print('plates where repo and 462-flag times differ:',
      sorted(P.index[pd.to_datetime(P.t_repo) != pd.to_datetime(P.t_new)]))

# ---- cell 160: shadow flags (U control reused from flags.pkl) ----
def shadow_flags(df, racol, deccol, tcol, frac):
    out = np.zeros(len(df), bool); idx = df.groupby('name').indices
    for n, ii in idx.items():
        t = Time(P.loc[n, tcol]) + frac * P.loc[n, 'exp'] * u.min
        obs = geom.pal.get_gcrs(t); O = np.array([obs.cartesian.x.to(u.km).value, obs.cartesian.y.to(u.km).value, obs.cartesian.z.to(u.km).value]).ravel()
        s = geom.get_sun(t).cartesian; S = np.array([s.x.value, s.y.value, s.z.value]).ravel(); S /= np.linalg.norm(S)
        out[ii] = geom.shadow(geom.uv(df[racol].values[ii], df[deccol].values[ii]), O, S)
    return out
for lab, fr in [('start', 0.0), ('mid', 0.5)]:
    res[('t_repo', lab, 'T')] = shadow_flags(T, 'RA', 'DEC', 't_repo', fr)
    res[('t_repo', lab, 'C')] = shadow_flags(C, 'RA', 'DEC', 't_repo', fr)
    res[('t_repo', lab, 'U')] = shadow_flags(U, 'ra', 'dec', 't_repo', fr)
pd.to_pickle(dict(res=res, U=U, P=P), f'{OUT}/flags_repo.pkl')
for k, v in res.items():
    if k[0] == 't_repo': print(k, v.sum(), round(100 * v.mean(), 3))

# ---- cell 162: pooled-control test with plate-aware errors ----
plates = P.index.values; ip = {n: i for i, n in enumerate(plates)}
tp = T.name.map(ip).values; cp = {'C': C.name.map(ip).values, 'U': U.name.map(ip).values}
nT = np.bincount(tp, minlength=len(plates)).astype(float)
expo = P.exp.values.astype(float); rate = nT / expo
decband = np.floor(P.de0.values / 10).astype(int)
rng = np.random.default_rng(7); B = 4000; NP = 20000
boot_idx = rng.integers(0, len(plates), (B, len(plates)))
rows = []; shp = []; perplate = {}
for tc in TIMES:
  for ep in ['start', 'mid']:
    tsh = np.bincount(tp, weights=res[(tc, ep, 'T')], minlength=len(plates))
    for cs in ['C', 'U']:
      cc = cp[cs]; nC = np.bincount(cc, minlength=len(plates)).astype(float)
      csh = np.bincount(cc, weights=res[(tc, ep, cs)], minlength=len(plates))
      fp = csh / nC
      perplate[(tc, ep, cs)] = (fp, tsh)
      NT, NC, TS, CS = nT.sum(), nC.sum(), tsh.sum(), csh.sum()
      fT, fC = TS / NT, CS / NC
      zP = (fC - fT) / np.sqrt(TS / NT**2 + CS / NC**2)
      bT = nT[boot_idx].sum(1); bTS = tsh[boot_idx].sum(1); bC = nC[boot_idx].sum(1); bCS = csh[boot_idx].sum(1)
      d = bCS / bC - bTS / bT
      zB = (fC - fT) / d.std(); pB = (d <= 0).mean()
      Econd = (nT * fp).sum(); Epool = NT * fC; stat = Econd
      perm = np.array([(nT[rng.permutation(len(plates))] * fp).sum() for _ in range(NP)])
      ps = []
      for _ in range(NP):
        q = nT.copy()
        for b in np.unique(decband):
          ii = np.where(decband == b)[0]; q[ii] = nT[rng.permutation(ii)]
        ps.append((q * fp).sum())
      ps = np.array(ps)
      pr = np.array([(rate[rng.permutation(len(plates))] * expo * fp).sum() for _ in range(NP)])
      rows.append(dict(times=tc, epoch=ep, control=cs, N_T=int(NT), T_sh=int(TS), fT_pct=100*fT, N_C=int(NC), C_sh=int(CS), fC_pct=100*fC,
        ratio=fT/fC, deficit_pct=100*(1-fT/fC), z_poisson=zP, z_plate_boot=zB, p_boot_no_deficit=pB, n_shadow_plates=int((fp > 0).sum()),
        E_pooled=Epool, E_cond=Econd, within_plate_ratio=TS/Econd, plate_wide_ratio=Econd/Epool,
        p_platewide_perm=(perm <= stat).mean(), p_platewide_perm_decstrata=(ps <= stat).mean(), p_platewide_perm_rate=(pr <= stat).mean()))
      if cs == 'C':
        for i in np.where(fp > 0)[0]:
          shp.append(dict(times=tc, epoch=ep, plate=plates[i], t=P[tc].iloc[i], dec=round(P.de0.iloc[i], 1), f_ctrl=fp[i], n_tr=int(nT[i]), T_sh=int(tsh[i]),
                          exp=expo[i], rate_per_min=round(nT[i]/expo[i], 2), rate_pctile=round(100*(rate < rate[i]).mean(), 0)))
R = pd.DataFrame(rows); S = pd.DataFrame(shp)
R.to_csv(f'{OUT}/pooled_shadow_pilot_repo.csv', index=False); S.to_csv(f'{OUT}/shadow_plates_pilot_repo.csv', index=False)

# check: t_old / t_new rows reproduce the original outputs
old = pd.read_csv(f'{OUT}/pooled_shadow_pilot.csv')
cols = ['T_sh', 'C_sh', 'ratio', 'z_poisson', 'z_plate_boot', 'p_boot_no_deficit', 'n_shadow_plates', 'p_platewide_perm', 'p_platewide_perm_decstrata', 'p_platewide_perm_rate']
print('t_old/t_new rows reproduce original:', np.allclose(R[R.times != 't_repo'][cols].values.astype(float), old[cols].values.astype(float)))

# ---- per-plate table of every plate touching the umbra under repo times ----
touch = set()
for ep in ['start', 'mid']:
  for cs in ['C', 'U']:
    touch |= set(plates[perplate[('t_repo', ep, cs)][0] > 0])
pt = []
for n in sorted(touch):
  i = ip[n]; r = rp.loc[n]
  pt.append(dict(plate=n, corrected_ut=P.t_repo.iloc[i], published_ut=P.t_old.iloc[i], shift_days=int(r.shift_days),
    asteroid_confirmed=isinstance(r.asteroid_check, str), dec=round(P.de0.iloc[i], 1), exp_min=expo[i],
    shadow_frac_start_C=round(perplate[('t_repo', 'start', 'C')][0][i], 3), shadow_frac_start_U=round(perplate[('t_repo', 'start', 'U')][0][i], 3),
    shadow_frac_mid_C=round(perplate[('t_repo', 'mid', 'C')][0][i], 3), shadow_frac_mid_U=round(perplate[('t_repo', 'mid', 'U')][0][i], 3),
    n_transients=int(nT[i]), T_in_umbra_start=int(perplate[('t_repo', 'start', 'C')][1][i]), T_in_umbra_mid=int(perplate[('t_repo', 'mid', 'C')][1][i]),
    rate_per_min=round(rate[i], 2), rate_pctile=round(100*(rate < rate[i]).mean(), 0)))
PT = pd.DataFrame(pt); PT.to_csv(f'{OUT}/shadow_plates_table_repo.csv', index=False)

# ---- cell 170: leave-plates-out sensitivity ----
up = U.name.map(ip).values; cpp = C.name.map(ip).values
out = []
for tc in TIMES:
  for ep in ['start', 'mid']:
    tsh = np.bincount(tp, weights=res[(tc, ep, 'T')], minlength=len(plates))
    for cs, cc in [('C', cpp), ('U', up)]:
      nC = np.bincount(cc, minlength=len(plates)).astype(float); csh = np.bincount(cc, weights=res[(tc, ep, cs)], minlength=len(plates))
      for drop in [[], ['XE472', 'XE532'], ['XE532'], ['XE472'], ['XE422'], ['XE415']]:
        m = ~np.isin(plates, drop)
        fT = tsh[m].sum() / nT[m].sum(); fC = csh[m].sum() / nC[m].sum()
        out.append(dict(times=tc, epoch=ep, control=cs, dropped='+'.join(drop) or '-', ratio=round(fT/fC, 3)))
O = pd.DataFrame(out).pivot_table(index=['times', 'epoch', 'control'], columns='dropped', values='ratio')
O.to_csv(f'{OUT}/pooled_ratio_leave_out_repo.csv')

# ---- cell 164: rotation null (within-plate) ----
rng = np.random.default_rng(11); NR = 1000
th = rng.uniform(0, 2*np.pi, (NR,))
rot = []
for tc in TIMES:
  for ep, fr in [('start', 0.0), ('mid', 0.5)]:
    obs_tot = 0; null = np.zeros(NR)
    for n, ii in T.groupby('name').indices.items():
      r = P.loc[n]; t = Time(r[tc]) + fr * r.exp * u.min
      o = geom.pal.get_gcrs(t); Ov = np.array([o.cartesian.x.to(u.km).value, o.cartesian.y.to(u.km).value, o.cartesian.z.to(u.km).value]).ravel()
      s = geom.get_sun(t).cartesian; S_ = np.array([s.x.value, s.y.value, s.z.value]).ravel(); S_ /= np.linalg.norm(S_)
      c = geom.uv(r.ra0, r.de0)[0]
      if np.degrees(np.arccos(np.clip(-S_ @ c, -1, 1))) > 25: continue
      V = geom.uv(T.RA.values[ii], T.DEC.values[ii])
      obs_tot += geom.shadow(V, Ov, S_).sum()
      Rm = geom.rotmats(c, -th); VV = np.einsum('kij,nj->kni', Rm, V)
      null += geom.shadow(VV, Ov, S_).sum(1)
    rot.append(dict(times=tc, epoch=ep, obs=int(obs_tot), null_mean=null.mean(), null_sd=null.std(), ratio=obs_tot/null.mean(), p_deficit=(null <= obs_tot).mean()))
RO = pd.DataFrame(rot); RO.to_csv(f'{OUT}/rotation_null_pilot_repo.csv', index=False)

pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
print(R.round(3).to_string())
print(PT.to_string())
print(O.loc['t_repo'])
print(RO.round(3))
