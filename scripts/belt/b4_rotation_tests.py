#!/usr/bin/env python3
"""Belt test, step 4: rotation-null band counts, per-plate table and the Earth-shadow test (about 15 min).

For each plate and candidate level: Delta = Dec(of date) - Dec_belt(hour angle) at mid-exposure for every candidate.
  * Band counts |Delta| < 0.05, 0.15, 0.5 deg, against a rotation null: candidate positions are rotated about the
    plate centre by a random angle in [20, 340] deg (equivalent to rotating the band), NROT times per plate.
    NOTE: this null is biased by the plate-frame strip (README); use steps 5-6 for the belt excess.
  * Aligned pairs inside each band (belt offsets agree within 3"), unconditional rotation null (biased the same way;
    step 8 has the conditional version).
  * Earth shadow at GEO distance (42,164 km, umbra, mid-exposure): candidates kept fixed, shadow mask rotated about
    the plate centre (first 500 rotations); p for a deficit.
Outputs: results/belt/results_band.csv (belt plates pooled), results_perplate.csv, results_shadow_belt.csv
Usage: python -I scripts/belt/b4_rotation_tests.py [NROT=1000]
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from beltlib import *

NROT = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
rng = np.random.default_rng(20261219)
PL = plates()
order, S = analysed_plates()
W3 = (0.05, 0.15, 0.5)


def apairs(dd, w):
    v = np.sort(dd[np.abs(dd) < w])
    return int(sum(((v[i + 1:] - v[i]) < 3 / 3600).sum() for i in range(len(v))))


out = []
for xe in order:
    C0 = candidates(xe); ra0, de0, tm, exp = plate_info(xe, PL)
    xi, eta = tanp(C0.ra.values, C0.dec.values, ra0, de0); C0["xi"], C0["eta"] = xi, eta
    for lev in levels_available(S, xe):
        C = C0[select(C0, lev)].reset_index(drop=True); n = len(C)
        dobs, _ = belt_offset(C.ra.values, C.dec.values, tm)
        th = rng.uniform(np.radians(20), np.radians(340), NROT)
        x2 = np.outer(np.cos(th), C.xi.values) - np.outer(np.sin(th), C.eta.values)
        y2 = np.outer(np.sin(th), C.xi.values) + np.outer(np.cos(th), C.eta.values)
        RA, DE = untan(x2, y2, ra0, de0)
        drot = np.zeros((NROT, n))
        for k0 in range(0, NROT if n else 0, 100):   # chunks keep memory modest on the loose level
            drot[k0:k0 + 100] = belt_offset(RA[k0:k0 + 100].ravel(), DE[k0:k0 + 100].ravel(), tm)[0].reshape(-1, n)
        NS = min(NROT, 500)
        sh = shadow_dirs(uv(C.ra.values, C.dec.values), tm) if n else np.zeros(0, bool)
        shrot = np.array([shadow_dirs(uv(RA[k], DE[k]), tm) for k in range(NS)]) if n else np.zeros((NS, 0), bool)
        rec = dict(plate=xe, role=S.loc[xe, "role"], level=lev, n=n, coverage=S.loc[xe, "coverage"], tmid=tm.iso, exp=exp,
                   shadow_frac_cand=float(sh.mean()) if n else np.nan)
        for w in W3:
            m = np.abs(dobs) < w
            rec[f"band{w}_obs"] = int(m.sum()); nr = (np.abs(drot) < w).sum(1)
            rec[f"band{w}_rot"] = nr; rec[f"band{w}_rot_mean"] = nr.mean()
            rec[f"pair{w}_obs"] = apairs(dobs, w); rec[f"pair{w}_rot"] = np.array([apairs(drot[k], w) for k in range(NS)])
            rec[f"band{w}_inshadow"] = int((m & sh).sum()); rec[f"band{w}_inshadow_rotshadow"] = (m[None, :] & shrot).sum(1)
        rec["all_inshadow"] = int(sh.sum()); rec["all_inshadow_rotshadow"] = shrot.sum(1)
        out.append(rec)
    print(xe, "done", flush=True)

# pooled band test over belt plates
rows = []
for lev in LEVEL_CODE:
    rr = [r for r in out if r["level"] == lev and r["role"] == "belt"]
    for w in W3:
        obs = sum(r[f"band{w}_obs"] for r in rr); nul = np.sum([r[f"band{w}_rot"] for r in rr], axis=0)
        pobs = sum(r[f"pair{w}_obs"] for r in rr); pn = np.sum([r[f"pair{w}_rot"] for r in rr], axis=0)
        rows.append(dict(level=lev, halfwidth_deg=w, plates=len(rr), cands=sum(r["n"] for r in rr), band_obs=obs,
                         rot_null_mean=round(nul.mean(), 1), rot_null_sd=round(nul.std(), 1), ratio=round(obs / nul.mean(), 3),
                         p_excess=round(pval_ge(nul, obs), 4), p_deficit=round(pval_le(nul, obs), 4),
                         aligned_pairs_obs=pobs, aligned_pairs_rot_null_mean=round(pn.mean(), 1), p_pairs=round(pval_ge(pn, pobs), 4)))
T = pd.DataFrame(rows); T.to_csv(f"{BRES}/results_band.csv", index=False); print(T.to_string())

P = pd.DataFrame([dict(plate=r["plate"], role=r["role"], level=r["level"], n=r["n"], coverage=r["coverage"], tmid=r["tmid"],
                       shadow_frac=round(r["shadow_frac_cand"], 3),
                       **{f"band{w}_obs": r[f"band{w}_obs"] for w in W3}, **{f"band{w}_rot_mean": round(r[f"band{w}_rot_mean"], 1) for w in W3},
                       all_inshadow=r["all_inshadow"], all_inshadow_null_mean=round(np.mean(r["all_inshadow_rotshadow"]), 1))
                  for r in out])
P.to_csv(f"{BRES}/results_perplate.csv", index=False)

Sh = []
for r in out:
    if 0 < r["shadow_frac_cand"] < 1:
        for k in ["all"] + [f"band{w}" for w in W3]:
            o = r[f"{k}_inshadow"]; nn = np.asarray(r[f"{k}_inshadow_rotshadow"])
            Sh.append(dict(plate=r["plate"], role=r["role"], level=r["level"], set=k, shadow_frac_cand=round(r["shadow_frac_cand"], 3),
                           obs=o, null_mean=round(nn.mean(), 1), null_sd=round(nn.std(), 1), p_deficit=round(pval_le(nn, o), 3)))
Sh = pd.DataFrame(Sh); Sh.to_csv(f"{BRES}/results_shadow_belt.csv", index=False)
print(Sh[Sh.set == "all"].to_string())
