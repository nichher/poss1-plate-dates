"""Optional: rebuild outputs/plate_area.csv (sky area spanned by the entries of each plate, convex hull, square degrees).
Needs every list position: python scripts/01_download_public_data.py --positions --skip-doherty (10 min or more)."""
from common_geo import *
from scipy.spatial import ConvexHull

rows = []
for r in P.itertuples():
    d = pd.read_csv(os.path.join(DL, "svo_transients", r.plate + ".csv")); assert len(d) == r.n_transients
    a = np.nan
    if len(d) >= 20:                                                # too few points give no useful outline
        ra, de = np.radians(d.ra.values), np.radians(d.dec.values)
        v = np.c_[np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)]; c = v.mean(0); c /= np.linalg.norm(c)
        e = np.cross([0, 0, 1], c); e /= np.linalg.norm(e); n = np.cross(c, e)
        a = ConvexHull(np.degrees(np.c_[v @ e, v @ n] / (v @ c)[:, None])).volume
    rows.append((r.plate, a))
A = pd.DataFrame(rows, columns=["plate", "hull_area_deg2"]).round(3)
A.to_csv(os.path.join(OUT, "plate_area.csv"), index=False); print(A.hull_area_deg2.describe())
