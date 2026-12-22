import pandas as pd, numpy as np
a = pd.read_csv("tables/allow.csv").set_index("plate_id"); P = pd.read_csv("tables/pairs.csv").head(40)
ids = [i for r in P.values for i in r]
# Ceres validation row (JPL Horizons, 1925-03-20 22:00 UT, Hamburg)
rows = [{"plate_id": i, "jd": a.jd[i], "ra": a.ra[i], "de": a.de[i], "lat": a.site_latitude[i], "lon": a.site_longitude[i], "rad": np.hypot(a.f1[i], a.f2[i])/2 + 0.3} for i in ids]
rows.append({"plate_id": -1, "jd": 2424230.416667, "ra": 46.981, "de": 14.847, "lat": 53.48, "lon": 10.242, "rad": 0.5})
pd.DataFrame(rows).to_csv("tables/epochs.csv", index=False)
