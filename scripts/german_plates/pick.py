import pandas as pd, numpy as np
a = pd.read_csv('tables/allow.csv'); ids = set(a.plate_id)
q = a[a.partner.notna() & (a.lim > 16.5)].sample(frac=1, random_state=20261221)
used, pairs = set(), []
for _, r in q.iterrows():
    p, m = int(r.plate_id), int(r.partner)
    if p in used or m in used or m not in ids: continue
    used |= {p, m}; pairs.append((p, m))
pd.DataFrame(pairs, columns=["plate_a","plate_b"]).to_csv('tables/pairs.csv', index=False); print(len(pairs))
