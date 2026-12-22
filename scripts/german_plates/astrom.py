import sys; sys.path.insert(0, sys.argv[1]); exec(open(sys.argv[1]+"/pair1.py").read().split("for pid in (a, b):\n    d, X, T = P[pid]")[0])
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d, X, T = P[a]
# brightest plate images (largest isoarea) against bright Gaia stars, in annuli
big = d.isoarea > d.isoarea.quantile(0.9)
fig, ax = plt.subplots(2, 4, figsize=(20, 10))
for k, (lo, hi) in enumerate([(0.5,0.8),(0.8,1.1),(1.1,1.5),(1.5,2.0)]):
    for row, q in enumerate([1, -1]):
        m = big.values & (d.R >= lo) & (d.R < hi) & (np.sign(X[:,0]) == q)
        gm = (g.Gmag < 14.5).values
        Gs = G[gm]; tg = cKDTree(Gs); off = []
        for x, nb in zip(X[m], tg.query_ball_point(X[m], 150)):
            off += list(x - Gs[nb])
        off = np.array(off) if off else np.zeros((0,2))
        H = ax[row,k].hist2d(*off.T, bins=75, range=[[-150,150]]*2)[0] if len(off) else np.zeros((1,1))
        ax[row,k].set_title(f"r {lo}-{hi} x{'+' if q>0 else '-'} n={m.sum()} max={H.max():.0f} mean={H.mean():.2f}")
plt.tight_layout(); plt.savefig("tables/offsets.png", dpi=70)
print("R quantiles", d.R.quantile([.1,.5,.9,.99]).round(2).tolist())
