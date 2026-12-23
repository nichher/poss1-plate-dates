"""Figure 1 of the paper: figure1.pdf and figure1.png."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common_geo import *

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "pdf.fonttype": 42})
B = pd.read_csv(os.path.join(OUT, "calendar_bins.csv")); B = B[B.days != "all 2,718 days"]
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.2), layout="constrained"); X = np.arange(5); lab = ["<5", "5", "6", "7", "8–9"]
for name, dx, m, c, l in (("published transient days", -.13, "o", "#B2182B", "Days with a listed transient (published)"), ("plate log, evening date", .13, "s", "#222222", "Days with a survey plate (log only)")):
    b = B[B.outcome == name]; n, k = b.n_days.values, b.n_positive.values; p = k / n; z = 1.96
    mid = (p + z * z / 2 / n) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n)   # Wilson
    ax[0].errorbar(X + dx, 100 * p, [100 * (p - mid + h), 100 * (mid + h - p)], fmt=m, ms=5, color=c, lw=1.2, label=l)
ax[0].set(xticks=X, xticklabels=[f"{a}\n({b})" for a, b in zip(lab, n)], xlabel="Highest Kp, the day and 2 days before\n(number of days)", ylabel="Share of days (%)", ylim=(0, 25), yticks=[0, 5, 10, 15, 20])
ax[0].legend(loc="upper right", borderaxespad=0)
e = P.ut + pd.to_timedelta(P.vi25_exposure_min, unit="m"); s = slot(e); K = np.max([KP[s - j] for j in range(24)], 0); g = cls(K); r = np.random.default_rng(0)
ax[1].scatter(g + r.uniform(-.27, .27, len(g)), P.n_transients, s=5, color="#8C8C8C", lw=0, label="One plate")
for i in X:
    ax[1].plot([i - .33, i + .33], [P.n_transients[g == i].median()] * 2, color="#2166AC", lw=2.4, label="Median" if i == 0 else None)
ax[1].set(yscale="log", ylim=(.7, 12000), xticks=X, xticklabels=[f"{a}\n({(g == i).sum()})" for i, a in enumerate(lab)], xlabel="Highest Kp, 72 h to end of exposure\n(number of plates)", ylabel="Listed transients on the plate")
ax[1].set_yticks([1, 10, 100, 1000, 10000], ["1", "10", "100", "1k", "10k"]); ax[1].legend(loc="upper right", ncols=2, borderaxespad=0)
for a, q in zip(ax, "ab"): a.text(-.13, 1.03, q, transform=a.transAxes, fontsize=12, fontweight="bold")
for x in ("pdf", "png"): fig.savefig(os.path.join(HERE, "..", "figure1." + x), dpi=250)
