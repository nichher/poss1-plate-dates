import sys; sys.path.insert(0, sys.argv[1]); import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from load import *
fig, ax = plt.subplots(2, 3, figsize=(18, 9))
for row, pid in enumerate((16528, 16529)):
    d, _, _ = plate(pid)
    g = d[(d.model_prediction > 0.9) & (d.flag_clean == 1) & (d.sextractor_flags < 4)]
    ax[row,0].plot(d.x_source, d.y_source, ",k"); ax[row,0].set_title(f"{pid} all {len(d)}")
    ax[row,1].plot(g.x_source, g.y_source, ",k"); ax[row,1].set_title(f"model>0.9, clean {len(g)}")
    ax[row,2].plot(g.natmag, g.flux_radius, ",k"); ax[row,2].set_ylim(0, 20); ax[row,2].set_title("flux radius vs mag")
plt.tight_layout(); plt.savefig("tables/first_pair.png", dpi=80)
