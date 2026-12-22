import sys; sys.path.insert(0, sys.argv[1]); from load import *
for pid in (16528, 16529):
    d, nr, nc = plate(pid)
    print(pid, "raw", nr, "calib", nc, "process", d.process_id.nunique(), "scan", d.scan_id.nunique(), "solnum", d.solution_num.nunique())
    print(d.model_prediction.describe().round(2).to_dict())
    print("flag_clean", d.flag_clean.mean().round(2), "sexflag0", (d.sextractor_flags == 0).mean().round(2), "gaia matched", d.gaiaedr3_id.notna().mean().round(2))
    good = d[(d.model_prediction > 0.9) & (d.flag_clean == 1) & (d.sextractor_flags == 0) & d.ra_icrs.notna()]
    print("good", len(good), "good unmatched", int(good.gaiaedr3_id.isna().sum()), "match_radius", good.match_radius.median(), "dist median", good.gaiaedr3_dist.median(), "natmag q", good.natmag.quantile([.05, .5, .95]).round(1).tolist())
    g = good.copy(); g["mb"] = g.natmag.round()
    print(g.groupby("mb").apply(lambda x: (len(x), round(x.gaiaedr3_id.notna().mean(), 2)), include_groups=False).to_dict())
    print(d.sextractor_flags.value_counts().head(6).to_dict()); print("unmatched model", d.model_prediction.round(1).value_counts().sort_index().to_dict())
