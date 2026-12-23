# The storm trend in POSS-I transient days is in the observing log

**Paper: [`paper/note.pdf`](paper/note.pdf)** (3 pages, not peer reviewed). Added 2026-12-23.

Cann (2026, [arXiv:2604.04950](https://arxiv.org/abs/2604.04950), [arXiv:2604.06234](https://arxiv.org/abs/2604.06234)) reports fewer days with transients after geomagnetic storms. We reproduce his numbers. The plate log alone, with no transient data, gives the same trend, because a "transient day" is a day on which a plate was taken. Per plate we find no evidence for a storm effect.

![Left: share of days with a transient, and share of days with a survey plate, by Kp class. The two agree. Right: transients on each plate by Kp class. The medians are level.](figure1.png)

| question | result | file in `outputs/` |
|---|---|---|
| Published trend, Kp <5 to 8-9 | Z -3.39, reproduced | `calendar_tests.csv`, `calendar_bins.csv` |
| Same trend from the plate log only | Z -3.41 (published dates), -1.97 (corrected dates; transient days -2.12) | same |
| Northern survey plates in the public list | 635 of 644 | `plates_not_in_list.csv` (the other 9) |
| Days at Kp 8-9 with a survey plate | 1 of 41 (published dates), 2 of 41 (corrected) | `kp8_9_days.csv` |
| Entries per plate, per Kp unit | -2.3% (95% -7.9 to +3.6), p 0.43 | `per_plate_variants.csv` |
| Variants of that test | 390 tried, 5 below p 0.05, all towards fewer entries; median -2.2% | same |
| Storm against quiet plates | 96 comparisons, none below p 0.05 | `per_plate_contrasts.csv` |
| Drop that would have been seen | 20% after Kp 5+ (80% chance) | `detectable_drop.csv` |
| Nuclear-test window, entries per plate | x1.08 (0.90 to 1.31), p 0.39, corrected dates | `nuclear_per_plate.csv`, `nuclear_calendar.csv` |
| Rise on days 25-45 after storms | x3.13 = x2.39 plates per day times x1.31 entries per plate | `rise_split.csv`, `rise_per_plate.csv` |

## Limits
* A drop below about 20% at Kp 5-7 could be missed, and so could the loss of a small real part of the list.
* Kp 8-9 cannot be tested: two plates.
* The log lists accepted plates only. Observers may have lost storm nights to a bright sky.
* We do not know exactly why the log has a trend. The survey's slower pace in 1956-57 explains only part of it.
* `scripts/13_kp_year_check.py` in this repository was an earlier approximation of the published method. This folder replaces it.

## Run it
From the repository root, about one minute after a 19 MB download:

```
pip install -r requirements.txt matplotlib
cd results/geomagnetic/scripts
python 0_fetch.py               # VizieR VI/25, daily file of Bruehl & Villarroel, GFZ Kp
python 1_calendar.py            # days: trend, plate log, Kp 8-9, nuclear window, later rise
python 2_per_plate.py           # plates: all variants, detectable drop, nuclear window
python 3_independent_check.py   # second script, standard library only, shares no code
python 4_figure.py
cd ../paper && pdflatex note.tex && pdflatex note.tex
```

The text outputs of scripts 1 to 3 are in `outputs/*.txt`. `optional_plate_area.py` rebuilds `outputs/plate_area.csv` and needs all list positions.

Kp data: GFZ Potsdam, CC BY 4.0, Matzka et al. 2021, [doi:10.1029/2020SW002641](https://doi.org/10.1029/2020SW002641). Prepared with an AI assistant (Claude, Anthropic), which wrote and ran the code and drafted the text. Corrections are welcome as an issue.
