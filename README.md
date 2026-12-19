# POSS-I plate dates in the VASCO / SVO transient list

**Short version.** For 463 of the 635 POSS-I plates in the public SVO list `vanish-bruehl26` (80% of the 107,875 transients), the published UT start time is **one day too early**. The time of day is right; the date is the evening date of the observing night, not the UT date. Plates from 1953 are already correct. This repository gives the corrected time for every plate, the evidence for each, scripts to check it yourself in about a minute, and reruns of the published nuclear-test and Earth-shadow analyses with corrected dates.

Author: Nicholas Hernandez (ORCID [0009-0006-0642-0016](https://orcid.org/0009-0006-0642-0016)).
This work was prepared with an AI research assistant (Claude, Anthropic), which wrote and ran most of the code and drafts. I have not had it checked by an astronomer. **Please check it** and tell me where it is wrong (open an issue).

Status: independent check pending / see "What is NOT claimed". Nothing here has been peer reviewed.

## Credit: this was already noticed upstream

D. Doherty's public repository `dca-doherty/VASCO-ML` released `vasco_catalog_v2.0.0.csv` on 2026-12-10 with a `NEW_UT` column that "replaces the plate observation times of v1.x with corrected values". I found the one-day error independently, before finding that file. My corrected times agree with `NEW_UT` within 30 minutes for 615 of 635 plates (details below). Doherty's correction came first and should be cited as the earlier fix. What this repository adds: the per-plate evidence (hour angle plus asteroids), a few plates where I disagree with v2.0.0, and reruns of the published analyses on the authors' own daily file.

## What was found

* The SVO/DSS time is `DATE-OBS` from the STScI DSS headers. That header carries the date of the observing **night** (the local evening date at Palomar) with a **UT** time of day. Palomar used PST (UT-8) and every plate started between dusk and dawn, so the true UT date is the night date + 1 day. Treated as a UT timestamp, the published time is a day early.
* Example: plate XE615 is listed at 1955-04-20 06:09 UT. It was exposed at 22:09 PST on the evening of 20 April, i.e. 1955-04-21 06:09 UT.
* Plates affected, by year (shifted / total): 1949 1/6, 1950 83/84, 1951 65/69, 1952 52/53, **1953 0/146**, 1954 130/139, 1955 116/119, 1956 15/15, 1957 1/4. Why 1953 differs is unknown.
* Two independent kinds of evidence, which do not depend on each other:
  1. **Logged hour angle.** The Palomar plate log (VizieR VI/25) gives each plate's start hour angle. Recomputing sidereal time minus plate RA at the published time leaves a residual of -3.7 minutes of time (median over shifted plates; one day of drift is 3.94 min). With +1 day the median residual is +0.25 min. Classification of the 635 plates: 466 fit only after +1 day, 155 fit as published, 14 unclear.
  2. **Asteroids on the plates.** A bright asteroid moves 0.07 to 0.24 degrees per day, so its position on the plate fixes the date without using the hour angle. In 16 plate/asteroid pairs, 14 have the asteroid at the corrected position and nothing at the published one; the other 2 are plates that need no correction. A second method (peak significance on the POSS-I scan, with the second-epoch DSS2 scan as a check that the moving object is absent) agrees. Details: `data/asteroid_checks.csv`.
* The final rule (script 04): shift a plate if its hour angle fits only after +1 day, with the asteroid result overriding the hour angle where they disagree (four 1949 plates stay unshifted) and one marginal plate (XE026) shifted. That gives 463 plates.

## Verify it yourself in a few minutes (one asteroid, one plate)

```
git clone https://github.com/nichher/poss1-plate-dates && cd poss1-plate-dates
pip install -r requirements.txt
python scripts/01_download_public_data.py --skip-doherty   # ~10 min: VizieR VI/25 + SVO plate times (635 small queries)
python scripts/03_asteroid_check.py --plate XE485 --asteroid 7 --dss2
```

Expected output (about 30 seconds): asteroid 7 Iris is predicted by JPL Horizons at two positions 0.19 degrees apart, one for the published time and one for +1 day. On the POSS-I scan the +1 day position holds the brightest trailed source on the cutout (peak 33.8 sigma, 1 arcsec from the prediction, flux rank 1) and the published-time position holds nothing (2.4 sigma). The DSS2 (1990s) scan shows nothing at either position, as it should for a moving object. The script also checks that the cutout is really plate XE485. Try a 1953 plate (for example `--plate XE551 --asteroid 72`): there the asteroid is at the published date.

To check it with no code: DSS header `DATE-OBS` for XE485 is `1951-12-26T09:40:00`. Sidereal time at Palomar at that UT minus the plate RA (in VI/25) does not equal the logged start hour angle; one day later it does.

## Corrected times

`data/plate_times_corrected.csv`: one row per plate: published time, corrected UT, basis for the decision, hour-angle residuals before and after, VI/25 values, asteroid evidence, and a comparison with Doherty's `NEW_UT`. Column descriptions are in `data/README.md`.

Where I differ from Doherty's `NEW_UT` (20 plates):
* 10 plates where v2.0.0 adds a day and I do not (XE055, XE115, XE135, XE305, XE321, XE451, XE562, XE584, XE587, XE636). The hour-angle test is unclear or fits the published time for these, so I left them. v2.0.0 may be right; I did not find independent evidence either way.
* XE098 and XE498 (v2.0.0 has a wrong month or year, probably copied from typos in VI/25), XE128, XE217, XE603 (year typos in VI/25 copied into v2.0.0), and XE274, XE342, XE400, XE484, XE176 (one-hour differences). Check the table before using either version for these.
* 1949 plates XE464, XE468, XE471, XE472: I leave them unshifted because asteroids sit at the published date.

Five plates are shifted on the hour angle alone because their VI/25 entries have typos (XE098, XE274, XE342, XE498), plus XE484, which an asteroid confirms. XE026 is marginal.

## Effect on the published nuclear-test association

Bruehl & Villarroel (2025, Sci Rep 15:34125) and Doherty (2026, arXiv:2604.00056) find more transients on days within one day of an atmospheric nuclear test. The authors' own daily file (`merged_validation_data_2.csv` in Doherty's public repo) uses the published dates: its daily transient counts equal counts rebuilt from the SVO list on all 2,718 days. Rerunning with the authors' own test-window flags (124 test days, 347 window days):

| statistic | published | rerun, published dates | rerun, corrected dates (463 plates) | with Doherty's `NEW_UT` |
|---|---|---|---|---|
| relative risk, window +-1 day (95% CI) | 1.45 (1.10-1.90) | 1.447 (1.10-1.90) | 1.21 (0.91-1.62) | 1.20 (0.90-1.61) |
| chi-square p | 0.008 | 0.0084 | 0.20 | 0.23 |
| Mann-Whitney p | 0.007 | 0.007 | 0.18 | 0.21 |
| day-label shuffle p | 0.006 | 0.008 | 0.11 | 0.13 |
| block shuffle 30/60/90 days p | .036/.034/.053 | .036/.037/.051 | .18/.17/.18 | .20/.19/.21 |
| calendar-shift null p | not reported | 0.049 | 0.19 | 0.21 |
| "1 day after a test": RR (p) | 1.68 (sig.) | 1.68 (0.010) | 1.13 (0.61) | 1.15 (0.57) |
| "2 days after a test": RR (p) | n.s. | 1.14 (0.58) | 1.66 (0.011) | 1.69 (0.009) |

Reading it: the published numbers reproduce exactly, so the rerun is faithful to the authors' method. With corrected dates the main window test weakens (relative risk 1.45 to about 1.2, p from 0.008 to about 0.2 by the authors' own tests) and is no longer significant at the usual threshold. **It does not vanish and it is not explained away**: the confidence interval still contains the original relative risk of 1.45, the point estimate is still above 1, and the result depends on the date convention and on the null used. The best description is "fragile and not robust", not "absent". The excess that was at "1 day after" moves to "2 days after" (the same observing nights, relabelled); with five offsets tested one at p = 0.011 is weak evidence and no mechanism for a two-day lag has been proposed. Numbers: `results/nuclear_rerun_tests.csv`.

### Sensitivity to the date convention and the null (window +-1 day; authors' flags)

Rows 1-3 are reproduced by `scripts/05_nuclear_rerun.py`. Rows 4-7 are from a second, independent check by a separate analysis run (provisional; its code is not in this repository, numbers in `results/nuclear_variants_independent_check.csv`). "Local-season null" compares the window with equally wide windows placed at other times of the same season (+-7, 15, 30 days), which respects the Moon/weather cycle better than a whole-calendar shift.

| date set | RR (95% CI) | chi-square p | calendar-shift p | local-season null p (+-15 d / +-30 d) |
|---|---|---|---|---|
| published (SVO) dates | 1.45 (1.10-1.90) | 0.008 | 0.049 | 0.0005 / 0.0002 |
| corrected, 463 plates (this repo) | 1.21 (0.91-1.62) | 0.20 | 0.19 | 0.054 / 0.023 (independent run) |
| Doherty `NEW_UT` | 1.20 (0.90-1.61) | 0.23 | 0.21 | 0.067 / 0.031 |
| corrected, 474 plates (VI/25 date rule, independent run) | 1.20 (0.89-1.60) | 0.24 | 0.21 | 0.075 / 0.034 |
| corrected, hour-angle-confirmed plates only (460) | 1.28 (0.97-1.69) | 0.088 | 0.13 | 0.021 / 0.007 |
| consistent local-evening date for every plate ("night-of" convention) | 1.39 (1.05-1.83) | 0.022 | 0.070 | not given |
| local start date (calendar date at Palomar at exposure start) | 1.16 (0.88-1.52) | 0.30 | 0.26 | not given |

So: depending on which corrected set and which null, the p-value ranges from about 0.007 to 0.3. Corrections weaken the association in every row, but under the local-season nulls and under the hour-angle-only set it stays nominally significant. A single "p after correction" would overstate how settled this is. A date convention in which the published "night-of" date is used consistently is itself a coherent choice (row 6) and gives a result close to the original; but a night-of date is not a UT date, so it is not what the papers state they used.

Negative-binomial model (`results/nuclear_rerun_nb.csv`): Doherty reports an incidence rate ratio of 1.80. With statsmodels' default dispersion (alpha fixed at 1) and the covariates in the authors' file I get 2.08 on the published dates, not 1.80, so I do not reproduce his exact number (his analysis code is not public). With corrected dates the same model gives 1.48 (1.31-1.67): still above 1 and nominally significant if alpha is fixed at 1. The data are extremely overdispersed (fitted alpha about 54); with alpha estimated the effect is p = 0.059 on the published dates and p = 0.33 corrected. The cloud-cover column in the authors' file looks like a smoothed proxy (a monthly mean plus small noise); in the independent run, replacing it with the real San Diego cloud series that sits in the same repository gives p = 0.023 on the published dates (alpha estimated) and p = 0.32 corrected. A calendar-shift null for the alpha = 1 model gives p = 0.040 (published) and 0.14 (corrected). The "sunlit-only" model: using his stated rule (within 8.5 degrees of the geocentric antisolar point) only 450 of 107,875 transients are in the shadow (349 with corrected dates) and dropping them changes nothing (2.08 vs 2.08), so I cannot reproduce his reported 3.98 and do not know what was done there.

Important caveat that applies to every version: "at least one transient on a day" is almost the same as "POSS-I observed that night", because every plate has transients. These tests mostly ask whether Palomar's observing nights, which follow the Moon and the weather, line up with test dates. Even with the published dates the calendar-shift null gives only p = 0.049.

Run: `python scripts/01_download_public_data.py --positions` then `python scripts/02_hour_angle_check.py`, `04_build_corrected_table.py`, `05_nuclear_rerun.py` (a few minutes).

## Earth shadow and geostationary belt: nulls

* **Earth shadow** (`scripts/06_shadow_test.py`, `results/shadow_test.csv`). Something sunlit at geostationary distance (42,164 km) should be invisible inside Earth's umbra. Count transients whose line of sight crosses the umbra at that distance and compare with the same plate patterns rotated about the plate centre (5,000 rotations). Published dates: 427 observed vs 422 +- 30 expected (no deficit). Corrected dates: 310 vs 329 +- 31 (ratio 0.94, one-sided p = 0.36). No significant deficit either way. The date fix changes which plates are in the shadow (for example XE415 goes from 186 to 126 transients) but not the conclusion. Only 7-9 plates touch the umbra at this distance, so the test is weak: it could only see a deficit of roughly 20% or more. Altitude and radius variants from the earlier exploration (`results/shadow_exploration/`) are all p = 0.08 to 0.46.
* **Geostationary belt** (`docs/belt_pilot.md`, `results/belt_pilot/`). No published VASCO list reaches the belt (declination about -5.2 degrees from Palomar; the lists stop 2 degrees north). I built my own candidate lists from the public DSS scans of 8 belt plates and 5 control plates. No excess of candidates along the belt (ratios 0.92-1.07, p 0.18-0.87 at cleanliness levels resembling real VASCO transients), no excess of aligned pairs, and no shadow deficit on the one plate that is 86% inside the shadow. One marginal p = 0.03 in the dirtiest candidate level, among about 30 comparisons, spread evenly along the strip. This is a small test (8 of 60 belt plates) with candidate lists about 4x denser than VASCO's. The code in `reference/belt_pilot/` is the analysis as it was run; it is not a one-command reproduction (it needs about 330 MB of intermediate tables and many DSS/Gaia/Pan-STARRS downloads).
* **First orbital-signature pilot** (`docs/pilot1.md`): same-object links across plates, favoured hour angles, and exposure-aware rates around test dates. All null against fair nulls. The nuclear rate-ratio result was rerun with corrected dates and is unchanged (same day: 1.10, p 0.37 published; 1.15, p 0.30 corrected; +-1 day: 1.02 both).

## What is NOT claimed

* Not claimed: that the VASCO transients are or are not real, or are or are not related to nuclear tests, satellites or anything else. The only claim is about the date labels and about how the published statistics depend on them.
* Not claimed: that the authors of the original papers made a careless error. The date convention is not documented in the DSS header, and the SVO list inherited it.
* Not claimed: that nuclear-test dates are unrelated to the transients, or that the association is explained away. Corrected dates weaken it and make it fragile (it depends on the date convention and the null), but the relative risk stays above 1 with a wide interval.
* The hour-angle test uses the VI/25 log as a proxy for the original logbooks. If those hour angles had been computed from the dates by the compilers the test would be circular; that is why the asteroid test matters. Both agree.
* The asteroid tests cover 16 plate/asteroid pairs by one method and about 15 by another, not all plates. Most plates rest on the hour angle alone.
* 10 plates where Doherty's v2.0.0 shifts and I do not remain undecided; 1953 is unexplained; VI/25 has typos on several plates (listed in the table).
* The Moon-phase check was inconclusive and is not used (`reference/datecheck_exploratory/`).
* Shadow and belt nulls are low power.
* Not peer reviewed; AI-assisted.

## Data and code layout

| path | what |
|---|---|
| `data/plate_times_corrected.csv` | the corrected time for each of 635 plates, with evidence |
| `data/asteroid_checks.csv` | asteroid tests (two methods), including plates not shifted |
| `scripts/01_download_public_data.py` | downloads VI/25, SVO per-plate times (and positions with `--positions`), Doherty's two files (pinned commit) into `downloads/` (git-ignored) |
| `scripts/02_hour_angle_check.py` | hour-angle residuals -> `results/hour_angle_check.csv` |
| `scripts/03_asteroid_check.py` | one-plate, one-asteroid check |
| `scripts/04_build_corrected_table.py` | builds `data/plate_times_corrected.csv` |
| `scripts/05_nuclear_rerun.py` | nuclear-window reruns -> `results/nuclear_rerun_*.csv` |
| `scripts/06_shadow_test.py` | Earth-shadow test -> `results/shadow_test*.csv` |
| `results/` | all tables; `pilot1/`, `belt_pilot/`, `shadow_exploration/` are earlier runs |
| `reference/` | analysis code as it was run for the earlier pilots (machine-specific paths replaced by `./work`; not one-command reproducible) |

Third-party data are not redistributed. Sources: SVO `vanish-bruehl26` (https://svocats.cab.inta-csic.es/vanish-bruehl26/), VizieR VI/25 (Palomar plate data), STScI Digitized Sky Survey (cutouts), JPL Horizons, and Doherty's `VASCO-ML` repository at a pinned commit. Please follow each source's terms and acknowledgement requests.

Python 3.10+ with the packages in `requirements.txt`. The nuclear and shadow scripts take minutes; the downloads take about ten minutes. Results were generated 2026-12-19. Small differences in the shadow null from run to run (random rotations) are expected; the published/corrected observed counts (427 / 310) are exact.

## Cite

See `CITATION.cff`. Please also cite the SVO archive, the VASCO papers whose data this uses, and Doherty's `NEW_UT` release.

## Contact

Open an issue on this repository.
