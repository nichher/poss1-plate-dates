# POSS-I plate dates in the VASCO / SVO transient list

**Short version.** For about 470 of the 635 POSS-I plates in the public SVO list `vanish-bruehl26` (474 plates, about 80% of the 107,875 transients), the published UT start time is **one day early**. The time of day is UT, but the date is the local "night of" date at Palomar. This repository is an **independent confirmation** of the correction that D. Doherty already published in VASCO catalogue v2.0.0 (`NEW_UT`, 2026-12-10). It adds per-plate evidence from asteroids recorded on the plates, and it reruns Bruehl & Villarroel (2025) with corrected dates. On correct UT dates their pre-specified ±1-day nuclear-test window is no longer significant (RR 1.20, 95% CI 0.89–1.60, p ≈ 0.2, against the published RR 1.45, p = 0.008). The association is much weaker and fragile. It is not disproved.

Author: Nicholas Hernandez (ORCID [0009-0006-0642-0016](https://orcid.org/0009-0006-0642-0016)).
This work was prepared with an AI research assistant (Claude, Anthropic), which wrote and ran most of the code and drafts. I have reviewed the conclusions. An independent re-analysis with separate code checked the main numbers (see "Independent check" below). Nothing here has been peer reviewed. **Please check it** and tell me where it is wrong (open an issue).

## Credit: the correction came first from Doherty's v2.0.0

D. Doherty's public repository `dca-doherty/VASCO-ML` released `vasco_catalog_v2.0.0.csv` on 2026-12-10. Its `NEW_UT` column "replaces the plate observation times of v1.x with corrected values", and its README says that date-based analyses should use the v2.0.0 times. That is the earlier fix, and it should be cited as such. This repository does not claim to have found the error first.

What this repository adds:
* independent evidence for the direction and mechanism of the offset, plate by plate, led by asteroid positions;
* a per-plate table that agrees with `NEW_UT` on the date of every plate except five where v2.0.0 carries a VI/25 typo;
* the quantified effect on the Bruehl & Villarroel (2025) result, which used the old times.

## What the plate times are

* **Mechanism.** The SVO time is the DSS header `DATE-OBS`. For 474 plates, its date equals the night date in the Palomar plate log (VizieR VI/25, column `Obs`), which is the local evening date. Its time of day equals the VI/25 local start time + 8 h, which is UT (Palomar used PST = UT−8; this holds for 626 of 635 plates, with no daylight-saving offsets). Every plate started between dusk and dawn, so the true UT date is one day after the night date. Read as a UT timestamp, the published time is a day early.
* **Example.** XE615 is listed at 1955-04-20 06:09 UT. It was exposed at 22:09 PST on the evening of 20 April, which is 1955-04-21 06:09 UT.
* **Not one rule per year.** The offset has to be decided plate by plate. Shifted plates by year (shifted / total): 1949 1/6, 1950 84/84, 1951 68/69, 1952 52/53, 1953 0/146, 1954 133/139, 1955 119/119, 1956 15/15, 1957 2/4. Asteroids show plates with a correct SVO date in 1949 (XE363, XE464, XE468, XE471, XE472), 1953 (XE307, XE309, XE526, XE551), 1954 (XE473) and 1957 (XE554). Why some plates carry the UT date and others the night date is unknown.
* **Alternatives ruled out** (by the independent check): a daylight-saving or time-zone error (it would leave 60-minute residuals, which are not seen); truncation to a noon-based (Julian) day (plates starting at or after 12:00 UT are also early); and the local calendar date at the start of the exposure (plates started after local midnight are also early).

### Evidence 1: asteroids on the plates (primary)

A bright asteroid moves 0.07–0.24° per day, so its position on the plate fixes the date without using any log. A detection counts as the asteroid only if the POSS-I scan shows a strong source at the predicted position **and** the second-epoch scan (POSS-II, 1990s) shows nothing there, so it is not a static star.

Three independent checks (two of mine, one by the independent referee with its own tool chain: JPL `sb_ident`, POSS-I ≥ 15σ within 20″ and POSS-II < 8σ) give decisive results on 28 plates, 23 of them in the SVO list. **The VI/25 night-date rule agrees with the asteroids on all 23. No plate shows an asteroid at both dates.**

The referee's 7 new plates, none tested before:

| plate | year | night-date rule says | asteroid result |
|---|---|---|---|
| XE307 | 1953 | SVO date correct | 648 Pippa at the SVO date (65σ; POSS-II 4.9σ). The +1 d position is a static star. |
| XE526 | 1953 | SVO date correct | 852 Wladilena at the SVO date (66σ; POSS-II 2.4σ) |
| XE472 | 1949 | SVO date correct | 1336 Zeelandia and 1594 Danjon at the SVO date (40σ, 34σ; POSS-II ≤ 3σ). Nothing at +1 d. |
| XE554 | 1957 | SVO date correct | 136 Austria and 1117 Reginita at the SVO date (74σ, 66σ). Nothing at +1 d. |
| XE369 | 1951 | early | 1188 Gothlandia, 1343 Nicole and 2383 Bradley at +1 d (37–41σ; POSS-II ≤ 2.7σ). Nothing at the SVO date. |
| XE584 | 1951 | early | 684 Hildburg and 1117 Reginita at +1 d (40σ, 50σ). Nothing at the SVO date. |
| XE613 | 1952 | early | 46 Hestia and 49 Pales at +1 d (66σ, 61σ) |

Inconclusive: XE305, XE417 (crowded field) and XE253. For XE474, DSS served the neighbouring plate. All rows, including the inconclusive ones, are in `data/asteroid_checks.csv` (method C).

### Evidence 2: logged hour angle (secondary)

VI/25 also gives each plate's start hour angle. Sidereal time at Palomar at the published time, minus the plate RA, misses the logged hour angle by a median −3.7 minutes of time on the shifted plates (one day of drift is 3.94 min). With +1 day the median is +0.25 min. This test is weaker than the asteroids: the logged hour angle is off by one sidereal day on at least 5 plates whose date is known from asteroids (XE464, XE468, XE471, XE472 and XE584). So the VI/25 hour angles look partly computed or transcribed, and they are not an independent clock. They are reported in the table but are not the basis of the correction.

### The rule used (script 04)

Shift a plate by +1 day where the SVO date equals the VI/25 night date. Leave it where the SVO date is already the UT date. For the 3 plates where the VI/25 date has a typo, use the hour angle. Asteroid evidence overrides the rule where they disagree; currently they never disagree. Result: **474 plates shifted**, 88,478 of 107,875 transients.

## Verify it yourself in a few minutes (one asteroid, one plate)

```
git clone https://github.com/nichher/poss1-plate-dates && cd poss1-plate-dates
pip install -r requirements.txt
python scripts/01_download_public_data.py --skip-doherty   # ~10 min: VizieR VI/25 + SVO plate times (635 small queries)
python scripts/03_asteroid_check.py --plate XE485 --asteroid 7 --dss2
```

Expected output (about 30 seconds): JPL Horizons predicts asteroid 7 Iris at two positions 0.19° apart, one for the published time and one for +1 day. On the POSS-I scan, the +1-day position holds the brightest trailed source on the cutout (peak 33.8σ, 1″ from the prediction). The published-time position holds nothing (2.4σ). The DSS2 (1990s) scan shows nothing at either position, as expected for a moving object. The script also checks that the cutout really is plate XE485. Try a plate whose SVO date is correct, for example `--plate XE551 --asteroid 72`: there the asteroid is at the published date.

## Corrected times

`data/plate_times_corrected.csv` has one row per plate: published time, corrected UT, basis, VI/25 values, hour-angle residuals, asteroid evidence and a comparison with Doherty's `NEW_UT`.

Comparison with v2.0.0 `NEW_UT`:
* On the calendar date, v2.0.0 shifts 471 plates by exactly +1 day, and this table shifts the same 471. The five disagreements are VI/25 date typos that v2.0.0 copies:
  * XE098 and XE498: v2.0.0 moves them by a month; here they get +1 day.
  * XE128: v2.0.0 has the wrong year; here it gets +1 day.
  * XE217 and XE603: v2.0.0 has the wrong year; here they are left as published.
* On the time of day, XE176, XE274, XE342, XE400 and XE484 differ by one hour.
* Check the table before using either version for these ten plates.

## Effect on the published nuclear-test association

Bruehl & Villarroel (2025, Sci Rep 15:34125) and Doherty (2026, arXiv:2604.00056) find more transients on days within one day of an atmospheric nuclear test. The authors' daily file (`merged_validation_data_2.csv` in Doherty's public repo) uses the published dates: its daily counts equal counts rebuilt from the SVO list on all 2,718 days. The table below reruns their tests with their own test list and window flags (124 test days, 347 window days), changing only the plate dates (`scripts/05_nuclear_rerun.py`, `results/nuclear_rerun_tests.csv`, `results/nuclear_rerun_sensitivity.csv`):

| statistic | published | rerun, published dates | rerun, corrected UT dates (474 plates) | Doherty v2.0.0 `NEW_UT` |
|---|---|---|---|---|
| relative risk, window ±1 day (95% CI) | 1.45 (1.10–1.90) | 1.45 (1.10–1.90) | **1.20 (0.89–1.60)** | 1.20 (0.90–1.61) |
| χ² p | 0.008 | 0.008 | **0.24** | 0.23 |
| Mann–Whitney p | 0.007 | 0.007 | 0.22 | 0.21 |
| day-label shuffle p | 0.006 | 0.008 | 0.14 | 0.13 |
| block shuffle 30/60/90 days p | .036/.034/.053 | .036/.037/.051 | .20/.19/.20 | .20/.19/.21 |
| calendar-shift null p | not reported | 0.049 | 0.21 | 0.21 |
| "1 day after a test": RR (p) | 1.68 (sig.) | 1.68 (0.010) | 1.14 (0.58) | 1.15 (0.57) |
| "2 days after a test": RR (p) | n.s. | 1.14 (0.58) | 1.68 (0.010) | 1.69 (0.009) |

The published numbers reproduce exactly. Our block-shuffle p-values are close to Doherty's reported values but not identical, because his block implementation is not public.

**Reading it.** On correct UT dates, the pre-specified ±1-day test is no longer significant (RR 1.20, CI 0.89–1.60, p ≈ 0.2). The published p = 0.008 does not survive the date correction: it depends on a one-day labelling choice that the paper did not specify. The evidence is much weaker, but it is not disproved. Some residual excess remains:

* **Season-matched nulls.** These are stricter than the authors' tests. They compare the window with nearby days of the same season, which respects the Moon and weather cycle of the observing schedule. Corrected dates give p 0.03–0.09: window vs days 2–30 days from a test p 0.034, 2–15 days p 0.075, window shifted by 5–60 days p 0.088. The published dates give p 0.0002–0.009.
* **A "+2 day" lag.** On corrected dates, "2 days after a test" gives RR 1.68, p 0.010. This is post hoc: it is one of 5–6 lags examined, and no mechanism for a two-day lag has been proposed. A window of [0, +2] days, chosen after seeing the lag profile, gives RR 1.38, χ² p 0.023, calendar-shift p 0.070.
* **Local-night labelling.** Labelling every plate with its local evening ("night-of") date, which some will call the natural night label, gives RR 1.39, χ² p 0.02, calendar-shift p 0.07. A night-of date is not a UT date, and the published file mixes the two conventions.

**Why a ±1-day window does not protect against a one-day error (the edge-day mechanism).** A tolerant window makes a statistic insensitive to timing errors only if the signal is spread across the window. Here the whole excess sits on one edge day, "+1 day after a test" (RR 1.68, while −1, 0 and +2 are 1.29, 1.37 and 1.14). Relabelling about 80% of observing nights by +1 day is equivalent to asking the old data about lags [−2, 0] instead of [−1, +1]. The +1 spike becomes a +2 spike, made of the same nights, and leaves the window. So p moves from 0.008 to about 0.2 under a one-day relabelling. That fragility is itself the main finding.

**Robustness to ambiguous plates.** About 18 plates are ambiguous between methods. Leaving all of them unshifted gives RR 1.28, p 0.088. Assigning them at random (2,000 draws) gives p 0.08–0.24 (5–95%), never below 0.05.

### Independent check

An independent referee re-analysis built its own plate table, asteroid test and statistics from the SVO list, VI/25 and the authors' daily file, using separate code that is not in this repository. Its verdict was "survives with changes", and this README follows its requested wording. Its final numbers for every date convention and null are in `results/nuclear_variants_referee_check.csv`. They agree with `scripts/05_nuclear_rerun.py` where the two overlap (RR 1.195, χ² p 0.236 for 474 plates; season-matched and post-hoc values identical). Permutation p-values differ in the second decimal because of different random draws.

| date set (window ±1 day) | RR (95% CI) | χ² p | calendar-shift p | season-matched p (2–15 d / 2–30 d / shift 5–60 d) |
|---|---|---|---|---|
| published (SVO) dates | 1.45 (1.10–1.90) | 0.008 | 0.050 | 0.0005 / 0.0002 / 0.009 |
| UT, night-date rule + asteroids (474 = this repo) | 1.20 (0.89–1.60) | 0.24 | 0.21 | 0.075 / 0.034 / 0.088 |
| UT, Doherty v2.0.0 `NEW_UT` | 1.20 (0.90–1.61) | 0.23 | 0.21 | 0.067 / 0.031 / 0.071 |
| UT, hour-angle-only set (460) | 1.28 (0.97–1.69) | 0.088 | 0.13 | 0.021 / 0.007 / 0.018 |
| UT, 18 disputed plates unshifted (worst case) | 1.28 | 0.088 | 0.13 | – |
| local evening ("night-of") date for every plate | 1.39 (1.05–1.83) | 0.022 | 0.070 | – |
| local calendar date at exposure start | 1.16 (0.88–1.52) | 0.30 | 0.26 | – |

### Negative-binomial model (Doherty 2026)

Results are in `results/nuclear_rerun_nb.csv`.

* **The NB confidence interval.** Doherty reports IRR 1.80 (1.60–2.03). Its width is consistent with a dispersion fixed at 1, which is the statsmodels GLM default. The fitted dispersion is about 54, so a dispersion of 1 understates the uncertainty. With his covariates and the dispersion fixed at 1, I get 2.08 (1.85–2.34) on the published dates, not 1.80. His analysis code is not public.
* **Corrected dates.** With the dispersion estimated, corrected dates give p ≈ 0.3: p 0.32 with the file's cloud column, and p 0.33 with the NOAA series.
* **Cloud covariate.** The `cloud_cover_estimate` column in the daily file appears to be synthetic: it equals a monthly seasonal mean plus small random noise. Doherty's repository also holds the real NOAA San Diego daily series. With the real series and the dispersion estimated, the original dates give p 0.023. On corrected dates the result is about 0.32 with either series. The estimated-dispersion p on the original dates swings with the choice of covariates (with no covariates it is 0.31), so I do not quote a single value for it.
* **The "sunlit-only" model.** I could not reproduce the sunlit-only IRR of 3.98 from the stated rule. Only about 450 of 107,875 transients lie within 8.5° of the geocentric antisolar point (349 with corrected dates), and dropping them leaves the IRR unchanged (2.08). I would welcome a correction if I have misread the method.

**Caveat for every version.** "At least one transient on a day" is almost the same as "POSS-I observed that night", because every plate has transients. These tests mostly ask whether Palomar's observing nights, which follow the Moon and the weather, line up with test dates.

To run: `python scripts/01_download_public_data.py --positions`, then `scripts/02_hour_angle_check.py`, `04_build_corrected_table.py` and `05_nuclear_rerun.py` (about a minute after the downloads).

## Method note (low power): Earth shadow and geostationary belt

* **Earth shadow** (`scripts/06_shadow_test.py`, `results/shadow_test.csv`; variants in `results/shadow_exploration/`). Our own implementation finds no significant umbra deficit with either set of times. It is not a reproduction of the published method, and it says nothing about Villarroel et al.'s shadow claim. It finds no deficit even with the original times: 427 transients in the umbra vs about 445 ± 43 expected, p 0.38. It also rests on only 7–9 plates, including two that were disputed, so it is low power.
* **Geostationary belt** (`results/belt_pilot/`, code in `reference/belt_pilot/`). No published VASCO list reaches the belt. I built candidate lists from DSS scans of 8 belt plates and 5 control plates and found no excess along the belt. This is a small exploratory pilot, not a one-command reproduction.
* **Earlier orbital-signature pilot** (`results/pilot1/`, code in `reference/pilot1_orbital_signatures/`): exploratory, with null results.

## Further patterns (added 2026-12-20)

These are follow-up checks made after the main analysis above. Each is labelled **post hoc** where it was chosen after seeing the data. None of them is a confirmatory test, and none of them changes the plate-date correction. Scripts `07`–`13` reproduce every number here from public downloads (`python scripts/01_download_public_data.py --positions`, then `python scripts/07_fetch_dss_headers.py`, then any of `08`–`13`; each runs in seconds except 07, which takes a minute or two).

### 1. The observing calendar alone gives the same result and the same lag peak (post hoc)

`scripts/08_schedule_only_test.py` → `results/schedule_only_test.csv`, `results/schedule_only_lags.csv`

This uses **no transient data**: only the VI/25 observing nights (plates not fully in the south, as in Watters et al.) against the authors' own ±1-day window flags. A day counts as "observed" if any such plate was taken.

| day label for the same nights | observing days in window | RR (95% CI) | χ² p | calendar-shift p | peak lag (RR) |
|---|---|---|---|---|---|
| night-of date (VI/25 `Obs`) | 52 | 1.36 (1.03–1.79) | 0.030 | 0.085 | +1 day (1.66) |
| UT date (night-of date + 1 day) | 46 | 1.17 (0.88–1.57) | 0.29 | 0.23 | +2 days (1.65) |

* **Prior work.** Watters et al. 2026 (arXiv:2601.21946, §6.3) first made this schedule-only comparison and reported RR 1.35, p 0.03, concluding that the observing schedule itself is correlated with the test dates. The first row reproduces their number (313 observing days here, 312 in theirs). Bruehl & Villarroel (2025) reported that the transient excess peaks one day after a test.
* **What is added here.** The schedule-only result depends on the day label in the same way the transient result does. With night-of dates it is RR 1.36, p 0.030, with its lag peak at +1 day. With UT dates it is RR 1.17, p 0.29, with the peak at +2 days. The transient counts behave the same way (peak RR 1.68 at +1 on published dates, 1.68 at +2 on corrected dates; see above).
* **Bearing on both sides.** For the original paper: the "+1 day after a test" peak is already present in the calendar of observing nights, before any transient is counted. For the critique: the statement that the schedule is significantly correlated with the tests holds with night-of dates but not with UT dates. Its broader point, that the transient test largely tracks the observing schedule, is unaffected, because the two move together under either label.
* **Caveat.** This was chosen after seeing the transient lag profiles. It rests on exact reproductions of published numbers, not on a new p-value.

### 2. The date convention runs in calendar blocks

`scripts/09_date_convention_blocks.py` → `results/date_convention_runs.csv`, `results/date_convention_exceptions.csv`, `results/date_convention_crosstabs.csv`

Sorted by night date, the 635 plates form only 12 runs of the two conventions (216 runs in DSS scan order):

* **UT date (already correct):** 1949-11-18 to 11-24 (the first 5 survey plates); 1953-01-08 to 1954-01-04 (148 plates through the night of 1954-01-02, then 4 more on 1954-01-04); 1957-04-27 (2 plates).
* **Night-of date (one day early as UT):** 1949-12-21 to 1952-12-21, 1954-01-27 to 1956-06-02, and 1957-12-19.
* **Plates that break a block:** XE217 (a known VI/25 date typo); **XE389** (1951-06-27), an isolated UT-dated plate whose hour angle is unclear (residual 25 min); **XE113** (1954-01-03), the only night-dated plate inside the 1953 block (hour angle favours the shift, but hour angles are not an independent clock here). Neither has an asteroid test yet. **XE389 and XE113 are open asteroid checks**, and the most useful next ones.
* DSS scan order, DSS plate grade and `SCANNUM` do not predict the convention. The pattern looks tied to periods of the observing log or to how they were transcribed, not to the plates or scans. That is speculation; there is no observer or logbook field to test.

### 3. A trace of the convention in a published pipeline (neutral note)

`scripts/10_strict_date_trace.py` → `results/doherty_strict_dates_trace.csv`

Doherty's `VASCO-ML` repository (README and `STATISTICAL_METHODS.md`, pinned commit) restricts its ML decile analysis to 370 "strict" POSS-I observation dates (`poss_i_observing_dates_strict.csv`), leaving out "7,942 on 34 dates outside the strict list". Matching the published SVO plate dates against that list reproduces those numbers exactly: 34 dates, 7,942 transients, 74 plates. **72 of the 74 plates are the UT-dated plates** of section 2 (62 from 1953, 5 from 1949, 4 from 1954, 1 from 1951). The other 2 are the 1957-12-19 plates, which fall after the end of the list. The remaining 89 UT-dated plates are kept only because their UT date happens to be another listed observing night. The strict list is exactly the set of 370 VI/25 observing (night-of) dates, so a plate whose published date is a UT date falls outside it unless that UT date is also an observing night. This is a comparison of public files, not of Doherty's code. It is offered as a cross-check, not as a criticism.

### 4. Concentration: no single plate dominates, but the result is fragile

`scripts/11_concentration.py` → `results/concentration_summary.csv`, `results/concentration_count_drops.csv`, `results/concentration_lopo_*.csv`, `results/concentration_lono_*.csv`

* **The published binary test** ("any transient that day", RR 1.45, p 0.008) is not carried by any one plate or night. Leaving out any single plate gives RR 1.42–1.45 (p 0.008–0.013); leaving out any single observing day gives RR 1.42–1.45 (p 0.008–0.012). But dropping the **5 most influential of the 54 in-window observing days** makes it non-significant (p > 0.05), and 19 bring the RR to 1. Because the outcome is binary per day, each in-window day carries the same weight. On corrected dates the test is already non-significant and stays so under every single-plate or single-day removal (p 0.23–0.30).
* **Count-based effects** (mean transients per day in vs out of the window; the IRR family) are carried by about **5 large plates**: XE435 (1,218 transients), XE429 (850), XE499 (799), XE296 (752) and XE497 (607). Removing them moves the mean-count ratio from 1.60 to 1.26 on published dates and from 1.31 to **0.99** on corrected dates (not a pre-stated step). Four of the five are at Galactic latitude 51–79°. With the negative-binomial dispersion estimated, none of the count effects is significant (p 0.31 published, 0.55 corrected), while the same data with dispersion fixed at 1 give p < 1e-4. This is the same point as the NB note above.
* The leave-one-out ranges and fragility counts are descriptive. No extra p-values are claimed.

### 5. Galactic latitude drives transients per plate, but not the window effect

`scripts/12_plate_properties.py` → `results/plate_property_spearman.csv`, `results/plate_window_regression.csv`

* **Pre-stated family**: Spearman correlation of transients per plate with 12 plate properties, Holm-corrected. The strongest by far is **|Galactic latitude|** (ρ = +0.55, Holm p < 1e-4); star density (SAO stars on the plate) is the same effect (ρ = −0.43). Median transients per plate rise from 36 at |b| < 10° to 200 at |b| > 60°. Year (ρ = +0.16) and Moon altitude at mid-exposure (ρ = +0.13) are weak but survive Holm. Seeing, exposure, plate grade, scan order, local hour, Sun altitude, Moon illumination and field altitude do not. A latitude dependence is expected for any search for sources with no catalogue counterpart, since crowded fields suppress such candidates; it is reported here as a property of the list, not as a new discovery.
* **Confound check.** Plate-level regression of log(transients) on the window indicator: published dates ×1.22 (p 0.043) raw, ×1.17 (p 0.070) adjusted for the properties and year; corrected dates ×1.11 (p 0.36) raw, ×1.12 (p 0.27) adjusted. The plate properties neither create nor hide the window effect. The date labelling moves it more than any covariate does.

### 6. Geomagnetic activity (post hoc, approximate)

`scripts/13_kp_year_check.py` → `results/kp_year_check.csv`. Cann 2026 (arXiv:2604.04950) reports a Kp dose-response for transient days; in an approximation of that method (not Cann's pipeline), the Kp association disappears once calendar year is controlled for (Kp OR per unit 0.92, p 0.13 published; 0.99, p 0.88 corrected), consistent with survey intensity varying with the solar cycle.

## What is NOT claimed

* That the VASCO transients are or are not real, or are or are not related to nuclear tests, satellites or anything else. The only claims are about the date labels and about how the published statistics depend on them.
* That the association has been disproved or explained away. Corrected dates make it much weaker and fragile, and a residual excess remains under some nulls.
* That the original authors made a careless error. The date convention is not documented in the DSS header, and the SVO list inherited it.
* That the one-day offset was first found here. Doherty's v2.0.0 correction came first.
* Asteroid evidence covers 23 SVO plates. The others rest on the VI/25 night-date rule, which the asteroids support without exception so far.
* Not peer reviewed. AI-assisted, with the conclusions reviewed by me.

## Data and code layout

| path | what |
|---|---|
| `data/plate_times_corrected.csv` | the corrected time for each of the 635 plates, with evidence |
| `data/asteroid_checks.csv` | asteroid tests (methods A, B and C), including plates not shifted and inconclusive cases |
| `scripts/01_download_public_data.py` | downloads VI/25, SVO per-plate times (positions with `--positions`) and Doherty's files (pinned commit) into `downloads/` (git-ignored) |
| `scripts/02_hour_angle_check.py` | hour-angle residuals → `results/hour_angle_check.csv` |
| `scripts/03_asteroid_check.py` | one-plate, one-asteroid check |
| `scripts/04_build_corrected_table.py` | builds `data/plate_times_corrected.csv` |
| `scripts/05_nuclear_rerun.py` | nuclear-window reruns → `results/nuclear_rerun_*.csv` |
| `scripts/06_shadow_test.py` | Earth-shadow method note → `results/shadow_test*.csv` |
| `results/nuclear_variants_referee_check.csv` | the independent referee's final numbers |
| `scripts/07_fetch_dss_headers.py` | DSS header keywords per plate → `downloads/dss_headers/` (git-ignored) |
| `scripts/08`–`13` | "Further patterns" section: schedule-only test, convention blocks, strict-date trace, concentration, plate properties, Kp/year |
| `results/schedule_only_*.csv`, `date_convention_*.csv`, `doherty_strict_dates_trace.csv`, `concentration_*.csv`, `plate_property_spearman.csv`, `plate_window_regression.csv`, `kp_year_check.csv` | their outputs |
| `results/pilot1/`, `results/belt_pilot/`, `results/shadow_exploration/` | earlier exploratory runs |
| `reference/` | analysis code as it was run for the earlier pilots (machine-specific paths replaced by `./work`; not one-command reproducible) |

Third-party data are not redistributed. Sources:
* SVO `vanish-bruehl26` (https://svocats.cab.inta-csic.es/vanish-bruehl26/)
* VizieR VI/25 (Palomar plate data)
* STScI Digitized Sky Survey (cutouts)
* JPL Horizons and `sb_ident`
* Doherty's `VASCO-ML` repository, at a pinned commit

Please follow each source's terms and acknowledgement requests. Requires Python 3.10+ with the packages in `requirements.txt`. Results were generated on 2026-12-19.

## Related work

* Bruehl & Villarroel 2025, Sci Rep 15:34125 (nuclear-test association)
* Doherty 2026, arXiv:2604.00056, and `VASCO-ML` v2.0.0 (corrected times)
* Watters et al. 2026, arXiv:2601.21946 (PASA)
* Cann 2026, arXiv:2604.04950 (geomagnetic activity)
* Villarroel et al. 2026 (response), arXiv:2602.15171

## Cite

See `CITATION.cff`. Please also cite the SVO archive, the VASCO papers whose data this uses, and Doherty's `NEW_UT` release.

## Contact

Open an issue on this repository, or email nicholascraighernandez@gmail.com.
