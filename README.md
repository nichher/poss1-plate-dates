# POSS-I plate dates in the VASCO / SVO transient list

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25549665-blue)](https://doi.org/10.5281/zenodo.25549665)

**Short version.** For about 470 of the 635 POSS-I plates in the public SVO list `vanish-bruehl26` (471 plates, about 80% of the 107,875 transients), the published UT start time is **one day early**. The time of day is UT, but the date is the local "night of" date at Palomar. Five more plates have a wrong month or year. This repository is an **independent confirmation** of corrections published earlier by J. Omps (2026-10-15) and D. Doherty (VASCO catalogue v2.0.0, `NEW_UT`, 2026-12-10), after a note by R. P. Burke (2026-08-20). It adds per-plate evidence from asteroids recorded on the plates, and it reruns Bruehl & Villarroel (2025) with corrected dates. On correct UT dates their pre-specified ±1-day nuclear-test window is no longer significant (RR 1.20, 95% CI 0.90–1.61, p ≈ 0.2, against the published RR 1.45, p = 0.008). The association is much weaker and fragile. It is not disproved. At least 7% of the list are ordinary stars: 4,840 listed at the wrong position and 2,695 that moved ("Misplaced ordinary stars" and "Moved stars" below). Separately, a test of the geostationary belt on 52 POSS-I plates finds no sign of flashes from objects there ("Geostationary-belt test (60 plates)" below).

> **Version 1.0.1 corrects five plate dates** (XE098, XE128, XE217, XE498, XE603) and withdraws our statement that Doherty's v2.0.0 has typos on them. v2.0.0 was right and we were wrong. Found by GitHub user [anthonymerx](https://github.com/nichher/poss1-plate-dates/issues/1). No conclusion changes. See "Corrections" below.

**Also in this repository (added 20-22 December 2026):**

* **Ordinary stars in the list:** 2,695 that moved between the two surveys and 4,840 listed at wrong positions, about 7% of all entries.
* **Two glass copies:** about 82% of the remaining marks are on both copies of the plates, about 17% on only one.
* **Earth-shadow and test-date checks, some preregistered:** no shadow deficit over the whole sky and no significant excess at test dates. Several of these tests are inconclusive, and a hint of a deficit in the original authors' region remains open.
* **What did not work:** tests with too little power, an unusable set of German plates, and corrections of our own earlier statements.

Author: Nicholas Hernandez (ORCID [0009-0006-0642-0016](https://orcid.org/0009-0006-0642-0016)).
This work was prepared with an AI research assistant (Claude, Anthropic), which wrote and ran most of the code and drafts. An independent re-analysis with separate code checked the main numbers (see "Independent check" below). Nothing here has been peer reviewed. **Please check it** and tell me where it is wrong (open an issue).

## Corrections (version 1.0.1, 2026-12-22)

GitHub user [anthonymerx](https://github.com/nichher/poss1-plate-dates/issues/1) reported that our table was wrong for five plates and that Doherty's v2.0.0 has the right dates. We tested the claim and it is correct on all five. **We withdraw our statement that v2.0.0 copies VI/25 typos on these plates.** Its dates are right. For XE098 and XE128 it even corrects a misprint in VI/25. We apologise to D. Doherty for the wrong statement.

| plate (log number) | version 1.0.0 (UT) | **corrected (UT)** | what is wrong in the source | asteroids, version 1.0.0 date | asteroids, corrected date |
|---|---|---|---|---|---|
| XE498 (E1079) | 1954-04-01 08:48 | **1954-06-01 04:48** | DSS month. VI/25 prints start "May 31" and end "April 1" | 0 of 12 | **6 of 8** |
| XE128 (E673) | 1955-02-14 09:14 | **1953-02-14 09:14** | year, in DSS and VI/25 | 0 of 2 | none testable; 2 trails by eye |
| XE603 (E933) | 1953-01-01 08:43 | **1954-01-01 08:43** | DSS year (New Year's night) | 0 of 3 | none testable; 6 trails by eye |
| XE217 (E115) | 1952-08-22 05:32 | **1950-05-16 05:03** | DSS date, which is that of plate E570 | none on the plate | 1 predicted at V 19.4, not seen |
| XE098 (E1425) | 1955-03-17 11:15 | **1955-05-17 07:15** | month, in DSS and VI/25 | none usable | none usable |

* **Plate sequence** (`scripts/14_sequence_check.py`). Plates were numbered in the order they were taken. The version 1.0.0 dates of these five plates, and of no others among the 635, fell outside their neighbours' dates, by 58 days to 2.3 years. With the corrected dates, no plate is out of order. The test finds a wrong month (600 of 635 plates) or year (634), but it would catch only about a third of one-day errors. Outside the list, VI/25 misprints one more plate: XE787 (E1010), November 1954 for March.
* **Asteroids** (`scripts/15_asteroid_date_pairs.py`, `scripts/16_asteroid_figure.py`). Counts are places empty on POSS-II where POSS-I shows a source of 7σ or more, by a rule set before looking, with the same limit (V 18.6) for both dates. (Our first run used positions for the centre of the Earth, up to 8″ off. We repeated it for Palomar with the same rule; the counts for XE498 did not change.) The false-hit rate at random places is about 1%. The rule leaves nothing to test at the corrected dates of XE128 and XE603, because every place there has something within 14″ on POSS-II. A looser rule, the issue's own, gives 1 of 1 and 1 of 3, against 0 of 2 and 0 of 7. On XE603 that is no better than chance, so the counts alone do not settle these two plates. The images do: at the corrected dates the asteroids are trails with the predicted place, length and direction, and at the old dates the predicted ones are missing, including one of V 15.5 on XE603.
* **XE217 and XE098 rest on the log alone**: the plate sequence, the logged start time and the logged hour angle. No asteroid that is bright enough and has a precise enough position is on them at either date.

![Left: predicted tracks at the corrected dates, with trails on POSS-I. Right: predicted tracks at the other dates, empty](results/asteroid_date_pairs.png)

**What went wrong.** We wrote that the hour angle had decided three of these plates. The hour angle fixes only the sidereal time. A date two months off with a clock time four hours off gives almost the same hour angle, and so does a wrong year. For XE098 and XE498 the DSS clock time is exactly four hours later than the logged start, which is what one gets by adjusting the time to a wrong month, so using it to support the month was circular, as the issue suspected. For XE217 the hour angle did not fit our date at all (7 hours off) and we kept the published date by default. For XE098 and XE128 the night-date rule passed a misprint shared by VI/25 and DSS. At the corrected dates all five hour angles fit within 1 minute.

**What changes.** 471 plates are one day early (not 474), and five have a wrong month or year. **No conclusion changes.** The main nuclear-test result on corrected dates is RR 1.20 (0.90–1.61), p 0.23, before 1.20 (0.89–1.60), p 0.24. Most changes are in the second or third digit. The largest that matter are in the season-matched nulls, which move towards the published claim: p 0.031, 0.059 and 0.053, before 0.034, 0.075 and 0.088. The Earth-shadow results at geostationary height are identical. All changed numbers: [`results/v1.0.1_old_and_new_numbers.csv`](results/v1.0.1_old_and_new_numbers.csv). The preregistered files are left as frozen. The moved-star search was not rerun: two years of motion shift most of its stars by 0.1–0.2″, against a 3″ match radius.

**Also changed.** XE389 now starts at 06:36 UT, the logged time, not the DSS time of 07:00 (same date): asteroid 40431 left its trail there. The observing-calendar test no longer counts two nights that exist only as misprints in VI/25.

## Credit: others corrected the dates first

* **Justin Omps** published corrected times on 2026-10-15 ([Zenodo, 10.5281/zenodo.23405424](https://doi.org/10.5281/zenodo.23405424); version 1.1: 10.5281/zenodo.23420179). He finds 472 of the 635 plates exactly one day early, checks 31 asteroids at the corrected positions, and tests for an Earth-shadow deficit within plates (observed/expected 0.98, 90% range 0.90 to 1.31).
* **Ryan P. Burke** described the header's date convention earlier still, in a note dated 2026-08-20 ([historical-plate-transient-analysis](https://github.com/RyanPBurke/historical-plate-transient-analysis)), as credited by Omps.
* **D. Doherty** released `vasco_catalog_v2.0.0.csv` in `dca-doherty/VASCO-ML` on 2026-12-10. Its `NEW_UT` column "replaces the plate observation times of v1.x with corrected values", and its README says that date-based analyses should use the v2.0.0 times.

Please cite these for the correction. Until 2026-12-23 this section credited only Doherty as the first: we had not found the work of Omps and Burke. That was our omission. This repository does not claim to have found the error first.

What this repository adds:
* a further independent check of the direction and mechanism of the offset, plate by plate, with our own asteroid checks and code;
* a per-plate table that agrees with `NEW_UT` on the date of all 635 plates (since version 1.0.1; see "Corrections");
* the quantified effect on the Bruehl & Villarroel (2025) result, which used the old times.

## What the plate times are

* **Mechanism.** The SVO time is the DSS header `DATE-OBS`. For 471 plates, its date equals the night date in the Palomar plate log (VizieR VI/25, column `Obs`), which is the local evening date. Its time of day equals the VI/25 local start time + 8 h, which is UT (Palomar used PST = UT−8; this holds for 626 of 635 plates, with no daylight-saving offsets). Every plate started between dusk and dawn, so the true UT date is one day after the night date. Read as a UT timestamp, the published time is a day early.
* **Example.** XE615 is listed at 1955-04-20 06:09 UT. It was exposed at 22:09 PST on the evening of 20 April, which is 1955-04-21 06:09 UT.
* **Not one rule per year.** The offset has to be decided plate by plate. Shifted plates by year (shifted / total): 1949 1/6, 1950 84/84, 1951 68/69, 1952 52/52, 1953 0/145, 1954 132/138, 1955 117/117, 1956 15/15, 1957 2/4 (published year; the five plates with a wrong month or year are left out). Asteroids show plates with a correct SVO date in 1949 (XE363, XE464, XE468, XE471, XE472), 1953 (XE307, XE309, XE526, XE551), 1954 (XE473) and 1957 (XE554). Why some plates carry the UT date and others the night date is unknown.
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

Shift a plate by +1 day where the SVO date equals the VI/25 night date. Leave it where the SVO date is already the UT date. Five plates have a wrong month or year in the DSS header (XE098, XE128, XE217, XE498, XE603). Their start is the VI/25 local start time on the night that keeps the plate-number sequence. Asteroid evidence overrides the rule where they disagree; currently they never disagree. Result: **471 plates shifted by one day** (87,633 of 107,875 transients) and **5 plates given another month or year** (1,041 transients).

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
* On the calendar date, the two agree on all 635 plates: the same 471 shifted by one day, the same 159 left alone and the same five moved to another month or year. Version 1.0.0 disagreed on those five and was wrong ("Corrections").
* On the time of day, XE176, XE274, XE342, XE400 and XE484 differ by one hour (we keep the DSS time, v2.0.0 has the VI/25 log time). The start times of the blue plates favour the DSS time for XE176, XE274 and XE484 and the log time for XE342 and XE400. The dates are not affected. Check these plates if an hour matters to you.

## Effect on the published nuclear-test association

Bruehl & Villarroel (2025, Sci Rep 15:34125) and Doherty (2026, arXiv:2604.00056) find more transients on days within one day of an atmospheric nuclear test. The authors' daily file (`merged_validation_data_2.csv` in Doherty's public repo) uses the published dates: its daily counts equal counts rebuilt from the SVO list on all 2,718 days. The table below reruns their tests with their own test list and window flags (124 test days, 347 window days), changing only the plate dates (`scripts/05_nuclear_rerun.py`, `results/nuclear_rerun_tests.csv`, `results/nuclear_rerun_sensitivity.csv`):

| statistic | published | rerun, published dates | rerun, corrected UT dates (v1.0.1) | Doherty v2.0.0 `NEW_UT` |
|---|---|---|---|---|
| relative risk, window ±1 day (95% CI) | 1.45 (1.10–1.90) | 1.45 (1.10–1.90) | **1.20 (0.90–1.61)** | 1.20 (0.90–1.61) |
| χ² p | 0.008 | 0.008 | **0.23** | 0.23 |
| Mann–Whitney p | 0.007 | 0.007 | 0.21 | 0.21 |
| day-label shuffle p | 0.006 | 0.008 | 0.13 | 0.13 |
| block shuffle 30/60/90 days p | .036/.034/.053 | .036/.037/.051 | .19/.19/.20 | .20/.19/.21 |
| calendar-shift null p | not reported | 0.049 | 0.21 | 0.21 |
| "1 day after a test": RR (p) | 1.68 (sig.) | 1.68 (0.010) | 1.15 (0.57) | 1.15 (0.57) |
| "2 days after a test": RR (p) | n.s. | 1.14 (0.58) | 1.69 (0.009) | 1.69 (0.009) |

The published numbers reproduce exactly. Since the two sets of dates are now the same, the last two columns differ only by random draws. Our block-shuffle p-values are close to Doherty's reported values but not identical, because his block implementation is not public.

**Reading it.** On correct UT dates, the pre-specified ±1-day test is no longer significant (RR 1.20, CI 0.90–1.61, p ≈ 0.2). The published p = 0.008 does not survive the date correction: it depends on a one-day labelling choice that the paper did not specify. The evidence is much weaker, but it is not disproved. Some residual excess remains:

* **Season-matched nulls.** These are stricter than the authors' tests. They compare the window with nearby days of the same season, which respects the Moon and weather cycle of the observing schedule. Corrected dates give p 0.03–0.06: window vs days 2–30 days from a test p 0.031, 2–15 days p 0.059, window shifted by 5–60 days p 0.053. (Version 1.0.0 had 0.034, 0.075 and 0.088.) The published dates give p 0.0002–0.009.
* **A "+2 day" lag.** On corrected dates, "2 days after a test" gives RR 1.69, p 0.009. This is post hoc: it is one of 5–6 lags examined, and no mechanism for a two-day lag has been proposed. A window of [0, +2] days, chosen after seeing the lag profile, gives RR 1.39, χ² p 0.022, calendar-shift p 0.072.
* **Local-night labelling.** Labelling every plate with its local evening ("night-of") date, which some will call the natural night label, gives RR 1.39, χ² p 0.02, calendar-shift p 0.07. A night-of date is not a UT date, and the published file mixes the two conventions.

**Why a ±1-day window does not protect against a one-day error (the edge-day mechanism).** A tolerant window makes a statistic insensitive to timing errors only if the signal is spread across the window. Here the whole excess sits on one edge day, "+1 day after a test" (RR 1.68, while −1, 0 and +2 are 1.29, 1.37 and 1.14). Relabelling about 80% of observing nights by +1 day is equivalent to asking the old data about lags [−2, 0] instead of [−1, +1]. The +1 spike becomes a +2 spike, made of the same nights, and leaves the window. So p moves from 0.008 to about 0.2 under a one-day relabelling. That fragility is itself the main finding.

**Robustness to ambiguous plates.** About 18 plates are ambiguous between methods. Leaving all of them unshifted gives RR 1.28, p 0.088. Assigning them at random (2,000 draws) gives p 0.08–0.24 (5–95%), never below 0.05. With the version 1.0.1 dates (17 such plates; XE128 is no longer one) the result is the same.

### Independent check

*This section and its table are as they were for version 1.0.0 (474 plates, five of them now corrected). The referee's row for Doherty's v2.0.0 is what the corrected table gives now.*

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
* **Corrected dates.** With the dispersion estimated, corrected dates give p ≈ 0.3: p 0.28 with the file's cloud column, and p 0.29 with the NOAA series (0.32 and 0.33 in version 1.0.0).
* **Cloud covariate.** The `cloud_cover_estimate` column in the daily file appears to be synthetic: it equals a monthly seasonal mean plus small random noise. Doherty's repository also holds the real NOAA San Diego daily series. With the real series and the dispersion estimated, the original dates give p 0.023. On corrected dates the result is about 0.28 with either series. The estimated-dispersion p on the original dates swings with the choice of covariates (with no covariates it is 0.31), so I do not quote a single value for it.
* **The "sunlit-only" model.** I could not reproduce the sunlit-only IRR of 3.98 from the stated rule. Only about 450 of 107,875 transients lie within 8.5° of the geocentric antisolar point (349 with corrected dates), and dropping them leaves the IRR unchanged (2.08). I would welcome a correction if I have misread the method.

**Caveat for every version.** "At least one transient on a day" is almost the same as "POSS-I observed that night", because every plate has transients. These tests mostly ask whether Palomar's observing nights, which follow the Moon and the weather, line up with test dates.

To run: `python scripts/01_download_public_data.py --positions`, then `scripts/02_hour_angle_check.py`, `04_build_corrected_table.py` and `05_nuclear_rerun.py` (about a minute after the downloads).

## Method note (low power): Earth shadow and geostationary belt

* **Earth shadow** (`scripts/06_shadow_test.py`, `results/shadow_test.csv`; variants in `results/shadow_exploration/`). Our rotation null keeps each plate's transient count fixed, so it tests only for a deficit *within* plates (fewer transients in the shadowed part of a plate than elsewhere on it). It cannot detect plate-wide suppression, which the published test also measures (thanks to B. Villarroel for pointing this out). It finds no within-plate deficit with either set of times (427 vs ~422–445 expected, original times; 310 vs 329, corrected). The pooled test of Villarroel et al. (2025), run on the same list, gives a ~40% deficit with either set of times (31–47%; 7.6σ with Poisson errors at the original start times, matching theirs). Neither error bar settles it. Resampling plates gives 1.0–1.6σ, but simulations show that test has only about 30% power for a 40% deficit with five umbra plates, so it is uninformative and **not** evidence against a shadow deficit (corrected 2026-12-21; an earlier version of this note read it that way). The Poisson 7.6σ is not a valid significance either: plate-to-plate scatter alone exceeds 7.6σ in about 16% of simulated surveys with no shadow effect, and in 48% when the simulated plates follow the real dependence of counts on RA. XE472 and XE532 lie in a strip at RA 38–60° where plates far from the shadow are just as sparse; against plates at the same RA the full-list ratio is 0.88–0.92 with a 95% range of about 0.3–1.8, so right ascension accounts for most of that deficit and the rest cannot be measured (post hoc; **corrected 2026-12-21**: we first gave 0.95–1.02 and wrote that the deficit disappears, which was an error in our count). In the region used by the authors (RA 100–250°, Dec > 3°) a deficit remains near 15,000–20,000 km altitude, on 5–10 plates, also against plates at similar RA (ratio about 0.45–0.65, p about 0.01–0.03 at one altitude). Over all 18 altitudes it is not significant: our planned test gives p 0.12 but has little power, and a stronger rank-based test with RA matching gives p 0.06, or 0.10–0.11 without the moved stars described below (post hoc). It is a hint, not a detection and not a refutation. See `results/shadow_round4/` (corrections), `results/shadow_round3/` for the first version of these tests and `results/shadow_recheck/` (write-up, tables and notes on the related literature); `python -I scripts/shadow_recheck/run_shadow_recheck.py` regenerates its tables from public data in about 2 minutes.
* **Geostationary belt.** The 8-plate pilot that was here has been superseded by the 60-plate test in "Geostationary-belt test (60 plates)" below; its files were removed (they remain in the git history).
* **Earlier orbital-signature pilot** (`results/pilot1/`, code in `reference/pilot1_orbital_signatures/`): exploratory, with null results.

## Further patterns (added 2026-12-20)

These are follow-up checks made after the main analysis above. Each is labelled **post hoc** where it was chosen after seeing the data. None of them is a confirmatory test, and none of them changes the plate-date correction. Scripts `07`–`13` reproduce every number here from public downloads (`python scripts/01_download_public_data.py --positions`, then `python scripts/07_fetch_dss_headers.py`, then any of `08`–`13`; each runs in seconds except 07, which takes a minute or two).

### 1. The observing calendar alone gives the same result and the same lag peak (post hoc)

`scripts/08_schedule_only_test.py` → `results/schedule_only_test.csv`, `results/schedule_only_lags.csv`

This uses **no transient data**: only the VI/25 observing nights (with the misprinted nights of XE128 and XE098 put right; plates not fully in the south, as in Watters et al.) against the authors' own ±1-day window flags. A day counts as "observed" if any such plate was taken.

| day label for the same nights | observing days in window | RR (95% CI) | χ² p | calendar-shift p | peak lag (RR) |
|---|---|---|---|---|---|
| night-of date (VI/25 `Obs`) | 52 | 1.37 (1.04–1.81) | 0.026 | 0.081 | +1 day (1.67) |
| UT date (night-of date + 1 day) | 46 | 1.18 (0.88–1.58) | 0.27 | 0.22 | +2 days (1.66) |

* **Prior work.** Watters et al. 2026 (arXiv:2601.21946, §6.3) first made this schedule-only comparison and reported RR 1.35, p 0.03, concluding that the observing schedule itself is correlated with the test dates. With VI/25 as printed, the first row gives RR 1.36, p 0.030 on 313 observing days, which reproduces their number (312 in theirs). Two of those days are misprints and are no longer counted (311). Bruehl & Villarroel (2025) reported that the transient excess peaks one day after a test.
* **What is added here.** The schedule-only result depends on the day label in the same way the transient result does. With night-of dates it is RR 1.37, p 0.026, with its lag peak at +1 day. With UT dates it is RR 1.18, p 0.27, with the peak at +2 days. The transient counts behave the same way (peak RR 1.68 at +1 on published dates, 1.69 at +2 on corrected dates; see above).
* **Bearing on both sides.** For the original paper: the "+1 day after a test" peak is already present in the calendar of observing nights, before any transient is counted. For the critique: the statement that the schedule is significantly correlated with the tests holds with night-of dates but not with UT dates. Its broader point, that the transient test largely tracks the observing schedule, is unaffected, because the two move together under either label.
* **Caveat.** This was chosen after seeing the transient lag profiles. It rests on exact reproductions of published numbers, not on a new p-value.

### 2. The date convention runs in calendar blocks

`scripts/09_date_convention_blocks.py` → `results/date_convention_runs.csv`, `results/date_convention_exceptions.csv`, `results/date_convention_crosstabs.csv`

Sorted by night date, the 630 plates without a wrong month or year form only 10 runs of the two conventions (210 runs in DSS scan order):

* **UT date (already correct):** 1949-11-18 to 11-24 (the first 5 survey plates); 1953-01-08 to 1954-01-04 (147 plates through the night of 1954-01-02, then 4 more on 1954-01-04); 1957-04-27 (2 plates).
* **Night-of date (one day early as UT):** 1949-12-21 to 1952-12-21, 1954-01-27 to 1956-06-02, and 1957-12-19.
* **Plates that break a block:** **XE389** (1951-06-27), an isolated UT-dated plate whose DSS time (07:00) is 24 minutes later than the logged start; with the logged time the hour angle fits (residual 0.8 min); **XE113** (1954-01-03), the only night-dated plate inside the 1953 block (hour angle favours the shift, but hour angles are not an independent clock here). **XE389 is now settled:** asteroid 40431 left a trail at the predicted place on 1951-06-28 and nothing is there for a day later (figure in "Corrections"). **XE113 is still an open asteroid check**: no asteroid brighter than V 18.6 is on it at either date.
* DSS scan order, DSS plate grade and `SCANNUM` do not predict the convention. The pattern looks tied to periods of the observing log or to how they were transcribed, not to the plates or scans. That is speculation; there is no observer or logbook field to test.

### 3. A trace of the convention in a published pipeline (neutral note)

`scripts/10_strict_date_trace.py` → `results/doherty_strict_dates_trace.csv`

Doherty's `VASCO-ML` repository (README and `STATISTICAL_METHODS.md`, pinned commit) restricts its ML decile analysis to 370 "strict" POSS-I observation dates (`poss_i_observing_dates_strict.csv`), leaving out "7,942 on 34 dates outside the strict list". Matching the published SVO plate dates against that list reproduces those numbers exactly: 34 dates, 7,942 transients, 74 plates. **72 of the 74 plates are the UT-dated plates** of section 2 (62 from 1953, 5 from 1949, 4 from 1954, 1 from 1951; one of the 1953 plates is XE603, whose published year is wrong). The other 2 are the 1957-12-19 plates, which fall after the end of the list. The remaining 88 UT-dated plates are kept only because their UT date happens to be another listed observing night. The strict list is exactly the set of 370 VI/25 observing (night-of) dates, so a plate whose published date is a UT date falls outside it unless that UT date is also an observing night. This is a comparison of public files, not of Doherty's code. It is offered as a cross-check, not as a criticism.

### 4. Concentration: no single plate dominates, but the result is fragile

`scripts/11_concentration.py` → `results/concentration_summary.csv`, `results/concentration_count_drops.csv`, `results/concentration_lopo_*.csv`, `results/concentration_lono_*.csv`

* **The published binary test** ("any transient that day", RR 1.45, p 0.008) is not carried by any one plate or night. Leaving out any single plate gives RR 1.42–1.45 (p 0.008–0.013); leaving out any single observing day gives RR 1.42–1.45 (p 0.008–0.012). But dropping the **5 most influential of the 54 in-window observing days** makes it non-significant (p > 0.05), and 19 bring the RR to 1. Because the outcome is binary per day, each in-window day carries the same weight. On corrected dates the test is already non-significant and stays so under every single-plate or single-day removal (p 0.22–0.29).
* **Count-based effects** (mean transients per day in vs out of the window; the IRR family) are carried by about **5 large plates**: XE435 (1,218 transients), XE429 (850), XE499 (799), XE296 (752) and XE497 (607). Removing them moves the mean-count ratio from 1.60 to 1.26 on published dates and from 1.31 to **0.99** on corrected dates (not a pre-stated step). Four of the five are at Galactic latitude 51–79°. With the negative-binomial dispersion estimated, none of the count effects is significant (p 0.31 published, 0.55 corrected), while the same data with dispersion fixed at 1 give p < 1e-4. This is the same point as the NB note above.
* The leave-one-out ranges and fragility counts are descriptive. No extra p-values are claimed.
* **Correction (2026-12-22).** 442 of the 752 entries on XE296 are misplaced ordinary stars, so it no longer belongs among the five largest window plates (XE261 takes its place). Without the misplaced stars the mean-count ratio with five plates removed is 1.31 on published dates instead of 1.26, and 1.00 to 1.04 on corrected dates instead of 0.99, depending on which stars are removed. The reading is the same.

### 5. Galactic latitude drives transients per plate, but not the window effect

`scripts/12_plate_properties.py` → `results/plate_property_spearman.csv`, `results/plate_window_regression.csv`

* **Pre-stated family**: Spearman correlation of transients per plate with 12 plate properties, Holm-corrected. The strongest by far is **|Galactic latitude|** (ρ = +0.55, Holm p < 1e-4); star density (SAO stars on the plate) is the same effect (ρ = −0.43). Median transients per plate rise from 36 at |b| < 10° to 200 at |b| > 60°. Year (ρ = +0.16) and Moon altitude at mid-exposure (ρ = +0.13) are weak but survive Holm. Seeing, exposure, plate grade, scan order, local hour, Sun altitude, Moon illumination and field altitude do not. A latitude dependence is expected for any search for sources with no catalogue counterpart, since crowded fields suppress such candidates; it is reported here as a property of the list, not as a new discovery.
* **Confound check.** Plate-level regression of log(transients) on the window indicator: published dates ×1.22 (p 0.043) raw, ×1.17 (p 0.076) adjusted for the properties and year; corrected dates ×1.11 (p 0.36) raw, ×1.11 (p 0.28) adjusted. The plate properties neither create nor hide the window effect. The date labelling moves it more than any covariate does.

### 6. Geomagnetic activity

Cann 2026 (arXiv:2604.04950) reports fewer transient days after geomagnetic storms. The plate log alone gives the same trend (Z -3.41 against -3.39), and per plate we find no evidence for a storm effect (-2.3% per Kp unit, 95% CI -7.9 to +3.6).
Paper, code, all variants and limits: [`results/geomagnetic/`](results/geomagnetic/README.md). It replaces our earlier approximate check (`scripts/13_kp_year_check.py`), which put the trend down to calendar year alone.

## Geostationary-belt test (60 plates)

Added 2026-12-20. This replaces the 8-plate pilot that was described in an earlier version of this README. Code in `scripts/belt/`, results in `results/belt/`. It is a test on independent candidate lists built from the DSS scans, not on the VASCO/SVO list.

> **Correction, 2026-12-21.** The candidate lists below contain ordinary stars that moved more than 5″ since the 1950s (7–51% of each level). With them removed, no conclusion changes. New numbers: "Correction" at the end of this section.

**Short version.** There is no sign of a population of flashes in the geostationary (GEO) belt on the 52 testable belt plates. In the narrow strip where a stationary object would have to appear (±0.05° about the belt), the two fair tests give 0.90–1.04 of the expected count, with p (for an excess) of 0.53–0.96 at the four clean candidate levels. There is no excess of candidate pairs lined up along the belt, and no within-plate shadow deficit on the four plates where the belt is shadowed (a pooled-control version gives no deficit either, but rests on 2–3 plates). Along the way we found a plate-frame effect that makes a simple rotation null give false "belt" excesses of 4–15%.

### Why the belt, and prior work

* Villarroel et al. proposed that some POSS-I transients could be sunlight glints from objects in geosynchronous orbit, and that two signatures would point that way: several point-like transients aligned along a line within one exposure, and a deficit of transients inside Earth's shadow (Villarroel et al. 2022, Acta Astronautica 194:106, "A glint in the eye"; Villarroel et al. 2025, PASP 137:104504, "Aligned, multiple-transient events in the First Palomar Sky Survey"). The 2025 paper shortlists candidate alignments of 3–5 transients and reports a deficit of transients in Earth's shadow at 42,164 km (about 22σ against hemispheric shadow coverage and about 7.6σ against a plate-based coverage estimate). This test builds on their idea.
* Seen from Palomar, the geostationary belt lies at topocentric Dec −5.1° to −5.4°. The published transient lists stop short of it: Solano et al. (2022, used by Villarroel et al. 2025) reaches Dec −3.3° and the SVO list `vanish-bruehl26` reaches −3.15°. As far as we found, no published analysis has tested the belt plates themselves. Hayes (arXiv:2604.04810) swept the full POSS-I footprint, which includes these plates; its abstract reports no belt test.
* So this test is complementary to Villarroel et al. It looks where a stationary population would have to be, with our own candidate lists. It does not test their shadow result, which uses different plates and a different list.

### What was done

* **Plates** (`scripts/belt/b1_plate_list.py` → `results/belt/plates.csv`). All 60 POSS-I red (E) plates whose centre is in the −6° row (J2000 Dec −8.5° to −3.5°); the belt crosses every one. Controls: 20 plates near Dec 0° with no belt in the field.
* **Excluded plates.** The 8 belt plates at Galactic latitude |b| < 10° (XE660–663, XE689–692) are excluded. In those crowded fields almost every detection lies within 5″ of some Gaia or Pan-STARRS star by chance, so the fraction left unmatched falls from about 9% to 0.2–1.8% (about 0 on XE691) and the method cannot find candidates there. That leaves **52 belt plates**.
* **Candidates** (`b2_extract_plates.py`, `b3_build_candidates.py`). Per plate, 37 DSS cutouts of 60′, detection, positions from the plate's own DSS plate solution, rejection of anything within 5″ of Gaia DR3 or Pan-STARRS1 DR1, a mask around bright stars and a tile-edge cut. Analysis disc: 2.9° radius (about 26 deg² per plate). Nested levels:

  | level | definition | candidates on the 52 belt plates |
  |---|---|---|
  | `loose` | no catalogue counterpart | 225,857 |
  | `strict` | + isolated, round, peak S/N ≥ 8, FWHM 1.5–5 px | 50,686 |
  | `strict_ir` | + no AllWISE source within 5″ | 47,094 |
  | `vasco_like` | + S/N ≥ 25, FWHM 2–6 px | 17,314 |
  | `vasco_like_noblue` | + nothing on the same-night POSS-I blue plate within 5″ (one exposure only, like VASCO's transients) | 9,216 |

* **Check against VASCO** (`b9_validate_xe615.py`, `results/belt/validation_xe615.csv`). On control plate XE615, 121 of the 127 SVO transients inside the disc have one of our `loose` candidates within 3″ (95%). The clean levels keep 62–73% of them (`vasco_like_noblue` 79, 62%). Our clean lists are 3–5 times denser than VASCO's on this plate, because we did not repeat their SuperCOSMOS comparison and visual vetting. Many of our extra candidates are stars that moved since the 1950s (half of the `vasco_like` level); the rest are presumably plate defects (see the correction at the end of this section). That lowers sensitivity, but it does not bias the matched tests below.
* **Belt geometry.** For each candidate, Δ = Dec (of date) − Dec of the belt at the candidate's hour angle at mid-exposure (topocentric, Palomar). The plates were taken within about 20° of the meridian, where the belt is nearly flat, so the unknown time of a flash within the exposure moves the computed belt by less than 0.03° (typically under 0.01°).
* **Times: corrected UT dates.** The belt test uses the corrected times of this repository: UT start = VI/25 night date + 1 day, at the local start time + 8 h (see "The rule used"). A one-day error would move the computed belt by less than 0.005°, but it would move the Earth-shadow position by about 1°. The DSS header dates of these plates follow the same pattern as in the main analysis: 52 of the 72 plates carry a date one day before the corrected UT date, 19 (from 1953 and 1957) carry the UT date, and one (XE666) has a wrong year. Known asteroids confirm the dates: in our first run, 29 cases had a numbered asteroid (1–1500, JPL Horizons) predicted inside one of 13 of these plates at both dates. In 21 of them one of our detections lies within 2″ of the prediction at the corrected time (on 10 plates, 6 of them belt plates); in none of them at one day earlier (`results/belt/asteroid_timecheck.csv`; the Horizons query script of that run is not part of this release). Compared with the times used in our first, local run (date chosen from the logged hour angle), one analysed belt plate (XE683) and two controls (XE584, XE587) moved by one day; XE584 is asteroid-confirmed in the main analysis.

### Results

**(a) No excess in the belt strip.** Observed vs expected candidates with |Δ| < 0.05°, summed over the 52 plates (p for an excess):

| level | sideband test | matched-position test | rotation null (biased, see below) |
|---|---|---|---|
| `strict` | 1033 / 1098.5 = 0.94 (p 0.96) | 1033 / 1040.9 = 0.99 (p 0.58) | 1033 / 1008.5 = 1.02 (p 0.25) |
| `strict_ir` | 958 / 1016.9 = 0.94 (p 0.96) | 957 / 965.4 = 0.99 (p 0.59) | 958 / 937.0 = 1.02 (p 0.27) |
| `vasco_like` | 356 / 366.5 = 0.97 (p 0.69) | 347 / 349.2 = 0.99 (p 0.54) | 356 / 343.4 = 1.04 (p 0.26) |
| `vasco_like_noblue` | 185 / 206.2 = 0.90 (p 0.91) | 181 / 182.5 = 0.99 (p 0.53) | 185 / 176.2 = 1.05 (p 0.26) |
| `loose` (mostly defects) | 4936 / 4913.6 = 1.005 (p 0.41) | 4925 / 4745.8 = 1.04 (p 0.07) | 4936 / 4565.5 = 1.08 (p 0.002) |

* **Sideband test** (`b5_sideband.py`, `results_sideband.csv`): the belt strip against strips 0.10–0.30° to either side on the same plate, scaled by the geometry of that plate. This removes broad structure in the plate.
* **Matched-position test** (`b6_matched.py`, `results_matched.csv`): the belt strip against the same strip of the plate frame on plates and parts of plates that do not contain the belt. It uses a straight east–west chord through the belt crossing, so its counts differ slightly from the curved-belt counts.
* The `strict` and `strict_ir` sideband ratios of 0.94 are a mild deficit (one-sided p 0.04 for a deficit), not seen in the matched test.

**Sensitivity.** The ±0.05° strip covers 29.2 deg² over the 52 plates. At 95%, the sideband test would detect an extra 23.7 `vasco_like_noblue` candidates (0.8 per deg² of belt) or 32.1 `vasco_like` candidates (1.1 per deg²). That is about **one extra flash per deg²**, roughly a quarter of the average density of the published VASCO transients (about 4–5 per deg²). Allowing for the 62–63% of VASCO transients that these two levels recover, the limit on VASCO-like flashes is about 1.3–1.8 per deg², roughly a third. A belt population as dense as the whole VASCO population is excluded.

**Orbits covered.** The ±0.05° and ±0.15° strips test stationary or nearly stationary objects (inclination ≲ 0.1°). The ±0.5° band, compared with the same plate strip on the control plates (`b7_broad_control.py`, `results_broad_control.csv`), reaches inclinations up to about 0.4°; there the ratios are 1.00 (`strict`), 1.01 (`vasco_like`) and 1.02 (`vasco_like_noblue`). Objects on more inclined geosynchronous orbits cross the belt plates only briefly and are not tested.

**(b) No excess of pairs aligned along the belt** (`b8_pairs_profile.py`, `results_pairs_conditional.csv`). Pairs of candidates inside the strip whose belt offsets agree within 3″, against the number expected for uniformly placed candidates given each plate's strip count. The four clean levels give 0.90–1.33 of expected at ±0.05°, ±0.15° and ±0.5°. The lowest p is 0.07 (`vasco_like`, ±0.05°: 33 pairs vs 24.9); all others have p ≥ 0.37. The `loose` level shows a 2–4% excess (p ≤ 0.0001 in the wider bands), as expected from line-like scratches and emulsion streaks. The unconditional pair counts in `results_band.csv` are inflated by the plate-frame effect and should not be used.

**(c) No within-plate Earth-shadow deficit** (`b4_rotation_tests.py`, `results_shadow_belt.csv`). Four belt plates have part of the belt inside Earth's shadow at GEO distance. Candidates are kept fixed and the shadow mask is rotated about the plate centre (500 rotations).

| plate | share of candidates in shadow | in shadow, observed / expected | p (deficit), all levels |
|---|---|---|---|
| XE701 (1953-09-06 UT) | 86% | `strict` 1046 / 1058.0, `vasco_like` 328 / 332.2, `vasco_like_noblue` 180 / 186.9 | 0.11–0.33 |
| XE673 (1954-03-07 UT) | 22% | `vasco_like` 161 / 182.8 | 0.14–0.28 |
| XE671, XE674 | 1–3% | small counts | 0.22–0.99 |

XE701 is almost entirely in shadow, yet its candidate counts are ordinary: `vasco_like` 380 (65th percentile of the 52 belt plates), `vasco_like_noblue` 215 (71st percentile). Glints of sunlight would be missing on this plate; they are not. With only one strongly shadowed plate, this part of the test is weak.

This rotation test cannot see suppression across a whole plate. The plate-level check is XE701's count (65th–71st percentile); a pooled-control comparison over the 52 plates gives a shadow/control ratio of 1.09–1.32 (no deficit), but it is carried by 2–3 plates (`results/shadow_recheck/pooled_shadow_belt.csv`).

### Methods caution: the plate-frame strip

* **The effect.** In our candidate lists, candidates are more common in a broad east–west strip through the middle of every plate, whether or not the belt is there. On the 25 plates whose belt crosses within 0.5° of the plate centre, the counts across ±0.8° of the belt run at a median 1.08 (`strict`), 1.11 (`vasco_like`) and 1.20 (`vasco_like_noblue`) times the rotation null, with individual 0.05° bins up to about 1.5. On the other 27 plates the same profile is 0.97–1.02. There is no peak at the belt itself: the two bins at Δ ≈ 0 are 1.27 and 1.25 for `vasco_like_noblue` on the central plates, no higher than their neighbours (`results/belt/profile.csv`). The cause is unknown (emulsion, plate holder, scanning or the DSS mosaic).
* **Why it matters.** A null test that only rotates the band about the plate centre moves the band out of that strip, so it under-predicts counts on plates whose belt runs through the middle. In the ±0.15° and ±0.5° bands it gives false excesses of 4–15% at every level (p 0.001–0.10; `results_band.csv`). For example, the ±0.5° `vasco_like_noblue` band has 2,050 candidates against 1,779 from rotations (1.15, p 0.001). The sideband and matched-position tests remove these excesses: ±0.15° sideband ratios are 0.99–1.01 (p ≥ 0.28), and the ±0.5° band is 1.00–1.02 of the same strip on the control plates. The ±0.15° matched test still shows 1.04–1.12 (`vasco_like_noblue` 615 vs 549.9, p 0.015), but the excess is absent in the ±0.05° strip where a stationary object would have to be and absent against the local sidebands, so it is broad plate structure, not a belt signal.
* **Bearing on other work.** Rotation- or position-based alignment tests on these plates need to control for this, for example with sidebands or matched plate positions. Two published nulls assume a uniform density of candidates across each plate: Villarroel et al. (2025) estimate the expected Earth-shadow fraction from 180 points spread uniformly over each plate (they also repeat the test without transients more than 2° from the plate centre), and Doherty (arXiv:2605.01190) compares alignments with sources scattered uniformly within each plate's RA/Dec bounding box. We found the strip in our own candidate lists, not in the VASCO list, and have not tested whether it is present there or whether it would change those results. It may matter for whole-plate comparisons; small-box tests such as the 10–30′ alignment boxes of Villarroel et al. (2025) are less exposed to a structure of this width.

### Reproducing it

From a fresh clone, the analysis steps run from the committed per-plate candidate tables in about 15 minutes:

```
python -I scripts/01_download_public_data.py --positions --skip-doherty   # VI/25 plate log and SVO positions (~10 min)
python -I scripts/belt/b1_plate_list.py         # plate list and corrected UT times -> results/belt/plates.csv
python -I scripts/belt/b4_rotation_tests.py     # ~10 min: rotation null, per-plate table, Earth shadow
python -I scripts/belt/b5_sideband.py           # ~2 min
python -I scripts/belt/b6_matched.py            # <1 min
python -I scripts/belt/b7_broad_control.py      # <1 min
python -I scripts/belt/b8_pairs_profile.py      # ~2 min
python -I scripts/belt/b9_validate_xe615.py     # needs the --positions download
```

The candidate tables themselves (`results/belt/candidates.csv.gz`, 305,147 rows: plate, position, level; `results/belt/plate_summary.csv`) are rebuilt from the scans with `b2_extract_plates.py --jobs 8` and then `b3_build_candidates.py`. Step 2 downloads about 1.3 GB per plate of DSS cutouts and VizieR catalogue tiles (deleted after use) and keeps about 4.5 MB of tables per plate in the git-ignored `belt_work/`. It took about 6 hours with 8 parallel workers and is network-bound.

**What was checked.** In a fresh clone (run with `python -I`), steps 1 and 4–9 reproduce every file they write in `results/belt/` (`plates.csv`, `matched_raw.csv.gz`, `profile.csv`, `validation_xe615.csv` and all `results_*.csv`) byte for byte from the committed candidate tables. Step 2 was not rerun in full for this release. Spot checks reproduced one complete tile of XE669 exactly (detections, catalogue matches, AllWISE) and the blue-plate pass on XE683 exactly. The blue-plate tables of 10 early plates came from an earlier version of the code, so they were regenerated with this code before the candidate tables were built. The numbers here are from that final run; they differ from our first local run by at most a few hundredths in any ratio, mainly through the blue-plate regeneration and the XE683 date.

### Limits

* Our candidate lists are diluted by plate defects compared with VASCO's vetted list. That lowers sensitivity but does not bias the matched tests.
* Galactic-plane belt plates (8 of 60) cannot be tested with this method.
* Only XE701 tests the Earth shadow strongly.
* The test covers stationary or nearly stationary orbits (inclination ≲ 0.4°), not geosynchronous orbits in general.
* Third-party data (DSS scans, Gaia DR3, Pan-STARRS1, AllWISE, VizieR VI/25, JPL Horizons) are downloaded by the scripts and not redistributed. The committed tables contain only our own measurements.

### Correction (2026-12-21): moved stars in the candidate lists

**What was wrong.** We matched candidates to Gaia and Pan-STARRS at today's star positions. A star that has moved more than 5″ since the 1950s therefore counted as "unmatched". Many of our candidates were such stars. Moving Gaia stars (proper motion above 20 mas/yr, G < 20.5) back to each plate's date finds them:

| level | candidates on the 52 belt plates | moved stars | per plate, median (range) | control: motions reversed |
|---|---|---|---|---|
| `loose` | 225,857 | 7.1% | 6% (2–26) | 0.1% |
| `strict` | 50,686 | 25% | 25% (10–59) | 0.0% |
| `strict_ir` | 47,094 | 23% | 22% (9–57) | 0.0% |
| `vasco_like` | 17,314 | **51%** | 51% (25–82) | 0.0% |
| `vasco_like_noblue` | 9,216 | 10% | 9% (2–56) | 0.0% |

The blue-plate check had already removed most of them from the last level. We had described the extra candidates as "presumably plate defects". For `vasco_like`, half were stars.

**What changes.** We removed these stars and reran every step with nothing else altered. **No conclusion changes.**

| test | level | before | after |
|---|---|---|---|
| belt strip ±0.05°, sideband | `strict` | 0.94 (p 0.96) | 0.91 (p 0.99) |
| | `vasco_like` | 0.97 (p 0.69) | 0.90 (p 0.90) |
| | `vasco_like_noblue` | 0.90 (p 0.91) | 0.89 (p 0.93) |
| belt strip ±0.05°, matched position | `strict` | 0.99 (p 0.58) | 0.98 (p 0.64) |
| | `vasco_like` | 0.99 (p 0.54) | 1.02 (p 0.40) |
| | `vasco_like_noblue` | 0.99 (p 0.53) | 1.01 (p 0.45) |
| aligned pairs ±0.05° | `vasco_like` | 33 vs 24.9 (p 0.07) | 7 vs 6.8 (p 0.53) |
| | `vasco_like_noblue` | 8 vs 7.3 (p 0.45) | 6 vs 6.1 (p 0.57) |
| within-plate shadow, XE701 | `vasco_like` | 328 vs 332.2 (p 0.33) | 159 vs 165.3 (p 0.28) |
| pooled shadow/control ratio | five levels | 1.11–1.32 | 1.04–1.16 |

* The one low pair p-value (0.07) was produced by stars.
* The sideband test is now more sensitive for `vasco_like`: it would detect 24.5 extra candidates (0.8 per deg²) instead of 32.1 (1.1 per deg²).
* XE701 still has ordinary counts: `vasco_like` 191 (65th percentile), `vasco_like_noblue` 189 (69th).
* The broad plate-frame strip is still there and is slightly stronger (for `vasco_like` on the central plates, a median 1.22 times the rotation null, was 1.11). It is not caused by stars. Because of it, the ±0.15° matched test now shows an excess for `vasco_like` as well (1.14, p 0.007; was 1.04, p 0.14). As before, that excess is absent in the ±0.05° strip and against the local sidebands (1.02, p 0.31).
* The mild `strict` deficit in the ±0.05° sideband test is a little stronger (one-sided p 0.01 for a deficit, was 0.04). The matched test does not show it, and we do not interpret it.

Files: `results/belt_moved_stars_removed/` (side-by-side tables `side_by_side_*.csv`, cleaned candidates, per-plate fractions). Code: `scripts/belt/b3b_remove_moved_stars.py`, then steps 4–8 unchanged. The pooled numbers use the corrected dates.

## Two glass copies compared (added 2026-12-22, preregistered tests)

The two public scans of the red plates come from different glass copies. About 82% of the list's marks (ordinary stars removed) are on both copies and about 17% on only one. Those 17% look like flaws of one copy, though a small share of real marks lost in copying cannot be ruled out. A mark on both is still not proof of light from the sky, because both copies share one intermediate positive. Relative to one-copy marks, the both-copy marks show no dip in Earth's shadow (ratio 1.52, p = 0.99 for a deficit) and no rise at nuclear-test dates (0.97, p = 0.59; inconclusive by the rule set beforehand). Both-copy marks counted alone agree: shadow 1.19 (p = 0.82), test dates 1.09 after adjustment (p about 0.2; post hoc). These are the preregistered numbers, computed with the version 1.0.0 dates. With the corrected dates the test-date values are 0.98 (p = 0.54) and 1.10 (p about 0.2), and the shadow values do not change. In the original authors' own region the shadow ratio is 0.69 (p = 0.13, 10 shadow plates), too few to decide either way. Plan: [`prereg/second_copy/`](prereg/second_copy/). Results: [`results/second_copy/`](results/second_copy/).

## Misplaced ordinary stars in the public list (added 2026-12-22, post hoc)

**At least 4,840 of the 107,875 entries (4.5%) are ordinary stars listed at the wrong position**, on 17 plates. 3,618 of them are on XE524, the plate with the most entries. The likely cause is a poor plate solution in the ESO copy of the Digitized Sky Survey, which the list was built from. With the 2,695 moved stars below, at least 7,535 entries (7.0%) are ordinary stars.

![Eight entries from XE524: at the listed position the later photo is empty, and the star sits a few arcseconds away](results/misplaced_stars/vanished_stars_still_there.png)

The main nuclear-test and Earth-shadow results do not change. One secondary test moves towards the published claim: the probability-weighted 2026 test on corrected dates goes from p 0.091 to 0.067 without these stars (0.044 if only XE524 is removed). Evidence, corrected positions, limits and all before/after values: [`results/misplaced_stars`](results/misplaced_stars/README.md).

## Moved stars in the public transient list (added 2026-12-21, post hoc)

**Short version.** At least 2.5% of the 107,875 entries in the SVO list `vanish-bruehl26` are ordinary stars that have moved since the 1950s. They are concentrated at high declination: about 22% of the entries above Dec 75°, and 9 of 58,446 below Dec 30°. The pattern strongly suggests that the cos(Dec) factor was left out of the right-ascension part of the proper-motion correction. We infer this from the list alone and found no public code for that step, so it is not proven. The machine-learning cut of Bruehl et al. (2026) removes most of these stars. Removing all of them changes no conclusion here.

**How it was measured** (`python -I scripts/moving_stars/run_moving_stars.py`, about 15 minutes; tables in `results/moving_stars/`). Gaia DR3 stars with proper motion above 45 mas/yr and G < 20.5 were moved back to each plate's date and matched to the list.

| match radius | entries matched | proper motions reversed | list shifted by 40″ | net share (95%, plate bootstrap) |
|---|---|---|---|---|
| 2″ | 2,556 | 3 | 10 | 2.37% (1.90–2.89) |
| **3″** | **2,695** | **7** | **20** | **2.49% (1.98–3.08)** |
| 5″ | 2,749 | 27 | 54 | 2.52% (2.06–3.09) |

* **By declination.** Dec 30–45°: 0.7%. 45–55°: 3.1%. 55–65°: 5.3%. 65–75°: 13%. Above 75°: 22%. On a few plates it is a third to a half (XE006, XE020).
* **Second catalogue.** Of 60 flagged entries drawn at random at Dec > 55°, 56 also match a moving star in PPMXL, a catalogue made without Gaia. Of 60 unflagged entries, 8 do. UCAC4, which stops near magnitude 16, gives 29 and 1.
* **Older lists.** The same stars are in the original lists: 78 of the 5,399 entries of Solano et al. (2022) (12% above Dec 55°), and 1,757 of the 171,753 in `vanish-neowise`. So the cause predates `vanish-bruehl26`.

**Why it looks like cos(Dec).** If right ascension is corrected without that factor, the star is misplaced by |RA motion| × (1 − cos Dec). Taking Gaia stars of G 13.5–17.5 that moved more than 6″, on plates at Dec > 30°:

| error such a mistake would leave | stars | in the list |
|---|---|---|
| under 4″ | 35,630 | 3 (0.01%) |
| 4.5–5″ | 1,258 | 5% |
| 5–5.5″ | 935 | 20% |
| over 6″ | 2,625 | 43% |

The step sits at the list's own 5″ match radius. Other explanations fail on the same stars. With no correction at all, a radius that is too small, a wrong Gaia epoch (2000 for 2016) or cos(Dec) applied twice, stars should also survive where the table shows almost none (`explanations.csv`).

**With the total motion held fixed** (`stratified_check.py`, separate code; `stratified_by_dec.csv`, `stratified_controls.csv`). Among stars that all moved 12–20″, the same step appears in each declination band:

| predicted error | Dec 45–60° | Dec 60–75° | Dec above 75° |
|---|---|---|---|
| under 4.5″ | 0 of 1,091 | 0 of 421 | 0 of 112 |
| 4.5–5″ | 4% | 6% | 1 of 9 |
| 5–6″ | 29% | 32% | 6 of 20 |
| 6–8″ | 46% | 44% | 57% |

Two controls show no step: putting the factor on the Dec motion instead, and shuffling the RA motions between stars. Of 2,309 stars with an RA error under 3″ for which the factor on the Dec motion would give more than 5″, none is in the list.

**The ML probability helps.** The median probability of the moved stars is 0.16, against 0.31 for the rest. A cut at 0.5 keeps 13% of them (33% of the others), and a cut at 0.7 keeps 4.5% (18%). What remains of the list then contains 1.0% and 0.7% moved stars instead of 2.5%. This is to the credit of the authors' classifier.

**Effect on the results in this repository** (`shadow_rerun.csv`; `scripts/moving_stars/rerun_round3.py`):

| result | full list | without the 2,695 |
|---|---|---|
| ±1-day nuclear window, corrected dates, RR (95% CI) | 1.20 (0.90–1.61), p 0.23 | unchanged |
| probability-weighted nuclear test, published dates, ratio | 1.84, p 0.025 | 1.83, p 0.026 |
| same, corrected dates | 1.53, p 0.091 | 1.53, p 0.095 |
| shadow ratio at GEO, all plates | 0.58, swap p 0.16 | 0.59, p 0.18 |
| shadow ratio in RA 100–250°, Dec > 3°: 15,000 km | 0.53, p 0.002 | 0.55, p 0.005 |
| same, 20,200 km | 0.41, p 0.002 | 0.42, p 0.004 |
| same, GEO | 0.50, p 0.066 | 0.52, p 0.087 |
| same, planned test over all 18 altitudes | p 0.12 | p 0.16 |

The daily test does not move because it only asks whether a day has any transient. None of the five GEO umbra plates contains a moved star.

**Prior work.** Watters et al. (arXiv:2601.21946, §3.3.2) already noted that 12 of 540 entries they inspected in the Solano et al. list look like stars with large proper motion. Solano et al. removed high-proper-motion stars both by the Gaia correction and by a later check, and Bruehl et al. describe such stars as removed. We found no earlier report of the declination pattern or of a possible cause.

**Limits.** Stars slower than 45 mas/yr or fainter than G 20.5 were not tested, so 2.5% is a lower limit. The test says nothing about the other 97.5% of the list.

## Earth-shadow test on plates outside the public list (added 2026-12-22)

We wrote down and published a test plan (`prereg/extra_plates/`, commit b3252a0), then counted unexplained star-like marks on 144 POSS-I red plates that the public list does not use, 30 of them in Earth's shadow at 15,000 km. **The result is inconclusive:** shadowed plates have 0.92 times the marks of sunlit ones (one-sided 95% limits 0.78–1.11, p 0.25). That neither supports a shadow deficit nor rules out a modest one. All six secondary tests are also non-significant. In the region of Villarroel et al. (RA 100–250°, Dec > 3°) no unused red plate reaches the shadow. The blue plates there give 0.95 (0.58–2.03), too uncertain to use. Details, limits and files: `results/extra_plates/README.md`.

We also tried older plates from Germany (Hamburg 1 m reflector, 1913-1939). The archive's source lists turned out to be unsuitable, so no shadowed plate was examined: `results/german_plates/README.md`.

## What is NOT claimed

* That the VASCO transients are or are not real, or are or are not related to nuclear tests, satellites or anything else. The claims are about the date labels, about which entries are ordinary stars or appear on only one glass copy, and about how the published statistics depend on these.
* That the association has been disproved or explained away. Corrected dates make it much weaker and fragile, and a residual excess remains under some nulls.
* That the original authors made a careless error. The date convention is not documented in the DSS header, and the SVO list inherited it.
* That the one-day offset was first found here. Burke, Omps and Doherty came first (see "Credit").
* Asteroid evidence covers 27 SVO plates: 24 for the night-date rule and 3 with a wrong month or year. The others rest on the VI/25 log. The asteroids support the night-date rule without exception so far, but the log and the DSS header both contain misprints, as the five corrected plates show.
* That no POSS-I transient is a glint from an orbiting object. The belt test covers only stationary or nearly stationary orbits on the belt plates, with our own candidate lists, down to about a quarter of the VASCO transient density.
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
| `scripts/shadow_recheck/run_shadow_recheck.py` | pooled-control Earth-shadow recheck, standalone (downloads the SVO list and control, ~2 min) → `results/shadow_recheck/*_repo.csv` |
| `scripts/shadow_round3/` | power, altitude, ML-threshold and plate-quality checks, and the 2026 nuclear test with corrected dates → `results/shadow_round3/` |
| `data/shadow_recheck_superseded_shift_plates.csv` | the superseded 462-plate shift set, used only for the recheck's `t_new` comparison rows |
| `results/nuclear_variants_referee_check.csv` | the independent referee's final numbers |
| `scripts/07_fetch_dss_headers.py` | DSS header keywords per plate → `downloads/dss_headers/` (git-ignored) |
| `scripts/08`–`13` | "Further patterns" section: schedule-only test, convention blocks, strict-date trace, concentration, plate properties, Kp/year |
| `results/schedule_only_*.csv`, `date_convention_*.csv`, `doherty_strict_dates_trace.csv`, `concentration_*.csv`, `plate_property_spearman.csv`, `plate_window_regression.csv`, `kp_year_check.csv` | their outputs |
| `scripts/14_sequence_check.py`, `scripts/15_asteroid_date_pairs.py` | checks behind version 1.0.1: plate-number sequence of all plates, and asteroids at both candidate dates → `results/sequence_check*.csv`, `results/asteroid_date_pairs*.csv` |
| `results/v1.0.1_old_and_new_numbers.csv` | every quoted number that changed in version 1.0.1 |
| `scripts/belt/`, `results/belt/` | geostationary-belt test (60 plates): code, candidate tables and results |
| `results/pilot1/`, `results/shadow_exploration/` | earlier exploratory runs |
| `reference/` | analysis code as it was run for the earlier exploratory pilots (machine-specific paths replaced by `./work`; not one-command reproducible) |

Third-party data are not redistributed. Sources:
* SVO `vanish-bruehl26` (https://svocats.cab.inta-csic.es/vanish-bruehl26/)
* VizieR VI/25 (Palomar plate data)
* STScI Digitized Sky Survey (cutouts)
* JPL Horizons and `sb_ident`
* SkyBoT (IMCCE)
* Doherty's `VASCO-ML` repository, at a pinned commit

Please follow each source's terms and acknowledgement requests. Requires Python 3.10+ with the packages in `requirements.txt`. Results were generated on 2026-12-19 to 2026-12-22.

## Related work

* Bruehl & Villarroel 2025, Sci Rep 15:34125 (nuclear-test association)
* Doherty 2026, arXiv:2604.00056, and `VASCO-ML` v2.0.0 (corrected times)
* Omps 2026, Zenodo 10.5281/zenodo.23405424 (corrected times, within-plate Earth-shadow test)
* Burke 2026, github.com/RyanPBurke/historical-plate-transient-analysis (header date convention)
* Watters et al. 2026, arXiv:2601.21946 (PASA)
* Cann 2026, arXiv:2604.04950 (geomagnetic activity)
* Villarroel et al. 2026 (response), arXiv:2602.15171
* Villarroel et al. 2022, Acta Astronautica 194:106 ("A glint in the eye": method for aligned transients and GEO glints)
* Villarroel et al. 2025, PASP 137:104504 (aligned multiple-transient events; Earth-shadow deficit)
* Solano et al. 2022, MNRAS 515:1380 (5,399-source POSS-I vanishing-object list)
* Doherty 2026, arXiv:2605.01190 (linear alignments among high-confidence candidates)
* Hayes 2026, arXiv:2604.04810 (independent full-footprint candidate catalogue)

## Cite

See `CITATION.cff`. Please also cite the SVO archive, the VASCO papers whose data this uses, and Doherty's `NEW_UT` release.

## Contact

Open an issue on this repository, or email nicholascraighernandez@gmail.com.
