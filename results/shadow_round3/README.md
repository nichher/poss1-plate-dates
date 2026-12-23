# Earth-shadow round 3: power, altitude, ML threshold, plate quality, and the 2026 nuclear test (2026-12-21)

> **Version 1.0.1 (2026-12-22):** five plate dates were corrected after these runs (XE098, XE128, XE217, XE498, XE603; see "Corrections" in the main README). The text and tables here are the originals. Rerun with the corrected dates, no reading changes: the probability-weighted nuclear test goes from ratio 1.54, p 0.087 to 1.53, p 0.091, and the regional shadow test over 18 altitudes from p 0.120 to 0.115. None of the five plates touches the shadow at 20,000 km or above. `results/v1.0.1_old_and_new_numbers.csv`

> **Corrected on 2026-12-21; read this first.** Points 4 and 5 below, the "leans mildly towards a deficit" remark in section A, the p-values without RA matching in section B and the "Consequence" ratios in section D are superseded. The text below is left as first published. New numbers: `results/shadow_round4/README.md`.
>
> An outside review by another AI system, checked here by recomputing, found one error and two weak points in our round 3 notes.
>
> * **Our error.** In the comparison with plates at the same right ascension (RA), we multiplied each plate's total count by its shadowed area instead of counting the transients actually in shadow (337 instead of 300). The full-list ratio at geosynchronous altitude is **0.88–0.92, not 0.95–1.02**, with a 95% range of roughly 0.3–1.8. We wrote that the deficit "disappears" at the same RA. That was too strong: most of it is accounted for by RA, and what is left is too uncertain to call either way. At 15,000 km the ratio is 1.01–1.06 (we gave 1.07–1.13), so there is no full-list deficit there.
> * **A weak test.** Our planned test over 18 altitudes gave p = 0.12 in the region RA 100–250°, Dec > 3°. That p-value is valid, but the test has little power. At geosynchronous altitude it could not have reached p < 0.05 even with no transients in shadow at all. It should not be read as evidence against a deficit.
> * **Plates are not interchangeable.** Our plate swaps ignored the strong dependence of counts on RA, which made p-values too small, including the 0.016 of the rank-based test. With swaps only between plates at similar RA (25° bins), the rank-based test gives **p = 0.06**, or 0.10–0.11 without the 2,695 moved stars. Other bin choices give 0.09–0.21 (0.11–0.29 without those stars). All of these are post hoc.
> * **Also withdrawn:** our remark that a ratio of 0.58 "leans mildly towards a deficit". When RA is matched, surveys with no shadow effect give a ratio that low 45% of the time.
>
> **Where this leaves the result.** The full list gives no evidence of a shadow deficit. In the authors' region a deficit remains near 15,000–20,000 km, on 5–10 plates: a ratio of about 0.45–0.65 against plates at similar RA, with p about 0.01–0.03 at a single altitude. It is not significant once all 18 altitudes are allowed for, and the region was chosen on this same list. It is a hint, not a detection and not a refutation. The pre-registered test on new plates is unchanged; it already compares plates within RA bins and uses one main altitude.
>
> Two more sparse strips should have been mentioned: RA 280–320° (median 39–46 transients per plate) and RA 80–100° (59). Both lie near the Galactic plane.

Follow-up to `results/shadow_recheck/`, prompted by comments from B. Villarroel and S. Bruehl. "She" and "her" below refer to B. Villarroel.

Plan and decision rules: `plan.md`, written before the results (one amendment, marked there). Items marked **[post hoc]** were decided after seeing results. Default setting: corrected UT times, mid-exposure, topocentric umbra, uniform control of 180 points per plate.

## Results in brief

1. **She is right about the bootstrap.** With 5 umbra plates it can never exceed about 2.2σ, even if every shadowed transient is removed. Our "1.0–1.6σ" is uninformative and must not be read as evidence against her.
2. **The 7.6σ is not a significance either.** With no shadow effect at all, ordinary plate-to-plate scatter gives a Poisson z above 3 in about 43% of simulated surveys and above 7.6 in about 16–18%.
3. **She is right about XE472 and XE532.** They should not be dropped for having low counts, and independent star counts show no sign that the plates are poor.
4. **Their low counts have a likely non-shadow cause [post hoc].** They sit in a strip at RA 38–60° where plates 33° or more from the shadow are just as sparse (median 19 transients, against 140 elsewhere). Compared with other plates at the same RA, the full-list deficit at GEO disappears (ratio 0.95–1.02).
5. **Her RA/Dec cut removes that strip, and a deficit remains.** The ratio is 0.50 at GEO (2 plates) and 0.41–0.53 at 15,000–20,000 km (5–10 plates). This is the best hint in her favour. It does not pass our planned test over all altitudes (p 0.11–0.12) but does pass a rank-based version chosen later (p 0.009–0.016). Outside the cut there is no deficit at those altitudes.
6. **Raising the ML threshold deepens the deficit in the cut** (0.50 to 0.21), but the trend is not significant (p 0.58) and rests on two plates.
7. **The probabilities, and what is needed for Bruehl's 2026 test, are public.** We reproduce ratio 1.84, p 0.025 exactly. With corrected dates the ratio is 1.54 and p is 0.087 (0.06–0.09 over reasonable choices).

## A. Power of the plate bootstrap

2,000 simulated surveys per row; counts drawn from the 630 plates outside the umbra; one-sided. File: `A_power.csv`.

| true deficit in the umbra | Poisson z > 3 | Poisson z > 7.6 | bootstrap z > 1.645 | bootstrap z > 3 | size-correct test, p < 0.05 |
|---|---|---|---|---|---|
| 0% (false positives) | 43% | 16% | 15% | 0% | 4% |
| 20% | 64% | 31% | 30% | 0% | 11% |
| 40% | 86% | 59% | 58% | 0% | 30% |
| 60% | 97% | 89% | 86% | 0% | 66% |
| 100% | 100% | 100% | 100% | 0% | 100% |

* Thinning whole umbra plates instead gives the same picture (27% at a 40% deficit). Two other count models give false-positive rates of 7–15% for the bootstrap and 25–42% for Poisson z > 3, and size-correct power of 26–27% at 40%.
* **Against the plan's rules.** The bootstrap's nominal detection rate at a 40% deficit is 39–58%, but its false-positive rate is mostly 15–16%, so it is not calibrated. Once the size is corrected, power is about 30%: "little power".
* **What the observed ratio (0.58) says.** A ratio this low or lower appears in 8–15% of surveys with no effect and in 37–57% with a true 40% deficit. That leans mildly towards a deficit, before allowing for point 4 above.
* **Plates needed.** 80% power for a 40% deficit needs roughly 20–40 umbra plates like these five (`A_more_plates.csv`: 74% with 20, 90% with 40).

## B. Deficit versus altitude

"Swap p" moves each plate's whole transient pattern to other plates' positions and times (2,000 swaps), which keeps real count scatter. The interval is the plate bootstrap 95%. All 18 altitudes, 500–200,000 km: `BC_altitude_prob.csv`.

| altitude (km) | full: plates / T in umbra | ratio (95%) | Poisson z | swap p | cut: plates / T | ratio (95%) | Poisson z | swap p |
|---|---|---|---|---|---|---|---|---|
| 1,000 | 486 / 83,235 | 1.02 (0.98–1.06) | −4.6 | 0.78 | 195 / 41,111 | 0.98 (0.94–1.02) | 2.5 | 0.24 |
| 5,000 | 138 / 20,653 | 0.97 (0.82–1.14) | 2.7 | 0.45 | 50 / 8,980 | 0.94 (0.74–1.19) | 3.9 | 0.31 |
| 10,000 | 66 / 8,593 | 0.88 (0.67–1.11) | 8.9 | 0.20 | 17 / 2,666 | 0.90 (0.60–1.37) | 3.9 | 0.25 |
| 15,000 | 38 / 3,786 | 0.79 (0.53–1.08) | 11.0 | 0.13 | 9 / 834 | 0.53 (0.36–0.72) | 13.7 | 0.002 |
| 20,200 | 26 / 2,007 | 0.86 (0.43–1.29) | 5.1 | 0.33 | 5 / 287 | 0.41 (0.21–0.74) | 12.0 | 0.002 |
| 25,000 | 16 / 1,030 | 0.80 (0.36–1.34) | 5.5 | 0.32 | 4 / 217 | 0.46 (0.32–1.50) | 8.9 | 0.030 |
| 35,786 (GEO) | 5 / 310 | 0.58 (0.12–1.26) | 7.9 | 0.16 | 2 / 165 | 0.50 (0.43–0.55) | 6.7 | 0.066 |
| 60,000 | 2 / 105 | 0.65 | 3.5 | 0.45 | 1 / 100 | 0.50 | 5.3 | 0.29 |

The swap test in the cut uses the 240 plates centred in it; the ratio uses every transient in it. Intervals from one or two plates mean little.

* **Allowing for 18 altitudes (planned test).** Full list: p 0.62 (0.51 within Dec bands). Cut: p 0.12 (0.11). By the plan's rule, neither is evidence for a deficit. Published dates give p 0.68 and 0.13.
* **Rank-based version [post hoc].** Full list: 0.61 (0.35). Cut: 0.016 (0.009). The planned statistic handles skewed counts poorly, so this may be the fairer one, but we chose it afterwards. It does not allow for the choice of cut.
* **Lower altitudes give a much stronger test [post hoc].** At 10,000–15,000 km, size-correct power for a 40% deficit is about 90% on the full list. The observed ratios (0.88, 0.79) disfavour a deficit that large, though not a smaller one.
* **Inside against outside the cut [post hoc].** At 15,000 km the ratio is 0.53 inside and 1.05 outside (28 plates, 74% power at 40%). At 20,200 km it is 0.41 and 1.22. A shadow should act in both.
* **Fake shadows [post hoc].** Moving the Sun by −10° to −50° in RA still gives 0.54–0.69 in the cut at 15,000 km, on 3–5 plates each; moving it by +15° or more gives about 1 or above. So part of the deficit may reflect sparse plates near the cut's low-RA edge. Comparing only with plates of similar RA and Dec leaves 0.58–0.59 at 15,000 km (p 0.013–0.015) and 0.57–0.65 at GEO (p 0.18–0.22), not corrected for the number of altitudes.
* **Plate-wide or within-plate.** Almost all of the deficit is plate-wide (within-plate ratio 0.92 on the full list and 1.03 in the cut at GEO; 0.93 and 0.99 at 15,000 km). At 15,000 km most umbra plates are wholly in shadow, so this supports her point 1: a GEO mask is not a fair within-plate test for lower orbits.

## C. ML-probability threshold

The SVO list we already used has a `prob` column, and so does Doherty's v2.0.0 file. GEO, corrected times:

| prob ≥ | full: T, ratio | swap p | cut: T, ratio | swap p |
|---|---|---|---|---|
| 0 | 310, 0.58 | 0.16 | 165, 0.50 | 0.066 |
| 0.3 | 128, 0.47 | 0.16 | 58, 0.31 | 0.036 |
| 0.5 | 98, 0.56 | 0.30 | 43, 0.35 | 0.11 |
| 0.7 | 49, 0.53 | 0.38 | 17, 0.25 | 0.15 |
| 0.8 | 15, 0.34 | 0.33 | 7, 0.21 | 0.23 |

* Over all thresholds and altitudes the planned p is 0.79 (full) and 0.20 (cut); the rank-based one [post hoc] is 0.78 and 0.017.
* The trend with threshold is not significant (p 0.66 full, 0.58 cut).
* In the cut, all of this is XE422 and XE369. At prob ≥ 0.8 they keep 7 and 0 transients. 195 of the 635 plates keep none, and ten plates hold 36% of the total.
* The classifier's features include statistics computed over each observing date, so a higher threshold also selects plates and nights, not only objects.

## D. XE472 and XE532

She is right: under her hypothesis, low counts are the signal. Our earlier note presented "without them" as if it were a correction; it is not. As leverage only (`D_leave_one_out.csv`), the full-list GEO ratio is 0.58 with all plates, and without one plate it is:

| left out | XE369 | XE415 | XE422 | XE472 | XE532 |
|---|---|---|---|---|---|
| ratio | 0.57 | 0.40 | 0.51 | 0.76 | 0.67 |

No single plate removes the deficit, and leaving out XE415 strengthens it. In the cut neither XE472 nor XE532 is present.

* **Independent plate quality** (`D_plate_depth_usnob.csv`): the share of USNO-B1.0 stars with second-epoch R2 of 19–19.5 that also have a first-epoch R1 from the POSS-I plate. XE472 is 0.80 and XE532 0.81, against a median of 0.77 for 40 comparison plates (both at the 70th percentile). DSS grade is 1 for both. The log's seeing ratings are 3 and 2, which are ordinary. By the plan's rule, there is no independent sign that they are poor. Eight of 270 magnitude-bin queries failed, two of them for XE369.
* **The RA strip [post hoc].** 27 plates at RA 38–60° lie outside every umbra from 10,000 km up, at Dec 0–84° and at least 33° from the GEO shadow axis. Their median is 19 transients, and 11 have 15 or fewer. For the 542 other such plates the median is 140, and 24 have 15 or fewer. XE472 (RA 50°, 13) and XE532 (RA 51°, 12) look like their neighbours. The cause is unknown; it may be the "stripes" that Villarroel et al. (arXiv:2602.15171) mention as their reason for the RA cut.
* **Consequence [post hoc].** Replacing each umbra plate's count with those of plates within 8–12° in RA gives full-list ratios of 0.95–1.02 at GEO and 1.07–1.13 at 15,000 km. A control spread uniformly over plates cannot see this strip. This comparison uses other plates' counts, not the shadowed plate's own, so it does not normalise away plate-wide suppression.

## E. Probability-weighted nuclear test (Bruehl et al. 2026)

Doherty's public VASCO-ML repository has the code, probabilities, test list and date list. Same method: US tests, ±1 day, sum of probabilities per date, 10,000 permutations. Files: `E_*.csv`.

| dates | test list | dates in window / all | ratio | permutation p | Mann–Whitney p |
|---|---|---|---|---|---|
| published (paper: 1.84, 0.025, 0.002) | as shipped | 26 / 370 | 1.84 | 0.025 | 0.002 |
| published | + 12 missing US tests | 33 / 370 | 1.76 | 0.022 | 0.002 |
| corrected | as shipped | 15 / 276 | 1.54 | 0.087 | 0.16 |
| corrected | + 12 missing US tests | 21 / 276 | 1.48 | 0.080 | 0.059 |

* **Reading.** The excess shrinks but does not vanish. By the plan's rule (p < 0.05) it does not survive the date correction. This is weaker evidence, not a disproof.
* **Added 2026-12-22.** Without the misplaced ordinary stars (`results/misplaced_stars`) this p becomes 0.060 (0.063 also without the moved stars). Removing only plate XE524 gives 0.041, so "does not survive" depends on how the list is cleaned. The calendar-shift p stays at 0.11 to 0.15.
* **Part of the change is the date list, not the dates [post hoc].** The paper's 370 dates include 94 with no listed transients, counted as zero. On 53 of them only fields south of the equator were logged, which the list barely covers. Published dates without those 94 give 1.53, p 0.056. Corrected dates with them kept give 1.63–1.73, p 0.058–0.070.
* **Lags.** The peak at −1 day (2.57, p 0.028) falls to 0.29 (p 0.96) with corrected dates. The largest ratios are then on the test day (1.90, p 0.054) and the day after (2.05, p 0.044). The paper's reading that the effect is strongest just before a test depends on the date label.
* **Test list.** `nuclear_tests_1949_1957.csv` lacks the 11 Upshot–Knothole tests of 1953 and Teapot MET (1955-04-15). Adding them barely changes the result.
* **1955-11-18.** No US, Soviet or UK test matches this date. It is only in the 2025 daily file, so it does not affect the 2026 result. Removing it from the 2025 test changes RR 1.45 (p 0.008) to 1.40 (p 0.019) on published dates, and 1.20 (p 0.24) to 1.18 (p 0.28) on corrected ones. A guess only: it could be a mistyped 1956-01-18 (Project 56 No. 4), which the daily file lacks.
* **1955-11-01, -03, -05.** These are real events, Project 56 safety experiments with zero or gram-scale yield (DOE/NV-209). No listed plate was taken within a day of them. Removing all the safety experiments changes no 2026 ratio.
* **Limits.** A calendar-shift null gives p 0.15 for both published and corrected dates with the shipped list, so schedule and season are not excluded. One night supplies 21% of the corrected in-window weight.

## Limits

* All shadow results rest on few plates, and several of the most useful checks are post hoc.
* The simulations assume plate counts are exchangeable. The RA strip shows that they are not.
* The RA/Dec cut was chosen by the authors on this same list, so its p-values are optimistic.
* Low-orbit objects would trail during a 45–50 minute exposure, so the lowest altitudes test geometry more than a plausible population.
* Code: `scripts/shadow_round3/` (`vasco_round3.ipynb` with its outputs, `shadow.c`, `usnob.py`). The notebook was run in our working directory; set `BASE` and `REPO` in its first cell, build `shadow.so` with `gcc -O3 -shared -fPIC`, and fetch the public inputs it names (SVO lists, the VASCO-ML repository). It is published for transparency and has not been tested from a fresh clone.
