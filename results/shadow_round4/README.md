# Earth-shadow round 4: checking an outside review of round 3 by recomputing (2026-12-21)

> **Version 1.0.1 (2026-12-22):** five plate dates were corrected after these runs (see "Corrections" in the main README). The text and tables here are the originals. Rerun with the corrected dates, the headline values are the same to two digits (rank test in the region, RA bins: 0.064 with and 0.103 without the moved stars). `results/v1.0.1_old_and_new_numbers.csv`

The reviewer is a second AI system ("Kitty" below) that Nick Hernandez uses alongside Claude. It read only the public repository.

Public list only (635 plates; corrected times, mid-exposure). Plan written before computing: `plan.md`. "Region" = plates centred at RA 100-250, Dec > 3. "In / out" = with / without the 2,695 moved stars. No count from a new plate was opened.

## Verdict
1. **Kitty is right that our planned statistic was weak.** Our p = 0.12 is a valid p-value but not a fair summary. At GEO that test could not reach p < 0.05 even with zero transients in shadow.
2. **Kitty is right that we made an error in the same-RA comparison.** At GEO, "0.95-1.02" should be 0.88-0.92 (0.89-0.95 without moved stars). "Disappears" was too strong; "is mostly accounted for by RA, and the rest cannot be measured" is correct.
3. **Kitty is right that plate swaps ignore RA, but this mostly weakens the deficit.** Kitty's preferred p = 0.016 (0.012-0.017 here) depends on that flaw. With swaps inside 25-deg RA bins it is 0.064 in / 0.10-0.11 out.
4. **Net:** the full-list deficit is not evidence of a shadow. The regional hint at 15,000-20,000 km survives RA matching at a single altitude (p about 0.01-0.03), but not a correction for 18 altitudes (p 0.06-0.21 in, 0.10-0.29 out). That is slightly stronger than our "0.12" suggested and weaker than Kitty's "0.01-0.04". Neither figure allows for the choice of region.

## Main table

| # | claim (Kitty) | who is right | old number | new number | effect |
|---|---|---|---|---|---|
| 1a | Max-z over 18 altitudes is non-pivotal and weak | **Kitty** | p 0.12 | power for a 40% regional deficit at 15,000 / 20,200 / 35,786 km with RA-bin swaps: max-z 30 / 7 / 5%, min-p 53 / 32 / 22% | 0.12 must not be read as evidence against |
| 1b | On the same swaps, rank p is 0.016 and Bonferroni 0.036 | **Kitty** (arithmetic) | 0.016 | min-p 0.012-0.017, Bonferroni 0.032-0.036; moved stars out: 0.045-0.049, 0.09 | see 1c |
| 1c | So the defensible corrected p is 0.01-0.04 | **Kitty wrong** | - | under RA-structured null surveys the unstratified min-p gives false positives 12-16% of the time (nominal 5%). RA-bin min-p: 0.064 in, 0.10-0.11 out | still a hint only |
| 2a | We used sum(n f) = 337, not the 300 observed | **Kitty** | 337 | 337.3 against 300 (310 with one more plate) | our error |
| 2b | GEO ratio becomes 0.85-0.91 | **Kitty** | 0.95-1.02 | 0.85-0.91 with that fix alone; **0.88-0.92** with fine geometry (out: 0.89-0.95). 95% range about 0.33-1.8; p 0.41-0.45 | "disappears" withdrawn |
| 2c | 15,000 km becomes 1.00-1.06 | **Kitty** | 1.07-1.13 | 1.01-1.06 (out: 1.03-1.09), p 0.60-0.74 | no full-list deficit there |
| 2d | The old numerator also normalises away plate-wide suppression | **Kitty wrong** | - | expected counts come only from other plates. Only the within-plate factor (0.89) was lost | none |
| 3a | Swaps assume plates are exchangeable, and RA structure breaks that | **Kitty** | region 15,000 km p 0.002 | RA bins: 0.008-0.032 in, 0.015-0.050 out | published swap p-values were too small |
| 3b | This flaw's direction is uncontrolled | **partly** | full-list GEO p 0.16 | 0.16-0.51, ratio 0.60 -> 0.65-0.93 | on this list it mostly exaggerated the deficit |
| 4 | Swap p and ratio in the region use different samples | **Kitty** on the fact, no effect | 0.533 / 0.502 | plate-centred: 0.528 / 0.500 (15,000 km / GEO) | none |

**Which was planned?** Max-z was planned in round 3 before its results. Min-p was post hoc then and is post hoc now, as is every RA-binned test. The headline bins (30 deg full list, 25 deg region) were fixed before computing because the frozen new-plate test already used them.

## 1. Size and power of the two global tests
Two sorts of null survey with real counts and patterns: N1 shuffles plates within 20-deg RA bins; N2 gives each plate the pattern of a random plate within 10 deg of RA that has no umbra at 10,000 km or above. Share with p <= 0.05 (region 2,000 surveys, full list 1,000; MC error up to about 0.01, or 0.016 for the largest full-list values):

| | max-z, no bins | min-p, no bins | max-z, RA bins | min-p, RA bins |
|---|---|---|---|---|
| region, plates fully exchangeable | 0.044 | 0.042 | 0.044 | 0.045 |
| region, N1 / N2 | 0.08 / 0.12 | 0.12 / 0.16 | 0.036 / 0.036 | 0.031 / 0.046 |
| full list, N1 / N2 | 0.02 / 0.11 | 0.15 / 0.34 | 0.057 / 0.038 | 0.037 / 0.050 |
| power, region, 40% deficit at 15,000 km | (inflated) | (inflated) | 0.30 | 0.53 |
| power, region, 60% deficit at 15,000 km | (inflated) | (inflated) | 0.86 | 0.96 |
| power, full list, 40% deficit at 15,000 km | (inflated) | (inflated) | 0.45 | 0.89 |

* Only the RA-binned versions hold their size. Files: `calibration_power_*.csv`.
* **Why max-z is weak:** zero shadowed transients at GEO gives z = 1.95 in the region and 1.78 on the full list, while p < 0.05 needs 2.31 and 2.52. About two thirds of the null maxima in the region come from altitudes of 10,000 km or less.
* **Second check:** ranking the observed survey among the N2 surveys gives min-p 0.06 in and 0.10-0.16 out (among N1, whose shuffled plates include the shadowed ones, 0.04 in and 0.07-0.12 out); max-z 0.09-0.25 in and 0.12-0.31 out (`global_p_nested.csv`).
* Four time choices (corrected or published, start or middle), RA-bin min-p: 0.04-0.09. Over 8 probability thresholds x 18 altitudes: 0.11 in, 0.17 out.

## 3. Swaps within RA bins (200,000 each; global p from 20,000)

| region | 15,000 km ratio, p | 20,200 km p | GEO p | max-z, 18 alt. | min-p, 18 alt. | min-p, moved out |
|---|---|---|---|---|---|---|
| no bins (published) | 0.53, 0.002 | 0.002 | 0.064 | 0.11 | 0.012 | 0.045 |
| 75 deg | 0.62, 0.016 | 0.011 | 0.13 | 0.20 | 0.087 | 0.15 |
| 50 deg | 0.65, 0.024 | 0.019 | 0.16 | 0.21 | 0.14 | 0.20 |
| 30 deg | 0.65, 0.024 | 0.015 | 0.15 | 0.24 | 0.11 | 0.18 |
| **25 deg (headline)** | **0.62, 0.008** | 0.014 | 0.17 | 0.12 | **0.064** | **0.10** |
| 15 deg | 0.66, 0.026 | 0.032 | 0.19 | 0.35 | 0.17 | 0.24 |
| 25 deg shifted | 0.65, 0.032 | 0.059 | 0.28 | 0.35 | 0.21 | 0.29 |
| 25 deg x Dec 30 deg | 0.61, 0.015 | 0.024 | 0.22 | 0.17 | 0.11 | 0.11 |

* **Full list:** every width gives global p of 0.60 or more, with either statistic. In 30-deg bins the 15,000 km ratio is 0.98 (p 0.56) and GEO is 0.93 (p 0.51).
* Swaps in narrow bins lose power and pull ratios towards 1, because shadowed plates are in their own comparison pool. Comparing only with unshadowed plates at similar RA and Dec avoids that: region 15,000 km 0.54-0.56, p 0.005-0.007; 20,200 km 0.44-0.48, p 0.006-0.011; GEO 0.53-0.61, p 0.15-0.18. These are single-altitude p-values (`same_ra.csv`).
* The frozen new-plate statistic applied to this old list agrees: region 15,000 km 0.53, p 0.002 (0.002-0.012 over five binnings, moved stars in); full list 0.95, p 0.40.

## 4. Kitty's other numerical claims

| claim | who is right | new number | effect |
|---|---|---|---|
| The bootstrap cap (2.2 sigma) comes from whole-survey variation, not the five plates | **Kitty wrong** | the cap is about the square root of the effective number of umbra plates: sqrt(4.4) = 2.1; 2.06-2.22 recomputed | our statement stands, for this z-statistic |
| A percentile bootstrap has no cap | Kitty right, but it is no rescue | its false-positive rate is 19%, or 43% with RA structure | none |
| Shared bootstrap weights inflate our Monte Carlo error | right in principle, negligible | spread over 12 weight sets 0.008, binomial 0.008 | none |
| An RA-aware model would move the section A rates | **Kitty** | false positives: Poisson z > 3, 43% -> 81%; z > 7.6, 16% -> 48%; bootstrap 14% -> 31% | the case against the 7.6 sigma gets stronger |
| A ratio of 0.58 gives a likelihood ratio of about 4 for a deficit | **Kitty wrong** | 57%/14% is a ratio of tail areas. The likelihood ratio is 1.9, and **0.42** with RA-matched nulls (0.58 or lower occurs in 45% of them) | our own "leans mildly towards a deficit" must also go |
| 10 shadowed transients lie on a plate classed as unshadowed | **Kitty** | all on XE356, umbra fraction 0.007. Fine grid: ratio 0.574, was 0.577 | none |
| p = 0.002 from 2,000 swaps is uncertain by about 0.001 | **Kitty** | 200,000 swaps: 0.0018-0.0020 in, 0.0048-0.0053 out | none |
| About 9 effective trials among 18 altitudes; umbrae nested | **Kitty** | 8.1-8.6 in the region; nesting exact on all control points | none |
| One 4,166-transient plate dominates the swap tail | not in the region | XE524 is outside it; the regional maximum is 1,218 | none |
| Second sparse strip at RA 280-320 not mentioned | **Kitty** | medians 39 and 46; also 59 at RA 80-100. Both lie near the Galactic plane (median abs(b) 11). RA 40-60 stays low (18.5) at abs(b) > 25, on 6 plates | disclose |
| Fisher p of about 6e-8 for the RA 38-60 strip | **Kitty** | 6.2e-8; descriptive, boundaries chosen after looking | none |
| The fake-shadow minimum is at the true Sun position | **Kitty wrong** | 15,000 km: 0.51 at -5 deg and 0.45 at -70, against 0.53 at 0. 20,200 km: 0.37 at -35, against 0.41 | our caution stands |
| Count falls near the axis in the region (108 against 189) | number right, inference weak | 4 plates; unshadowed plates at RA 100-115 also have a median of 108 | none |
| The same-RA-in-region and power-by-altitude code is not in the repo | **Kitty wrong** | both are in the public notebook (cells 13 and 15, counting from 0) | none |
| Donor pool includes umbra plates; mean against median | **Kitty** | GEO 0.88 all, 0.91-0.92 unshadowed only; against the median 0.92-0.95 | small |

Not numerical, and agreed: the region, the altitude emphasis and the strip were all chosen on this list, so no p-value here is final.

## 5. The frozen test on the new plates
File hashes match the pre-registration; nothing was changed. Null counts were drawn from the **old** list.

* **Not affected:** max-z (it has one primary altitude and Holm for the rest); the sum(n f) error; swaps without RA (it uses 30-deg bins).
* **Size:** at most 0.058 at nominal 0.05 (MC error 0.005) over 16 combinations of altitude and null, usually 0.015-0.045, so slightly conservative. O-plate test: 0.036-0.052 (`frozen_test_size.csv`).

Limitations to disclose beside its result:
1. RA structure inside a 30-deg bin is not removed. Taken from the old list, it shifts the no-effect ratio to 0.97-1.05 at 15,000 km and 0.94-1.17 at the other altitudes.
2. New plates lie at Dec -27 to -9, below the old list, so their RA pattern is unknown. The size check is an extrapolation.
3. Power with the old list's RA-matched scatter is 77% for a 40% deficit if all entries are flashes, and 41% if 70% are. The pre-registration gave 97% and 73% at scatter 0.50 (56% and 33% at 1.0). O plates: 40% and 21%.
4. It uses whole-plate counts and ignores where on the plate the flashes fall. 18 of the 30 umbra plates are fully shadowed, so little is lost.
5. It assumes ln(count) is linear in umbra fraction; for a 40% deficit at half coverage the true value is -0.22, not -0.26.
6. Exposure, date and season are not matched; abs(b) and Dec enter only linearly.
7. The O-plate test re-uses the region where the hint was found, on the same nights. It is a repeat, not independent sky.

## Limits of this check
* Null surveys re-use the public plates, so they inherit any real shadow effect (N1) or the thin donor pools (N2, at least 15 plates).
* RA is the only strong count predictor modelled; season, exposure and sky brightness were not.
* The nuclear-test and USNO-B numbers were not recomputed. Kitty made no new numerical claim about them.
* Same-RA intervals resample 5-10 plates and are rough.
* The RA-bin tests are post hoc for this list.
