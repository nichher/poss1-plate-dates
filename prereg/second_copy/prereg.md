# Preregistration: Earth-shadow and test-date checks on marks seen on both glass copies

Written 2026-12-22, before any umbra flag or test date was joined to the copy-2 result. Freeze this file, `tables/copy2_status_v2.csv.gz`, `tables/per_plate_counts_v2.csv` and the run script by SHA-256 in a public commit. Two run scripts (`run_confirmed.py`, and `second_confirmed.py` for the two primaries) were tested on shuffled counts only. Run once.

## Change made before the run (2026-12-22, 15:50 UTC)
Scan B ends about 2.9 to 3.3 deg from the plate centre, at a different place on each side of each plate. A mark beyond that edge is not a flaw, it is simply not covered. So for all 14,608 marks more than 2.85 deg out we checked, without using the match result, that the second scan has detections of the same plate further out than the mark. 14,346 are proved by the catalogue near the mark and 249 by a separate query. Seven are outside and six could not be checked; both kinds are now "not covered". In the clean list this moved 6 one-copy and 4 both-copy marks. No umbra flag or test date had been joined to any real count. Everything else is unchanged.

## Already known when this was written
* The same tests on the full list, all marks together: shadow ratio 0.88 at 10,000 km and 0.79 at 15,000 km (swap p 0.20 and 0.13); 0.53 at 15,000 km in RA 100-250, Dec > 3; test-date risk ratio 1.45 on the published dates and 1.20 on corrected dates.
* Our 148 new red plates: 0.92 at 15,000 km (p 0.25).
* The copy-2 split by year, brightness and position on the plate. Not known: anything about the split against shadow or test dates.
* So this is not a blind test of the total counts. What is new is the comparison of the two classes on the same plates.

## Data
* **Clean list:** the 107,875 rows of vanish-bruehl26 minus moved stars (`moved_stars.csv`, 2,695), misplaced stars (`misplaced_rows.csv`, 4,840) and suspect rows (`suspect_rows_no_star.csv`, 577) = 99,763 rows.
* **Both-copy marks (B):** `copy2 = counterpart` (81,332): SuperCOSMOS detection of the same plate number within 1.5" after local registration.
* **One-copy marks (S):** `copy2 = no counterpart` (17,217). About 2 to 4 in 100 of these are really present or undecidable (pixel sample).
* `not covered` rows (1,214) are left out. A plate is used if B + S >= 10.
* Class S is the built-in control. A mark on only one copy was not on the original plate, so no event in the sky can change its number.

## Test 1 (primary): Earth's shadow
* Per plate, y = ln((B + 0.5)/(S + 0.5)).
* f = umbra fraction of the plate at mid-exposure seen from Palomar, column `f15000` of `extra_plates/blind_geometry/umbra_fractions.csv`.
* Slope of y on f after removing 30-deg RA bins, |b| and Dec (`shadowstat.py`, unchanged). p one-sided (deficit of B), 19,999 swaps of residuals within RA bins, seed 20261222.
* Effect: exp(slope); one-sided 95% limits from 2,000 plate bootstraps within RA bins.

## Test 2 (primary): dates of nuclear tests
* Each plate gets its corrected UT date (`plate_times_corrected.csv` in the public repo's data folder). Per date, y as above with B and S summed over plates. Dates with B + S >= 10.
* Window: the 124 test days of the authors' file, plus or minus one day.
* Statistic: mean y inside minus mean y outside. p one-sided (excess of B) from all circular shifts of the window flags along the ordered nights, leaving out shifts below 5 nights.

The two primaries are Holm-corrected together at 0.05.

## Secondary (Holm over 1-5 and 7; number 6 is a control, not a claim)
1-3. Test 1 at 10,000, 20,200 and 35,786 km. 4. Test 1 at 15,000 km in RA 100-250, Dec > 3. 5. Test 1 with ln(1 + B) alone. 6. Test 1 with ln(1 + S) alone: must show no effect. 7. Test 2 with the published dates.

## How it will be read
* **For the shadow claim:** Holm p < 0.05, ratio < 1, and secondary 6 not significant. If S falls in the shadow as well, the cause is the plates, not the shadow.
* **Against a 40% deficit:** p >= 0.05 and the lower limit above 0.80, for the case that at least half of B is the claimed kind of flash.
* **For the date claim:** Holm p < 0.05 with an excess.
* **Otherwise inconclusive.** p >= 0.05 alone is not evidence against.
* A positive result would show that both-copy marks follow the shadow or the dates. It would not show what they are: they may still come from the shared positive.

## Power (one-sided 0.05, before Holm; counts shuffled between plates or nights, effect then injected)
These runs used all plates and dates, without the minimum of 10 marks. Shadow, true 40% deficit; columns: share of B that is the claimed flash. 400 simulated surveys per cell.

| test | umbra plates | 100% | 50% | 30% | no effect |
|---|---|---|---|---|---|
| **15,000 km, all sky (primary)** | 40 | **81%** | 30% | 13% | 4.5% |
| 10,000 km, all sky | 66 | 97% | 42% | 18% | 5% |
| 20,200 km, all sky | 27 | 51% | 15% | 8% | 3% |
| 35,786 km, all sky | 6 | 17% | 10% | 7% | 3% |
| 15,000 km, RA 100-250, Dec > 3 | 10 | 26% | 11% | 9% | 5% |

Test dates, 54 window nights of 352 assumed; 1,000 simulated surveys per cell.

| true excess in the window | 100% | 50% | 30% |
|---|---|---|---|
| 20% | 47% | 20% | 13% |
| 45% | **91%** | 52% | 27% |
| 80% | 100% | 86% | 56% |

If fewer than half of the both-copy marks are the claimed flashes, neither test can settle a 40% shadow deficit. The authors' region alone is too small to test it at any share.

## Not allowed afterwards
No change of radius, classes, exclusions, altitudes, windows or minimum counts. Anything else is labelled post hoc.
