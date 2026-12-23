# Misplaced ordinary stars in the public list (2026-12-22)

> **Version 1.0.1 (2026-12-22):** the corrected-date rows below were rerun after five plate dates were corrected (see "Corrections" in the main README; before: p 0.24, and 0.087 / 0.041 / 0.060 / 0.063). `old_vs_new_values.csv` still holds the version 1.0.0 values. None of the five plates has a misplaced star. `results/v1.0.1_old_and_new_numbers.csv`

**At least 4,840 of the 107,875 entries (4.5%) of `vanish-bruehl26` are ordinary stars listed at the wrong position.** They sit on 17 of the 635 plates. 3,618 of them are on XE524, the plate with the most entries (87% of its 4,166). The next are XE296 (442 of 752), XE500 (303 of 407), XE414 (82) and XE292 (59).

![Eight entries from XE524: at the listed position the later photo is empty, and the star sits a few arcseconds away](vanished_stars_still_there.png)

This is data cleaning done after seeing earlier results (post hoc). It is not peer reviewed. It was done with an AI assistant (Claude, Anthropic).

## How we know
* On these plates the listed positions are off by about 4 to 18 arcseconds, in a smooth pattern that grows towards the plate edge. Shift them back and each of the 4,840 lies on a Gaia DR3 star brighter than G = 19.5. The same test with the shift turned by 90, 180 or 270 degrees finds about 3 matches.
* We looked at 20 randomly chosen XE524 entries on the images (`image_check.csv`). All 20 are stars visible on both the 1950s and the later survey.
* A second method, which uses only the difference between two published plate solutions and no fitting, finds 4,173 rows, 4,156 of them the same.
* A third, separately written check on XE524, XE296 and XE500 found the same shifts. Two ordinary plates (XE435, XE564) show nothing of the kind.

## Likely cause
Solano et al. (2022, arXiv:2206.00907) took the images from the ESO copy of the Digitized Sky Survey and kept sources with no Gaia or Pan-STARRS counterpart within 5 arcseconds. For these plates the ESO copy carries a poor plate solution, so an ordinary star can end up more than 5 arcseconds from its catalogue position. For XE524 the STScI copy has a good solution (median error 0.3 arcseconds). We checked the ESO solution against Gaia over the whole field of four affected plates. For XE112, XE268, XE312 and XE381 (33 rows together) the cause is assumed, not shown.

## Effect on results that use the list
| result | full list | without XE524 | without all misplaced stars | also without the 2,695 moved stars |
|---|---|---|---|---|
| nuclear tests, any entry that day, published dates | RR 1.45, p 0.008 | same | same | same |
| nuclear tests, any entry that day, corrected dates | RR 1.20, p 0.23 | same | same | same |
| mean entries per day, in / out of window, published dates | 1.60 | 1.67 | 1.63 | 1.61 |
| mean entries per day, in / out of window, corrected dates | 1.31 | 1.38 | 1.33 | 1.32 |
| probability-weighted 2026 test, published dates | p 0.025 | p 0.005 | p 0.007 | p 0.007 |
| **probability-weighted 2026 test, corrected dates** | **p 0.091** | **p 0.044** | **p 0.067** | **p 0.070** |
| Earth-shadow ratio at geosynchronous altitude, all sky | 0.58 | 0.60 | 0.60 | 0.62 |

* The main nuclear-test result does not change. XE524 lies outside the test window under every date convention, so removing it raises count-based ratios slightly.
* One secondary test moves towards the published claim. On corrected dates it crosses 0.05 only if XE524 alone is removed, and its calendar-shift p stays at 0.12 to 0.17.
* The Earth-shadow test stays inconclusive. XE524 is not in the shadow at the altitudes tested.
* All 340 compared values: `old_vs_new_values.csv`.

With the moved stars (main README), at least 7,535 entries (6.98%) are ordinary stars. They are concentrated: 48% of them are on XE524, and most of the moved stars are at high declination, so the share does not carry over to other parts of the list.

## Limits
* A lower bound: patches with fewer than four such stars, and stars fainter than G = 19.5, are missed.
* 577 further entries lie in the same shifted areas without a Gaia match (`suspect_rows_no_star.csv`). Treat their positions as unreliable. They are not counted above.
* About 3 of the 4,840 matches are expected to be chance.
* Not rerun: the satellite-track scripts and the round 4 simulations.

## Files
| file | content |
|---|---|
| `misplaced_rows.csv` | list row, plate, listed and corrected position, Gaia DR3 source, separation |
| `suspect_rows_no_star.csv` | the 577 further rows |
| `per_plate.csv` | counts per plate |
| `old_vs_new_values.csv`, `second_path_headline.csv` | results before and after, and the second method |
| `header_solutions.csv` | ESO and STScI plate solutions compared |
| `image_check.csv` | the 20 random entries |
| `scripts/` | code as run, with local paths replaced by WORKDIR, REPO and DATA |
