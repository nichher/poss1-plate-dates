# Earth-shadow test on POSS-I plates outside the public list

Run 2026-12-22. The plan was committed first (`prereg/extra_plates/`, commit b3252a0) and each test was run once, with the frozen code. **[post hoc]** marks anything decided later. This work was done with an AI research assistant and has not been peer reviewed.

## Result

**Inconclusive.** On 144 red plates that nobody had used for this test, plates in Earth's shadow have 0.92 times as many unexplained star-like marks as sunlit plates (one-sided 95% limits 0.78–1.11, p 0.25). By the rules fixed beforehand, this neither supports a shadow deficit nor counts against one. In the region of Villarroel et al. (RA 100–250°, Dec > 3°) only the blue plates were left to test. They give 0.95 (0.58–2.03), which is too uncertain to say anything.

## Why new plates

The public list `vanish-bruehl26` covers 635 red plates, and only a handful touch the shadow at geostationary height. POSS-I has more plates that were never used:

| plates that touch the shadow at (km) | 10,000 | 15,000 | 20,200 | 35,786 |
|---|---|---|---|---|
| public list | 66 | 40 | 27 | 6 |
| other red plates, before Sputnik | 81 | 55 | 34 | 19 |
| of these, in RA 100–250°, Dec > 3° | 0 | 0 | 0 | 0 |
| blue plates in that region | 17 | 10 | 7 | 2 |

So the red plates test the idea in a new part of the sky (Dec −27° to −9°). The blue plates repeat the original region on the same nights, on other glass and another emulsion.

## What was done

1. **Plates.** 148 red plates: Dec −27° to −9°, |b| > 10°, before 1957-10-04, times consistent. 112 blue plates in the original region. The 52 belt plates of this repository were kept out of the main test because a shadow ratio for them had already been published.
2. **Marks.** Star-like, isolated marks with no counterpart in Gaia, Pan-STARRS or AllWISE. Stars that moved since the 1950s were removed.
3. **Test.** Each plate's count is compared with plates in the same 30° of right ascension (25° for the blue plates), allowing for Galactic latitude and declination. The p-value comes from swapping counts between plates, so ordinary plate-to-plate scatter is included.
4. **Blinding.** Extraction had started before the plan was committed, but no count was opened until the plan was public and every plate was finished.

## All tests

| test | plates | in shadow | ratio (one-sided 95% limits) | p | Holm p |
|---|---|---|---|---|---|
| **primary: red, 15,000 km** | 144 | 30 | **0.92 (0.78–1.11)** | **0.25** | – |
| red, 10,000 km | 144 | 46 | 0.95 (0.81–1.11) | 0.30 | 1.00 |
| red, 20,200 km | 144 | 23 | 0.98 (0.80–1.23) | 0.44 | 1.00 |
| red, 35,786 km | 144 | 9 | 0.76 (0.56–1.03) | 0.16 | 0.98 |
| red, fainter marks (S/N ≥ 15), 15,000 km | 144 | 30 | 0.91 (0.78–1.08) | 0.20 | 0.98 |
| red plus 52 belt plates (not blind), 15,000 km | 196 | 40 | 0.98 (0.84–1.14) | 0.42 | 1.00 |
| blue, RA 100–250°, Dec > 3°, 15,000 km | 112 | 9 | 0.95 (0.58–2.03) | 0.43 | 1.00 |

Leaving out any one shadowed plate moves the primary ratio only between 0.89 and 0.95. The blue ratio moves between 0.68 and 1.12, largely because of one plate, XO424, with 506 marks against a median of 78.

## How to read it

* **What would have counted.** For a deficit: primary p < 0.05. Against: p ≥ 0.05 and a lower limit above 0.80. The lower limit is 0.78.
* **It depends on what our marks are.** On 16 plates of the public list, 29–71% of our marks were also in that list. If 70% of our marks were flashes with a true 40% deficit, the ratio would be about 0.72, which is outside the limits. If 30% were, it would be about 0.88, which fits well.
* **Power.** For a 40% deficit the primary test had about 73% power in the first case and 23% in the second. The blue test had 40% and 12%.
* **The two regions differ.** The earlier red-plate ratio of 0.53 at 15,000 km in RA 100–250°, Dec > 3° is neither confirmed nor contradicted here.
* **Checks [post hoc].** Plate-to-plate scatter was 0.51 in ln(count), as planned (0.50). Allowing for star density gives 0.92 (p 0.24), and counting per minute of exposure gives 0.90 (p 0.18).

## Deviations from the plan

* Star lists came from the ESA Gaia archive, not VizieR, for speed. On the one plate compared (XE704) both returned the same 31,867 stars.
* Two red plates and nine blue plates were finished on another machine after download failures, with the same code, before any count was opened.
* Four sunlit red plates were unusable under the frozen rules: XE825 and XE880 (coverage), XE753 and XE808 (too few reference stars). All shadowed plates were usable.

## Related checks

* **Satellites after Sputnik.** The same search on 16 plates from 1984–97 found no satellite flash trains and no shadow deficit. We expected only about one detectable flash per plate (a rough scaling), so this does not validate the method for satellites, and it does not fail it. The search does pick up asteroid trails along the ecliptic **[post hoc]**.
* **Second site at the same moment.** 186 POSS-I red plates have a simultaneous Harvard exposure of the field centre, but the deepest reaches only magnitude 14.9. The project github.com/damianfye/palomar-transients did a fuller version of this test first and also found it inconclusive.

## Files

* `all_tests.csv`, `all_tests.log`: the output of the frozen script. `plate_counts.csv`: count, coverage and shadow fraction per plate.
* `candidates.zip`: our marks and scan quality for the 260 plates (positions and shape measurements only).
* `umbra_counts.csv`, `power_prereg.csv`, `calibration_old_plates.csv`, `dss_scan_check.csv`, `control_*.csv`, `satellite_population.csv`, `pairs_*.csv`.

To repeat the test from these files:

```
python -I scripts/extra_plates/fetch_star_lists.py            # Gaia stars, 312 cones, roughly 1-2 hours
mkdir -p downloads/extra_plates/marks && unzip -q results/extra_plates/candidates.zip -d downloads/extra_plates/marks
cd prereg/extra_plates/prereg && python -I run_test.py ../../../downloads/extra_plates/marks ../../../downloads/extra_plates/stars \
    plate_list.csv f_disc.csv new_E_sample.csv O_sample.csv ../../../downloads/extra_plates/all_tests.csv
```

The belt-plate row also needs the tile tables of the belt test (`scripts/belt/b2_extract_plates.py`), whose location is a fixed path in the frozen `cleanlib.py`. Without them that row drops to the red plates alone; the other rows are unaffected.

The other scripts in `scripts/extra_plates/` (satellite control, second-site search) are kept as a record. They contain fixed paths of our working folder.
