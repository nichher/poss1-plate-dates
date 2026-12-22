# Pre-registration: Earth-shadow test on POSS-I plates outside the public transient list

Written 2026-12-21 (local date), before any candidate count of a new plate was opened. Extraction of the new plates had already been started on GitHub
runners (branch `extra-plates`); its outputs are unopened. The design uses only (a) the plate log, (b) the public list for the ORIGINAL 635 plates
(round 3) and (c) our own candidate lists on 16 original plates. Dr. Villarroel has not been asked to agree to this design.

## Sample
* **New E plates (148).** POSS-I red plates not in the SVO list, scanned in DSS, J2000 centre Dec -27 to -9, |b| > 10 deg, log time and scan-header time
  agreeing, taken before 1957-10-04. Excluded beforehand: the 52 belt-row plates (Dec -6; a shadow ratio on them was already published), and
  Dec < -27 (Pan-STARRS ends at Dec -30). List: `new_E_sample.csv`.
* **Her region.** No new red plate that reaches the umbra lies in RA 100-250, Dec > 3: the public list already has them all. That region can only be
  retested with the blue (O) plate of each field, taken just before or after the red one: 112 O plates, 9 reaching the umbra at 15,000 km
  (`O_sample.csv`; the RA bins of the region that contain an umbra plate). Same nights and same sky as the red plates, so this is a repeat with other
  glass, not an independent sky sample.
* A plate is used if the scan covers at least 80% of the 2.9-deg analysis disc and at least 10 reference stars are found. No plate is dropped for a low count.

## Counts
`e1_extract.py`, then `cleanlib.py`: point-like, isolated, unmatched in Gaia DR3, Pan-STARRS1 and AllWISE (5"), not a Gaia star moved by its proper
motion since the 1950s, FWHM 0.85-1.30 times that of real stars on the same plate, peak S/N >= 30. Count divided by coverage.
On 16 original plates (tables/calibration_old_plates.csv) this list contains 34-42% of the public transients, and 29% (11 plates near Dec 0) to
71% (5 other plates) of its entries are in the public list. No machine-learning probability exists for new plates, so S/N is the only quality threshold.

## Primary test (one)
* Region: the 148 new E plates. Altitude: **15,000 km** (topocentric umbra, mid-exposure). Threshold: S/N >= 30.
  Why: on the original plates the deficit in her region was deepest near 15,000-20,000 km, and 15,000 km has the higher power (30 umbra plates, 23.9 plate equivalents).
* Statistic: slope of ln(1+count) on the umbra fraction of the disc, after removing 30-deg RA bins, |b| and Dec row. The RA bins are the guard
  against a sparse strip like RA 38-60: a shadowed plate is compared only with plates at similar RA.
* p: one-sided (deficit), 19,999 swaps of plates' count residuals within RA bins. Effect size: exp(slope) = count ratio of a fully shadowed plate to a sunlit one;
  one-sided 95% limits from a plate bootstrap within RA bins (2,000).

## Secondary tests (six, one-sided, Holm-corrected at 0.05 over all six)
1-3. Primary at 10,000, 20,200 and 35,786 km. 4. S/N >= 15 list at 15,000 km. 5. New E plus the 52 belt plates at 15,000 km (not blind).
6. **Her region**: O plates at 15,000 km, 25-deg RA bins. If the O plates finish later, test 6 is run once, later, and counted as p = 1 until then.

## What counts
* **For the shadow idea:** primary p < 0.05 with ratio < 1. Called "strong" only if every leave-one-umbra-plate-out ratio is also < 1 and test 6 has ratio < 1.
* **Against:** primary p >= 0.05 and the lower 95% limit of the ratio above 0.80. (A true 40% deficit in public-list-type flashes gives about 0.72 if 70% of our
  entries are such flashes, 0.88 if 30%. So a limit above 0.80 speaks against a 40% deficit only if at least half of our entries are of that type; this will be said.)
* **Otherwise inconclusive.** p >= 0.05 alone is not evidence against. A significant excess in shadow is reported as such and counts against.
* A deficit would show fewer star-like marks on shadowed plates. It would not by itself prove objects in orbit (sky, season and airmass differences can remain).

## Power for a true 40% deficit (500 simulations per cell; tables/power_prereg.csv)
Columns: share of our entries that are flashes subject to the shadow. Plate-to-plate scatter 0.50 in ln(count) as on the 16 old plates; in brackets, 1.0 as in the public list.

| test | share 100% | share 70% | share 30% |
|---|---|---|---|
| primary, 15,000 km | 97% (56%) | 73% (33%) | 23% (10%) |
| 10,000 km | 100% (74%) | 87% (42%) | 36% (14%) |
| 20,200 km | 88% (45%) | 63% (26%) | 20% (11%) |
| 35,786 km | 56% (22%) | 31% (12%) | 11% (8%) |
| her region, O, 15,000 km | 70% (31%) | 40% (18%) | 12% (10%) |

The simulations used umbra fractions of the full 6x6 deg square (32 umbra plates at 15,000 km, 13 at 35,786 km); the test uses the 2.9-deg disc (30 and 9),
so true power is slightly lower, most of all at 35,786 km.

So the primary test has useful power only if most of our entries are the kind of flash the claim is about. The O-plate test is weak in every case. The purity on O plates has not been measured.

## Stopping rule
One look. The new E tests run once, when every plate has finished or failed three attempts, and only if at least 90% of the 30 umbra plates and 80% of the
others are usable. No plates are added afterwards. Any other analysis is labelled post hoc.

## Frozen files (SHA-256, folder prereg/)
    dbe9e1711645cf4ea656eb3f2106e9fa0ae53713e0cdbd4d833c75babcf1f594  cleanlib.py
    941e3acea8d4e6cd6c1825af988f9cbc99c3e38c1e41696c4290de8394a9409a  e1_extract.py
    40ab26ffb04bc44ae34f0ad70d5a14a713da8bd72cc7f3d13cbb42f3051a9dac  e2_hpm.py
    d161f2ee76420da7695134999d28817d8e000d3498a0f5fd554fd76d9df5d983  make_f.py
    f8ae66bbc9f16d5cfc5f312ddf9e8c8b26da73f44987db7d5a489b3168ded086  run_test.py
    54e398af1915482fcea21f1d511420a55cf98c535bbfbc869d6130f4007332cd  shadowstat.py
    aef811ae6af573002057898bde82bb996609c6605677d74a26c70fda6786871f  O_sample.csv
    94c4e2bf13d53cce5ead9763529985dcb35e46938c6a3981057a72603b63469a  f_disc.csv
    f4a66941f18ac5b4984ae876353155155e9277049269e216fd2d917e3e677bb8  new_E_sample.csv
    87a3caa670939bd3d28706d5a530dd390ad21d4674071bc5972dbf084b4d0374  plate_list.csv
