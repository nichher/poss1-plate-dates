# Earth-shadow test on older German plates: a dead end

2026-12-22. We wanted a second telescope and a time before any artificial satellite. The best public set we found was the Hamburg 1 m reflector, 1913-1939, in the APPLAUSE DR4 archive. **Its source tables cannot answer the question, so we stopped before looking at any shadowed plate.** This is not evidence for or against a shadow deficit. The work was done with an AI research assistant and is not peer reviewed.

**What we did.** We used 18 plates outside the shadow (9 same-night pairs, chosen at random among plates reaching magnitude 16.5) to see whether the archive's source lists could show brief flashes at all. For plates that touch the shadow we used only dates and positions; no source on them was queried, counted or plotted.

**Why it fails**
- Removing Gaia stars, asteroids, known variables and the same-night partner plate leaves about 22 star-like sources per plate within 1 degree of the centre. They match no modern catalogue more often than chance.
- They also lack the stretched shape that real star images have away from the centre (0.01 +- 0.02, against +0.08 to +0.11 for stars). So most are not images of anything in the sky. One caution: our shape cut may also remove some real off-axis flashes.
- Counts vary from 0 to 204 per plate. With that scatter, detecting a 40% deficit (80% power, one-sided 5%) would need more than 100% of the leftovers to be real flashes, which is impossible. Even with perfect matching it would need 16%, or about 6% if every flash vanished in shadow. We expect fewer than 5%, a rough scaling and not a measurement.

**Useful by-products**
- The archive's astrometry is off by up to about 1 arcminute away from the centre. A refit brings it to about 2.4 arcseconds.
- 90 of 4,713 plates have a logbook sidereal time and Universal Time that differ by one day (`time_lst_check.csv`).
- Bamberg site coordinates appear with longitude and latitude swapped in some records.

**What might still work.** Measuring the scans directly, with shapes compared with real stars at the same distance from the centre, and controls matched in depth. We have not tried it, and 68 to 136 shadowed plate equivalents may still be too few.

Files: `stage1_*.csv` (completeness, cascade, shapes, controls), `power.csv`, `power_exposure.csv`, `time_lst_check.csv`, `pairs.csv`. The scripts in `scripts/german_plates/` are kept as a record and contain fixed paths of our working folder.
