# Round 4 plan (written 2026-12-21 before any round-4 number was computed)
Known beforehand: all round-3 numbers, the referee report (K3), the frozen pre-registration. New plates: geometry files only; no counts.

* Input: SVO list, 635 plates, corrected times, mid-exposure, topocentric umbra; every item with (105,180) and without removal (107,875) of the 2,695 moved stars.
* Swap statistic: transients in the umbra. K[i,j,h] = transients of plate i in the umbra when its pattern sits at plate j (exact, not approximated).
* Global statistics over the same 18 altitudes: MAXZ (planned in round 3) and MINP (rank based; post hoc in round 3 and here). MINP is computed with the
  observed survey ranked together with its swaps (single-step Westfall-Young; exact under exchangeability). Also Bonferroni.
* Swaps within RA bins, all reported. Full list: none, 90, 60, 45, 30, 20, 15 deg, and 30 deg shifted by 15; 30 deg x Dec 30 deg. Her region (100-250): none, 75, 50, 30,
  25, 15 deg, and 25 shifted by 12.5; 25 deg x Dec 30 deg. Headline widths: 30 deg (full) and 25 deg (region), because the frozen new-plate test already uses them.
* Calibration: null surveys made two ways. N1: real plates permuted within +-10 deg-type RA bins (20 deg, offset 7). N2: each plate gets the pattern of a random
  plate within 10 deg of RA that has no umbra at >= 10,000 km (drawn with replacement; inside the region only region donors). Size at 5% and 1%. Power: N2 plus thinning of
  transients inside the umbra at 15,000, 20,200 or 35,786 km by 40% or 60%.
* Same-RA comparison: numerator = transients actually in the umbra; dense (3,600-point) umbra fractions; donors +-8 and +-12 deg, all or far-only; mean and median.
* Then every other numerical claim in K3.
* A claim is "right" if the recomputed number agrees with it to rounding or Monte Carlo error; "partly" if the number is right but the inference is not.
