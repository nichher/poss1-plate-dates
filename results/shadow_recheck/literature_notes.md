# Literature check: the works VASCO cites as replications (2026-12-20)

Sources: the VASCO blog post of 2026-07-11 (vasconsite.wordpress.com), the arXiv PDFs (read in full unless noted otherwise), and github.com/euxoa/plates (cloned read-only, commit ad45adf, 2026-01-31). Nothing was run. All text is paraphrased.

**Not accessed in full.** Cann (2026c) on ESSOAr (10.22541/essoar.15002100/v1): only its title and an automated summary. Cann arXiv:2604.06234: abstract page only. Sinkkoinen's input data: not in the repo.

## 1. Busko 2026a (arXiv:2603.20407) and 2026b (arXiv:2606.08319)

* **2026a: data and method.** APPLAUSE scans of plates from the Hamburg 1.2 m Großer Schmidtspiegel, 1954–57: 41 plates in same-night sequences of 3 or more. Consecutive plates of one field are cross-matched without any external catalogue, and sources missing from the second plate are kept. Scan artifacts are removed with the X/Y double scans, the survivors are vetted by eye, and they are checked against USNO and Gaia.
* **2026a: result.** 70 candidates, of which 35 are "good". They are systematically narrower (FWHM) than stars of similar brightness, which the author reads as a sign of sub-second flashes.
* **2026a: limitations.** The author calls it preliminary. He notes that FWHM alone is not a reliable discriminator against artifacts. There are no statistics and no control sample.
* **2026b: data and method.** The abstract frames the paper around the POSS artifact criticism, but **the data are not POSS**. They are 398 plates (278 pairs, 1934–57) from the Hamburg 0.6 m Doppel-Reflektor, chosen because its images show strong coma. Transients were accepted only if their image shows coma oriented toward the plate centre, with size and visibility consistent with neighbouring stars of similar brightness.
* **2026b: result.** 11 transients, found essentially by eye. All fall in two small sky patches, all between 1949 and 1953, on 6 plate pairs. They have the coma signature, and the brightest shows saturation and halation.
* **2026b: limitations.** The author states that the sample is incomplete and not homogeneous. He accepts that visual vetting carries a risk of confirmation bias at faint levels. The vanishing-only search misses appearing transients. The abstract itself says the data do not establish the physical origin of the light.
* **(a) Plate defects or real light?** This is the strongest evidence that at least some plate transients are real light that passed through the telescope optics. But it concerns 11 events on other telescopes, and it says nothing about what fraction of the 107k POSS-I list is real.
* **(b) Orbit or atmosphere?** It does not bear on this. Coma shows only that light came through the optics. An atmospheric flash or any other point source would show the same coma. Busko presents the glint and nuclear ideas only as "consistent with" his data.
* **(c) XE472/XE532 or the Earth-shadow test?** No bearing. There is no overlap with any POSS-I plate. By a rough hand calculation, all 11 events lie roughly 30° to 105° from the antisolar point, well outside a GEO umbra of about 9°, so these data cannot test the shadow either.

## 2. Sinkkoinen (github.com/euxoa/plates)

* **Scope.** This repo addresses nuclear tests and UAP reports only. It has no Earth-shadow analysis.
* **Data.** Two Bruehl and Villarroel spreadsheets, neither in the repo: the Sci. Rep. daily file and a newer "CENTER_of_PLATE" file of daily counts. Both are keyed by `DATE_Sequence`, which is a calendar day with no time.
* **Dates used.** `convert_counts.R` takes `DATE_Sequence` as-is, with no correction. For the Sci. Rep. file, our repo showed that its daily counts equal counts rebuilt from the published SVO dates on all 2,718 days. So these are the DSS `DATE-OBS` dates, one day early for about 474 plates. I infer that the CENTER file uses the same convention but could not check it. Because the analysis works with day labels, whether a time marks the start or middle of the exposure does not matter.
* **Statistic and null.**
  * The model is a hurdle negative binomial with a shared latent predictor and a latent random walk for autocorrelation.
  * The covariates are a nuclear indicator and log(1+UAP) at lags −3 to +3 days, 14 coefficients in all.
  * Significance is a two-sided Bayesian p from the posterior sign, with each coefficient tested against zero and no multiplicity adjustment.
  * The headline nuclear result is the lag where the test falls one day before the transient date: +0.72, p 0.037.
* **Would our date fix change it? Very likely yes, in the lag at which the effect appears.**
  * His −1 d lag is the same as our "+1 day after a test" peak on published dates (RR 1.68, p 0.010).
  * On corrected UT dates, that peak moves to +2 days (RR 1.68, p 0.010), and the +1 lag falls to RR 1.14 (p 0.58) (our README table).
  * In his model, weight would therefore move from the −1 d coefficient to −2 d. That is a post hoc lag with no proposed mechanism.
  * Whether some coefficient stays below 0.05 cannot be known without his data. One p of 0.037 among 14 coefficients is weak in any case.
  * Caveat: UFOCAT sightings are probably labelled by local date, so for the UAP terms the night-of date may be the better match.
  * Not rerun: the input file is not public and the model needs CmdStan.

## 3. Cann 2026a (arXiv:2604.04950), 2026b (arXiv:2604.16470), 2026c (ESSOAr), and also arXiv:2604.06234

* **2026a.** Uses the Bruehl and Villarroel daily file, so the published dates (see §2). The outcome is whether a day is a "transient day". Each day gets the maximum 3-hourly Kp over the preceding 0–2 days, in 5 bins.
  * Cochran–Armitage trend Z −3.39 (p 0.0007).
  * Rates fall from 17.4% on quiet days to 2.4% at Kp 8–9, but the top bin has only 41 days and 1 transient day.
  * In a logistic model, adding Kp and lunar dummies raises the nuclear OR from 1.53 to 1.70.
* **2026b (and 2026c).** Plate sensitivity against Kp: DASCH limiting magnitudes (12,510 records) and MAPS `NSTARS` for 638 POSS-I fields, with MAPS epoch dates (convention not checked). Both are flat (p 0.23 and 0.67). Cann concludes that airglow explains at most about 12% of the suppression.
  * Caveat: `NSTARS` is dominated by Galactic latitude and does not probe completeness near the plate limit.
  * 2026c appears to be a version of 2026b that adds a combined 4.9–5.5σ.
* **2604.06234 (abstract only).** Reports post-storm suppression on days 7–21 and an "overshoot" on days 25–45, and proposes a dusty-plasma mechanism.
* **Does a one-day shift matter? Yes, potentially.**
  * The fix moves about 80% of observing nights by +1 day relative to the Kp series. That changes which 3-day window, and so which bin, each night falls in.
  * Storms last 1–2 days, so the sparse high-Kp bins, which carry the trend, are the most sensitive.
  * A larger problem: a "transient day" is effectively a Palomar observing night. The test therefore partly asks whether Palomar observed after storms, which follows weather, the Moon and survey intensity by year. Solar cycle 19 was rising in 1955–57.
  * Our approximate re-implementation (repo §6, not Cann's script) finds that the Kp association disappears once calendar year is controlled for: OR 0.92 (p 0.13) on published dates and 0.99 (p 0.88) on corrected dates.
* **Bearing on the shadow.** None. Cann takes the GEO altitude from the shadow claim. He does not test it.

## 4. Doherty 2026a (arXiv:2604.00056), 2026b (arXiv:2605.01190), and Bruehl et al. (arXiv:2604.18799)

* **Doherty 2026a, shadow test.**
  * **Times.** The catalogue's UTC timestamps for the 107,875 transients. These are the published start times, uncorrected. His own v2.0.0 catalogue fixed them only on 2026-12-10.
  * **Geometry.** A *geocentric* antisolar point with a fixed 8.50° cone. Topocentric parallax at GEO is several degrees, comparable to the cone radius, which may explain why his count (499) is higher than ours (322–427, topocentric).
  * **Normalisation.** The expected fraction (0.78%) is the *area* fraction of the 2° centre-of-plate fields that overlap the cone: 9 plates, 62.4 of 7,980 deg². It is not weighted by transients and not computed per plate.
  * **Uncertainty.** He gives **no p-value and no by-plate uncertainty** for the shadow result; "significantly below" is asserted. Our repo could not reproduce his sunlit-only IRR of 3.98.
  * **Nuclear part.** Uses the daily file with published dates. The NB dispersion appears fixed at 1 (see our repo).
* **Doherty 2026b.** Uses the published v4 dates. His alignment test does use a per-plate Monte Carlo null, which is the right unit. The ecliptic χ² (p 3×10⁻⁸²), however, treats every source as independent. A one-day date error shifts sidereal time by about 4 min, or about 1° in the projected longitudes. It would also change the nuclear-window flags in his table.
* **Bruehl et al. ML paper (Bruehl, Doherty, Streblyanska, Villarroel).**
  * **Dates.** 370 "strict" dates. Our repo traced that list to the published SVO dates.
  * **Shadow geometry and control.** A topocentric 3D penumbra (8.96° at GEO). The control is 100 random points per plate on 626 plates, which they rebuilt by clustering transients by date (control fraction 0.692%).
  * **Shadow statistics.** One-sided binomial tests per decile, so transients are treated as independent and there is **no plate-level error**.
  * **Nuclear statistics.** Their nuclear test does use observation dates as the unit, explicitly to avoid within-date clustering. That is the same reasoning as our by-plate resampling.

