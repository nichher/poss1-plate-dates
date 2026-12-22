# Round 3 plan (written 2026-12-21, before any round-3 result was computed)

Known beforehand (not blind): the round-2 numbers (5 umbra plates, ratio 0.55-0.58, Poisson z 7-8, bootstrap z 1.0-1.6), the
per-plate counts of those 5 plates, and the authors' published ML-paper outputs (US-only nuclear ratio 1.84, p 0.025). The SVO list
already carries a `prob` column, so analysis C is possible. Anything not listed here is labelled "post hoc" in the report.

Common: SVO list (107,875 / 635 plates); corrected times (primary), published times (secondary); mid-exposure (primary), start
(secondary); topocentric umbra; uniform control U, 180 points/plate, seed 1. One-sided tests for a deficit.

## A. Power of the plate bootstrap
Shadow fractions f_p: real plates, real corrected times, 42,164 km. Counts: n_p drawn with replacement from the counts of the
plates with f_p=0 (M1, primary); negative binomial fitted to them (M2); drawn within 10-deg Dec bands (M3). T_sh ~ Binomial(n_p,f_p).
Injected deficit d = 0, 20, 40, 60, 100 %: (S1) only inside the umbra; (S2) whole plate thinned on every plate with f_p>0.
2,000 simulated surveys per cell, 1,000 plate resamples each. Detection thresholds: Poisson z>1.645, 3, 5; bootstrap z>1.645 and
z>3; bootstrap p<0.05; and a plate-swap/permutation p<0.05 as a size-correct reference.
Rules: d=0 rows give the false-positive rate; a test is "calibrated" if FPR at nominal 5% lies in 3-8%. Bootstrap "has useful power"
at a given d if its detection rate at nominal 5% is >=80%; "little power" if <50% at d=40%. If little power at 40%, "1.0-1.6 sigma"
must be called uninformative, not evidence against the shadow claim, and our published wording must change. If the Poisson test
FPR at z>3 exceeds 5%, its sigma cannot be read as a significance either. Both statements are to be reported whichever way they cut.
Extra: distribution of bootstrap z at d=40%; how many umbra plates would give 80% power (umbra plates replicated 2,4,8,... times).

## B. Deficit versus altitude
Altitudes above the surface (km): 500, 1000, 2000, 3500, 5000, 7500, 10000, 15000, 20200, 25000, 30000, 35786, 45000, 60000, 80000,
100000, 150000, 200000 (18). Report plates touched, T and control in umbra, ratio, Poisson z, plate-bootstrap 95% interval and z.
Samples: full list; cut 100<RA<250, Dec>3 (applied to transients and to control points).
Null for significance: plate-swap (move each plate's whole transient pattern to another plate's position and time, 2,000 swaps; in the
cut, only among plates centred in it). It keeps plate-to-plate count variation and on-plate patterns. Global p: maximum standardised
deficit over the 18 altitudes compared with the same maximum in each swap. Rule: evidence for a shadow deficit if global p<0.05
(corrected times, mid-exposure). Secondary: swaps within 10-deg Dec bands. Also split into plate-wide and within-plate parts.

## C. ML-probability thresholds
prob >= 0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8 on both samples, GEO and all altitudes; same swap null; global p over 8 x 18 cells.
Trend: ratio at GEO versus threshold, compared with swaps (slope). Note: the classifier uses plate-level features, so the threshold
also selects plates; count how many transients each umbra plate keeps.

## D. XE472 / XE532
No plate is dropped as a "correction". Report leave-one-plate-out ratios for every umbra plate as leverage. Independent quality evidence,
not using transient counts: (1) USNO-B1.0 completeness of the POSS-I E plate: share of objects with second-epoch R2 in 18-19 (and
19-19.5) that also have a first-epoch R1, within 1 deg of plate centre, for the 5 umbra plates and ~40 comparison plates chosen by
seed at similar |b|; (2) DSS plate grade; (3) VI/25 E-plate rating; Rule: "poor plate" if completeness is below the 10th percentile of
the comparison plates; otherwise say there is no independent sign of poor quality.

## E. Probability-weighted nuclear test (Bruehl et al. 2026)
Reproduce the authors' public code output (370 strict dates, US tests, ratio 1.84, p 0.025). Then change one thing at a time:
corrected plate dates (same plates; and all 635 plates), test list as published / without 1955-11-18 / 11-18 replaced by 11-22 /
also without the 1955-11-01, -03, -05 days if these are zero-yield safety experiments. Same for the daily-file RR of Bruehl & Villarroel
2025. Same one-sided permutation (10,000, seed 42) and Mann-Whitney; two-sided and a calendar-shift null as extra. Rule: p<0.05 on the
authors' own primary test counts as "survives". Lags -3..+3 reported for all variants, no lag promoted after the fact.

### Amendment 1 (after comparing the two public test lists, before running any nuclear statistic)
1955-11-18 is only in the daily file; the 2026 paper's list (`nuclear_tests_1949_1957.csv`) does not contain it, so removing it cannot change
the 2026 test. That list, however, lacks all 11 Upshot-Knothole tests of 1953 and Teapot MET (1955-04-15), which the daily file has and the DOE
list confirms. Added scenario for E: US list completed with those 12 tests ("completed"). This is an input check, not a planned variant.
Main comparison = {list as shipped, completed} x {published, corrected dates}; the safety-experiment rows are secondary.
