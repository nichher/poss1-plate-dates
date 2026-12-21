# Earth-shadow recheck: the pooled-control test (2026-12-20)

B. Villarroel pointed out (21 Dec 2026) that our earlier Earth-shadow method note used a rotation null that conditions on each plate's transient count, so it cannot see suppression across whole plates. This folder reruns the pooled-control test of Villarroel et al. (2025, PASP 137:104504, Sect. 8) on the 107,875-transient VASCO list, with the original and the corrected plate times, and adds a plate-level error. Literature notes on related work are in `literature_notes.md`.

**Files.** `pooled_shadow_pilot_repo.csv` (all variants; `t_old` = original times, `t_repo` = corrected times from `data/plate_times_corrected.csv`), `shadow_plates_table_repo.csv` (per-plate table of umbra plates), `shadow_plates_pilot_repo.csv`, `pooled_ratio_leave_out_repo.csv`, `rotation_null_pilot_repo.csv`, `pooled_shadow_belt.csv` (belt plates, first run) and `pooled_shadow_belt_repo.csv` (belt plates, rerun from the committed candidate tables). The `t_new` rows use a superseded rule that shifted 462 plates (`data/shadow_recheck_superseded_shift_plates.csv`) and are kept for comparison only. Files without `_repo` are the earlier run. Their `t_old` and `t_new` rows are repeated exactly in the `_repo` files, and they are kept for reference only.

**How to reproduce.** From a fresh clone, with Python 3 and `pip install -r requirements.txt`:

```
python -I scripts/shadow_recheck/run_shadow_recheck.py            # writes results/shadow_recheck/*_repo.csv
python -I scripts/shadow_recheck/run_shadow_recheck.py --out /tmp/x  # or write somewhere else, to compare
```

It takes about 2 minutes on 2 CPUs, plus a one-time download of about 15 MB. No other script needs to be run first. The script does the following:

* **Downloads the VASCO list.** It fetches the full SVO lists `vanish-bruehl26` (107,875 transients on 635 plates) and `vanish-bruehl26-controlsample` (100 random points per plate) as CSV from SVO's cone-search service (`https://svocats.cab.inta-csic.es/<catalogue>/cs.php?RA=180&DEC=0&SR=180&VERB=2&format=ascii`) into `downloads/svo_full/` (git-ignored). It then checks their SHA-256 against the copies used here (the transient list: `e7d62441…37e7af`, the control list: `64c91157…2432fa`; full values in the script). The SVO pages give an acknowledgement text but no licence, so these files are downloaded, not redistributed. If SVO updates the catalogue, the script stops; `--no-verify` runs it anyway.
* **Builds the plate table.** Centres and exposures come from `results/hour_angle_check.csv` (VizieR VI/25), the published start time is the SVO list's first `ut_observation` for each plate, and corrected times come from `data/plate_times_corrected.csv`.
* **Draws our uniform control.** Its 180 points per plate (6°×6° tangent-plane square) use seed 1. Umbra flags are computed at 42,164 km at exposure start and mid-exposure.
* **Runs all the tests.** These are the pooled test (seed 7), the leave-plates-out ratios and the rotation null (seed 11). It then runs the same pooled test on the 52 belt plates from `results/belt/candidates.csv.gz`, `results_perplate.csv`, `plates.csv` and `plate_summary.csv` (seeds 5 and 3).

**What was checked (2026-12-20).** We ran the script with `python -I` in a fresh clone, with the SVO files freshly downloaded; both checksums matched. All five `*_repo.csv` pilot files came out **byte-identical** to the committed ones. `pooled_shadow_belt_repo.csv` matches `pooled_shadow_belt.csv` exactly for four of the five candidate levels. The exception is `vasco_like_noblue`. The committed candidate table has 20 more candidates on XE669, because its blue-plate table was regenerated for the public belt release; none of them is in the umbra. That level therefore has 9,216 candidates instead of 9,196, and its ratio is 1.112 / 1.086 (new / old dates) instead of 1.115 / 1.088. Its plate-bootstrap z is −0.75 / −0.56 instead of −0.76 / −0.57. None of the conclusions below changes.

## 1. What she recommends

* **Blog post** (vasconsite, 2026-07-11). Normalise by the *total* transient and control counts, not plate by plate, because per-plate normalisation "would effectively cancel the effect". Do not build the null from the observed transient distribution. Use an independent control, for example Monte Carlo points. Use the ~107k list, whole plate scans and accurate times. The benchmark is the plate-based 7.6σ, not the hemispheric 22σ.
* **PASP 137:104504, Sect. 8.** 106,339 (or 107,875) transients, of which 349 (0.32%) fall in the umbra. The control is 180 uniform random points per plate (a 6°×6° plate), 114,300 points in all, of which 610 (0.53%) fall in the umbra. That is a 39% deficit, stated as 7.6σ. The errors are Poisson on the pooled counts, added in quadrature. Each transient is treated as independent.

## 2. Is her point right?

**Yes, about what our test can see.** Our rotation null keeps every plate's transient count fixed and only moves the shadow within the plate. So it measures only the *within-plate* deficit: fewer transients in the shadowed part of a plate than in the rest of the same plate. If transients were suppressed across a whole plate that lies (partly) in shadow, our null would absorb that suppression into the plate's count, and the test would never see it. Our wording "no shadow deficit" is therefore too broad. The correct statement is "no within-plate deficit".

**One part of her framing we would query politely.** The pooled test is sensitive to plate-wide suppression, but it is equally sensitive to anything else that makes shadow-touching plates have fewer transients: plate quality, exposure, season, declination, or how the list was built. Her own blog argues that defects "do not care where the Earth's shadow falls on the plate". That argument favours the within-plate comparison as the cleaner physical test. Also, the Poisson error treats ~107k transients as independent. In fact transients come in plate-sized clusters (12 to 4,166 per plate; median 131, mean 170), and only 5–8 plates touch the umbra at all.

## 3. New result: the pooled-control test she recommends, on our sample

The statistic is pooled f_T = T_shadow/N_T against f_C = C_shadow/N_C. We ran it with two independent controls: (C) the 100 uniform points per plate shipped with the list, and (U) our own 180 uniform points per plate in a 6°×6° square, which is the PASP recipe. Shadow is evaluated at exposure start and mid-exposure. Times are either the original SVO times or the corrected UT times from the repo's table `data/plate_times_corrected.csv` (474 plates shifted by +1 day, with asteroid checks; for example XE472's published date is correct and XE369 needs +1 day).

| times | epoch | ctrl | T in umbra / 107,875 | ctrl % | ratio | deficit | Poisson z (PASP-style) | plate-bootstrap z (p) | plates in umbra |
|---|---|---|---|---|---|---|---|---|---|
| original | start | U | 322 (0.30%) | 0.50% | 0.59 | 41% | **7.6** | 1.4 (0.07) | 5 |
| original | mid | U | 427 (0.40%) | 0.57% | 0.69 | 31% | 6.0 | 1.0 (0.15) | 8 |
| original | mid | C | 427 | 0.58% | 0.68 | 32% | 5.1 | 1.0 (0.15) | 7 |
| corrected | start | U | 264 (0.24%) | 0.45% | 0.55 | 45% | 8.1 | 1.5 (0.04) | 5 |
| corrected | mid | U | 310 (0.29%) | 0.50% | 0.58 | 42% | 7.9 | 1.4 (0.07) | 5 |
| corrected | mid | C | 310 | 0.51% | 0.56 | 44% | 6.8 | 1.5 (0.05) | 5 |

(The full 8 variants are in `pooled_shadow_pilot_repo.csv`, rows `t_old` and `t_repo`. Plate-bootstrap z ranges from 1.0 to 1.6, with p from 0.03 to 0.15. The fourth corrected variant, start/C, gives 47%, Poisson z 7.1, bootstrap z 1.6 (p 0.03).)

* **We reproduce her number.** With her recipe (uniform 180 points per plate, original times, shadow at the recorded start time) we get a 41% deficit at 7.6σ (Poisson). Her published values are 39% and 7.6σ.
* **The corrected dates do not remove the pooled deficit.** It is 42–47% (z 6.8–8.1 Poisson), slightly larger than with the original times. The date fix changes which parts of plates are shadowed, and it drops XE356 and XE413 out of the umbra. Under corrected times the same five plates touch the umbra at start and mid-exposure: XE369, XE415, XE422, XE472 and XE532 (`shadow_plates_table_repo.csv`).
* **The pooled significance is driven by plates, not transients.** Resampling plates (cluster bootstrap, 4,000 draws) gives z = 1.0–1.6 (p 0.03–0.15) for the same deficit. Only 5–8 plates carry any umbra.
* **Decomposition.** Pooled expectation = N_T × f_C. The expectation conditioned on each plate's count is Σ n_p f_p. The gap between the two is the plate-wide part.
  * **Plate-wide part.** Ratio 0.61–0.69: shadow-touching plates have fewer transients than the average plate. We tested it by permuting plate counts (or exposure-normalised rates) among plates, 20,000 times, both across all plates and within 10° declination bands. p = 0.10–0.28. That is not distinguishable from ordinary plate-to-plate scatter, but it is not excluded either.
  * **Within-plate part.** Ratio 0.82–1.00 against the uniform control. The rotation null (which models the plate-edge concentration) gives 0.93–1.01, with p 0.24–0.64 for both date sets (`rotation_null_pilot_repo.csv`; corrected times 264 vs 279 expected at start and 310 vs 329 at mid-exposure; this agrees with the repo's `results/shadow_test.csv`).
* **The shadow plates** (`shadow_plates_pilot_repo.csv`, mid-exposure, both date sets; corrected-time table in `shadow_plates_table_repo.csv`).
  * XE422 lies fully in umbra and has 122 transients (3.05/min; 56th percentile of rate). XE415 (58–65% shadowed) is at the 91st percentile. XE369 (39–49% shadowed, 94 transients) is at the 33rd percentile.
  * XE472 (84% shadowed at mid-exposure with either date set, since its published date is correct; 13 transients) and XE532 (42–54% shadowed, 12 transients) are at the 4th–6th percentile.
  * **Dropping just those two plates moves the pooled ratio from 0.53–0.69 to 0.83–1.07** (`pooled_ratio_leave_out_repo.csv`). So the pooled deficit in this sample rests mainly on two plates with about a dozen transients each. We do not know why those plates have so few.
* **Belt plates (our own candidate lists, 52 plates, `pooled_shadow_belt.csv`; rerun in `pooled_shadow_belt_repo.csv`).** The pooled test gives an *excess* in the shadow, not a deficit: ratio 1.09–1.32 across the five candidate levels and both date sets. The plate-bootstrap z for a deficit is −0.6 to −1.5. That this comes out at "−5σ" under naive Poisson errors shows the same clustering problem in reverse. The result is again carried by 2–3 plates: XE701 (88% of the field in shadow, count at the 65th–71st percentile), XE673 and XE674. Caveat: these lists still contain plate defects and are not the VASCO list. (The belt run uses the geo pipeline's own corrected times. Of the 20 plates whose times differ between the old 462-plate rule and the repo table, two are belt plates, XE584 and XE587, and neither touches the umbra at either date, so the belt numbers are unaffected. The rerun takes its times from `results/belt/plates.csv`, which also differs from the first run for XE683 and XE692, by one day each. Neither of these touches the umbra either.)

**Bottom line.** Her methodological point is right: our test was blind to plate-wide suppression, and our wording overstated what it showed. Run her way, our copy of the VASCO list gives the same ~40% pooled deficit (31–43% with the original times, 42–47% with the corrected ones), and the same 7.6σ under her Poisson errors. But once the plate clustering is allowed for, the deficit is at most marginal (1.0–1.6σ). It comes almost entirely from plates having fewer transients overall, not from fewer transients in the shadowed part of each plate. It depends mainly on two low-count plates. With 5–8 shadow plates, this sample cannot tell real plate-wide suppression from ordinary plate-to-plate variation. A decisive test needs many more umbra-crossing plates (other surveys, or POSS-I plates beyond this list), or plate-level covariates (limiting magnitude or background, exposure quality, the selection history of each plate's transient count) to model the counts.

