# Are the marks on both glass copies? (added 2026-12-22)

> **Version 1.0.1 (2026-12-22):** five plate dates were corrected after the preregistered run (see "Corrections" in the main README). The numbers here are those of the registered run and its frozen inputs. Rerun with the corrected dates: test dates 0.98 (p 0.54) instead of 0.97 (0.59), adjusted both-copy counts 1.10 (0.21) instead of 1.09 (0.20), shadow unchanged. No reading changes. `results/v1.0.1_old_and_new_numbers.csv`

The STScI (DSS) and SuperCOSMOS scans of the POSS-I red plates were made from two different glass copies. A mark on only one copy most likely was not on the original plate.

1. **About 82 of every 100 marks on the public list are on both copies** (81-84), after removing known ordinary stars.
2. **About 17 of every 100 are on one copy only.** In a pixel check of 373 of them, 356 (95%) show nothing on the second copy, where a typical mark should have stood out at about 31 sigma. That is what flaws, dust or scan errors of one copy look like. A small share of real marks lost in copying cannot be ruled out.
3. **"On both copies" is not proof of light from the sky.** Both copies come from one shared intermediate positive, so a flaw there shows on both. That copying was proposed as the source of such marks by Hambly & Blair (2024, [arXiv:2402.00497](https://arxiv.org/abs/2402.00497)).
4. **A figure of about 40% unconfirmed (49,139 of 122,820 rows) is mostly missing coverage.** The second scan stops short of the plate edge. Where it covers, about 19% are unconfirmed.
5. **We find no dip in Earth's shadow and no significant rise at nuclear-test dates for marks on both copies.** The preregistered test compares both-copy with one-copy marks. A follow-up on both-copy counts alone, added after an outside review, agrees (section 5b). The date result is inconclusive, not a disproof.
6. **The list's machine-learning probability hardly predicts whether a mark is on both copies:** 80-85% in every tenth, 85% in the highest and 84% in the lowest.

**[post hoc]** marks what was decided after seeing data. The work was done with AI assistance (Claude) and is not peer reviewed.

## 1. Result

Counts: 99,763 clean rows = 98,549 covered by the second scan (81,332 on both copies, 17,217 on one) + 1,214 not covered. The raw share is 82.5%; 82.4% is after removing chance matches. Ranges in this section are 95%, from resampling whole plates.

| sample | marks | counterpart on copy 2, chance removed (95% range over plates) |
|---|---|---|
| **clean public list** | 98,549 | **82.4% (81.1-83.5)** |
| clean list, each plate counted equally (one mark per plate) | 634 | 77.8% (74.6-81.0) |
| pilot, 14 plates (12 chosen for their many moved stars) | 3,167 | 87.7% with pixels, 11.1% absent, 1.2% undecided |
| 9 random plates, own star registration (2 also in the pilot) | 1,296 | 76.2% raw |
| our own new red marks, S/N >= 30, 50 plates near Dec -12 | 2,809 | 82.5% (78.9-85.8) |

* **Clean list** = 107,875 rows minus 2,695 moved stars, 4,840 misplaced stars and 577 suspect rows = 99,763. Of these, 81,332 have a counterpart, 17,217 do not, 1,214 are not covered by the second scan.
* **Absent means absent.** For a random 400 of the marks without a counterpart we measured the pixels of copy 2. 373 could be measured: 356 (95%) show nothing (median 0.1 sigma where about 31 was expected), 9 are there after all, 8 cannot be decided.
* The pilot contains none of the 17 plates with misplaced stars, so its number did not need correcting.

## 2. Controls

| control | expected | found |
|---|---|---|
| ordinary stars, same brightness, same plates | at least 95% | 99.7% |
| moved stars in the list | at least 90% | 99.2% |
| misplaced stars in the list (17 plates) | high | 99.8% |
| moving stars on our own new plates | high | 99.9% |
| shifted positions | below 10% | 0.8% |
| marks matched to a different plate | low | 1.8% |
| light spots on scan A (cannot be sources), pixels | none | 0 of 155 |
| blank places, pixels | none | 1 of 114 |
| XE325 marks with published positions (6 of the nine) | all | 6 of 6, S/N 8-43 |

* **By eye:** 80 image pairs, labels hidden, 40 per class: 80 of 80 agree. The AI agent that wrote the code also did the scoring.
* **Second code path:** 82.5% raw against 83.1% at 2.5", same verdict on 99.2% of marks. At 1.5" it gives 79.8% against 82.5%, because its offsets are coarser.

## 3. What differs between the two kinds

* **Hardly anything visible on our scan.** Brightness, width and roundness have nearly the same medians. By brightness the share is 80-84%, rising to 91% for the brightest tenth.
* **SVO probability:** 83, 83, 82, 81 and 84% from the lowest to the highest fifth.
* **Place on the plate:** 79% near the centre, 84% at 2.5-2.8 deg.
* **Crowded plates:** 72% on plates with up to 50 marks, 91% on plates with more than 400. So the plates with very many marks have them on the original or the shared positive.
* **Plate to plate:** the one-copy share has a median of 19% over 608 plates, half of them between 12% and 27%. Four plates are above 95% and 22 below 5%. So 17% is an average, not a property of every plate.
* **Southern edge:** below Dec 0, 29% are on one copy only (1,535 marks, 56 plates), against 14-21% elsewhere. We do not know why.
* **Year:** 75% in 1953, 80-89% in the other years with more than 1,000 marks. Description only.
* **The 5,399-row list (Solano et al. 2022):** 97.6%, because it was filtered on this same scan. The large list shows no sign of such a filter.

## 4. The outside "two in five"

* We repeated their catalogue query and got exactly their number: 49,139 of 122,820 rows (40.0%).
* **Edge of the second scan [post hoc].** It ends about 3.1 deg from the centre on each side; their list goes on to the rim. We measured the true edge on 51 random plates (9 more failed on the server):

| rows | share of rows | unconfirmed |
|---|---|---|
| inside the second scan | 76% | **19.2% (16.4-22.4)** |
| beyond its edge | 24% | 94.8% |

* On these 51 plates 37.3% of all rows are unconfirmed (0.762 x 19.2% + 0.238 x 94.8%). The 40.0% is for their whole list; the 51 plates are a random sample, not the whole.
* `scanB_edges_51_plates.csv` has 57 rows. All four edges were measured on 51 plates, and only those are used. Six rows miss one edge, and three more plates failed completely.
* Rows beyond the edge make up 61% of all their unconfirmed rows. Their own coverage check could not see this, because sources from neighbouring plates fill the area.
* **Neighbouring plates:** keeping plates apart changes the figure by about one point (34.9% to 35.7% on 555 plates). That idea is not the explanation.
* **Position errors above 5":** they explain 171 of about 34,000 unconfirmed rows, all on the 17 bad plates and mostly on XE296. Not the explanation either.
* **Our list is hardly affected.** We checked all 14,608 marks more than 2.85 deg out: 7 lie beyond the edge and 6 could not be checked.

## 5. Shadow and date tests (preregistered, run once)

The plan, inputs and scripts were made public first (`prereg/second_copy/`, commit 6281c99, 2026-12-22 15:51:44 UTC). The one real run started at 15:51:54 UTC. Output: `real_run.txt`, `confirmed_tests.csv`; second script: `real_run_second.txt`.

Effect = both-copy marks per one-copy mark, inside against outside. The one-sided p-values test the claimed direction: a deficit in the shadow, an excess at test dates.

| test | plates or nights (inside) | effect | 90% range | p | Holm p |
|---|---|---|---|---|---|
| **Primary 1: shadow, 15,000 km** | 608 (37) | **1.52** | 1.19-1.92 | 0.99 | 1.00 |
| **Primary 2: nuclear-test dates, +-1 day, corrected** | 301 (44) | **0.97** | 0.84-1.12 | 0.59 | 1.00 |
| shadow, 10,000 km | 608 (62) | 1.23 | 1.03-1.49 | 0.95 | 1.00 |
| shadow, 20,200 km | 608 (24) | 1.73 | 1.26-2.41 | 0.99 | 1.00 |
| shadow, 35,786 km | 608 (6) | 1.50 | 1.05-3.51 | 0.78 | 1.00 |
| shadow, 15,000 km, RA 100-250, Dec > 3 | 239 (10) | 0.69 | 0.48-0.93 | 0.13 | 0.78 |
| shadow, 15,000 km, both-copy marks alone | 608 (37) | 1.19 | 0.86-1.67 | 0.82 | 1.00 |
| test dates, published | 301 (52) | 1.01 | 0.87-1.17 | 0.51 | 1.00 |
| control: shadow, one-copy marks alone | 608 (37) | 0.79 | 0.59-1.07 | 0.08 | - |

**Read by the rules fixed beforehand:**
* **Shadow: no deficit.** p is above 0.05 and the lower limit is above 0.80. By the preregistered rule this counts against a 40% deficit, if at least half of the both-copy marks are the claimed kind of flash. If fewer are, the test cannot say.
* **Nuclear-test dates: no excess.** By the preregistered rule this is inconclusive, not a disproof.
* **How much rests on the model.** 1.52 is the slope of a model with sky position removed, extended to a plate fully in shadow. Without any adjustment, pooled over marks, the ratio is 1.10. An outside recomputation (Kitty, a second AI assistant, with its own code) got 1.52 and 0.97 as well, and 1.10-1.53 with other reasonable definitions. None shows a deficit, but the size is not to be trusted.
* **What could hide a deficit.** One-copy marks are also scarcer in the shadow (0.79, not significant). If that is a real plate effect, it could hide a 40% deficit when half or fewer of the both-copy marks are flashes. Both-copy marks alone (1.19, lower limit 0.86) do not lean on that control.
* **The original authors' region** (RA 100-250, Dec > 3) is the one place where the ratio leans their way: 0.69, p 0.13 on 10 shadow plates. That is too few to decide. Earlier tests here also left a hint there (`results/shadow_round4/`), and no unused red plate reaches the shadow in that region.
* **The shadow ratio went the other way (1.52).** This is not claimed as an effect. It was not a planned outcome, both kinds of marks contribute (0.79 and 1.19) and neither is significant alone. The likely reading is that plates differ in the number of copy flaws in ways the test does not model, so the ratio carries extra scatter.
* The 90% ranges held the true value in only 83-87% of simulated runs, so they are somewhat too narrow. The p-values do not depend on them.
* False alarms on 150 shuffles were 2.7% (shadow) and 8.0% (dates) for a nominal 5%; a separate 1,000-run simulation gave 3.9% for dates.
* This was not a blind test of the total counts, which were already known.

**Notes.** 608 of 635 plates have at least 10 usable marks; the others are left out, as planned. The columns `lo95` and `hi95` in `confirmed_tests.csv` are the 5th and 95th percentiles: one-sided 95% limits, or a central 90% range. The control group is assumed, not proven, to contain no real events. If some real marks are lost on the second copy, the ratio test loses power.

## 5b. Follow-up after an outside review [post hoc]

A reviewer (GPT, prompted by the author) pointed out that a ratio of both-copy to one-copy marks could hide a rise that affects both kinds. It also asked for a null that keeps real calendar spacing. Both were fair points. The definitions were written in `followup/followup.py` before it ran. A first attempt stopped before any date result, because some nights lie outside the test-day file; they were then counted as outside the window, as in the preregistered run.

Effect = inside / outside the +-1 day window. One-sided p for a rise.

| statistic, corrected dates | effect | p, shifts along nights | p, shifts along calendar days | p, season-matched |
|---|---|---|---|---|
| both / one copy (preregistered statistic) | 0.97 | 0.59 | 0.57 | 0.66 |
| both-copy marks per plate | 1.02 | 0.49 | 0.46 | 0.76 |
| **same, adjusted for sky position, exposure and year** | **1.09** | 0.20 | 0.23 | 0.22 |
| same, top fifth of machine-learning probability | 1.07 | 0.37 | 0.37 | 0.43 |
| one-copy marks, adjusted (control) | 1.00 | 0.48 | 0.49 | 0.45 |
| share of all days with a both-copy mark | 1.29 | - | 0.16 | 0.24 |

* On the published dates the adjusted effect is 1.16 (p 0.09-0.11) and the share of days is 1.56 (p 0.047 by calendar days, 0.09 season-matched). So the day-share statistic weakens on corrected dates, as it did for the full list.
* The day-share statistic mostly measures on which days plates were taken, not how many marks a plate has.
* Nothing is significant on corrected dates. A modest rise is not excluded.
* **Shadow, both-copy marks in the top fifth of probability:** ratio 1.45 at 15,000 km, p 0.90 for a deficit.

| tenth of machine-learning probability | on both copies |
|---|---|
| 1 (lowest) | 83.7% |
| 2-4 | 82.6-82.9% |
| 5-6 | 81.9-82.2% |
| 7-8 | 80.1-81.4% |
| 9 | 82.7% |
| 10 (highest) | 85.1% |

The same review said that the checksum of `test_windows.csv` belongs to an empty file. It does not: the two begin with the same four characters but differ after that (empty file `e3b0c442...`, ours `e3b0e78b...`). A fresh clone passes `sha256sum -c` for all ten files.

## 6. Changes and failures

* **[post hoc]** Marks without their own detection on our scan use the list position plus the plate offset.
* **[post hoc]** One linear offset per plate failed on plates with a bad coordinate solution, so the full list uses a local offset from neighbouring marks. Shifted controls went through the same fit. This is how the misplaced stars on XE524 were found.
* **[post hoc]** Coverage rules: gaps between our download boxes, and the edge of the second scan.
* Full-list expected brightness uses the published `red_aperture_flux`. Asteroids were not tested: no ready list with positions.
* XE259 is not in the second scan (316 rows). About 760 rows near Dec +2.5 were not fetched, because they fall in the service's southern half.
* Of 101 candidate new plates of ours, 51 give no result: the service timed out or has no usable scan near Dec -18.
* VI/25 plate numbers are one lower than the scan label on 84 of those 101 plates. We used the label. Dates are not affected.

## 7. Limits

* We only went one way: marks found on our scan, looked up on the other. Marks that exist only on the second copy were not counted, so we cannot compare the flaw rates of the two copies.
* The share is for this list only. It does not say how many both-copy marks are real light.
* "Absent" was checked on pixels for a sample, not for all 17,217.
* A mark counted as present may differ in shape between the copies; we did not test that.

## Files
The matching code is in `matching_code/`, as it was run. It uses local paths and large downloads, so it documents the method and does not run as is. Every split of the both-copy share, with its controls and sample sizes, is in `fractions_all_splits.csv`. Every row's status by list id is in `prereg/second_copy/copy2_status_v2.csv.gz`; counts per plate are in `prereg/second_copy/per_plate_counts_v2.csv`. Here: test output, measured edges of the second scan on 51 plates, and the blind eye check.
