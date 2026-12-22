# Notes added after the freeze, before any new-plate count was opened (2026-12-21)

`prereg.md`, the code and the lists are unchanged. A review of our earlier shadow analysis (`results/shadow_round4/`) led to the checks below. We will report the frozen test as registered, with these limitations beside it.

File hashes match the pre-registration; nothing was changed. Null counts were drawn from the **old** list.

* **Not affected:** max-z (it has one primary altitude and Holm for the rest); the sum(n f) error; swaps without RA (it uses 30-deg bins).
* **Size:** at most 0.058 at nominal 0.05 (MC error 0.005) over 16 combinations of altitude and null, usually 0.015-0.045, so slightly conservative. O-plate test: 0.036-0.052 (`frozen_test_size.csv`).

Limitations to disclose beside its result:
1. RA structure inside a 30-deg bin is not removed. Taken from the old list, it shifts the no-effect ratio to 0.97-1.05 at 15,000 km and 0.94-1.17 at the other altitudes.
2. New plates lie at Dec -27 to -9, below the old list, so their RA pattern is unknown. The size check is an extrapolation.
3. Power with the old list's RA-matched scatter is 77% for a 40% deficit if all entries are flashes, and 41% if 70% are. The pre-registration gave 97% and 73% at scatter 0.50 (56% and 33% at 1.0). O plates: 40% and 21%.
4. It uses whole-plate counts and ignores where on the plate the flashes fall. 18 of the 30 umbra plates are fully shadowed, so little is lost.
5. It assumes ln(count) is linear in umbra fraction; for a 40% deficit at half coverage the true value is -0.22, not -0.26.
6. Exposure, date and season are not matched; abs(b) and Dec enter only linearly.
7. The O-plate test re-uses the region where the hint was found, on the same nights. It is a repeat, not independent sky.
