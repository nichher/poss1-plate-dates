# Preregistration: do marks seen on two glass copies follow Earth's shadow or the nuclear-test dates?

> **Note, version 1.0.1 (2026-12-22):** the frozen files here are unchanged, including `plate_times_corrected.csv`, which has five wrong dates (XE098, XE128, XE217, XE498, XE603). Use `data/plate_times_corrected.csv` for any new work.

Frozen and published before the tests were run on real counts. `prereg.md` is the plan, `SHA256SUMS` lists every file.

* The STScI and SuperCOSMOS scans of the POSS-I red plates were made from two different glass copies.
* A mark on only one copy is most likely a flaw of that copy, so those marks are the built-in control. (The frozen plan states this as certain; a small share of real marks lost in copying cannot be ruled out.)
* A mark on both copies is not proof of light from the sky: both copies come from one shared intermediate positive.

To repeat: `python3 run_confirmed.py --real` and `python3 second_confirmed.py --real`. Both were tested on shuffled counts only (`script_test_on_shuffled_counts.txt`).

The matching and the scripts were made with AI assistance (Claude).
