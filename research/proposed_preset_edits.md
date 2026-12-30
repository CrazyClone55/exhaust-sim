# Proposed preset edits (not applied) — 2026-12-28

Both candidates are backed by the sources in `research/e46m3_geometry_update.md`. Neither is
recommended for adoption as-is; the numbers below are from the working copy with only the
listed key changed. Baseline (`data/e46m3_stock.json` unchanged): 6000 rpm/1.0 = 106.8 dB SPL
tonal / 99.0 dBA, total 107.0 / 99.8; anchor 5925/0 = 97.7 / 88.6; 4000 rpm n3−n6 = +4.6 dB;
`validate_spectrum.py` 5 PASS / 10 FAIL; pytest 83 passed.

## A. `hpipe.L` 250 → 77 mm (from the 9/16 in inter-pipe gap, `[stk 27]`)

```diff
 "hpipe": {
-  "L": 250.0,
+  "L": 77.0,
```

Effect: 6000/1.0 106.1 / 98.9 (total 106.3 / 99.7); anchor 95.9 / 88.4; 4000 rpm n3−n6 =
−4.5 dB (measured +4.6); validate 4 PASS / 1 WARN / 10 FAIL; `max(n3−n6)` +4.84 → −2.67 dB.
Rejected: the geometry is right but the stub model then misses the measured 1.5× order by
9 dB. Keeping 250 mm and calling it an effective length is the documented compromise.

## B. Cam analogue `dur_seat` 263 → 285°, `flank_v` 0.22 → 0.17 mm/deg (CatCams 1301803/1301809, `[eng 24]`)

```diff
 "ev": {
-  "dur_seat": 263.0
+  "dur_seat": 285.0,
+  "flank_v": 0.17
```

Effect: 6000/1.0 105.9 / 98.1 (total 106.1 / 99.1); anchor 98.0 / 89.1; `max(n3−n6)` +4.70 dB;
75 % order-comb decay 3x→9x flips from PASS (+2.4 vs measured +2.8) to FAIL (−2.7);
validate 4 PASS / 11 FAIL. Rejected: level change is small, the fitted roll-off is lost.
