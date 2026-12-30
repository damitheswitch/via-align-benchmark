# Checks after the report of five simulated AI reviewers (r1): results, 2026-12-29

Rules in `PROTOCOL.md` (written before the results; A6 added after A1 to A4). Tables in `tables/`. Exploratory. No manuscript text was changed. Points are percentage points; intervals 95%.

**A. Real one-target databases (451 targets), 0.5% FPR, 1 to 36 known, all pairs.** Rule met: A1 and A5 are above 0 for all four aligners.

| Lead over | paper's row (positives filtered) | A1 real, one call | A5 real, one query per call | A6 mean of 20 random databases (range of draws) |
|---|---|---|---|---|
| LoL-align | 8.2 (3.6 to 12.2) | 6.0 (1.4 to 10.0) | 5.2 (1.2 to 9.5) | 5.8 (2.8 to 8.6) (2.9 to 8.3) |
| US-align | 10.7 (4.3 to 15.2) | 8.5 (2.5 to 13.1) | 7.8 (2.5 to 12.4) | 7.1 (3.4 to 10.8) (4.0 to 11.9) |
| Foldseek | 13.1 (8.6 to 17.8) | 10.9 (6.1 to 15.0) | 10.1 (5.7 to 14.9) | 11.3 (8.0 to 14.5) (8.6 to 13.9) |
| via aligner | 12.2 (6.4 to 17.5) | 10.2 (4.5 to 15.8) | 9.4 (4.5 to 15.2) | 11.8 (7.6 to 16.4) (9.3 to 14.0) |

- Single draws can miss: A4 gives 3.4 (-0.4 to 8.0) over LoL-align, A2 has a lower limit of 0.0.
- Distant pairs (TM < 0.45), same pairs as the paper's row: over LoL-align 23.6 becomes 17.6 (A1) and 14.4 (A5); over Foldseek 14.0 becomes 7.9 (-3.1 to 16.4) and 4.7 (-5.1 to 12.7), not clear. Mean of 20: 17.5 (10.5 to 24.5) and 11.4 (3.9 to 18.7).
- Control: Foldseek and via aligner scores on the reduced database equal the full run for all 360,800 pairs. LoL-align and US-align were not rerun.

**B. Precision at equal list length** (every hit counted). Rule NOT met: at 800 hits search and Foldseek are level (0.6; -1.0 to 2.4) and Foldseek reaches more queries (41.1 against 34.1%). From 1,600 hits on search is clearly ahead of all four: at 2,764 hits 75.5% confirmed against 59.7 (Foldseek) and 56.5 (LoL-align); at 3,997, 57.2 against 45.1 and 44.8. First hit of each query, nothing filtered, all 800 queries: 79.8% against 71.9 to 74.8%. The reviewers' reversal (57.2 against 59.7) compares lists of 3,997 and 2,764 hits. 646 of search's 910 undecided hits are in X-group 304, alpha-beta plaits; without that X-group the picture is the same.

**C. Share of the lead from distant pairs, 1 to 36 known:** LoL-align 77% (62 to 103), via aligner 51% (37 to 68), Foldseek 36% (24 to 48). The AI reviewers' numbers are confirmed. "The lead came from pairs with low structural similarity" is wrong for Foldseek.

**D. Slope at equal similarity:** without the over-408 groups 1.9 (-2.0 to 5.9) over LoL-align and 2.7 (-0.9 to 6.6) over Foldseek; without the 1-to-10 groups the Foldseek slope is not clear either.

**E. Two assigned, different families, 1 to 36 known (117 groups):** search 72.4%, leads 14.7 (8.6 to 20.9) LoL-align, 16.5 (11.6 to 23.0) Foldseek, 14.8 (8.4 to 22.2) US-align, 18.7 (12.0 to 26.0) via aligner.

**F. Search plus a second tool under one shared false-hit budget** never did clearly better than search alone (1 to 36 known, 0.5%: 79.3% alone, 78.4 to 79.8% combined; no intervals). The advice to run a second tool holds only if extra hits are accepted.
