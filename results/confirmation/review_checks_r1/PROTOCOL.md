# Checks after the report of five simulated AI reviewers of 2026-12-29 (r1)

Written 2026-12-29 before any result below was seen. Known: all Test 2 results and the AI reviewers' own numbers (an internal review report that is not released). All of it is exploratory; the frozen Test 2 result does not change.

**A. A database that really holds one target per H-group.** The old "one target per group" row only counted fewer positives. Here the database is rebuilt.
- A1: first target of each group (n = 0), 451 targets, all 800 queries in one call.
- A2 to A4: one target per group drawn at random (seeds 1 to 3), otherwise as A1.
- A5: as A1, one query per call, so no third relative exists anywhere in the run.
- Only via-align search is run again. Foldseek and LoL-align bits (exhaustive), US-align and the via aligner's Z are pair scores; A1 also reruns Foldseek and the via aligner to confirm this.
- Analysis: `new_vs_known_r1/analyze.py`, unchanged, thresholds set on the negatives of the reduced set.
- Reading: "the lead does not need several relatives in the database" only if, for 1 to 36 known, the lead over all four aligners has an interval above 0 in A1 AND A5. Otherwise the sentence is dropped.

**B. Precision at equal list length.** One query per call. Every returned pair counts (true, false, undecided). Tools are compared at the same total number of hits (800, 1,600, 2,450, 2,764, 3,997) and at the same depth per query (1, 3, 5, 10). Ties in random order, fixed seed. Intervals: 2,000 resamples of query H-groups.
- Reading: "search returns more confirmed relatives for the same reading effort" only if the interval over Foldseek AND LoL-align is above 0 at every list length.

**C. Share of the lead by similarity,** with the original weights, so that parts add up. H-group resamples, threshold set again.
**D. Slope** without each known-members bin in turn.
**E. Other-family pairs with two assigned families,** with intervals.
**F. Two tools under one shared false-positive budget** (rank by the better of the two false-hit ranks), against search alone at the same budget.
Guard: all coordinates within +-999 A before any run; stop if a score is not a number, an id is unknown or a pair is doubled.

Added after A1 to A4 were seen (they differ from draw to draw, 3.4 to 6.0 points over LoL-align): **A6**, 20 random one-target databases in all (seeds 1 to 20), hits averaged over the databases for each group and resample. It estimates the lead in a random one-target database with less noise; the reading rule for A1 and A5 stays as written.
