# Second set of additional checks after the main result (r2): results, 2026-12-29

Rules in `PROTOCOL.md` (written before our own numbers, but with the values of an earlier calculation already seen). Tables in `tables/`. Exploratory. No engine was run. Points are percentage points; intervals 95%, 2,000 resamples of the H-groups.

**T1. Achieved false hits.** "0.5% FPR" and "one false hit per query" are caps. Tools with coarse scores stay below them: Foldseek used 6,222 of 7,126 (Test 1), 7,991 of 8,218 and 751 of 800 (Test 2); DaliLite 6,581 of 7,126. `budgets_test1.tsv`, `budgets_test2.tsv`.

**T2. Ties.** With tied pairs counted in proportion, no lead changes between clear and not clear. The lead of the via-align aligner over DaliLite goes from 4.3 to 3.5 points (1.0 to 6.8). `ties_test1.tsv`, `ties_test2.tsv`.

**T3. Full database minus one target per group (mean of 20), 1 to 36 known members.** Clear for all four: LoL-align 2.3 (1.0 to 3.9), US-align 2.4 (0.9 to 3.8), Foldseek 1.8 (0.5 to 3.5), via-align aligner 1.9 (0.4 to 3.7). The intervals are conditional on the 20 databases. `one_target_change.tsv`.

**T4. Distant pairs in the one-target databases.** They give 81% of the lead over LoL-align, 45% over the via-align aligner and 25% over Foldseek. "Most of the lead" may be said there only of LoL-align.

**T5. False hits per query, search.** 620 of 800 queries have none, the largest number is 47, and the worst tenth of the queries holds 83%. `false_hits_by_query.tsv`.

**Counts quoted in the paper** (`facts.py`, `facts.tsv`): sequence matches between queries and targets, family codes, targets with unobserved residues.

**Coordinates.** `large_coordinate_ledger.tsv` lists the 26 B2 files that reach 1,000 A, the whole-angstrom translation and the checksums before and after. The run kept no checksums, so the moved files were made again with the same rule. Only the corrected DaliLite run read moved files.

**A small error found on the way.** The new strict reader (`strict.py`) stops on an unknown name, a pair listed twice, a missing pair or a score that is not a number. Putting the same rules into the older scripts changed one table, `results_v1/suiteH/h_directed.tsv`, and there only the row of the via-align aligner. That aligner returned no alignment for 20 pairs, and the old reader had ranked these as the best scores among the negatives. The threshold was therefore slightly too strict, and the row slightly too low: recall per query 0.392 instead of 0.393, lead of search 0.221 instead of 0.220. The table and the paper now have the corrected row.

**Run again:** `scripts/reproduce_test2.sh` makes the Test 2 tables, `scripts/reproduce_tables.sh` the two Test 1 tables. The ledger needs the domain files: `python -I large_coordinate_ledger.py ../b2_provenance_audit_r1/reruns/large_coordinates/files.tsv DOMAIN_FOLDER OUT.tsv`.
