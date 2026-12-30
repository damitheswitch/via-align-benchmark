# New proteins searched against known ones (r1): results

Status 2026-12-29: complete. Rules in `PROTOCOL.md`, changes in `AMENDMENTS.md`, numbers in `tables/` and `tables_noseq/`. Points are percentage points of recall at 0.5% FPR; intervals are 95%.

| Lead of via-align search over | 1 to 36 known, all pairs (232 groups) | same, mean TM < 0.45 (105 groups) | slope per tenfold known, at equal similarity |
|---|---|---|---|
| LoL-align | 8.1 (5.0 to 11.1) | 29.9 (20.9 to 38.6) | 3.6 (0.7 to 7.1) |
| Foldseek | 13.1 (10.0 to 16.6) | 22.1 (14.2 to 30.3) | 3.6 (0.6 to 6.6) |
| US-align | 9.5 (5.6 to 13.0) | not judged | 6.3 (3.3 to 10.1) |
| via aligner | 13.7 (9.4 to 18.2) | 34.2 (24.3 to 42.5) | 4.7 (1.5 to 8.2) |

Reading by the frozen rules: "leads in little-known groups" is met (all four above 0). "The lead grows with known members" is met but **borderline** for LoL-align and Foldseek (amendment 3).

What holds: without the 135 pairs found by sequence (8.8, 14.1, 10.3, 14.7); every other FPR, own cut-off, one target per group and other F-groups for 1 to 36 known (all intervals above 0).
What does not: at TM >= 0.55 there is no lead over LoL-align (-1.1, -3.0 to 0.3) and US-align is slightly ahead (-1.7, -3.8 to -0.1). For 1 to 10 known (103 groups) the lead over US-align is not clear in the main table (5.7, -0.4 to 10.7), at 1% FPR, with one target per group or with other F-groups only; nor is the lead over LoL-align at 1% FPR, nor over Foldseek on hard pairs at 0.1 and 0.25% FPR.

Limits: known domains may have been in the training data of via-align; ECOD labels use structure comparison; an association, not a cause; planned follow-up on queries already used in B2, not an independent confirmation. The other query orders change only 13 of the little-known groups, so they test the slope more than the main claim.

Three other query orders (`tables_alt1` to `tables_alt3`), 1 to 36 known: lead over LoL-align 8.0, 8.2, 8.2; Foldseek 13.0, 13.0, 13.2; US-align 9.8, 9.6, 9.2; via aligner 13.6, 13.6, 13.7; every interval above 0. Slope at equal similarity over LoL-align 4.3, 3.8, 3.7 and Foldseek 4.4, 3.5, 3.6, lower limits 0.6 to 1.3.

Search scores depend on the queries that share a call (amendment 5; only 10% of rows equal for 20 control queries, all other tools identical). With one query per call (`tables_alone`) the leads are 7.9 (4.8 to 11.1), 12.8 (10.0 to 16.5), 9.3 (5.4 to 12.9) and 13.5 (9.3 to 18.3): no change of any reading.

Checks: all 1,656,000 pairs present for every exhaustive tool; a separate implementation gives the same recall for all five tools (79.5, 71.4, 66.5, 70.1, 65.9).

Exploratory, after all planned results (`practical.py`, `tables_practical/`, one query per call, intervals in `false_hits_ci.tsv` from `practical_ci.py`): at one false hit per query on average, a query with relatives gets at least one true hit in 78.8% of cases for search, 69.7% for Foldseek, 64.4% for LoL-align, 57.3% for the via aligner and 55.4% for US-align; 74.1% of search's hits are true, against 68.7, 65.2, 63.3 and 60.4%. These shares depend on this set (4.7 relatives per query among 2,070 targets). With 1 to 36 known, at 0.5% FPR, search alone finds 74 pairs in 41 groups; it misses 76 pairs in 31 groups that at least one other tool finds. Candidates for worked cases: `tables_practical/case_candidates.tsv`.

## Worked cases (`cases.py`, `tables_practical/cases.tsv`), chosen 2026-12-29 by hand for illustration, not as evidence

Rule for a gain: search ranks the true relative above every false hit and every other tool puts false hits above it in the same query's list. Search aligned with one query per call. "Agree" is the share of search's aligned residues within 4 positions of US-align's alignment.

1. Gain, one known relative: SLU7 of *Leishmania* (9if7 SC, 2026) finds yeast SLU7 (6bk8 O): rank 1, 14% identity, mean TM 0.45, agree 58 of 70. False hits above it: US-align 3, Foldseek 8, LoL-align 43, via aligner 409.
2. Gain, distant: UL52 of herpes simplex virus 1 (9ycv C) finds the primase-polymerase of an archaeal plasmid (1rni A): no false hit above it, 9% identity, mean TM 0.36, agree 77 of 128. The others have 10 to 98 false hits above it.
3. Miss: yeast KEI1 (9ivc D) and human tetraspanin-15 (8esv B): Foldseek ranks it first; search has 27 false hits above it.
4. Disputed label: flagellin A of *Vibrio cholerae* (9n8g A) and FliD of *Serratia* (5xlj A): ECOD gives both the family name Flagellin_IN but different X-groups, so the pair counts as an error for every tool. All five rank it first (mean TM 0.66, agree 97 of 101).

Not used: 9vuq to 5kym, because LoL-align, US-align and the via aligner also rank it first; 12du to 5fmn, because the query is a flagellar export gate protein (family FliE) and its label is itself unclear. In all, 232 pairs from different X-groups score above 10 in search; some are real repeats of the same fold (beta-propellers). They are 0.014% of all negatives, so they cannot move the 0.5% cut-off by much.

## Embedding tools (`embed/`, `tables_embed/`; amendment 6, exploratory, planned after the main result)

Share of true pairs found at 0.5% FPR (%), and lead of via-align search in points with 95% interval. The frozen reading rules do not cover these tools.

| Tool | 1-36 known, all (232 groups) | lead | 1-36 known, TM < 0.45 (105) | lead | 1-10 known, TM < 0.45 (36) | lead |
|---|---|---|---|---|---|---|
| search | 79.5 | | 44.7 | | 35.8 | |
| pLM-BLAST | 63.0 | 16.6 (11.8 to 21.2) | 27.2 | 17.5 (6.8 to 28.4) | 27.5 | 8.4 (-8.3 to 25.4) |
| FoldExplorer | 58.2 | 21.4 (15.6 to 27.1) | 29.6 | 15.1 (4.5 to 26.0) | 35.4 | 0.5 (-16.0 to 17.8) |
| TM-Vec | 50.3 | 29.2 (23.4 to 35.2) | 18.0 | 26.7 (16.2 to 37.5) | 19.8 | 16.1 (-1.3 to 34.0) |
| Progres | 41.8 | 37.7 (32.7 to 43.0) | 7.7 | 37.0 (26.6 to 46.7) | 12.5 | 23.3 (9.3 to 38.7) |

- In groups with 1 to 36 known domains, over all similarities, the lead over each tool stays above 0 in every stress test (lowest lower limit 10.6 points). All four find fewer pairs there than LoL-align, US-align, Foldseek and the via aligner (65.9 to 71.4%).
- On the hard pairs (TM < 0.45, 1 to 36 known) FoldExplorer (29.6%) and pLM-BLAST (27.2%) find more than the best alignment tool, Foldseek (22.6%); these differences have no interval. The lead of search over FoldExplorer (1% FPR; one target per group) and over pLM-BLAST (0.1% FPR; one target per group) is not clear in two stress tests each.
- Limit: with 1 to 10 known domains, hard pairs only, search has no clear lead over FoldExplorer, TM-Vec or pLM-BLAST (36 groups).
- Checks: three tools give the scores of the earlier run; pLM-BLAST does so once the earlier batches are repeated (amendment 6; batching changes 1% of its scores by more than 0.0006, at most 0.049). A second, separate implementation gives the same recall in the 12 main cells of every tool. The numbers of the first five tools are unchanged.
