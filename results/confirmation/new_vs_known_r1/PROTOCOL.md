# New proteins searched against known ones (r1)

Frozen 2026-12-28, before any target was downloaded or scored. Known when this was written: all results on B2, and the pilot in `../little_known_r1/pilot.tsv`. The test is therefore a planned follow-up, not a blind one.

**Question.** Does via-align search lead when a later protein is searched against domains known before the development snapshot, and does the lead depend on how many members of the homologous group were known?

**Why.** In B2 the quarter of groups with the fewest known domains had 44 groups and 163 hard pairs, 97 of them so similar (mean TM >= 0.55) that nearly every tool finds them.

**Queries.** Domains of B2 (released after 2024-04-12, below 30% identity to earlier PDB chains). Up to 3 per H-group, in the order of the SHA-1 of the domain name.
**Targets.** ECOD v296 F99 domains of PDB entries released up to 2024-04-12, in the H-groups of the queries, valid structure, 40 to 1,000 residues, one chain. Up to 5 per H-group: one per F-group in turn, inside each in SHA-1 order. The cap gives every group the same possible help from relatives. Domains that cannot be cut completely are replaced by the next in order.
**Pairs.** Positive: same H-group. Negative: different X-group. Same X-group but other H-group: not used.

**Tools and scores.** via-align search (score+z, `--min-score -20`), via aligner (Z, exhaustive), Foldseek 11 (bits, exhaustive), LoL-align mode 1 (bits, exhaustive), US-align (mean TM). DaliLite is left out for cost. Query to target only. Coordinates within +-999 A; stop if any score is not a number or any id is unmapped. A pair not reported counts as not found.

**Main measure.** Recall at 0.5% FPR, averaged inside a query, then inside an H-group, then over H-groups. Lead = search minus the other tool. 95% intervals: 2,000 resamples of H-groups with the threshold set again.

**Planned comparisons.**
1. Groups with 1 to 36 known domains: lead over LoL-align, Foldseek, US-align and the via aligner.
2. The same on pairs with mean TM < 0.45. US-align is not judged here, because its own score defines the pairs.
3. Slope of the lead on log10(known domains), over all groups, with and without a cubic in mean TM.

**Reading, fixed now.** "Leads in little-known groups" only if the interval of comparison 1 is above 0 for all four tools. If it is above 0 only in comparison 2, say that the lead exists on hard pairs only. "The lead grows with known members" only if the slope adjusted for similarity is above 0 for LoL-align and Foldseek. Any other outcome is reported as not shown.

**Stress tests (reported whatever they give).** 0.1%, 0.25% and 1% FPR; own cut-off per query; one target per group instead of five; targets of another F-group only; groups of 1 to 10 known domains; three other SHA-1 orders for the queries.

**Limits known in advance.** Targets are older structures and may have been in the development data. Labels are those of ECOD, which uses structure comparison itself.
