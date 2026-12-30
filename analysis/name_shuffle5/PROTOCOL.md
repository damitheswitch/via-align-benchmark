# Five-shuffle residue-name control on the corrected B2 set
Written 2026-12-28, before any output of this run existed. The one-shuffle follow-up and the old five-shuffle control were already known, so this is a repeat, not a blind test.

- Input: the 1,708 corrected B2 domains, backbone atoms only. Files with any coordinate beyond +-999 A are moved by whole angstroms along each axis; shape unchanged.
- Arms: true names; names shuffled within each domain, seeds 1 to 5. Coordinates are identical in all arms.
- Tools: via-align 0.3.1 search (`--min-score -20`, `score_plus_z`); Foldseek 11 exhaustive with structure letters only (`--alignment-type 0`) on the true arm.
- Measure: group-mean recall of hard pairs at 0.5% FPR (primary), pooled (secondary). 1,000 H-group bootstraps, cut-offs reset in each. Shuffled result = mean of the 5 seeds.
- Rule (same as the old control): "mostly structural" if the shuffled lead over structure-letter Foldseek has a 95% interval above 0 and keeps at least 80% of the true-name lead; "depends on names" if the lead is 3 points or less; otherwise "partly dependent".
- Stop if any score is not a number, any id is unknown, or any coordinate is beyond +-999 A.
