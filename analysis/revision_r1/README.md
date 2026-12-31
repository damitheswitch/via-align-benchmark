# Extra analyses of 2026-12-28

All are exploratory: they were made after the main result was known. Copies of the tables used by the paper are in `results_v1/revision/`.

| Script | What it does | Tables |
|---|---|---|
| `foldseek_fair.sh`, `run.py` | Iterative Foldseek run again on the enlarged and the two-member databases; the search with its third-chain adjustment off; removal of the largest groups; precision; own cut-off per query; curves | `B2_foldseek_enlarged`, `B2_two_member_fair`, `B2_adjust_off`, `B2_largest_groups`, `B2_precision`, `B2_per_query_cut`, `B2_curves`, `B2_group_size`, `B2_group_robust` |
| `run2.py`, `run3.py` | Lead by the number of ECOD domains a group had before the development snapshot, in the full and the two-member databases | `B2_precutoff_size`, `B2_two_member_by_precutoff`, `B2_precutoff_trend`, `h_group_table` |
| `run4.py` | The same comparison at equal structural similarity | `B2_similarity_adjusted`, `B2_similarity_bins` |
| `run5.py` | Intervals for the lead by known members and by group size, with the threshold set again in each resample; these are the versions in `results_v1/revision/` and in the paper | `B2_precutoff_size`, `B2_group_size` |
| `run6.py` (2026-12-31) | Paired interval for the fall of the lead when H-groups, not pairs, get equal weight, from the same resamples | `B2_weighting_drop` |

Checks that passed: the published two-group rows and recalls are reproduced; iterative Foldseek on the holdout alone repeats the stored result exactly; every id is mapped and every score is a number; coordinates lie within +-999 A.

Main finding: no clear lead of the search in the quarter of groups with the fewest known domains, 25 points or more in the quarter with the most, also when no third relative is in the database. This fits learned knowledge of known families but does not prove it.
