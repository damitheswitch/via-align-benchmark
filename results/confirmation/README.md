# Audit records

These files are kept as they were written during the audits of December 2026. They are records, not the current results: where they differ from `results_v1/` or the paper, those two are right. Three folders are different: they hold current results.

- `new_vs_known_r1/` is Test 2 (later proteins searched against known ones): protocol, amendments, scripts and tables. `REPRODUCE.md` says how to rebuild the tables.
- `review_checks_r1/` holds the exploratory follow-up checks of 2026-12-29 and their tables.
- `review_checks_r2/` holds the second set of follow-up checks: false hits that each tool really used, ties, and the list of the 26 moved structures with checksums.
- In these three folders, `CODE.sha256` and `PROTOCOL.sha256` record the files as they were run. A file whose wording was changed for release, for example to replace a local path or a reference to an unreleased file, is listed, with both checksums, in `RELEASE_CHANGES.tsv`.

- `flag_audit_r1/AUDIT.md` calls the TM-score of the longer chain "the stronger choice" for US-align. It compared it only with the larger of the two TM-scores. The mean of both is stronger than either (`results_v1/sensitivity/B2_mean_tm.tsv`), and the paper now gives it. The script `audit_from_stored.py` that the file names was replaced by `scripts/sensitivity/load_scores.py` and `b2_audit.py`.
- `b2_provenance_audit_r1/LIMITATIONS_AND_RERUNS.md` names `before_dali_fix/` (the tables before the DaliLite correction) and a private instruction file. Neither is part of this repository. The rule it quotes is in `REPRODUCE.md`.
