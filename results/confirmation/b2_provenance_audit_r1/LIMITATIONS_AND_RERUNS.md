# Corrected B2: unresolved provenance limitations and targeted reruns

Labels are in `provenance_table.tsv`; every check is in `manifest.json`. Hashes in the manifest were computed on 2026-12-24. They identify the files audited; they are not evidence of what an engine read earlier. That evidence is limited to run logs, surviving indexes and input copies, inode change times, paths printed in outputs, and controlled reruns.

## Result problem found (not a wrong-input problem)

**DaliLite v5 misreads 26 of the 1,708 files.** These domains (mostly ribosome-like complexes; `reruns/large_coordinates/files.tsv`) have coordinates of 1,000 Å or more, which fill the 8-character PDB column and touch the next one. The files are valid PDB and are the right files.

Test: the 26 files were moved by whole ångströms towards the origin (same shape, same decimals) and the affected hard pairs were run again (`reruns/large_coordinates/summary.tsv`).

| Engine | Directed hard pairs | Score changed | Largest change |
|---|---|---|---|
| DaliLite | 1,620 | 924 | reported pairs rise from 304 to 1,146 |
| US-align | 1,620 | 0 | 0 |
| VIA aligner | 839 | 0 | 0 |
| VIA search | 579 | 9 | 0.78 (score+z) |
| Foldseek | 839 | 7 | 1 bit |
| Foldseek TM mode | 839 | 235 | 0.065 (median 0.0005) |
| LoL-align (bits) | 839 | 91 | 0.10 (median 0.0002) |
| Reseek (AQ) | 839 | 18 | 0.0002 |
| GTalign, fast setting | 598 (two partners per file) | 270 | 0.069 (median 0.0013) |

An identical GTalign call without moving the files changed 0 of 598 scores, so its small changes come from the coordinate frame. No engine other than DaliLite loses pairs.

Effect on the results, after rerunning DaliLite for the 26 moved files against all 1,708 domains in both directions (88,114 directed pairs; `reruns/dali_corrected_rows.tsv.gz`, `reruns/dali_corrected_effect.tsv`). The script first reproduces the published difference and interval exactly.

| Hard-pair recall | Before the fix | Corrected rows | Without the 26 domains |
|---|---|---|---|
| DaliLite, 0.5% FPR | 29.9% (cut-off Z 4.8) | 30.6% (Z 4.9) | 29.9% |
| VIA aligner minus DaliLite, 0.5% FPR | 5.0 (2.4 to 8.5) | 4.3 (1.4 to 7.0) | 4.6 (1.5 to 7.2) |
| DaliLite, 1% FPR | 37.4% | 38.0% | 37.4% |
| VIA aligner minus DaliLite, 1% FPR | 6.1 (3.3 to 9.5) | 5.5 (1.8 to 8.4) | 5.9 (1.9 to 8.5) |
| VIA search minus DaliLite, 0.5% FPR target | 33.9 (19.0 to 46.7) | 33.2 (15.9 to 46.2) | 34.2 (17.0 to 46.5) |

The conclusion against DaliLite stands, with a lead 0.7 points smaller and a lower end closer to zero. One claim changed: Foldseek against DaliLite is no longer clear at 0.5% FPR (+7.6, CI -0.3 to 14.4; before +8.3, 1.7 to 15.3). The fixed-cut-off figures in `reruns/large_coordinates/dali_effect.tsv` (31.5%) overstate the change, because they do not count the negatives that also rise.

A second, minor DaliLite problem: an RMSD of 100 or more is printed without a space after Z (`2.2394.7`), and our parser read those rows as "not found" (108 rows on B2, 0 on Suite B). Repairing them moves recall from 0.29854 to 0.29876, which does not change a displayed number.

Other DaliLite inputs were scanned for such coordinates: none in Suites B, C2, C3, D1, E or G. Two SCOPe domains (`d4wsbb_`, `d4wsbc6`) are in the Suite A subset, in 60 of 455,310 rows.

## Unresolved provenance limitations

1. **LoL-align (REPRODUCED).** Its log was silenced, so neither the folder nor the number of indexed entries was recorded. The evidence is a rerun of 12 queries.
2. **DaliLite (REPRODUCED for what it read; see the problem above).** The logs count 1,708 structures in each of 43 pieces but do not name the folder. The imported files were deleted. The evidence is a rerun of 4 queries.
3. **US-align (REPRODUCED).** The output prints full paths for queries but only names for targets. The target folder is known only from `runner.sh`. The evidence is a rerun of 4 queries.
4. **GTalign, main setting (REPRODUCED).** The query copies made by the run equal the corrected files, but the wrapper that named the target folder was overwritten by the later default-setting run. The evidence for the targets is a rerun of one batch (18 queries, 30,744 of 30,744 rows equal). GTalign scores depend on the composition of the call, so the batch was rerun whole.
5. **GTalign, both settings.** The number of targets loaded was not logged; it is inferred from the ids in the output.
6. **Foldseek (VERIFIED).** Its temporary databases were deleted. Membership rests on the log: 0 of 1,708 files ignored.
7. **Reruns are samples**, of 4 to 40 queries against all targets. Queries were taken first from domains whose file differs between the old and the corrected set. They are not full replications.
8. **Timing evidence depends on the system clock.** That the inputs did not change after setup rests on inode change times.
9. **Lengths separate only part of the old files.** 254 ids exist only in the corrected set and 196 shared domains have a different length. Another 263 shared domains have different CA atoms but the same length, so ids and lengths alone could not reveal an old copy of these.
10. **Scope.** Suites B and H and the tables built from B2 were checked for leaks. Suites A, C, D, E and G were not audited, apart from the coordinate scan and the source of the D1 and E cut-offs.

## Prioritized reruns

| Priority | Item | Why | State |
|---|---|---|---|
| 1 | DaliLite on the 26 files, moved to the origin, against all 1,708 domains | Changes a headline comparison | Done and applied to the paper (2026-12-24) |
| 2 | Rebuild the DaliLite rows, tables, figures and text, with the Z/RMSD parser repaired | The old rows were used throughout Suites B2 and H | Done (2026-12-24): `scripts/build_dali_b2_corrected.py`; every changed cell is in `changed_cells.tsv`, the state before is in `before_dali_fix/` |
| 3 | LoL-align in full with a normal log | Closes limitation 1 | Not run |
| 4 | More GTalign batches at the main setting | Extends the sample from one batch of 18 queries | Not run |
| 5 | US-align with full target paths; DaliLite with the folder logged | Closes limitations 2 and 3 for future runs | Not run |
| 6 | The 60 Suite A rows with the two SCOPe domains | Too few to matter | Not run |

Project rule: before running any engine, move structures so that every coordinate fits within ±999 Å, and stop if a score does not parse as a number.
