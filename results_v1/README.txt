Builds results_v1/, the only table tree that the paper, its figures, its checker and the release use. No engine is run.

Every tool setting has its own label, so that no label means two things:
  Foldseek iterative 0 / 3 (bits)   --num-iterations 0, where Foldseek picks the settings (main comparison) / 3, three rounds (one-hop test)
  LoL-align mode 0 / 1 (bits)       --lolalign-multidomain 0 (single-domain mode, main) / 1 (the default of Foldseek 11)
  Reseek 3.01 (-log10 P) / Reseek 2.6 (AQ)
  Foldseek TM mode (mean TM)        the score is the mean of the two length-normalised TM-scores, the lower of the two directions
Built from working folders that are not distributed, except by scripts/reproduce_tables.sh, which makes them again: results_final/ (main settings), results_md0/ (iterative 3, Reseek 2.6), results_recut/ (LoL-align mode 1) and results/confirmation/v1_audit_fixes_r1/ (corrected scoring scripts and repaired suites).

One-hop rows of 'Foldseek iterative 0' are kept for completeness; the paper uses the 3-round setting for that test because it is the stronger one.
Search recall at 0.5% and 1% FPR in suiteH/ and suiteB2/ stops where the default print cut-off of via-align ends (0.434%); headline/ holds the run with that cut-off lowered. Its US-align rows use the same rule for choosing the direction as suiteB2/.
revision/ holds the analyses added on 2026-12-28 (all exploratory): B2_*.tsv from results/confirmation/revision_r1/, embedding_*.tsv for the four embedding tools, and shuffled_names_five.csv, the residue-name control with five shuffles on the corrected B2. The paper quotes only this last control for shuffled names.
controls/ holds two earlier, separate shuffled-residue-name experiments. All other B2 and B tables are from the corrected sets.
  shuffled_names.csv, shuffled_followup.csv   historical control, 5 shuffles, on the first version of B2 (1,494 domains, about a third of them cut by the wrong residue numbering); search score without Z
  shuffled_names_corrected.csv                exploratory follow-up, 1 shuffle, on the corrected B2 (1,708 domains); score+Z. ref_minus = recall with the true names minus recall of the row
Both use backbone atoms only. Their values are not comparable with each other. analysis/name_shuffle/README.md says what can be rerun.
sensitivity/ holds the B2 results without unassigned ('.0') families, without the largest H-groups and without problem files. Its *_mean_tm.tsv tables rank US-align and GTalign by the mean of the two TM-scores, as Foldseek TM mode is; all other tables use the TM-score of the longer chain for these two. *_auc.tsv holds the ROC-AUC, also for the search run with its print cut-off lowered.
