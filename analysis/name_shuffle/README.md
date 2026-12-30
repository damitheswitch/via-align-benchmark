# Shuffled residue names

The paper quotes a third, later experiment: five shuffles on the corrected B2 set (1,708 domains, score+Z, backbone atoms only), in `results_v1/revision/shuffled_names_five.csv`. The group mean at 0.5% FPR goes from 69.1% to 67.4% (change -1.7 points; CI -3.6 to 0.1) and pooled recall from 63.8% to 63.6%. The two earlier experiments below are kept as a record.

| | Historical control | Exploratory follow-up |
|---|---|---|
| Code | `analysis/name_shuffle/`, helpers in `analysis/code/` | `analysis/name_shuffle_corrected/` |
| Domains | First B2 set, 1,494 domains, about a third cut by the wrong residue numbering | Corrected B2 set, 1,708 domains |
| Shuffles | 5 | 1 |
| Input | Backbone atoms only | Backbone atoms only |
| Score | `score`, without Z | `score_plus_z` |
| Results | `results_v1/controls/shuffled_names.csv`, `results_v1/controls/shuffled_followup.csv` | `results_v1/controls/shuffled_names_corrected.csv` |
| Group mean at 0.5% FPR | 68.0% to 65.0% | 69.1% to 68.3%, a loss of 0.8 points (CI -2.1 to 3.3) |
| Pooled at 0.5% FPR | 60.9% to 59.8% | 63.8% to 63.5%, a loss of 0.3 points (CI -2.1 to 2.8) |

The two differ in domains, score and number of shuffles, so do not compare their values with each other.

In `results_v1/controls/shuffled_names_corrected.csv`, `ref_minus` is the recall with the true names minus the recall of the row, so a positive value is a loss. `true` is the backbone-only file with its own names, `perm` shuffled names, `rand` names drawn from all B2 residues, `ala` every residue called alanine.

## What you can run
Neither earlier experiment can be scored from this repository and the data record alone.

- **Historical control.** `analysis/name_shuffle/score.py` and `analysis/name_shuffle/followup.py` load their helper `analysis/code/c.py`, which needs polars (installed by `scripts/setup_env.sh`). They also need the first domain set and the raw outputs made on it, which are not distributed. NAMES_PROJECT is the folder with that set, NAMES_WORK the folder with the outputs; `analysis/code/load.py` turns the outputs into the matrices that the helper reads. The scripts are here to show how the numbers were made.
- **Follow-up.** The raw outputs are not in the data record, but the inputs are. Unpack `suiteB2_domains.tar.gz` and put its PDB files into ~/vabench/data/b2fix/dom and its table into ~/vabench/data/b2fix/final. Make the four versions with `analysis/name_shuffle_corrected/make.py`, check them with `analysis/name_shuffle_corrected/verify_inputs.py`, run the engine with `analysis/name_shuffle_corrected/run.sh` for true, perm, rand and ala, then run `analysis/name_shuffle_corrected/score_via.py`. It also reads the full-file run, results/b2fix/via_native20.tsv in `raw_holdout.tar.gz`, from ~/vabench/results/b2fix.

Both tests change only the names that the tool is given at run time. They cannot show what it learned from names or family labels in training.
