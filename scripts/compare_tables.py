"""Compares every table of a rebuilt tree with the shipped one, cell by cell. Usage: python -I compare_tables.py SHIPPED REBUILT holdout|other|other_free
Text must be equal; numbers may differ by at most 1e-9. The third argument names the list of tables the replay must produce. Exit 1 on any difference, on a table that was not rebuilt and on one that is not in the list."""
import glob, os, sys; import pandas as pd
FREE = """suiteC/suiteC_{arms,delta,detection,detection_matched,lengths,mechanism,merged} suiteC2/suiteC2_{matched,merged} suiteD1/d1_directions"""   # suites that need no third-party files
MUST = {"other_free": FREE, "other": FREE + """ suiteC3/c3_{borderline,pairs,search,tails,via_minus} suiteD2/suiteD2_summary suiteE/{e1_rotation_pairs,e1_rotation_search,e2_symmetry_pairs,e2_symmetry_search,e3_reversed_pairs,e3_reversed_search,e3_reversed_search_fs}
  suiteF/{f1_companions,f1_crossfold_pairs,f1_stability,f2_query_count} suiteG/g_{direction,f1_bidir,missing,pairs,pairs_bidir,summary}""",
  "holdout": """gtalign/gt_{curves,parts,recall_ci,robust,summary,thresholds} headline/headline_{B,B2,B2_one_hop,B_one_hop}
  sensitivity/{B2_auc,B2_directed_mean_tm,B2_mean_tm,B2_sensitivity,B2_set_sizes,B2_two_members_mean_tm,B_auc,B_mean_tm,B_sensitivity,B_set_sizes,easy_pairs,excluded_domains,hgroup_sizes,low_fpr_conflicts}
  suiteB/suiteB2_{diffs,summary} suiteB2/suiteB2_{diffs,summary} suiteB2_indep/suiteB2_{diffs,summary}
  suiteH/h_{context_matched,curves,diffs,directed,lookalike,matched_onehop,noquery_nothird,novelty,novelty_split,parts,recall,robust,thresholds,two_groupci}"""}
def expand(w): i = w.find("{"); return [w + ".tsv"] if i < 0 else [w[:i] + x + ".tsv" for x in w[i + 1:-1].split(",")]
A, B, KIND = sys.argv[1:4]; must = {x for w in MUST[KIND].split() for x in expand(w)}; bad = 0; fs = sorted(os.path.relpath(p, B).replace(os.sep, "/") for p in glob.glob(f"{B}/**/*.tsv", recursive=True) if os.path.basename(p) != "CONFIGURATIONS.tsv"); cells = 0
for f in sorted(must - set(fs)): print("NOT REBUILT", f); bad += 1
for f in sorted(set(fs) - must): print("NOT IN THE LIST", f); bad += 1
for f in fs:
    if not os.path.exists(f"{A}/{f}"): print("NOT SHIPPED", f); bad += 1; continue
    a, b = (pd.read_csv(f"{d}/{f}", sep="\t", dtype=str, keep_default_na=False) for d in (A, B)); cells += a.size
    if list(a) != list(b) or len(a) != len(b): print("SHAPE", f, a.shape, b.shape); bad += 1; continue
    n = 0; top = 0.0
    for c in a:
        for x, y in zip(a[c], b[c]):
            if x == y: continue
            try: d = abs(float(x) - float(y))
            except ValueError: d = float("inf")
            if not d <= 1e-9: n += 1; top = max(top, d)
    print(f"{'DIFFERS' if n else 'same':8}{f}" + (f"  cells {n}, largest difference {top:.3g}" if n else "")); bad += n > 0
print(len(fs), "of", len(must), "expected tables,", cells, "cells,", bad, "problems"); sys.exit(bad > 0 or not fs)
