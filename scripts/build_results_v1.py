"""Builds results_v1/, the only table tree that the paper, its figures, its checker and the release use. No engine is run.

Every tool setting has its own label, so that no label means two things:
  Foldseek iterative 0 / 3 (bits)   --num-iterations 0, where Foldseek picks the settings (main comparison) / 3, three rounds (one-hop test)
  LoL-align mode 0 / 1 (bits)       --lolalign-multidomain 0 (single-domain mode, main) / 1 (the default of Foldseek 11)
  Reseek 3.01 (-log10 P) / Reseek 2.6 (AQ)
  Foldseek TM mode (mean TM)        the score is the mean of the two length-normalised TM-scores, the lower of the two directions
Built from working folders that are not distributed, except by scripts/reproduce_tables.sh, which makes them again: results_final/ (main settings), results_md0/ (iterative 3, Reseek 2.6), results_recut/ (LoL-align mode 1) and results/confirmation/v1_audit_fixes_r1/ (corrected scoring scripts and repaired suites).
Usage: python -I build_results_v1.py PROJECT_DIR [holdout]"""
import glob, json, os, re, shutil, sys
import pandas as pd
HOLDOUT = sys.argv[2:] == ["holdout"]  # only the B2, B, H and GTalign tables that scripts/reproduce_tables.sh makes from raw scores
P = sys.argv[1]; N = f"{P}/results_v1"; A = f"{P}/results/confirmation/v1_audit_fixes_r1"; tsv = lambda p: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
FT = {"Foldseek TM mode (TM, longer)": "Foldseek TM mode (mean TM)"}
MAP = {"results_final": {"Foldseek iterative (bits)": "Foldseek iterative 0 (bits)", "LoL-align (bits)": "LoL-align mode 0 (bits)", "Reseek (AQ)": "Reseek 3.01 (-log10 P)", **FT},
       "results_md0": {"Foldseek iterative (bits)": "Foldseek iterative 3 (bits)", "LoL-align (bits)": "LoL-align mode 0 (bits)", "Reseek (AQ)": "Reseek 2.6 (AQ)", **FT},
       "results_recut": {"Foldseek iterative (bits)": "Foldseek iterative 3 (bits)", "LoL-align (bits)": "LoL-align mode 1 (bits)", "Reseek (AQ)": "Reseek 2.6 (AQ)", **FT}}
TAKE = {"results_md0": ("Foldseek iterative 3", "Reseek 2.6"), "results_recut": ("LoL-align mode 1",)}
def lab(s, m):
    for k, v in m.items(): s = s.replace(k, v)
    return s
def relabel(d, m):
    d = d.rename(columns=lambda c: lab(c, m)); return d.apply(lambda c: c.map(lambda x: lab(x, m)))
if os.path.isdir(N): assert os.path.exists(f"{N}/CONFIGURATIONS.tsv") or not os.listdir(N), "results_v1 exists but was not made by this script"; shutil.rmtree(N)
os.makedirs(N); open(f"{N}/CONFIGURATIONS.tsv", "w").close()  # marks the folder as made here
ROWS = ["suiteH/h_curves", "suiteH/h_diffs", "suiteH/h_directed", "suiteH/h_matched_onehop", "suiteH/h_parts", "suiteH/h_recall", "suiteH/h_robust", "suiteH/h_thresholds", "suiteH/h_two_groupci", "suiteH/h_context_matched",
        "gtalign/gt_parts", "gtalign/gt_recall_ci", "gtalign/gt_robust", "gtalign/gt_summary", "gtalign/gt_thresholds", "gtalign/gt_curves"]
COLS = {"suiteH/h_lookalike": ["at", "pairs_kind"], "suiteH/h_novelty": ["stratum"], "suiteH/h_novelty_split": ["pair"], "suiteH/h_noquery_nothird": ["kind", "r"]}
REPLACED = ["suiteB/suiteB2_summary", "suiteB/suiteB2_diffs", "suiteB2/suiteB2_summary", "suiteB2/suiteB2_diffs", "suiteB2_indep/suiteB2_summary", "suiteB2_indep/suiteB2_diffs"]
log = []
def write(d, f): os.makedirs(os.path.dirname(f"{N}/{f}"), exist_ok=True); assert not d.duplicated().any(), f; d.to_csv(f"{N}/{f}", sep="\t", index=False, lineterminator="\n")
for f in ROWS:
    main = relabel(tsv(f"{P}/results_final/{f}.tsv"), MAP["results_final"]); parts = [main]; names = [c for c in ("tool", "run", "a", "b") if c in main]
    for src, want in TAKE.items():
        d = relabel(tsv(f"{P}/{src}/{f}.tsv"), MAP[src]); assert list(d) == list(main), (f, src); hit = d[names].apply(lambda r: any(x.startswith(want) for x in r), axis=1); parts.append(d[hit]); log.append((f, src, int(hit.sum())))
    key = [c for c in ("at", "measure", "tool", "run", "a", "b", "alpha", "fpr") if c in main]; o = pd.concat(parts); assert not o.duplicated(key).any(), (f, o[o.duplicated(key)].head()); write(o, f + ".tsv")
for f, key in COLS.items():
    o = relabel(tsv(f"{P}/results_final/{f}.tsv"), MAP["results_final"])
    for src, want in TAKE.items():
        d = relabel(tsv(f"{P}/{src}/{f}.tsv"), MAP[src]); assert (d[key].values == o[key].values).all(), (f, src)
        for c in d:
            if c.startswith(want): o[c] = d[c].values; log.append((f, src, c))
    write(o, f + ".tsv")
for f in REPLACED:  # corrected scoring: paired coverage, fail-closed
    o = relabel(tsv(f"{A}/suiteB2/fixed/{f}.tsv"), MAP["results_final"]); assert not o.duplicated([c for c in ("set", "alpha", "cov50", "tool", "ref") if c in o]).any(); write(o, f + ".tsv")
AMB = re.compile(r"Foldseek iterative \(bits\)|LoL-align \(bits\)|Reseek \(AQ\)|Foldseek iter\b(?!ative)|TM mode \(TM, longer\)"); SKIP = {"gtalign/gt_s5_sets.tsv"}
for p in [] if HOLDOUT else sorted(glob.glob(f"{P}/results_final/**/*", recursive=True)):  # everything else is copied; the strata tables were made with 3 rounds
    f = os.path.relpath(p, f"{P}/results_final").replace("\\", "/")
    if os.path.isdir(p) or os.path.exists(f"{N}/{f}") or f in SKIP or f == "READ_ME_FIRST.txt": continue
    os.makedirs(os.path.dirname(f"{N}/{f}"), exist_ok=True)
    if f.startswith("suiteB_strata/") and f.endswith(".tsv"): s = open(p, encoding="utf8").read(); open(f"{N}/{f}", "w", encoding="utf8", newline="\n").write(re.sub(r"Foldseek iter(ative)?\b(?! 3)", "Foldseek iterative 3", s))
    else: shutil.copyfile(p, f"{N}/{f}")
# headline tables: search run with the print cut-off lowered, so that every tool reaches every rate
H = [("results/confirmation/final_rows_r1/headline", "", {"Foldseek iterative": "Foldseek iterative 0 (bits)", "LoL-align bits": "LoL-align mode 0 (bits)", "LoL-align own score": "LoL-align mode 0 (pre-specified score)", "Reseek": "Reseek 3.01 (-log10 P)"}, None),
     ("results/confirmation/lol_md0_r1/headline", "", {"Foldseek iterative": "Foldseek iterative 3 (bits)", "LoL-align bits": "LoL-align mode 0 (bits)", "LoL-align own score": "LoL-align mode 0 (pre-specified score)", "Reseek": "Reseek 2.6 (AQ)"}, ("Foldseek iterative 3", "Reseek 2.6")),
     ("analysis/corrected_holdout/after_gtalign", "", {"Foldseek iterative": "Foldseek iterative 3 (bits)", "LoL-align bits": "LoL-align mode 1 (bits)", "LoL-align own score": "LoL-align mode 1 (pre-specified score)", "Reseek": "Reseek 2.6 (AQ)"}, ("LoL-align mode 1",))]
NAME = {"VIA search": "via search (score+z)", "VIA aligner": "via aligner (Z)", "Foldseek": "Foldseek (bits)", "Foldseek TM": "Foldseek TM mode (mean TM)", "US-align": "US-align (TM, longer)", "US-align max": "US-align (TM, shorter)", "GTalign": "GTalign (TM, longer)", "GTalign default": "GTalign default (TM, longer)", "DaliLite": "DaliLite (Z)"}
def hd(p, m): d = pd.read_csv(p, dtype=str); d["tool"] = d.tool.map(lambda t: {**NAME, **m}.get(t.replace(" + one hop", ""), "?" + t) + (" + one hop" if "+ one hop" in t else "")); assert not d.tool.str.startswith("?").any(), sorted(set(d.tool)); return d
for s in ("b2fix", "bfix"):
    parts = []
    for folder, x, m, want in H:
        d = hd(f"{P}/{folder}/headline_{s}{x}.csv", m); parts.append(d if want is None else d[d.tool.str.startswith(want)])
    o = pd.concat(parts); assert not o.duplicated(["fpr", "measure", "tool"]).any(); write(o, f"headline/headline_{'B2' if s == 'b2fix' else 'B'}.tsv")
    write(hd(f"{P}/results/confirmation/lol_md0_r1/headline/headline_{s}_hop.csv", {"Foldseek iterative": "Foldseek iterative 3 (bits)", "LoL-align bits": "LoL-align mode 0 (bits)", "LoL-align own score": "LoL-align mode 0 (pre-specified score)", "Reseek": "Reseek 2.6 (AQ)"}), f"headline/headline_{'B2' if s == 'b2fix' else 'B'}_one_hop.tsv")
# repaired suites and sensitivity tables of the audit
for src, dst in () if HOLDOUT else (("suiteG/fixed/g_direction.tsv", "suiteG/g_direction.tsv"), ("suiteG/fixed/g_f1_bidir.tsv", "suiteG/g_f1_bidir.tsv"), ("suiteG/fixed/g_pairs_bidir.tsv", "suiteG/g_pairs_bidir.tsv"), ("suiteD1/d1_directions.tsv", "suiteD1/d1_directions.tsv"), ("../review_fixes_r1/suiteC_delta.tsv", "suiteC/suiteC_delta.tsv"),
                 *((f"suiteC3/fixed/c3_{x}.tsv", f"suiteC3/c3_{x}.tsv") for x in ("pairs", "search", "tails", "via_minus", "borderline"))): shutil.copyfile(f"{A}/{src}", f"{N}/{dst}")
for s, n in (("b2fix", "B2"), ("bfix", "B")):
    for x in ("sensitivity", "set_sizes"): write(tsv(f"{A}/suiteB2/{s}_{x}.tsv"), f"sensitivity/{n}_{x}.tsv")
for x in ("low_fpr_conflicts", "hgroup_sizes", "excluded_domains", "easy_pairs"): write(tsv(f"{A}/suiteB2/{x}.tsv"), f"sensitivity/{x}.tsv")
for x in ("B2_mean_tm", "B2_auc", "B2_two_members_mean_tm", "B2_directed_mean_tm", "B_mean_tm", "B_auc"): shutil.copyfile(f"{P}/results/confirmation/review_fixes_r1/{x}.tsv", f"{N}/sensitivity/{x}.tsv")  # scripts/sensitivity/mean_tm.py
if HOLDOUT: print("holdout tables done"); sys.exit()
a = [{"method": r.config, "level": r.level, "sensitivity_worst_ties": r.worst, "sensitivity_best_ties": r.best} for r in tsv(f"{A}/suiteA/suiteA_tie_sensitivity.tsv").itertuples() if r.variant == "orig" and r.config.startswith("via")]
for x in ("default", "exh"): a += [{"method": r.config, "level": r.level, "sensitivity_worst_ties": r.ties_worst, "sensitivity_best_ties": r.ties_best} for r in tsv(f"{A}/suiteA/model1_fs_{x}.tsv").itertuples()]
assert all(float(x["sensitivity_worst_ties"]) <= float(x["sensitivity_best_ties"]) for x in a); write(pd.DataFrame(a), "suiteA/suiteA_sensitivity.tsv"); os.remove(f"{N}/suiteA/fs_summary.json")  # that file lost every NMR domain with more than one model
Q = f"{P}/results/confirmation/b2_provenance_audit_r1/reruns"; os.makedirs(f"{N}/reruns"); os.makedirs(f"{N}/controls")  # small tables the text quotes
for src, dst in ((f"{Q}/gtalign_call_composition.tsv", "reruns/gtalign_call_composition.tsv"), (f"{Q}/gtalign_run_stability.tsv", "reruns/gtalign_run_stability.tsv"), (f"{Q}/two_sizes.tsv", "reruns/two_sizes.tsv"), (f"{Q}/dali_corrected_effect.tsv", "reruns/dali_corrected_effect.tsv"), (f"{Q}/large_coordinates/files.tsv", "reruns/large_coordinate_files.tsv")): shutil.copyfile(src, f"{N}/{dst}")
for x in ("names", "followup"): shutil.copyfile(f"{P}/analysis/name_shuffle/out/{x}.csv", f"{N}/controls/shuffled_{x}.csv")
shutil.copyfile(f"{P}/analysis/step11_why/why_via.csv", f"{N}/controls/shuffled_names_corrected.csv")  # one shuffle on the corrected set
shutil.copyfile(f"{A}/final_tables/config_dictionary.tsv", f"{N}/CONFIGURATIONS.tsv")
g = pd.read_csv(f"{N}/CONFIGURATIONS.tsv", sep="\t", dtype=str, keep_default_na=False); e = []  # the ranking by mean TM-score, scripts/sensitivity/mean_tm.py
for old, new, col in (("US-align (smaller of TM1,TM2)", "US-align (mean TM)", "(TM1+TM2)/2"), ("GTalign main (--speed=1 --pre-score=0)", "GTalign (mean TM)", "(tm_query+tm_target)/2")):
    for h in ("", " + one hop"): e.append(g[g.config == old + h].assign(config=new + h, score_col=col)); assert len(e[-1]) == 1
pd.concat([g, *e]).to_csv(f"{N}/CONFIGURATIONS.tsv", sep="\t", index=False, lineterminator="\n")
open(f"{N}/README.txt", "w", encoding="utf8", newline="\n").write(__doc__.split("Usage")[0] + """
One-hop rows of 'Foldseek iterative 0' are kept for completeness; the paper uses the 3-round setting for that test because it is the stronger one.
Search recall at 0.5% and 1% FPR in suiteH/ and suiteB2/ stops where the default print cut-off of via-align ends (0.434%); headline/ holds the run with that cut-off lowered. Its US-align rows use the same rule for choosing the direction as suiteB2/.
controls/ holds two separate shuffled-residue-name experiments. All other B2 and B tables are from the corrected sets.
  shuffled_names.csv, shuffled_followup.csv   historical control, 5 shuffles, on the first version of B2 (1,494 domains, about a third of them cut by the wrong residue numbering); search score without Z
  shuffled_names_corrected.csv                exploratory follow-up, 1 shuffle, on the corrected B2 (1,708 domains); score+Z. ref_minus = recall with the true names minus recall of the row
Both use backbone atoms only. Their values are not comparable with each other. analysis/name_shuffle/README.md says what can be rerun.
sensitivity/ holds the B2 results without unassigned ('.0') families, without the largest H-groups and without problem files. Its *_mean_tm.tsv tables rank US-align and GTalign by the mean of the two TM-scores, as Foldseek TM mode is; all other tables use the TM-score of the longer chain for these two. *_auc.tsv holds the ROC-AUC, also for the search run with its print cut-off lowered.
""")
bad = [os.path.relpath(p, N) for p in glob.glob(f"{N}/**/*", recursive=True) if os.path.isfile(p) and os.path.basename(p) not in ("README.txt", "CONFIGURATIONS.tsv") and AMB.search(open(p, encoding="utf8", errors="replace").read())]
assert not bad, f"ambiguous labels left in {bad}"
print("files", sum(os.path.isfile(p) for p in glob.glob(f"{N}/**/*", recursive=True)), "| rows or columns added:", len(log)); [print(*x) for x in log if x[2] == 0]
