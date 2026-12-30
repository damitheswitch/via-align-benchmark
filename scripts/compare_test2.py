"""Compares the tables rebuilt by reproduce_test2.sh with the shipped ones, in both directions: a shipped table that was not rebuilt, or a rebuilt one that was not shipped, is an error.
Usage: python -I compare_test2.py RESULTS_CONFIRMATION REBUILT MAIN_LOG. Exit 1 on any difference. Numbers may differ by 0.0001 (print precision is 0.001 or finer)."""
import glob, os, re, sys
import pandas as pd
S, B, LOG = sys.argv[1:4]
NOT_REPLAYED = {"new_vs_known/tables_practical/cases.tsv",  # worked cases: made by running US-align and via-align on the structures (cases.py)
                "review_checks_2/budgets_test1.tsv", "review_checks_2/ties_test1.tsv",  # Test 1: reproduce_tables.sh makes them
                "review_checks_2/large_coordinate_ledger.tsv"}  # needs the domain files (large_coordinate_ledger.py)

def tables(root, patterns):
    return {os.path.relpath(f, root).replace(os.sep, "/") for p in patterns for f in glob.glob(f"{root}/{p}", recursive=True)}

shipped = {"new_vs_known/" + f: f"{S}/new_vs_known_r1/{f}" for f in tables(f"{S}/new_vs_known_r1", ["tables*/*.tsv"])}
shipped |= {"review_checks/" + f[len("tables/"):]: f"{S}/review_checks_r1/{f}" for f in tables(f"{S}/review_checks_r1", ["tables/**/*.tsv"])}
shipped |= {"review_checks_2/" + f[len("tables/"):]: f"{S}/review_checks_r2/{f}" for f in tables(f"{S}/review_checks_r2", ["tables/*.tsv"])}
rebuilt = {f: f"{B}/{f}" for f in tables(B, ["**/*.tsv"])}
bad = [f"shipped but not rebuilt: {f}" for f in sorted(set(shipped) - set(rebuilt) - NOT_REPLAYED)]
bad += [f"rebuilt but not shipped: {f}" for f in sorted(set(rebuilt) - set(shipped))]
bad += [f"listed as not replayed but missing: {f}" for f in sorted(NOT_REPLAYED - set(shipped))]
same = close = cells = 0
for f in sorted(set(shipped) & set(rebuilt)):
    a, b = (pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False) for p in (shipped[f], rebuilt[f]))
    if list(a.columns) != list(b.columns) or a.shape != b.shape:
        bad.append(f"{f}: shape {a.shape} shipped, {b.shape} rebuilt"); continue
    cells += a.size
    if a.equals(b):
        same += 1; continue
    wrong = 0
    for c in a.columns:
        x, y = pd.to_numeric(a[c], errors="coerce"), pd.to_numeric(b[c], errors="coerce")
        wrong += int(((a[c] != b[c]) & ~((x - y).abs() <= 1e-4)).sum())
    if wrong: bad.append(f"{f}: {wrong} cells differ")
    else: close += 1
# the printed table of the main analysis
# (the stored file ends with a line of the run time, "36.26s main", which is not output of the analysis)
a, b = (re.sub(r"(?m)^\d+(\.\d+)?s \w+\s*$", "", open(p, encoding="utf-8").read()).split() for p in (f"{S}/new_vs_known_r1/tables/printout.txt", LOG))
if a != b: bad.append(f"printout.txt: {sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))} words differ from the output of the main analysis")
for x in bad: print("DIFFERS ", x)
print(f"{len(shipped)} shipped tables, {len(rebuilt)} rebuilt, {same} identical, {close} equal within 0.0001, {len(NOT_REPLAYED)} not replayed by design; {cells} cells compared; printout {'matches' if a == b else 'differs'}; {len(bad)} problems")
sys.exit(bool(bad))
