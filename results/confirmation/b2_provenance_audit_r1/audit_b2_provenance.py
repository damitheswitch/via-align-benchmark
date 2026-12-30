"""Raw-input provenance audit of the corrected Suite B2 results. Read-only except for this folder. Run controlled_reruns.sh first.
Usage (WSL, env vabench): python -I audit_b2_provenance.py PROJECT_DIR WORK_DIR
Labels: VERIFIED, REPRODUCED, CONSISTENT, UNVERIFIABLE, FAIL; the rule that gives each label is in label().
Independent parts run in 3 worker processes (memory, not CPU, sets the number).
No label rests on a hash computed today. Evidence used: records the engines or the runner wrote during the run, inode change times
(ctime, set by the kernel; an ordinary write, copy or touch resets it), indexes and input copies left by the run, and controlled reruns.
"""
import collections, datetime as dt, glob, hashlib, json, os, re, sys
from multiprocessing import get_context
import numpy as np, pandas as pd
P, W = sys.argv[1:3]; A = f"{P}/results/confirmation/b2_provenance_audit_r1"; RR = f"{A}/reruns"; N9 = f"{P}/analysis/corrected_holdout"
BAD = []; NOTE = {}
def need(ok, msg):
    if not ok: BAD.append(msg)
    return bool(ok)
rd = lambda p, **k: pd.read_csv(p, sep="\t", **{"low_memory": False, **k})
name = lambda s: s.astype(str).str.replace(r"^.*/", "", regex=True).str.replace(r":.*$", "", regex=True).str.replace(r"\.pdb$", "", regex=True)
log = {}
for l in open(f"{N9}/log_b2fix_bfix.txt"):
    m = re.match(r"(\d\d)-(\d\d) (\S+) (\w+)/(\w+) (?:try \d+ )?(start|done)", l)
    if m: log[m[4], m[5], m[6]] = dt.datetime.fromisoformat(f"2026-{m[1]}-{m[2]}T{m[3]}").timestamp()

# ---------- 1 the input files
def ca(p):
    r = []; models = 0; ch = set(); bb = collections.defaultdict(set); big = False
    for l in open(p):
        if l.startswith("MODEL"): models += 1
        if l[:6] in ("ATOM  ", "HETATM"): bb[l[22:27]].add(l[12:16].strip()); big |= max(abs(float(l[30 + 8 * i:38 + 8 * i])) for i in range(3)) >= 1000
        if l[:6] in ("ATOM  ", "HETATM") and l[12:16].strip() == "CA": r.append((l[17:20], l[30:54])); ch.add(l[21])
    return r, models, len(ch), sum({"N", "CA", "C", "O"} <= x for x in bb.values()), big
def inputs(s, old):
    D = f"{W}/data/{s}/dom"; T = rd(f"{W}/data/{s}/final/suiteB_domains.tsv", dtype=str).set_index("domain_id"); fs = sorted(os.listdir(D)); I = {}; O = {}
    for f in fs: I[f[:-4]] = ca(f"{D}/{f}")
    for f in os.listdir(f"{W}/data/{old}/dom"): O[f[:-4]] = ca(f"{W}/data/{old}/dom/{f}")
    ct = [os.stat(f"{D}/{f}").st_ctime for f in fs]; L = {k: len(v[0]) for k, v in I.items()}; same = set(I) & set(O)
    BB[s] = {k: v[3] for k, v in I.items()}; BIG[s] = {k for k, v in I.items() if v[4]}
    r = dict(files=len(fs), files_with_coordinates_of_1000_or_more=len(BIG[s]), files_with_an_incomplete_backbone=sum(BB[s][k] != L[k] for k in I), table_rows=len(T), files_equal_table=set(I) == set(T.index), files_with_more_than_one_MODEL=sum(v[1] > 1 for v in I.values()), files_with_other_than_one_chain=sum(v[2] != 1 for v in I.values()),
        length_differs_from_table=sum(L[k] != int(T.length[k]) for k in I), last_ctime=str(dt.datetime.fromtimestamp(max(ct))), setup_step_done=str(dt.datetime.fromtimestamp(log[s, "setup", "done"])), first_engine_start=str(dt.datetime.fromtimestamp(log[s, "via", "start"])),
        unchanged_since_before_first_engine=max(ct) < log[s, "via", "start"] + 1, ids_only_in_corrected_set=len(set(I) - set(O)), ids_only_in_old_set=len(set(O) - set(I)), shared_ids=len(same), shared_ids_with_different_CA_atoms=sum(I[k][0] != O[k][0] for k in same), shared_ids_with_different_length=sum(len(I[k][0]) != len(O[k][0]) for k in same), nmr_domains=int((T.method.str.contains("NMR")).sum()))
    need(r["files_equal_table"] and not r["files_with_more_than_one_MODEL"] and not r["files_with_other_than_one_chain"] and not r["length_differs_from_table"] and r["unchanged_since_before_first_engine"], f"{s}: input files fail a check")
    return T, L, {k: len(O[k][0]) for k in O}, r
BB = {}; BIG = {}; IN = {}; TAB = {}; LEN = {}; OLD = {}
for s, o in (("b2fix", "suiteB2"), ("bfix", "suiteB")): TAB[s], LEN[s], OLD[s], IN[s] = inputs(s, o)
IN["check_against_mmCIF"] = open(f"{A}/verify_mmcif.txt").read().strip(); need("atom-level failures 0" in IN["check_against_mmCIF"] and "set-level failures 0" in IN["check_against_mmCIF"], "mmCIF check failed")

# ---------- 2 what each stored output says about its inputs
FS = "q t evalue bits alntm prob alnlen ql tl".split(); LO = "q t evalue bits qtm ttm lddt alnlen ql tl".split(); US = "q t TM1 TM2 RMSD ID1 ID2 IDali ql tl Lali".split(); RS = "q t evalue aq qlo qhi ql tlo thi tl".split()
vi = lambda p: rd(p, usecols=["query", "target", "score_plus_z", "z", "query_length", "target_length"]).rename(columns={"query": "q", "target": "t", "query_length": "ql", "target_length": "tl"})
gt = lambda s, k: pd.concat([rd(f) for f in sorted(glob.glob(f"{W}/results/gt_{s}/part/{k}_b*.tsv"))]).rename(columns={"query": "q", "target": "t", "qlen": "ql", "tlen": "tl"})
def dalifix(d):
    """DaliLite prints Z and RMSD in fixed-width columns; an RMSD of 100 or more touches Z ('2.2394.7' = Z 2.2, RMSD 394.7) and shifts the later columns. The paper's parser reads such a row as 'not found'. Here: s = as in the paper, s_fixed = Z recovered."""
    d = d.rename(columns={"file1": "q", "file2": "t", "nres1": "ql", "nres2": "tl"}); z = d.z.astype(str); f = z.str.count(r"\.") > 1; d["fused"] = f; d["s"] = pd.to_numeric(d.z, errors="coerce"); d["s_fixed"] = d.s.where(~f, pd.to_numeric(z.str.extract(r"^(\d+\.\d)")[0]))
    a, b = d.rmsd.copy(), d.lali.copy(); d.loc[f, "lali"], d.loc[f, "tl"] = a[f], b[f]; d["z"] = d.s_fixed; return d.drop(columns=["rmsd", "pid"])
def load(s, k):
    R = f"{W}/results/{s}"
    if k == "via_search": d = vi(f"{R}/via_allvsall.tsv"); d["s"] = d.score_plus_z
    elif k == "via_search_m20": d = vi(f"{R}/via_native20.tsv"); d["s"] = d.score_plus_z
    elif k == "via_aligner": d = vi(f"{R}/via_exh.tsv"); d["s"] = pd.to_numeric(d.z, errors="coerce")
    elif k in ("fs_exh", "fs_iter"): d = rd(f"{R}/{k}.m8", names=FS); d["s"] = d.bits
    elif k == "fs_tm": d = rd(f"{R}/fs_tm.m8", names=FS); d["s"] = d.evalue
    elif k == "lol": d = pd.concat([rd(f, names=LO) for f in sorted(glob.glob(f"{R}/lol/*.m8"))]); d["s"] = d.bits
    elif k == "reseek": d = rd(f"{R}/reseek.tsv", names=RS); d["s"] = d.aq; d["suffix_ok"] = d.q.str.endswith("_A") & d.t.str.endswith("_A"); need(d.suffix_ok.all(), f"{s} reseek chain names"); d["q"] = d.q.str[:-2]; d["t"] = d.t.str[:-2]
    elif k == "us": d = rd(f"{R}/us.tsv", names=US, comment="#"); d["s"] = d[["TM1", "TM2"]].min(axis=1); d["qpath"] = d.q
    elif k == "dali": d = dalifix(rd(f"{R}/dali/dali_results.tsv"))
    else: d = gt(s, k); d["s"] = d[["tm_query", "tm_target"]].min(axis=1)
    d["q"] = name(d.q); d["t"] = name(d.t); return d
def member(s, d, L, O, k=""):
    if k == "dali": L = BB[s]  # DaliLite's own preprocessing: residues without N, CA, C and O are left out
    n = len(L); q, t = set(d.q), set(d.t); legacy = set(O) - set(L); g = d.dropna(subset=["ql", "tl"]); lq = g.drop_duplicates(["q", "ql"])[["q", "ql"]].set_axis(["id", "l"], axis=1); lt = g.drop_duplicates(["t", "tl"])[["t", "tl"]].set_axis(["id", "l"], axis=1); u = pd.concat([lq, lt]).drop_duplicates()
    x = u.id.map(L); o = u.id.map(O); disc = (o.notna()) & (o != x)
    return dict(rows=len(d), queries=len(q), targets=len(t), unknown_ids=len((q | t) - set(L)), legacy_only_ids=len((q | t) & legacy), model_suffixed_names=int(sum("MODEL" in i for i in q | t)), repeated_directed_pairs=int(d.duplicated(["q", "t"]).sum()),
        ids_with_reported_length=u.id.nunique(), length_differs_from_corrected_file=int((u.l != x).sum()), discriminating_ids=int(u.id[disc].nunique()), length_equals_old_cut=int((u.l[disc] == o[disc]).sum()), ids_with_unexplained_length=sorted(set(u.id[u.l != x])))
ENG = [("via_search", "VIA search", "via"), ("via_search_m20", "VIA search, --min-score -20", "via"), ("via_aligner", "VIA aligner (exhaustive)", "via"), ("fs_exh", "Foldseek exhaustive (3Di+AA)", "fsexh"), ("fs_iter", "Foldseek iterative", "fsiter"), ("fs_tm", "Foldseek TM mode", "fstm"), ("lol", "LoL-align (Foldseek build)", "lol"),
    ("main", "GTalign main setting", "gtmain"), ("def", "GTalign default setting", "gtdef"), ("dali", "DaliLite v5", "dali"), ("us", "US-align", "us"), ("reseek", "Reseek", "reseek")]
FULL = {"via_aligner": 0, "fs_exh": 0, "fs_tm": 0, "lol": 0, "us": 0, "main": 0, "dali": 1}  # expected n*n rows, minus n without self pairs

# ---------- 3 controlled reruns: same pairs, every shared numeric column compared
def rerun(k, d):
    f = {"via_aligner": "via_exh.tsv.gz", "fs_exh": "fs_exh.m8.gz", "fs_iter": "fs_iter.m8.gz", "fs_tm": "fs_tm.m8.gz", "lol": "lol.m8.gz", "main": "gtalign_main_b07.tsv.gz", "def": "gtalign_def_b07.tsv.gz", "dali": "dali.tsv.gz", "us": "us.tsv.gz", "reseek": "reseek.tsv.gz"}.get(k)
    if not f or not os.path.exists(f"{RR}/{f}"): return None
    p = f"{RR}/{f}"
    if k == "via_aligner": e = rd(p).rename(columns={"query": "q", "target": "t", "query_length": "ql", "target_length": "tl"})[["q", "t", "z", "ql", "tl"]]
    elif k in ("main", "def"): e = rd(p).rename(columns={"query": "q", "target": "t", "qlen": "ql", "tlen": "tl"})
    elif k == "dali": e = dalifix(rd(p)).drop(columns=["s", "s_fixed", "fused"])
    else: e = rd(p, names={"lol": LO, "us": US, "reseek": RS}.get(k, FS))
    if k == "reseek": e["q"] = e.q.str[:-2]; e["t"] = e.t.str[:-2]
    e["q"] = name(e.q); e["t"] = name(e.t); num = [c for c in e.columns if c not in "qt" and c in d.columns and not (k == "reseek" and c == "evalue")]  # Reseek E-values scale with the size of the search; the paper ranks by AQ
    o = d[d.q.isin(set(e.q))]; j = o.merge(e, on=["q", "t"], how="outer", suffixes=("", "_new"), indicator=True); both = j[j._merge == "both"]; eq = np.ones(len(both), bool)
    for c in num: a, b = (pd.to_numeric(both[x], errors="coerce").values for x in (c, c + "_new")); eq &= (a == b) | (np.isnan(a) & np.isnan(b))
    return dict(queries=e.q.nunique(), queries_with_changed_file=len(set(e.q) & CH), pairs_compared=len(both), pairs_only_in_one_run=int((j._merge != "both").sum()), rows_equal_in_every_column=int(eq.sum()), columns=num)
CH = {x.strip()[:-4] for x in open(f"{RR}/changed.txt")}

# ---------- 4 recall recomputed from the raw file with code that shares nothing with the paper's scripts
def classes(T):
    ids = sorted(T.index); ix = {d: i for i, d in enumerate(ids)}; X, H, F = (T.loc[ids, c].values for c in ("x_id", "h_id", "f_id")); i, j = np.triu_indices(len(ids), 1)
    return ix, i, j, (H[i] == H[j]) & (F[i] != F[j]), X[i] != X[j]
def recall(d, C, agg, a=.005):
    ix, i, j, hard, neg = C; n = len(ix); m = np.full((n, n), -np.inf if agg == "max" else np.inf); x, y = d.q.map(ix).values, d.t.map(ix).values; v = d.s.values.astype(float); ok = ~np.isnan(v)
    (np.maximum if agg == "max" else np.minimum).at(m, (x[ok], y[ok]), v[ok]); m = (np.maximum if agg == "max" else np.minimum)(m, m.T); v = m[i, j]; v[np.isinf(v)] = -np.inf; s = np.sort(v[neg])[::-1]; t = s[int(a * len(s))]
    return float((v[hard] > t).mean())
T2_ = TAB["b2fix"]
KEY = dict(via_search="via search (score+z)", via_aligner="via aligner (Z)", fs_exh="Foldseek (bits)", fs_iter="Foldseek iterative (bits)", fs_tm="Foldseek TM mode (TM, longer)", dali="DaliLite (Z)", us="US-align (TM, longer)", reseek="Reseek (AQ)")
summ = rd(f"{P}/results_recut/suiteB2/suiteB2_summary.tsv"); summ = summ[(summ.set == "all") & (summ.alpha == .005) & ~summ.cov50.astype(bool)].set_index("tool").recall_hard
hr = rd(f"{P}/results_recut/suiteH/h_recall.tsv"); hr = hr[hr.alpha == .005].set_index("tool").recall; g5 = rd(f"{P}/results_recut/gtalign/gt_summary.tsv").set_index("tool")["hard@0.5%"]
TV = dict(lol=hr["LoL-align (bits)"], main=g5["GTalign (TM, longer)"], **{"def": g5["GTalign default (TM, longer)"]}); C2 = classes(TAB["b2fix"]); NOTE["pairs"] = dict(hard=int(C2[3].sum()), negative=int(C2[4].sum())); need(NOTE["pairs"] == dict(hard=18433, negative=1425222), "pair counts")

# ---------- 5 direct records of the run
RB = f"{W}/results/b2fix"; DOM = f"{W}/data/b2fix/dom"; txt = lambda p: open(p, errors="replace").read()
def direct(k, d):
    if k.startswith("via"):
        c = rd(f"{W}/db/b2fix_via/chains.tsv", dtype=str); ok = len(c) == 1708 and set(c.source) == {f"{DOM}/{i}.pdb" for i in LEN["b2fix"]} and (c.residues.astype(int).values == c.name.map(LEN["b2fix"]).values).all() and set(c.chain) == {"A"}
        t = f"{W}/db/b2fix_via"; ts = log["b2fix", "via", "start"] <= os.stat(f"{t}/atoms").st_ctime <= log["b2fix", "via", "done"] + 1; same = txt(f"{RR}/via_index_compare.txt"); s = txt(f"{RR}/via_search_compare.txt")
        NOTE["via_index"] = dict(entries=len(c), sources_all_corrected=bool(ok), written_during_the_run=ts, rebuilt_index=same.split("\n")[:-1], rerun_search=s.strip()); lg = f"{t} is ready, with 1708 chains" in txt(f"{RB}/log_via.txt")
        return ok and ts and lg and "DIFFERENT" not in same, "index left by the run lists 1,708 source paths in the corrected folder; an index rebuilt from those files is byte-identical; log names it", 1708
    if k.startswith("fs_"):
        l = txt(f"{RB}/log_{ {'fs_exh': 'fsexh', 'fs_iter': 'fsiter', 'fs_tm': 'fstm'}[k]}.txt"); c = re.findall(r"^createdb (\S+) \S*/(\w+) ", l, re.M); ig = re.findall(r"Ignore (\d+) out of (\d+)\.", l); sh = re.findall(r"Too short: (\d+), incorrect: (\d+), not proteins: (\d+)", l)
        ok = len(c) >= 1 and {x[0] for x in c} == {DOM} and set(ig) == {("0", "1708")} and set(sh) == {("0", "0", "0")}; NOTE[k + "_createdb"] = dict(calls=c, ignored_out_of=ig, too_short_incorrect_nonprotein=sh)
        return ok, f"the run's own log: createdb read the corrected folder ({', '.join(x[1] for x in c)}), 0 of 1,708 files ignored, 0 too short", 1708
    if k == "us": q = set(d.qpath.str.replace(r":.*$", "", regex=True)); need(q == {f"{DOM}/{i}.pdb" for i in LEN["b2fix"]}, "US-align query paths"); return False, "every output row prints the full path of its query, and all 1,708 are in the corrected folder; targets are printed by name only, so the target folder was not recorded directly", None
    if k == "reseek":
        l = txt(f"{RB}/log_reseek.txt"); c = txt(f"{RR}/reseek_index_compare.txt"); NOTE["reseek_index"] = c.strip().split("\n"); m = re.search(r"rebuilt (\d+) .*index (\d+) same names (\w+) .*coordinates (\d+)", c)
        return f"[convert {DOM}/]" in l and "1708 converted" in l and m.groups() == ("1708", "1708", "True", "0"), "log names the corrected folder, 1708 converted; residues and CA coordinates in the index left by the run equal those of the corrected files", 1708
    if k in ("main", "def"):
        b = glob.glob(f"{W}/results/gt_b2fix/batch/*/*.pdb"); same = all(open(f, "rb").read() == open(f"{DOM}/{os.path.basename(f)}", "rb").read() for f in b); c = [os.stat(f).st_ctime for f in b]; st = log["b2fix", "gtmain", "start"]
        ok = len(b) == 1708 and len({os.path.basename(f) for f in b}) == 1708 and same and min(c) >= st - 1 and max(c) <= st + 60; rs = f"{W}/results/gt_b2fix/run.sh"; mt = os.stat(rs).st_mtime; wr = f'D="{DOM}"' in txt(rs) and abs(mt - log["b2fix", "gtdef", "start"]) < 5
        NOTE["gtalign"] = dict(query_copies=len(b), identical_to_corrected_files=same, copied_at_start_of_main_run=ok, wrapper_names_corrected_targets=wr, wrapper_written=str(dt.datetime.fromtimestamp(mt)), wrapper_belongs_to="default-setting run (it replaced the main run's copy)")
        if k == "def": return ok and wr, "query copies made by the run equal the corrected files; the wrapper written when this step started names the corrected folder as target", None
        return False, "query copies made by the run equal the corrected files, but no surviving record from this step names the target folder (its wrapper was overwritten by the default run)", None
    if k == "lol": return False, "log was silenced (-v 1): neither the folder nor the number indexed was recorded; only runner.sh (last changed before the run) names the folder", None
    if k == "dali":
        lg = sorted(glob.glob(f"{RB}/dali/c???.log")); ok = [bool(re.search(r"\[dali_pairs\] 1708 structures", txt(f))) and "FAIL" not in txt(f) for f in lg]; na = 0; ent = set(); q = []
        for f in glob.glob(f"{RB}/dali/c???/id_map.tsv"): m = rd(f, names=["f", "id", "c"], keep_default_na=False); na += int((m.c == "NA").sum()) + int((m.c.str[-1:] != "A").sum()); ent.add((len(m), m.f.nunique(), m.id.nunique()))
        for f in glob.glob(f"{RB}/dali/c???/queries.txt"): q += [os.path.dirname(f)[-4:] + x for x in txt(f).split()]
        NOTE["dali"] = dict(pieces=len(lg), logs_with_1708_structures_and_no_failure=sum(ok), imports_missing_or_not_chain_A=na, entries_files_ids_per_piece=sorted(ent), queries_run=len(q)); need(all(ok) and na == 0 and ent == {(1708, 1708, 1708)} and len(q) == 1708, "dali import record")
        return False, "logs count 1,708 structures in each of 43 pieces, no failed import, chain A only, but do not name the folder; imported files were deleted", None
def label(ok_member, isdirect, rr):
    if not ok_member: return "FAIL"
    if isdirect: return "VERIFIED"
    if rr and rr["pairs_compared"] > 0 and rr["pairs_only_in_one_run"] == 0 and rr["rows_equal_in_every_column"] == rr["pairs_compared"]: return "REPRODUCED"
    return "CONSISTENT"
def engine(e):
    k, nm, step = e; BAD.clear(); NOTE.clear()
    d = load("b2fix", k); m = member("b2fix", d, LEN["b2fix"], OLD["b2fix"], k); n = 1708; exp = n * n - FULL[k] * n if k in FULL else None
    after = os.stat(f"{RB}/ok_{step}").st_ctime >= IN["b2fix"]["unchanged_since_before_first_engine"] and ("b2fix", step, "done") in log
    ok = m["unknown_ids"] == m["legacy_only_ids"] == m["model_suffixed_names"] == m["repeated_directed_pairs"] == m["length_equals_old_cut"] == 0 and (m["length_differs_from_corrected_file"] == 0 or (k == "dali" and set(m["ids_with_unexplained_length"]) <= BIG["b2fix"])) and (exp is None or m["rows"] == exp) and after and max(m["queries"], m["targets"]) <= n
    is_d, why, idx = direct(k, d); r = rerun(k, d); lab = label(ok, is_d, r); agg = "min" if k == "fs_tm" else "max"
    x = {}
    if k != "via_search_m20":
        u = d  # the paper uses the corrected DaliLite table (scripts/build_dali_b2_corrected.py); membership above is checked on the raw one
        if k == "dali": u = rd(f"{RB}/dali/dali_results_corrected.tsv"); u = pd.DataFrame(dict(q=name(u.file1), t=name(u.file2), s=pd.to_numeric(u.z, errors="raise"))); need(len(u) == len(d) and not u.duplicated(["q", "t"]).any(), "corrected DaliLite table")
        v = recall(u, C2, agg); t = float(summ[KEY[k]] if k in KEY else TV[k]); x = dict(recall_recomputed=round(v, 4), recall_in_paper_table=round(t, 4), agrees=abs(v - t) < 6e-5 if k in KEY else abs(v - t) < 6e-4); need(x["agrees"], f"{k}: recall {v} vs table {t}")
        if k == "dali":
            w = recall(d.assign(s=d.s_fixed), C2, agg); f = d[d.fused]; ix_ = C2[0]; rev = d[~d.fused & d.s.notna()].set_index(["q", "t"]).index; lost = f[~pd.MultiIndex.from_arrays([f.t, f.q]).isin(rev)]; H_, F_, X_ = (T2_[c] for c in ("h_id", "f_id", "x_id")); hd = (f.q.map(H_) == f.t.map(H_)) & (f.q.map(F_) != f.t.map(F_)); ng = f.q.map(X_) != f.t.map(X_)
            NOTE["dali_fused_columns"] = dict(rows_reported=int(d.s_fixed.notna().sum()), rows_fused=len(f), rows_fused_without_a_readable_reverse_row=len(lost), hard=int(hd.sum()), negative=int(ng.sum()), z_max=float(f.s_fixed.max()), fused_rows_at_or_above_z_4p8=int((f.s_fixed >= 4.8).sum()), recall_raw_table=round(recall(d, C2, agg), 5), recall_with_these_rows_repaired=round(w, 5), recall_1pct_raw_table=round(recall(d, C2, agg, .01), 5), recall_1pct_repaired=round(recall(d.assign(s=d.s_fixed), C2, agg, .01), 5))
        key = KEY.get(k) or {"lol": "LoL-align (bits)", "main": "GTalign (TM, longer)"}.get(k)
        if key: y = np.load(f"{W}/results/suiteH_b2fix/" + ("scores_extra.npz" if k in ("lol", "main") else "scores.npz"))[key]; ix = C2[0]; a, b, s = u.q.map(ix).values, u.t.map(ix).values, u.s.values.astype(np.float32); z = np.full(y.shape, -np.inf if agg == "max" else np.inf, np.float32); g = ~np.isnan(s); (np.maximum if agg == "max" else np.minimum).at(z, (a[g], b[g]), s[g]); z = (np.maximum if agg == "max" else np.minimum)(z, z.T); z[np.isinf(z)] = -np.inf; np.fill_diagonal(z, 0); y = y.copy(); np.fill_diagonal(y, 0); x["suite_H_score_matrix_equals_raw_output"] = bool(np.array_equal(z, y)); need(x["suite_H_score_matrix_equals_raw_output"], f"{k}: Suite H matrix differs from raw output")
    need(ok, f"{k}: membership or length check failed"); mem = dict(m, expected_rows=exp, rerun=r, **x)
    idxt = str(idx) if idx else ("1708 (import maps)" if k == "dali" else "not recorded")
    row = dict(engine=nm, artifact={"main": "results/gt_b2fix/part/main_b*.tsv", "def": "results/gt_b2fix/part/def_b*.tsv", "lol": "results/b2fix/lol/*.m8", "dali": "results/b2fix/dali/dali_results.tsv", "via_search": "results/b2fix/via_allvsall.tsv", "via_search_m20": "results/b2fix/via_native20.tsv", "via_aligner": "results/b2fix/via_exh.tsv"}.get(k, f"results/b2fix/{k}." + ("m8" if k[:2] == "fs" else "tsv")), label=lab, evidence=why, indexed_entries_on_record=idxt,
        ids_in_output=f"{m['queries']} queries, {m['targets']} targets", rows=m["rows"], repeated_pairs=m["repeated_directed_pairs"], multi_model_names=m["model_suffixed_names"], legacy_only_ids=m["legacy_only_ids"], lengths_checked=m["ids_with_reported_length"], length_mismatches=m["length_differs_from_corrected_file"], ids_whose_length_separates_old_from_corrected=m["discriminating_ids"],
        rerun="none" if not r else f"{r['queries']} queries x all targets: {r['rows_equal_in_every_column']} of {r['pairs_compared']} rows equal, {r['pairs_only_in_one_run']} in one run only", recall_at_0p5_recomputed=x.get("recall_recomputed", ""), recall_in_table=x.get("recall_in_paper_table", ""))
    print(nm, lab, m, r, x, flush=True); return k, row, mem, dict(NOTE), list(BAD)
def suiteb(e):
    k, nm, step = e
    if k == "def" and not glob.glob(f"{W}/results/gt_bfix/part/def_b*.tsv"): return None
    m = member("bfix", load("bfix", k), LEN["bfix"], OLD["bfix"], k); return f"Suite B, {nm}", not (m["unknown_ids"] or m["legacy_only_ids"] or m["model_suffixed_names"] or m["repeated_directed_pairs"] or m["length_differs_from_corrected_file"]), {x: m[x] for x in ("queries", "targets", "discriminating_ids", "length_differs_from_corrected_file")}
def suiteh(f):
    b = os.path.basename(f)[:-4]; d = vi(f); d["q"], d["t"] = name(d.q), name(d.t); e = d[d.t.isin(LEN["b2fix"])] if b == "big_b200" else d; m = member("b2fix", e, LEN["b2fix"], OLD["b2fix"])
    return f"Suite H {b}", not (m["unknown_ids"] or m["legacy_only_ids"] or m["length_differs_from_corrected_file"]) and d.q.isin(LEN["b2fix"]).all(), {x: m[x] for x in ("queries", "targets", "length_differs_from_corrected_file")}
H1 = f"{W}/results/suiteH_b2fix"; HF = [f for f in sorted(glob.glob(f"{H1}/*.tsv")) if os.path.basename(f)[:-4] not in ("two_members", "cand")]
order = sorted(ENG, key=lambda e: e[0] not in ("via_aligner", "us", "main", "lol"))  # large files first
with get_context("fork").Pool(3, maxtasksperchild=1) as pool:
    ea = pool.map_async(engine, order, chunksize=1); sb = pool.map_async(suiteb, ENG, chunksize=1); sh = pool.map_async(suiteh, HF, chunksize=5); got = {g[0]: g for g in ea.get()}; LB = [x for x in sb.get() if x] + sh.get()
rows = []; MEM = {}
for k, _, _ in ENG: _, r_, m_, n_, b_ = got[k]; rows.append(r_); MEM[k] = m_; NOTE.update(n_); BAD += b_
lc = rd(f"{RR}/large_coordinates/summary.tsv").set_index("engine"); NOTE["large_coordinates"] = lc.reset_index().to_dict("records"); u_ = MEM["dali"]["ids_with_unexplained_length"]; dl = lc.loc["DaliLite"]
if dl.pairs_changed: rows.append(dict(engine="DaliLite v5, 26 files with coordinates >= 1000", artifact="rows of dali_results.tsv that involve these files", label="FAIL", evidence=f"right files, wrong reading: DaliLite misreads coordinates that touch the next column; {len(u_)} domains lose residues on import; moving the files towards the origin changes {int(dl.pairs_changed)} of {int(dl.pairs)} directed hard pairs; replaced in dali_results_corrected.tsv, which the paper uses", indexed_entries_on_record="26", ids_in_output="", rows="", repeated_pairs="", multi_model_names="", legacy_only_ids="", lengths_checked="", length_mismatches=len(u_), ids_whose_length_separates_old_from_corrected="", rerun="reruns/large_coordinates/summary.tsv", recall_at_0p5_recomputed="", recall_in_table=""))
pd.DataFrame(rows).to_csv(f"{A}/provenance_table.tsv", sep="\t", index=False)

# ---------- 6 leaks: Suite B, Suite H and the paper's tables
LK = []; add = lambda item, ok, detail: (LK.append(dict(item=item, result="pass" if need(ok, item) else "FAIL", detail=str(detail))), print(item, ok, detail, flush=True))
for i_ in LB: add(*i_)
sc = set(os.listdir(f"{W}/data/scope/dom")); L2 = LEN["b2fix"]; T2 = TAB["b2fix"]; bigl = rd(f"{H1}/bigdb/chains.tsv", dtype=str); src = bigl.source.map(os.path.basename); inb = src.str[:-4].isin(L2) & src.str.endswith(".pdb")
add("Suite H enlarged database", inb.sum() == 1708 and src[inb].nunique() == 1708 and (bigl.residues[inb].astype(int).values == src[inb].str[:-4].map(L2).values).all() and set(src[~inb]) <= sc, f"{len(bigl)} chains: {int(inb.sum())} corrected B2 domains, {int((~inb).sum())} SCOPe40 chains from {src[~inb].nunique()} files")
tm = rd(f"{H1}/two_members.tsv"); tm["d"] = tm.file.str[:-4]; tm["h"] = tm.d.map(T2.h_id); cnt = tm.groupby(["r", "h"]).size(); fam = tm.assign(f=tm.d.map(T2.f_id)).groupby(["r", "h"]).f.nunique(); ok2 = all(set(name(vi(f"{H1}/two_r{r}.tsv").q)) <= set(tm.d[tm.r == r]) for r in range(1, 21))
add("Suite H two-member databases", tm.d.isin(L2).all() and cnt.max() == 2 and (fam == cnt).all() and ok2, f"20 databases, {tm.groupby('r').size().min()} to {tm.groupby('r').size().max()} domains, at most {cnt.max()} per H-group, always from different F-groups")
c = pd.read_csv(f"{H1}/candidates.txt", sep="\t", header=None, usecols=[0, 1], dtype=str); add("Suite H candidate list", (set(name(c[0])) | set(name(c[1]))) <= set(L2), f"{len(c)} candidate pairs")
s = pd.read_csv(f"{H1}/scope_tm.m8", sep="\t", header=None, dtype=str); add("SCOPe40 similarity search", set(name(s[0])) <= set(L2) and {i + ".pdb" for i in name(s[1])} | sc >= sc, f"{s[0].nunique()} corrected queries")
fa = {}
for p in glob.glob(f"{H1}/seq/**/*.fa*", recursive=True):
    if os.path.getsize(p) < 5e6: fa[os.path.basename(p)] = collections.OrderedDict((r.split("\n", 1)[0].split()[0], r.split("\n", 1)[1].replace("\n", "")) for r in txt(p).split(">")[1:])
for f in ("mm", "mmprof"): s = pd.read_csv(f"{H1}/seq/{f}.m8", sep="\t", header=None, dtype=str); add(f"sequence search {f}", (set(name(s[0])) | set(name(s[1]))) <= set(L2), f"{len(s)} rows" + "".join(f"; {k}: {len(v)} sequences, all equal to the corrected table: {dict(v) == T2.seq.to_dict()}" for k, v in fa.items()))
ind = rd(f"{W}/data/b2fix/final/indep_domains.tsv", dtype=str); add("independent subset", set(ind.domain_id) == set(L2) - set(LEN["bfix"]), f"{len(ind)} domains = corrected B2 minus corrected B")
# scripts that built results_recut must not read an old domain set, score file or index
legacy = re.compile(r"(?:data/suiteB2?/(?:dom\b|final|suiteB_domains|domains_all|dom\.fa)|results/(?:suiteB2|suiteB|suiteH|gtalign|early_\w+)\b(?!_)|db/suiteB2?_via)")
for f in [f"{N9}/runner.sh", f"{N9}/after_gtalign/run_suiteH_b2fix.py", f"{N9}/after_gtalign/run_suiteH_seq_b2fix.sh", f"{N9}/after_gtalign/run_suiteH_rest.sh", *sorted(glob.glob(f"{N9}/paper_tables/*.py")), f"{N9}/paper_tables/run.sh", f"{P}/scripts/make_figures.py", f"{P}/scripts/check_draft_numbers.py"]:
    code = "\n".join(l for l in txt(f).split("\n") if not l.lstrip().startswith("#")); hit = [x for x in sorted(set(legacy.findall(code)))]
    if f.endswith("runner.sh"): hit = [x for x in hit if x not in ("data/suiteB2/dom", "results/gtalign")]  # only inside the sed that replaces them, followed by a check that aborts if they remain
    add(f"paths in {os.path.relpath(f, P)}", not hit, hit or "no old domain set, score file or index")
same, diff = [], []
for f in sorted(glob.glob(f"{P}/results_recut/**/*", recursive=True)):
    if os.path.isfile(f):
        r = os.path.relpath(f, f"{P}/results_recut"); o = f"{P}/results/{r}"
        if os.path.exists(o): (same if open(f, "rb").read() == open(o, "rb").read() else diff).append(r)
dep = [r for r in same if r.split("/")[0] in ("suiteB", "suiteB2", "suiteB2_indep", "suiteH", "gtalign", "suiteB_strata")]; add("tables built from B or B2 that are still identical to the old ones", not dep, dep or f"none ({len(diff)} tables changed, {len(same)} copied unchanged from suites that do not use B2)")
d1 = json.load(open(f"{P}/results_recut/suiteD1/suiteD1_calibrated.json"))["thresholds"]; b1 = rd(f"{P}/results_recut/suiteB/suiteB2_summary.tsv"); b1 = b1[(b1.set == "all") & (b1.alpha == .01) & ~b1.cov50.astype(bool)].set_index("tool").thr
add("Suite D1 cut-offs come from the corrected Suite B", all(abs(d1[a] - b1[b]) < 6e-4 for a, b in (("via exhaustive z", "via aligner (Z)"), ("Foldseek bits", "Foldseek (bits)"), ("DaliLite Z", "DaliLite (Z)"), ("US-align TM (longer)", "US-align (TM, longer)"))), d1)
e3 = rd(f"{P}/results_recut/suiteE/e3_reversed_pairs.tsv"); e3 = e3[e3.cut == "suiteB 0.5% FPR"].groupby("tool").value.first(); b5 = rd(f"{P}/results_recut/suiteB/suiteB2_summary.tsv"); b5 = b5[(b5.set == "all") & (b5.alpha == .005) & ~b5.cov50.astype(bool)].set_index("tool").thr
add("Suite E cut-offs come from the corrected Suite B", all(abs(e3[a] - b5[b]) < 6e-4 for a, b in (("via-align", "via aligner (Z)"), ("Foldseek", "Foldseek (bits)"), ("DaliLite", "DaliLite (Z)"), ("US-align", "US-align (TM, longer)"))), e3.to_dict())
pd.DataFrame(LK).to_csv(f"{A}/leak_checks.tsv", sep="\t", index=False)
try: E = [os.path.relpath(p, P) for p in glob.glob(f"{P}/results/confirmation/e4_*")]
except OSError: E = []
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
out = dict(run="b2_provenance_audit_r1", date=dt.datetime.now().isoformat(timespec="minutes"), scope="corrected Suite B2 (1,708 domains) and what the paper derives from it", labels=dict(collections.Counter(r["label"] for r in rows)), checks_failed=BAD,
    hash_note="Hashes below identify this audit's own files. They were computed today and are not used as evidence of what any engine read.", inputs=IN, membership=MEM, records=NOTE, files={f: sha(f"{A}/{f}") for f in sorted(os.listdir(A)) if os.path.isfile(f"{A}/{f}") and f != "manifest.json"} | {f"reruns/{f}": sha(f"{RR}/{f}") for f in sorted(os.listdir(RR)) if os.path.isfile(f"{RR}/{f}")})
json.dump(out, open(f"{A}/manifest.json", "w"), indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)); print("\nlabels", out["labels"], "| failed checks", BAD); sys.exit(bool(BAD))
