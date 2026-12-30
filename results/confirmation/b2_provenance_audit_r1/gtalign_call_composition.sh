#!/usr/bin/env bash
# Repeats the GTalign call-composition test of 2026-12-24 (step9 README, "600 pairs"), whose table was not kept. Same seeded choice, options and four parallel calls.
# 4 queries x 150 targets; then the same pairs again, with 12 more queries, or with 50 more targets in the call. All domains are identical in the old and corrected sets.
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; set -uo pipefail; O="$P/results/confirmation/b2_provenance_audit_r1/reruns"
T=$(mktemp -d /tmp/gtctx.XXXX); trap 'rm -rf "$T"' EXIT; export LD_LIBRARY_PATH="$CONDA_PREFIX/lib" OMP_WAIT_POLICY=passive GOMP_SPINCOUNT=0; D=$W/data/suiteB2/dom; N=$W/data/b2fix/dom; mkdir $T/{q1,q2,db1,db2}
ls $N | while read f; do cmp -s $N/$f $D/$f && echo $f; done > $T/same; shuf --random-source=<(yes 5) $T/same > $T/s
head -4 $T/s | while read f; do cp $N/$f $T/q1/; cp $N/$f $T/q2/; done; sed -n 5,16p $T/s | while read f; do cp $N/$f $T/q2/; done
sed -n 20,169p $T/s | while read f; do cp $N/$f $T/db1/; cp $N/$f $T/db2/; done; sed -n 170,219p $T/s | while read f; do cp $N/$f $T/db2/; done
# GTalign sometimes freezes (no CPU use); a call that passes 150 s is started again, as in scripts/run_gtalign.sh
r() { local k; for k in 1 2 3 4; do rm -rf $T/o_$3; mkdir $T/o_$3; timeout 150 nice -n 19 ~/src/gtalign_mp --qrs=$T/$1 --rfs=$T/$2 -o $T/o_$3 --speed=1 --pre-score=0 -s 0 --mol=0 --outfmt=1 --dev-min-length=3 --dev-mem=4000 --cpu-threads=6 --cpu-threads-reading=1 --nhits=5000 --nalns=1 > $T/$3.log 2>&1 && break; echo "$3 try $k stopped"; done; python -I "$P/scripts/gtalign_parse.py" summary $T/o_$3 $T/$3.tsv; }
r q1 db1 base & r q1 db1 repeat & wait; r q2 db1 more_queries & r q1 db2 more_targets & wait
python -I - $T "$O" "$W" <<'PY'
import sys,glob,pandas as pd,numpy as np
T,O,W=sys.argv[1:]; L=lambda p:pd.read_csv(p,sep="\t").set_index(["query","target"]); b=L(f"{T}/base.tsv"); R=[]; K=[b[["tm_query","tm_target"]].add_suffix("_base")]
def row(n,x,y,what):
    j=x.join(y,how="inner",rsuffix="_n"); e=(j.tm_query-j.tm_query_n).abs(); R.append(dict(test=n,pairs=len(j),share_changed=round((e>1e-6).mean(),4),median_change_all=round(e.median(),4),median_change_if_changed=round(e[e>1e-6].median(),4) if (e>1e-6).any() else 0,p95_change=round(e.quantile(.95),4),largest_change=round(e.max(),4),note=what))
for k,w in (("repeat","identical call"),("more_queries","12 more queries"),("more_targets","50 more targets")): x=L(f"{T}/{k}.tsv"); row(k,b,x,w); K.append(x[["tm_query","tm_target"]].add_suffix("_"+k))
t=pd.DataFrame(R); t.to_csv(O+"/gtalign_call_composition.tsv",sep="\t",index=False); pd.concat(K,axis=1,join="inner").to_csv(O+"/gtalign_call_composition_pairs.tsv.gz",sep="\t"); print(t.to_string(index=False))
PY
