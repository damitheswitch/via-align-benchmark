#!/usr/bin/env bash
# Controlled reruns for the B2 provenance audit. Reads ~/vabench/data/b2fix/dom (corrected B2), writes only to a temp folder and to ./reruns.
# Same options as analysis/corrected_holdout/runner.sh and scripts/run_gtalign.sh. Low priority, 6 threads. A finished step is not repeated.
# Queries are fixed by rule, not by result: changed.txt = domains whose file differs between the old and the corrected cut (sorted by md5 of the name), so a run on old files would not match.
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; set -uo pipefail
A="$P/results/confirmation/b2_provenance_audit_r1"; O="$A/reruns"; D="$W/data/b2fix/dom"; OLD="$W/data/suiteB2/dom"; T=$(mktemp -d /tmp/b2aud.XXXX); trap 'rm -rf "$T"' EXIT; NT=6; renice -n 19 $$ >/dev/null
for f in "$OLD"/*.pdb; do b=${f##*/}; [ -e "$D/$b" ] && ! cmp -s "$f" "$D/$b" && echo "$(echo -n "$b" | md5sum | cut -c1-32) $b"; done | sort | cut -d' ' -f2 > "$O/changed.txt"
q() { mkdir -p "$T/q$1"; head -$1 "$O/changed.txt" | while read -r f; do cp "$D/$f" "$T/q$1/"; done; echo "$T/q$1"; }
job() { local n=$1; shift; [ -e "$O/$n.ok" ] && return; local t0=$SECONDS; "$@" > "$T/$n.log" 2>&1 && { touch "$O/$n.ok"; echo "$(date +%T) $n ok $((SECONDS-t0)) s"; } || { echo "$(date +%T) $n FAILED"; tail -5 "$T/$n.log"; }; }
FMT="query,target,evalue,bits,alntmscore,prob,alnlen,qlen,tlen"
fs() { local n=$1 k=$2; shift 2; foldseek easy-search "$(q $k)" "$D" "$T/$n.m8" "$T/tmp_$n" "$@" --threads $NT && grep -A12 '^createdb' "$T/$n.log" | grep -E '^createdb|Ignore|Too short' | cut -c1-120 > "$O/$n.createdb.txt"; gzip -c "$T/$n.m8" > "$O/$n.m8.gz"; }
va() { via-align "$@"; [ $? -le 1 ]; }
via() { va createdb "$D" "$T/viadb" && { for f in VERSION atoms backbone chains.tsv dssp front index; do cmp -s "$T/viadb/$f" "$W/db/b2fix_via/$f" && echo "$f identical" || echo "$f DIFFERENT"; done; } > "$O/via_index_compare.txt" && va allvsall "$T/viadb" "$T/ava.tsv" -t $NT && { cmp "$T/ava.tsv" "$W/results/b2fix/via_allvsall.tsv" && echo "all-vs-all search table byte-identical to via_allvsall.tsv" || echo "all-vs-all search table DIFFERENT"; } > "$O/via_search_compare.txt" && va search "$(q 20)" "$T/viadb" "$T/ve.tsv" --exhaustive --min-z off -t $NT && gzip -c "$T/ve.tsv" > "$O/via_exh.tsv.gz"; }
reseekj() { reseek -convert "$D/" -bca "$T/r.bca" -threads $NT && reseek -convert "$T/r.bca" -cal "$T/r_new.cal" && reseek -convert "$W/results/b2fix/reseek.bca" -cal "$T/r_old.cal" && python -I - "$T/r_new.cal" "$T/r_old.cal" > "$O/reseek_index_compare.txt" <<'E2'
import sys
def rd(p):
    d={}
    for r in open(p).read().split(">")[1:]: h,b=r.split("\n",1); assert h not in d,h; d[h]=b
    return d
a,b=map(rd,sys.argv[1:]); print("entries rebuilt",len(a),"entries in stored index",len(b),"same names",set(a)==set(b),"entries with different residues or CA coordinates",sum(a[k]!=b.get(k) for k in a)); print("names",*sorted(b)[:3])
E2
  reseek -convert "$(q 40)/" -bca "$T/rq.bca" && reseek -search "$T/rq.bca" -db "$T/r.bca" -output "$T/r.tsv" -columns query+target+evalue+aq+qlo+qhi+ql+tlo+thi+tl -evalue 1e9 -verysensitive -threads $NT && gzip -c "$T/r.tsv" > "$O/reseek.tsv.gz"; }
us() { ls "$D" > "$T/list"; head -4 "$O/changed.txt" | xargs -P 4 -I{} sh -c "USalign '$D/{}' -dir2 '$D/' '$T/list' -outfmt 2 > '$T/us_{}'" && cat "$T"/us_* | grep -v '^#' | gzip > "$O/us.tsv.gz"; }
dali() { head -4 "$O/changed.txt" > "$T/dq"; ls "$D" | awk 'NR==FNR{q[$1];next}{t[++n]=$1} END{for(a in q) for(i=1;i<=n;i++) if(a!=t[i]) print a"\t"t[i]}' "$T/dq" - > "$T/dp"; bash "$P/scripts/dali_pairs.sh" "$D" "$T/dp" "$T/dali" $NT && ! grep -q "NA$" "$T/dali/id_map.tsv" && gzip -c "$T/dali/dali_results.tsv" > "$O/dali.tsv.gz"; }
gt() { export LD_LIBRARY_PATH="$CONDA_PREFIX/lib" OMP_WAIT_POLICY=passive GOMP_SPINCOUNT=0; local s=$1 b=$2 x="--speed=1 --pre-score=0"; [ $s = def ] && x="--speed=9 --pre-score=0.4"; local k; for k in 1 2 3; do rm -rf "$T/g$s"; mkdir -p "$T/g$s"
  timeout $3 ~/src/gtalign_mp --qrs="$W/results/gt_b2fix/batch/$b" --rfs="$D" -o "$T/g$s" $x -s 0 --mol=0 --outfmt=1 --dev-min-length=3 --dev-mem=4000 --cpu-threads=6 --cpu-threads-reading=1 --nhits=5000 --nalns=1 && break; done; python -I "$P/scripts/gtalign_parse.py" summary "$T/g$s" "$T/g$s.tsv" && gzip -c "$T/g$s.tsv" > "$O/gtalign_${s}_$b.tsv.gz"; }
job via via; job fs_exh fs fs_exh 40 --exhaustive-search 1 -e inf --format-output "$FMT"; job fs_iter fs fs_iter 40 --num-iterations 3 -e 10 --max-seqs 2000 --format-output "$FMT"
job reseek reseekj; job lol fs lol 12 --exhaustive-search 1 -e inf --alignment-type 3 --format-output query,target,evalue,bits,qtmscore,ttmscore,lddt,alnlen,qlen,tlen
job fs_tm fs fs_tm 6 --exhaustive-search 1 -e inf --alignment-type 1 --format-output "$FMT"; job gtdef gt def b07 600; job us us; job dali dali; job gtmain gt main b07 3000; echo DONE
