#!/usr/bin/env bash
# Reruns every tool on the recut sets. Needs no internet. Safe to start again at any time: finished work is kept, half-finished work is redone.
# Each step: skipped if its output passes its check; otherwise up to 3 tries with a time limit; if it still fails the others go on and it is tried once more at the end.
# Commands are those of scripts/run_suiteB.sh, run_suiteB_extra.sh, suiteB2/run.sh, step2_native, step5_lolalign and run_gtalign.sh; only folders differ.
# Usage: runner.sh "b2fix bfix"      Exit: 0 all done, 2 some step failed, 75 already running
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; set -uo pipefail
export H="$P/analysis/corrected_holdout" NIGHTRUN_B2FIX=1 NT=$(nproc) MIN_GB=${MIN_GB:-4}; SELF="$H/runner.sh"
FMT="query,target,evalue,bits,alntmscore,prob,alnlen,qlen,tlen"
# only these set names are accepted, and every path is built from them under $HOME/vabench, so no delete can reach anything else
setn() { case "$1" in b2fix|bfix|mini|mini[1-3]) ;; *) echo "unknown set $1"; exit 64;; esac; S=$1; D="$HOME/vabench/data/$S/dom"; O="$HOME/vabench/results/$S"; G="$HOME/vabench/results/gt_$S"; DB="$HOME/vabench/db/${S}_via"; TAB="$HOME/vabench/data/$S/final/suiteB_domains.tsv"; mkdir -p "$O"; N=0; [ -s "$O/list.txt" ] && N=$(wc -l < "$O/list.txt"); export S D O DB N; }
rows() { [ -s "$1" ] && [ "$(wc -l < "$1")" "$2" "$3" ]; }
# ---- steps: do_X makes the output, ck_X says whether it is complete
do_setup() { rm -rf "${D:?}"; mkdir -p "$D"; cp "${D%/dom}/final/domains/"*.pdb "$D/" && ls "$D" > "$O/list.txt"; }
ck_setup() { [ -s "$O/list.txt" ] && [ "$(ls "$D" | wc -l)" = "$(($(wc -l < "$TAB")-1))" ] && [ "$(ls "$D")" = "$(cat "$O/list.txt")" ]; }
va() { via-align "$@"; [ $? -le 1 ]; }   # via-align returns 1 on some normal runs
do_via() { rm -rf "${DB:?}"; rm -f "${O:?}"/via_*.tsv; va createdb "$D" "$DB" && va allvsall "$DB" "$O/via_allvsall.tsv" && va search "$DB" "$DB" "$O/via_exh.tsv" --exhaustive --min-z off && va search "$DB" "$DB" "$O/via_native20.tsv" --min-score -20 -t 4; }
ck_via() { rows "$O/via_exh.tsv" = $((N*N+1)) && rows "$O/via_allvsall.tsv" -ge $N && rows "$O/via_native20.tsv" -ge $N; }
fs() { rm -rf "${O:?}/tmp_$1"; rm -f "${O:?}/$1.m8"; foldseek easy-search "$D" "$D" "$O/$1.m8" "$O/tmp_$1" "${@:2}" --format-output "$FMT" && rm -rf "${O:?}/tmp_$1"; }
do_fsexh() { fs fs_exh --exhaustive-search 1 -e inf; };  ck_fsexh() { rows "$O/fs_exh.m8" = $((N*N)); }
do_fsiter() { fs fs_iter --num-iterations 3 -e 10 --max-seqs 2000; };  ck_fsiter() { rows "$O/fs_iter.m8" -ge $N; }
do_fstm() { fs fs_tm --exhaustive-search 1 -e inf --alignment-type 1; };  ck_fstm() { rows "$O/fs_tm.m8" = $((N*N)); }
do_reseek() { rm -f "${O:?}"/reseek.*; reseek -convert "$D/" -bca "$O/reseek.bca" && reseek -search "$O/reseek.bca" -db "$O/reseek.bca" -output "$O/reseek.tsv" -columns query+target+evalue+aq+qlo+qhi+ql+tlo+thi+tl -evalue 1e9 -verysensitive -threads "$NT"; }
ck_reseek() { rows "$O/reseek.tsv" -ge $((N*N*98/100)); }
do_lol() { mkdir -p "$O/lol"; local F=query,target,evalue,bits,qtmscore,ttmscore,lddt,alnlen,qlen,tlen i n q p; mapfile -t A < "$O/list.txt"
  for ((i=0;i<N;i+=100)); do n=$(printf %02d $((i/100))); p="$O/lol/$n.m8"; q="$O/q_$n"; rm -rf "${O:?}/q_$n" "${O:?}/tmp_$n"; mkdir -p "$q"; for f in "${A[@]:i:100}"; do ln -s "$D/$f" "$q/$f"; done
    rows "$p" = $(( $(ls "$q" | wc -l)*N )) || { foldseek easy-search "$q" "$D" "$p.t" "$O/tmp_$n" --exhaustive-search 1 -e inf --alignment-type 3 --threads "$NT" --format-output $F -v 1; mv "$p.t" "$p"; }; rm -rf "${O:?}/q_$n" "${O:?}/tmp_$n"; done; }
ck_lol() { [ "$(cat "$O"/lol/*.m8 2>/dev/null | wc -l)" = $((N*N)) ]; }
us1() { local o="$O/us/$1.out"; [ -s "$o" ] && [ "$(grep -vc '^#' "$o")" = "$N" ] && return 0; USalign "$D/$1" -dir2 "$D/" "$O/list.txt" -outfmt 2 > "$O/us/$1.tmp" 2>/dev/null && mv "$O/us/$1.tmp" "$o"; }; export -f us1
do_us() { mkdir -p "$O/us"; xargs -a "$O/list.txt" -P "$NT" -I{} bash -c 'us1 "{}"'; find "$O/us" -name '*.out' -exec cat {} + | grep -v '^#' > "$O/us.tmp"; mv "$O/us.tmp" "$O/us.tsv"; }
ck_us() { rows "$O/us.tsv" = $((N*N)); }
do_dali() { mkdir -p "$O/dali"; rm -f "${O:?}"/dali/q.???; split -l 40 -d -a 3 "$O/list.txt" "$O/dali/q."; local q c t k bad=0
  for q in "$O"/dali/q.???; do k=${q##*.}; c="$O/dali/c$k"; [ -e "$c/OK" ] && continue
    for t in 1 2 3; do rm -rf "${O:?}/dali/c${k:?}"; awk 'NR==FNR{q[$1];next}{t[++n]=$1} END{for(a in q) for(i=1;i<=n;i++) if(a!=t[i]) print a"\t"t[i]}' "$q" "$O/list.txt" > "$c.pairs"
      timeout -k 30 3600 bash "$P/scripts/dali_pairs.sh" "$D" "$c.pairs" "$c" "$NT" > "$c.log" 2>&1
      # a query DaliLite crashed on would look like "no similarity found": count those as a failed try
      if rows "$c/dali_results.tsv" = $(($(wc -l < "$c.pairs")+1)) && ! grep -q "DALI_FAIL\|IMPORT_FAIL" "$c.log"; then rm -rf "${O:?}/dali/c${k:?}/DAT" "${O:?}/dali/c${k:?}/work" "${O:?}/dali/c${k:?}/q"; touch "$c/OK"; break; fi; echo "dali c$k try $t incomplete"; done
    [ -e "$c/OK" ] || bad=1; echo "$(ls "$O"/dali/c*/OK 2>/dev/null | wc -l) of $(ls "$O"/dali/q.* | wc -l) DaliLite pieces" > "$O/progress"; done
  [ $bad = 0 ] && awk 'FNR>1||NR==1' "$O"/dali/c???/dali_results.tsv > "$O/dali/r.tmp" && mv "$O/dali/r.tmp" "$O/dali/dali_results.tsv"; }
ck_dali() { rows "$O/dali/dali_results.tsv" = $((N*(N-1)+1)); }
gt() { local s=$1 K=100 b f; [ "$N" -lt 1000 ] && K=10; mkdir -p "$G"; [ -e "$G/batch_ok" ] || rm -rf "${G:?}/batch"
  for b in "$G"/batch/*; do f="$G/part/${s}_${b##*/}.tsv"; [ -s "$f" ] && ! gtok "$s" "$f" "$(ls "$b" | wc -l)" && rm -f "$f"; done
  sed -e "s#D=\"\$W/data/suiteB2/dom\" O=\"\$W/results/gtalign\"#D=\"$D\" O=\"$G\"#" -e "s#NR%100#NR%$K#; s#batch/b99#batch/b$(printf %02d $((K-1)))#" "$P/scripts/run_gtalign.sh" > "$G/run.sh"; grep -q "O=\"$G\"" "$G/run.sh" && ! grep -q 'suiteB2/dom"' "$G/run.sh" || { echo "path change failed"; return 1; }
  bash "$G/run.sh" b2 "$s" && touch "$G/batch_ok"; }
gtok() { if [ "$1" = main ]; then rows "$2" = $(($3*N+1)); else rows "$2" -gt "$3"; fi; }
ckgt() { local b n=0; for b in "$G"/batch/*; do gtok "$1" "$G/part/$1_${b##*/}.tsv" "$(ls "$b" 2>/dev/null | wc -l)" || return 1; n=$((n+1)); done; [ $n -ge 10 ] && [ "$(ls "$G"/batch/* | grep -c pdb$)" = "$N" ]; }
do_gtmain() { gt main; }; ck_gtmain() { ckgt main; };  do_gtdef() { gt def; }; ck_gtdef() { ckgt def; }
do_table() { python -I "$P/scripts/analyze_suiteB2.py" "$TAB" "$O" "$H/results_$S" && touch "$O/table_ok"; };  ck_table() { [ -e "$O/table_ok" ] && [ -s "$H/results_$S/suiteB2_summary.tsv" ]; }
if [ "${1:-}" = --do ]; then setn "$2"; "do_$3"; exit; fi
# ---- control
SETS=${1:-"b2fix bfix"}; TAG=${SETS// /_}; LOG="$H/log_$TAG.txt"; ST="$H/STATUS_$TAG.txt"; exec 9>"$W/night_$TAG.lock"; flock -n 9 || { echo "already running"; exit 75; }
say() { echo "$(date '+%m-%d %H:%M:%S') $*" >> "$LOG"; }
# leftovers of an earlier start that was killed: only processes carrying this run's own marker
for p in /proc/[0-9]*; do i=${p#/proc/}; [ "$i" != $$ ] && [ "$i" != $BASHPID ] && [ "$i" != "$PPID" ] && { tr '\0' '\n' < $p/environ; } 2>/dev/null | grep -qx "NIGHTTAG=$TAG" && kill -9 "$i" 2>/dev/null && say "stopped leftover process $i"; done; export NIGHTTAG=$TAG
free() { df -BG --output=avail /mnt/c | tail -1 | tr -dc 0-9; }
declare -A R; show() { local k; { echo "Updated $(date '+%Y-%m-%d %H:%M'). C: has $(free) GB free. $1"; for k in "${ORDER[@]}"; do echo "  ${R[$k]:-waiting}  $k"; done; } > "$ST.t"; mv "$ST.t" "$ST"; }
step() { local s=$1 x=$2 lim=$3 t k="$1/$2"; setn "$s"; # "finished cleanly" marker AND a passing check: a row count alone cannot tell a cut-off file from a whole one for some tools
  [ -e "$O/ok_$x" ] && "ck_$x" 2>/dev/null && { [ "${R[$k]:-}" ] || say "$k already complete"; R[$k]="done   "; return 0; }
  for t in $TRIES; do while [ "$(free)" -lt "$MIN_GB" ]; do say "paused: only $(free) GB free"; show "PAUSED: less than $MIN_GB GB free. It goes on by itself when space is freed."; sleep ${PAUSE:-300}; done
    R[$k]="running"; show "Running $k, try $t."; say "$k try $t start"; rm -f "${O:?}/ok_$x"; local t0=$SECONDS rc=99
    if [ "${FAIL:-}" != "$k:$t" ] && [ "${FAIL:-}" != "$k:all" ]; then timeout -k 60 "$lim" nice -n 5 bash "$SELF" --do "$s" "$x" > "$O/log_$x.txt" 2>&1 9>&-; rc=$?; fi
    setn "$s"; if [ $rc = 0 ] && "ck_$x" 2>/dev/null; then touch "$O/ok_$x"; R[$k]="done   "; say "$k done in $((SECONDS-t0)) s"; show ""; return 0; fi
    say "$k try $t failed (code $rc): $(tail -c 200 "$O/log_$x.txt" 2>/dev/null | tr '\n' ' ')"; sleep ${WAIT:-20}; done; R[$k]="FAILED "; show ""; return 1; }
PLAN=(); for x in setup:600 via:3600 fsexh:3600 fsiter:3600 lol:10800 reseek:3600 fstm:14400 us:21600 dali:64800 table:3600 gtmain:86400 gtdef:28800; do for s in $SETS; do PLAN+=("$s $x"); done; done
ORDER=(); for a in "${PLAN[@]}"; do a=${a%:*}; ORDER+=("${a/ //}"); done; say "START $TAG"
( while kill -0 $$ 2>/dev/null; do date +%s > "$H/heartbeat_$TAG"; sleep 60; done ) 9>&- &
HB=$!; trap 'kill $HB 2>/dev/null' EXIT
for TRIES in "1 2 3" "4"; do bad=0; for a in "${PLAN[@]}"; do read -r s y <<< "$a"; step "$s" "${y%:*}" "${y#*:}" || bad=1; done; [ $bad = 0 ] && break; say "pass finished with failures"; done
if [ $bad = 0 ]; then say "ALL DONE"; show "ALL DONE."; exit 0; else say "FINISHED WITH FAILURES"; show "FINISHED, but the steps marked FAILED did not work after 4 tries."; exit 2; fi
