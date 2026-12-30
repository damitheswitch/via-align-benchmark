#!/usr/bin/env bash
# Suite A-sub + timing: NQ SCOPe40 queries vs the full SCOPe40 DB, every tool, run ALONE (idle machine).
# Usage: run_suiteAsub.sh NQ [tools...]   tools: via via_exh fs fs_exh us dali (default: all)
set -uo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
NQ=${1:-100}; shift || true
TOOLS=${*:-"via via_exh fs fs_exh us dali"}
O="$W/results/suiteAsub"; mkdir -p "$O/q" "$P/results/suiteAsub"
DOM="$W/data/scope/dom"; DB="$W/db/scope40_via"; NT=$(nproc)
# stratified query sample: classes a-d proportional, fixed seed
if [ ! -s "$O/queries.txt" ]; then
  python -I - "$W/data/scope/labels.tsv" "$NQ" "$O/queries.txt" "$DB/chains.tsv" <<'EOF'
import sys, pandas as pd
lab = pd.read_csv(sys.argv[1], sep="\t"); n = int(sys.argv[2])
ok = set(pd.read_csv(sys.argv[4], sep="\t", dtype=str).name.str.replace(r"_[A-Za-z0-9]+$", "", regex=True))
lab = lab[lab["class"].isin(list("abcd")) & lab.sid.isin(ok)]
fam_n = lab.groupby("superfamily").sid.transform("size")
lab = lab[fam_n >= 2]  # need at least one homolog
s = lab.groupby("class", group_keys=False).apply(lambda g: g.sample(round(n * len(g) / len(lab)), random_state=1))
s.sid.head(n).to_csv(sys.argv[3], index=False, header=False)
EOF
fi
while read s; do ln -sf "$(readlink -f "$DOM/$s.ent")" "$O/q/$s.ent"; done < "$O/queries.txt"
ls "$O/q" | wc -l
TM() { local name=$1; shift; /usr/bin/time -v "$@" 2> "$O/$name.time" > "$O/$name.stdout"; grep -E "Elapsed|User time|System time|Maximum res" "$O/$name.time" | sed "s/^/$name /"; }

for t in $TOOLS; do case $t in
  via)     TM via via-align search "$O/q" "$DB" "$O/via.tsv" ;;
  via_exh) TM via_exh via-align search "$O/q" "$DB" "$O/via_exh.tsv" --exhaustive --min-z off ;;
  fs)      TM fs foldseek easy-search "$O/q" "$W/db/scope40_fs" "$O/fs.m8" "$O/fs_tmp" -e 10 --max-seqs 2000 \
             --format-output query,target,evalue,bits,alntmscore,prob ;;
  fs_exh)  TM fs_exh foldseek easy-search "$O/q" "$W/db/scope40_fs" "$O/fs_exh.m8" "$O/fs_tmp2" --exhaustive-search 1 -e 10 \
             --format-output query,target,evalue,bits,alntmscore,prob ;;
  us)      ls "$DOM" > "$O/us_list.txt"
           TM us bash -c "cat '$O/queries.txt' | xargs -P $NT -I{} sh -c 'USalign $O/q/{}.ent -dir2 $DOM/ $O/us_list.txt -outfmt 2 > $O/us_{}.out 2>/dev/null'"
           cat "$O"/us_d*.out | grep -v '^#' > "$O/us.tsv"; rm -f "$O"/us_d*.out ;;
  dali)    awk '{print $1".ent"}' "$O/queries.txt" > "$O/dq.txt"
           # pairs: every query vs every DB domain (wrapper groups by query, one dali.pl --db run each)
           python -I -c "
import os,sys
q=[l.strip() for l in open('$O/dq.txt')]; d=sorted(os.listdir('$DOM'))
with open('$O/dali_pairs.tsv','w') as f:
    for a in q:
        for b in d: f.write(a+'\t'+b+'\n')"
           TM dali bash "$P/scripts/dali_pairs.sh" "$DOM" "$O/dali_pairs.tsv" "$O/dali" "$NT" ;;
esac; done
cp "$O"/*.time "$O/queries.txt" "$P/results/suiteAsub/" 2>/dev/null
echo done
