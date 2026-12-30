#!/usr/bin/env bash
# Suite H2: sequence-only baselines on the recut B2 (copy of scripts/run_suiteH_seq.sh, only paths differ). mm: plain MMseqs2, every pair. mmprof: profiles built from pre-cut-off PDB sequences (3 rounds), then searched against B2.
set -euo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; export PATH="$HOME/micromamba/envs/suiteb/bin:$PATH"
O="$W/results/suiteH_b2fix/seq"; mkdir -p "$O"; cd "$O"; F="query,target,evalue,bits,alnlen"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next}{print ">"$c["domain_id"]"\n"$c["seq"]}' "$W/data/b2fix/final/suiteB_domains.tsv" | tr -d '\r' > q.fa
[ -s mm.m8 ] || mmseqs easy-search q.fa q.fa mm.m8 tmp --prefilter-mode 2 -e 1000000 --max-seqs 2000 --threads 8 --format-output $F -v 1
if [ ! -s mmprof.m8 ]; then
  mmseqs createdb q.fa qdb -v 1; mmseqs createdb "$W/data/b2fix/precut.fa" pre -v 1
  mmseqs search qdb pre r tmp -s 7 --num-iterations 3 --e-profile 0.001 -e 0.001 --threads 8 -v 1; mmseqs result2profile qdb pre r prof --threads 8 -v 1
  mmseqs search prof qdb r2 tmp --prefilter-mode 2 -e 1000000 --max-seqs 2000 --threads 8 -v 1; mmseqs convertalis prof qdb r2 mmprof.m8 --format-output $F -v 1
fi
wc -l *.m8