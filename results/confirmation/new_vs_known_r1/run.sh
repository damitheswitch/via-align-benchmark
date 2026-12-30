#!/bin/bash
# Usage: run.sh QUERY_DIR TARGET_DIR OUT STEP [THREADS]   steps: via fs lol us. A finished step is not repeated; every output is checked for its number of rows.
set -uo pipefail; export PATH=$HOME/micromamba/envs/vabench/bin:$PATH; Q=$1; D=$2; O=$3; S=$4; T=${5:-4}; mkdir -p $O; NQ=$(ls $Q | wc -l); NT=$(ls $D | wc -l); N=$((NQ*NT)); F=query,target,evalue,bits
full(){ [ -s "$1" ] && [ "$(wc -l < "$1")" = "$2" ]; }; va(){ nice -n 10 via-align "$@"; [ $? -le 1 ]; }; t0=$SECONDS
case $S in
via) [ -s $O/via.tsv ] || { rm -rf $O/dbq $O/dbt; va createdb $Q $O/dbq && va createdb $D $O/dbt && va search $O/dbq $O/dbt $O/via.t --min-score -20 -t $T && mv $O/via.t $O/via.tsv; }
     full $O/exh.tsv $((N+1)) || { va search $O/dbq $O/dbt $O/exh.t --exhaustive --min-z off -t $T; full $O/exh.t $((N+1)) && mv $O/exh.t $O/exh.tsv; } ; full $O/exh.tsv $((N+1)) || { echo "FAILED exh"; exit 1; };;
fs) full $O/fs.m8 $N || { nice -n 10 foldseek easy-search $Q $D $O/fs.t $O/tmp_fs --exhaustive-search 1 -e inf --threads $T -v 1 --format-output $F; full $O/fs.t $N && mv $O/fs.t $O/fs.m8; }; rm -rf $O/tmp_fs; full $O/fs.m8 $N || { echo "FAILED fs"; exit 1; };;
lol) full $O/lol.m8 $N || { nice -n 10 foldseek easy-search $Q $D $O/lol.t $O/tmp_lol --exhaustive-search 1 -e inf --alignment-type 3 --lolalign-multidomain 1 --threads $T -v 1 --format-output $F; full $O/lol.t $N && mv $O/lol.t $O/lol.m8; }; rm -rf $O/tmp_lol; full $O/lol.m8 $N || { echo "FAILED lol"; exit 1; };;
us) mkdir -p $O/us; ls $D > $O/t.list; export Q D O NT; one(){ o=$O/us/$1.out; [ -s $o ] && [ $(wc -l < $o) = $NT ] && return; USalign $Q/$1 -dir2 $D/ $O/t.list -outfmt 2 2>/dev/null | grep -v '^#' | cut -f1-4 > $o.$$; [ $(wc -l < $o.$$) = $NT ] && mv $o.$$ $o; }; export -f one; ls $Q | ${ORDER:-cat} | nice -n 10 xargs -P $T -I{} bash -c 'one {}'; [ -n "${PART:-}" ] && exit 0; cat $O/us/*.out > $O/us.t; full $O/us.t $N && mv $O/us.t $O/us.tsv || { echo "FAILED us"; exit 1; };;
esac; echo "$S done, $NQ x $NT = $N pairs, $((SECONDS-t0)) s"
