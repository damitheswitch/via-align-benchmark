#!/usr/bin/env bash
# dali_pairs.sh - run DaliLite v5 on a list of PDB-file pairs.
#
# Usage: dali_pairs.sh PDB_DIR PAIRS_TSV OUT_DIR [NCPU]
#   PDB_DIR    directory holding PDB-format files (names as used in PAIRS_TSV, relative to PDB_DIR)
#   PAIRS_TSV  two tab-separated columns: file1<TAB>file2   (lines starting with # ignored)
#   OUT_DIR    results dir. Produces:
#                dali_results.tsv   file1 file2 z rmsd lali nres1 nres2 pid  (NA if DALI reports no hit, Z<2)
#                id_map.tsv         file -> 4-char DALI id + chain (e.g. file.pdb  a000  a000A)
#                timing.txt         wall / user / sys seconds (import and compare stages + total)
#                DAT/               imported structures;  work/ per-query raw DALI output
#   NCPU       parallel processes (default: nproc)
#
# Only the FIRST chain of each file is used (DALI imports every chain; chain A / first chain kept).
# Query-grouped: for each distinct file1, one dali.pl --query/--db --oneway run against all its file2 targets.
# Env overrides: DALI_HOME (default ~/src/DaliLite.v5), DALI_ENV (default ~/micromamba/envs/dali)
set -uo pipefail
[ $# -ge 3 ] || { sed -n 2,16p "$0"; exit 1; }
PDB_DIR=$(readlink -f "$1"); PAIRS=$(readlink -f "$2"); OUT=$(mkdir -p "$3" && readlink -f "$3"); NCPU=${4:-$(nproc)}
DALI_HOME=${DALI_HOME:-$HOME/src/DaliLite.v5}
DALI_ENV=${DALI_ENV:-$HOME/micromamba/envs/dali}
export PATH="$DALI_ENV/bin:$PATH" LD_LIBRARY_PATH="$DALI_ENV/lib:${LD_LIBRARY_PATH:-}"
B=$DALI_HOME/bin
mkdir -p "$OUT/DAT" "$OUT/work"
DAT=$OUT/DAT/
TIMEFORMAT='%R %U %S'
T0=$( { time : ; } 2>&1 ) # warm-up, ignore

# ---- 1. id map: file -> 4-char id (a000, a001, ... ; letter + 3 base-36 digits), chain assigned after import
grep -v '^#' "$PAIRS" | tr -d '\r' | awk -F'\t' 'NF>=2{print $1; print $2}' | awk '!s[$0]++' > "$OUT/files.txt"
awk 'BEGIN{d="0123456789abcdefghijklmnopqrstuvwxyz"}
 {n=NR-1; a=int(n/1296); r=n%1296; b=int(r/36); c=r%36;
  printf "%s\t%s%s%s%s\n",$0,"x",substr(d,a+1,1),substr(d,b+1,1),substr(d,c+1,1)}' "$OUT/files.txt" > "$OUT/id_map.base.tsv"
NF=$(wc -l < "$OUT/files.txt")
echo "[dali_pairs] $NF structures, NCPU=$NCPU" >&2

# DaliLite misreads coordinates that fill their 8-character column: stop rather than score them
BIG=$(cd "$PDB_DIR" && tr '\n' '\0' < "$OUT/files.txt" | LC_ALL=C xargs -0 grep -lE '^(ATOM  |HETATM).{24}(.{8}){0,2}(-[0-9]{4}|[0-9]{4})[.][0-9]{3}' | head -5)
[ -z "$BIG" ] || { echo "COORDINATES_TOO_LARGE (>= 1000 A), move these files towards the origin first: $BIG" >&2; exit 4; }

# ---- 2. import (each in own cwd because import.pl writes lock/puu files to cwd)
imp() { f=$1; id=$2; w=$OUT/work/imp_$id; mkdir -p "$w"; cd "$w" || exit 1
  src="$PDB_DIR/$f"; case "$f" in /*) src=$f;; esac
  "$B/import.pl" --pdbfile "$src" --pdbid "$id" --dat "$DAT" > import.log 2>&1 || echo "IMPORT_FAIL $f" >&2; }
export -f imp; export B DAT OUT PDB_DIR
T_IMP=$( { time xargs -a "$OUT/id_map.base.tsv" -d '\n' -P "$NCPU" -I{} bash -c 'IFS=$'"'"'\t'"'"' read -r f id <<< "{}"; imp "$f" "$id"' ; } 2>&1 | tail -1 )

# first chain of each id = first dat file alphabetically? use import order: puu/units record; fall back to sorted
: > "$OUT/id_map.tsv"
while IFS=$'\t' read -r f id; do
  ch=$(grep -h -o -m1 "^>>>> ${id}[A-Za-z0-9]" "$OUT/work/imp_$id/import.log" 2>/dev/null | head -1)
  c=$(ls "$DAT" | sed -n "s/^${id}\(.\)\.dat$/\1/p" | head -1)
  if [ -z "$c" ]; then printf '%s\t%s\tNA\n' "$f" "$id" >> "$OUT/id_map.tsv"; else printf '%s\t%s\t%s%s\n' "$f" "$id" "$id" "$c" >> "$OUT/id_map.tsv"; fi
done < "$OUT/id_map.base.tsv"

# ---- 3. group pairs by query, one dali.pl run per query
rm -rf "$OUT/q"; mkdir -p "$OUT/q"
grep -v '^#' "$PAIRS" | tr -d '\r' | awk -F'\t' -v M="$OUT/id_map.tsv" '
 BEGIN{while((getline l < M)>0){split(l,a,"\t"); cd[a[1]]=a[3]}}
 NF>=2 && cd[$1]!="NA" && cd[$2]!="NA" && cd[$1]!="" && cd[$2]!="" {print cd[$1]"\t"cd[$2]}' > "$OUT/cd_pairs.tsv"
cut -f1 "$OUT/cd_pairs.tsv" | sort -u > "$OUT/queries.txt"
while read -r q; do awk -F'\t' -v q="$q" '$1==q{print $2}' "$OUT/cd_pairs.tsv" | sort -u > "$OUT/q/$q.db"; echo "$q" > "$OUT/q/$q.query"; done < "$OUT/queries.txt"

runq() { q=$1; w=$OUT/work/$q; mkdir -p "$w"; cd "$w" || exit 1
  "$B/dali.pl" --query "$OUT/q/$q.query" --db "$OUT/q/$q.db" --dat1 "$DAT" --dat2 "$DAT" --oneway --outfmt summary --title "$q" > dali.log 2>&1 || echo "DALI_FAIL $q" >&2; }
export -f runq
T_CMP=$( { time xargs -a "$OUT/queries.txt" -P "$NCPU" -I{} bash -c 'runq {}' ; } 2>&1 | tail -1 )

# ---- 4. collect: parse "   1:  1ash-A 17.4  1.9  138   147   15   desc"
: > "$OUT/hits.tsv"
while read -r q; do
  f="$OUT/work/$q/$q.txt"; [ -f "$f" ] || continue
  # query length from DAT header
  nq=$(head -1 "$DAT$q.dat" | awk '{print $3}')
  awk -v q="$q" -v nq="$nq" '/^# Structural/{exit}  # only the summary table; later sections use the same line numbers
    /^ *[0-9]+: +[0-9a-z]+-[A-Za-z0-9]+ /{
      split($2,a,"-"); t=a[1] a[2]; z=$3; r=$4; l=$5; n=$6; p=$7
      if(z ~ /^[0-9]+[.][0-9][0-9]+[.][0-9]$/){k=index(z,"."); r=substr(z,k+2); z=substr(z,1,k+1); l=$4; n=$5; p=$6}  # RMSD >= 100 is printed without a space after Z
      if(z !~ /^[0-9]+[.][0-9]$/ || r !~ /^[0-9]+[.][0-9]$/ || l !~ /^[0-9]+$/ || n !~ /^[0-9]+$/){print "PARSE_FAIL " q ": " $0 > "/dev/stderr"; exit 3}
      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", q, t, z, r, l, nq, n, p}' "$f" >> "$OUT/hits.tsv" || exit 3
done < "$OUT/queries.txt"

printf 'file1\tfile2\tz\trmsd\tlali\tnres1\tnres2\tpid\n' > "$OUT/dali_results.tsv"
grep -v '^#' "$PAIRS" | tr -d '\r' | awk -F'\t' -v M="$OUT/id_map.tsv" -v H="$OUT/hits.tsv" '
 BEGIN{while((getline l < M)>0){split(l,a,"\t"); cd[a[1]]=a[3]}
       while((getline l < H)>0){split(l,h,"\t"); k=h[1] "|" h[2]; hit[k]=h[3]"\t"h[4]"\t"h[5]"\t"h[6]"\t"h[7]"\t"h[8]}}
 NF>=2 {k=cd[$1] "|" cd[$2]; if(k in hit) print $1"\t"$2"\t"hit[k]; else print $1"\t"$2"\tNA\tNA\tNA\tNA\tNA\tNA"}' >> "$OUT/dali_results.tsv"

{ echo "import_wall_user_sys_s  $T_IMP"; echo "compare_wall_user_sys_s $T_CMP"; echo "ncpu $NCPU queries $(wc -l < "$OUT/queries.txt") pairs $(grep -vc '^#' "$PAIRS")"; } | tee "$OUT/timing.txt" >&2
echo "[dali_pairs] wrote $OUT/dali_results.tsv" >&2
