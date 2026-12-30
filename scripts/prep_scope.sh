#!/usr/bin/env bash
# Flatten SCOPe40 2.08 domain files, make labels table, build via-align and foldseek DBs (timed).
set -euo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
S="$W/data/scope"; D="$S/dom"; mkdir -p "$D"
if [ "$(ls "$D" | wc -l)" -lt 15000 ]; then
  find "$S/pdbstyle-2.08" -name '*.ent' -exec ln -sf {} "$D/" \;
fi
ls "$D" | wc -l
# labels: sid -> sccs (class.fold.superfamily.family)
python -I - "$S" <<'EOF'
import sys, os, re
S = sys.argv[1]
ids = {f[:-4] for f in os.listdir(os.path.join(S, "dom"))}
out = open(os.path.join(S, "labels.tsv"), "w"); out.write("sid\tsccs\tclass\tfold\tsuperfamily\tfamily\n")
n = 0
for l in open(os.path.join(S, "dir.cla.scope.2.08-stable.txt")):
    if l.startswith("#"): continue
    p = l.split("\t")
    if p[0] in ids:
        c = p[3].split(".")
        out.write(f"{p[0]}\t{p[3]}\t{c[0]}\t{'.'.join(c[:2])}\t{'.'.join(c[:3])}\t{p[3]}\n"); n += 1
print("labelled", n)
EOF
mkdir -p "$W/db"
if [ ! -d "$W/db/scope40_via" ]; then
  /usr/bin/time -v via-align createdb "$D" "$W/db/scope40_via" 2> "$P/logs/createdb_via.time" || cat "$P/logs/createdb_via.time"
fi
if [ ! -f "$W/db/scope40_fs" ]; then
  /usr/bin/time -v foldseek createdb "$D" "$W/db/scope40_fs" 2> "$P/logs/createdb_fs.time" >/dev/null
fi
grep -E "Elapsed|User time|System time|Maximum resident" "$P/logs/createdb_via.time" "$P/logs/createdb_fs.time"
head -3 "$W/db/scope40_via/chains.tsv"; wc -l "$W/db/scope40_via/chains.tsv"
