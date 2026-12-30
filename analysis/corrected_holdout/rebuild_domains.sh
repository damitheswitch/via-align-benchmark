#!/usr/bin/env bash
# Current procedure for the two corrected domain sets. Domains are cut by SEQUENCE numbering with cut.py. It replaces scripts/suiteB2/build.sh, which is historical.
# This driver was written after the sets had been made, from the scripts that made them. It has not been run from start to end; the comparison in its last step decides whether a rebuilt set is the published one.
# Usage: bash analysis/corrected_holdout/rebuild_domains.sh B2|B INPUT_DIR NEW_WORK_FOLDER     (after scripts/setup_env.sh; needs internet)
# INPUT_DIR holds ecod.v296.F99.domains.txt (ECOD) and pdb_seqres.txt.gz (wwPDB). The PDB changes every week, so newer copies can give another set.
# Exit 0 only if the domain table, the number of domains and the checksum of every domain file equal the released ones.
set -euo pipefail
R="${BENCH_ROOT:?run: source scripts/env.sh}"; die() { echo "STOPPED: $*"; exit 1; }
case "${1:-}" in B2) CUT=2024-04-12 WANT=1708 ;; B) CUT=2025-12-31 WANT=442 ;; *) die "first argument must be B2 or B" ;; esac
SET=$1; I="$(cd "$2" && pwd)"; mkdir "$3"; N="$(cd "$3" && pwd)"; S="$R/scripts/suiteB"; C="$R/analysis/corrected_holdout"; cd "$N"
export PATH="$HOME/micromamba/envs/suiteb/bin:$PATH"   # mmseqs2 and gemmi
E="$I/ecod.v296.F99.domains.txt"; Q="$I/pdb_seqres.txt.gz"; [ -s "$E" ] && [ -s "$Q" ] || die "ECOD list or pdb_seqres.txt.gz missing in $I"
# 1. candidates: ECOD domains of entries released after the cut-off
sed "s/CUTOFF = \"2025-12-31\"/CUTOFF = \"$CUT\"/" "$S/01_post_cutoff_entries.py" > 01.py; python -I 01.py post_entries.tsv
python -I "$S/02_ecod_filter.py" "$E" post_entries.tsv cand1.tsv; python -I "$S/03_precutoff_db.py" "$Q" post_entries.tsv precut.fa; IN=cand1.tsv
if [ "$SET" = B2 ]; then python -I "$R/scripts/suiteB2/prefilter.py" cand1.tsv "$Q" precut.fa cand_novel.tsv; IN=cand_novel.tsv; fi
# 2. mmCIF files, then the cut by sequence numbering (column seqid_range)
mkdir cif; python -I -c 'import csv,sys; print(*sorted({r["pdb"] for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}), sep="\n")' "$IN" > entries.txt
while read -r p; do curl -fsSL --retry 4 -o "cif/$p.cif.gz" "https://files.rcsb.org/download/${p^^}.cif.gz" || { rm -f "cif/$p.cif.gz"; echo "no mmCIF: $p"; }; done < entries.txt
python -I "$C/cut.py" "$IN" "$Q" cif cut; cp cut/cut.tsv extracted.tsv; ln -s cut/pdb domains_all
# 3. length filter, 30% identity filter, clustering, tables
sed -e "s/\"cand1.tsv\"/\"$IN\"/" -e 's/"ecod_rows_in_post_cutoff_entries": 10454, //' "$S/05_homology_cluster.py" > 05.py; python -I 05.py "$N"; python -I "$S/06_finalize.py" "$N" "$N/final"
# 4. independent check of every CA atom, then the comparison with the released set
python -I "$C/verify.py" "$SET" final/suiteB_domains.tsv final/domains cif "$Q" "$E"
bash "$C/compare_with_release.sh" "$SET" final
