#!/usr/bin/env bash
# HISTORICAL, DO NOT USE FOR NEW SETS. It made the first version of B2 (1,494 domains) and calls the extractor that read ECOD ranges by the wrong numbering.
# The published set (1,708 domains) follows analysis/corrected_holdout/rebuild_domains.sh; see DATA_SOURCES.md. Runs only with HISTORICAL=1.
# Suite B2, first version: the Suite B pipeline with the cut-off at the date of the developers' ECOD snapshot (develop291, 2024-04-12) instead of 2025-12-31.
set -euo pipefail
[ "${HISTORICAL:-}" = 1 ] || { echo "historical script: use analysis/corrected_holdout/rebuild_domains.sh, or set HISTORICAL=1 to repeat the first version"; exit 1; }; export HISTORICAL
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
export PATH="$HOME/micromamba/envs/suiteb/bin:$PATH"   # mmseqs2 and gemmi, as for Suite B
S="$P/scripts/suiteB"; N="$W/data/suiteB2"; O="$W/data/suiteB"; mkdir -p "$N"; cd "$N"
if [ ! -s post_entries.tsv ]; then sed 's/CUTOFF = "2025-12-31"/CUTOFF = "2024-04-12"/' "$S/01_post_cutoff_entries.py" > 01.py; python -I 01.py post_entries.tsv; fi
[ -s cand1.tsv ] || python -I "$S/02_ecod_filter.py" "$O/ecod.v296.F99.domains.txt" post_entries.tsv cand1.tsv
[ -s precut.fa ] || python -I "$S/03_precutoff_db.py" "$O/pdb_seqres.txt.gz" post_entries.tsv precut.fa
[ -s cand_novel.tsv ] || python -I "$P/scripts/suiteB2/prefilter.py" cand1.tsv "$O/pdb_seqres.txt.gz" precut.fa cand_novel.tsv
mkdir -p cif; for p in $(cut -f5 cand_novel.tsv | tail -n +2 | sort -u); do [ -e cif/$p.cif.gz ] || { [ -s "$O/cif/$p.cif.gz" ] && ln -s "$O/cif/$p.cif.gz" cif/; } || true; done
if [ ! -s extracted.tsv ]; then
  pids=(); for k in 0 1 2; do python -I "$S/04_extract_domains.py" cand_novel.tsv . extracted_$k.tsv $k 3 > step4_$k.log 2>&1 & pids+=($!); done
  for p in "${pids[@]}"; do wait "$p"; done; cat step4_?.log
  awk 'FNR>1||NR==1' extracted_0.tsv extracted_1.tsv extracted_2.tsv > extracted.tsv
fi
# same filters as Suite B; only its hard-coded row counts and input name differ
sed -e 's/"cand1.tsv"/"cand_novel.tsv"/' -e 's/"ecod_rows_in_post_cutoff_entries": 10454/"ecod_rows_in_post_cutoff_entries": 30353/' -e 's/"single_chain_single_segment"/"after_seqres_prefilter"/' "$S/05_homology_cluster.py" > 05.py
python -I 05.py "$N"; python -I "$S/06_finalize.py" "$N" "$P/data/suiteB2"; cp stats.json post_entries.tsv "$P/data/suiteB2/"
