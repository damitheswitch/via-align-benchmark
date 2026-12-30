#!/usr/bin/env bash
# Is a rebuilt domain set the published one? Usage: bash compare_with_release.sh B2|B FINAL_FOLDER   (holds suiteB_domains.tsv and domains/)
# Compares the number of domains, the domain table byte by byte (SHA-256) and the SHA-256 of every domain file. Exit 1 at any difference: then do not use the rebuilt set as B2 or B.
set -euo pipefail
R="$(cd "$(dirname "$0")/../.." && pwd)"; case "${1:-}" in B2) W=1708 ;; B) W=442 ;; *) echo "first argument must be B2 or B"; exit 1 ;; esac
F="$(cd "$2" && pwd)"; bad=0; no() { echo "DIFFERENT: $*"; bad=1; }
n=$(($(wc -l < "$F/suiteB_domains.tsv") - 1)); f=$(find -L "$F/domains" -name '*.pdb' | wc -l)
[ "$n" = "$W" ] || no "$n domains in the table, $W published"; [ "$f" = "$W" ] || no "$f domain files, $W published"
[ "$(sha256sum < "$F/suiteB_domains.tsv")" = "$(sha256sum < "$R/data/suite$1_domains.tsv")" ] || { no "domain table"; diff <(cut -f1 "$R/data/suite$1_domains.tsv" | sort) <(cut -f1 "$F/suiteB_domains.tsv" | sort) | sed -n '1,20p' || true; }
(cd "$F/domains" && sha256sum -c --quiet "$R/data/suite$1_domains.sha256") || no "domain files"
[ "$bad" = 0 ] && echo "suite $1: $n domains, table and files equal the released checksums"; exit "$bad"
