#!/usr/bin/env bash
# Suite A data: SCOPe 2.08 ASTRAL 40% subset (pdb-style domain files) + classification.
set -euo pipefail
W="$HOME/vabench/data/scope"; mkdir -p "$W"; cd "$W"
base=https://scop.berkeley.edu/downloads
[ -f dir.cla.scope.2.08-stable.txt ] || curl -fL --retry 3 -o dir.cla.scope.2.08-stable.txt $base/parse/dir.cla.scope.2.08-stable.txt
[ -f astral-40.fa ] || curl -fL --retry 3 -o astral-40.fa "$base/scopeseq-2.08/astral-scopedom-seqres-gd-sel-gs-bib-40-2.08.fa"
if [ ! -f pdbstyle-40.tgz ]; then
  curl -fL --retry 3 -o pdbstyle-40.tgz $base/pdbstyle/pdbstyle-sel-gs-bib-40-2.08.tgz
fi
[ -d pdbstyle-2.08 ] || tar -xzf pdbstyle-40.tgz
grep -c '^>' astral-40.fa
find . -name '*.ent' | wc -l
du -sh .
