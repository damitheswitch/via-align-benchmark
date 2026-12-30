#!/bin/bash
# downloads the target entries (public mmCIF files of the PDB); safe to repeat
O=$HOME/vabench/data/nvk_r1; mkdir -p $O/cif; cd $O
$HOME/micromamba/envs/vabench/bin/python -I -c 'import csv,sys; print(*sorted({r["pdb"].lower() for r in csv.DictReader(open("target_candidates.tsv"),delimiter="\t")}),sep="\n")' > entries.txt
one(){ f=cif/$1.cif.gz; [ -s $f ] && gzip -t $f 2>/dev/null && return; for k in 1 2 3; do curl -fsS -m 90 -o $f.t https://files.rcsb.org/download/${1^^}.cif.gz && gzip -t $f.t && mv $f.t $f && return; sleep 2; done; rm -f $f.t; echo "missing $1"; }; export -f one
nice xargs -a entries.txt -P 8 -I{} bash -c 'one {}'; echo "entries $(wc -l < entries.txt) files $(ls cif/*.cif.gz | wc -l) size $(du -sh cif | cut -f1)"
