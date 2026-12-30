"""Build pre-cutoff protein FASTA (all chains of entries NOT released after cutoff) from pdb_seqres.txt.gz."""
import gzip, sys
seqres, post, out = sys.argv[1:4]
postset = {l.split("\t")[0] for l in open(post)}
seen = set(); n = tot = 0
with gzip.open(seqres, "rt") as f, open(out, "w") as o:
    hdr = None
    for line in f:
        if line.startswith(">"):
            hdr = line[1:].split()
        else:
            tot += 1
            pdb = hdr[0].split("_")[0]
            if hdr[1] != "mol:protein" or pdb in postset: continue
            s = line.strip()
            if len(s) < 20 or s in seen: continue
            seen.add(s); n += 1
            o.write(f">{hdr[0]}\n{s}\n")
print("total chains", tot, "unique pre-cutoff protein seqs written", n)
