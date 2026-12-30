"""Recall of via-align search when residue names are shuffled but coordinates are untouched, corrected B2 set (exploratory).
The first computation of the original script on its own, unchanged; the rest of that script compared other tools and is not used in the paper.
Reads the outputs of run.sh for the four versions made by make.py, and the full-file run of the data record. Writes why_via.csv, shipped as results_v1/controls/shuffled_names_corrected.csv."""
from common import *
W=R+"why/"; T=[t for t in("true","perm","rand","ala") if os.path.exists(W+t+"/ok")]
V={"VIA search full files":viaS(O+"/via_native20.tsv")}|{"VIA search "+t:viaS(W+t+"/via.tsv") for t in T}
stats(V,"VIA search true").to_csv("why_via.csv",index=False,float_format="%.5f")
