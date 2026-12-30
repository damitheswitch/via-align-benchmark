"""Counts same-family pairs that share only the unassigned family number '.0'. Usage: python -I easy_pairs.py DOMAINS.tsv OUT.tsv"""
import sys, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t", dtype=str); k = d.f_id.value_counts(); u = k[k.index.str.endswith(".0")]; f = lambda v: int((v * (v - 1) // 2).sum()); hid = d.f_id.str.split(".").str[:2].str.join(".").value_counts()
o = pd.DataFrame([dict(domains=len(d), unassigned_domains=int(u.sum()), easy_pairs=f(k), both_unassigned=f(u), hard_pairs=f(hid) - f(k))]); o.to_csv(sys.argv[2], sep="\t", index=False); print(o.to_string(index=False))
