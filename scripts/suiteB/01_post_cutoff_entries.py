"""List PDB entries released after CUTOFF (RCSB search API v2) with release dates."""
import requests, json, sys
CUTOFF = "2025-12-31"
OUT = sys.argv[1]
q = {"query": {"type": "group", "logical_operator": "and", "nodes": [
  {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.initial_release_date", "operator": "greater", "value": CUTOFF + "T23:59:59Z"}},
  {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_protein", "operator": "greater", "value": 0}}]},
  "return_type": "entry", "request_options": {"return_all_hits": True}}
r = requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=q, timeout=120); r.raise_for_status()
ids = [x["identifier"] for x in r.json()["result_set"]]
print(len(ids), "entries")
dates = {}
for i in range(0, len(ids), 500):
    b = ids[i:i+500]
    gq = "query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_accession_info{initial_release_date} exptl{method}}}"
    g = requests.post("https://data.rcsb.org/graphql", json={"query": gq, "variables": {"ids": b}}, timeout=120); g.raise_for_status()
    for e in g.json()["data"]["entries"]:
        dates[e["rcsb_id"]] = (e["rcsb_accession_info"]["initial_release_date"][:10], ";".join(x["method"] for x in (e["exptl"] or [])))
with open(OUT, "w") as f:
    f.write("pdb\trelease_date\tmethod\n")
    for k, (d, m) in sorted(dates.items()): f.write(f"{k.lower()}\t{d}\t{m}\n")
print(min(d for d,_ in dates.values()), max(d for d,_ in dates.values()))
