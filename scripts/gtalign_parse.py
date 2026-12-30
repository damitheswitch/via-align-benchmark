"""Turn GTalign JSON output into tables. Usage: gtalign_parse.py summary DIR OUT | aln DIR OUT"""
import glob, json, os, re, sys
mode, d, out = sys.argv[1:4]; nm = lambda s: re.sub(r"\.(pdb|ent)( .*)?$", "", s.split("/")[-1])
rows = []
if mode == "summary":
    for f in sorted(glob.glob(d + "/*.json")):
        j = json.load(open(f))["gtalign_search"]; q = nm(j["query"]["description"])
        for e in j["search_summary"]:
            e = e["summary_entry"]; rows.append((q, nm(e["description"]), e["tmscore_query"], e["tmscore_refn"], e["n_aligned"], e["rmsd"], j["query"]["length"], e["refn_length"]))
    head = "query target tm_query tm_target aligned rmsd qlen tlen"
else:
    for f in sorted(glob.glob(d + "/*/*.json")):
        j = json.load(open(f))["gtalign_search"]; q = nm(j["query"]["description"])
        for h in j.get("search_results") or []:
            h = h["hit_record"]; a = h["alignment"]; i, k = a["query_from"] - 1, a["refn_from"] - 1; b = []
            for x, y in zip(a["query_aln"], a["refrn_aln"]):
                i += x != "-"; k += y != "-"
                if x != "-" and y != "-":
                    if b and b[-1][0] + b[-1][2] == i and b[-1][1] + b[-1][2] == k: b[-1][2] += 1
                    else: b.append([i, k, 1])
            assert i == a["query_to"] and k == a["refn_to"], f
            rows.append((q, nm(h["reference_description"]), a["tmscore_query"], a["tmscore_refn"], sum(z[2] for z in b), ",".join(f"{p}-{r}:{n}" for p, r, n in b), h["query_length"], h["reference_length"]))
    head = "query target tm1 tm2 aligned blocks qlen tlen"
if not rows: sys.exit("no rows: " + d)
with open(out + ".part", "w") as f:
    f.write("\t".join(head.split()) + "\n"); f.writelines("\t".join(map(str, r)) + "\n" for r in rows)
os.replace(out + ".part", out); print(os.path.basename(out), len(rows))