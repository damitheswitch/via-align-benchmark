import json,re,pandas as pd
from rcsb_fetch import *
cp_ids="1AJK 1AJO 1CPM 1ALQ 1BD7 1FW8 1G2B 1TUC 1TUD 1PWT 1P5C 2O4W 1SWF 4GD9 4GDA 1UN2 2JGS 3ICV 3ICW 3KML 3LB9 3P28 3RWA 3ZZP 4AMH 4ET0 4ZM9 4RNU 4RNX 5SYD 5YT7 5Z25 5ZYO 6AHW 6UGK 6VIN 7M6U 9HIJ 9HIK 9HKG 6I69 5UBL 6NLU 8GW2 9G3H 6XT6 6OFK 6OFO 4ZF3 5F9G 8UQQ 1MVE 3DA7 1T9H".split()
cache='../data/raw_sources/rcsb_cache_cphits.json'
c=fetch(cp_ids,cache)
res=[]
for cid in cp_ids:
    e=c[cid]
    # CP chain: entity whose description or any matching uniprot; choose first protein entity with uniprot
    best=None
    for pe in e['polymer_entities']:
        ci=pe['rcsb_polymer_entity_container_identifiers']
        refs=[r['database_accession'] for r in (ci['reference_sequence_identifiers'] or []) if r['database_name']=='UniProt']
        if pe['entity_poly']['rcsb_entity_polymer_type']=='Protein' and refs:
            best=(ci['auth_asym_ids'][0],refs[0],pe['entity_poly']['pdbx_seq_one_letter_code_can']); break
    if not best: print(cid,'no uniprot'); continue
    ch,acc,seq=best
    cands=[x for x in uniprot_entries(acc) if x!=cid]
    cc=fetch(cands[:150],'../data/raw_sources/rcsb_cache_parents.json')
    hits=[]
    for pid in cands[:150]:
        pe_=cc.get(pid)
        if not pe_: continue
        if re.search(r'permut',pe_['struct']['title'],re.I): continue
        for pe in pe_['polymer_entities']:
            ci=pe['rcsb_polymer_entity_container_identifiers']
            refs=[r['database_accession'] for r in (ci['reference_sequence_identifiers'] or []) if r['database_name']=='UniProt']
            if acc in refs and pe['entity_poly']['rcsb_entity_polymer_type']=='Protein':
                ok,info=cp_test(seq,pe['entity_poly']['pdbx_seq_one_letter_code_can'])
                if ok: hits.append((info['cov'],-len(pe_['polymer_entities']),pid,ci['auth_asym_ids'][0],info,pe['entity_poly']['rcsb_sample_sequence_length']))
    hits.sort(key=lambda h:(h[0],h[1]),reverse=True)
    if hits:
        h=hits[0]; res.append(dict(cp=cid,cpch=ch,parent=h[2],pch=h[3],acc=acc,cov=round(h[0],2),cut=h[4]['cut_in_parent'],lcp=len(seq),lpar=h[5],title=e['struct']['title'][:80],doi=(e.get('rcsb_primary_citation') or {}).get('pdbx_database_id_DOI'),nhits=len(hits)))
        print(cid,'->',h[2],h[3],round(h[0],2),h[4]['cut_in_parent'])
    else: print(cid,'no parent passing',acc,len(cands))
pd.DataFrame(res).to_csv('eng_candidates.csv',index=False)
