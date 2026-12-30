"""RCSB GraphQL helper: fetch per-entry polymer entity info, cached to json."""
import requests, json, os, sys
GQL="https://data.rcsb.org/graphql"
Q="""query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id struct{title} rcsb_primary_citation{title pdbx_database_id_DOI}
 rcsb_accession_info{initial_release_date}
 exptl{method}
 polymer_entities{entity_poly{rcsb_entity_polymer_type pdbx_seq_one_letter_code_can rcsb_sample_sequence_length}
  rcsb_polymer_entity{pdbx_description}
  rcsb_entity_source_organism{ncbi_scientific_name}
  rcsb_polymer_entity_container_identifiers{entity_id auth_asym_ids asym_ids reference_sequence_identifiers{database_name database_accession}}
  rcsb_cluster_membership{cluster_id identity}}}}"""
def fetch(ids, cache):
    c=json.load(open(cache)) if os.path.exists(cache) else {}
    need=[i for i in sorted(set(x.upper() for x in ids)) if i not in c]
    for k in range(0,len(need),50):
        b=need[k:k+50]
        r=requests.post(GQL,json={"query":Q,"variables":{"ids":b}},timeout=120)
        r.raise_for_status()
        js=r.json()
        if 'errors' in js and not js.get('data'): print(js['errors'][:1]); continue
        got=set()
        for e in js['data']['entries'] or []:
            if e: c[e['rcsb_id']]=e; got.add(e['rcsb_id'])
        for i in b:
            if i not in got: c[i]=None
        json.dump(c,open(cache,'w'))
    return c
def chain_info(entry, chain):
    """return dict for the polymer entity containing auth chain, or None"""
    if not entry: return None
    pes=entry['polymer_entities'] or []
    sel=[pe for pe in pes if chain in (pe['rcsb_polymer_entity_container_identifiers']['auth_asym_ids'] or [])]
    for pe in sel:
        ci=pe['rcsb_polymer_entity_container_identifiers']
        if True:
            ep=pe['entity_poly']
            refs=[r['database_accession'] for r in (ci['reference_sequence_identifiers'] or []) if r['database_name']=='UniProt']
            cl=[m['cluster_id'] for m in (pe['rcsb_cluster_membership'] or []) if m['identity']==30]
            return dict(type=ep['rcsb_entity_polymer_type'],seq=ep['pdbx_seq_one_letter_code_can'],len=ep['rcsb_sample_sequence_length'],
              desc=pe['rcsb_polymer_entity']['pdbx_description'],org=';'.join(str(o['ncbi_scientific_name']) for o in (pe['rcsb_entity_source_organism'] or [])),
              uniprot=refs,cl30=cl[0] if cl else None,title=entry['struct']['title'],cit=(entry.get('rcsb_primary_citation') or {}),method=';'.join(x['method'] for x in entry['exptl']))
    return None

import requests as _rq
def uniprot_entries(acc, rows=300):
    URL="https://search.rcsb.org/rcsbsearch/v2/query"
    q={"query":{"type":"group","logical_operator":"and","nodes":[
      {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":acc}},
      {"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name","operator":"exact_match","value":"UniProt"}}]},
      "return_type":"entry","request_options":{"paginate":{"start":0,"rows":rows}}}
    r=_rq.post(URL,json=q,timeout=60)
    if r.status_code!=200: return []
    return [x['identifier'] for x in r.json()['result_set']]

def cp_test(a,b,k=5,minblock=15):
    """a = putative CP sequence, b = parent. Returns (is_cp, info). exact k-mer anchors, one wrap required."""
    idx={}
    for i in range(len(b)-k+1):
        idx.setdefault(b[i:i+k],[]).append(i)
    anchors=[]
    for i in range(len(a)-k+1):
        p=idx.get(a[i:i+k])
        if p and len(p)==1: anchors.append((i,p[0]))
    if len(anchors)<20: return False,dict(n=len(anchors))
    # split into monotone blocks (allow small indel jitter)
    blocks=[[anchors[0]]]
    for x in anchors[1:]:
        if x[1]>=blocks[-1][-1][1]-2 and x[1]-blocks[-1][-1][1]<60: blocks[-1].append(x)
        else: blocks.append([x])
    blocks=[bl for bl in blocks if len(bl)>=minblock-k+1]
    if len(blocks)==2 and blocks[1][0][1]<blocks[0][0][1]:
        return True,dict(n=len(anchors),cut_in_parent=blocks[1][0][1],b1=(blocks[0][0][1],blocks[0][-1][1]),b2=(blocks[1][0][1],blocks[1][-1][1]),cov=len(anchors)/max(1,len(a)))
    return False,dict(n=len(anchors),nblocks=len(blocks))
