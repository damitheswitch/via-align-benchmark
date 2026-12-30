import requests, json
URL="https://search.rcsb.org/rcsbsearch/v2/query"
ids=set()
for term in ["circularly permuted","circular permutation","circularly permutated","circular permutant","circularly permuted variant"]:
    q={"query":{"type":"group","logical_operator":"and","nodes":[
        {"type":"terminal","service":"full_text","parameters":{"value":term}},
        {"type":"terminal","service":"text","parameters":{"attribute":"entity_poly.rcsb_entity_polymer_type","operator":"exact_match","value":"Protein"}}]},
       "return_type":"entry","request_options":{"paginate":{"start":0,"rows":1000}}}
    r=requests.post(URL,json=q,timeout=60); 
    if r.status_code==200:
        js=r.json(); s={x['identifier'] for x in js['result_set']}; print(term,js['total_count']); ids|=s
    else: print(term,r.status_code)
json.dump(sorted(ids),open('../data/raw_sources/cp_text_hits.json','w')); print(len(ids))
