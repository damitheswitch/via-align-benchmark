# cp_pairs.tsv - circular permutation (CP) benchmark pairs

Columns: pdb1 chain1 pdb2 chain2 cp_type(natural|engineered|control) family source_reference note.
Chains are author (auth_asym_id) chain IDs. Every pair was checked against RCSB (GraphQL data API,
data.rcsb.org): entry exists, both chains are polymer type Protein. 130 candidates -> 129 pass (1B5T/1K87 dropped: 1K87 not served by RCSB).
Totals: 47 natural CP, 45 engineered CP, 37 non-CP controls.

The note column starts with an evidence tier:
- tier=A: pair taken from a literature-curated benchmark.
  - RIPC "P" cases (Mayr et al. 2007, doi:10.1186/1472-6807-7-50; case table at https://pbwww.services.came.sbg.ac.at/?p=148). SCOP domain IDs were mapped to PDB/chain via SCOPe 2.08 (dir.des). Domain-level: residue ranges are in the note.
  - The 11-pair literature benchmark in the CIRPIN repository (scope40/benchmark/cp_benchmark_db.csv, doi:10.1073/pnas.2605178123), each with its own original reference in source_reference. Includes ConA/peanut lectin (3CNA/2PEL), swaposin/saposin (2GTG/1QDM), C2 topology I/II (1RSY/1QAS via RIPC), DNA methyltransferases, G proteins (1ZBD/1PUJ).
- tier=B (engineered): CP entries found by RCSB full-text search ("circularly permuted", "circular permutation") and curated by hand; the parent is a wild-type/near-WT entry with the same UniProt accession. CP-ness was verified computationally (scripts/rcsb_fetch.py cp_test): exact 5-mer anchors of the CP SEQRES vs the parent SEQRES must form exactly two monotone blocks with a wrap (block 2 precedes block 1 in the parent). source_reference is the RCSB entry URL plus the primary-citation DOI. Max 2 CP entries per UniProt.
- tier=C: pairs from CPDB (Lo et al., NAR 2009, doi:10.1093/nar/gkn679). The CPDB web server (cpdb.life.nthu.edu.tw / sarst.life.nthu.edu.tw/cpdb) returned HTTP 503 / unreachable, so the CPDB pair list was taken from a mirror in the CIRPIN GitHub repo (cpdb_comparison/.../CPDB_full_data_ark.csv: 4,169 pairs with TM-align and TM-align -cp scores and SCOPe classes). Filters used: both domains in the same SCOPe superfamily, chains >= 50 aa, TM-align -cp (min-normalised) >= 0.60, and gain over plain TM-align >= 0.10, at most 3 pairs per SCOPe family pair and 2 uses per PDB entry. Plus ConA/pea lectin 2CNA/2BQP, 2CNA/1G9F and beta-glucanase 1GBG/1AJK, 1GBG/1AJO. Natural vs engineered is inferred (same UniProt, or an entry titled "circularly permuted" -> engineered); tier C CP status rests on CPDB/CPSARST plus a TM-align -cp gain, not on independent literature checks.
- tier=control: 37 non-CP homolog pairs from the CIRPIN SCOPe40 "other homologous" set (insertion/extension/rewiring; tm_cp - tm <= 0), restricted to the same SCOPe superfamily. The label was derived with TM-align itself (not literature), so controls are biased toward pairs TM-align handles well. Sequence identity is about 24% (similar to natural CP pairs, ~27%); engineered CP pairs are higher (~61%) because they are same-gene variants.

Seq identity in the note is a global BLOSUM62 alignment over the shorter chain. It ignores permutation, so it understates identity for CP pairs.

Provenance files are in data/raw_sources (CPDB mirror, CIRPIN CSV/TSV, RCSB JSON caches, SCOPe 2.08 des file); code is in scripts (rcsb_fetch.py, build_eng.py, build_final.py, finalize.py).

Not included (could not be traced to a verifiable source pair): 1N69, 2LTN, 1DJX, DHFR CPs, transaldolase, streptavidin/avidin 1SWD/1AVD (excluded by brief; the CP streptavidin variants 1SWF/4GDA are included with parent 1I9H).
