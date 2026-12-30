# Third-party data

CC BY 4.0 covers only what this project made: its tables, raw tool outputs, pair and domain lists, figures and text. It does not cover the sources below. Files in the "not included" rows are neither here nor in the data record. `data/input_manifests/not_redistributed.tsv.gz` lists each of them with its ID at the source, its size and its SHA-256, and `scripts/verify_inputs.py` checks your copies.

| Source | Used for | Included? | Terms | How to get it |
|---|---|---|---|---|
| Protein Data Bank | B2 and B domains; most of D1 | B2 and B: yes, cut to ECOD ranges. D1: no | CC0 1.0 | B2 and B: "Rebuilding the B2 and B domains" below. D1: `scripts/build_suiteD.py` |
| ECOD v296 | Domain ranges and group numbers of our domains | Only the IDs, ranges and group names of our domains, as facts, with credit | CC BY 4.0, stated for ECOD under Data availability in doi:10.1093/nar/gkag1132, without naming versions | File ecod.v296.F99.domains.txt from the ECOD site (prodata.swmed.edu/ecod) |
| AlphaFold DB | Suites C and C2, queries of C3 | No | CC BY 4.0 | `scripts/build_suiteC.py`, `scripts/build_suiteC2.py`; UniProt accessions are in the manifest |
| SCOPe 2.08 (ASTRAL 40%) | Suites A, D2, E, F, targets of C3 | No, only SCOPe domain IDs | See scop.berkeley.edu | `scripts/fetch_scop.sh`, then `scripts/prep_scope.sh`, `scripts/build_suiteE.py`, `scripts/build_suiteC3.py` |
| MALIDUP, MALISAM | Suite G structures and manual alignments | No, only pair names and our scores | See the original papers | prodata.swmed.edu/malidup and prodata.swmed.edu/malisam, then `scripts/build_suiteG.py` |

## Rebuilding the B2 and B domains
You do not need this to check the paper: the cut domains are in the data record, and `data/suiteB2_domains.tsv` and `data/suiteB_domains.tsv` list them.

ECOD ranges are **sequence numbering** (`label_seq_id` in mmCIF), not author numbering. The published sets were cut with `analysis/corrected_holdout/cut.py`, which selects residues by sequence number and checks each file against the sequence. The steps around it are:

1. Candidates: `scripts/suiteB/01_post_cutoff_entries.py` (cut-off 2024-04-12 for B2, 2025-12-31 for B), `scripts/suiteB/02_ecod_filter.py`, `scripts/suiteB/03_precutoff_db.py`, and for B2 also `scripts/suiteB2/prefilter.py`.
2. Cut: `analysis/corrected_holdout/cut.py`, with the candidates, the PDB sequence file (pdb_seqres.txt.gz) and the mmCIF files.
3. Filters, clustering and tables: `scripts/suiteB/05_homology_cluster.py`, `scripts/suiteB/06_finalize.py`.
4. Independent check of every CA atom against the mmCIF files: `analysis/corrected_holdout/verify.py`.
5. Comparison with the released set: `analysis/corrected_holdout/compare_with_release.sh`.

`analysis/corrected_holdout/rebuild_domains.sh` runs all five. We wrote it afterwards from these scripts and have not run it from start to end.

**A rebuilt set counts as ours only if step 5 passes.** It requires all of these:

| Set | Domains | SHA-256 of the domain table | SHA-256 of each domain file |
|---|---|---|---|
| B2 | 1,708 | `c2f6929353cba706950bfefc65c76a75b461838558a4953624b656f5a6ae8019` | `data/suiteB2_domains.sha256` |
| B | 442 | `02f198e68e8a5521a8420a7dca1b4810cf4cbc0db86bc43f675be87db0d74c71` | `data/suiteB_domains.sha256` |

The PDB changes every week, so a rebuild from newer files can differ without an error on your side. If step 5 fails, use the released domains.

**Historical, do not use:** `scripts/suiteB/04_extract_domains.py` and `scripts/suiteB2/build.sh` made the first, wrongly cut sets (1,494 and 369 domains). They read the ranges as author numbering. They stop unless `HISTORICAL=1` is set.

Please cite: wwPDB and the PDB entries; ECOD, doi:10.1371/journal.pcbi.1003926 and doi:10.1093/nar/gkag1132; AlphaFold DB, doi:10.1093/nar/gkad1011; SCOPe, doi:10.1093/nar/gkab1054; MALIDUP, doi:10.1002/prot.21783; MALISAM, doi:10.1093/nar/gkm698.

## Test 2
The 2,070 targets are PDB entries (CC0) cut to ECOD v296 ranges, released before the development snapshot; the 800 queries are B2 domains. The prepared structures of Test 2 are not included. The data record (`test2_scores.tar.gz`) holds the query and target lists with ECOD IDs, ranges and group names, the PDB sequences of the query domains, and for every prepared structure its SHA-256 and the translation that was applied. `REPRODUCE.md` section 7 says how to make the structures again. The embedding scores come from TM-Vec, FoldExplorer, Progres and pLM-BLAST (global mode); their versions are fixed in env.sh and freeze.txt in the folder results/confirmation/new_vs_known_r1/embed, and each tool has its own licence.

The raw outputs of the tools contain domain IDs, scores and residue ranges. The DaliLite alignments of suites E and G also contain three-letter residue names at alignment endpoints.

Row-level sources of the circular-permutation pairs are in `data/cp_pairs.tsv`.
