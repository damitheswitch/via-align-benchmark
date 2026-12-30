# Embedding search tools on the main holdout: protocol

Written 2026-12-28, before any of these tools was run or scored on this data. The results of the earlier programs on the same data were known, and so was the group-size pattern of via-align search (`groupsize.tsv`). The whole test is therefore exploratory, but its choices are fixed here.

## Question

1. Where do embedding-based search tools stand next to the programs already tested?
2. Does the lead of via-align search over a given tool grow with the size of the homologous group, and do other tools trained on known protein families show the same growth over the untrained aligners? If they do, training on known families is a plausible reason. If only via-align does, it is not a general property of trained tools. Neither outcome proves a cause.

## Tools, one ranking score each

| Tool | Kind | Trained on structural families? | Score, fixed now |
|---|---|---|---|
| TM-Vec, `tmvec-cath` checkpoint | sequence, one vector per domain | yes (TM-scores, CATH) | cosine similarity |
| FoldExplorer | structure and sequence, one vector | yes (SCOPe40) | cosine similarity |
| Progres | structure only, one vector | yes (SCOPe) | its own similarity, (1 + cosine) / 2 |
| pLM-BLAST, global mode, ProtT5 | sequence, residue-level alignment | no structural labels | its alignment score, mean of both directions; no prefilter, no score or length cut-off |

Global mode is chosen because its authors found it better on ECOD domains. EBA is the known gap: its code host could not be reached. If a tool cannot be made to run in its authors' form, that is reported and it is not replaced after seeing scores. TM-Vec truncation and every changed line of code are recorded.

## Inputs

1,708 corrected domains, coordinates within 999 A (26 or more files moved without changing shape), one chain name, resolved residues as the sequence. `inputs.json` holds hashes and counts.

## Scoring, the same as in the paper

- unordered pairs; an unreported pair counts as not found; any score that is not a finite number stops the run
- main: recall of hard pairs at 0.5% FPR, pooled and averaged over H-groups, with the lead of via-align search (print cut-off lowered) and 95% intervals from the same 1,000 H-group resamples (seed 0)
- also: 0.1% and 1% FPR; pairs with assigned families only
- group size, in the 20 two-member databases: lead of via-align search over each tool in groups with 1 to 5 hard pairs (106 groups) and with more than 5 (71 groups), and the difference between the two, with 95% intervals from 5,000 group resamples
- same difference for each trained tool over Foldseek, US-align (mean TM) and LoL-align (mode 0)

One-vector tools do not use other database entries, so their scores in a two-member database are those of the full run.

## Reporting

Every tool that runs is reported, whatever the result, including if one of them beats via-align search. No setting is changed after scores are seen, except to repair a failure, and that is logged below.

## Log
- 2026-12-28, before any score: pLM-BLAST cannot run with no length limit (its minimum alignment length may not be below its window). Its defaults are kept (minimum 25, window 15, gap penalty 0.5); pre-screening and the score cut-off are off; a pair without a reported alignment counts as not found. Its own `Extractor.full_compare` is called directly instead of through the command line, which would hold all alignments in memory.
- Code versions: FoldExplorer 4ca9cf5, tmvec-bench eb46c8a, pLM-BLAST 207c252, progres 94b2df3. One Python 3.10 environment with torch 2.0.1 is used for all four (FoldExplorer's authors used torch 1.12.1). GPU: Colab Tesla T4. TM-Vec cuts input at 512 tokens, as in its runner; 18 domains are longer than 512 residues.
- 2026-12-28, before any score: `score_embed.py` written. If pLM-BLAST reports a pair in one direction only, that direction's score is used. The script stops unless the five earlier tools reproduce their known recalls.
- 2026-12-28, before any score was compared with the labels: calling `full_compare` for every pair was too slow (about 34 ms a pair), so `plmblast_all_pairs.py` computes the residue cosine matrix on the GPU and then calls the authors' own compiled alignment and traceback functions with their score and length rules. On 480 ordered pairs of 40 random domains it gave the same missing pairs as `full_compare`, and scores that differ by at most 7e-7.
- Repairs: TM-Vec first stopped on a missing package (`lightning`), then ran out of GPU memory beside another job, and was restarted unchanged. Progres is run with 32-bit vectors (its command line stores 16-bit ones), without downloading its example databases, which are not used.
- FoldExplorer's worker pool hung after one worker was killed for lack of memory. `foldexplorer_single_process.py` calls its own functions one after another in one process; nothing had been scored. The sequences it reads from the files equal the input FASTA.
- FoldExplorer's weights do not load with a newer torch_geometric, so it is run with its authors' pinned torch_geometric 2.3.1, einops 0.6.1 and biopython 1.81.
