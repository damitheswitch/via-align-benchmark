# Second set of additional checks after the main result (r2), written 2026-12-29 before our own numbers were computed

The values of an earlier calculation (not released) had been seen, so these checks confirm or refute them; they are exploratory. No engine is run. The code here was written apart from the scripts of that calculation and uses other random draws. 2,000 resamples of the H-groups, percentile intervals.

T1. **Achieved false hits.** For every tool and budget: false hits allowed, false hits above the threshold, and false hits tied at the threshold.
T2. **Ties.** A tool with coarse scores can stay below the budget. Sensitivity: pairs tied at the threshold count with the share that fills the budget exactly. Test 1: via aligner, DaliLite, Foldseek and LoL-align (mode 1) at 0.5 and 1% FPR, pooled and averaged. Test 2: recall in groups with 1 to 36 known members at 0.5% FPR; share of true hits and queries with a true hit at one false hit per query. Rule: a lead reported as clear keeps that word only if it is also clear here; otherwise the text says so.
T3. **Change with one target per group.** Lead over each aligner in the full database minus the mean lead over the 20 one-target databases, same resamples on both sides, 1 to 36 known members. Rule: the text says "shrank" as a tested statement only for tools where the interval is above zero. The interval holds for these 20 databases.
T4. **Parts of the lead in the one-target databases**, by similarity, with fixed weights, so that the parts add up. Rule: "most of the lead comes from distant pairs" may be said of the one-target databases only if the distant part is over half of the mean lead there.
T5. **False hits per query** at one false hit per query on average: queries without one, median, largest number.
