# Programs for "How Many Partitions Must We Observe?"

Python 3.11.0, standard library only. Each program can be run from any folder in isolated mode
(`python3 -I <path>/<name>.py`) and writes its printed output to `../results/<name>.out`, relative to its own folder.
Assertions must be enabled (do not use `python -O`): the programs stop if a checked statement fails. All games are
constructed from the definitions of the paper; no data are read. Run times are wall times of one run on a desktop
computer.

Sections, theorems and lemmas are those of the paper (theorems, propositions, lemmas and corollaries are numbered
separately; those of Appendix A carry the prefix A). In the programs the players are labelled 0, ..., n-1; player 1 of
the paper is label 0.

| Program | Time | Output | What it checks |
|---|---|---|---|
| `box_coefficients.py` | 25 s | `results/box_coefficients.out` | Appendix A.1, exact: for n = 2..8, the coefficient of every cell of every proper partition from the Shapley formula against Lemma A.1; Corollary A.1 (average of h_i(P) equals p_N(P); R_n(0) = 1 - 1/n); Corollary A.2 (projection radius 1/6, 1/3, 11/24, 197/360, 3083/5040, 1331/2016 for n = 3..8); Theorem A.1 for n = 2, 3, 4 by enumerating every design (all 2^14 for n = 4), giving Table 1; the three-player example |
| `forced_cells.py` | 40 s | `results/forced_cells.out` | Sections 4 and 5, exact, n = 4..8, both signs, with small cutoffs (L = 1, A = 2) instead of the asymptotic ones: the base game and the completion w_0 built from all winning projection cells and up to four winning queried cells lie in the class (entry, sign, merger superadditivity for every collection of blocks of every partition; Lemmas 4 and 5); w_0 agrees with b on all projection cells and on all cells of the queried partitions (Lemma 5); the gap equals the formula of Lemma 6; with projection seeds only, the facts used in Lemma 8 (equal payments of the other players; at most two answers per partition across the n completions) |
| `strong_entry_pairs.py` | 20 s | `results/strong_entry_pairs.out` | Sections 7 and 8, exact, n = 5..8: every condition of the matching pairs of Theorems 2 and 3 over all cells (strong entry for every coalition and added player, merger superadditivity for every collection of blocks, the sign), equal projections, the payment differences against the formulas, and the error bounds 2/n and 1/n of the externality-free value Sh(d) on these games |
| `pivotal_search.py` | 7 min | `results/pivotal_search.out` | Section 6, exact: Lemma 2(c) for n <= 6 and every set and partition; Lemma 12 for n = 4, 5, 6 and two binary games with entry (one per sign class), integrating the binary search over all arrival orders, all permutations and the threshold, and comparing the law of the reported player with the MPW payments; monotone paths and at most ceil(log2 n) queries per search |
| `sample_shares.py` | 5 s | `results/sample_shares.out` | Section 6 and Appendix B: the procedure of Proposition 1 as a reusable function `sample(n, query, draws, seed)`, run on a five-player game with 30,000 searches and seed 173 (floating point, Python's standard generator), with the exact MPW payments for comparison |

## Notes

- All programs except `sample_shares.py` use exact rational arithmetic, no random numbers and no tolerance.
- The programs check finite constructions and identities for small player sets. They do not test the asymptotic
  estimates of Section 5 or any limit statement; those rest on the proofs in the paper.
- The half-gaps printed by `strong_entry_pairs.py` are lower bounds for the minimax errors, not their exact values.
- `sample(n, query, draws, seed)` assumes entry and a grand worth of one and does not check them; its output depends on
  Python's random number generator and can differ across Python implementations.
