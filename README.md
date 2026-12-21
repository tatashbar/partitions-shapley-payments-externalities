# How Many Partitions Must We Observe? Estimating Shapley Payments with Externalities

Tohid Atashbar. Version 1.0, 16 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25263835 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25263836

## What this is

A paper (`paper/partitions_shapley_payments.pdf`, with its LaTeX source), the programs that check its finite
constructions and identities (`code/`), and their saved outputs (`results/`).

## Summary

The value of Macho-Stadler, Perez-Castrillo and Wettstein (MPW) divides a unit surplus in games in partition function
form: each coalition's worth is averaged over the partitions of the outsiders, with the probabilities of the cycle
partition of a uniform random permutation, and the Shapley formula is applied. The paper asks how many observations
are needed to compute the payments to a fixed additive error, when one observation reveals the worth of every block
of one chosen partition, and the worth of every coalition facing only single outsiders (the projection) is supplied
free.

- **Separation under entry.** If entry of a player never lowers a coalition's worth while the outsiders keep their
  arrangement, mergers are superadditive and externalities have a common known sign, a deterministic procedure needs
  exp(Theta(n)) observations for errors below 1/4 (positive externalities) or below (1 - log 2)/4 (negative
  externalities), while a randomized procedure needs Theta(log n). The lower bounds are attained by games with worths
  zero and one; they count the unobserved worths forced by the observed winning coalitions. The randomized procedure
  locates a pivotal entrant by binary search along a sampled path.
- **Strong entry.** If entry cannot lower worth whatever the outsiders do, the projection alone determines the payments
  up to a minimax error between (2 - o(1))/n and 2/n, and between (1 - 1/(n-r)!)/n and 1/n, with r = floor(n/2) + 1,
  when externalities have a common sign, disclosed or not. The upper bounds are attained by the externality-free value
  of de Clippel and Serrano.
- **Unrestricted games.** Without restrictions, the best deterministic error with floor(e^{cn}) observations tends to the
  probability that the entropy of the Poisson-Dirichlet frequencies with parameter one exceeds c; adaptive designs do no
  better than fixed ones; and randomized sampling still needs only Theta(log n) observations.

Limits. The ranges of the error in the separation are sufficient, not shown to be optimal, and nothing is proved for
larger errors or for errors that vanish with n. Constants depend on the error and are not optimized; the exact
exponent of the deterministic count under entry is not identified. All counts measure information (observations), not
computing time; the deterministic procedure enumerates exponentially many partitions. The results refer to the MPW
weights and to observations of one partition at a time; other weights or observations of expected worths can change
them. The strong-entry bounds concern the projection alone, and with a common sign the lower and upper bounds differ for
every finite n. Errors are absolute errors relative to a unit grand worth. The randomized bounds assume ideal
randomness. The programs check finite constructions for small player sets and verify no asymptotic statement. The paper
has a section on its limits, and its last section lists which statements are proved, which are also checked by exact
computation and which are only computed.

## How to run

Python 3.11.0, standard library only (`requirements.txt`). Each program can be run from any folder in isolated mode:

    python3 -I code/box_coefficients.py
    python3 -I code/forced_cells.py
    python3 -I code/strong_entry_pairs.py
    python3 -I code/pivotal_search.py
    python3 -I code/sample_shares.py

Each writes its printed output to `results/<name>.out`. Together they take about ten minutes, most of it for
`pivotal_search.py`. `code/README.md` gives the output file, the run time and the statements of the paper that each
program checks. To rebuild the paper: `pdflatex partitions_shapley_payments.tex`, three times, in `paper/`; the
reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance; see the section of that
name in the paper. The author has read the statements of the results and followed the overall structure of the
proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI
system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is
responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *How Many Partitions Must We Observe? Estimating Shapley Payments with Externalities.* Version 1.0, 16 December 2026. https://doi.org/10.5281/zenodo.25263835 (all versions); https://github.com/tatashbar/partitions-shapley-payments-externalities.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
