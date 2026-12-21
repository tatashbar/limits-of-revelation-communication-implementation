# The Limits of Revelation: Communication, Approximate Incentives, and Full Implementation

Tohid Atashbar. Version 1.0, 15 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25258722 (all versions). Version 1.0:
https://doi.org/10.5281/zenodo.25258723

## What this is

A paper (`paper/limits_of_revelation.pdf`, with its LaTeX source), the programs behind its tables, its figure and
its finite examples (`code/`), and their saved outputs (`results/`, `figures/`).

## Summary

The revelation principle preserves implementable outcomes, not necessarily the resources used to implement them.
The paper studies this distinction in finite bilateral service markets: a seller with a vector of service costs
and a buyer who wants one privately known service. It compares simultaneous reporting with interactive
communication under ex-post incentive constraints, budget balance, and outcome-wise individual rationality on a
designated equilibrium.

- **Exact implementation.** In an indexed binary-cost economy with m = 2^q services, the first best can be fully
  implemented with q+1 interactive bits but needs 2^q+q simultaneous bits. This is the indexing example of
  Conitzer and Sandholm (2004), placed here in a trade market with individual rationality, budget balance and
  implementation in every equilibrium.
- **Exact finite frontier.** With a positive seller rent floor and exact incentives, the best welfare with K
  simultaneous bits is given in closed form.
- **Approximate incentives.** At the interactive budget q+1, the asymptotic welfare frontier as a function of the
  ratio of the incentive tolerance to the rent floor is derived for three classes of reports and allocations. With
  allocation lotteries and independent mixed reports it is governed by the capacity of a binary one-sided channel,
  and it lies strictly above the frontier for pure reports.
- **Full implementation.** When every ex-post equilibrium must perform well, exact simultaneous implementation in
  the binary economy is all or nothing: the guaranteed welfare is zero below m+q bits and the first best from m+q
  bits on.
- **General finite costs.** Communication thresholds for a positive guarantee and for the first best are given by
  covers with ternary compatibility patterns; an example shows that allocation lotteries can raise the guarantee
  (checked by an exact enumeration of all equilibria), and a family of economies separates optimal pure-reference and mixed-reference robust implementation.
- **Computation.** For a fixed mechanism the worst equilibrium can be computed exactly by support enumeration;
  feasibility of a robust guarantee is decidable by quantifier elimination; deciding robust first best is
  NP-complete, and robust welfare optimization has no fully polynomial approximation scheme unless P = NP.

Limits. The model has one seller and one buyer, finitely many types and full support. Incentives are ex-post and
measured before private coins are drawn, separately against each opponent type; individual rationality is
imposed on the designated equilibrium only, and the mixed-reference constructions use off-path transfers that
violate it. The frontier under approximate incentives is a limit as q grows, and its constructions are
probabilistic existence proofs, not explicit codebooks. The robust value is the worst surplus over the ex-post
equilibria of a given mechanism, not robustness over type spaces or beliefs. The lottery and challenge examples
are single examples. The algebraic design procedure is a decidability result, not a practical algorithm, and is
not implemented; the exact evaluator is exponential and meant for small instances. The exponential
communication gap itself is not new. The results do not contradict the revelation principle. The paper has a
section on its limits, and its last section lists which statements are proved, which are checked by exact
computation and which are only computed.

## How to run

Python 3.11.0 with NumPy 2.4.2, SciPy 1.17.1, matplotlib 3.11.0, mpmath 1.3.0 and SymPy 1.14.0 (`requirements.txt`).
From the folder `code/`:

    python replicate.py
    python equilibria.py
    python examples_all_equilibria.py
    python finite_examples_check.py
    python scalar_lemma_check.py

The first three write their outputs into `results/` and `figures/`; the last two print their results, which are
saved in `results/` as `finite_examples_check.out` and `scalar_lemma_check.out`. All five together take about
four minutes. `code/README.md` gives the output files, the run time and the statement of the paper that
each program supports. To rebuild the paper: `pdflatex limits_of_revelation.tex`, three times, in `paper/`; the
paper reads its two tables from `results/` and its figure from `figures/`, and the reference list is written out
in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance; see the section of that
name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *The Limits of Revelation: Communication, Approximate Incentives, and Full Implementation.* Version 1.0, 15 December 2026. https://doi.org/10.5281/zenodo.25258722 (all versions); https://github.com/tatashbar/limits-of-revelation-communication-implementation.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
