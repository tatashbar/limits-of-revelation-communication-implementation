# Programs for "The Limits of Revelation"

Python 3.11.0 with NumPy 2.4.2, SciPy 1.17.1, matplotlib 3.11.0, mpmath 1.3.0 and SymPy 1.14.0. Each program is
run from this folder (`python <name>.py`; isolated mode, `python -I <name>.py`, also works). Assertions must be
enabled (do not use `python -O`): the programs stop if a checked statement fails. All economies are constructed
from the primitives of the paper; no data are read. Run times are wall times of one run on a desktop computer.

Sections, theorems and tables are those of the paper (theorems, propositions and lemmas share one counter).

| Program | Time | Output | What it gives |
|---|---|---|---|
| `replicate.py` | 10 s | `results/frontier.csv`, `results/frontier_rows.tex` (Table 1), `figures/frontier.pdf` (Figure 1), `results/finite_strict.csv`, `results/robust_lottery_types.csv`, `results/mixed_separation.csv`, `results/separation_rows.tex` (Table 2), `results/hardness_examples.csv`, `results/checks.json`; the printed output is saved as `results/run_log.txt` | the coefficients of Theorem 3 (Table 1, Figure 1) and a grid check of the scalar inequality of Lemma 11 (810,432 points); the counts of the two finite examples after Theorem 2 and the largest admissible number of active services at K = q+1 for five values of m; the deterministic optimum 19/20 of Proposition 7, by evaluating formula (detcover) exactly at one price vector in every sign class of prices in (c_L, v] and every cover of at most four words containing 000 and 111; the lottery guarantee 1031/1000 of Proposition 7 against truthful buyer reports (that buyers are truthful in every equilibrium is shown in the proof; `examples_all_equilibria.py` enumerates all equilibria); the challenge interval [1/3, 2/3] of Section 8, by two floating-point linear programs; the bounds of Theorem 8 for Table 2; the small instances of the reduction of Theorem 10 (exact coloring, a codebook check, gaps) |
| `equilibria.py` | 1 s | `results/equilibrium_checks.json` | exact rational support and vertex enumerator for the minimum surplus over all independently mixed ex-post equilibria of a given small finite mechanism (Section 9), with two tests: matching pennies and a coordination game |
| `examples_all_equilibria.py` (uses `enumerate_equilibria.py`) | 1.5 min | `results/examples_all_equilibria.json` (its printed output is saved as `results/examples_all_equilibria.out`) | exact enumeration of all independently mixed ex-post equilibria: deterministic mechanism of Proposition 7 (worst = best = 19/20), lottery mechanism of Proposition 7 (worst = best = 1031/1000), example of Section 8 with challenges (worst 157/150, best 167/150) and without (worst 49/50, best 59/50); formula (detcover) for the economy of Proposition 7 over every sign class of prices and every cover of at most four words (maximum 19/20) |
| `enumerate_equilibria.py` | module | | second exact enumerator of all independently mixed ex-post equilibria of a small finite mechanism, returning the worst and the best equilibrium surplus; it discards a support pattern only if a floating-point linear program with constraints relaxed by 1e-9 is infeasible, and enumerates every remaining polytope exactly with fractions |
| `finite_examples_check.py` | 1 s | `results/finite_examples_check.out` (printed output) | the two finite examples after Theorem 2 in exact rational arithmetic: the stated seller strategies satisfy the stated incentive notion (ex post, resp. Bayesian) and outcome-wise individual rationality; the expected numbers of certified services 37/8 and 259/32, the bit counts and the welfare gains 3/2048 and 57/16384; the rows of `finite_strict.csv` |
| `scalar_lemma_check.py` | 2 min | `results/scalar_lemma_check.out` (printed output) | the closed form of the capacity C against the maximum of I_p at its stationary point (50 digits); Table 1 recomputed at 50 digits and compared with `results/frontier.csv`; the numerical constants of the proof of Lemma 11 in interval arithmetic (mpmath); the auxiliary estimate C(c) <= I(L(c)) on 4000 cells covering lambda in [0.001, 0.999], in interval arithmetic; the scalar inequality on 3.0e8 grid points (floating point); three symbolic identities of the proof (SymPy) |

## Notes

- `replicate.py` and `scalar_lemma_check.py` compute in floating point except where stated; their grid checks of
  the scalar inequality are supplementary, and the inequality is proved in Appendix A of the paper.
- `scalar_lemma_check.py` reads `results/frontier.csv`, so `replicate.py` is run first.
- `equilibria.py` cannot run the examples of Sections 7 and 8 (their numbers of support patterns exceed its cutoff);
  `enumerate_equilibria.py` prunes support patterns first and handles them.
- The figure is written with embedded TrueType fonts. The PDF metadata of the figure can differ between runs;
  the plotted values do not.
- `equilibria.py` can be imported: `worst_equilibrium(U, V, W, pi)` takes `U[seller_type][seller_message][buyer_message]`,
  `V[buyer_type][seller_message][buyer_message]`, `W[seller_type][buyer_type][seller_message][buyer_message]`
  (surplus) and the joint type distribution `pi[seller_type][buyer_type]`, as integers, fractions or decimal
  strings. It returns the exact minimum, witness strategies, the number of support patterns and the number of
  feasible ones, or `None` as the minimum if no equilibrium is found. The enumeration is exponential; a default
  cutoff of 2,000,000 support patterns stops larger instances.
- The asymptotic constructions of Theorem 3 are probabilistic existence proofs; the programs evaluate their
  formulas and do not build codebooks. The design procedure of Theorem 9 (quantifier elimination) is not
  implemented.
