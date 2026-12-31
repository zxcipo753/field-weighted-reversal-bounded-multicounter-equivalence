# Equivalence of Field-Weighted Reversal-Bounded Multi-Counter Automata

Qian Peng and Peiwei Wu  
Version 1.0.1 · December 31, 2026

## Manuscript

`main.tex` contains the article, its appendices and the bibliography.
Two machines are equivalent when they assign the same field element to
each word. The counter theorem allows zero tests and silent transitions.
It assumes a supplied reversal bound and finitely many successful paths
per word before cancellation.

For rational weights and fixed numbers of counters and reversals, the
paper gives a singly exponential witness bound and a deterministic
polynomial-space algorithm. It also gives an explicit bound in positive
characteristic and a weight-independent bound in characteristic zero.

Sections 9 and 10 treat visibly pushdown automata with a common input
partition, weighted linear grammars and one-turn pushdown automata with
unmarked turns. The appendices examine word contexts and orders of
formal power series. Equivalence of general unambiguous context-free
grammars remains open.

## Exact checks

The companion program `verify.py` requires Python 3.8 or newer and uses
only the standard library. From the directory containing the program, run

```sh
python3 -I -B -W error verify.py
```

A successful run prints one line for each of 13 groups, ends with
`PASS: all finite checks (13/13)` and exits with status zero. The program
needs no input files or network connection. Keep Python assertions enabled.

| Part of the paper | Checks |
| --- | --- |
| Sections 2–4 and 8 | Counter histories, transfers, silent paths, synchronized pairs, matrix substitutions and factor graphs |
| Sections 5–7 | Finite-field sections, residues, commuting derivatives, specialization and polynomial deformations |
| Sections 9–10 | Visible summaries, quotient identities, elimination and one-turn path decompositions |
| Bounds and examples | Arithmetic inequalities, modular tests and limits of the context and rank arguments |

These are exact calculations on finite examples. The proofs of the general
bounds and decision procedures are in the manuscript.

## Formalization in Lean 4

The companion archive `field-weighted-multicounter-equivalence-lean4-v101.tar.gz` formalizes Lemmas 2, 3, 4, 5, 6, 14, 15, 19, 20, and 21, Theorem 16, and the positive-characteristic witness-length bound of Proposition 7 given explicit series and coefficient inputs. Theorem 1 and the remaining results remain proved in the manuscript.

Because the archive uses a flat layout containing its own `README.md` and `SCOPE.md`, unpack it into a dedicated subdirectory to avoid overwriting files in this repository:

```sh
mkdir -p lean4 && tar -xzf field-weighted-multicounter-equivalence-lean4-v101.tar.gz -C lean4 && (cd lean4 && shasum -a 256 -c SHA256SUMS && python3 -W error -IB audit.py)
```

## Citation and license

`CITATION.cff` gives the citation metadata for this release. The manuscript
and verification program are distributed under the Creative Commons
Attribution 4.0 International license (CC BY 4.0). The full terms are in
`LICENSE`.
