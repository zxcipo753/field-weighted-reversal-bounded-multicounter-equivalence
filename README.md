# Equivalence of Field-Weighted Reversal-Bounded Multi-Counter Automata

Qian Peng and Peiwei Wu  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
Version 1.1.0 · First released December 31, 2026 ([v1.0.1 DOI](https://doi.org/10.5281/zenodo.25851024) · [Zenodo concept DOI](https://doi.org/10.5281/zenodo.25851023))

## Manuscript

`main.tex` contains the article, its appendices and the bibliography.
Two machines are equivalent when they assign the same field element to
each word. The counter theorem allows zero tests and silent transitions,
assuming a supplied reversal bound and finitely many successful paths
per word before cancellation.

Version 1.1.0 (expanded January 1, 2027) develops the full complexity
framework across twenty-seven numbered results. For fixed counter counts
and reversal bounds, equivalence is in $\mathsf{PSPACE}$ over binary
rationals, explicit number fields, explicit finite fields, and explicit
finite extensions of $\mathbb{Q}(X)$ and $\mathbb{F}_p(X)$, with singly
exponential witness bounds. The weighted $\mathsf{coRP}$ bounds apply in
positive characteristic with fixed or unary $p$. Language equivalence and
inclusion are in $\mathsf{coRP}$ under any fixed ambiguity bound. For a
fixed number of explicitly supplied nonempty blocks, bounded-expression
equivalence over explicit finite fields with fixed or unary $p$, and
bounded-ambiguity language inclusion, are decidable in deterministic
polynomial time. The Parikh-automata results assume fixed dimension,
unary vector entries, an unambiguous final-constraint presentation and
bounded accepting ambiguity. Binary reversal budgets yield
$\mathsf{PSPACE}$-hardness. Separate finite-rank arguments treat visibly
pushdown automata on a common alphabet, weighted linear grammars, and
unmarked one-turn pushdown automata. Equivalence of general unambiguous
context-free grammars remains open.

## Exact checks

The companion program `verify.py` uses only the Python standard library
and performs 13 exact finite checks independent of Lean. Run:

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B verify.py
```

A successful run ends with `PASS: all finite checks (13/13)` and exits
with status zero. Keep Python assertions enabled. The manifest
`SHA256SUMS.txt` covers the six non-dot files (`CITATION.cff`, `LICENSE`,
`README.md`, `main.pdf`, `main.tex`, `verify.py`); `.zenodo.json` and
the external Lean 4 archive are verified separately.

| Part of the paper | Checks |
| --- | --- |
| Sections 2–4 and 8 | Counter histories, transfers, silent paths, synchronized pairs, matrix substitutions and factor graphs |
| Sections 5–7 | Finite-field sections, residues, commuting derivatives, specialization and polynomial deformations |
| Sections 9–10 | Visible summaries, quotient identities, elimination and one-turn path decompositions |
| Bounds and examples | Arithmetic inequalities, modular tests and limits of the context and rank arguments |

These are exact calculations on finite examples. The proofs of the general
bounds and decision procedures are in the manuscript.

## Formalization in Lean 4

The accompanying Zenodo and GitHub Release archive
`field-weighted-reversal-bounded-multicounter-equivalence-lean4.tar.gz`
(SHA-256: `81d1d095bdb9d57acd5c99ba2da9ed57d7bffb8cf304a6496ed3bcc8685cb9f0`,
replacing the earlier `v1.0.1` core-lemma archive) formalizes the
twenty-seven numbered results of version 1.1.0 in Lean 4.35.0, including
`Weighted.BitModel.counters` (Theorem 1), `Weighted.BitModel.parameters`
(Corollary 20), and `BlockInput.equivalence` / `BlockInput.inclusion`
(Corollary 18, accepting any listed finite-field basis over $\mathbb{F}_p$
and its multiplication table via `Scalars`). Complexity bounds for
items 1 and 20 (Theorem 1 and Corollary 20) are proved in explicit
first-order bit-time and stack-space cost models (for fixed or unary $p$,
internal unary and binary residue polynomial representations are
polynomially equivalent; universal Turing-machine simulation of the
instruction sets is external), and item 23 (Theorem 23) is formalized
for jointly normalized weighted linear grammars and normalized unmarked
one-turn pushdown automata (preliminary normalization to the shared
format is external). All formal proofs use only Lean's standard axioms
(`propext`, `Classical.choice`, `Quot.sound`) and are independently
verified with `leanchecker` and `nanoda_bin`.

Because the archive uses a flat top-level directory layout containing its
own `README.md`, `SCOPE.md`, and `LICENSE`, unpack and verify it inside a
dedicated subdirectory of this release directory (so `audit.py` also
verifies the adjacent `../main.tex` and `../verify.py` digests):

```sh
mkdir -p lean4 && tar -xzf field-weighted-reversal-bounded-multicounter-equivalence-lean4.tar.gz -C lean4 && (cd lean4 && shasum -a 256 -c SHA256SUMS && python3 -W error -IB audit.py && python3 -W error -IBO audit.py)
```

## AI Disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the theoretical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.

## Citation and license

`CITATION.cff` gives the citation metadata for this release. The manuscript
(`main.tex` and `main.pdf`) is licensed under the Creative Commons
Attribution 4.0 International license (CC BY 4.0), and the verification
script (`verify.py`) and accompanying Lean 4 formalization archive are
distributed under the MIT License (see `LICENSE`).
