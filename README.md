# Equivalence of Field-Weighted Reversal-Bounded Multi-Counter Automata

Qian Peng and Peiwei Wu  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
Version 1.1.1 · First released December 31, 2026  
[Zenodo concept DOI](https://doi.org/10.5281/zenodo.25851023) · [Tagged source](https://github.com/zxcipo753/field-weighted-reversal-bounded-multicounter-equivalence/tree/v1.1.1)

## Manuscript

Two machines are equivalent when they assign the same field element to
each word. The one-way counter machines in `main.tex` may test for zero
and take silent steps. They have a supplied reversal bound and finitely
many successful paths per word before cancellation.

For fixed counter counts and reversal bounds, equivalence is in
$\mathsf{PSPACE}$ over binary rationals, explicit number fields, explicit
finite fields and explicit finite extensions of $\mathbb{Q}(X)$ and
$\mathbb{F}_p(X)$. A shortest witness has at most singly exponential
length. The weighted $\mathsf{coRP}$ bounds in positive characteristic
require fixed or unary $p$. For languages, any fixed bound on accepting
ambiguity gives $\mathsf{coRP}$ algorithms for equivalence and inclusion.

On a product of a fixed number of starred nonempty words given explicitly,
the small-prime weighted equivalence test and the bounded-ambiguity
inclusion test are deterministic polynomial-time algorithms. The Parikh
automata result assumes fixed dimension, unary vector entries, an
unambiguous presentation of the final constraint and bounded accepting
ambiguity. With a binary reversal budget, equivalence is
$\mathsf{PSPACE}$-hard even on deterministic unary two-counter machines.
Separate arguments give witness bounds for visibly pushdown automata on
a common alphabet, weighted linear grammars and unmarked one-turn
pushdown automata.

The [December 31 preprint](https://doi.org/10.5281/zenodo.25851024)
is version 1.0.1. The January 1, 2027 expansion (1.1.0) extended the
complexity analysis to bounded expressions, Parikh automata and rational
function fields, with a Lean 4 archive covering the twenty-seven numbered
results. Version 1.1.1 (January 2, 2027) refines the exposition and
rebinds the Lean 4 archive to the revised manuscript without changing any
numbered mathematical statement. The concept DOI identifies the series of
deposits.

## Finite checks

Run these commands from the directory containing `verify.py` with Python
assertions enabled. The program needs only the standard library.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
```

A successful run ends with `PASS: all finite checks (13/13)` and exits
with status zero. The manifest covers `CITATION.cff`, `LICENSE`,
`README.md`, `main.pdf`, `main.tex` and `verify.py`. It excludes itself,
`.zenodo.json` and the separately distributed Lean archive.

| Part of the paper | Finite calculations |
| --- | --- |
| Sections 2–4 and 8 | Counter histories, transfers, silent paths, synchronized pairs, matrix substitutions and factor graphs |
| Sections 5–7 | Digit sections, residues, commuting derivatives, specialization and polynomial deformations |
| Sections 9–10 | Visible summaries through length six, truncated quotient and pivot identities, and one-turn path decompositions through seven steps |
| Bounds and examples | Arithmetic inequalities, modular tests and limits of the context and rank arguments |

The program illustrates the constructions. For two-by-two matrix units
it alternates five factors, while Lemma 6 uses four. Its subset count,
visible length update $2l+2$ and factorial estimate are coarser than the
proofs. In particular, the script does not establish the Fibonacci bound
or the complexity results.

## Formalization in Lean 4

The [GitHub release archive](https://github.com/zxcipo753/field-weighted-reversal-bounded-multicounter-equivalence/releases/download/v1.1.1/field-weighted-reversal-bounded-multicounter-equivalence-lean4-v111.tar.gz)
contains the Lean 4.35.0 sources, the proof export and a guide
(`SCOPE.md`) matching the 27 numbered results to their formal statements.
The archive contains **51,957,630 bytes**. Its SHA-256 digest is
`975f2cc2b8f0ee989b738d545b36056f797e40d12860c18343b2d4e0d0b9dec0`.

- `Weighted.BitModel.counters` (Theorem 1) and
  `Weighted.BitModel.parameters` (Corollary 20) use explicit first-order
  bit-time and stack-space cost models. Finite success and valid field
  presentations are input promises. For fixed or unary $p$, unary and
  binary representations of polynomial coefficients modulo $p$ are
  polynomially equivalent. Universal Turing-machine simulation of the
  instruction sets is external.
- `BlockInput.equivalence` and `BlockInput.inclusion` (Corollary 18)
  accept any listed basis over $\mathbb{F}_p$ with its multiplication
  table and the coordinates of one via `Scalars`. For inclusion the
  prime must exceed the fixed ambiguity bound.
- Theorem 23 starts with jointly normalized weighted linear grammars or
  normalized unmarked one-turn pushdown automata. The preliminary
  normalization is separate from the formal comparison theorem.

The archive records module replay with `leanchecker` and export checks
with the Lean kernels and `nanoda_bin`. Its axiom dependencies are confined
to `propext`, `Classical.choice` and `Quot.sound`. The archive's README
describes how to repeat the kernel checks.

### Checking the archived evidence

Unpack the Lean 4 archive into a `lean4/` subdirectory beside `main.tex`
and `verify.py`, then run the archive manifest and read-only audit:

```sh
mkdir -p lean4
tar -xzf field-weighted-reversal-bounded-multicounter-equivalence-lean4-v111.tar.gz -C lean4
(cd lean4 && shasum -a 256 -c SHA256SUMS && python3 -I -B -W error audit.py && python3 -I -B -O -W error audit.py)
```

These commands inspect the archived evidence and verify its binding to
`main.tex` and `verify.py`. Replaying the kernels requires the toolchain
specified in the archive.

## AI Disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the
theoretical framework and proof strategy, reviewed and revised the
manuscript and the Lean 4 formalization scope, and take responsibility
for the content of the paper. AI assistants (Antigravity and Codex)
contributed to proof exploration, Lean 4 formalization, verification
scripting, and manuscript drafting.

## Citation and license

`CITATION.cff` describes the software and gives the preferred citation
for the preprint. The manuscript (`main.tex` and `main.pdf`) is licensed
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The Python verification program and the Lean 4 formalization library are
distributed under the [MIT License](LICENSE).
