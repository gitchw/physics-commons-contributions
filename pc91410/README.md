# PC-91410 · Exact torus ranks before period enlargement

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091410/) · [Proof](proof.md) · [Work log](log.md) · [Diagnostic output](check_output.txt)

**Partial result.** In units of the least compatible square period, there is a positive integer $d$ such that a sufficiently large square attains the stable ground-space dimension $N$ **exactly** when $d$ divides its side. If $a$ is the smallest large-square rank, the entire square rank depends only on the gcd of the side with $\operatorname{lcm}(1,\ldots,N-a)$, with empty lcm one. These are statements about ranks of full projectors.

The proof cuts a torus along an arbitrary cylinder. Passing dimensions glue by nonnegative integer matrices on a fixed pair of boundary algebras. A square entropy bound controls every skew quotient by covers. Returning paths then give a permutation action for each circumference. Comparing the two cut directions yields a common finite table and the exact saturation criterion. Section 6 gives a finite test under the problem's promises. Its size bound can be very large.

For a family with central face flux of order $m$, the obstruction is total area. A depth-one on-site change gives the ordinary pointed Levin–Wen passing space exactly when $m$ divides the area. In the order-eight example odd area gives 6 states and even area gives 22. No single pair of permutations can reproduce every rectangular rank by counting their simultaneous fixed points. The allowed enlargement resolves this obstruction.

The general result does not identify $N$ with a sector count without further input or construct the general normal form. A rank match alone does not prove circuit equivalence. The minimality claim refers to the given lattice units.

## Reproduction

The proof is analytic and requires no software. For the optional exact diagnostics run from this directory with Python 3.10 or later, using only the standard library.

```sh
python -B verify.py
```

The script compares simultaneous-conjugacy orbits against fixed points on flat pairs for three groups, checks the periodic triangle equations, exhausts the eight-element group's coupon change and corner actions, and checks a transfer matrix with a one-way edge. Negative tests include a corrupted diagonal, a reversed non-involutory commutator, and forbidden cell areas. These finite diagnostics do not verify the general theorem. The problem is assessed by expert review.

## Sources and scope

- [Proposal #14018](https://github.com/OpenRSI-Foundation/physics-commons/issues/14018) and D. Lin, [pinned classification manuscript](https://github.com/LeoLam233/witt-triviality-commuting-projectors/blob/e4356c327a208fdf422cbae004ef7e2c200694e9/paper/classification.tex), also [Hexagon v1](https://hexagonmath.org/2612.11339v1). Theorem 1.2 already claims the classification and the enlarged-period rank equality. Theorem 1.3 treats trivial sectors at original sizes. Section 2 supplies buffered erasure, Section 11 the ordinary convention, and Section 16 shows failure at some original sizes by interleaving sheets. The new target here is a quantitative law on **all** original sizes, its proof through arbitrary cuts, and an area obstruction that works even when the sheet-permutation rule fails. We do not evaluate the whole classification proof.
- S. Bravyi, M. Hastings and S. Michalakis, [arXiv:1001.0344](https://arxiv.org/pdf/1001.0344), Corollary 2.1, and S. Bravyi, D. Poulin and B. Terhal, [arXiv:0909.5200](https://arxiv.org/pdf/0909.5200), Figure 1 and the entropy bound. These supply the support and correctability methods. The uniform square bound alone gives no arithmetic law.
- S. Bravyi and M. Vyalyi, [quant-ph/0308021](https://arxiv.org/pdf/quant-ph/0308021), Section 5, and S. Beigi, [arXiv:1105.1019](https://arxiv.org/pdf/1105.1019), equations (6)–(10). The interaction algebras and cycle count are prior methods. Here we glue variable widths and shifts without assuming size-independent chain rank, control all cuts by square covers and compare their permutation characters.
- A. Kitaev, [quant-ph/9707021](https://arxiv.org/pdf/quant-ph/9707021), finite-group lattice gauge model. A. Ritz-Zwilling et al., [arXiv:2509.10876](https://arxiv.org/pdf/2509.10876), discuss degeneracies at fixed excitations. We make no novelty claim for finite-group flat counting or fusion-channel degeneracies. Section 7 directly counts the prescribed central background, verifies the microscopic square tests at every large size and matches the resulting lower bound on the enlargement by a periodic on-site circuit.
- A. Bols and B. Kjær, [Levin–Wen I](https://arxiv.org/pdf/2511.21521), Definition 2.2 and Theorem 2.3, and [Levin–Wen II](https://arxiv.org/pdf/2603.01936), Section 2.1 and Remark 2.10. The ordinary-sector classification and explicit conjugates are external inputs to the sector interpretation of the example. See Section 7.5 for the precise use and the duality caveat.
- For the wider classification context see I. H. Kim and D. Ranard, [arXiv:2405.17379](https://arxiv.org/abs/2405.17379), and D. Pérez-García, [Conjecture 3.2](https://epubs.siam.org/doi/10.1137/25M1804728). The rank proof assumes neither an entanglement bootstrap nor a gapped boundary.

## Disclosure

AI-assisted research and drafting with OpenAI Codex (GPT-6 family), public-source searches, PowerShell and Python. No AI session transcript is included.
