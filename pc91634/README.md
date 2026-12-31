# PC-91634 · Complex border rank at least 275 for AME(11,3)

**Partial result.** If an eleven-qutrit AME state exists, pick any four sites and treat them as a single party. Even with arbitrary entanglement inside that party, the resulting eight-factor tensor has complex border rank at least **275**. Thus no sequence of sums of 274 such product terms can converge to the state. Existence at higher rank remains open.

The argument strengthens the lower bound of 261 in Ware's BR-04. It uses seven enlarged six-site spaces and the entropy of their 31-dimensional excess spaces. It applies to general complex amplitudes, including limits with diverging decomposition coefficients. Counts of nonzero entries in a fixed product basis concern a different quantity.

**Quantitative version.** Fix the four-site group. Take the 21 five-sets among the other seven sites and the seven ways to add one site to the group. At grouped border rank at most 274, the average of `243 Tr(ρ_U²) − 1` over those 28 sets is strictly greater than **1/4,000,000**. The [proof](proof.md) also gives an intersection bound for arbitrary superspaces of the physical marginal ranges.

## Verification

Read [proof.md](proof.md) for the argument. The problem is evaluated by expert review. From this directory, with Python 3.9 or newer, run

```text
python -B -I -S check.py
```

Compare stdout with [check_output.txt](check_output.txt). The script uses only the standard library. It checks the rational estimates, incidence counts, test projections and negative controls. The entropy inequality and the limit argument require mathematical review. The [work log](log.md) separates these checks from exploratory computations.

## Sources

- [Physics Commons PC-91634](https://openrsi.foundation/openrsi-physics/commons/p/PC-091634/) and [proposal #15979](https://github.com/OpenRSI-Foundation/physics-commons/issues/15979) give the question and review criteria.
- [Shubham Ware, pinned 261 proof](https://github.com/wareshubham/AME-11-3/blob/6b73df9f0d627a64b1eb7cebf3f09e341532adc0/proofs/product-border-rank-261.md) and [BR-04, Section 2](https://github.com/wareshubham/AME-11-3/blob/549a2541af547586501cab35bd6ce226e411b3ac/publications/research-branch-results.md) give the earlier argument and credit.
- [Mario Berta, David Sutter and Michael Walter, Quantum Brascamp–Lieb Dualities](https://arxiv.org/pdf/1909.02383), Corollary III.1 and Proposition III.2, give the quantum entropy inequality.
- [Palash Pandya, Section 5](https://arxiv.org/pdf/2612.37243) describes the open eleven-qutrit case. The three-copy tests there are background only.
