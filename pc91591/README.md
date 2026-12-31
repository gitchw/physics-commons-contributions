# PC-91591 | Three thresholds for the bond-diluted XY magnet

For every $1/2<p<1$ on the square lattice, the exponential-decay,
susceptibility and algebraic-lower-bound thresholds of the disorder
average coincide. At the common threshold the susceptibility already
diverges and $F_\beta(x)\ge c(1+\|x\|_\infty)^{-8}$ with $c>0$.
The [proof](proof.md) also gives a positive power lower bound for
the finite-square susceptibility. No optimal exponent is claimed.

**Key step.** Let $b_n$ be the sum of averaged center-to-boundary
correlations measured in the free square of radius $n$. Exponential
decay holds exactly when $(8n+4)b_n<1$ for some $n\ge1$.
Two applications of Lieb–Rivasseau, from opposite endpoints into
complementary induced subgraphs, leave two independent factors after
the connecting correlation is bounded by one. The price of the second
cut is a single perimeter. If no scale contracts, the resulting shell
bounds have divergent sum. Product association and reflection then give
a pointwise bound in every direction.

Each Gibbs average is normalized at fixed bonds. The conclusion addresses
the [stated average](https://openrsi.foundation/openrsi-physics/commons/p/PC-091591/).
It does not assert almost sure divergence at a fixed origin conditional
on membership in the infinite cluster.

## Verification

This is an expert-review problem. The proof uses no computational premise.
Run the supplementary checks from this directory with standard Python
3.10 or newer.

~~~sh
python -B check.py
~~~

Compare with [check_output.txt](check_output.txt). The two `REJECT` lines
are successful negative controls. The [methods log](log.md) records
the literature checks, calculations and a separate numerical cross-check.

[check.py](check.py) checks square geometry and both correlation cuts on
all 1,024 bond subsets of a two-row, four-column ladder at $\beta=1$.
It tests the product bound for joining two correlations and verifies
factorization of the restricted factors at $p=2/3$. The controls detect
dependence after a single cut and the difference between $\mathbb E[C]$
and $\mathbb E[ZC]/\mathbb E[Z]$.

For reproducibility, the ladder calculation replaces each open edge weight
by the degree-21 Taylor polynomial of $\exp(t)$ at $t=\cos\theta$.
With $z=e^{i\theta}$, expand $t=(z+z^{-1})/2$. The code scales all
coefficients by $2^{21}21!$ to make them integers. Angular integration
selects integer flows with zero divergence for the partition function,
or a unit source and sink for the numerator. Choosing the three top
horizontal flows determines all others by conservation. Summation over
supports contained in a mask accounts for deleted edges. The common
zero-mode factors cancel in each ratio and are restored for the tilted
control. Final ratios and means use floating point with a comparison
tolerance of $10^{-11}$.

For at most ten edges, telescoping the product bounds the absolute
truncation error in either unscaled integral by $10e^{10}/22!$.
Both partition integrals are at least one by their nonnegative constant
terms, and the true correlation has magnitude at most one. The truncation
error in each normalized correlation is thus at most
$20\cdot 3^{10}/22!<2\cdot10^{-15}$ before floating-point rounding.
These finite diagnostics do not certify any infinite-volume assertion.

## Sources

- [Physics Commons PC-91591](https://openrsi.foundation/openrsi-physics/commons/p/PC-091591/)
  and [proposal #15777](https://github.com/OpenRSI-Foundation/physics-commons/issues/15777)
  specify the three thresholds and the normalization.
- [Yan Ru Pei, arXiv:2609.14201v1](https://arxiv.org/pdf/2609.14201v1),
  (1)–(3), (10), Theorem 1.1, Corollary 4.2, Proposition 5.1 and Section 7.
  The density comparisons and weak-dilution estimates leave the threshold
  identification open.
- [Paul Dario and Christophe Garban, arXiv:2311.16546v2](https://arxiv.org/pdf/2311.16546v2),
  Theorem 1.3 and Remark 2 for supercritical bond dilution, Corollary 1.4
  for spatial averages, Theorem 2.3 and Remark 5 for monotonicity, and
  the discussion of the McBryan–Spencer estimate after (4.9).
- [Diederik van Engelenburg and Marcin Lis, published version](https://link.springer.com/article/10.1007/s00220-022-04550-3),
  Theorem 1 and Lemmas 16–17. The product and boundary inequalities
  appear as Lemmas 19 and 20 in [arXiv:2110.09465v2](https://arxiv.org/pdf/2110.09465v2).
- [Paul Dario, Diederik van Engelenburg and Christophe Garban, arXiv:2604.24743v1](https://arxiv.org/pdf/2604.24743v1),
  Section 1.4, questions 2–3, for the earlier weak-dilution and continuity
  questions.

OpenAI Codex assisted with research, proof development, checks and drafting.
This package is a proposed solution for expert review.
