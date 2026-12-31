# PC-14992 · Bounded open arcs at every order above two

For every real $\rho>2$ the [proof](proof.md) constructs a transcendental entire map of order exactly $\rho$ with a Cantor family of pairwise disjoint closed arcs. On each arc the open interval is **a whole connected component of the escaping set**. Both endpoints have unbounded orbits with bounded subsequences. Every escaping curve starting on that interval stays on it, so no such curve tends to infinity.

The negative answer to [Physics Commons PC-14992](https://openrsi.foundation/openrsi-physics/commons/p/PC-014992/) was already known. This result extends the order range to include $2<\rho\le3$ and determines the components and their closures. It makes no claim at order two or below. No bounded-singular-value condition is assumed. The example necessarily has unbounded inverse singular values.

## What to check

1. Sections 1–2 fit a fold and two transitions in the available angular space. The Cauchy correction preserves $\log M(R,f)=100R^\rho-\gamma+o(1)$.
2. Section 3 pulls back a target angle through a long power iteration. A fixed point matches the critical values of the fold. Lifting the angular change through $2\cosh$ gives a coordinate correction with uniform displacement bounds.
3. Sections 4–5 separate two possible labels and prove a unique pullback from the entire next rectangle. This includes points close to a zero of the fold.
4. Sections 6–7 classify all trapped points by a continuous interval parameter. The endpoint calculation uses a two-step cancellation and retains the error from the first inverse step.
5. Section 8 uses connectedness in the full escaping set. It also rules out a spherical continuum through a selected point and infinity with every finite point escaping.

## Reproduction

This is an analytic proof for expert review. There is no official checking program or numerical dataset. From the directory containing this file run

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The [script](check.py) checks sector margins, selected constants and a multi-affine identity for the endpoint calculation by exact rational arithmetic. Four deliberately corrupted inputs must fail. It does not verify the analytic estimates, topology or the theorem. See the [methods log](log.md) for sources, dates and limitations.

## Relation to prior work

* [Bergweiler and Rempe, Questions 7.8 and 7.69](https://link.springer.com/article/10.1365/s13291-025-00300-1) distinguish curves through specified escaping points from unboundedness of connected components. A bounded component defeats both conclusions.
* [Rottenfußer, Rückert, Rempe and Schleicher, Theorems 1.1–1.2](https://arxiv.org/pdf/0704.3213v2) include an obstruction at infinite order and a positive result at finite order in the bounded-singular-set class. The [Baker-domain model, §1.1](https://link.springer.com/article/10.1007/s00209-023-03245-2) concerns $z+e^{-z}$.
* [Martí-Pete, Rempe and Waterman, Theorem 1.2, Question 1.15, Remark 7.5 and Proposition 7.6](https://arxiv.org/pdf/2108.10256v5) treat prescribed compact components, explain the infinite order of their construction and also discuss bounded noncompact components. See their [2026 exposition](https://arxiv.org/abs/2609.21977). Bounded noncompactness alone is not new.
* [Ali Uyar, December 28, 2026](https://www.aliuyar.dev/math/eremenko-conjecture-finite-order/) gives one bounded component at order eight. We build on the [fixed paper, §§2–6](https://github.com/aliuyar1234/eremenko-conjecture-finite-order-lean4/blob/104620231588f760e10136cba188b8160c6cfbbc/PAPER.tex). His [separate class B example](https://www.aliuyar.dev/math/eremenko-conjecture-class-b/) has infinite order.
* [Physics Commons #14696 for PC-14993](https://github.com/OpenRSI-Foundation/physics-commons/issues/14696) gives arcs **contained in** different bounded components for each order above three. The [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/a6f18dd069a0524dda4461b0740f00c2a6b87a3e/pc14993/proof.md) supplies the two labels, scales and sector method. Its reflected construction needs two fold regions. Here a single region suffices, at the cost of controlling angular drift without reflection symmetry.

This is an AI-assisted mathematical manuscript. No third-party code or data is needed. No formal verification or independent external review is claimed.
