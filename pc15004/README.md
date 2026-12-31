# PC-15004 · Quadratic-like returns and a remaining critical orbit

**Partial result for [Physics Commons PC-15004](https://openrsi.foundation/openrsi-physics/commons/p/PC-015004/).** The [proof](proof.md) gives a sufficient condition at a specified map for membership in the support of the maximal bifurcation measure on the full Möbius quotient M_d.

In degree two, let an area-ergodic rational map have a quadratic-like restriction of an iterate centered at a critical point, with connected positive-area filled set and straightening on the Mandelbrot boundary. Suppose the images of the return critical omega set through the intermediate times are pairwise disjoint. Then the map is in the support, with **no restriction on its other critical orbit**. Minimal return dynamics on a critical limit set containing its center gives the required separation.

In any degree the [theorem in §1](proof.md#1-result-in-the-full-moduli-space) allows several returns, expanding sets, multiple critical points and critical orbit mergers. With all other critical points landing in the specified sets there is no phase separation requirement. Under separation of the relevant limiting sets one further class of critical orbits with a common tail can be arbitrary. Absence of invariant line fields gives an alternative to the positive-area input.

The argument first shows that a positive-dimensional family satisfying all the constraints would admit a forbidden quasiconformal deformation. With one class left, a repelling landing and a separate rigidity argument give isolation. Two successive perturbations produce strictly postcritically finite approximants preserving the critical multiplicities. Neither conservativity nor an invariant probability equivalent to area is assumed.

In [§6](proof.md#6-a-nonconservative-quadratic-family-with-merging-critical-orbits) the family R_b(z) = (z² − b)/(z² + b) gives positive Hausdorff dimension of examples in every neighborhood of √2 − 1. Both critical orbits agree from time two. The examples are area-ergodic, fail forward conservativity and topological Collet–Eckmann, and belong to the support in M₂. The center √2 − 1 itself is the strictly postcritically finite starting point for the construction.

## What this adds

- [D] gives the closure characterization. [G] treats Misiurewicz maps and constructs simultaneous quadratic models from transverse landings. [AGMV, Theorem B] uses simple critical points, Julia accumulation and the large scale condition. Its Theorem D has additional quantitative recurrence and growth hypotheses. This proof starts at the given returns, with neither a large scale nor a transverse landing assumption.
- [P, Theorems A and C] already gives nonconservative area-ergodic examples in the support by taking one component. [P, Lemma 7.1] already uses periodic landing points followed by preperiodic model parameters in its constructed family. We use this order of perturbations. Here isolation replaces the construction-specific contracting selection, including after an initially unspecified orbit lands. Theorem A of [P] requires pairwise disjoint critical orbits. The persistent second-step merger in §6 excludes that hypothesis. We credit [P, §2 and §8] for the model and phase arguments. We do not claim the first nonconservative examples.
- The unrestricted question is open in this work. In particular, the proof gives no general way to control two independent unassigned tails.

## Reproduction

Read [proof.md](proof.md) for the mathematical argument and [log.md](log.md) for the dated methods. In this directory run

```text
python -B verify.py
```

Compare the output with [check_output.txt](check_output.txt), allowing for native line endings. Python 3 and the standard library suffice. The script checks exact algebra at the starting parameter, negative cases and finite counts. It cannot certify analytic isolation, the existence of the tuned sets or their measure-theoretic properties. The official route is expert review. No official checker is supplied.

## Sources

- [D] R. Dujardin, [Bifurcation currents and equidistribution in parameter space](https://arxiv.org/pdf/1111.3989), §§2.1 and 3.3, Theorem 3.16 and the question following Theorem 3.17. This is the arXiv version of the survey cited by the problem. We use its account of the Buff–Epstein and Buff–Gauthier theorem.
- [AGMV] M. Astorg, T. Gauthier, N. Mihalache and G. Vigny, [Collet, Eckmann and the bifurcation measure](https://arxiv.org/pdf/1705.06114), Theorems A–D, §4 and especially Theorem 4.2 and Lemma 4.3.
- [M] C. McMullen, [Complex Dynamics and Renormalization](https://abel.math.harvard.edu/~ctm/papers/home/text/papers/real/book.pdf), Chapters 3–4 for dynamics, line fields and stability, Theorems 1.7, 8.1, 9.4 and 10.7 for the quadratic models.
- [L] M. Lyubich, [Feigenbaum–Coullet–Tresser universality and Milnor's Hairiness Conjecture](https://arxiv.org/pdf/math/9903201), §§4.1–4.3, 4.8 and Appendix 2, in particular Lemmas 4.2, 4.4–4.5, 4.16–4.17 and Theorems 4.11 and 4.13.
- [U] C. McMullen, [The Mandelbrot set is universal](https://people.math.harvard.edu/~ctm/home/text/papers/muniv/muniv.pdf), Proposition 2.1, conditions M1–M4, Theorems 3.1 and 4.1.
- [AL1] A. Avila and M. Lyubich, [Lebesgue measure of Feigenbaum Julia sets](https://arxiv.org/pdf/1504.02986), §1.1, Theorems 1.1–1.2 and the intervening construction.
- [AL2] A. Avila and M. Lyubich, [Hausdorff dimension and conformal measures of Feigenbaum Julia sets](https://webusers.imj-prg.fr/~artur.avila/HD.pdf), §§2.4 and 2.6, Lemma 2.3 and Theorem 2.9. We use the last theorem for Prado's result.
- [PRS] F. Przytycki, J. Rivera-Letelier and S. Smirnov, [Equivalence and topological invariance of conditions for non-uniform hyperbolicity in the iteration of rational maps](https://www.unige.ch/~smirnov/papers/prs-j.pdf), Main Theorem, pp. 31–32.
- [G] T. Gauthier, [Strong bifurcation loci of full Hausdorff dimension](https://arxiv.org/pdf/1103.2656), Theorem 1.4, and [Higher bifurcation currents, neutral cycles and the Mandelbrot set](https://arxiv.org/pdf/1304.0862), Theorem 3.1 and §3.3.
- [P] X. Peng, [Ergodic components of area for rational maps whose Julia set is the sphere](https://hexagonmath.org/pdf/2612.02887v1), Hexagon v1, 16 December 2026. Theorems A and C, §2, Lemma 7.1 and §8. The [version page](https://hexagonmath.org/2612.02887v1) identifies this as a primarily AI-generated preprint.
- For context only, Z. Ye, Z. Chen and X. Zhao, [No Invariant Line Fields. Part II. Rational Maps](https://hexagonmath.org/2612.05773), Hexagon, version 2 consulted. No claim of independent verification or reliance on that announcement.
