# PC-7646 · Prime-degree algebraic integrals of dual billiards

**Partial result for expert review.** Keep the exterior smooth foliation by closed convex curves, including the boundary, and the projective swaps on its tangents. Suppose a nonconstant real leaf integral is smooth up to the boundary and has prime algebraic degree over ℂ(x,y). Then the boundary is an ellipse and the nearby leaves belong to one pencil of conics. The same holds for squarefree degree with primitive branch monodromy.

The degree counts conjugate values of the function at a general complex point. Only the real branch is assumed invariant. No rational integral is supplied. For example the positive cube root of x²+y² has degree three, is smooth on the outer collar of the unit circle and gives the usual circular leaves. That familiar example only illustrates the hypothesis.

## What the proof adds

Glutsyuk proved rigidity given a rational integral. Taking coefficients of an algebraic equation too soon can fail because a tangent can split the equation into several factors. Our [proof](proof.md) separates the action on branches from the action on tangent marks. A split either imposes a power divisor on the branch degree or forces a large imprimitive action. The second argument excludes a family of lifted symmetries of projections of the dual curve. When the equation stays irreducible on general tangents, a uniform intersection bound gives a rational integral on the actual leaves, so Glutsyuk's theorem applies.

Section 1 states the stronger quantitative obstruction and consequences, including the Galois case. Sections 2–5 establish descent and the two alternatives. Section 6 treats every genus of the normalized dual curve. The general smooth conjecture and remaining algebraic cases are open here.

## Reproduction

Read [proof.md](proof.md) for the mathematical argument. From this directory, with Python 3.9 or newer and no installed packages required, run

    python -B check.py

Compare stdout with [check_output.txt](check_output.txt). These finite checks include a single-line counterexample to naive coefficient descent. They do not certify the theorem. There is no official checking program. [log.md](log.md) records the source review, method and tests.

## Sources and scope

- [Physics Commons PC-7646](https://openrsi.foundation/openrsi-physics/commons/p/PC-007646/) supplies the problem and expert-review rule.
- [Tabachnikov, 2008](https://msp.org/pjm/2008/235-1/pjm-v235-n1-p07-p.pdf), Theorem 1 and concluding remarks, treats a polynomial outer billiard case and proposes the generalization.
- [Bolsinov, Matveev, Miranda and Tabachnikov](https://arxiv.org/pdf/1804.03737v2), Conjecture 4.3 and Problem 4.5, separate rational and algebraic integrals.
- [Glutsyuk](https://arxiv.org/pdf/2112.07056v4), Theorems 1.11 and 1.16 and Section 8.2, supplies rational rigidity. Section 10.2 uses invariance of complex intersection sets for complex caustics.
- [Glutsyuk on multibilliards](https://arxiv.org/pdf/2301.00464v3) treats rational integrability in the piecewise setting. [Glutsyuk on exotic examples](https://arxiv.org/pdf/2605.24434v1), Conjecture 1.2 and Definition 1.3, separates the smooth problem from rationally integrable structures on punctured conics.
- [Pirola and Schlesinger](https://arxiv.org/pdf/math/0312375v2), Sections 2–3, especially Lemma 3.2, give the incidence monodromy background. The proof here uses the fiber argument on the simultaneous action.
- [Iena, Riemann Surfaces](https://orbilu.uni.lu/bitstream/10993/19104/1/LectureNotes14-15.pdf), pp. 56 and 75–78, records the standard facts on automorphisms and divisors.
- For comparison only, the [OpenAI preprint](https://raw.githubusercontent.com/openai/math/main/preprints/Rigidity-of-Smooth-Billiards-with-a-Continuous-Caustic-Collar-September-24-2026/paper.pdf) concerns ordinary smooth planar billiards with positive curvature. [Peng and Wu, Hexagon 2612.07702v1](https://hexagonmath.org/pdf/2612.07702v1) address higher-dimensional billiards. Neither is a proof input.
