# PC-13453 · Rational dependence on symplectic billiard momentum

[Physics Commons problem PC-13453](https://openrsi.foundation/openrsi-physics/commons/p/PC-013453/) asks for a smooth positively curved planar symplectic billiard with a differentiable first integral regular almost everywhere but no full foliation by winding invariant circles.

**Partial result.** Such an example cannot have a first integral rational in the canonical momentum $p=n_x\cdot y$ near the diagonal for almost every boundary point $x$. Here $n_x$ is the outward unit normal, and the equality to a rational function need only hold for $p$ just below $n_x\cdot x$. Both its degree and the width of that interval can depend arbitrarily on $x$. This includes polynomials of any finite degree. The unrestricted existence question remains open in this work.

The [proof](proof.md) gives a local bound. On any open arc with nowhere-zero derivative of affine curvature, **at most countably many** base points can have a nonconstant rational germ of any scalar invariant. For a differentiable invariant with nonzero differential almost everywhere, the base points admitting even a constant germ form a null and meagre set. A nonellipse has at least one such arc. For a real analytic nonellipse the countability bound for nonconstant germs holds on the whole wall.

## Method and relation to previous results

The area generating function [1] gives a symmetric identity in two wall points. Rational interpolation converts it to a polynomial identity on an algebraic curve or in the ambient plane. On a curve, the proof controls possible common factors by orders on the normalization. A comparison of powers at finite branches, followed by a degree bound for the direction of the tangent, leaves only conics. The plane case uses the diagonal of a symmetric polynomial and contact with its level curves. The wall itself can be smooth and nonalgebraic.

| Prior result or question | What the present argument changes |
| --- | --- |
| Baracco–Bernardi [2] characterize tables with a full foliation by essential invariant circles. | The proof starts with values of an invariant on short momentum intervals. It makes no assumption on how level components sit in the annulus. |
| Baracco–Bernardi–Nardi [3] treat central symmetry with a four-periodic invariant circle and a foliated side. | No symmetry, periodic circle, or side free of critical points is required. |
| Tsodikovich [4] proves local rigidity near an ellipse given periodic invariant circles of rotation $1/q$ for all $q\ge3$. | Rational here refers to the function of momentum. Proximity to an ellipse and these rotation assumptions are absent. |
| The remark in [4], Question II (bis) in [5] and the end of published Remark 2.27 in [6] ask about integrability without total integrability. | The exclusion applies even if contractible components are allowed. It gives no exclusion for general nonrational germs. |
| Polynomial rigidity for ordinary Birkhoff billiards [10] uses a different law and phase variables. | The common theme is algebraic curve geometry. The two-point symmetry and its consequences are proved directly for the symplectic law. |

## Reproduction

The argument is analytic and algebraic. Physics Commons specifies expert review. For exact sample checks from this directory use Python 3 with the standard library.

~~~text
python -B -I verify.py
~~~

Compare with [check_output.txt](check_output.txt). The tests include a translated and sheared ellipse, wrong orientation, a perturbed chord, a sign error in the diagonal coefficient, the subquadratic and quadratic branch cases, and the two-pole Laurent identity. They cannot certify the general theorem. The [work log](log.md) records the checks and limitations.

## References

1. P. Albers and S. Tabachnikov, [Introducing symplectic billiards](https://arxiv.org/pdf/1708.07395), §2.1 and §2.3.2.
2. L. Baracco and O. Bernardi, [Totally integrable symplectic billiards are ellipses](https://arxiv.org/abs/2305.19701), Advances in Mathematics 454 (2024), 109873.
3. L. Baracco, O. Bernardi and A. Nardi, [Bialy–Mironov type rigidity for centrally symmetric symplectic billiards](https://www.research.unipd.it/retrieve/9b3349fd-2410-4549-9cc8-871eb332e584/Baracco_2024_Nonlinearity_37_125025.pdf), Theorem 1.1 and Corollary 1.2.
4. D. Tsodikovich, [Local rigidity for symplectic billiards](https://arxiv.org/pdf/2501.08849v2), Theorem 1, the following remark and Definition 2.1.
5. A. Nardi, [Advances in symplectic billiards](https://dottorato.math.unipd.it/sites/default/files/tesi_Alessandra_Nardi_def_0.pdf), §1.4.1, Question II (bis).
6. L. Baracco, O. Bernardi, A. Florio and A. Nardi, [Birkhoff Attractors for Dissipative Symplectic Billiards](https://doi.org/10.1007/s10884-026-10528-9), published Remarks 2.26–2.27.
7. [Topology of Plane Algebraic Curves](https://www.imar.ro/~dmatei/snsb/algcurves4.pdf), Theorem 9.5 on normalization.
8. B. Edixhoven, D. Holmes, M. Kool and L. Taelman, [Algebraic Geometry](https://webspace.science.uu.nl/~kool0009/AG_notes.pdf), Theorem 9.4.1.
9. A. Bertram, [Complex Algebraic Geometry, Smooth Curves](https://www.math.utah.edu/~bertram/6030/12Classification.pdf), Proposition 12.1.
10. A. Glutsyuk, [On polynomially integrable Birkhoff billiards on surfaces of constant curvature](https://ems.press/content/serial-article-files/32532), JEMS 23 (2021), 995–1049.
