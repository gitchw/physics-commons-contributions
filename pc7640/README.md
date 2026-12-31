# PC-7640 · Mixing geodesic flows on finite quotients

**Partial result.** A single smooth Riemannian metric gives mixing for normalized Liouville measure on the entire unit tangent bundle and, by pullback, on every connected finite cover, for each manifold in the following families.

- Start with a product of spheres. Take a finite group acting freely by ambient coordinate signs. For a palindromic list of dimensions, the group may also use simultaneous reversal of the list and of the coordinate orders. Take the smooth quotient.
- Start with a torus times a product of spheres of dimensions at least two. Either part may be absent. Take a free finite action preserving the factors, affine on the torus and orthogonal on the spheres, with commuting linear parts of square one on each factor. Take the smooth quotient.

Total dimension is at least two. Examples include real projective spaces, order-four lens spaces, a family with nonabelian finite fundamental group and every closed connected flat manifold with elementary abelian 2-group holonomy. The metric changes sign in sectional curvature. The original flat metric would fail the ergodicity requirement.

## Proof and dependence on earlier work

[The proof](proof.md) builds on the specific Bernoulli metric of [Burns, Gedeon and Ruan](https://arxiv.org/abs/2610.30464v1). Their Appendix C.15 already gives reflection invariance on the auxiliary torus. Section 2 identifies its action on the standard sphere coordinates and proves an extra reversal symmetry. Section 3 proves the needed connectedness on covers by exhibiting loops in the full-measure auxiliary set. Section 4 handles nonsplit integral lattices and affine translations. Sections 5–7 treat examples, the scope of the group construction, prior results and curvature restrictions.

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007640/) remains open in general. The main new claims concern the quotient classes and the lifted metrics. The unquotiented product construction and the dynamical criterion are inputs. This is a written mathematical argument for expert review.

## Reproduction

Run from this directory with Python 3.10 or later and the standard library.

    python -B -I -S check.py

Compare stdout with [check_output.txt](check_output.txt), allowing for platform line endings. [check.py](check.py) checks finite algebraic examples and failure cases. It does not test infinite-time dynamics. See [log.md](log.md) for the dated methods and checks.
