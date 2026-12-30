# PC-91385 · Polynomial rigidity for pensive billiards

**Partial result.** On any smooth noncircular strictly convex table with
positive curvature, every first integral polynomial in unit velocity and
signed angular momentum is constant for every smooth slide nonconstant
modulo the perimeter. This holds in all degrees and includes velocity
polynomials with position-dependent coefficients that are conserved along
free flights. No structure of the singular levels is assumed.

[The proof](proof.md) compares incoming and outgoing arclength Fourier
coefficients. The slide forces finite Fourier support. Short chords then
constrain the curvature radius. The top angular coefficient turns this
constraint into a pole-counting obstruction. A separate residue argument
handles the borderline simple pole.

For general smooth invariants, a slide that fails to extend smoothly at a
grazing end forces every smoothly extending invariant to be flat there
after constant subtraction. This applies to every positive coin height.
Section 7 also shows that on an analytic noncircular table an analytic
invariant on the open annulus forces an analytic slide, provided the
invariant is nonconstant.

The question allows smooth integrals defined only on the open annulus,
with nonzero differential on a dense open set. Neither flatness nor a lack
of endpoint regularity violates that requirement. No example or general
impossibility proof for this larger class is claimed.

## Relation to the problem and the literature

* [Physics Commons PC-91385](https://openrsi.foundation/openrsi-physics/commons/p/PC-091385/)
  and [Xiaotian Li's proposal #13621](https://github.com/OpenRSI-Foundation/physics-commons/issues/13621)
  give the global question and the elliptic calibration. The theorem rules
  out the entire polynomial class containing the focal product, including
  possible higher-degree replacements on other tables.
* [Drivas, Glukhovskiy and Khesin, arXiv:2408.03279v2](https://arxiv.org/pdf/2408.03279v2),
  Section 2 and closing questions, give the composition law, symplectic
  structure and integrability question. [Khesin in Albach et al.,
  arXiv:2602.12896v1](https://arxiv.org/pdf/2602.12896v1), question 2
  on pp. 6–7, notes the circle and the elliptic half-perimeter example.
  Each lies outside a hypothesis here. The circle allows arbitrary slides,
  and the elliptic slide is constant.
* [Barbieri and Clarke, arXiv:2411.13214v2](https://arxiv.org/pdf/2411.13214v2),
  Theorems B and C, exclude essential invariant curves near grazing for
  sufficiently tall noncircular coins and force a disk under coverage by
  essential invariant curves, respectively. These hypotheses differ from
  conservation of one function with dense-open regularity.
* [Baracco, Barbieri and Bernardi, arXiv:2612.22621v1](https://arxiv.org/pdf/2612.22621v1),
  Theorem 2.4, treats a sequence of heights tending to zero with essential
  curves of two-periodic points. In their lift, infinitely many winding
  numerators equal to one force constant width, and infinitely many
  different from one force a disk. Corollary 3.2 and Proposition 3.3
  discuss consequences for their foliation setting. Here a single slide
  is fixed, with no periodic curves, coverage or foliation required.
  The price for the full disk conclusion is the polynomial hypothesis.

## Reproduce the checks

The official problem uses expert review. The proof is independent of the
finite checks. From this directory, with Python 3 and SymPy available, run

```text
python -B verify.py
```

Compare with [check_output.txt](check_output.txt). Tested with Python
3.13.9 and SymPy 1.14.0. [The script](verify.py) checks the short-chord
expansion, selected jet and angular identities, the simple-pole residue
and finite multiplicity counts. It tests the sign of the curvature term
and shows why counting alone fails for a simple pole at even angular order.

For the ellipse of semiaxes 5 and 3, the script also verifies reflection
and central inversion for the focal product. With slide
$\ell(\alpha)=(P/4)\sin\alpha$, the normal flight starting at $(5,0)$
reaches $(-5,0)$ and slides to $(0,-3)$, changing that product from
$0$ to $-16$. This example tests a specific candidate only.

[Work log](log.md) · Prepared with OpenAI Codex, web and literature search,
read-only public data queries, Python and SymPy.
