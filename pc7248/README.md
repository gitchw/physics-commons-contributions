# PC-7248 | Periodic directions in shrinking period windows

[Physics Commons problem PC-7248](https://openrsi.foundation/openrsi-physics/commons/p/PC-007248/)
asks for density of the lifts of closed geodesics for a C∞-generic
Riemannian metric on any closed surface. **Liu and Ures already give
an affirmative answer in Theorem B of their 23 December 2026 preprint.**
The result below uses their theorem.

## Quantitative strengthening

For a residual set of smooth metrics, every open neighborhood of a
position and unit direction contains a hyperbolic periodic vector z.
It can be chosen so that, for every 0 < ε < 1, there are c > 0 and
T₀ with the following property for every real T ≥ T₀.

- At least exp(cT) geometrically distinct hyperbolic closed geodesics
  have **least** periods strictly between T and T + exp(−c√T).
- Each can be oriented and started in that neighborhood so its
  position and unit velocity stay within exp(−cT) of the trajectory
  of z at the same times throughout |t| ≤ (1−ε)T/2.

The constants are local. The centers z form a dense set. The statement
does not give a rate for an arbitrary prescribed center, distinct
numerical lengths, or equidistribution. The metric is fixed throughout
the counting argument. Once the constants for a neighborhood are fixed,
the window statement holds for a continuum of starting times T.

[The proof](proof.md) first obtains a transverse homoclinic point in
each open set. On a section through that point the two-symbol coding
uses first returns. Changing the spacing of two excursions alters the
period by a signed contact area. Repeating this choice at N scales costs
O(N²) symbols and reduces the timing error exponentially in N. One long
run of a single symbol gives both primitivity and synchronized shadowing.

## Sources and relation to prior work

- **LU** — X. Liu and R. Ures, [A Smooth Closing Lemma for Geodesic Flows on Closed Surfaces](https://arxiv.org/abs/2612.39613v1),
  [Theorem B, p. 3](https://arxiv.org/pdf/2612.39613#page=3).
  This is the input for unrestricted smooth Riemannian density and
  bumpiness. Page 5 also announces work on hyperbolicity, conformal
  classes and equidistribution. We claim no priority for those topics.
- **CO** — G. Contreras and F. Oliveira, [Homoclinics for geodesic flows of surfaces](https://arxiv.org/abs/2205.14848),
  [Theorem A, p. 2, and the twist discussion, p. 4](https://arxiv.org/pdf/2205.14848#page=2).
  We use their finite-regularity generic conclusion about the closures
  of the homoclinic and periodic sets. Local exponential growth in a
  cumulative count near a transverse homoclinic is classical.
- **CP** — G. Contreras-Barandiarán and G. P. Paternain,
  [Genericity of geodesic flows with positive topological entropy on the two-sphere](https://www.dpmms.cam.ac.uk/~gpp24/gpe_jdg.pdf#page=10),
  Theorem 2.5, the generic jet and transversality input cited by CO.
- **FL** — A. Florio and M. Leguil, [Smooth conjugacy classes of 3D Axiom A flows](https://arxiv.org/abs/2010.04120),
  [Proposition 2.16](https://arxiv.org/pdf/2010.04120#page=20).
  They derive the contact area formula for small quadrilaterals. Section 4 gives
  the return-map calculation and the scale estimates used in this proof.
- **PS** — V. Petkov and L. Stoyanov, [Distribution of periods of closed trajectories in exponentially shrinking intervals](https://arxiv.org/abs/1008.4308).
  They study even narrower windows for hyperbolic flows under spectral
  hypotheses. Our windows are wider.
  The argument here requires no transfer-operator estimate. It gives
  joint local phase and period control with a long synchronized segment
  for generic surface metrics.

For historical context see [Question 8.3.3](https://arxiv.org/pdf/1308.5417#page=20),
[Question 8.5(1)](https://arxiv.org/pdf/2510.07680#page=56) and
[the introduction on unit tangent density](https://arxiv.org/pdf/2204.11977#page=2).
Irie's [Remark 4.2](https://arxiv.org/pdf/1508.07542#page=6) and
[discussion after Corollary 3.7](https://arxiv.org/pdf/2512.05523#page=4)
distinguish base and phase closing. The test functions in the Riemannian
statement of [Liu and Liu](https://arxiv.org/pdf/2206.15152#page=3)
come from the base. LU use [Li and Staffa, Theorem 1.1](https://arxiv.org/pdf/2205.13694#page=1)
and a wavefront estimate in [Bohr, Lefeuvre and Paternain, Corollary 4.3](https://arxiv.org/pdf/2301.07391#page=18)
to bridge the gap. The present proof invokes LU as a preprint result.

## Reproduction and limits

Physics Commons specifies expert review. To repeat the optional finite
tests from this directory, run

    python -B -I check.py

Compare stdout with [check_output.txt](check_output.txt). Standard library
only. The [checker](check.py) uses an exact affine model with branch s
in {0,1}, map ((u−s)/q, qv+s), section form −v du and return time
8−su/q for q = ±1/4. The model tests area signs, period corrections,
cyclic interactions, primitive words and failure cases. It does not
simulate a surface, verify the cited theorems or certify the proof.
See [log.md](log.md) for the dated methods record. Codex assisted with
the literature search, mathematical argument, drafting and tests.
