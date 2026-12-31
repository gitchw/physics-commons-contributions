# PC-7248 | Synchronized periodic directions with prescribed return statistics

[Physics Commons PC-7248](https://openrsi.foundation/openrsi-physics/commons/p/PC-007248/)
has an affirmative answer in Liu and Ures [LU, Theorem B]. We use that
result for smooth Riemannian metrics on a closed surface.

**Correction to the first version.** The counting comparison omitted
Stoyanov [S]. On our own three-dimensional contact basic set the earlier
spectral results already give exponentially many primitive orbits in
(T, T + exp(−aT)), a **narrower** window than exp(−c√T). We withdraw the
claim of an improvement in window size or multiplicity. Even synchronized
shadowing in an exponential window follows from exponential mixing and
a gluing argument. [Section 7](proof.md#7-what-the-existing-spectral-and-mixing-results-give)
gives that deduction uniformly for arbitrary points of the coded section,
including a different reference for each T.

## What the construction adds

For C∞-generic metrics every nonempty phase open set U has a fixed
two-symbol first return on a section in U and a periodic vector z
coded by zeros, of least period R. Fix 0 < ε < 1. For each sufficiently
large real T there are exponentially many families indexed by a freely
specified word of length floor(bT) starting and ending in 1.

**Within each family**, fix the number of returns and all symbols except
for O(√T) predetermined binary choices. Each moves one isolated 1 by a
fixed number of places. All choices have identical cyclic occurrence
counts for every word up to length floor(γ log T). For **every** u in
[0,R], one can then choose a primitive orbit of least period in

    (T + u, T + u + exp(−c√T))

which stays within exp(−cT) of z's trajectory at the same times throughout
|t| ≤ (1−ε)T/2. Distinct indexing words give distinct oriented orbits.
The constants b, γ, c are positive and local. Position and oriented
velocity are controlled together. No rate at an arbitrary point of the
whole unit tangent bundle or distinctness of all lengths is claimed.

[Sections 3–6](proof.md) derive the period changes from contact areas.
Starting the spacings at logarithmic length and providing more copies
at the first spacing preserves the short word counts. The orders √T
and log T are sharp for the stated precision and fixed interval in this
coding. The coding constraints are the proposed increment. They concern
one fixed return model, with no assertion that other methods cannot
achieve them.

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
- **S** — L. Stoyanov, [Spectra of Ruelle transfer operators for Axiom A flows](https://arxiv.org/abs/0810.1126),
  [Corollaries 1.2, 1.4 and 1.5](https://arxiv.org/pdf/0810.1126#page=2)
  and [Corollary 6.2](https://arxiv.org/pdf/0810.1126#page=25).
  The smooth contact flow has one stable and one unstable dimension
  on this basic set. Corollary 1.4 gives the count by subtraction,
  and Corollary 1.5 supplies the mixing estimate used in Section 7.
- **PS** — V. Petkov and L. Stoyanov, [Distribution of periods of closed trajectories in exponentially shrinking intervals](https://arxiv.org/abs/1008.4308),
  [§6, Theorem 5](https://arxiv.org/pdf/1008.4308#page=20).
  We credit the exponential-window count to this earlier method and S.
  The transfer estimate comes from S with potential zero. PS §6 assumes
  an ambient Axiom A flow, which we do not assume. We use S, Corollary
  1.4 directly on the basic set for the actual count.
- **CG** — V. Climenhaga, [SRB and equilibrium measures via dimension theory, (1.5)](https://arxiv.org/pdf/2009.09260#page=3),
  for the Gibbs lower bound on Bowen balls.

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
cyclic interactions, primitive words, retiming at fixed counts and failure
cases. A finite enumeration checks the power exclusion used in Section 7. It does not
simulate a surface, verify the cited theorems or certify the proof.
See [log.md](log.md) for the dated methods record. Codex assisted with
the literature search, mathematical argument, drafting and tests.
