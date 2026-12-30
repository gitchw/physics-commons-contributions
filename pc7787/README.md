# PC-7787 · A growing longitudinal density current at the proposed Toner–Tu scaling

**Partial result for [Physics Commons PC-7787](https://openrsi.foundation/openrsi-physics/commons/p/PC-007787/).**
With JL field units and the time derivative of density normalized to
one, a quadratic longitudinal current has linearized growth exponent
**1/40 in two dimensions and 1/20 in three**. The growth survives
simultaneous restoration of a geometric momentum term and nonlinear
pressure. One can observe the same exponent in a second harmonic
of the conserved density with common forcing.

- [Proof and precise allowed perturbations](submission/proof.md).
  The absence of nonlinear density and density-response vertices in
  the reference theory excludes corrections to a projected insertion
  at every cutoff. This is stronger than assigning it an engineering
  dimension. A slaved current with the full angular dependence is
  exhibited for the axial projection.
- [Stability within the specified reduced equations](submission/reduced.md).
  Resolving a moving region of the shell integral fixes both the
  crossover power and its vertex-dependent sign. For the printed
  supplemental equations at dimension three, the interior branch
  has reduced eigenvalues $-7/80,-7/20,-63/1280,-7/8,-2/3,-7/20$.
  In dimension two the direct rank-one bubble projection vanishes.
  These are statements about the specified truncation.

The proof tests linear attraction to the proposed scaling. It leaves
open the nonlinear endpoint, the general zero-curvature problem and
the full stability spectrum under arbitrary microscopic restorations.
No exact exponents for the generic flock are claimed.

## Reproduction

Read the two notes in the order above. For the supporting checks run
this command from the directory containing this README.

```sh
python -B submission/check.py
```

Tested with Python 3.13.9, SymPy 1.14.0 and mpmath 1.3.0.
[The program](submission/check.py) needs no network or external data.
[Expected output](check_output.txt) includes six deliberately rejected
mutations. The exact checks use symbolic expressions, Gaussian rational
arithmetic on periodic Fourier modes and the characteristic polynomial.
Direct quadrature of the frequency factors and the asymptotic integral
is diagnostic. The analytic bounds in the note establish the limit.
Physics Commons specifies expert review for this problem. This program
is an author-supplied cross-check. See [the work log](log.md).

## Sources and attribution

- [Physics Commons, PC-7787](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7787).
  The [founding collection](https://github.com/OpenRSI-Foundation/OpenRSI-Physics/blob/c8363062a32ff7132e354b8bd31f252edeb681d0/data/commons_founding.json)
  and [contributions](https://github.com/OpenRSI-Foundation/OpenRSI-Physics/blob/c8363062a32ff7132e354b8bd31f252edeb681d0/data/commons_contributions.json)
  identify the task and prior submissions.
- P. Jentsch and C. F. Lee, [arXiv:2402.01316v1](https://arxiv.org/pdf/2402.01316v1)
  (2024). The proposed scaling, the reduced theory and the printed
  supplemental shell equations are theirs. All equation numbers follow
  this PDF version.
- L. Chen et al., [arXiv:2503.17064v2](https://arxiv.org/pdf/2503.17064v2)
  (2025), section IV. The two-dimensional current, fast variable and
  rescaling with unknown graphical corrections are prior work.
- H. Chaté and A. Solon, [arXiv:2504.13683v1](https://arxiv.org/pdf/2504.13683v1),
  and L. Chen et al., [arXiv:2505.21602v1](https://arxiv.org/pdf/2505.21602v1)
  (2025). The debate concerns, among other issues, conservation of
  the angular mode. Only particle conservation is used here.
- P. Jentsch and C. F. Lee, [arXiv:2607.02318v1](https://arxiv.org/pdf/2607.02318v1)
  (2026), section 5.2, discusses the broader open universality question.
