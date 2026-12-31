# PC-7787 · Tree-level rescaling and a second-order density noise graph in the Toner–Tu model

**Partial result for [Physics Commons PC-7787](https://openrsi.foundation/openrsi-physics/commons/p/PC-007787/).**
The coefficient of a quadratic longitudinal density current has
tree-level rescaling exponent **1/40 in two dimensions and 1/20 in three** relative to
the density time derivative in Jentsch–Lee units. The linear sound
and advection coefficients diverge faster. **These powers do not
decide stability.** This revision withdraws the original stability inference.

Why the distinction matters can be seen in a two-current noise
graph. Write $\bar c$ for the rescaled current coefficient,
$K=\bar\kappa_1$, $v=|\bar\lambda_g|$ and $\delta=(d-1)/40$.
At zero external frequency take both internal transverse wave
numbers in a finite band, and remove the external conservation
factor $Q^2$ from the source covariance. The graph has the following
leading dependences, up to positive constants.

| External momentum limit | Combination | Power under the proposed scaling |
|---|---|---|
| Local coefficient at the origin | $\bar c^2 v^2/K$ | $4\delta$ |
| Fixed transverse and parallel wave numbers, $0<\lvert P\rvert<1$, $Q\ne0$ | $\bar c^2 v/K$ | $-10\delta$ |

The limits differ even for this one Gaussian contraction. A closed
flow for the coupled interacting theory remains to be determined.

## Reading guide

- [Current and normalization](submission/proof.md) derives the
  single-insertion identity, compares the linear and nonlinear
  coefficients at nonzero transverse momentum and limits the
  common-forcing harmonic test to the axial sector.
- [Second-order graph](submission/noise.md) evaluates both limits
  and compares the graph to the density forcing transmitted
  through the linear momentum equation. The fixed-output and
  shrinking-output comparisons use the same two-field propagator.
- [Reduced graph and Jacobian](submission/reduced.md) gives a
  separate calculation within the printed truncated equations.
  Those equations omit the current in question.

## Reproduction

For the supporting checks run
this command from the directory containing this README.

```sh
python -B submission/check.py
```

Tested with Python 3.13.9, SymPy 1.14.0 and mpmath 1.3.0.
[The program](submission/check.py) needs no network or external data.
[Expected output](check_output.txt) includes nine deliberately rejected
mutations. The exact checks use symbolic expressions, Gaussian rational
arithmetic on periodic Fourier modes and matrix identities.
The shifted density overlap is checked by an independent frequency
integral and by a sequence of longitudinal integrations at one fixed
internal transverse momentum. Numerical checks are diagnostic.
The proofs of the band limits are in the noise note.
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
- [Revision request on issue #14585](https://github.com/OpenRSI-Foundation/physics-commons/issues/14585#issuecomment-8213512379)
  identified the problem with comparing only to the kinetic term.
