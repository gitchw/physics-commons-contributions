# PC-10686 · Finite-coupling replica splitting in F(R, |∇R|²) gravity

**Partial result.** I obtain a nonlinear normal-gradient profile and
explicit mixed and normal curvature contractions for the pure metric
action F(R,X), X = |∇R|². For F = U(R) − αX − βX² with α, β > 0,
a nonzero normal gradient forces infinitely many split coefficients in
these curvature contractions. The finite degree of the action therefore
does not bound the length of the replica split.

The claim is local and conditional on the regular replica branch in
[proof.md](proof.md), §§1–2. It assumes D ≥ 3, a Euclidean normal plane,
positive χ = F_R − 2 div(F_X ∇R), bounded gradients, separated radial
degrees, differentiable matching as specified there, and an analytic
kinetic law with uniform normal ellipticity **on the entire gradient
range actually traversed**, including a possible zero-index angular
mode. The entropy step uses an on-shell quotient variation with fixed
outer data. Existence of a global saddle, a boundary dual, singular
branches and general algebraic cubic Riemann gravity remain open here.

## What is new

[Dong and Lewkowycz](https://arxiv.org/pdf/1705.08453) supply the
split-Wald and extremality framework. The multiplier action is from
[Naruko, Yoshida and Mukohyama](https://arxiv.org/pdf/1512.06977).
The weighted area ∫√h χ/(4G) is consistent with Einstein-frame area.
The contribution here concerns which curvature terms actually split
at finite coupling in that framework.

- Equation (5) is solved by an inverse gradient map at finite replica
  angle. An independent angular calculation yields the same limiting
  quadrature (2). Neither calculation expands the coupling.
- Equations (11)–(13) determine geometric contractions and the combined
  entropy coefficient from q = 1 data. Section 6 proves nontruncation.
  There is no separate extrinsic anomaly for this action.
- Section 8 solves the coupled equations through degree zero on a
  transverse patch. Section 9 gives an actual local q = 1 metric with
  mean curvature 1, stationary weighted area and a normal Hessian
  trace that must change from −5/28 to −1/4 on a matching branch.

## Reproduction

From this directory run `python -B check.py` with Python 3.10 or later.
Only the standard library is used. Compare with [check_output.txt](check_output.txt).
The metric calculation uses exact rational Taylor coefficients. The
Cartesian flux, quadrature and convergence checks use floating point.
The tests include rejected alternatives and a degeneracy diagnostic.
They do not constitute an official checker or prove global existence.

See [proof.md](proof.md) for all hypotheses, derivations, sources and
limitations, [log.md](log.md) for the dated method record, and the
[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010686/)
for the broader question.
