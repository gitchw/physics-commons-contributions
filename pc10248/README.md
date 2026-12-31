# PC-10248 · Bounded groups in Newtonian final motions

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010248/)
· [Proof](proof.md) · [Methods log](log.md) · [Local checks](check_output.txt)

**Partial result.** For any N ≥ 4 and any positive masses, one can prescribe
which particles stay together in bounded blocks and which of those blocks
have the same limiting center velocity. Every such pair of partitions has
a collision-free planar realization on a future half-line. The centers
separate parabolically within each velocity group and hyperbolically across
groups. The construction works in any d ≥ 2 by inclusion in a plane.

For example, two binaries of arbitrary positive masses can separate with
center distance asymptotic to (9 M/2)^(1/3) t^(2/3), where M is the total
mass. Both internal rotations have independently prescribed nonzero signed
frequencies and phases. With one binary and two singletons, one singleton
can separate parabolically from the binary while the other separates
hyperbolically from both.

**Classification in the same sector.** Suppose every pair distance on
a future collision-free trajectory is uniformly bounded or tends to
infinity. Then every maximal bounded block has a limiting center velocity,
even without an internal minimum distance assumption. The two partitions
above follow under this hypothesis. The proof bounds the change in
velocity on an interval by the inverse square root of the minimum
separation, up to a mass-dependent constant, for the separated centers.

**Limits.** The escape labels apply to centers. Particle velocities inside
a rotating block can keep oscillating. The construction uses collinear
relative equilibria as internal limits and central configurations for
parabolic separation. It leaves the initial configuration free. It does
not classify trajectories with recurrent unbounded pairs or realize
general combinations with oscillatory or superhyperbolic motion. It makes
no assertion about generic two-sided scattering (PC-4335) or dimensions
of oscillatory sets in the three-body problem (PC-15840).

## How the construction works

Taking the mass average cancels the linear tidal term in the center
equation. Inside each block, that term acts along the label vector of
the collinear configuration. Its rotating components are constant or
second harmonic and its torque has zero mean. A periodic correction
removes it without any condition on frequency ratios. The remaining
equations admit a simultaneous contraction on a late half-line. The proof
allows unstable shape modes and controls the center and velocity errors.

## Prior results and the increment

These sources locate the problem and related results. The proof is
self-contained.

- [Huang and Xue, §1, Conjectures 1 and 2](https://arxiv.org/abs/2302.12410v1)
  pose the general final-motion question and its sublinear version. Their
  superhyperbolic construction concerns another part of the question.
- [Polimeni and Terracini, §1](https://arxiv.org/abs/2310.06360v1)
  summarize the Marchal–Saari growth dichotomy in Theorem 1.3 and treat
  expansive motions in Theorems 1.6–1.8. The position estimate with an
  O(t^(2/3)) error alone cannot be differentiated to infer velocity limits.
- [Berti, Polimeni and Terracini, Definition 1.1](https://arxiv.org/abs/2604.14948v1),
  [Wu, prescribed asymptotics, §1](https://arxiv.org/abs/2606.11509v1)
  and [Wu, profiled solutions, §1](https://arxiv.org/abs/2611.11945v1)
  treat expansion with every mutual distance tending to infinity. A
  nonsingleton bounded block violates this condition.
- [Baldomá, Fontich and Martín, Claim 1.1 and Theorem 3.3](https://arxiv.org/abs/1812.01286v1)
  give parabolic escape of one body with a bounded remainder via
  an analytic invariant torus with Diophantine frequency. Their [double-escape paper, §1 and Theorem 1.1](https://arxiv.org/abs/2401.05742v1)
  treats a Diophantine KAM torus, two sufficiently small escaping masses and specific
  equilateral and collinear limits. These are genuine overlapping cases
  at the level of motion labels.

The increment relative to these works is simultaneous realization with
arbitrarily many bounded blocks of arbitrary sizes, arbitrary positive
masses and independent limiting rotations, including parabolic separation
of multiple nonsingleton blocks in one group and simultaneous hyperbolic
separation of groups. We do not claim new all-singleton escape types,
or the quasiperiodic invariant manifolds in the torus results.

## Reproduce the checks

From the directory containing this file run

    python -B check.py

The script uses only the Python standard library. [check.py](check.py)
tests the raw forces, coordinate changes, signs, degeneracies, tidal
response, Green operators and exponent bounds. In its center tests
the displayed maxima use t^(7/3) times the center remainder and t^(8/3)
times the tidal remainder at t = u³ for u = 16, 32, 64, 128. The
sampled offsets test the vector field and need not solve the equations.
The checks include deliberately incorrect alternatives. They are
finite consistency checks, with no numerical certification of existence.
The problem is assessed by expert review.
