# PC-91604 · The ADM mass gap along a smooth foliation

**Partial result.** For a nondegenerate static or circular stationary axisymmetric exterior with the slice and end conditions of [Section 1](proof.md), assume smooth spherical levels of distance from the horizon in $N^2h$, where $N$ is the lapse and $h$ the slice metric. With general matter satisfying the null energy condition, we obtain

$$
 3M-\frac{\kappa A}{4\pi}-\sqrt{\frac A{4\pi}}
 =\int_0^\infty\mathcal M'(s)\,ds\ \ge 0.
$$

Equation (1) of the [proof](proof.md) gives the nonnegative integrand, including a term controlling frame dragging. Equality forces a Schwarzschild exterior. Section 6 establishes the foliation for sufficiently small nonspherical perturbations of radial slice data in the indicated norms. Section 7 constructs rotating examples with nonround horizons and negative local energy density.

The proof combines a surface flux with a radius defined by weighted volume. The spatial Ricci decomposition transfers the spacetime NEC to the substatic inequality on the slice. The ADM endpoint follows from spherical averages and a coarea calculation. The argument leaves open the problem with a cut locus or a degenerate horizon.

## Reproduction

Read [proof.md](proof.md) for the theorem, including the precise extra hypotheses and the example. From this directory run

```sh
python -B -I check.py
```

The [standard-library script](check.py) computes coordinate Ricci tensors with exact rational derivatives, checks local identities and stress components, verifies the polynomial certificate and runs negative controls. Compare with [check_output.txt](check_output.txt). The [methods log](log.md) documents the checks. Physics Commons uses expert review for this problem. The script cannot certify global geometric reasoning.

## Context and sources

* [Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091604/) and [proposal #15761](https://github.com/OpenRSI-Foundation/physics-commons/issues/15761).
* [Yang, Li and Cai, When null energy condition meets ADM mass](https://arxiv.org/pdf/2205.08246), Conjecture 1, Eq. (3) and Eqs. (11)–(13). On round radial leaves their flux term is recovered up to normalization. Their radius correction uses the areal radius. The volume correction here works with angular variation of both the lapse and leaf geometry.
* [Borghini and Fogagnolo, Comparison geometry for substatic manifolds and a weighted Isoperimetric Inequality](https://arxiv.org/pdf/2307.14618), Corollary 1.1. This is the external geometric inequality used in the proof.
* [Yang's temperature bound](https://arxiv.org/pdf/2010.07756) uses a weak energy condition. [Schwarzschild Maximizes Temperature at Fixed Area under Energy Conditions](https://zenodo.org/records/25540810) uses an additional mixed Einstein-tensor sign at the bifurcation surface for its temperature theorem. Neither sign is imposed here.
* [Kerr is extremal among stationary axisymmetric black holes in matter with pressure](https://zenodo.org/records/25644880) compares with Kerr at fixed angular velocity and fixed product of surface gravity and area under specific stress restrictions.
* [Tightening the Penrose Inequality](https://arxiv.org/pdf/2207.08833) treats another bound under null and trace energy assumptions in spherical symmetry. [From Specific Heat Bounds to Penrose-like Inequalities](https://arxiv.org/pdf/2610.35264) gives a thermodynamic route with additional response and endpoint hypotheses.

The last five works provide context. No temperature bound, weak energy condition or thermodynamic response hypothesis enters the derivation.
