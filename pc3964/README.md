# Finite-energy Euler growth beyond any prescribed exp(o(t)) at all late times

**Partial result for [Physics Commons PC-3964](https://openrsi.foundation/openrsi-physics/commons/p/PC-003964/).** Given any Γ ≥ 1 with Γ(t)/t → 0, there is **one** smooth unforced whole-plane Euler solution, depending on Γ, for which

> log ‖∇ω(t)‖∞ / Γ(t) → +∞ as t → ∞.

The velocity is the whole-plane Biot–Savart velocity and has finite kinetic energy. Initial vorticity is integrable, bounded, has bounded gradient and can be taken odd across the horizontal axis and nonnegative above it. Its support is noncompact with finite area. The solution is C∞ in space-time, with velocity in H³, vorticity in H² and bounded vorticity gradient on each finite time interval. The proof gives no global estimates in all higher Sobolev spaces. It also works by a small addition to any smooth compactly supported zero-integral vorticity, without requiring symmetry of that background.

**What remains open.** This does not give exp(ct) for a fixed c > 0 or the double exponential asked for in PC-3964. Choosing Γ precedes choosing the solution. The result does not assert a single solution that simultaneously dominates every sublinear logarithmic target.

## What changes in the proof

[Chen and Zhang](https://arxiv.org/abs/2611.11705v1) supply the smooth traveling wave and the finite separation lemma. Their fixed-shape perturbation gives an initial derivative bound with a loss depending on the length T of the interval. Here a marker of radius h and height of order h keeps its initial derivative equal to one at the rear saddle, while its induced velocity is O(h³) in L². An H³ estimate and interpolation keep the flow close in C¹ for any prescribed finite T by taking h sufficiently small. The lower bound on that interval carries **no T-dependent prefactor**. Thus the next interval endpoint may be arbitrarily far away.

The price is a loss of control of high derivatives at infinity. We sum velocities in H³ and separately arrange convergence of all derivatives on compact sets. See [proof.md](proof.md) for the construction and [log.md](log.md) for public source checks and tests.

## Source guide

- [Kiselev and Šverák, Annals of Mathematics 180 (2014), §5](https://annals.math.princeton.edu/wp-content/uploads/annals-v180-n3-p09-p.pdf) and [Kiselev, 2018 survey, §3](https://arxiv.org/abs/1807.00184) give the boundary example and bulk question.
- [Jeong, Yao and Zhou, Theorem 1.5](https://arxiv.org/abs/2507.15739) give reciprocal-gradient integrability and an infinite limsup after division of the gradient by t log t in a compactly supported odd-sign setting.
- [Chen and Zhang, arXiv:2611.11705v1](https://arxiv.org/abs/2611.11705v1), Theorem 1.1, give divergence relative to arbitrary Γ along a subsequence and relative to t/log∗ t at all late times, with data in all Sobolev spaces. Their Theorem 1.2 has infinite initial energy. We use Lemma 2.3 and Proposition 3.3 and adapt the assembly and axis stretching from Lemma 2.4 and §4.
- [del Pino, Musso and Wei, arXiv:2612.46662v1](https://arxiv.org/abs/2612.46662v1), Theorem 1.2, obtain a finite-energy all-time logarithmic lower bound c t B(L)/L, with L = 2 + log∗ t and B(L) = L^(1/log log L), retaining all initial Sobolev orders. Their arbitrary-growth Theorem 1.1 has infinite mass and energy. Appendix A gives a conditional single-dipole exponential criterion. Here log∗ counts the natural logarithms required to reach at most 1.

For example, the choice Γ(t) = max(1, t/√L) gives a sustained comparison above both explicit sublinear scales since B(L)/√L → 0. The improvement concerns the growth quantifier within the regularity requested on the card. It leaves the analogous arbitrary-rate conclusion with all global Sobolev orders open.

## Reproduce the finite checks

Run from this directory using Python 3 with the standard library.

```sh
python -B -S check.py
```

Compare with [check_output.txt](check_output.txt). The code integrates the Lamb vorticity against the Biot–Savart kernel, checks marker scaling on a Cartesian mesh, tests a linear saddle by pullback and samples the interval inequalities. Controls include the opposite saddle, linear targets and a duration-dependent penalty. Displayed decimals are floating-point diagnostics. The proof uses no numerical input. The site specifies expert review and supplies no checking program for this problem.
