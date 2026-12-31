# PC-15048 · A conditional transport law and a singular roll limit

**Partial result.** For actual steady reflection rolls of the infinite-Prandtl equations on fixed periods $2,2$, a fixed margin above 75% of the viscous dissipation in the first double sine mode suffices for $Nu\gtrsim Ra^{1/3}$. A second criterion uses only finitely many coefficients near a universal profile.

For half-turn symmetric cells, suppose the normalized streamfunction is bounded below by a fixed positive multiple of the product of the distances to the nearest vertical and horizontal edges. Then $Nu\asymp Ra^{1/3}$ and the shape converges strongly in $H^2$ to a unique variational core. The normalized velocity gradient has fourth moment at least $c\log Ra$. This rules out a uniformly smooth normalized limit in this class.

We also construct approximate rolls with the full heat equation, a growing block of exact Stokes modes and a relative Stokes error tending to zero. **Existence of an exact family at arbitrarily large Rayleigh numbers remains open.**

## Reading and checking

- [Proof](proof.md) gives all hypotheses, the localized test, a conjugate heat flux estimate, the convex core problem, the corner estimates and the projected construction.
- [Methods log](log.md) records the literature and checks.
- Run `python -B verify.py` here with Python 3. The [standard-library checks](verify.py) cover signs, side-kernel identities and error exponents, including five negative controls. Compare with [recorded output](check_output.txt). Floating-point checks are illustrative only. The proof is analytical. The problem is subject to expert review.

## Sources and priority

The [official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015048/) cites [Ding, Jin, Li and Wen](https://arxiv.org/abs/2612.03184), who obtain the general $2/5$ upper exponent. [Jiménez and Zufiria](https://torroja.dmt.upm.es/pubs/1900s/jim_zufi_87.pdf) already predict the nonlinear boundary condition and the corner power. The proof supplies a conditional convergence theorem, including a rate, and a controlled approximation to the feedback equation. See also the [cellular transport estimates of Novikov, Papanicolaou and Ryzhik](https://math.stanford.edu/~ryzhik/eff-diff.pdf) and the comparisons in Section 9 of the proof.
