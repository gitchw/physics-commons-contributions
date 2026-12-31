# PC-9271 | Spatial tests for thermal dissipation and two local sign criteria

**Partial result for [the official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009271/).** 曹皓玮, 广州工商学院, gitchw.

[Eyink and Peng](https://arxiv.org/html/2409.13103v1) obtain a weak Euler law under a uniform second moment of a space-time Besov norm. [Denis Titov, PC-4616 #658](https://github.com/OpenRSI-Foundation/physics-commons/issues/658) gives a density estimate, an obstruction to compactness and a global energy inequality. We use his ordinary density bound with a spatially weighted change of the finite-dimensional drift. The resulting inequality tests **where** the viscous loss occurs, without assuming equilibrium.

## What the new bound says

Use the common sharp Fourier cutoff and positive thermal coefficient of the question. At $\alpha=3/4$, let $J$ be any subsequential limit of the spatially constant Itô power. For every corresponding joint limit $\rho\,dt\,dx+S$ of the raw loss $\nu|\nabla v^\nu|^2dt\,dx$, with $S$ singular, almost surely

$$
 \rho>0\text{ a.e.},\qquad \int_{\mathbb T^3} J/\rho(t,x)\,dx\le1
 \quad\text{for a.e. } t
$$

in normalized volume. At larger compatible cutoffs, the power diverges. The proof bounds joint test limits of fluctuations divided by its square root in terms of the path's total Euler loss. These results require only the original assumptions. The obstruction forces $\alpha(3+2\sigma)\le11/4$.

## When the Euler defect is nonnegative

- **Finite thermal power.** Take $\alpha=3/4$, $p,r\ge3$ and vanishing correlations of the sharp projection error with bounded continuous path tests of bounded norm support as in [§6](proof.md#6-transferring-the-finite-power-bound-to-the-euler-defect). A sufficient estimate concerns only the outer Fourier strip. Then $D=\bar M-J\,dt\,dx$, where $\bar M$ is the conditional mean of the raw limit measure given the velocity. The negative part of $D$ has a density with squared spatial $L^2$ norm bounded by $J$ times the absolutely continuous rate of total loss. In particular, if the total loss is singular in time almost surely, the law gives probability one to local dissipation.
- **One moving exceptional point.** At any compatible cutoff, assume almost surely that the limit belongs locally to space-time $L^3$ and satisfies local energy equality off one continuous trajectory meeting [§7, (17)](proof.md#7-local-sign-without-a-spectral-hypothesis). Local $1/2$-Hölder continuity suffices. Then the whole defect equals the positive time loss carried on that trajectory, without a projection-error assumption. Section 7 gives an increment test away from the trajectory. This conclusion permits nonzero loss. For a conservation theorem under stronger hypotheses see [Shvydkoy, Theorem 3.2](https://arxiv.org/pdf/0803.2056).

Both criteria include local flux integrability and simultaneous positivity on all nonnegative tests. The original exponents need not guarantee the embedding into $L^3$ used here. Neither extra criterion has been derived for arbitrary limit laws. A signed centered density can satisfy the harmonic-mean bound. **The unrestricted question remains open in this work.**

## Reading and reproduction

The [proof](proof.md) gives the assumptions, fixed references and derivations. The [methods log](log.md) records checks and limitations. No official checking program is listed. In this folder run Python 3.9 or newer, using only its standard library.

```text
python -B -S verify.py
```

Compare with [check_output.txt](check_output.txt). The checks use exact stress contractions, physical grid quadrature of the gradient projection, a Gaussian likelihood ratio and a discrete Fourier calculation of the local balance. They include negative tests for an inference from global loss alone. They do not simulate the stochastic limit or certify the proof.
