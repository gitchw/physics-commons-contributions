# PC-91424 · How the gravity belt appears, which way it slopes, and what a tilt costs

The [original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/14096) has an [accepted all-volume solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/15235). This note addresses further questions about contacts, slope and stability. See the [proof](proof.md) for definitions and derivations.

Write $w$ for the weight at height zero, $n=V/\pi$ in unit separation, and divide the weighted pull by $2\pi G\rho$.

* **Direction.** For every positive weight pair and every volume at which a belt exists, it slopes down toward the lighter pole. It is horizontal exactly at equal weights. For $\sqrt n\le9/70$ the belt contains the midpoint in its interior.
* **Onset.** As $n$ increases to the critical $n_*(w)$ at fixed weights, the two contacts approach the critical height from opposite sides. The half-width has order $(n_*-n)^{1/2}$ and the slope jumps have order $(n_*-n)^{3/2}$. The gain from relaxing concavity at the **same volume** is asymptotic to a positive multiple of $(n_*-n)^{9/2}$. Equation (4) gives the coefficients, including the first slope correction.
* **Tilt stability.** At $\mu\ge6$, which includes all $0<n\le1/100$, measure a competitor by the secant of its area radius through the optimizer's two inner field crossings. If the secant has positive extrapolated intercepts and meets the extended optimal line within the closed slab, a slope difference $t$ costs at least $t^2/8000$. Equation (15) gives a stronger bound, including a term for central excess. The curvature modulus for the relaxed chord objective has sharp leading scale $\mu/12$ as $\mu\to\infty$. This last sharpness concerns the infimum over positive lines and pivots, without asserting sharpness of the physical loss estimate.

Neither the midpoint nor the stability threshold requires a positive lower bound on the smaller weight. The onset expansion holds at each fixed weight. The tilt estimate does not control arbitrary perturbations of both intercepts. No elementary formula for both contacts at every volume is claimed.

## What was already established

| Source | Input and distinction |
|---|---|
| [Zhang and Cui, proposal note](https://github.com/DelicateNorman/gravity-opposite-poles/blob/15296f0f114b312759b380eaac514756a4e6aa04/proof.md) | Equal-weight solution, chord relaxation and integrated tilt identity. Here the tilt varies about any pivot in the closed slab, and the bound is uniform in the weights. |
| [Han, #15235](https://github.com/OpenRSI-Foundation/physics-commons/issues/15235) | Uniqueness at all volumes, one-belt theorem, critical double inflection, transverse joins, moments and strict stability of a stationary line. The present results use these facts for an onset expansion and a direction theorem. The quantitative curvature estimate also covers lines away from stationarity in the stated multiplier range. |
| [Xie, #15364](https://github.com/OpenRSI-Foundation/physics-commons/issues/15364) and [pinned proof](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91424/submission/proof.md) | Thin-body intercept equivalents, gains against restricted families and a Hessian bound on a localized rectangle of capped lines for sufficiently small volumes with weights bounded away from zero. Here the onset is at positive volume. The stability estimate uses a fixed secant relaxation, an explicit threshold and unrestricted positive weights. |

The [proof](proof.md) links to the specific parts of Han's work on which it depends. No new formal verification of that work is claimed.

## Reproduction

From this folder, using Python 3.13.9, SymPy 1.14.0 and mpmath 1.3.0, run

~~~sh
python -B verify.py
python -B examples.py
~~~

[verify.py](verify.py) checks polynomial moments, the quartic and its squared integral, derivative identities, rational comparisons, a separate coarser bound and four negative controls. [examples.py](examples.py) checks four near-onset cases by solving the two moment equations with 55-digit arithmetic and 12-node Gauss–Legendre quadrature. The displayed ratios compare the multiplier displacement, slope jumps and **common-multiplier** loss with their leading terms. The fixed-volume adjustment is proved analytically. These local diagnostics do not certify the proof. See [output](check_output.txt) and [work log](log.md).
