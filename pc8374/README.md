# PC-8374 · Quantizing bounded quadratic Hénon orbits near the saddle-center

**Partial result.** Fix any sufficiently small h > 0 and use

    f(x,y) = (2x + x² − h⁴ − y, x).

Let B be the entire set of bounded two-sided orbits. Let Dₙ denote mean nearest W₁ error for n centers, using normalized area on the indicated set and Euclidean distance in the original plane.

* An invariant compact family G of circles leaves at most a C exp(−c/h) fraction of B uncovered. At every resolution, n actual orbit laws cover all the laws on G within C h²/n. For this fixed map, high emergence on any bounded invariant set of positive area would have to persist on its part outside G.
* On B the error lies between c h²/n and C h²(1/n + exp(−c/h)). Moreover n Dₙ(B)/h² tends to the explicit constant in (15) as h → 0, n → ∞ and n exp(−c/h) → 0. The same limit on G needs no relation between h and n. The diagnostic quadrature gives L around 0.481.
* The area of B is h⁵ (24√2/5 − 2√2 h²/7 + O(h⁴)). At fixed h, every positive-area invariant subset of G has a finite, strictly positive limit of n times its own mean error.

The full-set upper estimate has a residual term at fixed h. The existence of a conservative Hénon example with superpolynomial emergence remains open, even for the exceptional region here. No effective threshold h₀ is claimed.

## Method and sources

[Proof and references](proof.md) gives the details. The recurrence places all bounded orbits in a common scaled box. An exponentially accurate Hamiltonian interpolation controls escape outside its saddle loop. A quantitative invariant-circle construction gives an inner area estimate. Differentiating the normalized travel time gives an integrable speed bound even at the separatrix. A one-dimensional quantile calculation and a localization argument recover the sharp coefficient in the original geometry.

The [official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008374/) and [Berger's survey, §3.5](https://arxiv.org/html/2609.28264v1) set the scope. See §10 of the proof for the relationship to prior KAM, quantization, bounded-area and emergence results, including the different question on the standard map.

## Reproduce the finite checks

From this directory use Python 3.10 or newer with the standard library.

    python -B -I check.py

Compare with [check_output.txt](check_output.txt). The script uses exact fractions for selected algebraic checks and floating point for the oscillator diagnostics. It tests deliberately incorrect alternatives. Last digits can depend on the math library. [log.md](log.md) records searches, checks and limits.

This problem has expert review. No official checker is supplied. The script gives no certified numerical value of L, does not iterate for infinite time and cannot verify the analytic theorem. The proof is the basis of the result.
