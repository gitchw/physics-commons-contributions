# PC-8280 · First trough contact at fixed vorticity

**Partial result for [Physics Commons PC-8280](https://openrsi.foundation/openrsi-physics/commons/p/PC-008280/).** Fix wavelength, conformal mean depth and vorticity along each branch. Use $\gamma=V_X-U_Y<0$ and the positive laminar surface velocity. Let $h=kH$, $\nu=gk/\gamma^2$, where $k$ is the wavenumber and $H$ the conformal mean depth.

The [proof](proof.md) gives two sufficient parameter regions for the **first** loss of physical injectivity on the symmetric one-crest branch of Constantin, Strauss and Vărvărucă. Both start with an interior critical line. In each region a regular embedded overhang precedes tangential self-contact above the trough. The surface speed stays positive through contact, even though there is stagnation inside the fluid.

| Region | Additional conclusions |
|---|---|
| All sufficiently large finite $h$ and all sufficiently small positive $\nu$, independently | Monotone speed and flux, unique quadratic contact pair per period, then transverse intersections. Exactly one center and one saddle in the fluid on each nonflat wave through contact. |
| $\lvert h-2\rvert<\delta$, $0<\nu<1/6+\delta$ for some common $\delta>0$ | A normalized flux drop strictly between $1/10$ and $1/5$ at first contact, squared surface speed above $0.66$, negative bed velocity, a unique trough saddle and at least one crest center. Uses CH v2. |

In the first region, as $(\nu,e^{-2h})\to(0,0)$, the speed increase from bifurcation to first contact tends to a constant in $(0.5211932,0.5211933)$ in units $|\gamma|/k$. The laboratory current convention sets the bed mean to zero. The critical layer reconnects **after** the first vertical tangent and **before** contact. Its speed separation from the vertical-tangent event is asymptotic to $\nu^2/(8\sqrt2)$ in these units.

The neighborhood sizes are not computed. These results do not decide arbitrary finite input pairs outside the explicitly covered slice, or prove an alternative with a 120-degree crest.

## Relation to earlier work

- The listed example at $h=2$, $\nu=1/25$ is covered by CH v1. CH v2 already covers $h=2$ and $0<\nu\le1/6$. Theorem B uses the uniform rescaled validation through $\nu=0$, including invertibility and geometry estimates, to perturb the **independent** depth ratio and extend past the upper edge. A dilation preserving $kH$ would leave that ratio unchanged. The bed sign argument also works at positive contact flux.
- HW gives zero-gravity profiles and linearized invertibility. Gonçalves constructs a curve at fixed dimensionless gravity $G$ with varying dimensionless vorticity $\Omega$, and describes the local behavior at vertical tangents. Theorem A keeps $G/\Omega^2=gk/\gamma^2$ and the conformal depth ratio fixed throughout each continuation. The constant height mode in the deep linearization becomes a scalar velocity variable. This yields an ordered CSV branch, the contact speed asymptotics and a global count of interior zeros and critical-layer connections. Theorem A uses no computer-assisted existence theorem.
- The geometric variable at contact is the interior minimum of the horizontal gap to the trough axis. A vertical tangent can occur while this gap is positive. At the double point there are two boundary preimages, with opposite vertical velocities.

## Verification

Read [proof.md](proof.md) for the analytic arguments and [log.md](log.md) for the scope of checks. Run the following from this directory using Python 3 with the standard library.

~~~text
python -B check.py
~~~

Compare with [check_output.txt](check_output.txt). The [script](check.py) uses rational Taylor enclosures for the limiting contact constant, verifies algebraic identities, checks consequences of the transcribed CH table entries, and runs five rejection tests. It does not certify the PDE proof or repeat the authors' interval computations. Commons specifies expert review and supplies no checking program.

## References

The labels and equation numbers in the proof use the linked versions.

1. **CSV** · A. Constantin, W. Strauss and E. Vărvărucă, [Global bifurcation of steady gravity water waves with critical layers](https://arxiv.org/abs/1407.0092v1), Theorems 1, 3–6, Lemma 2 and §6. The original problem and continuation framework.
2. **HW** · V. M. Hur and M. H. Wheeler, [Overhanging and touching waves in constant vorticity flows](https://arxiv.org/abs/2107.14014v2), §§2–5, especially (19), (28), Lemma 6 and Appendix A. Exact arc and isomorphism used in §3.
3. F. Gonçalves, [Gravity Water Waves over Constant Vorticity Flows: From Laminar Flows to Touching Waves](https://link.springer.com/article/10.1007/s42286-025-00127-4), §§2–5, Theorems 8 and 10 and Proposition 15.
4. **CH** · M. Cadiot and S. V. Haziot, *Global Bifurcation and the Constructive Existence of Overhanging Periodic Steady Water Waves*, [v1](https://arxiv.org/pdf/2607.13567v1), Theorem 8.4, and [v2](https://arxiv.org/abs/2607.13567v2), especially (3.10), Lemma 4.12, §8, Theorem 9.5 with its proof and Tables 1, 3, 6.

Additional context checked for scope and priority included [the rotating-patch paper](https://arxiv.org/abs/1712.03085), [the water-wave survey](https://arxiv.org/abs/2109.09208), [Weber's Oberwolfach report, p. 1248](https://publications.mfo.de/bitstream/handle/mfo/4337/OWR_2025_24.pdf?isAllowed=y&sequence=1) and [the subsequent CH stability preprint](https://arxiv.org/abs/2612.39198).
