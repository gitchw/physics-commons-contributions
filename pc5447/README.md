# PC-5447 · Area concentration for narrowing spherical bands

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005447/) · [Proof](proof.md) · [Work log](log.md)

For every fixed $0<\beta<1$, $t>0$ and $\epsilon>0$, write $A$ for the area of the **largest-diameter** component and $a=4\pi\varphi(1,t)$. The result is

$$
\mathbb P(|A-a|\ge\epsilon)\le \exp(-c\ell^{(1+\beta)/2})
$$

for all sufficiently large $\ell$. This gives the requested estimate for $\delta\ge(1-\beta)/2$. The smaller positive values of $\delta$ remain open when $0<\epsilon<a$.

## What changes

[Muirhead and Wigman](https://arxiv.org/pdf/2406.09659v2), Theorems 1.4 and 1.5, give powers $\beta-\eta$ for the absolute deviation (any $\eta>0$) and $4\beta/3$ for the upper tail. Their paragraph after Theorem 1.4 asks about surface order. Here are the separate estimates in the original model.

| Event | Upper bound | Reverse bound for the strict event |
| --- | --- | --- |
| $A\le a-\epsilon$ | $\exp(-c\ell^{(1+\beta)/2})$ | $\exp(-C\ell)$ if $\epsilon<a$ |
| $A\ge a+\epsilon$ | $\exp(-c\ell^{1+\beta})$ | $\exp(-C\ell^{1+\beta})$ if $\epsilon<4\pi-a$ |

The reverse bounds are lower bounds on probability. They determine the upper-tail power in the interior. For deficits they leave a gap to power one. If $\epsilon\ge a$, only the upper deviation can occur.

## How to check the argument

1. Section 2 averages a continuous approximation to the event of reaching a given distance. Harmonic extension bounds its sensitivity to the Gaussian coefficients. Fixed radii in wavelength units suffice for excess area.
2. For a deficit, the radius grows slowly in wavelength units. Section 3 bounds simultaneous crossings in the high excursion using Gaussian interpolation. The integral of the smaller of two covariance bounds, evaluated in (10), determines the power. The extra estimate (10a) shows how the bound changes across intermediate radii.
3. Section 4 converts missing area to lengths of coordinate projections of high components, using the small sides of regular level curves. This step identifies the component selected by diameter.
4. Section 5 rescales the Gaussian coefficients for the upper-tail reverse bound. For deficits it raises the field on latitude circles by shifting zonal coefficients. This adapts the barrier idea in Muirhead and Wigman, Proposition 7.1, to a covariance that changes sign.

The argument is analytic. No computation, simulation, external dataset or checking program is needed. All laws being estimated are those of the given spherical field. Independent copies in the proof occur in comparison identities and probability bounds.

## Sources and scope

* [Muirhead and Wigman, original proposal](https://arxiv.org/pdf/2406.09659v1) and [revised paper](https://arxiv.org/pdf/2406.09659v2). The proof lists each input with its number in the revision.
* [Muirhead, A sprinkled decoupling inequality for Gaussian processes and applications](https://arxiv.org/pdf/2302.06309) gives context for the comparison step. Inequality (7) is proved here directly.
* [NIST DLMF, equation 18.15.4_5](https://dlmf.nist.gov/18.15.E4_5) gives the fixed-angle asymptotic used in (12).
* The later [sign-balance paper](https://arxiv.org/abs/2604.22567) concerns volumes of entire excursions. Related Commons results deal with [planar random-wave arms](https://github.com/OpenRSI-Foundation/physics-commons/issues/4069) and the [Bargmann–Fock unbounded component in dimension at least three](https://github.com/OpenRSI-Foundation/physics-commons/issues/1735). Neither result is used as an input here.

AI assistance included mathematical development, source checks and drafting with OpenAI Codex. The argument is provided for expert review.
