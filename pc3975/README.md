# PC-3975 · Selection for moving monotone vortex cores

**Partial result.** For the [fixed-data Navier friction problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003975/), a finite set of separated circular cores may move through the domain. In each translating disk the comparison velocity must be a circular swirl, and the comparison vorticity must be a fixed radial profile monotone in either direction. The exterior must obey the smooth transport condition in [the theorem](proof.md). Only one finite $L^p$ bound, $p>1$, is needed at the singularities.

For any fixed smooth nonnegative wall friction, the full family converges to this comparison flow. Uniformly on the given time interval, the $L^2$ velocity error and $L^1$ curl error are $O(\nu^\lambda)$ for every

$$
0<\lambda<\frac{p-1}{2p-1}\min\left\{\frac{p-1}{2p},\frac14\right\}.
$$

Section 7 gives data one can check directly. Two off-center swirls rotate in a disk with spatially varying friction. Their velocity is unbounded and their initial curl lies in $L^{6/5}$ but outside $L^{4/3}$. The bound then holds for $0<\lambda<1/84$. A logarithmic variant belongs to no higher exponent than the prescribed $p$. The theorem leaves general finite-$p$ data open.

## How to read the proof

[Sections 3–4](proof.md) construct a convex cost from the radii of superlevel sets and estimate the velocity away from the centers using local circulations. Quadratic moments remove the singular part of the stress. Sections 5–6 combine this with [Demmel's wall estimate and compactness](https://arxiv.org/pdf/2611.05212). Section 8 compares the scope with [single radial vortices](https://arxiv.org/pdf/2612.10078) and [neutral arrays](https://arxiv.org/pdf/2610.40552). Section 9 separately proves qualitative uniqueness among weak Euler velocities with continuous $W^{1,p}$ regularity and renormalized curl.

## Local checks

From this directory, with standard-library Python 3, run

```text
python -B -I check.py
```

Compare stdout with [check_output.txt](check_output.txt). The [script](check.py) tests exact rational identities, a concrete example and negative controls. It neither simulates the flow nor verifies a PDE proof. Physics Commons lists expert review and provides no checking program for this problem. The [method log](log.md) records source checks and reproducibility details.
