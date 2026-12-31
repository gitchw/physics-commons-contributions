# PC-3970 | Sharp finite-time amplification on every smooth bounded planar domain

**Partial result for [Physics Commons PC-3970](https://openrsi.foundation/openrsi-physics/commons/p/PC-003970/).** Fix the domain, allow holes, and set the inner circulations to zero. Among smooth initial data with vorticity bounded by one and initial vorticity gradient bounded by $N$, the largest attainable gradient at any fixed time $t\ge0$ is comparable to

$$
N^{\exp(2t/\pi)}
$$

as $N\to\infty$. Constants in this comparison may depend on the domain and time. The lower bound already holds for the tangential vorticity derivative on the wall.

More precisely, a domain constant $C$ suffices so that, given $T\ge0$ and $\log N\ge2Ce^{CT}$, **one smooth datum** gives

$$
\log\|\partial_\tau\omega(t)\|_{L^\infty(\partial D)}
\ge e^{2t/\pi}\big(\log N-Ce^{CT}\big)
\qquad(0\le t\le T).
$$

The normalized logarithm approaches the sharp upper bound uniformly even for $T=c\log\log N$ with $0<c<1/C$. The construction allows nonzero total vorticity and nonzero initial speed of the tracked wall particle. Nearby instantaneous stagnation points are proved to exist throughout this window.

**Remaining question.** The initial support scale depends on the horizon. [Theorem 2](proof.md#4-propagation-in-a-pair-of-moving-regions) gives a sufficient integral bound for a single fixed datum to yield sustained double-exponential growth. Proving this bound indefinitely for suitable data on every domain remains open here.

## Method and review

Read [the proof](proof.md) for the estimates. In coordinates centered on a wall particle, a pair of regions with opposite vorticities widens in the middle and narrows at both ends. This keeps the lost angular mass integrable while the two ends move. An expanding wall velocity difference enters the log-width equation through a squared penalty. A comparison of scaled particle maps controls that penalty on the prescribed interval, uniformly in the sharpness of the initial transition.

- [Kiselev and Šverák](https://arxiv.org/pdf/1310.4799), [Xu](https://arxiv.org/pdf/1411.1355) and [Zlatoš](https://arxiv.org/pdf/2507.04198) give the boundary mechanism, symmetric extensions and sharp rate. The upper estimate here includes the treatment of a nonzero wall trace.
- [Denisov](https://arxiv.org/pdf/1201.1771) gives finite-time growth on the torus. [Shkoller](https://arxiv.org/pdf/math/0007027) gives the smooth-flow background. See [the methods log](log.md) for further comparisons and checks.

The official problem uses expert review. From this directory, run the optional standard-library checks with

```sh
python -B -I check.py
```

Compare with [check_output.txt](check_output.txt). The script checks selected kernel identities, barrier algebra and five negative controls. It neither integrates Euler nor verifies the proof. No external datasets or packages are needed.
