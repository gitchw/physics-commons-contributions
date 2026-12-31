# PC-11793 · Area density of attracting exponential parameters

For $f_\lambda(z)=\lambda e^z$, let $\mathcal H$ be the parameters with a finite attracting cycle. The [proof](proof.md) gives the following affirmative answer to [Physics Commons PC-11793](https://openrsi.foundation/openrsi-physics/commons/p/PC-011793/). At every $a\ne0$ with $0\in J(f_a)$ and $0\notin\omega_{f_a}(0)$, the fraction of $D(a,r)$ outside $\mathcal H$ is at most

$$
 C_a\,\frac{\exp(2\sqrt{\log L})}{L},\qquad L=\log(1/r),
$$

for sufficiently small $r$. The bound tends to zero. It allows both escape at arbitrary speed and unbounded orbits with infinitely many bounded returns. The constants are local to the base map. The proof gives neither a uniform cutoff nor a claim about full measure in the entire parameter plane.

## What changes

| Earlier result | Step taken here |
| --- | --- |
| Wang and Zhang proved area density one at $a=1$ using squares. Squares and disks give the same density-one assertion by inclusion and bounded area ratios. | The estimate works at complex parameters without imposing the direction of the orbit. Real length is different, as the interval $(1/e,\infty)$ illustrates. |
| Dobbs proved area density one for bounded, uniformly repelling postsingular sets. His proof uses first entries to far half-planes, derivative estimates and transfer from the base dynamical plane. | The proof works in parameter disks throughout. It allows jumps of unbounded size at the end of the comparison with the singular orbit. |
| Aspenberg and Cui proved that non-recurrent parameters have zero area and that each is approximable by hyperbolic parameters. Remark 3 asks about the stronger density property. | The estimate controls the entire missing area fraction around each such parameter. The new counting argument separates a narrow strip from returns that recover expansion. |

The theorem uses the expansion and transversality results cited below. The ideas of trapping near zero, using exponential growth on the right and comparing parameter and dynamical derivatives have antecedents in Wang–Zhang, Dobbs and Aspenberg–Cui. The new steps are the estimates up to a parameter-dependent stopping time, the overlap argument in (11), the angular choice in (15) and their use to count disjoint parameter disks over many scales.

## How to check the argument

This problem is marked for expert review. There is no numerical input, simulation, or checking program. Read [proof.md](proof.md) in order, with the following checks in mind.

1. In (3) the sum of forward derivatives stops **before** the final image. The comparison in (4) uses $r e^Y\le e^{-g}$, even when the orbit escapes very slowly.
2. For (7)–(8) test a single enormous jump, a recovery that ends after such a jump, and a stop partway through recovery. They have different derivative bounds. Only a very deep endpoint requires (8).
3. For (11) check the stopping times on two overlapping disks of comparable radii. Applying the strip estimate at unrelated times on those disks would not justify the count.
4. In §§4–5 a full turn is available at a moderate left landing. The final broad image on the right retains its width until the area estimate is applied. Near depth $L$ use (16).
5. In §6 the fraction of active area removed at each step is at least an inverse power of $\log L$. Counting only children wholly inside selected disks keeps the error summable over the disjoint discarded sets.

The [work log](log.md) records the literature and analytical checks. This is a written argument for mathematical review. It has no formal proof certificate.

## Sources

* [Physics Commons, PC-11793](https://openrsi.foundation/openrsi-physics/commons/p/PC-011793/), question and scope.
* M. Aspenberg and W. Cui, [Perturbations of exponential maps: Non-recurrent dynamics](https://arxiv.org/pdf/2206.11093v2), Theorems 1–2, Remark 3, §2, equation (3.8) and Lemma 3.4. See also the [original formulation in v1](https://arxiv.org/pdf/2206.11093v1), Remark 3.
* A. M. Benini, [Expansivity properties and rigidity for non-recurrent exponential maps](https://arxiv.org/pdf/1210.1353v2), Corollary A.
* M. Urbański and A. Zdunik, [Instability of exponential Collet–Eckmann maps](https://sites.math.unt.edu/~urbanski/papers/ce092205.pdf), §§4–5, especially the argument for Proposition 5.1.
* N. Dobbs, [Perturbing Misiurewicz parameters in the exponential family](https://arxiv.org/pdf/1206.6688v2), Main Theorem and §§3–6, especially Lemmas 4, 7–8 and Proposition 22.
* X. Wang and G. Zhang, [Most of the maps near the exponential are hyperbolic](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B1A5F5CA3CC4796297FA582B85F8B52B/S0027763000025939a.pdf/most-of-the-maps-near-the-exponential-are-hyperbolic.pdf), §1 and Main Theorem.

### Related questions checked for overlap

W. Cui, J. Huang and J. Wang study [measurable recurrence of escaping maps](https://arxiv.org/pdf/2609.03610), including arbitrarily slow escape in Theorem 3. C. Perassi's [preprint](https://hexagonmath.org/2612.06509v1) also studies typical orbits for a fixed map. The [preprint by Z. Ye, Z. Chen and X. Zhao](https://hexagonmath.org/2612.05603v2) concerns invariant line fields and topological density of hyperbolicity. These questions differ from the parameter-area estimate here. None of those results is needed as an input.
