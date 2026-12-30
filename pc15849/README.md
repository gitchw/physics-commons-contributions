# PC-15849 · Total destruction by an autonomous entire perturbation

**Partial result.** For every $d\ge2$ and $1\le r<d+1$, one can perturb $|p|^2/2$ by an autonomous real-analytic function arbitrarily small in the uniform $C^r$ norm on the whole cotangent bundle. No orbit through the fibre $x=0$ minimizes action on all finite intervals. This rules out every invariant $C^1$ Lagrangian graph at once.

The [proof](proof.md) gives a stronger modulus statement. For any prescribed continuous nondecreasing modulus $\omega$ with $\omega(0)=0$ and $\omega(t)/t\to\infty$, the $d$th derivatives can have arbitrarily small $\omega$-seminorm. The perturbation extends to an entire function, with smallness measured on real phase space. It may simultaneously be small in $W^{2d-\sigma,1}$ for any fixed $0<\sigma<1$.

## Contribution and limits

Relative to the problem's stated **analytic** benchmark $d-\delta$, the construction covers the additional orders $d\le r<d+1$. It also gives an autonomous proof at the stated smooth subcritical scale. The sharper modulus estimate, the common excluded fibre and the integral estimate are part of the construction. The smooth supremum is still undetermined. No result here asserts total destruction at or above uniform $C^{d+1}$ smallness. In fact Section 9 proves that these particular examples have unbounded angular derivatives of order $d+1$.

## How to check the proof

1. Check the sign in the Legendre second variation and the calibration on a closed graph in Section 2.
2. Follow the radius equation (2) through the mixed derivative estimate (11). The short segment follows the free velocity. Its width changes with momentum, including when that velocity vanishes.
3. In Section 6 choose the large coefficient first, enlarge the tube by a fixed factor next, and then decrease the profile. Energy conservation controls the background even on the long linear ramps of the test function. Formula (15) is strictly negative for every initial momentum.
4. Verify that the approximation in Section 7 respects the pointwise tolerance (12) over unbounded momentum. Sections 8 and 9 give the integral estimate and the obstruction to extending this method.

This is a written proof for expert review. No numerical input, simulation, external code, or machine-checker verdict is needed. The [work log](log.md) records the public checks.

## Sources and scope

- [Physics Commons, PC-15849](https://openrsi.foundation/openrsi-physics/commons/p/PC-015849/) specifies the autonomous problem, global norms, and the benchmark for its real-analytic variant.
- [B. Fayad and R. Krikorian, *Some questions around quasi-periodic dynamics*, Question 28](https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf) asks for total destruction. Its surrounding text quotes a different exponent for Herman. The object measured in the next source matters.
- [M. R. Herman, *Non existence of Lagrangian graphs*, pp. 1–3](https://www.college-de-france.fr/media/jean-christophe-yoccoz/UPL7092_Herman_3.1_.pdf) develops the trace imbalance for a symplectic map. The $n+2-\delta$ exponent refers to the generating potential on an $n$-torus. The note also discusses integral regularity. Both ideas motivate the comparisons here.
- [L. Wang, *Total destruction of Lagrangian tori*, Theorems 1.1, 3.2, 5.1 and Corollary 3.3](https://arxiv.org/pdf/1403.0987) states analytic total destruction at $d-\delta$ and smooth total destruction at $d+1-\delta$ for Hamiltonians, using a map correspondence. [Wang's earlier account, Theorems 1.1–1.3 and Table 1](https://arxiv.org/pdf/1208.2840) distinguishes the analytic single-frequency and total results.
- [C. Golé, *Optical Hamiltonian Systems and Symplectic Twist Maps*, Section 6](https://arxiv.org/pdf/math/9210228) discusses periodic suspensions in special cases and proves a time-dependent suspension in Theorem 6.1. This alone gives no autonomous perturbation of the specified free Hamiltonian in the same dimension.
- [R. S. MacKay, *A criterion for non-existence of invariant tori for Hamiltonian systems*, Section 2](https://www.academia.edu/71445268/A_criterion_for_non_existence_of_invariant_tori_for_Hamiltonian_systems) describes the classical action-minimality obstruction. Section 2 of the proof derives the needed form directly.
- [C.-Q. Cheng and L. Wang, *Destruction of Lagrangian torus for positive definite Hamiltonian systems*](https://arxiv.org/pdf/1211.6480) treats a given unique rotation vector at $2d-\delta$. [Wang's later quantitative results](https://www.aimsciences.org/article/doi/10.3934/dcds.2026164), also available as [a preprint](https://arxiv.org/pdf/2312.01695), retain the given-frequency quantifier.
- [A. Sorrentino and L. Wang, *On the destruction of invariant lagrangian graphs for conformal symplectic twist maps*](https://doi.org/10.1007/s00526-026-03330-4) discuss the conservative gap in the [introduction, pp. 1–2](https://arxiv.org/pdf/2504.06773). Their main results concern dissipative maps. [Y. Liu and L. Wang, *Herman’s converse KAM mechanism revisited*](https://arxiv.org/pdf/2512.03313) treat invariant circles in a small nonzero rotation interval.
