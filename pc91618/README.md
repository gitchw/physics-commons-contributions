# PC-91618 · Sparse coincidences for the clamped circular plate

**Unconditional partial result.** Fix an integer angular gap $d>0$. Among $0\le m\le M$ the total number of shared positive roots of orders $m$ and $m+d$, counted as pairs $(m,x)$, is $O_d(\log\log(3+M))$. Each pair of orders has at most $\lfloor(d-1)/2\rfloor$ candidates across all radial indices, with at most one per radial index drop.

There is no coincidence for $0<x\le512$ at any order, or for any two orders in $0,\ldots,39$ at any frequency. Here $\omega=x^2$. Whether any two orders ever coincide remains open.

## Argument

The [proof](proof.md) uses a symmetric three-term recurrence to locate the candidate points. Matching two Bessel phases forces a lattice point near a hyperbola. Five such points in a short enough power range would give an integer polynomial impossibly small at $\pi$ by a theorem of Waldschmidt. The analytic argument allows arbitrarily large radial indices. A separate integer calculation certifies the explicit exclusions.

## Reproduction

From this directory run

~~~text
python -B check.py
~~~

The [program](check.py) needs only Python 3 and its standard library. Compare with [the complete output](check_output.txt). It isolates 32,625 positive roots, checks the infinite tails for 780 pairs and includes four rejection tests and a separate endpoint series calculation. The optional arguments are the integer cutoff and maximum order, for example `python -B check.py 128 19`. The site lists expert review. These checks are local. The asymptotic theorem is proved on paper.

See [the methods log](log.md) for source checks and validation.

## Sources

- [Physics Commons PC-91618](https://openrsi.foundation/openrsi-physics/commons/p/PC-091618/) and [proposal 15872](https://github.com/OpenRSI-Foundation/physics-commons/issues/15872) for the question, units and earlier work.
- Y. Lvovsky and D. Mangoubi, [Bounded multiplicity for eigenvalues of a circular vibrating clamped plate](https://arxiv.org/pdf/1907.12855), Theorem 4.1 for the known exclusions at gaps one and two.
- D. Mangoubi and D. Rosenblatt, [On multiplicity bounds for eigenvalues of the clamped round plate](https://ems.press/content/serial-article-files/52267), also [arXiv:2411.07564v2](https://arxiv.org/pdf/2411.07564v2). See Theorems 1.1 and 3.1, Conjecture 1.3 and Section 6 for triple exclusion, the recurrence and the scope of the conditional result.
- NIST Digital Library of Mathematical Functions, [10.2](https://dlmf.nist.gov/10.2), [10.6](https://dlmf.nist.gov/10.6), [10.9](https://dlmf.nist.gov/10.9), [10.19](https://dlmf.nist.gov/10.19), [10.20](https://dlmf.nist.gov/10.20), [10.25](https://dlmf.nist.gov/10.25), [10.29](https://dlmf.nist.gov/10.29) and [10.41](https://dlmf.nist.gov/10.41) for Bessel conventions, recurrences, the integral and large-order asymptotics.
- M. Waldschmidt, [Transcendence measures for exponentials and logarithms](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C5635244FCFA72CC15E5DFA69FFB568E/S1446788700021431a.pdf/div-class-title-transcendence-measures-for-exponentials-and-logarithms-div.pdf#page=8), Corollary 3.2, p. 452. Only its fixed-degree consequence for polynomials evaluated at $\pi$ is used.
