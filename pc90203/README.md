# PC-90203 · Exact pair coupling on an interval below 2

For three-dimensional spinless fermions, the [proof](proof.md) gives, for each fixed $0<2-a\le 2\cdot10^{-30}$ and every $N\ge2$,
$$
 \kappa_N(a)=A(a)=2^{4+a}
 \left(\frac{\Gamma(2+a/4)}{\Gamma(1/2-a/4)}\right)^2=P(a).
$$
For $N\ge3$ the form $K_N-P(a)V_N$ still dominates $10^{-18}$ times the expected sum of inverse $(3+a)$ powers of second-neighbour distances. The interval is deliberately conservative. This is a **partial result** for [Physics Commons PC-90203](https://openrsi.foundation/openrsi-physics/commons/p/PC-090203/). It leaves $a=1$ and the full transition question open.

An isolated close pair can use the sharp Hardy coefficient. To account for all other interactions, the proof bounds three-particle clustering using only Hessian differences outside the regions assigned to those pairs. The two estimates use disjoint parts of the kinetic integral.

## Relation to the literature

- [Visconti](https://arxiv.org/pdf/2612.15229) proves positivity of the limiting constant. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2135) supplies the [pair formula](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/2d062fcf14f4bd8f4bfb275e2d5ace35b162e4d3/hardy/pair.md).
- [Qian, #2341](https://github.com/OpenRSI-Foundation/physics-commons/issues/2341), [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/6740ddd061bcc11817b80df98be307d56e3010cf/problems/PC-090203-supercritical-fermion-hardy/proof.md), gives the endpoint comparison and asks in Section 7 about an interval of equality. We use the geometric separation idea and prove the needed regional and second-neighbour estimates here. The new conclusion holds for each exponent in a specified interval and includes a uniform remainder.
- [Frank and Seiringer](https://arxiv.org/pdf/0803.0503) give background on the ground-state substitution. Section 2 derives the angular estimate used here.

## Reproduction

Run from this directory with Python 3.13 and the standard library.

~~~sh
python -B -I check.py
~~~

Compare stdout with [check_output.txt](check_output.txt). The checks use rational arithmetic, including the small parameter $\delta=(2-a)/2$ directly. Forming $a=2-2\delta$ in binary64 would round it to 2 in this range. The negative controls test incorrect identities or insufficient estimates. A failed sufficient condition does not disprove equality for a wider range.

The [work log](log.md) documents source and method checks. The problem calls for expert review. The script checks finite steps only. Codex assisted with source review, derivation, writing and checks.
