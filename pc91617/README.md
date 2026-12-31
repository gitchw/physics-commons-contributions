# PC-91617 · Quantitative stability of the four-bit minimum

For the [four measurements in PC-91617](https://openrsi.foundation/openrsi-physics/commons/p/PC-091617/), let $q$ be the minimum total Shannon entropy in bits. All five phases vary independently. The [proof](proof.md) gives an explicit function $D$ of the phases, the minimum of 18 quadratic costs in angular displacements. For every density matrix,

$$
 S(\rho)-4\ge q-4\ge 2^{-26}D\log_2(4/D),\qquad q-4\le 6D\log_2(4/D).
$$

The expressions vanish by continuity at $D=0$. The global constants are conservative. As $D$ tends to zero, the exact leading term is $D\log_2(1/D)$ with uniform error $O(D)$, including approaches to intersections of equality sets. Section 6 gives a finite improvement with error $O(D/\log(1/D))$.

On the critical line $a=i\exp(ix)$ and $b=c=d=e=i$, Section 7 proves the exact minimum for $|x|\le2^{-20}$ radians. It is $4+\min_y[g(x-y)+2g(y)]$ with $g(u)=h_2(\sin^2(u/2))$. The excess starts as $(x^2/6)\log_2(1/x^2)+O(x^2)$. The segment is small. The exact minimum away from it for general parameters remains undetermined here.

## What was known

[Scacchetti, arXiv:2612.00039v1](https://arxiv.org/html/2612.00039v1) posed Conjecture 4.3 and reported the critical curve numerically in §6.2. The [Commons proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15871) gives the independent phase convention.

*Seven Bits for Five Mutually Unbiased Bases in Dimension Four* already proves the four-bit bound in [Appendix C](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Manuscript/angles.tex) and lists the pure equalities in [Chinese §20](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Chinese/more.typ). Its [Chinese §§17–18](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Chinese/stability.typ) study stability for five measurements. The contribution here concerns the four-measurement excess. We retain slack in the sector inequalities, locate a nearby equality ray, then optimize how the formerly zero amplitudes grow when both the state and the phases change.

[Yaolong Shen's submission #16058](https://github.com/OpenRSI-Foundation/physics-commons/issues/16058) gives another proof of the sharp uniform constant and a finite test for equality at prescribed phases. Its [fixed proof, §§3–6](https://github.com/Brandon3555-ops/pc91617-four-bits/blob/b7597e3ec579a7669be24db66f3c74e44335de69/proof.md) uses a rational Bernstein certificate for a classical entropy inequality. We read this parallel submission after deriving the estimates here. The earlier *Seven Bits* results retain priority for the constant and pure equality list among the sources checked. The phase-dependent size of the gap, its asymptotic coefficient and the exact critical segment are the claims to evaluate here.

## Verification

The problem uses expert review. From this directory run Python 3.10 or later with

```text
python -B verify.py
```

The [standard-library script](verify.py) checks the signed coordinate change, special overlap cases, all 18 reductions in integer arithmetic, selected rational inequalities and two negative controls. Compare with [check_output.txt](check_output.txt). The analytic arguments in [proof.md](proof.md) handle the continuum. See [log.md](log.md) for sources, methods and limitations.
