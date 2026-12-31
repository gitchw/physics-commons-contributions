# PC-10307 · Bending directions in sharp Aviles–Giga recovery

A jump can carry the minimum cubic cost in two different ways when the limiting gradients point in opposite directions. At all other jumps we prove that any positive limiting tangential bending density forces a **strict energy excess**. The result applies to limits with infinite gradient variation.

Let $n$ and $t$ be the jump normal and tangent, and $\lambda$ the cubic jump measure. Among all sequences converging to a fixed $u$ with energy tending to $\lambda(\Omega)$, we classify the possible weak limits of $\varepsilon(D^2u_\varepsilon)^{\otimes2}\,dx$. Provided one such recovery exists, they are exactly

$$
 \frac{\lambda}{2}\left[
 \theta(n\otimes n)^{\otimes2}+(1-\theta)(t\otimes t)^{\otimes2}
 \right].
$$

The normal fraction $\theta$ must be one away from antipodal jumps. On antipodal jumps it can be **any measurable function into $[0,1]$**. The energy, admissible functions, free boundary and strong $W^{1,3}$ topology are unchanged.

## What is added

The [proof](proof.md) uses an odd family of fluxes to obtain a quantitative lower bound and to identify the energy-weighted gradient law at non-antipodal jumps. To realize the remaining freedom, we insert flat folds or arrays of point cones using a weak sawtooth and independently shifted smooth minima and maxima. The estimates bound the cost of all new joins. A Cantor-set distance in Section 7 gives an example with infinite variation on an interior compact set and antipodal cost exactly 2.

The scalar value $J(u)$ for the entire class is already claimed by Peng and Wu. Their preprint supplies the initial recovery for general $u$ through its BV density assertion. We have not certified that assertion. The quantitative lower bound, the construction starting from any one sharp recovery, and the Cantor example are independent of it. PC-10308 addresses the entropy envelope. Its disk lemma already gives a special non-BV recovery. Neither the classical jump lower bound nor the equal-cost flat cross-tie example is claimed here as new.

## Reproduction and limitations

Run in this directory with Python 3 and the standard library.

```powershell
python -B verify.py
```

Compare with [check_output.txt](check_output.txt). The [script](verify.py) checks finite identities and negative controls. It cannot certify the analytic theorem. PC-10307 is assessed by expert review. The [method log](log.md) records the source checks and reproduction steps.

## Sources and roles

- [Physics Commons PC-10307](https://openrsi.foundation/openrsi-physics/commons/p/PC-010307/) and [Conti, Oberwolfach Report 31/2006, pp. 1894–1895](https://ems.press/content/serial-article-files/46061) set out the scalar problem.
- [PC-10308, #14250](https://github.com/OpenRSI-Foundation/physics-commons/issues/14250) and its [pinned materials](https://github.com/gitchw/physics-commons-contributions/tree/e77e6c5d853caa72e766f081ebeeec68346abefd/pc10308) give the earlier flux convention, the conditional entropy envelope and a disk test with accumulating bisectors.
- [Ambrosio, De Lellis and Mantegazza, Sections 3 and 6](https://sites.pitt.edu/~lewicka/3020/Am_Del_Mant.pdf) give the classical calibration framework with half the present energy. [De Lellis and Otto, Theorem 1](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/JEMS.pdf) gives the rectifiable jump and trace formula. [Conti and De Lellis, Theorem 1](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/Glim_MathAnn.pdf) gives the BV recovery used on disks.
- [Kohn, Section 3.1](https://math.nyu.edu/~kohn/papers/kohn-icm.pdf) credits Serfaty for the antipodal observation. [Ignat and Monteil, Appendix C](https://people.maths.bris.ac.uk/~pi19745/Articles/symmetry_Bloch_wall.pdf) discuss equal costs for the flat and cross-tie walls. [Ignat and Moser, Theorem 3 and Section 6.1](https://arxiv.org/pdf/2508.13753) study profile costs using currents.
- [Lamy and Marconi, Theorem 1.1](https://arxiv.org/pdf/2509.16692v1), [Lamy, Lorent and Peng, introduction](https://arxiv.org/pdf/2604.01439v1) and [Tan, Wang and Wu, Theorem A](https://arxiv.org/pdf/2612.40268v2) concern the entropy side. The new estimates use only the jump part of the trace formula.
- [Peng and Wu, Hexagon 2612.10003v1, Theorem 1 and Section 37](https://hexagonmath.org/pdf/2612.10003v1) and their [later manuscript source](https://github.com/zxcipo753/planar-aviles-giga-gamma-limit/blob/39d1c517b678df2dbb03160351d7e132bf6321a2/main.tex) claim scalar recovery beyond BV and scalar equipartition. We use their density statement solely in Section 8.
