# Correction to the entropy-envelope argument

This note corrects [the original proof at 28040b9](https://github.com/gitchw/physics-commons-contributions/blob/28040b93cd5b6f1cf383929a6c1b6ba27673ce98/pc10308/proof.md) for [Physics Commons PC-10308](https://openrsi.foundation/openrsi-physics/commons/p/PC-010308/). The [revised proof](proof.md) is self-contained apart from the cited theorems.

## The missing implication

The original statement introduced a bound on chords as the definition of normalization. The question requires a universal bound against the local energy liminf for every admissible approximating sequence. The two tests agree, but this needs proof.

For a unit normal $n$ put $\tau=Rn$. The trace pair and the straight-wall recovery profile are

$$
 m^\pm=c\,n\pm s\,\tau,\qquad c^2+s^2=1,\quad s>0,
$$

$$
 u_\varepsilon(x)=-c(x\cdot\tau)
       +\varepsilon\log\cosh\!\left(\frac{s(x\cdot n)}{\varepsilon}\right).
$$

The energy per unit length tends to $8s^3/3$. This proves the necessary chord test under a convention admitting BV walls. If only non-BV limits may be tested, the straight wall is insufficient. The [disk lemma](DISK.md) gives a non-BV background realizing every chord up to rotation and ordering. Its sharp local recovery uses only a previously established jump lower bound and finite BV truncations. Thus both conventions enforce precisely the same constraint.

The corrected convention is $\Phi_\alpha(z)=\Sigma_\alpha(R^{-1}z)$ for the gradient flux $\Sigma_\alpha$. We distinguish the approximate jump set $S_m$ from its cubic measure $J_m$, with $J_m(B)$ defined by an integral on $B\cap S_m$. This also removes the malformed restriction command in the original equations.

## Which conclusions use prior results?

| Statement | Input and scope |
| --- | --- |
| Local lower bound (8) | The classical rotated Jin–Kohn calculation in ADLM and the jump trace formula of De Lellis–Otto, Theorem 1. All rotations are compared to one local limiting energy measure. |
| Absence of diffuse production (11) | [Tan, Wang and Wu, v2, Theorem A](https://arxiv.org/pdf/2612.40268v2), equations (1.5) and (1.6). The two fixed measures are finite by the calibration bound. Concentration is due to those authors. |
| Sufficiency and envelope (3) | Consequences of (8), (11), the necessary chord bound and a countable family of rotations. No priority is claimed for concentration or for the classical lower bound. |
| Non-BV disk test (D1)–(D7) | The construction, summable cubic tail and convergence of the switching interface are proved here. Conti and De Lellis, Theorem 1, is applied to each finite truncation. |
| Finite-list bounds (F2)–(F4) | The new comparison uses both complementary chords in (F5) and a circular wall in the disk test. Its target is the cubic measure. The comparison itself does not require Theorem A. |

TWW's Theorem B and Corollary 1.1 are unnecessary for these arguments. The finite-list question concerns maxima of scalar variations, whereas TWW's pair in (1.6) has Euclidean vector variation. The disk construction gives recovery for that family only. No general non-BV recovery theorem is asserted.
