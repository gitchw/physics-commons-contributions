# PC-91373 — How far does a three-dimensional stationary sandpile avalanche reach?

[Physics Commons PC-91373](https://openrsi.foundation/openrsi-physics/commons/p/PC-091373/) asks for the radius exponent for the entire avalanche after one addition at the origin. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13441) specifies the infinite-volume stationary measure and maximum norm.

**Partial result.** The radius tail is at most $C/r$. For every $M>0$, the chance of reaching $r$ while toppling at most $tr^3$ distinct sites in the annulus of radii $r/4$ to $3r/4$ is at most $C_M t^M/r$ for $0<t\le1$. These bounds also control the existence of a wave with the indicated properties.

The radius tail and the probability of toppling a uniformly sampled annular site have the same lower and upper logarithmic exponents. Each is three times the corresponding exponent of the cluster-volume tail. Existence of the pointwise toppling exponent $\theta$ from Járai, Redig and Saada implies $\beta_{\rm av}=1+\theta$. The numerical value and unconditional existence of the full-avalanche exponent remain open.

## What changes

| Observable | Earlier result or input | Contribution here |
| --- | --- | --- |
| Full radius | [Li, Liu and Shiraishi v2](https://arxiv.org/pdf/2605.19419v2), Theorem 1.5 gives $c r^{-1-\alpha}$ to $C_\varepsilon r^{-1+\varepsilon}$ | Removes the upper-bound power loss and bounds sparse crossings. The interval for a possible exponent is unchanged. |
| Radius and volume | Their Remark 5.2 asks for individual exponents. [Lübeck and Usadel](https://arxiv.org/pdf/cond-mat/9708055) test scaling laws numerically. | Theorem 2 proves a relation separately for lower and upper logarithmic exponents without assuming a scaling law. Volume counts distinct sites. |
| Distant toppling | [Járai, Redig and Saada](https://arxiv.org/pdf/0906.3128v4) define the pointwise exponent. [Bhupatiraju, Hanson and Járai](https://arxiv.org/pdf/1602.06475v2) give pointwise bounds and a radius lower bound. | The reverse comparison on the logarithmic scale uses an annular average. Only the implication from pointwise convergence is claimed. |
| Ordinary tree past and last wave | Li, Liu and Shiraishi, Theorems 1.1 and 1.3 give past exponents up to subpower errors. Remark 3.5 anticipates a sharper volume lower bound. | An escape estimate and a walk occupation argument give two-sided bounds up to constants for both observables in (3). |
| Total topplings | Their Theorem 1.6 uses a Green function truncation. | The improved radius bound gives $C n^{-1/3}$. The volume lower bound also applies to total topplings. |

## How to check

Read [the proof](proof.md) in order. Equation (5) bounds the probability of reaching the origin at each prospective first red attachment. Equations (7)–(9) control the cost of searching finer meshes in Wilson's algorithm. A random grid shift gives (10). The all-wave counting identity (11) transfers the estimates, and (15) compares the three tails. Section 4 gives the separate last-wave calculation. See [the work log](log.md) for source and consistency checks.

This is an analytic proof for expert review. It uses no fitted parameters, numerical evidence, or executable checker. References for the probabilistic inputs are linked in the proof. The [earlier v1](https://arxiv.org/pdf/2605.19419v1) first-wave equality is not used. The distinction between wave and avalanche observables also matters when comparing to [Ktitarev et al.](https://arxiv.org/pdf/cond-mat/9907157).
