# PC-3972 | Diameter jumps in the Kiselev–Šverák disk

**Partial result.** The conserved energy and even the exact vorticity distribution in each half allow stationary profiles with every diameter jump from 0 to 2. A positive jump of the actual full-time weak-star limit would require the zero and unit levels to merge faster than every exponential along every fixed compact subinterval of the open diameter, up to the exceptional lengths specified below. Existence of that limit and actual jump selection remain unresolved.

The [proof](proof.md) keeps the smooth odd datum, unit plateau, lower wedge and fixed parameters with δ sufficiently small and ε sufficiently small in the original hierarchy. The tests are all L¹ functions away from the lower point. Boundedness makes this equivalent to using all L¹ tests on the disk.

| Hypothesis | Consequence |
| --- | --- |
| Any time or any weak-star cluster point | Each half has a family of nested closed streamlines outside a core of area at most Cδm, where m is the initial integral of 1 − ω over the right half. The families circulate oppositely. Extra cells inside the cores are allowed. |
| Actual orbit, without convergence | For B = 1, the level-one estimate below holds on each fixed compact interval. Failure at any other rate along a sequence bounds the time averages of every sufficiently small fixed quadrant truncation as in (4a). |
| Full-time convergence and a positive approximate right trace at one interior diameter point | The trace propagates along the open diameter and right arc. For every B > 0 and all sufficiently large t, the unit level occurs within horizontal distance exp(−Bt) of the axis at every height of a given compact interval in (0,2) except for length at most exp(−Bt). The same rate conclusion follows if the full limit has infinite KS corner integral. |
| Stationary comparisons, exact initial energy and half laws | Every jump in [0,2] occurs with continuous one-sided representatives. The comparison fields need not be dynamically accessible. |
| Maximal mixing in the convex order separately within each half at this energy | The stationary jumps fill [0,2c★], with c★ strictly between zero and the initial right mean, characterized by (8). This selection rule is additional. |

A fixed convergent subsequence need not yield a stationary point by the time-derivative argument. Section 6 identifies an exception when the observed law saturates its energy maximum. It also describes the possible stationary traces for a specified law below saturation.

## What is added

The localization proof uses the conserved energy deficit to confine all possible critical points near the unique maximum of the half-disk torsion potential. A connected family of low streamlines then transfers a trace to the corner integral. The dynamical argument extends the area method of Zlatoš by testing fixed quadrants and following a final rectangle backwards. This keeps a single initial datum and allows arbitrary interior height intervals.

Burton already treated energy prescription in rearrangement classes. Here a path of measure-preserving maps fixes the first stream-function rank while the energy crosses the target. A variational argument includes positive-area ties and handles the half-disk corners by reflection. This prescribes the trace simultaneously with the energy and the complete law. The exact maximal-mixing interval follows by flattening quantile tails.

## Reproduction and scope

This is an expert-review problem. Read [proof.md](proof.md) for the argument and [log.md](log.md) for the dated method record. In this folder run the following with standard-library Python 3.13, in a single process.

```text
python -B -I check.py
```

Compare standard output with [check_output.txt](check_output.txt). [check.py](check.py) uses a Poisson boundary integral for the torsion calculation, odd point sources in the disk Green function, annular quadrature, rational rank preimages and convex-function enumeration. A radial disk calculation compares kinetic energy with the potential pairing for an independent test law with atoms. A linear saddle checks the stretch condition. These last two are auxiliary examples only. Five negative controls exercise thin sets, rank distortion, incompatible ties, insufficient stretch and mean-changing clipping. The script does not integrate the KS evolution, certify the proof or provide a project checker verdict.

## Sources

- [Physics Commons PC-3972](https://openrsi.foundation/openrsi-physics/commons/p/PC-003972/) gives the initial data, test space and expert review rule.
- **KS** — A. Kiselev and V. Šverák, [Small scale creation for solutions of the incompressible two dimensional Euler equation](https://arxiv.org/pdf/1310.4799), Lemma 3.1, §4 through (4.14) and Remark 2 after the proof. These supply the sector estimates, moving wedge and original question.
- **Z** — A. Zlatoš, [On the rate of merging of vorticity level sets for the 2D Euler equations](https://arxiv.org/pdf/1612.03662), Theorem 1.1, Lemma 2.1, §§3–4. The comparison is to exponential merging on a short segment and the additional hypotheses for faster merging.
- **DD** — M. Dolce and T. D. Drivas, [On maximally mixed equilibria of two-dimensional perfect fluids](https://arxiv.org/pdf/2204.03587), Theorem 1 and the mixing order in §§2, 4–5. The [v2 revision note](https://arxiv.org/abs/2204.03587) records the 2026 correction. We prove the claims about mixing within each half directly.
- **B** — G. R. Burton, [Rearrangements of functions, saddle points and uncountable families of steady configurations for a vortex](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6438-11511_2006_Article_BF02392738.pdf), Acta Math. 163 (1989), Theorem 4.1, pp. 304–305. This is prior work on fixing energy and distribution.
- **CFR** — L. Caffarelli, A. Farah and D. Restrepo, [On the Grad-Mercier equation and semilinear free boundary problems](https://arxiv.org/pdf/2504.12548), (1.1) and Theorem 1.1, for comparison with level-measure forcing and possible plateaus.
- T. M. Elgindi and Y. Huang, [Regular and singular steady states near the Bahouri–Chemin patch](https://arxiv.org/pdf/2207.12640), Remark 1.1, mentions smooth disk comparisons vanishing at the boundary.
- X. Chen and Z. Zhang, [Double exponential growth for the Euler equation on the whole plane](https://arxiv.org/abs/2611.11705), November 2026, abstract checked for scope. The constructions concern whole-plane growth.
