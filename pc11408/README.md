# PC-11408 · Prescribing singular returns in Speiser spaces

[Physics Commons PC-11408](https://openrsi.foundation/openrsi-physics/commons/p/PC-011408/) asks for hyperbolic approximation in the full complex Eremenko–Lyubich deformation space. This submission proposes a **partial result with prescribed dynamics**. For a class including maps whose singular orbits all escape, it gives simultaneous control of the next singular value visited, the exact time of that visit and the critical point immediately preceding it.

## Result

Let $V=\{s_1,\ldots,s_m\}$ be the nonempty set of finite singular values outside attracting basins. Assume each of their orbits escapes or eventually belongs to a compact expanding set. The [precise theorem](proof.md#1-statement) also permits certain unbounded orbits returning infinitely often to a bounded region, provided their tails stay sufficiently far out.

Choose one arrow from each marked value to a marked **critical value**, and specify a critical preimage $c_i$ for its destination $s_{\tau(i)}$. In every neighborhood of the original map in $M_f$ there are $N$ and $\delta>0$ such that for every vector $n_i\ge N$ of integers, at least $\exp(\delta\sum_i n_i)$ pairwise affinely nonconjugate hyperbolic maps realize

$$
s_i(g)\ \xrightarrow{\ n_i-1\ }\ c_i(g)\ \xrightarrow{\ 1\ }\ s_{\tau(i)}(g).
$$

This is the first positive visit to **any** singular value, and the displayed critical point is the first critical hit. Each directed cycle yields a different superattracting cycle of exact period the sum of its edge lengths. All other marked orbits land on these cycles. Previously attracted orbits remain attracted. With all singular values marked, the approximants are postsingularly finite.

For example, the two singular orbits of $\cosh z$ merge after one step and escape. Nearby maps in its full deformation space can instead have two separate superattracting cycles with any sufficiently large pair of exact periods, including equal periods. The proof also treats $\exp(z^2)$, where the omitted value is initially itself a critical point. There is no conclusion here for a family having only asymptotic values and no critical points.

## Contribution relative to existing work

Theorem 1.8 and §25.1 of [Rempe's December 25 research draft](https://hexagonmath.org/pdf/2612.07518v1) claim general density, explicitly including the entire case with both markings fixing infinity. This is prior work on the original question. We have not independently verified that draft in full. The claim here is the specified graph, independent exact return times and exponential lower bound in a restricted class. Ordinary density does not specify these data.

Aspenberg and Cui obtain hyperbolic approximation for Misiurewicz Speiser functions. Cui and Wang study invariant line fields when Julia singular values escape. The proof here adapts their kernel method to derivatives of individual landing conditions, using the full plane and an annulus on which a fixed differential must vanish. The first critical hit supplies a constraint even when several orbits coalesce. Varying one constraint at a time produces distinct repelling fixed targets. Two inverse branches per target then produce the multiplicity bound. No general density or absence-of-line-fields conjecture is used.

The [public submission for PC-11793](https://github.com/OpenRSI-Foundation/physics-commons/issues/15975) concerns area density in the exponential family. That family has no critical target for this theorem. We use no result from that submission and claim no measure estimate.

## Review and reproduction

- [Proof](proof.md) contains the mathematical argument. Check (4) at a time-zero critical hit, (5) on the infinite covering of the free annulus, (6) through several critical points, and (7) after fixing two singular coordinates.
- [Work log](log.md) records public source checks, method milestones and finite tests in UTC.
- Run `python -B check.py` from this directory with standard Python 3. Compare stdout with [check_output.txt](check_output.txt). The [script](check.py) checks partial fractions, the order of separating critical chains, the length arithmetic and weighted graph periods, including negative tests. It does not certify existence of branches, transversality or the theorem. The official mode is expert review.

## Sources

- A. Eremenko and M. Yu. Lyubich, [Dynamical properties of some classes of entire functions](https://www.math.stonybrook.edu/~bishop/classes/math627.S13/EL-Fourier.pdf), Annales de l'Institut Fourier 42 (1992), §§2–3, 5. Logarithmic tracts, Lemma 1, Theorems 1, 3 and 4, and the deformation chart.
- L. Rempe, [Rigidity of escaping dynamics for transcendental entire functions](https://arxiv.org/pdf/math/0605058), v3, Proposition 3.6 and the proof of Theorem 1.3. The proof here gives the tail construction and fixed point argument explicitly.
- M. Aspenberg and W. Cui, [Speiser meets Misiurewicz](https://arxiv.org/pdf/2209.00385), v2, Definition 1.1, Theorem 1.1, §§2.2, 3.1 and 4. Compact expanding tails and the approximation problem.
- M. Astorg, [Summability condition and rigidity for finite type maps](https://arxiv.org/pdf/1602.05172), v2, §§3–5. Quadratic differentials, pushforward and rigidity.
- W. Cui and L. Wang, [Absence of invariant line fields for escaping Speiser entire functions](https://arxiv.org/pdf/2612.44531), v1, §§2, 4–6. Weighted summability, rational kernels and the fixed differential argument in the discrete setting.
- L. Rempe, [Absence of invariant line fields and density of hyperbolicity for finite-type maps](https://hexagonmath.org/2612.07518v1), v1, Theorem 1.8 and §25.1. Priority comparison only.
