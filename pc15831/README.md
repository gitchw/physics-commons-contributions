# PC-15831 · Quasipolynomial bounds for generalized diagonals

**Partial result.** For each fixed $m\ge 3$, let $P$ range over bounded simple planar $m$-gons. Count all billiard paths from a vertex to the first vertex reached, by total geometric length at most $L$. The [proof](proof.md) gives

$$
\limsup_{L\to\infty}
\frac{\log(2+N_P(L))\log\log L}{(\log L)^2}
\le
\begin{cases}
1 & \text{for Lebesgue-almost every }P\text{ in vertex coordinates},\\
m/2 & \text{for every }P.
\end{cases}
$$

There is no restriction on directions, convexity, angles or self-intersections. This bounds the count at every sufficiently large length. The [open question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015831/) asks for a fixed power of $L$, which remains unresolved.

## Method

The double of the polygon turns reflection into straight continuation. Two consecutive directions in a thin length window bound a triangle whose base is a shorter connection. Looking back from the midpoint bounds the number of triangles sharing that base. A subset-sum argument counts the occupied scales of their areas even if some areas are extremely small. An inverse-length weighted recurrence gives the deterministic estimate. To get the typical constant, we count realizable traversal words across parameter boxes and exclude small nonzero determinants by a summable measure bound.

## Verification

This is an expert-review problem. Read [Sections 2–6](proof.md) for the deterministic proof and Sections 7–8 for the parameter estimate. The appendix checks the growth class by a separate count, with a weaker constant. The [method log](log.md) records source checks and verification.

Run the optional [finite tests](check.py) from this directory using Python 3.10 or later with the standard library.

```text
python -B check.py
```

Compare the output to [check_output.txt](check_output.txt). The tests cover first hits in a unit square, containment in the midpoint argument, reflection order for a concave polygon, strict line feasibility by two methods, and separated subset sums. They include negative controls. They do not verify the infinite-radius theorem.

## Prior results and sources

- [Chaika and Forni](https://arxiv.org/abs/2003.00890) discuss the polynomial counting question in their introduction.
- [Scheglov](https://arxiv.org/abs/1208.4679) proves a weakly exponential upper bound for almost every triangle using cuts by reflection count. Section 3 and the appendix of our proof adapt the connecting-segment idea. The all-table bound here is smaller than $\exp(L^\delta)$ for every fixed $\delta>0$ at large $L$. A path with at most $n$ reflections has length at most $(n+1)\operatorname{diam}(P)$, so the result also gives a quasipolynomial bound in that cutoff.
- [Mamsurova](https://arxiv.org/abs/2606.08358) gives explicit families of triangles with weakly exponential growth.
- [Krueger, Nogueira and Troubetzkoy](https://arxiv.org/abs/2312.04133), Theorem 1, obtain exponent two along subsequences on a dense $G_\delta$ set. Their exponent is stronger on those subsequences.
- [Fu and Tahar](https://arxiv.org/abs/2308.08940) count under a self-intersection cutoff. [Fu](https://arxiv.org/abs/2409.14188) also gives uniform bounds under geometric restrictions. [Fu's Siegel–Veech paper](https://arxiv.org/abs/2504.14731) treats moduli of convex flat cone spheres with fixed curvature data.
- [Basu, Pollack and Roy](https://arxiv.org/abs/math/0603256), Section 3, discuss bounds on sign patterns. An elementary estimate suffices here and is proved in Section 7.
