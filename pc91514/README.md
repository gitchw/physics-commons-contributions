# PC-91514 · Lifting weak projections of homogeneous polyhedra

**Partial result.** Suppose a uniform solid with $m$ vertices projects to a polygon with just one strict radial maximum about the projected **volume centroid**. Even when some other corners have only zero initial uphill derivative, the [lifting theorem](proof.md) gives an actual homogeneous mono-unstable solid with at most $m+2$ vertices. A finite test on triangular facets reduces the allowance to one. Both constructions allow rational coordinates and strict exit inequalities.

There is also a bound for approximation by arbitrary hulls. Let $A$ be the smallest count permitting arbitrarily accurate approximation of solutions in the norm of their respective difference bodies. Let $W$ count the fewest spatial vertices in the projection test above. Then

$$
A=\min(V_U,W),\qquad A\le V_U\le A+2.
$$

The argument corrects two horizontal first moments by adding points just beyond facets or edges. A separate argument converts directed cuts into a barrier for approximation. In particular, using [rongou's ten-vertex cut](https://github.com/lefttosolve2/open-math-agents/pull/297305), the error of every ten-point hull exceeds $1/4{,}000{,}000{,}000$, even when its vertices can be anywhere.

## What remains open

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091514/) asks for the exact minimum. No improvement of the numerical interval is claimed. The 14-vertex example here matches the known upper count. The 12-vertex weak lift that would imply an upper count of 13 under the circle test has not been found.

[Peng's uniform cut](https://hexagonmath.org/pdf/2612.01593v1) and [Mattioni's construction](https://zenodo.org/records/24286668) give the reported interval 11 through 14. External submissions [#351492](https://github.com/lefttosolve2/open-math-agents/pull/351492) and [#375363](https://github.com/lefttosolve2/open-math-agents/pull/375363) report lower bounds of 12 and 13. Those computations were not replayed here. Neither theorem depends on those bounds. [Peng's contact note](https://gist.github.com/Magicalliuning/72354fcae2eb0a5ca2c8aecd1af86920/7620b7af23a4d33502eed80f55148e8950d662e4) discusses the obstruction at zero planar margin. The present result bounds the number of extra vertices needed to pass from that case to genuine solids.

## Reproduction

Run the following from this directory with Python 3.10 or later. Only the standard library is used.

```sh
python -B -I check.py
```

Compare with [check_output.txt](check_output.txt). The [exact checks](check.py) use all supporting planes and all vertex cone decompositions. They include a 14-vertex projection with 12 tight comparisons, an open cover of the circle by 87 sectors, an unsuccessful direct compression, and an explicit 15-vertex correction. A separate 14-vertex example works throughout a positive scale interval.

Read [proof.md](proof.md) for the general theorems and [log.md](log.md) for methods, external checks and limitations. The Commons entry specifies expert review. The local tests verify examples and arithmetic only.
