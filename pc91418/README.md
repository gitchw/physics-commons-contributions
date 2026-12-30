# PC-91418 · How far can a uniform convex rocker swing with a fixed period?

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91418) · [Work log](log.md) · [Verification transcript](check_output.txt)

**For every positive height, the supremum is computable to arbitrary certified accuracy and depends continuously on the height.** With $\sigma(b)=b/\sqrt{1+b^2}$ write $S_*(a)=\sigma(B(a))$. Sections 3–6 give finite certificates on both strict sides of $B(a)$ and a terminating search. The proof includes the limit of plates with unbounded inertia.

**For $0.848\le a\le0.852$ a horizontal chord gives the unique optimum.** Section 7 specifies two equations with a unique root in an explicit box. In particular,

$$
 \sigma(2.32043)<S_*(17/20)<\sigma(2.32044).
$$

### What makes the certificates work

A horizontal slice of the prescribed rolling arc fixes the entire width of the plate at that height. Only a concave continuation above the last slice remains free. An outer test bounds both moment errors of polygonal interpolation by total variation. For the inner test, shortening the arc frees a strictly curved interval. Two changes of width there let one correct the centroid and the inertia independently. This allows exact finite plates even when the starting data describe an infinite-inertia limit.

The results use uniform area density throughout. Both moments are integrated over the same region. The general algorithm need not be fast, and the proof does not locate all transitions between optimal shapes.

### Reproduce

From this directory, using Python 3 with the standard library (tested with 3.13.9), run

```sh
python -B -I -S check.py
python -B -S certificates.py
```

- [check.py](check.py) verifies the interval-wide inequalities, the two endpoint signs at each side of the fine bracket and an additional finite plate. It includes eight negative controls.
- [certificates.py](certificates.py) imports the adjacent interval arithmetic. It checks a two-segment inner witness, a coarse exclusion, an inconclusive trial on a feasible endpoint, four damaged witnesses and three arc geometry cases. Its functions accept integers and exact fractions. The single-threaded tests reset the working precision at the start of a trial.
- Use `inner(a,b,e,height,coefficients,cells,bits)` for §5, with one triple of affine coefficients per free node. Success returns the two centered inertia intervals in units of $10^{-7}$. A rejection may reflect insufficient precision.
- Use `excludes(a,b,nodes,depth,cells,bits)` for §4. A true return proves a strict upper bound. A false return is inconclusive. The number of boxes can be exponential in the number of nodes. The program checks individual trials, with the unbounded enumeration specified in §6 of the proof.

The general theorem uses no numerical premise. The programs are contributor checks for expert review.

### Sources and scope

[Glaschke (2016)](https://arxiv.org/pdf/1604.03021) gives the inverse rolling mechanics with specified inertia. [Zhang and Cui, proposal #14037](https://github.com/OpenRSI-Foundation/physics-commons/issues/14037) and their [fixed proof](https://github.com/DelicateNorman/uniform-rocker-amplitude/blob/cda42edb8b205f213ea2c66162ead307fcc6025c/proof.md) supply the problem, the horizontal normalization, the result at equal scales, the universal bound and limiting law, and the local small-height chord theorem. The all-height certificate argument and the explicit interval proof here build on those results. See §1 and the references of the proof for details.

Research, derivation, code and writing used OpenAI Codex with gpt-6.3-astra (xhigh).
