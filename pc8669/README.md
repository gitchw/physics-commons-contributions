# PC-8669 · Strict Dirichlet Pólya bounds for perforated rectangles

**Partial result.** Let $\Omega$ be a nonempty open subset of an $L$ by $H$ rectangle. For almost every horizontal coordinate $x$, suppose the missing part of the vertical section consists, up to null sets, of $r(x)$ intervals with measurable endpoints. If

$$
\int_0^L r(x)\,dx\le L/5,
$$

then $|\Omega|\lambda_k>4\pi k$ for every Dirichlet eigenvalue, with multiplicities. In particular, one may remove convex holes with total horizontal projection length at most $L/5$. Their heights can approach the full box height.

For $X=tH/\pi>1$ the stronger bound is

$$
\#\{k\mid \lambda_k\le t^2\}
<\frac{|\Omega|t^2}{4\pi}-\frac{tL}{200\pi\sqrt X}.
$$

For $0<X\le1$ the count is zero. The [proof](proof.md) also gives a bound without the one-fifth restriction. The full [Physics Commons problem PC-8669](https://openrsi.foundation/openrsi-physics/commons/p/PC-008669/) for arbitrary finite-area planar open sets remains open here.

## Examples at the endpoint

* In the unit square remove the closed ellipse centered at $(1/2,1/2)$ with horizontal and vertical semiaxes $1/10$ and $2/5$. The projection length is $1/5$. The result is uniform under translations keeping the ellipse inside the square.
* In the same square remove closed ellipses indexed by $j=1,2,\ldots$, all centered vertically at $1/2$ with vertical semiaxis $2/5$. Give ellipse $j$ horizontal projection $[2^{-j},(6/5)2^{-j}]$. These intervals are disjoint. The sum of their lengths is $1/5$. The family is locally finite inside the square, so the remaining domain is open. It is connected since one can pass each ellipse on either side to reach the upper and lower corridors. Every ellipse has perimeter at least twice its vertical diameter, giving infinite total boundary length.

The first example illustrates why rectangular assembly criteria do not automatically apply. No straight exposed side of positive length can lie along an ellipse. A rectangle with two opposite sides exposed on the square must therefore span the square horizontally or vertically. In each corner of the bounding box of the ellipse there is an open region outside the ellipse where both full chords meet its interior. No such spanning rectangle inside the domain can cover that region.

## What changes in the proof

[Blanchi, version 2](https://hexagonmath.org/2612.03994v2), [Theorem 3 and Lemma 4](https://lucablanchi.it/ai-math/transverse-dirichlet-bounds), gives a sufficient summed width of $L/30$ for finitely many axis-parallel rectangular holes. The present condition is six times as large for those holes and also works with moving endpoints. It uses the same phase count. The main new estimates are (5) and (6) of [proof.md](proof.md). A Gram matrix normalization bounds the loss in trace. Two derivative conditions on each interval permit extension by zero in $H^2$, controlling the remaining compressed operator by min–max. The estimate keeps track of the two smallest weights per gap to obtain the endpoint constant.

## Verification

From this directory with standard Python 3.9 or later, run

```sh
python -B -I verify.py
```

Compare with [check_output.txt](check_output.txt). This verifies the scalar bounds and three negative controls by rational arithmetic. It does not check the operator proof. Physics Commons lists expert review for this problem. See the [methods log](log.md) for the source checks and computations. Codex assisted in developing, checking and writing the argument.

## Related results checked

* [Jiang and Lin, Theorem 1.15](https://arxiv.org/pdf/2507.04307) treat removal of admissible cube families from strip-tiling domains. Our hypothesis charges horizontal projections alone and allows curved holes.
* [Tang and Wang, Theorem 1.2 and Remark 1.4](https://arxiv.org/pdf/2610.13139) address simply connected planar domains and discuss sufficiently small holes in smooth domains. [Li](https://arxiv.org/abs/2610.27707) treats concentric spherical shells. [Liu and Zhang](https://arxiv.org/pdf/2611.19186) treat thin planar networks and rectangular frames. [Blanchi on stretching](https://lucablanchi.it/ai-math/narrow-passages) uses a sufficiently large anisotropy depending on the domain. The examples here require no stretching or unspecified small parameter.
* The related general-dimensional problem [PC-2808](https://openrsi.foundation/openrsi-physics/commons/p/PC-002808/) lists Nilsson's [box assembly theorem](https://github.com/WillyNilsson/open-math-agents/tree/29348a0b5392cc7f39fbb130862071fa890cc119/PC2808) and [mixed rectangle threshold](https://github.com/WillyNilsson/open-math-agents/tree/6422280878c9ed8c8fc2d407da2f9c87236d4657/PC2808sharp). Those results require suitable exposed faces. The proof here has no such partition step.
