# PC-13581 · Dirichlet Pólya inequalities on thin networks

For every fixed finite connected embedded polygonal graph with at least one edge in $\mathbb R^d$, $d\ge3$, the open tube of sufficiently small radius satisfies

$$
\lambda_k>4\pi^2\bigg(\frac{k}{\omega_d|\Omega|}\bigg)^{2/d}
\qquad\text{for every } k\ge1.
$$

One radius condition covers all eigenvalues, including multiplicities. For instance it suffices to take radius at most $1/(13\,000\,000)$ of the edge length around the six edges of a regular tetrahedron.

The [proof](proof.md) gives a more general test for arbitrary Lipschitz chambers and straight tubes of arbitrary Lipschitz section. Equations (1)–(2) give a positive counting deficit of order $t^{d-1}$ above an explicit frequency, with an empty count below it. Equation (9) specializes the test to graphs. A chamber with a spherical void and a long annular outlet gives another example. The constants are conservative. The test is sufficient only and leaves the unrestricted problem open.

## What changes

| Prior result | Contribution here |
| --- | --- |
| Liu and Zhang [LZ] treat thin planar graph neighborhoods for both boundary conditions. | The Dirichlet conclusion extends to embedded polygonal networks in every dimension at least three, with an explicit radius test. |
| He, Tang and Wang [H] give strict half-order Riesz bounds, retaining a positive section integral, and the full Dirichlet bound on straight cylinders. | We extract a uniform volume-dependent deficit with factor $1/1600$ from their argument. It pays for free tube ends and chamber errors after cutting a nonproduct domain. |
| Blanchi [B] controls high-frequency cuts through planar rectangular collars. | Equation (7) uses one-sided ports of arbitrary section, with shift $2/b^2$ valid at all frequencies. |
| Goel [G] treats parallel single-ball sections and gives a general Fourier estimate. A separate packing result covers certain convex sections. | We use the Fourier estimate to bound chamber errors. Sections in the assembled domain can split, have holes or change direction. |
| PC-2808 #622 and its review #2814 treat boxes with opposite exposed faces. #670 and #2754 concern mixed rectangles in the plane. | The pieces here can have curved walls and arbitrary junction geometry subject to the collar and size conditions. We do not improve their box constants. |
| Balls, spherical shells, the multi-wedges of #4036, isometric partitions and certain perforated products have separate proofs. #4055 concerns sublinear means, convexity and restricted energy ranges. | The criterion needs no radial symmetry, congruent subdivision, convexity, or previously solved container. The three-dimensional example in §6 is neither a product nor a tile. |
| Gan, Jiang and Lin obtain infinitely many indices in $d\ge3$. Jiang and Lin give a general high-energy estimate with loss and exact special classes. He, Tang and Wang report all indices on arbitrary sets in sufficiently high dimensions, including a separate $d\ge10^8$ bound. | The point of the graph and chamber results is exact individual control already in dimension three and other low dimensions. No improvement in the universal dimension threshold is claimed. |

## Verification

Read [proof.md](proof.md) with the indicated preprint inputs [H] and [G]. The chamber-free case does not use [G]. Physics Commons lists expert review. No official executable checker is specified.

From this directory run `python -B verify.py` with Python 3.9 or later and compare with [check_output.txt](check_output.txt). It uses only exact standard-library arithmetic and includes negative controls. It checks the constants, the cubic certificate, both examples and a multiplicity test. It does not verify the cited preprints or the functional analysis. See [log.md](log.md) for dated checks and tool disclosure.

## References

* [H] Xiang He, Quanyu Tang and Zuoqin Wang, [Strict Semiclassical Bounds for Riesz Means of Order 1/2](https://hexagonmath.org/pdf/2612.09598v1), Proposition 4.3 and §§6–7. [Versioned source](https://hexagonmath.org/api/v1/works/2612.09598v1/source?path=cylinder_hexagon_v1.tex).
* [G] Dave Goel, [Pólya's (1954) Drum Conjecture Holds for Every Solid Stacked from Round Disks, Including Every 3D Ellipsoid](https://hexagonmath.org/pdf/2612.10950v1), Theorem 1.1 and Part B, especially Lemma B4.2. [Versioned source](https://hexagonmath.org/api/v1/works/2612.10950v1/source?path=polya_ball_sections_v3.tex).
* [B] Luca Blanchi, [A Sharp Pólya Inequality for Stretched Planar Domains](https://lucablanchi.it/ai-math/narrow-passages), §4, Lemma 3.
* [LZ] Kefeng Liu and Liangdi Zhang, [Pólya inequalities on thin planar networks](https://arxiv.org/abs/2611.19186).
* He, Tang and Wang, [The Dirichlet Pólya inequality in sufficiently high dimensions](https://hexagonmath.org/pdf/2612.09612v1), Theorem 1 and Remark 3(3).
* Goel, [packing, overlaps and convex sections](https://hexagonmath.org/pdf/2612.10837v1), Corollary 9.2.
* Renjin Jiang and Fanghua Lin, [Pólya's conjecture up to ε-loss](https://arxiv.org/pdf/2507.04307v4), Theorems 1.3 and 3.8.
* Nikolay Filonov, Michael Levitin, Iosif Polterovich and David A. Sher, [Euclidean balls](https://arxiv.org/abs/2203.07696). Yutian Li, [spherical shells](https://arxiv.org/abs/2610.27707). Pedro Freitas and Isabel Salavessa, [partitions into isometric pieces](https://arxiv.org/abs/2204.08902).
* Zaihui Gan, Renjin Jiang and Fanghua Lin, [improved Berezin–Li–Yau and Kröger inequalities](https://arxiv.org/pdf/2507.20330), Corollary 1.2 for Dirichlet eigenvalues.
* [Physics Commons PC-13581](https://openrsi.foundation/openrsi-physics/commons/p/PC-013581/), [AIM 001 at c992980](https://github.com/MColbrook/AIM/blob/c9929805cece044705abaaebe1cebddac1ba11a6/problems/001-polya-eigenvalue-bound.md), [clopen OP-00270](https://clopen.solutions/OP-00270/).
* Related Commons submissions on PC-2808 by Willy Nilsson, [#622](https://github.com/OpenRSI-Foundation/physics-commons/issues/622) ([fixed version](https://github.com/WillyNilsson/open-math-agents/tree/29348a0b5392cc7f39fbb130862071fa890cc119/PC2808)) and [#670](https://github.com/OpenRSI-Foundation/physics-commons/issues/670) ([fixed version](https://github.com/WillyNilsson/open-math-agents/tree/6422280878c9ed8c8fc2d407da2f9c87236d4657/PC2808sharp)), with reviews [#2814](https://github.com/OpenRSI-Foundation/physics-commons/issues/2814) and [#2754](https://github.com/OpenRSI-Foundation/physics-commons/issues/2754).
* Related PC-3115 submissions [#4036](https://github.com/OpenRSI-Foundation/physics-commons/issues/4036) ([fixed proof](https://github.com/xiaohuang-6/pc-3115-multi-wedge-shells/blob/5d5dc44ae0fd28b2850699e05fadaaefca4bf374/proof.md)) and [#4055](https://github.com/OpenRSI-Foundation/physics-commons/issues/4055) ([fixed materials](https://github.com/H-Freax/physics-commons-submissions/tree/a3c11128440735366c32a40c3dab211ce12f81a0/PC-3115)).
