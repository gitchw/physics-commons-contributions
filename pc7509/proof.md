# WITHDRAWN — the five-cycle premise is false

**Correction to [Physics Commons #13933](https://github.com/OpenRSI-Foundation/physics-commons/issues/13933).** Disregard the [original proof at commit 8d3ec213356edff5bd4120765dd65048b8e08fff](https://github.com/gitchw/physics-commons-contributions/blob/8d3ec213356edff5bd4120765dd65048b8e08fff/pc7509/proof.md). I counted a fivefold outline as five triangles. The centre of the star in [Figure 6 and §4.1](https://arxiv.org/pdf/2209.01443v1#page=15) contains ten triangles. Primitivity cannot turn a nonexistent patch into a recurrent one. In fact every cycle has even length, and the proposed strict upper bound contradicts the actual spectral endpoint.

## A direct two-colouring

Use the four prototiles in [Damanik, Embree, Fillman and Mei, Definition 2.4](https://arxiv.org/pdf/2209.01443v1#page=7). The two handed versions of each shape have the same metric data. With the common leg length scaled to 1, the base is $2\sin(18^\circ)=1/\varphi$ for an acute triangle and $2\sin(54^\circ)=\varphi$ for an obtuse triangle, where $\varphi=(1+\sqrt5)/2$. The three lengths are distinct.

Traverse every triangle counterclockwise. Fix one directed edge as angular origin. Every directed side in the connected edge dual has direction $k\cdot36^\circ$ with $k$ taken modulo 10. Indeed the turns within a triangle and the reversal across a shared edge all preserve this direction grid.

Colour a triangle by $k\bmod 2$ on either leg. The turns in the following table are exterior turns in units of $36^\circ$.

| Shape | Turn at apex | Turn at either base corner | Base parity relative to leg |
| --- | ---: | ---: | --- |
| Acute | 4 | 3 | opposite |
| Obtuse | 2 | 4 | same |

The apex turn is even, so the choice of leg is immaterial. On **any** side, the tile colour is the side's direction parity plus 1 modulo 2 if its length is $1/\varphi$, and just the direction parity otherwise. The length correction agrees on the two sides of every common edge. The direction indices differ by 5 because the traversals are opposite. Therefore adjacent tiles have opposite colours.

This rule works on the entire tiling and restricts to every legal finite patch, including patches crossing supertile boundaries. It needs no inference from finite samples. In particular, there is no five-cycle and no finite radius of the asserted kind.

## Spectrum and the failed estimate

Use the infinite edge-adjacency model [T1 in Colbrook, Embree and Fillman, §6.1](https://arxiv.org/pdf/2407.20353v2#page=32). Each tile has degree three. For adjacency $A$ and the positive combinatorial Laplacian $L=3I-A$, multiplication by the two colour signs defines a unitary involution $J$. Thus $JAJ=-A$ and $JLJ=6I-L$. In particular $\Sigma=6-\Sigma$ and $\Sigma\subseteq[0,6]$ since $\|A\|\le3$.

Let $F_r$ consist of the triangles meeting the radius-$r$ disk. Their number is at least a constant times $r^2$ by the maximum tile area. Any tile in $F_r$ with a neighbour outside meets the boundary circle, so it lies in a fixed-width annulus. Disjoint interiors and a positive minimum tile area give $O(r)$ such tiles and hence $O(r)$ crossing edges. For the normalized indicator $u_r$,

$$
\langle u_r,Lu_r\rangle=\frac{|\partial_E F_r|}{|F_r|}\longrightarrow0 .
$$

Consequently $\min\Sigma=0$ and $\max\Sigma=6$. Equivalently, the alternating indicators $Ju_r$ have Rayleigh quotients tending to zero for $A+3I$. They directly refute every proposed lower bound $A+3I\ge\varepsilon I$ with $\varepsilon>0$.

The correction proves no bounded internal gap and gives no count of such gaps. The historical verification output does not test the absence or presence of odd cycles.
