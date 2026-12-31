# Lifting weak projections with at most two extra vertices

## 1. Results

All solids are full-dimensional compact convex polytopes in three dimensions with constant positive volume density. Write $g(K)$ for the volume centroid. Instability means a strict local maximum of distance to this center relative to the entire boundary. Let $V_U$ be the minimum vertex count for exactly one such point.

Let $\pi$ be horizontal projection. Call $K$ a **weak lift** if the polygon $\pi K$ has exactly one strict local maximum on its boundary of distance to $\pi g(K)$. In particular, the center comes from the solid. Count all the vertices of $K$, including those hidden in projection. Let $W$ be the least such count. Any rank-two observation can be used by taking its two rows and a third, independent row as a change of coordinates on the lift.

**Theorem 1.** Given a weak lift $K$ with $m$ vertices, there are rational polytopes arbitrarily close to $K$, with at most $m+2$ vertices, which become mono-unstable under every sufficiently small positive vertical compression factor. Each nonroot vertex then has a strictly positive directional derivative of squared distance toward some other vertex. Under the finite circle coverage condition in Section 4 the budget is $m+1$.

In particular $V_U\le W+2$. A weak lift on 12 vertices passing the circle test would give $V_U\le13$, even with ties. We do not have such a lift.

**Theorem 2.** Let $A$ be the least $k$ such that mono-unstable solids can be approximated to arbitrarily small error by hulls on at most $k$ points, in the norm with unit ball the solid's difference body. Both the solid and its approximant may vary. Then

$$
A=\min(V_U,W),\qquad A\le V_U\le A+2.
$$

Thus $A$ measures what can be proved by uniform exclusion even when arbitrarily small errors in blocking comparisons are allowed. Section 5 gives the precise equivalence and a quantitative conversion from a directed cut to an approximation bound. Theorems 1 and 2 require no previous computational exclusion.

### Background

[Peng's contact analysis](https://gist.github.com/Magicalliuning/72354fcae2eb0a5ca2c8aecd1af86920/7620b7af23a4d33502eed80f55148e8950d662e4) identifies the issue with lifting zero-margin projections. Strict comparisons survive flattening. Weak ones may fail for every sufficiently small positive thickness. The proof below first makes the comparisons strict at a prescribed center and then corrects the horizontal first moment. [Peng's projective stationarity note](https://gist.github.com/Magicalliuning/b614f7f2c58d348b0b0349c397572494/244e8ff82577289a894e5271c80354f44c3c3bd6) gives related compactness arguments. The approximation threshold here also allows arbitrary numbers of vertices in the approaching solids.

## 2. Exits and local changes of moment

Translate $g(K)$ to zero. At a point $v$, an exit to a different point $w$ means $v\cdot(w-v)\ge0$. A strict exit uses $>0$. For either a polygon or a solid,

$$
|v+t(w-v)|^2-|v|^2=2t\,v\cdot(w-v)+t^2|w-v|^2.
$$

An exit from a vertex anywhere into the hull gives an exit on an incident edge since the edge rays generate the tangent cone. Equality suffices to prevent a maximum. Strict negativity on all edge rays is uniform on the compact set of unit tangent directions and implies strict local maximality even relative to the solid. A boundary nonvertex lies inside a boundary segment and cannot be a maximum. These are the blocking comparisons used in the [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15284) and the tree method of [Bozóki et al.](https://arxiv.org/abs/2401.17906).

**Fixing the center temporarily.** Write $x_i$ for the projections of the original vertices. Choose one label of the farthest projected corner as root. Every other corner has an exit to a corner of strictly larger radius. A noncorner admits such an exit too, by expressing it as a convex combination of different corners and averaging the dot products. Send repeated copies of the root position directly to the root label. All other steps increase radius strictly, giving a tree. Let $d_i$ be the depth of label $i$.

Keeping heights unchanged, replace nonzero $x_i$ by $(1-td_i)x_i$ for small $t>0$. If $j$ is its parent the new dot product toward $j$ is at least

$$
(1-td_i)t|x_i|^2>0.
$$

A label projected to zero can be sent directly to the root and moved to $t x_{\rm root}$. No nonzero label needs it as parent. Call the perturbed solid $K_t$. All these comparisons are strict about the fixed origin. The horizontal centroid may have moved.

**Local changes of moment.** Write $M(B)=\int_B\pi x\,dx$. For a facet $F$ of $K$, denote its area, outward unit normal and area centroid by $a_F,n_F,c_F$. Define

$$
b_F(p)=\pi(p+3c_F).
$$

Call $p$ good if $\pi p$ has a strict exit to an original projected label. Goodness is open. In the projected polygon the points without a strict exit form a finite set. Indeed, besides the origin and corners, the only possibilities are perpendicular feet on edge lines. In relative facet interiors good points are dense because a facet projects to at least a segment. On any nonvertical edge only finitely many points can fail.

If $p$ is in the relative interior of a facet or edge, place a point $y=p+s u$ with $s>0$ small. An incident facet contributes a pyramid if $n_F\cdot u>0$. No other facets are visible for small $s$. The new horizontal moment minus the old one is

$$
\frac{s}{12}\sum_{F\ni p} a_F (n_F\cdot u)_+
             \big(b_F(p)+s\pi u\big). \tag{1}
$$

This follows by decomposing the added region into pyramids over the visible facets, whose interiors are disjoint. The volume and centroid of each are base area times height divided by three and $(y+3c_F)/4$, respectively. At an edge the two outward normals are linearly independent, so any two positive coefficients of the two $b$ vectors in the first-order term can be prescribed. At a facet any single positive coefficient is possible. These formulas are uniform over compact parameter sets in the indicated relative interiors with bounded $u$.

For two points over distinct features with no common incident facet, the contributions add exactly for small $s$. The midpoint of the two limiting positions satisfies every facet inequality strictly. The new segment still meets $K$, so the hull is the union of the two single-point extensions, by decomposing the segment at a point of $K$. The additions have disjoint interiors since their visible facet sets are disjoint.

**Continuity used below.** All hulls near $K$ contain a fixed ball around zero and are uniformly bounded. A Hausdorff change of size $\eta$ changes volume and first moments by $O(\eta)$, by sandwiching one body between dilates of the other with factors $1\pm\eta/r$ using the common inradius $r$. This also applies after adding the same points to both hulls. In particular replacing $K$ by $K_{s^2}$ in (1) incurs only $O(s^2)$ error, without any condition on how polygonal facets subdivide.

We will use the following consequence of the [Brouwer fixed point theorem](https://mathworld.wolfram.com/BrouwerFixedPointTheorem.html). If continuous maps on a closed disk about $z_0$ converge uniformly to $B(z-z_0)$ for an invertible matrix $B$, then the maps have a zero there for all sufficiently late indices. Indeed $z\mapsto z-B^{-1}f(z)$ sends the disk into itself for a sufficiently close map $f$. The same holds for a differentiable limiting map with a zero and invertible derivative at $z_0$, by first choosing a sufficiently small disk so the linearization error after applying $B^{-1}$ is less than half the radius.

## 3. Two points suffice

We first find two good locations with independent control of the horizontal moment at a positive cancellation. This step works for general polygonal facets.

For each facet let $D_F$ consist of the directions on the unit circle of the nonzero vectors $b_F(p)$ for $p$ in its relative interior. This is an open arc or the entire circle. For a nonvertical facet this follows by projecting an open planar region and taking directions. For a vertical facet the region projects onto a relatively open segment on a supporting line of the polygon, and the affine combination defining $b_F/4$ stays on that line away from zero. In either case one can vary the angle with nonzero derivative at any nonzero vector. Requiring a good location removes at most finitely many directions.

Put $D=\bigcup_F D_F$. It is not contained in a closed semicircle. In fact, coning from zero gives a positive weighted sum of the projected facet centroids equal to zero, and they span the plane. To see the span, if a horizontal vector $v$ annihilated all $c_F$, applying the divergence theorem to $(v\cdot x)v$ would give $|v|^2\operatorname{vol}(K)=0$. Each nonzero projected centroid supplies a direction in $D$.

**Case 1.** Suppose $D_F$ meets $-D_G$ for distinct facets. Choose opposite directions in the open overlap avoiding the finitely many bad directions on either side. Choose good interior locations and positive coefficients that cancel their vectors. Vary the first coefficient and slide its location along a short segment in the first facet with nonzero angular derivative. The first-order sum has an invertible two-variable derivative at this cancellation, since one variation is radial and the other has a transverse component.

**Case 2.** Otherwise $D\cap(-D)$ is empty. Indeed a single facet supplying both antipodes would have the origin in the interior of its convex vector region and hence supply all directions, implying Case 1. Each $D_F$ lies in a single component of the closed set $S^1\setminus(-D)$, as does its closure. At least two components are used. If all of $D$ lay in one connected arc avoiding $-D$, it would lie in a semicircle. To see this, cut the circle outside that arc and take the extreme points of the closure of $D$ in its interval coordinates. If their spread exceeds $\pi$, a direction of $D$ near the lower end has its antipode strictly between the extremes, a contradiction.

We claim there are facets $F,G$ assigned to different components, sharing a nonvertical edge $e$, with $b_F(p),b_G(p)$ linearly independent at some good $p$ in its relative interior.

To prove the claim, suppose no such transition exists. On a nonvertical edge joining different components the two vectors vary with the same nonzero velocity. Their determinant is affine in the edge parameter and must vanish identically, by density of good points. When nonzero the directions belong to the closures of the respective arcs, so cannot coincide. Thus they are antipodal. Their difference is constant and nonzero, so both vectors are parallel to the projected edge. Each direction is an endpoint of its assigned component since it lies in the closure of $-D$.

Write $l$ for a unit normal to the projected edge line and $d=l\cdot\pi p$. Parallelism gives

$$
l\cdot\pi c_F=l\cdot\pi c_G=-d/3.
$$

On either the upper or lower roof, adjacent projected tiles have centroids strictly on opposite sides of the common edge line, which rules this out. The upper roof consists of the facets with positive vertical normal component. Their projections tile the polygon, since each vertical fiber has a unique top endpoint. The lower roof works the same way. Within each roof the tile adjacency graph is connected, by a generic path in the polygon. Thus each roof uses just one component. A vertical facet cannot participate in the displayed equality either, since its projected centroid has coordinate $d$ and a supporting line has $d\ne0$. A vertical facet borders both roofs along nonvertical edges, by its upper and lower boundary chains in its own plane. So if any vertical facet exists, all facets use the same component, already a contradiction.

Otherwise the roofs must have different components and meet along the whole polygon boundary. Each polygon side contains the projection of a nonvertical edge common to the roofs. Its direction up to sign must be one of at most two endpoint directions of the upper component. A convex polygon with at most two unoriented side directions has at most four corners.

For completeness, a weak lift needs at least five projected corners. From any vertex $v$ of the lift, coning the boundary and averaging the tetrahedral centroids gives $-v/3\in K$. Scale a farthest projected corner $r$ to length one. Some projected corner has dot product with $-r$ at least $1/3$. Choose exits between actual polygon corners and traverse the path from this corner to $r$ in reverse. Each step multiplies length by at most the cosine of its turn. Include the final angle to $-r$ to bound the dot product. These angles sum to at least $\pi$ and have positive cosines. With at most three steps, padding by zero turns to four angles and using concavity of $\log\cos$ bounds the product by $\cos^4(\pi/4)=1/4$. This proves the claim.

Now take the shorter arc between the two independent directions at $p$. It meets the open set $-D$ in its interior, since otherwise it would connect the components. We can choose a direction there opposite to $b_H(q)$ at a good interior location $q$ on a **third** facet $H$. Indeed, use angular coordinates $0,\theta$ for the endpoints, with $0<\theta<\pi$. The antipode of an interior direction lies strictly between $-\pi$ and $\theta-\pi$. If this antipode belonged to $D_F$, that open arc would also contain $\theta-\pi$ because it has length at most $\pi$ and approaches $0$. This would contradict disjointness from $-D_G$ by approximation. The same applies with roles reversed. Avoid the finite bad directions.

A positive linear combination of $b_F(p),b_G(p)$ equals $-b_H(q)$. Vary these two coefficients near that choice and keep the third at one. The first-order sum vanishes at the chosen parameters and has invertible derivative. The two locations share no incident facet, since the only ones at $p$ are $F,G$.

**Completing the construction.** In either case apply (1) with these two locations and the indicated parameters on a small closed disk about the cancellation. The directions $u$ can be chosen continuously by solving the one or two normal equations. Use the same added points with $K_{s^2}$. Its resulting horizontal moment divided by $s$ converges uniformly to the first-order sum. Brouwer's theorem in the form above therefore gives exact horizontal moment zero for all sufficiently small $s>0$. The two new points retain strict exits by openness, as do the original labels by construction about zero.

The hull may discard labels. This cannot invalidate an exit, since its target is still in the hull. A farthest projected label exists and cannot have a strict exit, so only the designated root can be farthest and no other label ties it. Vertical scaling by $\epsilon>0$ transports the volume centroid by the same map. Each exit dot product is its strictly positive horizontal value plus $\epsilon^2$ times a fixed vertical term. For sufficiently small $\epsilon$ all exits persist and the root stays uniquely farthest. Its dot products to other labels are strictly negative. One may approximate all the uncompressed labels by rational points first, even in the original untranslated coordinates. Full dimension, strict comparisons relative to the recomputed horizontal centroid and the unique largest projected radius persist by continuity. This proves the general assertion of Theorem 1.

## 4. A finite test for using one extra point

Use any finite list of the following **open** sectors. A sector between two independent vectors consists of directions of strictly positive linear combinations.

1. On a triangular facet $F$ choose a segment $[p,q]$ in its relative interior, all of whose points are good. Use the sector between $b_F(p)$ and $b_F(q)$. A sufficient test for goodness is a common strict target at both endpoints, by concavity of $x\mapsto x\cdot(w-x)$.
2. On an edge with two triangular incident facets $F,G$, choose a good relative interior point $p$. Use the sector between $b_F(p)$ and $b_G(p)$.

If the sectors cover the circle, **one** new point suffices. To prove this, take $t\downarrow0$ in Section 2. If $M(K_t)=0$ along a subsequence we already have what we need. Otherwise take a subsequence with $s=|M(K_t)|>0$ and $-M(K_t)/s\to d$. Fix a sector containing $d$. Its triangular facets persist under the perturbation since all other labels satisfy their supporting inequalities strictly. Transport the chosen positions by their barycentric coordinates.

In the edge case take the two positive coefficients expressing $d$ in the indicated basis as the two free parameters of (1), using the perturbed areas and normals. In the segment case use a location along the segment and a positive scalar. Linearity of $b_F$ on the segment gives an interior position and scalar representing $d$, with independent derivatives in the two variables. Apply (1) to the actual perturbed facets. On a small closed disk of parameters, no other facet becomes visible for sufficiently small $t$. Indeed any sequence of such extra facets has a limiting supporting plane through the chosen location. A facet contains three original labels, fixed along a subsequence, whose limits are noncollinear because they are distinct extreme points. The limiting plane therefore defines an incident facet of $K$, already triangular with no other labels.

The total moment divided by $s$ now converges uniformly to the parameterized first-order contribution minus $d$. The same disk argument gives a zero. Using actual triangular facets here avoids any assumption on how $s$ compares with $t$. The strict exits and rational approximation follow as before.

## 5. The uniform threshold

For a solution $K$ and any polytope $P$ define $e(K,P)$ as the least $e\ge0$ such that

$$
K\subset P+e(K-K),\qquad P\subset K+e(K-K).
$$

This is a Hausdorff distance in a body-dependent norm. The approximant may be outside $K$ and need not share any vertices with it. Let $A$ be the least $k$ for which the infimum of $e(K,P)$ over all solutions $K$ and approximants $P$ with at most $k$ vertices is zero.

For $k\ge4$ say the **uniform cut** holds if there exists $\delta>0$ with the following property for all solids $P$ on at most $k$ vertices. Given a reference center $c$, write $v_i=P_i-c$, $R=\max_i|v_i|$. If $|g(P)-c|\le\delta R$, choose any farthest label $0$. Some nonempty set $S$ excluding $0$ satisfies

$$
v_i\cdot(v_i-v_j)>\delta R^2 \qquad(i\in S,\ j\notin S).
$$

This uses the directed cut in [Peng, Theorem 2](https://hexagonmath.org/pdf/2612.01593v1). We prove

$$
\text{uniform cut at }k\quad\Longleftrightarrow\quad
k<\min(V_U,W)\quad\Longleftrightarrow\quad k<A.
$$

**Failure of the cut gives a weak limit.** If there is no uniform $\delta$, take counterexamples with $\delta\to0$. At the reverse inequality every vertex can reach the designated root in the directed graph, since otherwise the vertices unable to reach it form a cut. Pass to a fixed number of labels and a fixed tree of shortest paths toward the root.

In each solid send a maximum-volume tetrahedron of its vertices to $0,e_1,e_2,e_3$ by an affine map, where the $e_i$ are coordinate vectors. Each resulting label lies in $[-1,1]^3$ by determinant comparison replacing one tetrahedron vertex. Pass to limiting labels, whose hull $B$ contains the standard tetrahedron. The normalized centroids converge to $g(B)$ by continuity. Write $L_j$ for the linear part of the inverse affine map divided by the original $R$. Its columns have norm at most two, being normalized differences of the original labels. Pass to $L_j\to L$. The observed vectors $v_i/R$ thus converge to $L(b_i-g(B))$ for the limiting labels $b_i$, since the center errors divided by $R$ tend to zero.

The maximum limiting radius is one. The limiting tree gives weak comparisons. From any extreme observed position other than the root, follow coincident labels to the first distinct target. It provides a weak exit. Thus only the root can be a strict maximum, and it is one since it is farthest. Rank one is impossible because the image interval has two strict endpoint maxima relative to the interval, with its center interior. Rank three gives a true solution on at most $k$ vertices, and rank two gives a weak lift on at most $k$ by completing coordinates.

**Conversely**, an actual solution already violates the cut by its tree. For a weak lift, flatten vertically by factors tending to zero. Pass to a fixed farthest label along a subsequence. It projects to the farthest corner and can serve as root in the tree of Section 2. Each normalized comparison has limiting cost at most zero, so the cut fails for every fixed positive tolerance eventually.

**Approximation in the presence of a cut.** Suppose the cut holds with $0<\delta\le1/4$. We show that

$$
e(K,P)>\delta^2/40 \tag{2}
$$

for every solution $K$ and every such $k$-vertex or smaller approximant. Suppose $e=e(K,P)\le\delta^2/40\le1/640$. Translate $g(K)$ to zero. By coning, $-K\subset3K$, so support functions give

$$
(1-4e)K\subset P\subset(1+4e)K.
$$

In particular $P$ is full-dimensional. Rescale both so the largest radius in $P$ is one. The ordinary Hausdorff distance is at most $\eta=2e/(1-4e)$, since $K-K$ has radius at most $2/(1-4e)$. The inner dilate has zero first moment. Bounding the remaining moment with the outer shell gives

$$
|g(P)|\le\frac{1+4e}{1-4e}
\frac{(1+4e)^3-(1-4e)^3}{(1-4e)^3}
\le 30e\le\delta .
$$

The numerical inequality follows by expanding the numerator difference as $24e+128e^3$ and using $e\le1/640$ in the remaining factors. Apply the cut to $P$ about zero.

Write $C,D$ for the convex hulls of the labels in $S$ and outside it. Put $a=\max_{x\in C}|x|^2$. At $t=\delta/4$, every point of $(1-t)C+tD$ satisfies

$$
|x|^2\le a-2t\delta+4t^2=a-\delta^2/4.
$$

Indeed it suffices by convexity to check pairs of labels, where the cut and diameter two give the bound. In particular $a\ge\delta^2/4$.

Split $P$ into the unions of $(1-u)C+uD$ for $0\le u\le t$ and $t\le u\le1$. Enlarge both closed pieces by the Euclidean ball of radius $\eta$ and intersect each with $K$. They cover $K$. Their overlap is within $\eta$ of the section at $t$, since one can interpolate the two nearby representations in $P$ until their coefficient on $D$ equals $t$. Hence the overlap has radius at most

$$
\sqrt{a-\delta^2/4}+\eta < \sqrt a-\eta.
$$

Here the difference of the square roots is at least $\delta^2/8$ and $\eta<\delta^2/16$. Each piece contains a point of radius at least $\sqrt a-\eta$ by approximation of the farthest label in its group. Maximizing on each compact piece gives two distinct local maxima on $K$ away from the overlap. They must be vertices and strict, by the edge test and the strictly positive quadratic term at a tie. This contradicts the defining condition on $K$.

**Zero approximation error in the limit.** For $k\ge V_U$ take the solid itself. For $k\ge W$ use Theorem 1 to approach the weak lift by hulls which become actual solutions upon compression. Before compression they contain a common ball of positive radius and tend to the lift in ordinary Hausdorff distance, so their intrinsic approximation errors with that lift tend to zero. Applying the same invertible compression to both bodies leaves the intrinsic errors unchanged. This proves the equivalence and Theorem 2. Counts below four are impossible by the inner inclusion for small $e$.

**Numerical consequence using an external certificate.** With the ten-vertex cut $\delta=1001/10^7$ from [rongou's pinned proof](https://github.com/rongou/open-math-agents/blob/9706adcab4a27208092d76b43e264b0e9511e6c9/evidence/physics/fewest-vertices-homogeneous-mono-unstable-polyhedron/rongou-1/README.md), (2) yields

$$
e(K,P)>1/4{,}000{,}000{,}000
$$

for any approximant with at most ten vertices. See the [external replay receipt](log.md#external-replay-receipt). This application relies on the external geometric reduction. The local program checks only the conversion of the constant for this application. The cited pairwise separation bound rules out covering all vertices by small neighborhoods of ten representatives. Here a vertex can instead approach any convex combination of the approximating points.

## 6. Exact controls

The examples in [check.py](check.py) are generated by the following rational rules. Start with $(x,y)=(1,0)$ at height zero. For successive $t$ from $(78,40,45,42,38,42)/100$ replace

$$
(x,y)\gets \frac{(x-ty,y+tx)}{1+t^2}.
$$

At each step add both $(x,\pm y)$ at the corresponding height from $(0,0,14,0,68,0)/100$. Finally add $(x+3/1000,0,h)$ using the last $x$. Labels start at zero, with the positive ordinate first in each pair.

* At $h=1$ this gives a rational 14-vertex upper control for every vertical scale $0<\epsilon\le1/100$. It matches the known count.
* To plant ties, let $m(h)$ be 24 times the horizontal first moment in the first coordinate, $a=94/100$, $b=96/100$. Take $h_*=a+(b-a)m(a)/(m(a)-m(b))$. The program recomputes $m(h_*)=0$ directly. By symmetry the other horizontal moment vanishes. The twelve arm labels have zero best exit dot, while the last label has a strict exit. Each arm corner really is extreme in projection, since the supporting radial line through it contains only that corner and its predecessor, as can also be checked by the program. Direct compression by $1/100$ gives seven unstable labels.
* At this same $h_*$ the triangular sectors of Section 4 cover the circle. The sample points along edges use proportions $1/30,1/2,29/30$. In triangles they are $29/30$ of a corner plus $1/30$ of the facet centroid. For a finite nonempty family of open arcs it suffices that every endpoint is covered. Otherwise a boundary point of the union would be an uncovered endpoint. The code checks this by determinants. Thus there are arbitrarily close lifts admitting strict recovery with at most 15 vertices.
* An explicit one-point modification is to append $(x+4/1000,0,h_*+1/50)$. This produces a 15-vertex strict example for the same scale interval. It illustrates a change of centroid. The proof of arbitrarily close recovery uses Section 4.

The program enumerates supporting planes by triple tests, recovers complete coplanar faces and checks extremality by facet incidence. It cones a triangulation from every vertex and requires agreement of the volume and first moment sums. For the interval claims it tests a common target at both endpoints in $\epsilon^2$, since each dot product is affine in that variable. The lower margin is in the dot product units of the unscaled horizontal coordinates. The code checks the examples and the last constant in Section 5. The general theorems are proved in the text.
