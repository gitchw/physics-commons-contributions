# Counting first-corner paths by geometric length

## 1. Result

Fix an integer $m\ge 3$. Let $P$ be a bounded simple planar polygon with $m$ labeled vertices. Edges have positive length and the polygon has an interior. Write $N_P(R)$ for the number of vertex-to-vertex billiard trajectories of positive total Euclidean length at most $R$, with specular reflections at open edges and no intermediate vertex. We allow the two vertices to coincide. The upper bounds hold with orientations counted separately and with polygon sides included. All logarithms are natural.

**Theorem.** Put

$$
B(P)=\limsup_{R\to\infty}
\frac{\log(2+N_P(R))\,\log\log R}{(\log R)^2}.
$$

Then

1. $B(P)\le m/2$ for every such polygon.
2. $B(P)\le 1$ for Lebesgue-almost every such polygon in the $2m$ real vertex coordinates.

In particular, for almost every table and every $\epsilon>0$, all sufficiently large real $R$ satisfy

$$
N_P(R)\le \exp\left((1+\epsilon)\frac{(\log R)^2}{\log\log R}\right).
$$

This is a partial answer to [Physics Commons PC-15831](https://openrsi.foundation/openrsi-physics/commons/p/PC-015831/). The exponent on $R$ in this last bound still tends to infinity. Even $B(P)=0$ would by itself fall short of the requested polynomial bound.

We use the idea of joining endpoints of neighboring diagonals from [Scheglov, Lemma 3.3 and Section 4](https://arxiv.org/abs/1208.4679). The partition here is by metric radius. We bound reuse of a joining segment from its midpoint, count occupied scales even without a smallest-gap estimate, and use a short moving window. For the measure statement, we first use the deterministic estimate to restrict which unfolding polynomials need to be tested across parameter space.

## 2. Metric setup

Glue two copies of the closed polygon along corresponding sides. In this double $X$, mark all vertices, including any of total angle $2\pi$. Off the marks we have Euclidean charts, using reflection to continue across a seam. A vertex of polygon angle $\omega$ has a cone neighborhood of angle $2\omega$, also when $\omega>\pi$. Both copies have the original plane coordinates when considered separately.

Let $\mathcal D(R)$ consist of oriented straight geodesic segments on $X$ of length in $(0,R]$ from a mark to a mark with no mark in the open segment. Count different initial germs separately. A billiard path lifts by starting in a prescribed copy and switching copies at reflections. A path along a seam can be included directly. Thus $N_P(R)\le M(R):=\#\mathcal D(R)$. Define

$$
F(R)=1+\sum_{\gamma\in\mathcal D(R)}\frac{1}{\ell(\gamma)}.
$$

We have $M(R)\le R F(R)$. Here and below implicit constants can depend on the table.

Choose $\rho>0$ so that the disks of radius $10\rho$ at the marks are disjoint embedded cone disks. A segment leaving a cone tip is radial until its first exit from this disk, hence every member of $\mathcal D(R)$ has length at least $10\rho$. A geodesic from a regular point to the tip staying inside the disk must also be radial. These facts follow by developing polar coordinates locally along the straight segment, or by constancy of its angular momentum about the tip.

A nonsingular segment of length $R$ crosses $O(1+R)$ seams. The same assertion holds for the edges of any fixed finite triangulation of the two copies by polygon vertices. Count transverse crossings, treating a segment lying along an edge separately. Indeed, cover the surface by smaller vertex disks and regular chart disks, each of the latter meeting at most one edge in a single straight portion. Take the vertex disks small enough that they meet only incident edges. Subdivide in lengths below a Lebesgue number of this cover. In a vertex disk a straight segment avoiding the tip sweeps less than $\pi$ in a lifted angular coordinate, so the positive minimum angle between successive edge germs bounds the number of crossings there. A segment starting or ending at the tip is handled by radiality. In particular no infinite succession of crossings in bounded time is needed to define the continuation of a regular ray up to its first mark.

For a fixed ordered seam word, starting copy and endpoints, unfolding fixes the endpoint displacement and hence at most one such segment in that copy. Each initial sector in one copy has angle less than $2\pi$. This proves finiteness at finite radius. The disk sizes, crossing bounds and bounds for $M(R_0)$ at fixed $R_0$ can be chosen uniformly on a compact family with fixed nondegenerate triangulation and gluing. For example, identify nearby doubles triangle by triangle by their affine maps. On compact parameter sets the maps and inverses have bounded Lipschitz constants, the minimum triangle angle stays positive, and each vertex star contains a uniform cone disk. Outside the smaller stars nonincident edges stay separated. This gives the same short-piece argument uniformly.

## 3. Consecutive directions give a triangle

At each vertex take separately the two open angular sectors in the two copies. In each, order all directions of segments in $\mathcal D(R)$ from that vertex. A direction has just one first hit. Keep seam directions outside these lists, where they account for only finitely many fixed segments.

For consecutive directions with gap $\phi<\pi$, put their planar endpoints at $U,V$ on the two boundary rays from a common apex $A$, with the actual radial lengths $r_1,r_2\le R$. There is a local isometry from the open planar sector of this gap, truncated at radius $R$, into the regular part of $X$. Namely, send polar coordinates to the corresponding point on the ray from the mark. No ray in the open gap hits a mark up to radius $R$. Near each interior point this construction is ordinary straight continuation in a finite chain of Euclidean charts along its ray, starting in the initial cone sector. It is therefore a local isometry even when different rays visit the same region of $X$.

The sector is convex, so the map is distance nonincreasing into the surface path metric and extends continuously to its closure. Along either bounding radius up to the first mark it agrees with the given ray by local continuation and continuity. The open chord $UV$ is strictly inside the sector and the radius cutoff, including when both radii equal $R$. It therefore maps to a straight segment without an intermediate mark, with marked endpoints. In particular, the base length $d=|UV|$ satisfies

$$
10\rho\le d\le |r_1-r_2|+R\phi. \tag{1}
$$

This reasoning uses no global injectivity of the triangle. It also handles coincident endpoint marks and a chord along a seam.

Fix a window $1\le b\le R/4$ for large $R$. Call a direction new if its length exceeds $R-b$. Consider gaps with both endpoints new and

$$
0<\phi\le \rho/(100R).
$$

Call these gaps small. By (1), $d\le b+\rho$ and the radii are different. Direct the base from the nearer endpoint $U$ to the farther endpoint $V$. In coordinates with midpoint $O=0$, $U=(-d/2,0)$ and $V=(d/2,0)$, write $A=(-h\cos\beta,\pm h\sin\beta)$ with $0<\beta<\pi/2$. The negative first coordinate follows from $r_1<r_2$. The median formula and the area give

$$
R/2\le h\le R,\qquad
\Delta:=|\det(U-A,V-A)|=dh\sin\beta=r_1r_2\sin\phi.
\tag{2}
$$

Indeed $h^2=(r_1^2+r_2^2)/2-d^2/4$. The small-gap cutoff and $d\ge 10\rho$ give $\beta<1/10$.

## 4. Multiplicity at a fixed base

Let $S(R)$ be one plus the number of dyadic intervals $[2^j,2^{j+1})$, $j\in\mathbb Z$, containing a positive absolute determinant of two endpoint displacement vectors of segments in $\mathcal D(R)$ from the same initial sector. All vectors are in the plane of that copy, with their respective initial vertices subtracted. We will give two bounds for $S$.

**Packing lemma.** A fixed oriented segment of length $d$ on $X$ can serve as the directed base of at most $C(R^2/d)S(R)$ small gaps, summed over all sectors.

To prove it, identify the planar triangles along the base, using the same frame in the surface at the midpoint. Separate the two possible sides of the base and reflect coordinates if needed so the apex has positive height. In particular the local isometries for a pair of triangles agree near $O$ after this identification. Here the base is specified as a parametrized geodesic with orientation, so even a repeated visit to its midpoint causes no ambiguity. By (2), for fixed $d$ each occupied determinant interval gives only a bounded number of dyadic intervals for $\beta$, since $h$ is between $R/2$ and $R$ and $\sin\beta$ is comparable to $\beta$.

Consider two of the triangles with $h_1\le h_2$. We claim that if

$$
|\beta_1-\beta_2|\le \frac{\rho d}{100 R^2}\,\beta_2, \tag{3}
$$

then the gaps are identical. Write $e_i=(-\cos\beta_i,\sin\beta_i)$, so $A_i=h_i e_i$. For $0<s\le h_2-\rho$, the point $z=s e_1$ lies in the open second triangle. In fact at the height of $z$ the cross section has center $\lambda A_2$ and half-width $(1-\lambda)d/2$, where

$$
\lambda=\frac{s\sin\beta_1}{h_2\sin\beta_2}.
$$

Since $\sin\beta_2\ge\beta_2/2$ and $d\le R$, (3) gives $\lambda\le 1-\rho/(2R)$ and

$$
|z_x-\lambda (A_2)_x|
=\frac{s|\sin(\beta_1-\beta_2)|}{\sin\beta_2}
\le \frac{\rho d}{50R} < (1-\lambda)d/2.
$$

If $h_2-h_1\ge\rho$, this puts $A_1$ in the open second triangle. The two images agree along $OA_1$ up to its endpoint by uniqueness of regular geodesic continuation, and then by continuity. That endpoint cannot be both regular and marked.

Otherwise use $s=h_1-\rho$. The maps agree at $z$ and in a neighborhood of it by continuation along $Oz$. From there the two straight segments to $A_1,A_2$ have lengths $\rho$ and at most $2\rho+R|\beta_1-\beta_2|<3\rho$, respectively. Their images stay inside the $10\rho$ cone disk of the first endpoint. The second endpoint must therefore be the same mark. Uniqueness of the radial segment in that disk forces equality of the two lengths and initial directions at $z$, so $A_1=A_2$. The planar triangles now coincide. The maps agree throughout their connected interiors by extension of their common local isometry germ. On a sufficiently small punctured sector next to the apex both maps then give exactly the same rays in the same cone disk, hence the same angular gap in the original lists. This proves the claim.

Within a dyadic interval $[u,2u)$, distinct angles must thus be separated by at least $u\rho d/(100R^2)$. Packing the interval and summing over the two sides and occupied scales proves the lemma.

## 5. A moving window

A run of new directions in one ordered list has one more direction than its number of internal gaps. Each old direction has length at most $R-b$. The number of runs is at most the number of old directions plus one. Over all sectors the number of gaps wider than $\rho/(100R)$ is $O(R)$, by total angular length. Each remaining internal gap has an oriented base in $\mathcal D(b+\rho)$. Hence the number of new directions, for $R$ large enough to include all seam segments as old, is bounded by

$$
M(R-b)+O(R)+C R^2 S(R)\sum_{\gamma\in\mathcal D(b+\rho)}1/\ell(\gamma).
$$

Weight each new direction by at most $1/(R-b)$. Since $M(R-b)/(R-b)\le F(R-b)$, adding the old weights gives, for a table-dependent constant $C$,

$$
F(R)\le 2F(R-b)+C R S(R) F(b+\rho).
\tag{4}
$$

In particular, if $S(R)=O(R^\sigma(\log R)^k)$ with fixed $\sigma,k\ge0$, then

$$
\limsup_{R\to\infty}\frac{\log(2+M(R))\log\log R}{(\log R)^2}
\le (1+\sigma)/2.
\tag{5}
$$

Indeed set $t=\log R$, $b=R(\log t)^2/t$, and $H(R)=\exp(a\, t^2/\log t)$ for $a>(1+\sigma)/2$. For large $R$ this window satisfies the earlier conditions. For $f(t)=t^2/\log t$ we have $f'(t)\sim 2t/\log t$. The decreases in log radius from $R$ to $R-b$ and $b+\rho$ are respectively asymptotic to $(\log t)^2/t$ and $\log t$. Thus

$$
\log \frac{H(R)}{H(R-b)}\sim 2a\log t,\qquad
\log \frac{H(R)}{H(b+\rho)}\sim 2a t.
$$

Consequently the right hand side of (4) with $F$ replaced by $H$ is at most $H(R)$ for all large $R$. Both arguments on the right are then at least $e^e$ and at most $R-1$. Dominate $F$ on the initial bounded interval starting at $e^e$ by a constant times $H$, then induct in unit intervals. The factor $R$ in $M(R)\le RF(R)$ is negligible in (5). Let $a$ decrease to the threshold. The proof is uniform on families with uniform geometric constants and uniform bounds for $S$.

## 6. Occupied scales on every table

Write the reflection in side line $i$ as $x\mapsto A_i x+t_i$ and let $G_n$ be the set of products of at most $n$ linear parts, including the identity. In complex notation $A_i z=e^{2\mathrm i\theta_i}\overline z$, where $\theta_i$ is a side direction. Thus a product has phase twice an alternating sum of the $\theta_i$, applied to $z$ or $\overline z$. The integer coefficients have size at most $n$ and sum to 0 or 1 according to parity. In particular

$$
|G_n|\le 2(2n+1)^{m-1}. \tag{6}
$$

Take $n=\lceil C_P(1+R)\rceil$ large enough for the crossing bound. In the initial copy the unfolded displacement is the composition of the side reflections in crossing order applied to the terminal vertex, minus the initial vertex. Expanding the affine composition gives a sum of at most $n+2$ signed vectors $g v$ with $g\in G_n$ and $v$ one of the vertices or one of the $t_i$. Indeed a translation term is multiplied by the linear prefix preceding it. The two copies use the same initial polygon coordinates.

Since $\det(gv,hw)=\det(g)\det(v,g^{-1}hw)$, every absolute determinant in Section 4 is an integer combination of at most $D=O((1+R)^{m-1})$ fixed real generators for this radius, drawn from $\det(v,k w)$ with $k\in G_{2n}$. The coefficients have absolute value at most $H_0=(n+2)^2$. No arithmetic independence is needed.

From the occupied dyadic intervals choose the more numerous parity of the indices, and one positive value per chosen interval. In increasing order successive selected values have ratio greater than two, so each exceeds the sum of all its predecessors. The $q$ chosen values have $2^q$ distinct subset sums. Those sums use coefficient vectors with entries between $-qH_0$ and $qH_0$, giving

$$
2^q\le (2qH_0+1)^D.
$$

This implies $q=O(D\log(2DH_0))$ by taking logarithms and absorbing $\log(q/D)$ into a constant plus $(q/D)(\log 2)/2$ when $q\ge D$. The case $q=0$ is immediate. Hence

$$
S(R)=O(R^{m-1}\log R).
$$

Equations (4) and (5) prove part 1 and the same bound for the double. In particular, uniformly on each compact family described in Section 2,

$$
2+M(R)\le \exp\big(O((\log(2+R))^2)\big).
\tag{7}
$$

Only this coarser consequence is needed next.

## 7. How many unfolding words occur across a parameter set?

Discard the null set of collinear vertex triples. Each remaining polygon has a triangulation by its vertices which stays nondegenerate with the same labels and orientations on a neighborhood. The simple polygon locus in question can therefore be covered by countably many compact parameter boxes $K$ of this kind in $\mathbb R^{2m}$. Work on one box and use the triangulated double. The constants in (7) and the crossing estimates are uniform here.

A word of size $n$ records $n$ successive complete triangle traversals between transverse open-edge crossings. It includes the labeled triangle, with copy, and the ordered entry and exit edges at every step. It must be realized by a straight trajectory avoiding the marks on the recorded portion. Let $W_n(P)$ be the set of such words. We show

$$
\max_{P\in K}|W_n(P)|\le\exp(O(\log^2(2+n))),\qquad
\left|\bigcup_{P\in K} W_n(P)\right|\le\exp(O(\log^3(2+n))).
\tag{8}
$$

**One table.** Develop the triangles of a realized word in the plane. Shared internal edges in a copy need no change of chart, and crossing a seam reflects the next copy. A directed line realizes the word precisely when it cuts each prescribed pair of open edges in the required order. Convexity of each triangle then gives the whole intervening traversal, and the shared crossing agrees in both adjacent triangles. Overlap of nonconsecutive planar triangles is immaterial.

Choose such a line in a direction parallel to no developed edge and to no difference of distinct developed vertex positions. This is possible by openness and finiteness. Translate it normally to the end of the interval of offsets realizing the crossings. The interval is bounded and open, since each prescribed edge imposes an open interval. At least one crossing now hits a vertex, and all crossings hitting vertices do so at the same planar point by the direction choice. The ordered crossing positions have nondecreasing limits. Between two crossings at that point all intervening crossings must also take place there. Consecutive coincident crossings meet at the common vertex of their triangle, so the collapsed block is at one surface mark. Its number of edges is uniformly bounded. Indeed for lines just before the limiting offset, the traversals between the first and last of those crossings have total length tending to zero and Section 2 applies.

The remaining crossings before and after this block can be read, in reverse and forward order respectively, along two rays from that mark. On each side of the block the line leaves the mark into a triangle and subsequently crosses the remaining prescribed open edges. There are no other vertex hits, by the choice of direction. A side with no remaining crossings gives an empty list. To count all such ray lists of at most $n+1$ crossings, partition the directions at each mark by the finitely many edge germs and by all first-mark hits of length at most $(n+3)D_0$, with $D_0$ an upper bound on the triangle diameters. On each complementary interval the first $n+1$ crossed edges are constant. They exist since each triangle traversal has length at most $D_0$, and vary locally constantly by transversality. A trajectory with any required finite transverse prefix can be perturbed to avoid the partition cuts while preserving that prefix. Thus allowing every prefix length gives at most

$$
C(n+2)\big(1+M((n+3)D_0)\big)
$$

choices per side, including triangle labels. The bounded central block and the incident triangle choices contribute at most a constant factor. Squaring the list bound and using (7) proves the first estimate in (8).

**Polynomial tests.** For a prescribed combinatorially compatible word, the developed vertices are rational in the $2m$ vertex coordinates, with positive denominators and degrees $O(n)$. In fact reflection in the line through $p,p+u$ is

$$
x\longmapsto p+\left(2uu^{\mathsf T}/(u^{\mathsf T}u)-I\right)(x-p).
$$

Use the product of the original squared side lengths encountered, with repetitions, as a common denominator. The compositions use the original side reflections on the right of the current chart. The entries before division are integer polynomials.

For a line $a x+b y+c=0$ directed by $(b,-a)$, prescribe opposite signs at the ends of each crossed edge, choosing which end is positive according to whether the line enters or leaves the oriented triangle. This choice is determined by the directed boundary order, which is fixed by the labels and chart parity. Opposite signs guarantee a transverse open crossing and rule out a zero normal. For example, on an edge ordered along the counterclockwise boundary, entry requires a positive sign followed by a negative sign, and exit requires the reverse. The tests per triangle together express feasibility by $O(n)$ strict homogeneous linear inequalities in $a,b,c$ with polynomial coefficients of degree $O(n)$ after clearing denominators.

Feasibility is determined by the signs of $n^{O(1)}$ polynomials of degree $O(n)$ in the coordinates, with harmless constants at $n=1$. For clarity, eliminate one line variable at a time. Take the signs of its coefficients, retain the inequalities with zero coefficient and require every lower bound to be strictly less than every upper bound. With denominators cleared using their known signs this produces pairwise products and differences of coefficients. One-sided bounds alone impose no new constraint. A list containing all possible pair comparisons and retained inequalities at each of three stages has polynomial size and the degree at most doubles at each stage. The final constant inequalities are decided by signs.

**Counting sign patterns.** We give an elementary version of the polynomial sign bound for fixed dimension (see also [Basu, Pollack and Roy, Section 3](https://arxiv.org/abs/math/0603256)). For $s$ polynomials of degrees at most $D\ge 1$ in $k$ variables, the number of sign patterns, including zeros, is at most $(4sD+1)^k$ for $s\ge1$. Pick one representative per pattern. Replacing each polynomial $p$ by $p\pm\eta$ with a common sufficiently small $\eta>0$ makes their strict signs distinguish the representatives. Let $Q$ be the product of the $2s$ replacements. For sufficiently small $\delta>0$,

$$
Q(x)^2-\delta\sum_{i=1}^k x_i^{4sD+2}
$$

is positive at all representatives, nonpositive on $Q=0$ and tends to minus infinity at infinity. Each represented strict sign region has an interior maximum on taking its closure, hence a distinct critical point. The partial derivative equations express $x_i^{4sD+1}$ in terms of strictly lower total degree. Modulo these equations all polynomials are spanned by monomials with each exponent below $4sD+1$, by repeated degree reduction. Evaluation on any finite set of distinct critical points is onto the real functions there, by interpolation in a separating linear coordinate. The dimension bound proves the assertion.

**Doubling the word size.** Start with a finite partition of $K$ according to $W_1(P)$. On any part with fixed $W_n(P)$ there are at most $|W_n(P)|^2$ possible concatenations to test at size $2n$. By the first estimate in (8), the polynomial tests and the sign bound in dimension $2m$, this part splits into at most $\exp(O(\log^2(2+n)))$ parts on each of which $W_{2n}(P)$ is fixed. No connectedness of parts is required. Multiplying these refinement factors up to size $2^j$ gives at most $\exp(O((1+j)^3))$ parts. The one-table bound on each part proves the union bound for dyadic sizes. Every realized word can be extended to the next dyadic size after a small perturbation preserving its transverse crossings. The excluded finite continuations hitting a mark lie in a finite union of conditions that the developed line pass through a specified vertex. This also yields (8) for intermediate sizes.

## 8. Almost-everywhere determinant estimate

Take a dyadic radius $R$ large and a dyadic $n$ comparable to $R$ large enough to exceed the uniform crossing bound by at least four. Every displacement in $\mathcal D(R)$ on a table in $K$ is given by a terminal vertex, an initial vertex and the affine composition for a contiguous block of crossings of a size-$n$ word, or simply by an edge vector. Indeed, apart from a trajectory along an edge, all interior edge crossings are transverse. Perturb the interior segment slightly to preserve those finitely many crossings, extend just before and after to complete its first and last triangles, and then extend to size $n$ as in Section 7. Only the original interior seam crossings are used in the composition. With no interior crossing the vector is a vertex difference. The full list across $K$, allowing all contiguous blocks and endpoint choices, thus has size $\exp(O(\log^3 R))$ by (8).

For every pair in the list the determinant is a rational function with an integer polynomial numerator of degree at most $C R$ and positive denominator bounded above on $K$ by $\exp(C R)$. This follows from the reflection formula, using separate products for the two vectors. There are still only $\exp(O(\log^3 R))$ pairs. Omit identically zero numerators, which can never give a positive absolute determinant.

Here is a sublevel estimate sufficient for the union bound. For a nonzero integer polynomial $p$ of degree at most $D\ge1$ in a fixed number $k$ of variables, on a fixed bounded box, for $0<\eta<1$,

$$
\operatorname{Leb}\{x:|p(x)|<\eta\}\le C_k D\,\eta^{1/(kD)}.
\tag{9}
$$

The constant may depend on the box. In one variable a degree-$j$ polynomial with leading coefficient of magnitude $A$ has this sublevel set covered by $j$ intervals of radius $(\eta/A)^{1/j}$ about the real parts of its complex roots, by factorization. A nonzero integer constant gives the empty set. For the induction step, take the leading coefficient in the last variable. The set where it is smaller in absolute value than $\eta^{(k-1)/k}$ has the desired bound by induction and the bounded length of the last interval. Outside that set the one-variable bound gives lengths at most $2D\eta^{1/(kD)}$, with an empty sublevel set for degree zero in that variable. Integration proves (9).

Apply (9) with $\eta=\exp(-R(\log R)^4)$, $k=2m$ and $D=\lceil C R\rceil$. The measure on $K$ where any listed nonzero numerator has magnitude below this threshold is bounded by

$$
\exp\left(O(\log^3 R)-c(\log R)^4\right)
$$

for some $c>0$. The sum over the dyadic radii is finite. By the first Borel–Cantelli lemma, almost every table in $K$ therefore has all positive determinants of Section 4 at least $\exp(-C' R(\log R)^4)$ at every sufficiently large dyadic radius. They are at most $R^2$. Counting dyadic bins, and increasing a general radius to the next dyadic one, gives

$$
S(R)=O_P(R(\log R)^4).
$$

The countable cover of the polygon parameter space and (5) with $\sigma=1$ now give part 2. All directions, including exceptional directions at a typical table, enter the estimate.

## 9. What the bound leaves open

The proof charges each small gap to a shorter segment and pays a polynomial multiplicity in (4). Iterating that cost gives the displayed quasipolynomial bound. Even a polynomial bound for the number of determinant scales leaves this multiplicity cost. No fixed exponent for $N_P(R)$ or superpolynomial lower bound follows here.

## Appendix. A second count without midpoint packing

Here is a check on the growth class independent of the packing lemma. Keep a single source sector and a single directed base $\gamma$ of length $d$. For a small gap, develop in the coordinates of the source. The unit direction of $UV$ there has only $O(R^{m-1})$ possibilities for this $\gamma$. In fact the radial geodesic to the midpoint has length at most $R$, and parallel transport along it is a product as in (6) by the crossing bound. Use the direction of $\gamma$ at the midpoint in one chosen copy. At a seam either adjacent chart suffices, at a cost of at most one extra reflection. The open source sector excludes radial rays lying along a seam.

For a fixed choice of this developed direction the angular gap lies within distance $C(R/d)\phi$ of that direction on the unit circle. To see this, project $V-A$ onto the perpendicular to $U-A$. The sine of the angle between $UV$ and $U-A$ is $r_2\sin\phi/d$. The angle is acute since
$r_2-r_1\ge d-R\phi$ and $r_2(1-\cos\phi)\le R\phi$, with $2R\phi<d$.
At a fixed dyadic scale $[u,2u)$ for $\phi$, disjointness in the source sector therefore allows $O(R/d)$ gaps with this developed direction. By (2) and $r_i\asymp R$, there are $O(S(R))$ occupied scales for $\phi$. Summing over the fixed finite number of sectors gives at most $O(R^m S(R)/d)$ gaps per base. Here $\asymp$ means bounded above and below by positive constant multiples.

Consequently (4) holds independently with $R^{m-1}$ in place of $R$ in its last term. Section 6 and the comparison in Section 5 already give $B(P)\le m-1$ without midpoint packing. The sharper constants of the theorem use Section 4.
