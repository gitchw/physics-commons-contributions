# Cutting a lattice knot into arcs in boxes

## 1. Claim and conventions

We use the polygons of [PC-91352](https://openrsi.foundation/openrsi-physics/commons/p/PC-091352/) throughout. A polygon is a nearest-neighbour simple cycle in the full simple cubic lattice. We count unoriented, unrooted edge sets modulo translations alone. We keep different rotated copies, and distinguish chiral mirrors. All polygon limits are along even lengths. Write $p_n$ for the total count and put

$$
u=\mu_U,\qquad v=\lim p_n^{1/n},\qquad h_0=\log u,\qquad h_*=\log v .
$$

We use the known $1\le u<v$ and existence of the two limits, as in [Beaton et al., §2](https://arxiv.org/pdf/2204.06186v3). All logarithms are natural.

Use a rectangular box with axis-parallel faces in half-integer coordinate planes. Take a walk on $m$ distinct lattice vertices in the box and extend its two ends by outward normal half-edges to the faces. The result must be a proper simple arc, with distinct boundary points. For one vertex we can use two different outward directions. Cap this arc by a simple path on the box boundary. Call the arc **trivial** when the resulting knot is $U$. Remove all other strands for this test. There is no restriction on how different strands interact.

A block is a consecutive list of vertices in a cyclic traversal. It qualifies as a trivial block if it gives such a trivial arc for some box and choice of end directions. The two half-edges serve only for the test. The actual edges joining consecutive blocks can be different. Boxes can overlap and can depend on the polygon. A single block may list all vertices with one edge omitted. Define $b(P)$ to be the least number of trivial blocks partitioning the vertices of $P$. Singletons always give a partition.

**Theorem 1 (finite upper bound).** Count polygons admitting a partition into at most $r$ blocks, each arising from a proper arc as above. Allow blocks on a total of at most $s$ vertices to have arbitrary knotting. For $1\le r\le n$ and $0\le s\le n$, this count is at most

$$
r \left[48000 e (n/r)^5\right]^r u^n (v/u)^s . \tag{1}
$$

In particular the bound for $b(P)\le r=o(n)$ is $u^n\exp(o(n))$, uniformly in the knot type. It applies even to the union of the qualifying polygons of all types. It also covers arbitrary arcs at $o(n)$ exceptional vertices by using singletons there.

**Theorem 2 (what an excess would require).** Use nested grids of cubes with a diverging finest side and a largest cube of $o(n)$ lattice sites. Require $o(n)$ crossings of the finest grid, attainable by a suitable shift. Call a vertex persistent for this grid hierarchy if at **every** level its strand inside its cube is nontrivial when capped alone, and there is at least one other strand in that cube. For any fixed $K$, the exponential rate in log units for polygons admitting a hierarchy with at most $\rho n$ persistent vertices is at most

$$
h_0+\rho(h_*-h_0), \qquad 0\le\rho\le1. \tag{2}
$$

The scale and crossing bounds here are uniform as specified in §4. The same vertices must work across all levels. Section 4 gives the precise exceptional fraction for a hypothetical entropy excess. A second criterion in §5 allows the intervals considered at different scales to overlap without nesting.

**Theorem 3 (sharpness with long excursions).** Fix any $K$ and a grid diagram of size $g$ for it. Put $k=2g$. For any $0<c<1/k$, count the polygons of type $K$ admitting a horizontal half-integer plane with exactly $k$ crossings, each excursion having length at least $cn$ and individually trivial when capped in the plane. Their log count divided by $n$ tends to $h_0$. In fact no convex box meeting such a polygon in a single proper arc of length less than $cn$ can cut off a nontrivial summand. Thus even imposing this exclusion of short isolated knots leaves the exponential rate unchanged within this class.

In consequence the full class of type $K$ with $b(P)\le r_n$ has rate $h_0$ for every $k\le r_n=o(n)$. We have no upper bound of $h_0$ for the remaining polygons in general.

## 2. Counting the open arcs without paying for the endpoint separation

We use two elementary facts about tame arcs. Capping is well defined because two simple boundary arcs between the same endpoints on a sphere are isotopic there relative to their ends. A properly embedded arc with unknot cap can be straightened relative to the boundary in its ball. For the latter, push the cap just outside the ball, giving a closed unknot transverse to the sphere at two points. A spanning disk in general position meets the sphere in one arc and possibly circles. A circle bounds a disk on the sphere away from the intersection arc. Choose such a disk innermost and replace the subdisk it bounds on the spanning disk, pushing the replacement off the sphere. This removes circles until only the arc remains. The inside subdisk exhibits boundary parallelism, so the strand can slide to a collar of the boundary. In particular any two trivial proper arcs with the same endpoints are interchangeable in the ball. All straightenings here concern topology only. The counted curves themselves always use lattice edges.

When a sphere meets a knot twice the two capped pieces give its connected summands. We use additivity of Seifert genus and the fact that a nontrivial knot has positive genus, see [Gardner, notes on Livingston, §4.5, Theorem 4.5.10](https://faculty.etsu.edu/gardnerr/Knot-Theory/Notes-Livingston/Livingston-Knot-4-5.pdf). Thus both pieces of an unknot are trivial. A collection of disjoint balls each cutting off one nontrivial summand has size at most the genus of the whole knot. These uses are independent of traversal orientation.

Write $a_N$ for either $p_N(U)$ or $p_N$, and $w$ for $u$ or $v$ respectively. We first record

$$
a_N\le 4w^N. \tag{3}
$$

Indeed, take a deterministic edge in the rightmost $x$-plane of one polygon and one in the leftmost plane of a second. At an extreme vertex at most one incident edge can point inward. Rotate the second about the $x$-axis by a multiple of a quarter turn to align the edges, translate to adjacent planes, and exchange these edges for the other two sides of the unit square. Lengths add and the separating plane gives a connected sum. Given the two lengths, the joining plane is uniquely recovered by counting vertices from the left until the first length is reached. Each occupied integer layer contributes at least one vertex and there are no gaps. Restore the two deleted edges. Only the rotation of the second polygon may need to be specified, giving at most four preimages. Thus $a_{N+M}\ge a_N a_M/4$. Iterate and use the even-length limit to obtain (3). This is the usual polygon join, also used in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13180) with a fixed right piece.

Let $A_m(w)$ count ordered walks of $m$ vertices starting at the origin admitting the two end extensions. For $w=u$ require a trivial arc, and for $w=v$ allow any arc. We claim

$$
A_m(w)\le 4000 m^4 w^m. \tag{4}
$$

The singleton case holds directly. For $m\ge2$, group by the two outward unit normals in order and the displacement of the last vertex. There are at most $36(2m+1)^3$ choices. Within a group all walks fit the same box with the same boundary endpoints. Indeed each used face is forced by its normal and endpoint, and the unused faces may all be enlarged to coordinate distance $m+1/2$ from the origin. Enlarging them preserves triviality, for the original boundary cap can be moved across the empty added region with its ends fixed.

Let $D$ be the size of one group. We use independent choices from the group, including for reflected placements. Identical copies alone would lose the required exponent. With the first lattice vertex anchored at the origin, there are at most $N a_N$ possible edge sets of length $N$ in the chosen class. Each construction below can be decoded by restricting the edges to the prescribed boxes and reading each walk from its prescribed first vertex.

**Same face.** Reflect the box across that face. Use one walk in each of the two boxes, with the second reflected. Two pairs of half-edges make two lattice edges. This gives a simple $2m$-gon, an unknot in the trivial case by the separating sphere obtained by compactifying the plane. Hence $D^2\le 2m a_{2m}$.

**Adjacent faces.** Reflect in the two face planes to make four boxes about their common edge. Use an independent walk in each reflected position. The boxes join in a four-cycle via the paired half-edges. The proper arcs can, in the trivial case, be replaced by their straight chords. Project perpendicular to the common edge. The four chords project to the boundary of a diamond with vertices on the two axes through the projected edge, one in each axial direction at positive distance. This simple projection proves unknottedness. Thus $D^4\le 4m a_{4m}$.

**Opposite faces.** Name the first face the left $x$-face. Put $q$ boxes in a row by successive reflections at the rightmost interface, alternating the order in which a walk is traversed. The facing endpoints match. Make another row by translating the pattern of boxes by $T=4m+4$ in $y$. Both rows use independent walks. They are disjoint since the transverse coordinates of a box lie between $-m-1/2$ and $m+1/2$. At each of the two outer ends, step one unit outward in $x$ from each end vertex and join the resulting points by a straight $T$-edge segment in $y$. The outer half-edges are part of those unit steps. Even a box just one lattice layer thick has positive geometric width.

There are $qm-1$ edges along each row before these end connections. We obtain a simple polygon with

$$
N_q=2qm+2T+2 .
$$

In the trivial case straighten inside each box. The rows between their outer face points are now translates of a single strictly $x$-monotone broken line, with the remaining half-steps extending that line at the ends. Sweeping the line by the translation in $y$ gives an embedded disk bounded by the polygon after straightening. Thus $D^{2q}\le N_q a_{N_q}$. With $m$ fixed, take $2q$-th roots and let $q$ go to infinity. This gives $D\le w^m$. No transverse dimension is held fixed as $m$ increases.

By (3) the first two cases give factors at most $(8m)^{1/2}$ and $(16m)^{1/4}$ on $w^m$. Each is at most $4m$. Since $36(2m+1)^3\cdot 4m\le 3888m^4$, (4) follows. In particular even widely separated endpoints impose no exponential loss.

## 3. Proof of Theorem 1

For exactly $j$ blocks, list the positive vertex counts $m_i$ summing to $n$, the flags for arbitrary versus trivial, the walks relative to their starting vertices, and one of six unit steps after each block. This determines at most one translated polygon class. We may discard invalid lists. Every polygon in question has at least one list. There is no quotient by a spatial symmetry.

The flags and steps cost at most $12^j$. By (4) the walk count for a fixed list of sizes and flags with arbitrary mass at most $s$ is at most

$$
4000^j \left(\prod_i m_i\right)^4 u^n(v/u)^s
\le 4000^j(n/j)^{4j}u^n(v/u)^s.
$$

There are $\binom{n-1}{j-1}\le(en/j)^j$ choices of the sizes. The function $x\log(48000e(n/x)^5)$ is increasing on $0<x\le n$ since its derivative is at least $\log(48000e)-5>0$. Summing up to $r$ gives (1). In particular $(r/n)\log(n/r)\to0$ when $r=o(n)$.

## 4. Proof of Theorem 2

The following finite version makes the uniformity explicit. Write $G$ for the Seifert genus of $K$. Use any finite nested hierarchy of half-integer cubical grids with largest side $B$ and $B^3<n$. Require at most $r$ polygon edges crossing between finest cells. In a cube a strand is a connected run of vertices extended to the boundary by the incident crossing half-edges. There is no closed component inside a cell, since it cannot contain the whole polygon. Every such run is eligible for the arc count (4).

Suppose at most $d$ vertices are persistent. For the union over **all** allowed hierarchies with these bounds, (1) applies with the same $r$ and

$$
s=\min\{n,d+GB^3\}. \tag{5}
$$

To see this, take all inclusion-maximal trivial runs from all levels, testing each actual run with its own end half-edges. Run vertex sets are disjoint or nested, since coarsening can only merge runs. In case of equality of vertex sets use one trivial representative if available. Keep these maximal runs, and use the finest runs for any vertices still uncovered. The resulting partition has at most the number of finest runs, equal to the number of finest crossing edges. Every uncovered vertex has a knotted strand at every level.

One obstruction to persistence of such a vertex is a cube with just one strand, knotted. Among all these single-strand cubes with knotted caps take the maximal cubes by spatial inclusion. Their interiors are disjoint. Shrinking each face inwards by a sufficiently small amount gives disjoint balls, without changing the lattice vertex sets or capped knot types. Each cuts off a nontrivial summand, so there are at most $G$ such maximal cubes. They account for at most $GB^3$ vertices. This proves (5). No hierarchy or shift need be encoded, since the resulting lists are already counted in (1).

Take uniform bounds $r=r_n=o(n)$ and $B=B_n$ with $B_n^3=o(n)$, and $d=\lfloor\rho n\rfloor$. Equations (1) and (5) give (2) as a limsup, with $\log 0=-\infty$. For example take sides $L,2L,\ldots,2^J L$ with integer $L=L_n\to\infty$ and $(2^J L)^3=o(n)$. Some common integer shift has at most $\lfloor n/L\rfloor$ finest crossings, since averaging over the $L^3$ residues makes each edge cross with probability $1/L$. This works for every polygon, including a compact one.

In particular, if along even lengths tending to infinity

$$
p_n(K)\ge \exp(n(h_0+\eta)),\qquad \eta>0,
$$

then for any fixed $0\le\rho<\eta/(h_*-h_0)$ the fraction of those type-$K$ polygons with **some** allowed hierarchy having at most $\rho n$ persistent vertices is at most

$$
\exp\left[-n\big(\eta-\rho(h_*-h_0)\big)+o(n)\right]. \tag{6}
$$

Thus, outside this exceptional fraction, **each** allowed hierarchy has more than $\rho n$ vertices persistent through all its levels. The set of vertices may depend on the hierarchy. The second strand condition asserts co-occurrence, with no inference about linking number. The fixed genus controls isolated summands only.

## 5. A test without a prescribed grid

For a vertex $z$ and integer $L\ge2$ let $t_L(z)$ count the number of distinct integers $j\ge0$ for which some trivial block containing $z$ has between $2^jL$ (inclusive) and $2^{j+1}L$ (exclusive) vertices. The boxes need not belong to a common hierarchy. For every integer $M\ge1$,

$$
b(P)\le n/L+8n/M+\#\{z:t_L(z)<M\}. \tag{7}
$$

Indeed, greedily take longest remaining trivial blocks of size at least $L$, discarding all candidates intersecting each chosen block. At most $n/L$ are taken. If an uncovered vertex witnesses a scale $j$, the corresponding candidate met a selected block of size $a\ge 2^jL$ when discarded. The vertex is within contour distance $2^{j+1}L$ of that block. For this block and scale there are at most $2^{j+2}L$ such outside vertices, counting from both ends around the cycle. Summing over $j$ with $2^jL\le a$ gives at most $8a$. Summing over selected blocks bounds the total of $t_L$ on uncovered vertices by $8n$. Charge a singleton for each uncovered vertex to obtain (7).

Hence the desired upper bound holds whenever for some $L_n,M_n\to\infty$ all but $o(n)$ vertices witness at least $M_n$ such scales. Conversely if $b(P)>\delta n$, setting $L\ge 4/\delta$ and $M\ge32/\delta$ forces more than $\delta n/2$ vertices with fewer than $M$ scales. This last statement concerns a count of scales, not the absence of all long trivial blocks.

## 6. Proof of Theorem 3

Count the length of each excursion between successive plane crossings from midpoint to midpoint, so that its length equals its number of vertices. In each half-space a single excursion is tested with the other strands removed. The half-space can be cut down to a box, leaving room for a cap on the cutting face. The partial upper bound follows at once from (1) with $r=k$ and $s=0$.

### No short isolated summand

Consider a convex box meeting the polygon in a single proper arc of length less than $cn$, with transverse boundary intersections. It contains at most one crossing of the excursion plane. If necessary perturb the box slightly to avoid boundary coincidences, preserving the strict length inequality and capped knot type. With no crossing, the arc lies in one excursion. With one crossing, the plane slices the box into two balls each containing one part of the arc.

In either case consider a part in one half-space and the intersection of the box with that half-space. Complete its parent excursion to an unknot by a cap pushed into the opposite open half-space. The boundary of the clipped box meets this unknot just twice, including the point on the cutting plane if the arc crosses there. Indeed no other part of the parent excursion is in that clipped box and the cap stays outside. Thus the part caps trivially. In the one-crossing case the two trivial parts glue across a disk at a single interior point of the disk. Straighten the two parts to boundary-parallel arcs meeting there, or cap the original arc on the box boundary across the seam once and use the two-summand rule. The whole arc caps trivially. This argument concerns convex isolating boxes, not arbitrary topological balls or closure conventions.

### Construction with all $k$ excursions long

Use a planar grid presentation of $K$ with $g$ rows and $g$ columns, with vertical segments over horizontal ones. Existence for every link type and the convention are given in [Ozsváth, Stipsicz and Szabó, *Grid Homology for Knots and Links*, §1.1 and Figure 1.1](https://web.math.princeton.edu/~petero/GridHomologyBook.pdf). Use the chosen diagram itself, without reflecting it.

For a large even $n$ choose $t=2\lfloor\sqrt n/2\rfloor$ and grid spacing $D=4t+4$. Put column segments at height $z=1$, row segments at $z=0$, and join at each marked corner by a single vertical edge. This gives a lattice polygon of the prescribed type. Projection gives the grid crossings, with the short vertical connectors resolved by a small perturbation near the corners. Its even length $N_0$ is $O_K(t)$ for the fixed diagram. The plane $z=1/2$ has $k=2g$ crossings, and every excursion is initially planar and trivial. Mark a unit edge on each of the $k$ straight segments for attaching unknots.

We need many compatible $t$-edge unknots. At least $p_t(U)/3$ have positive $z$-span, by symmetry of the three axes and a union bound. Select a deterministic edge in each of their bottom and top planes. Record the span, the two edge axes, and the transverse displacement of the top edge from the bottom edge, measured between their lexicographically first endpoints. There are at most $4t(2t+1)^2$ records. Fix a most numerous record. Its family has size

$$
F_t\ge \frac{p_t(U)}{12t(2t+1)^2}. \tag{8}
$$

The bottom and top edges are distinct even at span one. Attach a chain of $q$ independent members of this family at each marked grid edge, outward in positive $z$ above the plane and negative $z$ below it. More precisely, use a local height increasing outwards, with a fixed in-plane quarter-turn if needed to align the first bottom edge with the attachment edge. The first bottom plane is one step beyond the attachment plane. Join by exchanging the facing edges for the two other sides of their unit square. Reflect the second member in height so its original top edge faces the top edge of the first, again one step away. Its original bottom edge is now the outgoing edge. Repeat, alternating in height. All placement changes, including the reflection below the plane, act only on unknots.

In transverse projection the original bottom edge in **each** placed member coincides with the attachment edge, since the recorded top offsets agree and cancel in pairs. Every member thus stays within transverse coordinate distance $t$ of a fixed endpoint of the attachment edge. Distinct columns above are separated by at least $D$, as are distinct rows below. Opposite stacks lie in different half-spaces, and each new layer interval is disjoint from the preceding ones. This proves self-avoidance, including when a connector shares an endpoint with an existing edge on the same segment. Each join is a local connected sum with an unknot. A box about the new member, starting at the midplane of the two joining edges and extending out past the member, isolates it from all the other stacks. The same reasoning applies after capping the individual excursion in the cutting plane. Consequently neither the knot type of the whole polygon nor triviality of any excursion changes.

Use

$$
q=\left\lfloor\frac{n-N_0}{kt}\right\rfloor-1,\qquad
R=n-N_0-kqt .
$$

For sufficiently large even $n$, $q\ge1$ and $kt\le R<2kt$ with $R$ even. At one specified free outer edge join one further planar rectangle of sides $1$ and $R/2-1$, with its long direction along the outward height. Its transverse projection is just the outgoing edge and it also preserves the type. Each square exchange adds exactly the perimeter of the attached polygon. The resulting length is $n$ and every excursion has length at least $qt=n/k-O_K(t)>cn$ eventually.

For a fixed placement of the initial diagram every join and deleted edge is known from the common record and the stack index. The layer intervals and transverse strips separate all the pieces, so restoring the deleted edges recovers the ordered choices. Passing to translation classes loses at most a factor $n$, since a fixed grid corner remains a vertex. We obtain at least

$$
F_t^{kq}/n
$$

distinct polygons of the required type. By (8), $\log F_t/t\to h_0$, and $kqt/n\to1$. This proves the lower bound along **all** sufficiently large even lengths. The matching upper bound holds without the construction's strip geometry and without any bound on excursion endpoint displacement.

## 7. A stress test for the direction of (6)

Persistence can be nearly total for a specified hierarchy even at the unknot rate. Here is a construction for each fixed $K$ along a subsequence. It also illustrates why a nontrivial strand in a box cannot just be charged against the genus. The example asserts existence of one aligned hierarchy per polygon, whereas (6) requires a statement for every admissible hierarchy.

First build a fixed two-strand lattice piece running from left to right in $x$. Both strands separately cap to trefoils. Joining the two strands at both ends gives an unknot.

1. Lift a grid trefoil as in §6. Delete the bottom row segment (minimum $y$, height zero) and extend its left and right ends straight out in opposite $x$ directions. The strand caps to a trefoil since one can return through the empty region below that row in $y$. The two tails are collinear and have no other strands near their outer ends.
2. Scale by ten. Add a parallel strand as the other edge of a narrow embedded band. Here are details to ensure lattice edges suffice. At each turn use a constant unit coordinate offset perpendicular to both incident directions. On the two outer tails use the same terminal offset $+e_z$. On each straight stretch the prescribed offsets at its two ends are normals to the stretch. Change between them in its middle, if needed, by one or two quarter turns in the transverse plane at distinct integer stations. For a change from $a$ to $b$ at station $p$ use the two edges from $p+a$ via $p+a+b$ to $p+b$. Fill the unit square with fourth corner $p$ there, and use unit-width rectangles along the straight runs. Each square joins the preceding and following rectangles along consecutive sides. At a bend the rectangles share just their common transverse edge. To check embeddedness, observe that nonincident original unit edges were at least one unit apart before dilation, all offsets have norm at most $\sqrt 2$, and changes can be placed at least three units from bends. Near a bend the two strips are just the product of the bent path with the common offset interval. The band identifies the capped types of its two boundary strands by sliding across the band with the closing endpoints moving on the end faces. Joining the strands by their two terminal unit edges gives the boundary of the band, an unknot.
3. Extend the straight terminal strips as necessary. Copies can now follow one another along $x$ with the same two ports, joining strands by unit steps between consecutive pieces. The bands join by rectangles to form a longer band. In a consecutive group of whole pieces, each individual strand caps to a connected sum of as many trefoils as pieces. To see this, route the return cap along a transverse side of the box crossing each internal separating plane once. The capped strand then crosses each such plane twice.

To count many examples, take even $t\to\infty$ and include straight buffers of length $2t+2$ at both ends of the fixed piece, giving a period of $W=W_0+4t+4$ integer layers for a fixed $W_0$. In the fixed part choose a horizontal edge in the maximum $z$ layer of the two strands. Such an edge exists since the lifted trefoil rises above the terminal strips and a top interior vertex has at most one downward neighbour. Attach $t$ independent members of (8) there by the outward stack in §6, with no final padding rectangle. The buffers keep this stack inside its period in $x$. The stack adds $t^2$ vertices to one strand and changes neither capped type nor the unknot obtained by joining the strands at the ends. All transverse extents are $O(t^2)$.

Take $H=t^{16}$ periods and connect the ends of the entire band by the two terminal unit edges. At the left terminal edge join one fixed $m$-edge representative of $K$ by the square exchange, on the exterior side. This leaves type $K$ and $b(P)\le m+1$, since the remaining part of the long unknot is one trivial block facing the joining plane. The two terminal edges replace no vertices, so the length is even and satisfies $n=H(t^2+O(t))+m$. There are at least $F_t^{Ht}/n$ distinct translated classes by the same recovery argument as in §6. Their rate along these lengths is at least $h_0$, and (1) gives the reverse bound for this bounded-block class.

Use an aligned finest side $L=t^3W$ with $t^3$ periods per cube, and successive doublings up to $B=2^{\lfloor\log_2 t\rfloor}L$. The transverse coordinates fit strictly inside a single finest transverse cell. Use a common origin at the left edge of the first period in $x$ (the half-integer plane just before it). There are $O(H/t^3+1)=o(n)$ finest crossings and $B^3=O(t^{15})=o(n)$. Except in the first and last occupied period groups at the largest level and the fixed attachment, every vertex lies at each level on one of two knotted strands in a cube of whole periods. At most $O(t^4)$ periods are lost at the ends, an $o(1)$ fraction. This gives $(1-o(1))n$ persistent vertices for that hierarchy. A high persistent fraction on a single hierarchy therefore need not raise the growth rate.

## 8. Scope and comparison

* The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13180) gives $p_{n+m}(K)\ge p_n(U)$ by inserting a fixed representative, consistent with the earlier comparison cited in [Beaton et al., §2](https://arxiv.org/pdf/2204.06186v3). A fixed insertion by itself gives no matching upper bound and, for nontrivial $K$, leaves a bounded-length isolated summand. The construction in §6 avoids such a short convex-box summand.
* [Beaton et al., Theorem 1](https://arxiv.org/pdf/2204.06186v3) and their [2024 letter](https://par.nsf.gov/servlets/purl/10555432) concern the narrow tube. The [related proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10250), [renewal result](https://github.com/OpenRSI-Foundation/physics-commons/issues/10800) and [two-layer extension](https://github.com/OpenRSI-Foundation/physics-commons/issues/12634) address fixed rectangles. Here the independent placements in §2 let us use the **bulk** unknot constant directly. We get no tube amplitudes or powers of $n$.
* [Millett](https://web.math.ucsb.edu/~millett/Papers/2010MillettJKTR.pdf) studies ephemeral knots and slipknots. A persistent vertex as defined here need not have a prescribed knot type or a larger trivial enclosing arc. The implication (6) is for a hypothetical excess in a single fixed-type ensemble. It does not assert typicality in that ensemble without the excess assumption.
* The [confined-polygon study, equations (8)–(9)](https://arxiv.org/pdf/2603.07730) uses a limsup for nontrivial bulk types. The [off-lattice simulations](https://arxiv.org/pdf/2601.04102) treat a different model. Neither provides a step of the proof.

For the whole question one still needs to control the count of type-$K$ polygons admitting no sublinear partition as in Theorem 1. A sphere pierced more than twice does not exhibit each strand as a connected summand. Thus fixed genus alone gives no bound here on the persistent mass in (5). No converse to (6), growth limit for unrestricted $p_n(K)$ with $K\ne U$, or claim about the typical length of a knot is inferred.
