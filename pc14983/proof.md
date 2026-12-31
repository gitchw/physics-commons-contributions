# A numerical modulus at a single nilpotent saddle

## 1. Statement and coordinates

The answer to Physics Commons problem [PC-14983](https://openrsi.foundation/openrsi-physics/commons/p/PC-014983/) is yes. Here is a construction with **27 real parameters**. There is no assertion of minimality.

Use the ordinary germ of a family at a parameter and a point. A representative of the orbital matching and one of its inverse are defined on neighborhoods of the corresponding pairs. In particular each domain contains a product neighborhood. We use oriented orbital homeomorphisms on the fibers, a homeomorphism of parameter germs and continuity in both directions at the central pair. We need no phase orientation convention, no differentiability of the matching, no preservation of elapsed time, no given tracing of saddles and no joint continuity at noncentral parameters. The extra continuity in the problem is allowed throughout.

Consider the family

$$
 \dot x=y,\qquad
 \dot y=x^{19}+\sum_{i=0}^{17}u_i x^i+
              y\left(bx^9+\sum_{j=0}^{8}v_jx^j\right).
 \tag{1}
$$

Here $b$ is small and strictly positive, fixed within each family. Take a sufficiently small open neighborhood in the space of smooth families on a box, with the usual smooth topology. For each family use the nearby distinguished parameter and equilibrium described below. Thus the openness is in unrestricted families with a movable base point. A condition at a preassigned point of every perturbed field would have a different meaning.

Use a fixed first coordinate and its velocity for the second coordinate. This is a regular chart near (1). Write the second equation as $f(x)+g_0(x)y+y^2H_0(x,y)$, with the parameters implicit. The equations that $f$ vanish through order 18 and $g_0$ through order 8 at an unknown $x$ are square in the parameters and $x$. At (1) the 18 lower coefficients of $f$, its order-18 derivative by translation, and the nine lower coefficients of $g_0$ give an invertible differential. This proves the assertion about the distinguished point by the implicit function theorem. Center it. The central equilibrium is isolated. Set

$$
 b=\frac{[x^9]g_0}{\sqrt{[x^{19}]f}}
$$

there, using Taylor coefficients. Below, $b$ always denotes this normalized value, even for perturbed families. We shall prove that, on a sufficiently small open set, it is itself a modulus.

Here are details of the parameter charts used in the proof. Work on the closure of the chamber with 19 distinct real equilibria. The ordered roots $r_i$ of $f$ have 18 freely prescribed consecutive gaps. Factor

$$
 f=h^2 P,\qquad P=\prod_{i=1}^{19}(x-r_i),\quad h>0 .
$$

This statement, including smoothness up to collisions in gap coordinates, follows by imposing the 19 successive divided differences of orders 0 through 18 equal to zero on the first 1 through 19 nodes. They extend smoothly by the integral formula for divided differences. The common translation and the 18 lower controls solve these equations, and the next divided difference with final argument $x$ gives the positive factor. Use $y_{\rm old}=h(x)y$ and $d\tau=h(x)\,dt$. The resulting equations, in renamed coordinates, are

$$
 \dot x=y,\qquad \dot y=P(x)+g(x)y+H(x,y)y^2,\qquad g=g_0/h .
 \tag{2}
$$

The nine divided differences through order 8 of $g$ at the nine even-indexed roots can be prescribed independently by the same implicit function argument. Their common zero gives divisibility of $g$ by the product of these nine linear factors. Arbitrary Hermite data on these nodes are usable when distinct groups stay separated, with derivatives at repeated nodes. Equivalently the coefficients of the interpolating polynomial of degree at most 8 can be used. Its remainder is that product times a smooth factor tending to $b$ at the base. These statements follow from the same divided-difference formula and the triangular Newton basis. The charts cover the real chamber germ since $f^{(19)}>0$ bounds the total multiplicity by 19 and every nearby real root in the box approaches the origin.

**How the scales will be used.** First coalesce the roots into groups of sizes $5,5,9$. A saddle connection fixes a ratio of lengths. Then put a two-saddle circuit in each end group. Finally split the outer vertex of each circuit to create two separatrices winding on a loop of the inner vertex. The logarithmic saddle ratio at these last parameters is read by counting connections. Take limits in reverse order, with the preceding parameters **fixed** at each limit. No prescribed ray or rate of approach has to be preserved.

## 2. What an equivalence can see

At a simple odd-indexed root we have a saddle. At an even one we have positive determinant, with stability switching as $g$ changes sign. Throughout the proof a multiple odd root at which $P$ changes from negative to positive is also a topological saddle. One elementary verification uses the two graphs on each side with velocity pointing out or in. On the right the outgoing speed solves

$$
 u'=P/u+g+Hu,\qquad u(r)=0,\qquad u>0 .
 \tag{3}
$$

The incoming speed uses reversed time. On the left reflect both coordinates. Existence up to a short section follows by starting with a positive speed tending to zero. Boundedness and compactness follow from the equation for $u^2$, and at an interior zero its derivative would be $2P>0$, impossible at a minimum. Uniqueness follows by forward comparison, since the difference coefficient from $P/u$ is nonpositive and the other velocity-dependent term has bounded derivative. These are the only approaching branches since between zeros the acceleration at zero velocity has fixed sign. The four sectors have saddle passage by the same graph comparison and the direction of crossing $y=0$. For example on the right any lower incoming graph has the unique stable graph as threshold. Initial conditions on one side cross the vertical through the saddle with nonzero speed, and those on the other turn back. To verify this, order the incoming speeds at a fixed section by uniqueness and continue to the first zero or the vertical. A graph tending to zero exactly at the vertical would be a second incoming branch, and a zero before the vertical is a regular turn. This gives the sector description without an eigenvalue assumption. The same comparison on an interval where $P>0$ will also be used for longer passages.

**Domains and what is transported.** Fix source and target product neighborhoods in the domains of the matching and its inverse. Choose a closed phase disk strictly inside each, with the central point in its interior. Given any sequence approaching the central parameter, compact sets contained in phase disks shrinking to the central point have images shrinking to the other point, by joint continuity at that one pair. The same holds in reverse. The assertion follows by choosing a violating point from each set if it fails. In particular root counts apply to the entire small cluster, and compact saddle connections including their endpoints are transported in both directions. This argument requires a neighborhood of the central pair for each representative. It would not apply to unrelated fiber domains of arbitrarily vanishing radii.

For each small Jordan curve used below take its **closed bounded disk** as well. The disk fits in the same shrinking round ball as the curve. The fiber homeomorphism on a neighborhood of that disk sends the disk to the bounded disk of the image curve, by the Jordan curve theorem (its interior maps to a bounded connected open set with exactly that boundary). Thus disjoint disks remain disjoint, and a compact joining arc exterior to their interiors remains exterior. At a vertex the incoming and outgoing local branches, their cyclic order up to reversal, and the side containing the unused branches are consequently preserved. An orbit winding inside with the entire curve as limit set has that property in the image by continuity of this single fiber map on the compact disk. This makes no assumption about continuity of branch labels across fibers.

For the quantitative escape test, stop an escaping branch at its first exit from the fixed closed source disk. If the corresponding target branch in the same time direction stays in a shrinking compact set, the whole image of this stopped arc must stay there too. Indeed it starts on that branch and follows it by oriented local orbit matching and uniqueness all the way to the exit point. Inverse continuity at the central pair would then send that point back to a shrinking set, contradicting its fixed distance. We only use this exclusion of escape versus uniform confinement, also with source and target interchanged. In particular we need no information about the image of a general point of the fixed disk boundary.

To check confinement in (2), outside the extreme roots the acceleration at $y=0$ points outward. A branch going outward there escapes to the edge of a fixed box. An arc staying between the extreme roots has small speed if launched at small speed, by integrating $(y^2)'=2P+2gy+2Hy^2$ in $x$ on its monotone pieces. Each turn restarts this bound at zero. These estimates work also in reverse time. Thus no continuation through a remote part of an extension of a field is used.

The following parameter labels are intrinsic. In the closed real chamber every group occupies its block of consecutive indices. The patterns used in the construction, written from left to right, are

| Step | Multiplicities separated by commas | Trace zeros retained by closure |
| --- | --- | --- |
| First connection | $5,5,9$ | Orders $2,3,4$ |
| Two circuits | $3,1,1,5,1,1,7$ | Orders $1,3,3$ at the multiple groups |
| Final reading | $1,1,1,1,1,5,1,1,1,1,5$ | None required in the reading patch |

An order $j$ in this table means vanishing through derivative $j-1$, allowing further zeros. Each row sums to 19. For instance the end block of size 9 first splits into $1,1,7$, then the 7 into $1,1,5$.

1. The maximum-root chamber is recognized by the number of equilibria. Its boundary facets (18 distinct roots) correspond to the vanishing of one gap. Their connected germs are permuted. Two facets are consecutive exactly when their generic joint face has one triple root instead of two double roots. At that face the number of equilibria of index zero is respectively zero or two. Indeed the index is the degree of $(y,P(x))$ at the root by local deformation. This recovers the path of gaps up to reversal, hence every ordered multiplicity pattern up to the **same** reversal.
2. Within the open chamber the set where the number of attracting equilibria is not locally constant is the union of the nine trace walls $g(r_{2j})=0$. This includes intersections, by independence of the trace values. The smooth one-wall pieces are topologically distinguished by two local complementary regions. To follow a wall through intersections, pair opposite facets in the local coordinate arrangement (at a two-wall crossing use the cyclic order of the four sectors). Equivalently the chamber complement has the sign cube as adjacency graph, with parallel edges recognized by opposite edges of squares. Each sign region and each face has a connected germ. Indeed for fixed small positive gaps the inequalities are linear in the interpolation coefficients up to the fixed nodal values, and the fiber contains points of arbitrarily small norm of any prescribed sign pattern. This also gives paths as the gaps vary, using small multiples of the Lagrange interpolants on compact paths of distinct nodes.
3. Each wall is identified with its even root by the two adjacent fold facets. Here is a local test at the relative interior of a fold with no other collisions. On the closure of the specified wall choose a generic point with no other trace zero. On the side with 17 roots the attracting count is locally constant up to that fold if the marked root disappears, and varies arbitrarily close to the fold otherwise. The other simple roots persist and their trace controls remain independent. The 17-root side exists by the ordinary quadratic extremum, with an independent height control (also immediate by divided differences). Generic points used by the test are relatively open dense in the intersection in both charts, so their sets can be intersected under the homeomorphism. This tags the wall without a phase-space label on the hyperbolic equilibria.
4. Taking closures of simultaneous walls now marks vanishing of $g$ to the number of designated even nodes that coalesce in a group, when all its even nodes are designated. Necessity follows by divided differences and sufficiency by prescribing the interpolating data on separating nodes. We use only unions of whole groups at collisions.

In particular the matching preserves the corresponding strata and induces parameter homeomorphisms on their relative neighborhoods. These assertions concern the **parameters**. We do not infer that the orbital maps themselves follow a labeled equilibrium.

### Scaling and passage estimates

If a group of $2m+1$ roots occupies an interval of length $d$ with external product positive and tending to $K>0$ there, translate to the left end, put $x=x_0+dX$, $y=d^{m+1}\sqrt K\,Y$ and use positive time rescaling to restore $\dot X=Y$. One can reflect both coordinates first. The polynomial term is the monic group product in $X$ times an external unit tending to one. The trace is divided by $d^m\sqrt K$ and the quadratic-velocity coefficient acquires a factor $d$. We always scale nested groups at fixed external separations. All assertions of smooth convergence for prescribed bounded scaled data hold also in their control variables by Taylor expansion with integral remainder.

We record some details about shooting to sections. For a fixed odd saddle of order $2m+1$ with trace divisible by the $m$th power of the displacement, the positive outgoing speed is comparable to $z^{m+1}$ at distance $z$ from the saddle, uniformly for bounded coefficients with positive leading force. Compare (3) with small and large constant multiples of this power. Substitution $u=z^{m+1}w$ gives $z w'=A(z)/w+B(z)-(m+1)w+O(z)$, with $A(0)>0$. At $z=0$ the positive root is simple with strictly negative derivative of the right hand side in $w$. Thus the bounded solution and its values on sections depend smoothly on smooth controls preserving these orders. For example in time $\log z$ subtract the positive equilibrium at zero and solve by variation of constants from $-\infty$ with the negative linear coefficient. On a sufficiently short interval the nonlinear remainder gives a contraction, also giving smooth parameter dependence by differentiation. This applies to incoming branches as well.

We will also pass from a split saddle to the unsplit one on its **outward** side, on intervals of fixed force sign, with the endpoint fixed by translation. For clarity, when the force there is $P>0$ and $|\partial_\theta P|\le C P$ near the endpoint, the differentiated equation has coefficient $-P/u^2+O(1)$ and forcing bounded by $C(P/u+1+u)$. The integral of $P/u$ over a short initial interval of length $h_1$ is at most $u(h_1)+O(h_1)$ by (3). The values and derivatives contributed by that interval tend uniformly to zero with its length. On the remaining compact segment ordinary smooth dependence applies, or one can use dominated convergence in the variation-of-constants integral with the initial tail just estimated. Thus convergence on sections is $C^1$ in such exterior controls. For varying split gaps this argument will only differentiate in controls keeping the small adjacent distances fixed, or keeping their relative derivatives bounded. Past the first regular section use ordinary flow continuation. This proof needs no uniform hyperbolicity of the collapsing saddles.

### Projection of a circuit with exterior branches

We will use a geometric observation for (2) with an essential side condition. Let a Jordan curve consist of saddle connections and their vertices, with one incoming and one outgoing branch along the curve at each vertex. Suppose **at each vertex at least one unused local branch lies outside the bounded disk**. The vertices considered have the four saddle sectors described above. The two used branches are adjacent in cyclic order, since incoming and outgoing alternate. The disk occupies one sector there. Occupying the other three sectors would place both unused branches inside.

Write $[a,b_*]$ for the projection of the disk onto the $x$-axis. For a regular value in $(a,b_*)$ the vertical line intersects the boundary exactly twice. Indeed the interior projects onto the entire open interval, and transverse crossings in vertical order alternate in direction. With the coherent time orientation on this Jordan curve the crossing signs are the signs of $y$, so there is one negative and one positive crossing. Hence the point on $y=0$ is interior at every such abscissa. Regular values are dense. Outside the vertices a critical point of this projection has $y=0$ and $P(x)\ne0$, hence is an isolated ordinary turn. The saddle branch graphs give no extra turns arbitrarily near a vertex along its two ends.

There can be no ordinary turn at an interior abscissa, since the curve at a turn crosses the horizontal axis transversely and one adjacent axis interval would be exterior. Nor can a vertex have an interior abscissa. The single sector between two adjacent branches contains at most one of the two local horizontal half-axes. Indeed the right branches have opposite signs of velocity, as do the left ones. The upper and lower sectors contain neither horizontal half-axis, and the right and left sectors each contain just their own half-axis. This excludes interior axis points on both sides arbitrarily close to the vertex. **This last step uses the exterior branch hypothesis.**

All vertices and turns therefore occur at the two projection endpoints, each at velocity zero. For a two-vertex circuit these endpoints are exactly the two vertices. For a one-vertex loop one is the vertex and the other is a single ordinary turn. In either case there are two graphs over the intervening interval. The intersection of the disk interior with the horizontal axis is exactly this open interval. The two branches used at a vertex lie on the same horizontal side of it.

The vertical crossing count alone would not suffice. For example, consider $\dot x=y,\ \dot y=x(1-x^2)+\varepsilon xy$ for small $\varepsilon>0$. The energy $y^2/2-x^2/2+x^4/4$ has derivative $\varepsilon xy^2$. At $\varepsilon=0$ the zero-energy right branch turns regularly at $\sqrt2$. Continuous dependence of the hyperbolic branch up to and past this turn gives a turn nearby for small positive $\varepsilon$ and a return to $x=1$ with negative velocity, gaining energy on the right. It returns through $x=0$ with negative velocity, since the potential is nonpositive between 0 and $\sqrt2$ and the returning energy is strictly positive. The involution $(x,y,t)\mapsto(-x,y,-t)$ closes it into a two-turn loop. At the saddle the two used branches are upper branches, with both unused branches inside. We exclude precisely this alternative for the transported diagrams.

## 3. The first marked connection

Use the pattern $5,5,9$ in order, with all nine walls imposed by closure. In units of the distance between the end saddles the three positions are $0,c,1$. In the limit of vanishing distance (2) becomes

$$
 \dot x=y,\qquad \dot y=f_c(x)+b\,w_c(x)y,\qquad
 f_c=x^5(c-x)^5(1-x)^9,\quad w_c=x^2(x-c)^3(1-x)^4 .
 \tag{4}
$$

At finite distance the trace has the same factors with a smooth coefficient tending to $b$, and the quadratic error tends to zero. Denote the left and right saddles by $A,B$ and the middle equilibrium by $M$. Require the upper connection $A\to B$.

Put $F_c(x)=\int_0^x f_c(t)\,dt$ and $J(c)=F_c(1)$. At $b=0$ the unique balance is $J(c_0)=0$, since $J'>0$ and the endpoint signs are opposite. The connecting speed is $\sqrt{2F_{c_0}}$. Shoot from the two ends to a common section near $c_0$, subtracting right kinetic energy from left. At $b=0$ this difference equals $J(c)$, and the energy equation gives its derivative in $b$ at balance as $\sqrt 2 I$, where

$$
 I=\int_0^1 w_{c_0}(x)\sqrt{F_{c_0}(x)}\,dx <0 .
 \tag{5}
$$

Consequently the normalized position converges to a smooth function $c(b)$ with

$$
 c(0)=c_0,\qquad c'(0)=-\sqrt 2 I/J'(c_0)>0 .
 \tag{6}
$$

The connection persists uniquely nearby at each small distance by the estimates of Section 2. There is no other limiting position for small $b$. Here and below an arch is a graph of nonzero velocity over the open interval between its endpoints. A direct connecting arch has bounded speed by the energy equation, so $|J(c)|\le C(|b|+o(1))$. A connection between the extreme saddles must be direct. If it first turns short of the right saddle, any subsequent right-going arc starting farther right at zero speed lies below the first arch by uniqueness and cannot go farther. A turn beyond the extreme saddle cannot come back. This comparison also rules out a multi-turn alternative for the lower connection by reversal. The same conclusions apply upon reflection with the end orders exchanged.

At the upper connection the kinetic mismatch for the reverse lower shot (computed as left minus right with reversed time) is $-2\sqrt 2 b I+O(b^2)$ in the limiting chart. It is positive for small positive $b$. In particular the backward continuation of the free stable branch of $A$ crosses past $B$ and escapes. The free unstable branch of $B$ turns before $A$. It stays away from both saddles after the first passage. Here are details that will be useful below. On the lower half the branch from $B$ lies strictly inside the continuation from $A$ and must turn or tend to $M$. For small $b$ it passes the middle section by finite-time continuation from the Hamiltonian connection. After turning, its upper arc lies below the upper connection. It turns before $B$ (the incoming branch of $B$ is unique), or ends inside. Successive arcs are nested by scalar graph comparison. These conclusions are robust for small changes near the two end groups. In particular one can fix small end neighborhoods so that entry from the right along the lower passage never reaches the left group. For a direct trapping argument extend the upper arc after the first left turn up to its first right turn. The lower outgoing arc from this new turn runs strictly above the original lower arc at the same abscissas, giving a strict inward return on a section. This persists on perturbation. For small $b$ the two turns here occur on opposite sides of the middle, by continuation away from the endpoints as $b\to0$ and the force signs on either side. If the mismatch has the opposite sign, the lower branch from $B$ escapes past $A$ and the backward branch into $A$ is trapped instead. This follows by reversing time and reflecting space. In either case **there is no return from the right group to the left group** for compact connections under sufficiently small splittings of the end groups.

For precision on this last robustness statement, crossings between groups must follow an outward branch at the departing group in the limit. Indeed on a short interval of fixed force sign beyond the group the initial speeds from the shrinking group tend to zero at its end, by the energy bound and (3). On any fixed section just beyond it the limit is the unique outward solution of (3). For a proposed return after an earlier passage, start with the first excursion leaving the group to the left. In the escape case it exits past all left roots with strict speed. In the trapping case the two strict turns occur away from both groups and bound all subsequent turns. Likewise a direct crossing from the left group ending at the right must match the two limiting upper branches. In applications the other direction need only be excluded for orbits actually departing a saddle or passing through the shrinking end neighborhood. Shrinking the neighborhoods gives the same strict estimates.

**Certificate for (5).** The accompanying program uses integers only. For $D=2^{44}$ the root lies between $6896092494195/D$ and $6896092494196/D$, by evaluating the polynomial $J$ at the two endpoints. On a cell $[i/N,(i+1)/N]$, $N=32768$, the primitive increases in $c$, and in $x$ it increases up to $c_0$ and then decreases. Thus endpoint values with the lower bracket bound its minimum from below. Endpoint values with the upper bracket bound its maximum from above except in the cell meeting the bracket, where 1 suffices. Clip the lower bound at zero. Take outward integer square roots at scale $10^{32}$, enclose the three factors of $w$ separately and sum the resulting rectangles. The output, rounded outwards, is

$$
 -6664\cdot10^{-15}\le I\le -4935\cdot10^{-15}.
$$

The program expands $F$ after multiplying by $\operatorname{lcm}(1,\ldots,20)D^5$ and uses the additional common denominator $N^{20}$ at grid points. The check concerns this single sign. All dynamical statements are analytic.

## 4. Two small circuits and their limiting characteristic numbers

At a **fixed** marked connection split each end group in coordinates pointing from the outside toward the middle. For the right group reflect both phase coordinates. Write the pattern within a group as

$$
 T^{\,2p+1},\quad C,\quad S,\qquad
 p=1\ \text{at the left},\qquad p=3\ \text{at the right}.
$$

Here superscripts denote root multiplicities. Keep the fivefold $M$ and its three trace conditions. At each $T$ retain the $p$ trace conditions, leaving the trace at the simple positive-index $C$ free. The total number of available trace controls after these conditions is two. Require both connections $T\rightleftarrows S$ in each group and the central bridge $S_L\to S_R$. Subscripts $L,R$ refer to the two groups. All these are requirements on nearby family members.

Rescale each group separately to $T=0,C=t,S=1$. With the previous separation held fixed, the limiting equations at either end are

$$
 \dot x=y,\qquad
 \dot y=x^{2p+1}(t-x)(1-x)+x^p(a+\beta x)y .
 \tag{7}
$$

Here $\beta$ is the normalized coefficient at the old end saddle of order $2p+3$, and $a$ is a free control. In fact one can prescribe the coefficient of order $p$ of $g$ at $T$ to equal the group length times $\sqrt K\,a$, where $K$ is the outer product at that end before splitting. Together with the lower vanishing conditions and the middle data these are nine Hermite conditions at separated groups. They converge to the previous conditions. In the ultimate outer limit

$$
 \beta_L=-b\sqrt{c(b)},\qquad
 \beta_R=b\sqrt{1-c(b)} .
 \tag{8}
$$

For example the left trace coefficient before normalization is $-bc^3$ and its force unit is $c^5$. At the right the fourth power is even and the trace coefficient is positive.

For each sufficiently small fixed $\beta$ there is a unique nearby pair $(t,a)$ giving both connections of (7). It is exactly

$$
 t=t_p=\frac{p+1}{p+2},\qquad a=-\beta t_p .
 \tag{9}
$$

Indeed with $Z=x^{p+1}(1-x)$ the force is $ZZ'/(p+2)$ and the trace $-\beta Z'/(p+2)$. Substituting $y=kZ$ gives two nonzero constants of opposite signs satisfying $(p+2)k^2+\beta k-1=0$. To see the shooting Jacobian is nonsingular at $\beta=0$, observe that the two kinetic mismatches for the upper and time-reversed lower shots have identical strictly positive derivatives in $t$ and opposite nonzero derivatives in $a$, by integration of $x^p$ times the positive connecting speed. This gives uniform local uniqueness and transversality for small $\beta$.

We detail why the same limits are forced in an equivalent family. The reference circuits solved for below consist of two direct arches per group and an exterior bridge. Their closed disks are disjoint. In a matched portrait each circuit still has one vertex with the bridge outside its disk, by Section 2. It must use both saddles of a single group. A circuit using one from each group would require the excluded return of Section 3. Thus its outermost saddle is at an extreme root, whose outward branches escape and cannot be enclosed or used by that compact circuit. The bridge cannot be attached to this vertex, since the outward branches cannot connect and the two inward ones are already used. This supplies an exterior branch at **each** vertex. The projection observation in Section 2 now gives exactly the two direct arches between $T$ and $S$ and identifies $S$ as the bridge vertex, including in the matched portrait.

For any converging sequence of such circuits the trace divided by the scaling factor has the form $x^p(a+O(1)x)$ even before bounding $a$, by the imposed zeros and uniform Taylor estimates at the old end. Velocities in these units are $O(1+|a|)$ from the equation for $y^2$ on the unit interval. If $|a|\to\infty$, one of the two positive speeds, taken in forward or reverse time from 0, has positive trace contribution at least $|a|x^p/2$ in (3). It must grow to order $|a|$ and cannot end at zero. In detail, on $[0,1/2]$ the negative part of the force, if present, is bounded by $C x^{2p+1}$, so a small fixed multiple of $|a|x^{p+1}$ is a subsolution. At the saddle the positive leading coefficient from the indicial equation is larger, also for arbitrarily small $t>0$. On $[1/2,1]$ a constant of order $|a|$ is then a subsolution. The quadratic term in the speed equation has coefficient tending to zero. Thus $a$ is bounded.

Along any limit the work identity around the closed circuit gives
$\int_0^1 x^p(a+\beta x)(u+v)\,dx=0$, with $u,v$ the limiting upper and lower speeds in absolute value. The squares are equicontinuous and the speeds cannot vanish identically since the force is nonzero on an interval. Hence $|a|\le|\beta|$. The single-arch energy balance forces $t$ close to $t_p$ as $\beta$ becomes small, uniformly excluding the ends. The preceding local uniqueness proves (9) for the limit. The same estimates apply to a reflected assignment of the end orders.

Existence for the actual family follows by solving the five shooting equations. Fix the outer separation and the two small group lengths. Use the two pairs $(t,a)$ and the position of $M$ between the groups. At zero group lengths the bridge row is the old scalar equation with nonzero position derivative and no dependence on the two pairs. The other two diagonal blocks are the invertible circuit Jacobians. The section maps converge in $C^1$ in these five controls by Section 2, including the bridge from the inward-facing simple saddles, whose adjacent separations have bounded relative derivatives. Thus for every sufficiently small pair of lengths there are transverse solutions approaching the prescribed marked connection. The usual implicit function argument here and below only needs $C^1$ convergence in the controls being solved for, by contraction with the inverse limiting Jacobian.

The characteristic number of a hyperbolic saddle is the absolute stable eigenvalue divided by the unstable eigenvalue. Since at $S$ in (7), $P'=1/(p+2)$ and the trace is $\beta/(p+2)$, its limit satisfies

$$
 \log\lambda_S=-2\,\operatorname{arsinh}\frac{\beta}{2\sqrt{p+2}} .
 \tag{10}
$$

In particular the left value is positive and the right one negative in logarithmic units. The signs persist at each sufficiently small fixed choice of lengths. It remains to **read their ratio** from the parameters near these circuits. A single circuit portrait does not give (10).

## 5. Approaching the circuits by two loops with winding branches

Fix a transverse pair of circuits just obtained. Work at the left in forward time. At the right use reflection, reverse time and change the sign of velocity to restore the second-order convention. This is only a device to give the same proof at the repelling end. All comparisons between families preserve the original time direction.

In these respective conventions $\lambda_S>1$ and the leading trace coefficient at $T$ (order $p$) is positive by (9). Replace the multiple $T$ by

$$
 D_*^{\,2p-1},\quad N,\quad U
$$

in this order from the exterior, with $U$ at the old $T$ position in relative coordinates, $D_*$ at distance $d$ to its left, and $N$ at distance $h$ to its left, $0<h\ll d$. Now $U$ is a simple saddle. The letters $d,h$ are local lengths at this step only. The middle root $M$ keeps multiplicity five. In both groups keep $S$ and $C$ simple.

### 5.1 A small auxiliary loop

First arrange simultaneously the two connections $U\rightleftarrows S$, a small left loop at $U$ and the bridge, on both sides. The small loop must have characteristic number $\rho<1$ so close to one that $\lambda_S\rho^2>1$.

Use as old controls the two $(t,a)$ pairs of Section 4 and the middle position. In the trace interpolation at the two former $T$ positions keep the order-$p$ coefficient as before. Among the lower orders free the constant term, and for $p=3$ prescribe a small positive first derivative tending to zero with $d$, keeping the second derivative zero. For $p=1$ the first derivative is already strictly positive. Retain the three middle trace conditions. These prescriptions use the nine available coefficients, by Hermite interpolation at the three separated positions. The time and space conventions above are included when specifying these jets.

Fix small $d$ on both sides. At $h=0$ and with trace zero at $U$, the two long outward shots from $U$ in the two time directions converge as $d\to0$ to those from $T$, in $C^1$ in the old controls by (3). Here the force on the right has factors $(x+d)^{2p-1}x^2$ in coordinates centered at $U$. We need only the one-sided outgoing solutions at this intermediate limit. Their existence, uniqueness and parameter estimates follow from (3) with positive force, including at the double zero. More explicitly, the derivative tail bound of Section 2 for a simple starting saddle passes to the limit by first cutting at a small positive section. This gives $C^1$ convergence by uniform convergence of the differentiated integral there, without differentiating a center manifold. Hence the five old equations stay transversely solvable.

For $h>0$ write the force at $U$ as $x(x+h)K_d(x)$ with $K_d(0)>0$ smooth for fixed $d$, and put $g(0)=h\,q$. Scale $x=hX$, $y=h^{3/2}\sqrt{K_d(0)}Y$ locally. The force becomes $X(X+1)+O(h)$, the trace becomes

$$
 \frac{\sqrt h}{\sqrt{K_d(0)}}(q+\gamma X+O(h)),\qquad \gamma=g'(0)>0,
$$

and the quadratic remainder is $O(h)Y^2$. At $h=0$ there is the Hamiltonian loop from 0 turning at $-3/2$, with speed $W(X)=\sqrt{X^2+2X^3/3}$. Its splitting measured by energy after a round trip on a regular section, divided by $\sqrt h$, has limit up to a nonzero fixed factor

$$
 \frac{2}{\sqrt{K_d(0)}}\int_{-3/2}^0(q+\gamma X)W(X)\,dX .
$$

This follows by differentiating the energy along the two shots at $\sqrt h=0$. The scaled saddle stays hyperbolic and the turn is regular. In particular the limit is $C^1$ in the controls, has nonzero $q$ derivative and has a strictly positive root. The long shots converge in $C^1$ independently of bounded $q$ as $h\downarrow0$. Thus the two added equations and the old five have a block triangular invertible limiting Jacobian. For small $h$ both small loops exist transversely. The small positive scaled trace gives $\rho<1$ tending to one, as required. In this construction one takes $h$ sufficiently small **after** choosing $d$.

### 5.2 Opening the auxiliary loop

We give the passage details to avoid any assumption about the absence of limit cycles in a whole well. The seven regular gaps just constructed are independent parameters. For each end orient the two passages at $U$ positively on the side that passes from the large circuit around the outside of the small left loop and back to the large circuit. Let $x_1>0$ be the gap of the arriving branch from $S$ relative to the incoming branch of $U$, $\sigma$ the signed shift on traversing the small loop, and $y_1$ the distance of the incoming branch of $S$ from the outgoing branch of $U$ on the return leg. Positive $y_1$ places the $S$ boundary outside that branch. On transverse sections the equation of an enclosing $S$ loop is

$$
 y_1=D_2\big(\sigma+D_1(x_1)\big).
 \tag{11}
$$

The $D_i$ are the two local saddle passages with regular transitions included and origins subtracted. This description follows also by following the bottom arc from $S$ to the left, around the new well, and the top arc back to $S$. A deeper first crossing goes farther outside at each of the two passages. Choose the signs of the sections accordingly. The bridge is kept at gap zero.

We recall useful local estimates. At a smooth hyperbolic saddle of characteristic number $\nu$, for any small $\epsilon>0$ a positive passage $D(z)$ satisfies bounds between constant multiples of $z^{\nu+\epsilon}$ and $z^{\nu-\epsilon}$, with $0<D'(z)\le C z^{\nu-1-\epsilon}$. In fact $zD'/D\to\nu$ and $|\partial_\theta\log D|\le C(1+|\log z|)$ for smooth bounded parameter changes in a compact small patch, with origins following the branches. To see this, straighten the two invariant axes, use the expanding coordinate $s$ as independent variable and write $d\log v/d\log s=-A(s,v,\theta)$, $A(0,0,\theta)=\nu>0$. Integrate from $s=z$ to a fixed small section with fixed incoming $v_0$. The integrals of $s+v$ in logarithmic time are uniformly bounded. Differentiation in $\log z$ gives the factor $A(z,v_0)$ times $\exp(-\int vA_v\,d\log s)$. In the limit the integral is $\log A(0,v_0)-\log A(0,0)$ by the equation at $s=0$ and the exponential tail bound on $v$. Parameter differentiation gives the stated linear logarithmic bound by variation of constants. Smooth regular transitions preserve these estimates.

Set $\sigma=D_1(x_1)$ and $y_1=D_2(2D_1(x_1))$ with the actual parameters in the maps. These simultaneous equations are solvable for both ends by contraction for small fixed $x_1>0$ on each side because the right sides and their parameter derivatives tend to zero by the logarithmic bounds. Inward distance $u$ on the $S$ entry section, measured from its stable branch, returns for $0\le u\le y_1$ by

$$
 u\longmapsto y_1-D_2\big(\sigma+D_1(x_1-D_S(u))\big).
 \tag{12}
$$

Here $D_S$ includes the regular approach to the first section at $U$. Since $y_1=x_1^{\rho^2+o(1)}$ and $\lambda_S\rho^2>1$, $D_S(y_1)=o(x_1)$. The arguments of the two $U$ passages stay comparable to $x_1$ and $D_1(x_1)$ respectively. The derivative of (12) is bounded by $x_1^{\lambda_S\rho^2-1-o(1)}$ using the preceding estimates with arbitrarily small slack. The map fixes 0 and is strictly increasing and contracting. The right outgoing branch of $U$ lands at $u=y_1$, the left one at $u=y_1-D_2(\sigma)$ strictly between 0 and $y_1$. Both wind onto the enclosing loop.

Here one can locate the constructed loop directly from its itinerary, before invoking any topological recognition. It goes left from $S$ below the axis, passes below $U$, turns between $D_*$ and $N$ near the regular turn of Section 5.1, then goes right above $U$ back to $S$. The long compact subarcs away from the saddles preserve the velocity signs and the single transverse crossing of $y=0$ near that turn. In the first local passage through the $U$ box the orbit crosses from right to left. It cannot turn before crossing the vertical through $U$ since $P>0$ just to the right, and cannot turn afterwards since $P<0$ just to the left. The other passage has the reversed crossing and the corresponding upper sign. At $S$ the chosen departing and arriving branches both point into the same well. These properties follow at fixed $d,h$ by taking the opening sufficiently small. Thus the interior contains precisely $N,U,C$ among the equilibria. The saddle $D_*$ is outside, and the two unused branches at $S$ lie outside. In particular the bridge goes directly through the intervening region outside the two disjoint closed disks except at its endpoints. This realizes the desired portraits arbitrarily close to the two circuits. We use the term **glasses** for this pair of loops with a bridge, with two winding branches per side.

## 6. The local reading of a glasses parameter

We justify the reading for both the constructed glasses and their possible images. This is important because a phase matching need not trace separatrices as the parameter changes.

### 6.1 Locations, escape and transversality

At the outer marked parameter an equivalence preserves a directed saddle connection. At the next marked parameters the two directed circuits necessarily lie one in each end group by Section 3. Within a group the inward vertex $S$ is the one incident with the bridge, since the exterior vertex has only its outward branches left over. The bridge must point in the direction of the unique outer crossing. In applying this reasoning to a sequence of images we first fix a small outer member and let the pair of circuit lengths tend to zero. The parameter labels in Section 2 give the stated collapse on the image side. All central excursions used here have the limiting alternatives in Section 3. In particular an excursion from a left saddle that turns back short of the right group cannot form a large closed arc returning to the left group since its first upper arc converges to the bridge, so the turn must approach the right group and the lower miss is strict. A trajectory arriving along the upper passage from the left cannot make an extra full turn before reaching the right group. In fact a first turn short of that group on a sequence approaching the marked parameter would have to converge to $B$, by continuation on compact subarcs of the bridge. The returning speed on a fixed section then converges to the lower outgoing speed from $B$ by the same positive-force estimate in reflected coordinates. This gives either strict trapping or strict escape. The force signs and the strict lower miss likewise exclude closed arcs of the saddle graphs visiting both groups. To apply the escape alternative to a closed arc, stop on a fixed section just outside the opposite group, where the limiting lower speed is strictly nonzero. At that section continuation outward cannot return, whatever the subsequent extension of the local system. For these arguments the estimates hold for all sufficiently small neighborhoods of the marked parameters in the specified strata.

At the final split keep the root pattern of Section 5, **without imposing any trace conditions**, in a relative neighborhood of each glasses parameter. The positional labels imply convergence of the image parameters to the corresponding marked circuits as the last splitting tends to zero. In making this statement we use continuity of the parameter homeomorphism. We do not take a limit of phase matchings at the circuits.

At the glasses parameter transport the two closed disks, their exterior bridge and the two interior winding branches on each side as in Section 2. Each image vertex is a saddle in an end group. Its bridge branch is unused by its own loop and exterior to its disk, irrespective of the orientation of the phase homeomorphism. Thus its disk occupies just **one sector** at the vertex. The projection observation gives one turn and two graphs on a common interval on one side of the vertex. This conclusion concerns those particular loops.

Here is the localization of that interval. In either group an excursion from a saddle across the middle cannot belong to a loop returning to the same group, by the strict alternatives above. More explicitly a turn in the middle on the outward journey could only occur beyond $M$ as seen from the departing group, by the sign of the force. From the left the limiting upper shot goes to $B$, so such a turn would tend to $B$ and its return would be strictly trapped or escape. From the right the limiting lower shot itself either escapes or makes strict inward turns away from the groups. Also a turn beyond the extreme exterior root is impossible. The same alternatives show that a bridge from one group to the other can run only in the specified direction.

Within an end group use the order $D_*,N,U,C,S$ pointing toward the middle. The image disk must contain exactly two positive-index equilibria and one saddle. The vertex cannot be $U$, since on either one side in this group there are at most two other equilibria. At $D_*$ the two inward branches would have to be the loop and both remaining branches escape. This leaves only $S$ with its loop toward the exterior well, enclosing precisely $N,U,C$ and turning strictly between $D_*$ and $N$. In particular the upper and lower graphs, the side of the free branches and the unique possible interior winding saddle $U$ are fixed for the image as well. Both winding branches are transported inside the disk in the same time convention (reversed for the right-hand count). This uses no assumption on the dynamics deeper inside. The logarithmic signs in (10) are strict at the fixed nearby circuits and at sufficiently close glasses. Attraction from the inside on the departing side and repulsion on the arriving side force the corresponding signs by the saddle passage estimates.

For clarity, the order of the end assignments can be settled already by escape and these signs. Use coordinates pointing from the **departing** group to the **arriving** one, reflecting both phase coordinates if needed. For either order the leading coefficient in (4) in these coordinates must be positive since the order of vanishing of the end trace is even (2 or 4), and (8)–(10) with the appropriate end orders give an attracting departing loop only with this sign. If the orders are exchanged, the balanced position at zero coefficient is $1-c_0$ and the integral (5) changes sign by $x\mapsto1-x$. The mismatch is then strictly negative. So the stable branch of the departing saddle on the central side is trapped in backward time, whereas in our construction it escapes. This is a property of the departing loop vertex with its loop and bridge, hence impossible by central continuity in both directions. More explicitly, if such images occurred for arbitrarily small outer members, choose circuits sufficiently close to each and then glasses sufficiently close to them. The trapped continuations lie in boxes shrinking to zero while the escaping continuations reach a fixed box boundary. This contradicts the uniform test in Section 2. Consequently we can and do use the original order and the positive mismatch in both readings.

The three signed separations on transverse sections for the two loops and the bridge are independent on the relative root-pattern stratum at every sufficiently close such glasses parameter. Here is a uniform argument, useful even for images. In the outer normalized chart vary the interpolating trace polynomial with the roots fixed in gap coordinates, using the three directions $1,x,x^2$ in normalized units. The common translation of the roots is absorbed by moving the chart. The force polynomial is fixed exactly, and the corresponding variations of the velocity coefficient $g+Hy$ in scaled units are $1,x,x^2$ up to uniformly small errors on bounded sets. Indeed a coefficient of degree $i\le2$ costs $O(d_0^{9-i})$ in the original interpolation controls for outer length $d_0$, and the interpolation remainder and scaled quadratic term converge with these derivatives. The same argument using the interpolation polynomial in translated coordinates follows by the implicit function theorem (translation derivatives multiply vanishing lower jets at the central point). Equivalently take the coordinate origin at the first root in the divided-difference chart.

Each loop splitting differential is integration against a strictly positive finite weight up to an overall sign. In fact a variation $\delta(g+Hy)=q$ has determinant with the field equal to $y^2 q$. The normal variational equation along the orbit multiplies this determinant by a positive exponential of minus the integrated divergence. Integration from the two ends gives the splitting derivative on a fixed section, up to its nonzero section factor. The end terms vanish by hyperbolicity (on each tail the squared decaying speed times the integrating factor decays at the sum of the two absolute eigenvalue rates). This also follows by differentiating from finite sections and taking the limit. After normalization by the mass, the two loop rows tend to evaluation at 0 and 1 as the end groups shrink. The loop is confined to the corresponding end interval and its velocities are bounded. For the bridge, variation on two outward shots converges to the corresponding row for the fixed outer connection, by the estimate on (3) with force fixed. On that connection $q=x(1-x)$ has strictly positive response in the limiting chart, directly by (3) on the two segments. Thus the three rows have full rank, first for small outer length and then for sufficiently small groups and nearby glasses. This proof uses no division by a uniformly positive loop mass.

### 6.2 Recognizing the common parameter surface

Work now near one fixed glasses member. At this member the one-sector conclusion puts the returning branches on the side of the well and the bridge on the other side of each vertex. In particular the upper returning graph in the left group meets the stable branch of $S_L$ from the left. Under the simultaneous spatial reflection and time reversal used at the other end the vertical velocity coordinate in the second-order chart is unchanged. In that convention the right group has the same picture. This fixes the side of both passages relative to the upper bridge.

The projection observation was for the intact circuits and loops only. On opening the loops the following sections and branch continuations are constructed **separately in each smooth family**, using the simple saddles and finite regular segments at its own glasses member. We do not transport a choice of section, a turning point, or a continued label across parameters by the equivalence. On entry sections use an inward coordinate based at each stable branch, reversing time for the right loop. Let $e_L,e_R$ be the displacements of the returning unstable branches **outwards**, so the one-turn map on the inside is $D(u)-e_i$. Use the bridge displacement $s$ as third coordinate and write $\eta$ for the remaining controls on the root-pattern stratum. These are smooth local coordinates by the preceding rank calculation. In particular no unfolding conditions at neighboring noncentral parameters have been assumed as part of the equivalence.

Let $E$ denote the nearby two connections from $S_L$ to $S_R$. Both loops run clockwise in the original chart. On a common section across the upper bridge the direct unstable and stable branches give the two base points. If $e_i>0$ the extra branch after the corresponding turn lies **above** its base point by a positive displacement $B_i(e_i)$, a saddle passage with regular maps included. For $e_i\le0$ that branch does not go through, by the contracting one-turn map. Indeed in the left chart, exiting the well past the stable branch on its upper side sends an orbit above the right-going unstable branch by local saddle passage. The same statement for backward passage in the other well gives the same vertical order on the common section. The order of two points on the section gives exactly

$$
 s=0,\qquad B_L(e_L)=B_R(e_R),\qquad e_L,e_R>0 .
 \tag{13}
$$

There is no other route because an arc departing along the lower side of the right group cannot return to the bridge, by the strict miss. In particular (13) is a connected graph germ over $e_L>0,\eta$ with end $e_L=e_R=s=0$. Indeed the logarithmic derivative estimates of Section 5 give $e_R=e_L^{\lambda_L/\mu_R+o(1)}$ as the controls tend to the base, where $\lambda_L>1$ and $\mu_R=1/\lambda_R>1$ are the two attracting characteristic numbers in the respective time conventions. More precisely the exponent uses the nearby values continuously. For fixed $e_L$ the passage bounds first bracket $e_R$ between two fixed positive powers of $e_L$. Throughout this range the derivative of the log of the right-hand displacement with respect to $\log e_R$ tends to $\mu_R$ at the base, and that of the left-hand one tends to zero since $e_R|\log e_L|\to0$. This proves existence and uniqueness, with positive logarithmic slope bounded above and below, also in the inverse parametrization. In particular

$$
 \log(-\log e_R)=\log(-\log e_L)+O(1).
 \tag{14}
$$

We prove that a matching of the two parameter neighborhoods takes $E$ to its counterpart **as germs**, even without tracing any branch between parameters. The details also specify which extra connections can be counted on $E$.

* Throughout a small neighborhood the two stable branches of $U_L$ stay in the left interior in backward time, and the two unstable branches of $U_R$ stay in the right interior in forward time. To see robustness choose a small inner transversal to the attracting loop on the left on which the return is strictly contracting towards the loop. An orbit segment going once around from an inner point to its return, closed by the transversal segment, bounds a disk containing the three interior equilibria. In backward time the disk is trapping (smooth the two corners or keep the flow-box boundary). The construction persists with the same strict return inequality. Use reversed time on the right. The only saddle inside either disk is its $U$. Each exterior $D_*$ has one escaping branch in each time direction. The free stable branch of $S_L$ escapes in backward time. The free unstable branch of $S_R$ stays in the middle and cannot go to any saddle, by Section 3. These statements hold on the chosen patches for sufficiently small successive scales. Trapping here always confines the indicated branches to a shrinking box in the original units.
* Thus a double connection between distinct saddles whose source has a backward escaping branch, as on $E$, must have source $S_L$. The exterior saddles lose an outgoing branch to escape, $U_L$ has no backward escape, $U_R$ cannot send two outgoing branches to another saddle, and $S_R$ has the free middle branch. The direct branch from $S_L$ goes across the middle section. It cannot return to the left since near the fixed glasses it either enters the right group, or turns close to it, with the lower alternative of Section 3. Its target in a double connection can only be $S_R$ or $U_R$, since $D_*$ has one stable branch escaping backwards. For the image of $E$ we need only distinguish the source from $U_L$ by escape. The uniform box argument applies to all sufficiently small successive choices, also on smaller open parameter patches, since the trapping disks and the middle alternatives persist there.
* Among doubles from $S_L$ to either of these targets, those to $S_R$ are relatively closed and open near the base. Closedness follows from (13) because a limit on the end has the loop at $S_L$ and cannot be such a double. For openness fix a point of (13), so both outward gaps are strictly positive. In reverse time the two originally winding branches of $U_R$ make finitely many turns and exit to the bridge section or hit $S_R$. This follows from $D(u)-e_R<u-e_R/2$ in the small collar while it is positive, after a fixed finite approach to that collar. At most one hits $S_R$, since only one branch of $S_R$ leads inside. The other exits transversely to the section and its crossing is distinct from both $S_R$ crossings by uniqueness. This finite segment persists. At the specified point the two $S_L$ crossings coincide as a pair with the $S_R$ crossings, and remain separated from that exiting $U_R$ crossing nearby. Hence nearby doubles to $U_R$ are impossible. All section comparisons are on the first passage across the middle. A second one from an end satellite to the other end would require the excluded return.
* At points of $E$ with an additional outgoing connection from its target to a distinct saddle, the target cannot be $U_R$ by the trapping disk. Such points accumulate at the base, as shown immediately below independently of the matching. Consequently a connected patch of $E$ approaching its end must map into the genuine $E$ by the relatively closed and open test. Apply the same reasoning to the inverse. This proves the claim about germs.

On $E$ we count the parameters of an **additional incoming saddle connection to the double source**, and separately an **additional outgoing saddle connection from the double target**. These graph properties are intrinsic with the identified double. Each such connection lies with its endpoints inside the small phase box, since a branch going out beyond an extreme root cannot return. Hence the equivalence and its inverse preserve its presence at that parameter by Section 2. For the left count only the two originally winding branches of $U_L$ can contribute. The free incoming branch escapes backwards. The inward unstable branch of the exterior saddle starts to the left of the loop turn and lies strictly above the upper returning arc when it crosses toward $S_L$. Indeed the turn is between $D_*$ and $N$ where the force is positive, and the exterior branch has positive speed there. At a fixed glasses this puts it strictly above the stable branch on an entry section, and the strict separation persists nearby. After passing $S_L$ it cannot come back by the middle alternatives. No saddle from the other end can arrive. The reversed argument at the right gives just the two branches of $U_R$. In the reversed argument the free branch is trapped in the middle rather than escaping, which likewise excludes a saddle. On $E$ the distinguished double can also be found uniquely by the backward escape at the source, since the source has only two outgoing branches.

### 6.3 Counting with arbitrary extra parameters

Here are details of the ordering argument. They apply separately on the two sides using $e=e_i$ as coordinate on (13), with $\eta$ in a small ball. Use forward time on the left and backward time on the right. Denote the attracting characteristic number at the end by $\lambda(\eta)>1$. Take a small collar section and the first chosen hits $z_1,z_2$ after fixed finite approaches of the two marked-by-location branches in this chart. By taking sufficiently late hits and shifting one choice by a finite number of turns, at the base
$0<D(z_1)<z_2<z_1$. Strictness follows because the two branches are different orbits. The inequalities persist with $D(z_1)-e$ in place of $D(z_1)$. The hits are smooth functions of ambient parameters. On the section the successive coordinates up to exit obey

$$
 u_0=z_j,\qquad u_{k+1}=D(u_k;\theta)-e .
 \tag{15}
$$

Here $\theta$ comprises all ambient controls in the chosen patch. Hitting zero is the desired connection. A negative step exits to the bridge and cannot produce a later hit on the same side. The same reasoning in reversed time uses the reversed middle alternatives. In particular any section comparison involving an interior winding branch means a finite approach up to its first exit from this collar. No assertion is needed about an orbit after it is trapped in the middle or leaves the local box.

We include a verification that the event sets are ordered graphs, so that an arbitrary parameter homeomorphism cannot alter their asymptotic counts. Put $t=-\log e$, $w=-\log u$ and $L(w;\theta)=-\log D(\exp(-w);\theta)$. Along (13), at fixed $\eta$, we have $|\theta_t|\le C\exp(-a t)$ for some $a>0$, by the positive power bounds and logarithmic slopes. In a sufficiently late collar
$1<l<L_w<L_*$ uniformly, $L(w)=\lambda(\theta)w+O(1)$, and $|L_\theta|\le C(1+w)$ by the estimates of Section 5. A surviving step in logarithms is
$w_{\rm next}=L(w)-\log(1-\exp(L(w)-t))$.
For $L(w)\le t-1$ it has bounded derivative in $w$ and its explicit $t$ derivative at fixed field is nonpositive. The number of such steps before a hit is $O(\log t)$, since $w$ increases by at least a fixed factor greater than one on surviving steps (take the collar late). At a first hit all steps preceding the final test satisfy $L(w)\le t-1$ for large $t$ since the last input is at most $(t+O(1))/\lambda(\theta)$ and all earlier $L$ values are smaller than that input. Thus the positive part of the derivative of the final test $L(w)-t$ before subtracting $t$ is bounded by a polynomial in $t$ times $\exp(-at)$, propagating the bounds for $(w_t)_+$ and starting with the finite hit derivative. The derivative of the test itself is strictly negative at every late zero.

For precision the same estimate holds at a proposed step with all earlier steps surviving and the final test equal to zero, regardless of whether other hits exist. For each fixed number of steps one survives for sufficiently large $t$. At the lower endpoint where the preceding step first survives, the next input tends to $+\infty$ in logarithms. Induction therefore gives one threshold per late turn, with survival on its larger-$t$ side. One may start on a fixed half-line $t>t_0$ where these estimates hold. Survival holds throughout for early steps having no threshold there, and only finitely many steps can survive at $t_0$. The derivative argument excludes any extra crossings. Thresholds are continuous graphs over a smaller $\eta$ ball by transversality, uniformly for all late turns. The two sequences strictly interlace by the inequalities on the initial hits and monotonicity of the passage for each fixed parameter. In particular both types of extra connections used in Section 6.2 accumulate on the end.

If the threshold is on turn $n$, then
$\log t=n\log\lambda(\theta)+O(1)$ uniformly. Indeed before the last test the correction to the logarithmic step is bounded, so iterating $\lambda(\theta)w+O(1)$ gives upper and lower multiples of $\lambda(\theta)^n$ for $t$ when the initial $w$ is sufficiently large. Thus in order toward the end, indexing the merged sequence by $k$, we have

$$
 \frac{\log(-\log e)}{k}\longrightarrow
 \tfrac12\log\lambda(0)
 \tag{16}
$$

at thresholds tending to the base. The same limit holds between consecutive thresholds with the corresponding strip index by squeezing at fixed $\eta$.

For completeness the strip indices of corresponding points differ by a bounded amount. In a product patch of the graph the sheets are disjoint connected graphs separating consecutive connected strips, ordered like a half-line toward the end. Shrink a source patch to map inside a target patch. Each sufficiently late sheet in it maps into one sheet by connectedness, and consecutive sheets go to consecutive ones because the intervening strip maps into one strip and a homeomorphism takes the two local sides of each sheet to different sides. The indices cannot run downwards indefinitely. This gives an eventual shift, including for the strips, independently for each of the two counts. This argument also proves the assertion if the patch boundaries cut a few initial sheets. It uses no regularity of the map between bases.

Combining (14) and (16), the ratio of the right strip index to the left strip index tends to

$$
 \mathcal R=\frac{\log\lambda_L}{-\log\lambda_R}.
 \tag{17}
$$

It follows that this number agrees at the matched glasses. This is a local, untraced version for the present configuration of the synchronized saddle-loop comparison of Goncharuk, Kudryashov and Solodovnikov [3]. The factor two for the two branches cancels. There is no claim that any individual characteristic number is invariant at a lone loop.

## 7. Returning to the one equilibrium

Suppose two families from the indicated neighborhood are moderately equivalent at their distinguished pairs. Take outer marked parameters tending to zero with positive lengths. For each sufficiently small fixed one use the circuit parameters of Section 4 tending to it. For each sufficiently close fixed circuit pair take the glasses of Section 5 tending to that pair. The parameter homeomorphism and the labels of Section 2 give convergence in this same nested order on the other side. Section 3 separates the two groups and Section 6 fixes the assignment. All applications can be restricted to sufficiently late members at each step. In particular exchange of the orders along a subsequence of outer members is impossible by the escape test, and the chart order of the facets is fixed as a germ.

At a fixed pair of circuits the inward saddles $S$ are simple. Taking limits of (17) along the glasses yields equality of the ratios at those saddles by ordinary continuity of their eigenvalues, with nonzero logarithms. Next take the circuit lengths to zero, using (9) and (10) on **both** sides. Finally take the outer length to zero, using (6) and (8). The resulting common number is

$$
 R(b)=
 \frac{\operatorname{arsinh}\big(b\sqrt{c(b)}/(2\sqrt3)\big)}
      {\operatorname{arsinh}\big(b\sqrt{1-c(b)}/(2\sqrt5)\big)} .
 \tag{18}
$$

The smooth extension to zero has value $\sqrt{5c_0/(3(1-c_0))}$ and
$R'(0)=R(0)c'(0)/(2c_0(1-c_0))>0$. Therefore $R$ is strictly increasing on some interval of small positive coefficients. Choose the open neighborhood of (1) so that all normalized coefficients belong to this interval and all the preceding strict smallness conditions hold. Equivalent germs have equal $b$. It varies continuously by the defining finite-jet implicit equations and varies nontrivially by varying (1) itself. In particular the construction has a continuum of values even in a connected neighborhood. This proves the required assertion.

## Sources and relation to earlier work

1. Ilyashenko, Kudryashov and Schurov, [Global bifurcations in the two-sphere: a new perspective](https://arxiv.org/pdf/1506.06797), §5.6, Problem 8. Their sphere result and connection-counting idea motivate the question. Problem 7 there concerns a neighborhood of a polycycle.
2. Goncharuk and Kudryashov, [Families of vector fields with many numerical invariants](https://arxiv.org/pdf/2003.01269), especially §§4 and 5.2. Passing to nearby configurations carrying known invariants has a precedent there. Their local question in §5.2 concerns one singularity.
3. Goncharuk, Kudryashov and Solodovnikov, [New structurally unstable families of planar vector fields](https://arxiv.org/pdf/1908.02693), §§3–4. We use the idea of comparing logarithmic turn counts by two simultaneous connections. Section 6 above gives the needed count, recognition and parameter argument for our local setting without assuming their separatrix tracing hypothesis.
4. Ilyashenko, [Functional Invariants in Semilocal Bifurcations](https://www.mathnet.ru/php/archive.phtml?jrnid=rcd&option_lang=eng&paperid=1325&wshow=paper), 2025, abstract. The nine-edge semilocal result starts with a polycycle. No result from its proof is used.

The new step proposed here is the marked succession of collapses to a single finite-order equilibrium, including the asymmetry in (5) and the unmarked local recovery of (18). No extension to a sphere, classification in the opposite direction, or functional modulus is required.
