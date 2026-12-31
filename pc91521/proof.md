# Counting impacts by the loss of contact rows

## Result

Take any history in [PC-91521](https://openrsi.foundation/openrsi-physics/commons/p/PC-091521/).
The disks have unit diameter and mass, move freely in the plane, and exchange normal velocity components at isolated, strictly approaching binary impacts. There are no simultaneous impacts, other contacts or contacts at the endpoints. The interval is finite. Count every impact, including repetitions, in $N$.

Let $E_*$ be the set of unordered pairs that collide at least once. At each impact time $t$ form the simple graph

$$
G_t=\bigl([n],\{ij\in E_*:|q_i(t)-q_j(t)|\le 1.01\}\bigr).
$$

Here $q_i$ is the center of disk $i$. A graph is outerplanar if it can be drawn on a circle with edges as noncrossing chords, allowing common endpoints. The drawing is abstract and can change with $t$. Let $o_t$ be the minimum number of edges one must delete from $G_t$ to make it outerplanar. Let $b_t$ be the minimum number to make the maximum degree at most three. Define

$$
k_o=\max_t o_t,\qquad k=\max_t\min(o_t,b_t).
$$

Both are zero for the empty history.

**Theorem.** For $n\ge2$,

$$
\boxed{\log_2(1+N)\le 322n+(112+32\log_2 n)k_o,}
\tag{1a}
$$

and, allowing a different choice of graph class at each impact,

$$
\boxed{\log_2(1+N)\le 738n+(784+224\log_2 n)k.}
\tag{1b}
$$

In particular, for every fixed $A\ge0$, all histories with $k\le A n/\log_2 n$ satisfy $1+N\le 2^{(738+1008A)n}$. This includes all histories with an outerplanar collision graph or a collision graph of maximum degree three, even with a linear number of independent cycles. No uniform lower cutoff on flight times, positive gaps or impulse is required. The constants allow slack.

One can replace the two parameters by their counterparts on the entire graph $([n],E_*)$. The local version can also be tested on the larger graphs that include all neighbors within distance $1.01$. The definition using $E_*$ is useful because it ignores near pairs that never interact. In any isolated subsystem on a subinterval, the graph at a retained hit is a subgraph of the original graph at that hit, so the same upper bounds on both parameters apply. Common translations, boosts and rescaling time preserve the test.

For unrestricted histories $k$ can grow linearly, as shown in §6. The general exponential bound remains open. In the range $k=o(n\log\log n/\log n)$ the exponent in (1b) is of smaller order than the general $O(n\log\log(4n))$ estimate reported in [Shelley, Theorem 1](https://hexagonmath.org/pdf/2612.01653v1). The proof below is self-contained. It uses the action comparison of Shelley's Lemma 13 and his short-interval reduction in §2. The new step is to control the **sum of impulses on pairs missing from each descendant** by a volume ratio and use all depths at once. This does not require the information or projection bounds in §§9–12 of that paper.

## 1. Short histories and a determinant cost

Use $s\ge2$ disks. First assume the Euclidean speed of the full configuration $q=(q_1,\ldots,q_s)$ is at most one and the duration is at most $T=s^{-10}$. Put $v=q'$. For an oriented representative of a pair $e=ij$, write $q_e=q_i-q_j$ and let $a_e(u)$ put $u$ at $i$, $-u$ at $j$ and zeros elsewhere. At impact,

$$
J=-q_e\cdot(v_i^--v_j^-)>0,\qquad
v^+-v^-=J a_e(q_e),\qquad q\cdot(v^+-v^-)=J .
\tag{2}
$$

The speed $|v|$ is constant. The contact set is closed on the compact observation interval and every contact is isolated, so the list of impacts is finite. Choose a regular time (a slot) in every intervening flight, and use the observation endpoints as the outer slots. Each consecutive nonempty list of hits is a block with time interval bounded by its adjacent slots. For a block $I$, let $F(I)$ be its distinct pairs. Denote the total impulse for pair $e$ by $\lambda_e$, their sum by $S$, and the net change in configuration velocity by $W$, all for that block.

Let $E$ be the pairs in the short history. With $x$ the initial configuration, fix $u_e=x_e/|x_e|$ for $e\in E$. Throughout, $|q_e-x_e|\le 2T$, and $1\le |x_e|\le 1+2T$. In particular $|q_e-u_e|\le4T$. Center $x$ separately on each connected component of $E$, obtaining a vector $x^0$ of norm at most $2s^{3/2}$ by the path bound on component diameters. At a hit its pairing with the jump is at least $J/2$, since $x_e\cdot q_e\ge 1-2T$. Hence

$$
0<S\le 4s^{3/2}|W|.
\tag{3}
$$

Use one extra orthonormal coordinate $\eta_e$ per pair in $E$. Define the fixed vectors, their volume and the cost by

$$
\epsilon=(8s^2)^{-1},\quad r_e=(a_e(u_e),\epsilon\eta_e),\quad
V(F)=\sqrt{\det (r_e\cdot r_f)_{e,f\in F}},\quad
P(F)=4|F|-\log_2 V(F).
$$

Use $V(\varnothing)=1$. The padding makes every family independent. For each block with $F=F(I)$,

$$
\left|\sum_{e\in F}\lambda_e r_e\right|
\le |W|+(6T+\epsilon)S\le 2|W|
\tag{4}
$$

by (3) and $s\ge2$. In particular the error scales with the actual impulse, however small.

**Deletion estimate.** For $H\subseteq F$, set $d=|F\setminus H|$. Then

$$
P(F)-P(H)\ge3d,\qquad
\sum_{e\in F\setminus H}\lambda_e
\le 2^{P(F)-P(H)}|W|.
\tag{5}
$$

Indeed $V(F)/V(H)\le2^d$ by orthogonalization, since $|r_e|\le 2$. For $d>0$, project the deleted vectors onto the orthogonal complement of the span of the retained ones. Their volume is $V(F)/V(H)$. Replace one projected vector, indexed by $e$, by the projection of the sum in (4). By multilinearity of the exterior product the volume becomes $\lambda_e V(F)/V(H)$. By (4) and the product bound for volume this is at most $2^d|W|$. Sum over $e$ and use $d2^d\le 16^d$. The case $d=0$ is immediate.

## 2. Passing from a determinant to a count

We show for every nonempty short history that

$$
\log_2(1+N)\le 50+16P(E).
\tag{6}
$$

Take a consecutive block of $2^{\lfloor\log_2 N\rfloor}$ hits and bisect recursively by hit count to singletons. Choose a node $I$ maximizing

$$
\log_2(\text{number of hits})-16 P(\text{pair set}).
$$

Write $M=2^D$ for its size and $F=F(I)$. Every descendant $B$ at relative depth $j$ satisfies

$$
P(F)-P(F(B))\le j/16.
\tag{7}
$$

We prove $D<48$. If so, comparison with the root and $P\ge0$ give (6), since $\log_2(1+N)\le 1+\lfloor\log_2 N\rfloor$.

Suppose $D\ge48$. From now on $S,W,\lambda$ refer to $I$. All depth-32 descendants have the full set $F$ by (5) and (7). At any depth $j$, the sum of the impulses **in $I$** on pairs absent from any one specified descendant is at most $2^{j/16}|W|$. Also

$$
S\le 2^{1+D/16}|W|.
\tag{8}
$$

Indeed consecutive impacts cannot be on the same pair. Just after impact its squared distance has strictly positive derivative, increasing weakly in free flight. Thus there are two singleton descendants with different pairs, whose missing sets together cover $F$.

### Action comparison

Let $[u,b]$ be the interval of $I$ and let the constant speed be $c>0$. If $y\cdot W\le S$, the quantity $(q-y)\cdot v$ increases by $c^2(b-u)+S-y\cdot W$ between the endpoints, by (2). Cauchy–Schwarz gives

$$
|q(u)-y|+|q(b)-y|\ge c(b-u).
$$

Every piecewise linear competing path between the endpoints passing through $y$ therefore has action (integral of squared speed) at least $c^2(b-u)$. It need not obey the disk constraints.

Divide $I$ into eight consecutive pieces of $M/8$ hits, cutting at slots. On each time piece use the straight chord $p$ with the same endpoints and duration. The action saved equals $\int |q'-p'|^2$, strictly positive because of an interior jump. Choose a piece $[a,z]$ with least saving $E_0$, and use $p$ for its chord. For $a<t<z$ set $\theta=(t-a)(z-t)/(z-a)$. Linear interpolation and Cauchy–Schwarz give $|q(t)-p(t)|\le\sqrt{\theta E_0}$.

If $q(t)\cdot W-S\le |W|\sqrt{\theta E_0}$, some $y$ in the comparison halfspace is within $\sqrt{\theta E_0}$ of $q(t)$. Using all eight chords, and breaking this chord at $y$ at time $t$, would add only $|y-p(t)|^2/\theta\le4E_0$ to the chord action after saving at least $8E_0$. This contradicts the comparison. Pairing $q(t)$ with the jumps gives

$$
|W|\sqrt{\theta E_0}< q(t)\cdot W-S
\le\sum_{e\in F}\lambda_e\bigl(|q_e(t)|-1\bigr).
\tag{9}
$$

### Bracketing at all depths

Choose a slot $t$ uniformly by taking the slot immediately before local hit number $l$ in this piece, for $M/32+1\le l\le 3M/32$. There are $M/16$ choices. For $32\le j\le D$ take $w_j=2M2^{-j}$, and let $L_j$ go from the $w_j$-th hit before $t$ to the $w_j$-th after it. All these windows lie inside $[a,z]$. Write

$$
Y_j=\left(2\int_{L_j}|q'-p'|^2\right)^{1/2}.
$$

If $e$ hits on both sides of $t$ within $L_j$, then

$$
\frac{|q_e(t)|-1}{\sqrt{\theta}}\le Y_j.
\tag{10}
$$

In fact its relative chord between those hits at $a'\le t\le z'$ lies in the unit ball. The full configuration error from that chord is the integral of $q'-p'$ against

$$
{\bf 1}_{[a',t]}-\frac{t-a'}{z'-a'}{\bf 1}_{[a',z']}.
$$

The squared norm of the kernel is $(t-a')(z'-t)/(z'-a')\le\theta$, since the expression increases with either side length. Passing to a relative coordinate costs $\sqrt{2}$. This also proves the interpolation estimate used above by taking the full piece.

Each time belongs to at most $2w_j+2$ of these windows as the slot varies. Consequently

$$
\mathbb E Y_j^2\le\frac{2(2w_j+2)}{M/16}E_0
\le 256\,2^{-j} E_0 .
\tag{11}
$$

For each slot let $B_j$ be the pairs bracketed as in (10). These sets decrease with $j$. In the dyadic partition of $I$ at depth $j$, take the cell containing the hit immediately after $t$. Its two neighboring cells lie on opposite sides of $t$ and inside the window, since each has $M2^{-j}$ hits. They exist by the margin in the choice of slots. A pair in both belongs to $B_j$. Hence $B_{32}=F$ and

$$
\sum_{e\in F\setminus B_j}\lambda_e\le 2^{1+j/16}|W|
$$

by (5) and (7) applied to the two neighbors. Partition $F$ into $B_j\setminus B_{j+1}$ for $32\le j<D$ and the final $B_D$. For each difference use (10) at $j$ and the missing mass bound at $j+1$. For $B_D$ use (10) at $D$ and (8). Divide (9) by $|W|\sqrt{\theta E_0}$ and average using (11). This gives

$$
1<\sum_{j=32}^D 2^{1+(j+1)/16}\frac{\mathbb E Y_j}{\sqrt{E_0}}
\le 32\,2^{1/16}\sum_{j=32}^{\infty}2^{-7j/16}<1 .
$$

Indeed $2^{-7/16}<3/4$ and the first term of the geometric series is $2^{-14}$. This contradiction proves (6).

## 3. A volume lower bound for outerplanar graphs

Every edge of $E$ has length between $1$ and $1+2T\le 1.01$ at $x$, and every two distinct centers are separated by at least one. At any impact time in the short history, all pairs in $E$ are also within $1+2T$ by the same displacement estimate from their own impacts. Thus deleting $d\le k_o$ edges leaves an outerplanar set $H$. We bound the **unpadded** volume on $H$.

### Building the graph

The following elementary construction works in each connected component. Start with one vertex. Either attach a new vertex by a single edge, or attach a path of $L\ge2$ edges between the two endpoints of an existing edge, using $L-1$ new internal vertices.

To see that this suffices, one may prescribe the initial vertex. At a cut vertex, build first the piece containing the initial vertex, then the other pieces rooted at the cut vertex. Here a piece consists of a component after removing the cut vertex, with the cut vertex and its incident edges to that component restored. If the initial vertex itself is the cut vertex, start with any piece. This reduces the assertion by induction to a single vertex, a single edge or a 2-connected graph.

In the last case consecutive circle vertices must be adjacent. Otherwise order the vertices around the long arc from one to the other. Let $w$ be the last neighbor of the first vertex. The chord to $w$ prevents any vertex strictly between them from being adjacent to a vertex beyond $w$, and the first vertex has no such neighbor either. Deleting $w$ disconnects the graph. The polygon is dissected by noncrossing diagonals. Start with an exterior edge at the root, then add the rest of its incident interior face as a path. Across each remaining diagonal recurse in the subpolygon on its other side. The interior vertices of each new path are new because each remaining subpolygon meets the constructed part only along its base edge. This proves the construction. It also shows $|H|\le2s$, since each step adds at most twice as many edges as vertices.

### Cost of an attached path

Consider such a path in the actual reference configuration $x$, independently of the circle drawing. Let $b_1,\ldots,b_L$ be its successive oriented unit directions. Some consecutive pair has

$$
|\det(b_i,b_{i+1})|\ge 1/(8L).
\tag{12}
$$

Otherwise consecutive vectors cannot have nonpositive dot product. If they did, $|b_i+b_{i+1}|\le\sqrt{2}|\det(b_i,b_{i+1})|$, so even with the two length errors the distance between vertices two edges apart would be less than $\sqrt{2}/(8L)+0.02<1$. For positive dot product, $|b_i-b_{i+1}|\le\sqrt{2}|\det(b_i,b_{i+1})|$. All directions would thus be within $\sqrt{2}/8$ of $b_1$, with projection on $b_1$ greater than $0.9$. The endpoints would be more than $0.9L>1.01$ apart, contradicting the existing edge. This proves (12).

Use the contact vectors $a_e(u_e)$ as rows. In the coordinate space of each new vertex we can choose an orthonormal basis independently. For a single-edge attachment, take the new vertex column in the edge direction, giving an entry of absolute value one. For the path, take **both** columns at the internal vertex of (12). At each other new vertex choose one column along the edge leading toward the endpoint on its side of the selected vertex. To be explicit, number the vertices $0,\ldots,L$ and let $i$ be selected. Use the edge to $h-1$ for $0<h<i$, and the edge to $h+1$ for $i<h<L$. Order these single columns and their matching rows from both endpoints inward, and put the two remaining rows and columns last. The resulting square block is lower block triangular with unit absolute diagonal entries up to the last two-by-two determinant (12).

Earlier rows vanish on later new columns. The complete square minor therefore has absolute value at least the product of $1/(8L)$ over path attachments. The row volume dominates any such minor by Cauchy–Binet. Padding can only increase this volume, and each of the $d$ deleted rows, restored last, has its own orthogonal coordinate of length $\epsilon$. Therefore

$$
V(E)\ge \epsilon^d\prod_{\text{paths}}\frac1{8L}.
$$

Since $\log_2(8L)\le 4L$ and the sum of these lengths is at most $|H|$,

$$
P(E)\le 8|H|+(7+2\log_2 s)d
\le 16s+(7+2\log_2 s)k_o .
$$

By (6) the short history satisfies

$$
\log_2(1+N)\le 50+256s+(112+32\log_2 s)k_o.
\tag{13}
$$

The empty case is automatic. No angle condition was imposed on the actual motion.

## 4. A second volume bound for maximum degree three

This section proves the alternative in (1b). It uses different extra coordinates in (4). A graph of maximum degree at most three will be called subcubic.

### A local inequality

At a vertex of $E$ of degree $l$ between one and three let $U$ have as columns the $l$ incident directions, oriented from the other endpoint toward this vertex. Define

$$
\delta=\min\{|Uz|:z\ge0,\ |z|=1\}.
$$

Thus $0\le\delta\le1$. Write $|c|_{\rm ent}$ for the vector of entrywise absolute values and $|c|$ for Euclidean norm. We claim that for every real $l$-vector $c$,

$$
\big|U |c|_{\rm ent}\big|
\le 16\sqrt{|Uc|^2+\delta^2 |c|^2}.
\tag{14}
$$

For $l=1$ this is immediate. For $l=2,3$ there is a unit vector $h$ in coefficient space such that

$$
\operatorname{dist}(c,\mathbb R h)\le 3|Uc|.
$$

For two columns use a least right singular vector. The largest singular value is at least one. For three columns their mutual distances are at least $1-4T>0.98$ by nonoverlap and the reference lengths. Some two have determinant of absolute value at least $1/2$. Otherwise every pair has dot product less than $-\sqrt{3}/2$, since the positive alternative would make the distance less than $0.98$, and the squared norm of the sum would be negative. The corresponding two-column matrix has least singular value at least $1/(2\sqrt{2})$. One can therefore correct $c$ into the kernel line by changing just these two entries by a vector of norm at most $3|Uc|$. Use a unit kernel vector for $h$.

For unit $c$, its distance to one of $\pm h$ is at most $\sqrt{2}$ times the distance to their line. This follows by comparing $2-2|c\cdot h|$ with $1-(c\cdot h)^2$. Apply this also to a nonnegative unit minimizer $z$ for $\delta$. Taking entrywise absolute values is nonexpansive, so

$$
\big| |c|_{\rm ent}-z\big|\le 3\sqrt{2}(|Uc|+\delta).
$$

Since $\|U\|\le\sqrt{3}$, the left side of (14) is at most $3\sqrt{6}|Uc|+(1+3\sqrt{6})\delta$ for unit $c$. Cauchy–Schwarz and homogeneity give (14). This extra term matters when a signed kernel vector has entries of both signs.

### Fixed rows and a local singular value bound

Use $\delta_i$ at every vertex of degree one to three in the **whole short graph** $E$, and set it to zero elsewhere. For $e=ij$ define

$$
b_e=2^{-1/2}\big(a_e(u_e),\sqrt{\delta_i^2+\delta_j^2}\,\eta_e\big),
\qquad r_e=(b_e,\epsilon\eta'_e),
$$

with a fresh orthonormal family for the final padding. These rows have norm at most two. Write $A c=\sum c_e a_e(u_e)$ and $B c=\sum c_e b_e$. For every nonnegative vector $\lambda$, summing the defining lower bound for $|U\lambda_{\rm incident}|$ over the vertices gives

$$
|B\lambda|^2
=\tfrac12\left(|A\lambda|^2+\sum_{ij\in E}(\delta_i^2+\delta_j^2)\lambda_{ij}^2\right)
\le |A\lambda|^2.
$$

Consequently (4) still holds with these fixed rows, and (5) and (6) apply with the corresponding $P$.

Suppose $E$ can be made subcubic by deleting at most $k$ edges. Remove every edge incident to a vertex of original degree greater than three, leaving $H$. There are at most $2k$ such vertices since each must lose an edge in any repair. In addition to the repair edges, these vertices touch at most $6k$ edges after repair. Thus $d=|E\setminus H|\le 7k$ and $m=|H|\le 3s/2$.

For every signed vector $c$ supported on $H$, (14) summed in squares gives

$$
\big| A |c|_{\rm ent}\big|\le 16\sqrt{2}|Bc|\le32|Bc|.
\tag{15}
$$

In particular if the support lies on at most $p$ vertices then

$$
|Bc|\ge |c|/(64p^{3/2}).
\tag{16}
$$

Indeed center $x$ on each component of the support, zero elsewhere. Its norm is at most $2p^{3/2}$ and its pairing with $A |c|_{\rm ent}$ is at least $\sum |c_e|\ge |c|$. This step uses (15) for signed vectors, whereas (4) needed the upper estimate only on the positive orthant.

### Counting small singular values by spatial scale

For each $j\ge0$ place a square grid of side $L=2^j$ with a shift uniform in a fundamental square. An edge crosses a grid line with probability at most the sum of its absolute coordinate differences divided by $L$, hence at most $2/L$. Some shift with no center on a line cuts at most $2m/L\le3s/L$ edges of $H$. Each cell contains at most $16L^2$ vertices. For example the disjoint radius-$1/2$ open disks fit in a square of side $L+1$.

Set the coefficients of crossing edges to zero. Each remaining cell uses disjoint vertex and edge coordinates, so (16) in the cells gives

$$
|Bc|\ge 2^{-12-3j}|c|.
$$

The subspace has codimension at most $3s2^{-j}$ in the coefficient space on $H$. Therefore at most $3s2^{-j}$ of the $m$ singular values of $B$ restricted to $H$ are strictly below $2^{-12-3j}$. Otherwise the span of the corresponding right singular vectors would meet that subspace nontrivially. All singular values are positive by (16). For each singular value $\sigma$,

$$
-\log_2\sigma\le 12+3\sum_{j\ge0}{\bf 1}_{\{\sigma<2^{-12-3j}\}} .
$$

Summing gives a negative log-volume of at most $12m+18s\le36s$. Restoring the padded rows outside $H$ as in §3 gives

$$
P(E)\le 4m+36s+(7+2\log_2 s)d
\le 42s+(49+14\log_2 s)k .
$$

In this case the short bound is

$$
\log_2(1+N)\le 50+672s+(784+224\log_2 s)k.
\tag{17}
$$

For the same number of permitted deletions the right side of (17) also dominates the right side of (13). The choice between the two row constructions is made once per short history, using either repair of the graph at any one of its impacts. No switch within the dyadic tree is needed.

## 5. Passing to arbitrary finite intervals

We include the packing argument of [Shelley, §2](https://hexagonmath.org/pdf/2612.01653v1#page=4) with explicit constants and the hereditary graph test. Use $(\alpha,K_s)=(256,(112+32\log_2 s)k_o)$ for (1a) and $(\alpha,K_s)=(672,(784+224\log_2 s)k)$ for (1b). Keep the original upper bounds on the graph parameters throughout the induction. In the second case take an impact in a nonempty short piece. The short pair set is a subgraph of the corresponding $G_t$, so at least one of (13) with the local repair cost at most $k$, or the degree-three estimate (17), yields $50+\alpha s+K_s$. In the first case just use (13). Put

$$
B_s=s\,2^{(\alpha+64)s+K_s}.
$$

We prove $N\le B_n$ by induction. Two disks collide at most once. Subtract center of mass motion, setting the center of mass at the origin. If the relative speed vanishes there are no hits. Otherwise rescale time to have configuration speed one. Put $r=|q|>0$ and $u=q/r$.

In free flight $q\cdot v$ has derivative one, and at impacts it jumps upward by $J$. Hence $r^2$ is convex. The central interval $r\le16^n$ has length at most $2\cdot16^n$, by the bound $|q\cdot v|\le r$ at its ends. It can be covered for counting purposes by at most $5\cdot16^n n^{10}$ short pieces. For example partition at spacing $n^{-10}/2$, with a generic shift so no boundary is a hit, and take the pieces meeting this interval, clipped to the observation interval. By the short estimate their total count is at most $B_n/2$, since

$$
5n^9\,2^{50-60n}\le 1/2\quad(n\ge2).
$$

For the at most two remaining tails, parametrize $u$ by accumulated arclength. Its total length is at most $\pi$. Indeed on flights the angle $\phi$ between $q$ and $v$ satisfies $-\phi'=|u'|=\sin\phi/r$, with radial flights constant, and at impacts $\phi$ decreases. Keep separate marks for equal arclength values. At each tail hit the two normalized centers are at distance at most $16^{-n}$.

Write $\eta_s=16^{s-n}/2$. At a mark choose a participant $a$ and an inclusion-maximal set $S$ containing both participants such that

$$
\sum_{i\in S}|u_i-u_a|^2\le\eta_s^2,\qquad s=|S|.
$$

The pair qualifies. The full set fails since the sum would be $1+n|u_a|^2$. Every outside label is more than $5\eta_s$ from each member, since otherwise the enlarged sum would be at most $37\eta_s^2<\eta_{s+1}^2$. Relative coordinates are $\sqrt{2}$-Lipschitz in arclength. Thus within arclength $\eta_s$ of that mark on the same tail, all cross distances exceed $2\eta_s>16^{-n}$. No cross hit is possible there. This time window is an interval, even when the arclength is constant on some flights.

On each tail associate to every mark an interval of radius $\eta_s/2$. Repeatedly select a remaining mark of largest $s$ and remove it together with all remaining marks whose intervals and label sets both intersect its own. Every removed mark is within arclength $\eta_s$ of the selected one. Its set has diameter at most $2\eta_s$ at the removed mark and meets $S$, so is contained in $S$ by the cross-distance bound. The removed hits thus belong to an isolated history on $s<n$ disks. Regular endpoints just before the first and after the last such hit may be used, by distinctness and finiteness of all contacts. The inherited graph test and induction bound the number removed at this step by $B_s$.

At any arclength value the selected intervals covering it have disjoint label sets. Each interval extends by at most $1/64$ past either tail endpoint, since $s\le n-1$. Integrating gives $\sum s\eta_s\le n(\pi+1/32)$ per tail. The total tail count is bounded by

$$
2n(\pi+1/32)\max_{2\le s<n}\frac{B_s}{s\eta_s}
\le 4(\pi+1/32)16\,2^{-(\alpha+64)} B_n < B_n/2.
$$

This closes the induction. Finally $\log_2(1+B_n)\le 1+\log_2 B_n$ gives (1a) and (1b).

## 6. Scope and obstruction

The graph hypothesis retains exponential examples. [Qiu, Lemma 3 and §4](https://arxiv.org/pdf/2610.14282v2) uses a caterpillar tree with strictly separated nonedges. For each fixed $n\ge 3$, take the finite regular cone word realizing the lower bound and the sufficiently small moving-disk realization on that segment. Nonedges stay separated by the positive packing margin and convergence to the packing ([Burago and Ivanov, proof of Lemma 2.2](https://arxiv.org/pdf/1809.02800#page=4)), so the moving collision graph on that segment is a forest. One can take interior endpoints of the first and last flights. Thus already for $k=0$ the logarithm grows at least linearly along this family. The upper proof is independent of this comparison.

There are also legitimate histories with $k$ linear. Place $h$ well-separated copies of the three-by-three unit square grid in the plane. Use the tangent cone at this packing, which has horizontal and vertical contact constraints only. The horizontal displacement components along each row and the vertical components along each column are independent one-dimensional triples, with ordered coordinates and velocities exchanged between adjacent coordinates upon equality. Index the $6h$ triples by $r=0,\ldots,6h-1$. In triple $r$ use initial displacements $(0,A,A+B)$ and velocities $(1,0,-1)$, where $A=3r+1$ and $B=A+1$. The three free lines cross at $A,(A+B)/2,B$. Sorting them gives three transverse reflections, involving both adjacent pairs. These times are all distinct across triples on $[0,18h]$.

For clarity, the local realization used here and in the preceding comparison follows by writing the configuration as $p+\rho y$ about the packing $p$ and physical time as $\rho t$. For each original contact the scaled wall is $2p_e\cdot y_e+\rho|y_e|^2=0$. At $\rho=0$ each prescribed hit is a simple root, separated from all other walls. On a small neighborhood of each hit the incoming and outgoing derivatives keep opposite strict signs for small positive $\rho$. Away from these neighborhoods the finite cone path has positive clearance in the scaled constraints. Continuity of the roots and reflection rule therefore gives the same finite word by induction, with the original noncontacts uniformly separated. All original grid edges remain within $1.01$ throughout for sufficiently small $\rho$ with $h$ fixed. Every $G_t$ is then the union of the $h$ grids. Each grid has maximum degree four and is 2-connected (the perimeter cycle plus the center joined to four perimeter vertices). It is bipartite on nine vertices, so it cannot have the spanning cycle required by outerplanarity in §3. At least one deletion per copy is needed for either choice, giving $h\le k\le12h$ at $n=9h$.

The cost in (6) depends on the padded volume. Consider the first row construction of §1. A limitation is that $m$ contact rows in the plane have unpadded rank at most $2s-3$ for $s\ge2$ by the two translations and one infinitesimal rotation at $x$. If $m>2s-3$, padding leaves at least $m-2s+3$ singular values equal to $\epsilon$. For $m=O(s)$ the other singular values have product at most exponential in $s$ by the trace bound and arithmetic-geometric mean. Thus a linear excess of rows can produce an order $s\log s$ cost. This explains why the argument does not establish the general conjecture. It gives no lower bound on collision counts in that regime.
