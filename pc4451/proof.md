# Entropy from crossings of rays for a plane homeomorphism

## 1. Statement and strategy

**Theorem.** Let $X$ be compact and totally disconnected in the plane, with at least two points. Let $f$ be any plane homeomorphism with $f(X)=X$. Write $p=\infty$, let $\bar f$ be its extension to the sphere and let $g$ be its action on the ray graph of Physics Commons PC-4451. Then, with natural logarithms,

$$
h_{\rm top}(\bar f)\ \ge\ (\log 2)\,\tau_X(g).
$$

A ray here is simple, starts at $p$, ends at a point of $X$, and has interior in $S=S^2\setminus(X\cup\{p\})$. We take isotopy classes, with disjoint interiors defining edges of length one. An isotopy cannot move an endpoint through $X$. The entropy is on the compact sphere. Properness gives the extension fixing $p$. We will pass to positive powers freely since both entropy and stable displacement scale by the power. In particular we can assume preservation of orientation.

This is the inequality in Calegari's K3 Problem 2.43(c) with the entropy convention of PC-4451. Bavard, Calegari and Walker (BCW) proved the smooth bound and suggested using the two cliques at infinity in §6.2. We use their combinatorial estimate and the conical-circle theorem of Bavard and Walker (BW). The new step is to pass from prefix intersections to many lifts of the **given map** with ordered crossing properties. Section 3 gives a standalone sufficient condition on these lifts. We prove it using geodesic half-planes at increasing depths. This is needed because an arbitrary homeomorphism may bend any given geodesic. We use no upper bound on the coarse length growth of an arbitrary arc.

## 2. From based loops to ray distance

A loop is a simple essential arc from $p$ to $p$ in $S$, so each side contains points of $X$. When counting intersections we omit the ends. We use BCW, Lemma 3.1 and Corollary 3.2, in the form

$$
d_X(r,s)\le 2+\log_2(1+N)
\tag{1}
$$

if two representatives have $N$ transverse crossings. For clarity, delete a small disk at $p$ and allow the initial ends to slide on its boundary. Remove empty bigons and half-bigons, then cut the disk along the first ray. The pieces of the second ray are disjoint chords, except for a possible terminal free arc. For $N\ge1$ the first chord splits the dual tree into two parts with at most $N$ remaining edges in total, including the terminal chord if the terminal points agree. A leaf on the smaller side can be reached from the outer boundary across at most $\lfloor N/2\rfloor$ chords. A leaf has a marked point accessible inside or at its tip, since otherwise it gives an empty bigon or half-bigon. A terminal free arc can be approached along its side. This gives a neighbor of the first ray with at most half as many crossings. Iteration proves (1). In using this disk argument one can always stop at the first point of $X$ along a proposed path. Thus accessibility requires no perfection or isolation assumption on the marks. The argument includes shared terminal points for finite crossings. For connectivity, different terminal points permit finite transverse position by straightening near $p$ and perturbing on a compact subarc away from the ends. For a common terminal point first take a disjoint ray to a different point, by cutting along one ray and going to the first other mark in the open slit disk. For an isometry the triangle inequality changes the displacement by at most twice the distance between basepoints. Subadditivity gives the stable length as the infimum of displacement divided by the positive iterate.

For a loop $A$ choose any ray $r_A$ missing its interior. All choices have diameter at most two. Rays in opposite sides are disjoint, and for two in the same side we use a third in the opposite side. This works for choices made with different representatives of the same loop class. Indeed an ambient isotopy of $S$ carries one representative to the other and extends over the ends fixing them. For the latter fact, take a small connected end neighborhood with compact frontier. A sufficiently small connected neighborhood of the same end misses all inverse images of this frontier under the isotopy, since their union is compact. Its images stay on the original side by continuity. This proves continuity at the ends, uniformly in the isotopy parameter. If loops $A,B$ meet transversely $N$ times, cut along $A$. A ray missing $A$ can be taken across at most $N+1$ pieces of $B$. Indeed, in one of the two disks take a simple path through the dual tree of the chords to a region with a mark, starting along the boundary at $p$. Here and below one may truncate the cusp first. Cut next along $B$ and choose a ray missing $B$ across at most $N+2$ pieces of that ray. A terminal free piece does not separate the disk. Equation (1) now gives

$$
d_X(r_A,r_B)\le 6+\log_2(N+3).
\tag{2}
$$

For equal classes the diameter observation suffices. In particular a loop-graph edge costs bounded ray distance. Thus $\tau_X(g)>0$ implies positive stable length on the loop graph, by comparing $r_A$ to $g^j r_A$ along a loop-graph path. No assertion of hyperbolicity of the short-ray graph for general $X$ is required.

## 3. A crossing criterion for lifts

Let $\pi:\mathbb H^2\to S$ be a hyperbolic universal cover, with deck group $\Gamma$. In this section $T$ is a homeomorphism of the compact sphere preserving $S$. Assume we have $m$ distinct lifts $G_i$ of $T|_S$ extending homeomorphically to the closed disk. Write $C$ for its ideal circle. Every lift normalizes $\Gamma$.

For a proper nondegenerate closed interval $I$ on $C$ write $W(I)$ for the geodesic joining its ends and $D(I)$ for the closed half-plane facing $I$, including $I$ in the compactified disk. A pair $P$ consists of two disjoint such intervals with four distinct ends. Its two walls are the geodesics $W(I)$, separated by a positive hyperbolic distance. The dual pair $P^*$ consists of the closures of the two complementary intervals. The dual walls use the other two sides of the ideal quadrilateral.

We specify an order convention. A collection of pairs fits **in series inside** $P$ if their walls run in disjoint successive pairs between the two walls of $P$. More precisely, orient the list from the first outer wall to the second. Include both outer walls, and at every wall take the ideal interval facing the first end of the list. For outer intervals $I,J$, the first interval in this comparison is $I$ and the last is $C\setminus\operatorname{int}J$. These intervals must be strictly increasing by inclusion in interiors. For each listed pair its specified intervals face outwards, towards the two outer walls respectively. Thus the first of its two specified intervals is the one just used, and at the second wall one uses its closed complement instead. The order of the two components within a pair may be interchanged. We call the closed region between two walls of a pair its band. It is the intersection in the open disk of the two half-planes facing inwards. These tests involve only cyclic order, so they are preserved when all ideal data are moved by a circle homeomorphism and the walls redrawn.

**Crossing criterion.** Put $H=(H_0,H_1)$ and $V=H^*$. Suppose

1. Each $G_i$ maps the two $H$ intervals strictly inside the two $H$ intervals, up to permutation. Equivalently $G_i^{-1}$ does so for $V$.
2. The $m$ pairs $G_i^{-1}H$ fit in series inside $H$. The $m$ pairs $G_i V$ fit in series inside $V$, possibly in a different order.

If $m\ge6$, then $h_{\rm top}(T)\ge\log(m-4)$. In fact this bound holds on a compact invariant subset of $S$.

### 3.1. Gaps between successive depths

Drop the first and last indices in each of the two orders, leaving a set $E$ of at least $m-4$ indices. Use only these indices for itineraries. Retain the full lists as geometric witnesses.

Consider a component $I$ of $H$ and the component $J$ containing $G_i I$ for $i\in E$. Between $W(G_i I)$ and $W(J)$ there is a full deck translate of the pair of $H$ walls, with strictly separated endpoints. Indeed, before applying $G_i$ choose one of the other pairs $G_j^{-1}H$ between the outer wall $W(I)$ and the corresponding wall of $G_i^{-1}H$. Then $G_iG_j^{-1}\in\Gamma$. In this paragraph images of walls always mean walls redrawn from their ideal ends.

Under any further letter $G_k$, a copy of the $H$ walls separated out this way yields at least $m$ copies in series between the images of those walls. For the original pair these are $G_kG_j^{-1}H$ for all $j$, by condition 2. For a deck translate use normalization by $G_k$. The copies coming from distinct successive pairs are still in series by cyclic order. The identical statement holds for $V$ using inverse letters.

For a bi-infinite word of indices in $E$, write $G_t$ for its letter acting from time $t$ to $t+1$. At time $t$ take the horizontal pair of depth $d$ to be

$$
H_t^d=G_{t-1}\cdots G_{t-d}H,\qquad H_t^0=H.
$$

Each component lies strictly inside its parent at depth $d-1$, found by deleting the oldest letter and matching components by containment. In the gap between the two corresponding walls there are at least $m^{d-1}$ copies in series as above. Define $V_t^d=G_t^{-1}\cdots G_{t+d-1}^{-1}V$ in the other time direction. The same conclusion holds there.

### 3.2. Turning ideal inclusions into actual ones

For all sufficiently large fixed $d$, uniformly over all words and times, the **actual** map $G_t$ sends each closed half-plane of $H_t^d$ into the relative interior in the closed disk of the corresponding half-plane of $H_{t+1}^d$. The inverse statement holds for $V$.

Here is the proof, including the uniformity. Let $A\subset\operatorname{int} B$ be a depth $d$ interval and its parent. The target interval is $G_t B$. In the intervening series of copies pick a middle copy and normalize it to $H$ by a deck transformation $\delta$. Then $D(\delta A)$ and the closed opposite half-plane to $D(\delta B)$ lie on opposite outer sides of the fixed pair. Each escapes every compact subset of the open disk as $d\to\infty$. Indeed a path from a fixed point between the middle walls to either set in the open disk must traverse a number tending to infinity of disjoint bands, each costing at least the distance between the fixed pair of walls. Passing to subsequences, the two closed half-planes therefore shrink to two distinct ideal points. To see the shrinking, a half-plane missing growing balls about the center occupies a vanishing angular interval in the disk model.

Normalize the target by $G_t\delta G_t^{-1}$, a deck transformation. The map in the two normalized coordinates is still $G_t$, which may be fixed along a subsequence since there are only finitely many letters. By continuity on the closed disk the actual image of the first shrinking set tends to one ideal point. The redrawn opposite half-plane of the target tends to the other point's image, by convergence of its ideal interval. These limits differ. This rules out any sequence of failures with unbounded $d$. Apply the argument also to the inverse alphabet and fix a common $d\ge1$.

### 3.3. Compact orbits and multiplicity

At time $t$ keep the closed region left by deleting the relative interiors of the four depth $d$ half-planes from the compactified disk. The four ideal intervals are pairwise disjoint, being strictly inside the respective original intervals. On a finite time range start with an arc joining the two horizontal walls while avoiding the vertical half-planes, in the open disk. Such an arc exists, for example across the convex region between the walls. Its image joins the interiors of the two next horizontal half-planes and avoids the vertical half-planes by the inverse inclusions. Take a subarc crossing between the new horizontal walls, by last exit and first entry. Repeating and pulling back gives an orbit in the retained regions throughout that range.

Any such orbit at times at least $d+1$ steps from both ends lies in a **single compact subset $K$ of the open disk**. In the closed disk consider the closed constraints from $d+1$ steps on either side of the given time. They have only finitely many possible lists, depending on a bounded word. No point on $C$ satisfies them. A point in an original horizontal interval enters the interior of a depth $d$ horizontal interval after $d+1$ steps, by strictness of the first step. The dual assertion holds backwards, and the original four intervals cover $C$. This proves compactness. By taking longer ranges and a diagonal limit, every bi-infinite word has an entire orbit in $K$. Projecting the set of all these orbits at time zero gives a compact $T$-invariant subset of $S$, by closedness of the orbit conditions in the compact product of word space and $K^{\mathbb Z}$.

Different words of a given length have distinct products as lifts. Indeed the pullbacks of $H$ under these products lie in successive disjoint bands at the first letter where the words differ, after undoing the common prefix. Each further pullback refines within its parent band, by condition 2. Thus even the pulled-back wall pairs differ.

For clarity, projected orbit segments of length $l+1$ corresponding to the $|E|^l$ words of length $l$ have bounded multiplicity at a sufficiently small dynamical scale, independently of $l$. Fix a reference orbit $x_t\in K$ with letters $G_t$ and compare an orbit $y_t\in K$ with letters $G'_t$ whose projections stay close at $0\le t\le l$. There are unique deck transformations $\delta_t$ with $\delta_t x_t$ close to $y_t$, all in a fixed finite set. Indeed compactness and proper discontinuity give a positive uniform separation between distinct lifts of the same point over $\pi K$ in hyperbolic distance, and only finitely many deck translates of $K$ meet its closed unit neighborhood. By compactness and local covering charts the lift errors can be made arbitrarily small by taking the spherical scale sufficiently small. Uniform continuity of the finitely many letters on that neighborhood then forces

$$
\delta_{t+1} G_t=G'_t\delta_t.
$$

Both sides at $x_t$ are lifts of the same point close to $y_{t+1}$, hence agree, and agreement at one point determines a lift. Therefore the second product is determined by the first and the two end corrections. There are only boundedly many choices. More explicitly, if there are $B$ available corrections, a ball of the chosen scale around any sampled segment accounts for at most $B^2$ words. Greedy selection gives at least $|E|^l/B^2$ separated segments, and hence entropy at least $\log |E|$, proving the criterion.

## 4. Two ordered families from a loxodromic action

Assume $|X|\ge4$ and $\tau_X(g)>0$. The surface $S$ has isolated puncture $p$ and is of infinite type or has Euler characteristic below $-2$, as required in BW §2.2. The ends correspond to the deleted points. One way to see the planar assertion is to use that a compact totally disconnected set has arbitrarily fine finite clopen partitions and does not separate a disk in which it lies. Equivalently one can exhaust the complement by deleting successively finer disjoint disk neighborhoods of the marks. For this construction cover each small clopen piece by finitely many small round open disks with closures separated from the other pieces. Use general position for the circles, fill bounded holes in each connected union and keep maximal filled disks. Each lies in the convex hull of the corresponding small neighborhood. Repeat inside the preceding disks. These neighborhoods give the claimed ends.

Use the complete first-kind metric and conical cover of BW Theorem 3.0.1 and §§4–5, marking $p$. Here the loop graph has the isotopy classes of the essential based loops of §2 as vertices and disjointness away from $p$ as adjacency. Write $o$ for one lift of $p$ on $C$. The orbit $\Gamma o$ is dense, as in BW Lemma 5.5.1. The boundary action used below is also the continuous extension of actual lifts. Here is a verification. Each lift permutes the lifts of the marked cusp, carrying any approach down nested cusp horoballs to the corresponding cusp. This follows by mapping sufficiently small punctured neighborhoods into one another, also for the inverse. Thus the permutation preserves circular order, by applying the lift to a finite geodesic star from an interior point to distinct cusps. Each tip runs down cusp horoballs. Extend the order map on the dense set to $C$. To check continuity at any ideal point, bracket its proposed image by cusp points arbitrarily closely. The inverse image of the chord joining these points is a proper line landing at the corresponding two cusps. Near the original point one is on the correct side of this line, as witnessed by another cusp in the bracketing interval. The image is trapped in the corresponding small half-plane. This proves continuity and works also for the inverse.

By §2 the loop-graph action is loxodromic. Indeed positive stable length gives a linear lower bound on distances in an orbit, the triangle inequality gives a linear upper bound, and the graph is hyperbolic by BW Theorem 5.4.1. By BW Theorem 7.1.1, after passing to a power the conical action has alternating attracting and repelling fixed points, the two finite cliques of high-filling rays. Denote the resulting sphere map by $h$, its ray length by $\tau>0$ and a cusp-fixing lift by $F$. Choose the lift fixing a chosen lift of an attracting endpoint. In the linear order on $C\setminus\{o\}$, $F$ commutes with the generating parabolic and fixes every lift of every conical fixed point, by monotonicity in a fundamental interval. Take four consecutive points

$$
 b_- < a < b < a_+ ,
$$

where $a,a_+$ attract and $b_-,b$ repel. This also works with one point of each type on the quotient circle. No cusp lift other than $o$ is periodic for $F$, since conical fixed points are long rays and an increasing line map has no nonfixed periodic point.

Let $U=(o,a)$ and $V'=(o,b)$ denote oriented geodesics and $u,v$ their projected rays. They cross on the surface since they belong to different high-filling cliques (BW Lemma 5.6.5). Lifts in each one family are mutually disjoint in the open disk. A crossing $x$ is encoded by the unique deck map $T_x$ such that $T_x U$ crosses $V'$ there, in the lift on $V'$. Put $S_x=T_x^{-1}$, so $S_x V'$ crosses $U$ in the other normalization. Distinct crossings give distinct maps. The geodesics are simple, and their initial cusp ends distinguish their oriented lifts.

Let $P$ permute crossings by $T_{Px}=F T_x F^{-1}$. Here and throughout, only endpoints are moved when defining new geodesics. Linking of endpoint pairs guarantees the crossing. The permutation preserves the order along each of $u,v$ because crossing lifts of the other family are disjoint and their order is read on the circle.

The endpoints of $T_xU$ bracket $b$ strictly and lie in $[a,a_+]$, by disjointness from the attracting arms at $o$. Those of $S_xV'$ bracket $a$ strictly and lie in $[b_-,b]$. The outer bounds are strict too. In fact the cusp endpoint cannot equal a long-ray endpoint. If the other endpoint $T_x a$ equals $a$ or $a_+$, then $T_{Px}a=T_x a$, while $T_{Px}o\ne T_xo$ since that cusp moves. Hence $a$ has nontrivial deck stabilizer. Such a stabilizer is cyclic, by discreteness and torsion-freeness of the Fuchsian group (in half-plane coordinates fixing infinity, translations and nontrivial dilations cannot coexist by conjugation, and two dilations with different centers give a translation by commutation). It is normalized by $F$, so $F^2$ centralizes its generator $D$. This would fix the cusp $Do\ne o$, impossible. Here $D$ cannot fix $o$ since its stabilizer is parabolic. The argument for $S_x b$ is identical.

Consequently $Px$ is later along $u$ and earlier along $v$. Indeed the endpoints of $F S_x V'$ move in towards $a$, whereas the endpoints of $F T_x U$ move out towards $a,a_+$. Nested separating chords give exactly these orders. Moreover

$$
\begin{aligned}
\partial(T_{P^j x} U)&\longrightarrow\{a,a_+\},\\
\partial(S_{P^{-j}x} V')&\longrightarrow\{b_-,b\}
\end{aligned}
\qquad (j\to+\infty).
\tag{3}
$$

In the opposite directions the two ends coalesce at $b$ and $a$, respectively. The first limit in (3) is uniform over crossings earlier on $v$ than $P^j x$, in the sense that their endpoints are squeezed between those of the indicated chord and $a,a_+$. The second has the corresponding property for earlier crossings on $u$.

### 4.1. Many crossings of two prefixes

Write $u[x]$ and $v[x]$ for the prefixes through $x$ starting at the puncture. Any two finite prefixes have finitely many crossings. In fact a sufficiently deep cusp is met by each simple geodesic only in its initial arm. In coordinates with cusp translation $z\mapsto z+1$, any semicircle lift of diameter greater than one crosses its translate, so cannot be a lift of a simple ray. Thus crossings stay out of a fixed deep cusp and compact geodesic segments suffice.

Choose a crossing $x$ with no other crossing preceding it on both rays. Such a minimal element exists by restricting both prefixes at any given crossing and taking a minimal point of the resulting nonempty finite partially ordered set. Then $u[x]\cup v[x]$ is a simple loop. It is essential since the two lifted cusp ends are distinct. The same is true for $x_j=P^j x$ by order preservation. Write $\lambda_j=u[x_j]\cup v[x_j]$. These represent $h^j\lambda_0$ because the ideal cusp pair of the lifted broken arc is carried to the new cusp pair. Explicitly a lift has cusp ends $o,S_{x_j}o$, and $S_{x_j}=F^j S_x F^{-j}$. We use the usual classification of simple based loops by the geodesic with their lifted ends (BW §5.1.1, Appendix A for infinite type). For two ends at the isolated cusp this also follows by truncating both ends in horoballs. Paths with the same lifted ends give homotopic arcs with ends free on the truncation circle, since the truncated universal cover is simply connected and the two boundary lifts are specified. The homotopy has compact image and the ordinary bigon criterion in a compact subsurface gives isotopy.

Fix any positive integer $k$ and take $n>2k$. Let

$$
 Q_n=u[x_{n-k}]\cap v[x_k]
$$

count only interior surface points, including the prefix tips when present. The two loops $\lambda_{n-k}$ and $\lambda_k$ have representatives with at most $|Q_n|+O(1)$ crossings. To check this, their common parts are precisely the shorter $u$ prefix and the shorter $v$ prefix, apart from isolated transverse intersections. Each common prefix is free of other intersections in its interior by simplicity of the two loops. Separate those prefixes by parallel copies in thin strips, with the ends free at the cusp. In disjoint small disks around the two branching points join the resulting strands by chords, at most one crossing per disk. Outside these strips and disks all crossings come from the longer prefixes in $Q_n$. All perturbations can be chosen separately for each finite pair.

Choose any ray missing $\lambda_0$ and transport it by the indicated powers. By (2) and the stable-length lower bound on displacement,

$$
 (n-2k)\tau\le 6+\log_2(|Q_n|+O(1)).
\tag{4}
$$

For $q\in Q_n$ let $r=P^{-n}q$. Then $q$ is at or before $x_k$ on $v$ and $r$ is at or before $x_{-k}$ on $u$. The lifts that we will use are

$$
 G_q=T_q F^n=F^n T_r .
\tag{5}
$$

## 5. Selecting the ordered lifts

Choose $H_0$ to be the closed interval between the ends of $S_xV'$ containing $a$ and lying in $(b_-,b)$. Take $H_1$ a small closed interval about $a_+$ strictly inside its attraction interval. Set $H=(H_0,H_1)$ and $V=H^*$. Thus $b_-,b$ are in the interiors of different components of $V$. Orientations of individual pairs will be immaterial.

### 5.1. Strict inclusions

We prove that for a sufficiently large fixed $k$ and all sufficiently large $n$, all but boundedly many $q\in Q_n$ map $H_0,H_1$ strictly into different components of $H$.

First prepare two fixed auxiliary lifts of $v$, one with both ends strictly inside $H_0$ straddling $a$, and one with both ends strictly inside $H_1$ straddling $a_+$. For the first use $S_{x_j}V'$ for large $j$. For the second, the ray from $o$ to $a_+$ crosses some lift of $v$ since the cliques differ. The ends of that lift lie strictly between the neighboring repellers by the same stabilizer argument as in §4. Apply a large positive power on the boundary. This gives the second lift.

Each auxiliary chord crosses the geodesic $(a,a_+)$ transversely. By (3), for large enough $k$ both cross every $T_q U$ under consideration. Their crossings lie at uniformly bounded distance along $T_q U$ from the crossing with $V'$, because the limiting intersections are interior and transverse. The two ends $T_q a,T_q o$ lie strictly inside different $H$ intervals, even inside fixed smaller neighborhoods of $a,a_+$. Increase $k$ if necessary so also the ends of $S_rV'$ lie in fixed small neighborhoods of $b_-,b$ interior to different $V$ intervals, using (3). Fix $k$ from now on.

The image interval $G_q H_0$ is bounded by the ends of $T_q S_{x_n} V'$ and contains $T_q a$. This chord meets $T_q U$ at the point corresponding to $x_n$, later than $q$. Discard crossings within a fixed distance of $x_n$ along $u$, large enough to put this meeting beyond the auxiliary crossing toward $T_q a$. The two chords are lifts of the same simple ray $v$ and hence disjoint. The image chord is therefore on the far side of that auxiliary chord. Its closed interval facing $T_q a$ lies in the auxiliary closed interval, strictly inside the required $H$ component. This controls a whole interval, including its ends.

For $H_1$ we give a compactness argument. Along any sequence with $n\to\infty$ and $q$ escaping along $u$, the transformations $T_q$ collapse compact subsets of $C\setminus\{a\}$ towards $T_q o$ in the precise sense that $\operatorname{diam} T_q(B\cup\{o\})\to 0$ for any compact $B\subset C\setminus\{a\}$ in a fixed circle metric. Indeed they take a point tending to $a$ on $U$ to a point in a fixed compact portion of $V'$ (the prefix on $v$ cut off at the deep cusp). This is the elementary convergence property of disk isometries. In disk coordinates their inverse images of zero tend to $a$, and the formula $e^{i\theta}(z-w)/(1-\bar w z)$ with $w\to a$ gives the assertion directly. Since $F^n H_1$ converges uniformly to $a_+$, the whole interval $G_q H_1$ lies strictly inside the component containing $T_q o$ after excluding a bounded initial length along $u$ measured from its exit from the deep cusp, and taking $n$ large. Otherwise failures with both parameters tending to infinity would contradict this convergence.

The exclusions cost only boundedly many crossings. On $u$ the hits of the fixed truncated $v[x_k]$ have a positive minimum spacing. This follows from compactness of that embedded geodesic segment and evenly covered convex charts in which it is a single arc, extending it slightly at the ends. A short geodesic cannot cross that arc twice in such a chart. This argument also gives a uniform minimum spacing along $v$ for the points $r$ hitting the fixed $u[x_{-k}]$.

### 5.2. The two orders

The walls of $T_q^{-1}H$ cross $U$ within uniformly bounded distance of $q$ on $U$ and at angles bounded away from zero and $\pi$. Indeed, after applying $T_q$ this asserts the transverse crossings of the fixed $H$ walls by lines close to $(a,a_+)$, measured from their meeting with $V'$. Similarly the walls of $S_r^{-1}V$ cross $V'$ within uniformly bounded distance of $r$ at uniformly transverse angles, by the closeness of $S_r V'$ to $(b_-,b)$. The intervals in each pair face the respective ends of the line crossed.

For lines crossing a common axis at such angles, sufficiently large separation along the axis orders the walls strictly, including their ideal ends. In the upper half-plane with axis $(0,\infty)$ a wall meeting at height $y$ has one positive and one negative endpoint, both absolute values between $cy$ and $y/c$ for a uniform $c>0$, by scaling to height one. Thus a large enough ratio of heights gives strict nesting. Choose a separation threshold accounting also for both bounded offsets above. Greedily keep crossings while deleting every other one too close in either of the two orders, measured on $u$ for $q$ and on $v$ for $r$. The two minimum spacings and injectivity of $P^{-n}$ bound deletions per choice by a constant independent of $n$.

The retained pairs $T_q^{-1} H$ now run in series along $U$, and $S_r^{-1}V$ along $V'$. By (5),

$$
 G_q^{-1}H=F^{-n}T_q^{-1}H,\qquad G_q V=F^n S_r^{-1}V.
$$

The common boundary maps preserve the two orders of walls. In each list the pairs lie strictly between the required outer walls by §5.1, with the following side check. The component of $G_q^{-1}H$ facing $a$ contains $H_0$ in its interior, so the component facing $o$ contains $H_1$. Likewise the component of $G_qV$ facing $b$ contains the original $V$ interval about $b$, and the component facing $o$ contains the other one. Here $F$ fixes the ends of both axes. This check uses only containment of the outer intervals, without requiring $U$ to cross both outer walls. Thus the crossing criterion applies with $m_n\ge c_1 |Q_n|-c_2$ for constants $c_1>0,c_2$ independent of $n$. Equations (4) and (5) give

$$
 h_{\rm top}(h)
 \ \ge\ \liminf_{n\to\infty}\frac{\log(m_n-4)}n
 \ \ge\ \tau\log 2 .
$$

The compact sets supplied for $h^n$ can depend on $n$. Their finite unions of iterates are compact invariant sets for $h$, and similarly for the original map. No uniform compact core as $n$ grows is assumed.

## 6. Low complexity and conclusion

For two points of $X$ the orientation-preserving mapping class group of the three-marked sphere is finite (Farb–Margalit, Proposition 2.3). For three points use the four-marked sphere $T^2/(z\sim -z)$ with the origin over $p$. By Farb–Margalit, §2.2.5, Proposition 2.7 and its proof, the given orientation-preserving map lifts to a torus homeomorphism $L$, and the induced integral matrix $A$ on homology, up to sign, determines the class fixing $p$. Indeed the four-element kernel acts freely on the four marks by half-period translations. Thus the linear $A$ descends to the same class.

For a primitive integral vector $w$, the segment from $0$ to $w/2$ projects to a ray. The ray for $A^j w$ represents its image class. If the two directions differ, their entire torus circles intersect in $|\det(w,A^j w)|$ points, giving at most that many interior crossings downstairs. Parallel directions represent the same ray. Equation (1) and the elementary matrix growth formula give $\tau_X(g)\log 2\le\log\rho(A)$.

Here are details for the entropy comparison. Lift $L$ to the plane and iterate a unit coordinate segment with vector $e$. The endpoints after $j$ steps differ by $A^j e$. Points initially close in a small fixed subsegment whose projected torus orbits remain sufficiently close through time $j$ have lifts remaining within $1/4$ throughout. Indeed by periodicity and uniform continuity choose $\epsilon<1/4$ so a lift error below $\epsilon$ gives next error below $1/2$, where projected error below $\epsilon$ forces lift error below $\epsilon$. Cover the segment by a bounded number of pieces shorter than $\epsilon$, and use a maximal separated set on the torus at scale $\epsilon/3$ through time $j$. Within each piece, points in the same dynamical ball have final lift diameter at most $1/4$. Projecting the connected image segment onto its endpoint direction proves that the separated cardinality is at least a constant times $\|A^j e\|$. Taking both coordinate directions gives $h_{\rm top}(L)\ge\log\rho(A)$.

The quotient has the same entropy. For a finite open cover upstairs and block length $b$, each fiber is covered by at most two members of the $b$-fold dynamical join. By compactness the same members cover the preimage of a neighborhood downstairs. Take a finite cover by these neighborhoods. A minimum subcover of the join over $l$ blocks downstairs for the $b$th power lifts to a cover costing at most $2^l$ times its cardinality in members of the original $bl$-fold join. After taking growth rates the excess is at most $(\log 2)/b$. Let $b$ grow and use the factor inequality in the other direction.

Finally zero ray length needs only nonnegativity of entropy. Undoing all powers proves the theorem for both orientations. The argument gives the specific universal constant $\log 2$ without claiming optimality.

## References and dependencies

- D. Calegari, [K3, Problem 2.43(c), pp. 121–123](https://math.berkeley.edu/sites/default/files/surv-295-ruberman-watermarked-author-pdf.pdf#page=121), and [Physics Commons PC-4451](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4451) for the question.
- J. Bavard, D. Calegari and A. Walker, [Entropy and Translation Length in the Ray Graph, v1](https://arxiv.org/pdf/2609.17879v1), §§1–3 and 6.2. We use the divide-by-two estimate. Their Theorems A and B and the suggested route via high-filling rays provide context.
- J. Bavard and A. Walker, [Two simultaneous actions of big mapping class groups, v1](https://arxiv.org/pdf/1806.10272v1), §§2–5, Theorem 7.1.1 and Appendix A. The conical action and the structure of the two cliques are the main external input.
- B. Farb and D. Margalit, [A Primer on Mapping Class Groups](https://euclid.nmu.edu/~joshthom/teaching/ma589/farbmarg.pdf), Propositions 2.3 and 2.7 for the two small spheres.
