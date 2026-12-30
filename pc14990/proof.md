# Two inverse branches and unbounded sets of escaping boundary points

## 1. Results

Let $f$ be transcendental entire, let $U$ be a periodic Baker domain of period $p$, and put $F=f^p$. Boundaries without a hat are taken in the finite plane. Write $I(f)$ for the set of finite points whose full forward orbits tend to infinity in modulus. For an entire map $G$, write $S(G)$ for the closed set of finite singular values of its inverse, equivalently the complement of the open set over which $G$ is a covering locally in the base.

**Theorem 1.** Suppose $F:U\to U$ is doubly parabolic (zero limiting hyperbolic step), of **arbitrary degree**. If $F$ commutes with a nonzero translation $T$ and $S(F)$ lies in finitely many translation classes $\{T^k a:k\in\mathbb Z\}$, then $\partial U\cap I(f)$ contains uncountably many pairwise disjoint unbounded connected sets. In fact the sets produced here consist of points inaccessible from $U$.

In particular, if $f$ itself commutes with $T$ and $S(f)$ lies in finitely many such classes, the conclusion holds for every doubly parabolic Baker domain of $f$, of any period. Indeed the finite-union argument in Section 5 applied to $f^p$ verifies the hypotheses for $F$.

There is also a criterion without symmetry. For the following finite-degree criterion, use a conformal map $\phi: \mathbb H\to U$ with the Denjoy–Wolff point of $h=\phi^{-1}F\phi$ at infinity. Here $\mathbb H$ is the upper half-plane. In this finite-degree model $h$ extends rationally. A level $r$ interval ($r\ge1$) is a component of $\mathbb R\setminus (h^r)^{-1}(\infty)$. For a bounded such interval $J=(a,b)$ and $\delta>0$, take

$$
E(J,\delta)=\{x+iy:a<x<b,\ 0<y<\delta\}.
$$

The two vertical sides and top, excluding the two real endpoints, map under $\phi$ to a proper simple curve in $U$ going to infinity at both ends. Denote by $W(J,\delta)$ the side of this curve containing $\phi(E(J,\delta))$. Section 3 proves these assertions.

**Theorem 2.** Suppose $F:U\to U$ is doubly parabolic and proper of finite degree $d$ (necessarily $d\ge 2$). Each of the following suffices for the same conclusion.

1. For some $m\ge2$, a bounded level $m-1$ interval $J$ and some $\delta>0$ satisfy $W(J,\delta)\cap S(F^m)=\varnothing$.
2. For some fixed $W_0=W(J_0,\delta_0)$ at level $r$, one has
   $$
   \#(S(F^m)\cap W_0)<d^{m-1-r}
   $$
   for at least one $m\ge r+1$.

In particular, a counterexample of this finite degree and type would force at least $d^{m-1-r}$ distinct singular values of $F^m$ in **every** such fixed $W_0$, for **every** $m\ge r+1$. Infinite counts are allowed. This counts singular values of one iterate and takes no closure over all iteration times.

For infinite degree we give a separate local criterion in Section 4 using $S(F^3)$ and a horizontal strip. Both the finite and infinite degree arguments apply even if other sectors meet the postsingular set.

**Corollary 3.** For any nonconstant complex polynomial $P$ with $P(0)=0$, consider

$$
f(z)=z+P(e^{-z}).
$$

Each lift under $z\mapsto e^{-z}$ of an immediate parabolic basin at $0$ of $w\mapsto w\exp(-P(w))$ is an invariant Baker domain satisfying the conclusion of Theorem 1. No assumption on the other critical orbits is required. For $P(w)=c w(1-w)^2$, $c>0$, one such domain has a finite parabolic fixed point in its boundary. In particular the strong postsingular separation used in [JF, Theorem D] fails there.

The general existence question, including finite degree without a sufficient condition above, is left open. All references in brackets are listed in the [source notes](README.md#sources-and-comparison).

## 2. A pair of inverse branches

The following lemma does not require finite degree. Assume $U$ is as above, $G=F^m$, and $W$ is one side of a proper simple curve in $U$ tending to infinity at both ends. Suppose $W\cap\partial U\ne\varnothing$, $W\cap U$ is nonempty and connected, and two distinct holomorphic inverse branches $H_0,H_1$ of $G$ on $W$ satisfy

$$
H_i(W\cap U)\subset W\cap U.
\tag{1}
$$

**Lemma 4.** Under these hypotheses $\partial U\cap W\cap I(f)$ contains uncountably many pairwise disjoint unbounded connected sets.

First $H_i(W)\subset W$. Indeed, an image meeting the dividing curve would have a point $H_i(y)\in U$ there, hence $y=G(H_i(y))\in U$. This contradicts (1). Connectedness now proves the inclusion. The two images are disjoint, since an intersection would give coincidence of the inverse germs and then equality on $W$. Also $H_i(W\cap\partial U)\subset W\cap\partial U$, by approximation from $W\cap U$ and the inclusion $G(U)\subset U$.

### A finite limit for almost every sequence

For a finite binary word $v=i_1\ldots i_n$ put $H_v=H_{i_1}\circ\cdots\circ H_{i_n}$, with the identity for the empty word. Images $H_v(W)$ at a fixed length are pairwise disjoint by injectivity. We give details of how to prevent loss of the entire construction at infinity.

Choose a closed disk $\overline D(a,R)$, $R>0$, on the opposite open side of the curve. On the simply connected $W$ choose a holomorphic logarithm
$L(z)=\log((z-a)/R)$, taking values in the right half-plane. Taking the disk a little smaller ensures $|z-a|\ge 2R$ on $W$. For the density $\rho(z)=1/(|z-a|\log(|z-a|/R))$ put

$$
A_v=\int_{H_v(W)}\rho^2\,dA
=\int_W\frac{|(L\circ H_v)'|^2}{(\operatorname{Re}(L\circ H_v))^2}\,dA.
$$

By polar integration and disjointness,
$\sum_{|v|=n}A_v\le 2\pi/\log 2$.
This is finite area in a metric in which infinity is infinitely far away.

Here is the needed local estimate. For any holomorphic $B:W\to\{\operatorname{Re} z>0\}$ with energy $A=\int_W |B'|^2/(\operatorname{Re}B)^2\,dA$, and $D(z,2s)\subset W$, Harnack gives $\operatorname{Re}B\le3\operatorname{Re}B(z)$ on $D(z,s)$. The area mean inequality for $|B'|^2$ therefore gives

$$
\frac{|B'(z)|}{\operatorname{Re}B(z)}
\le \frac{3}{\sqrt{\pi}\,s}\sqrt A .
$$

Fix $u\in W\cap U$. Integrating along compact paths from $u$ to $H_i(u)$ shows that the right half-plane hyperbolic distance between $L(H_v(u))$ and $L(H_{vi}(u))$ is at most $C\sqrt{A_v}$, uniformly in $v,i$. The same estimate holds between $L(H_v(u))$ and $L(H_v(y))$ uniformly for $y$ in any given compact subset of $W$, with a constant depending on that subset. Indeed one can cover it by finitely many small closed disks in $W$ and join their centers to $u$ by fixed polygonal paths.

Give the symbols independent fair probabilities and denote the prefix of length $n$ by $v_n$. Then

$$
\mathbb E\sqrt{A_{v_n}}\le\sqrt{2^{-n}\sum_{|v|=n} A_v}
\le (2\pi/\log 2)^{1/2}2^{-n/2}.
$$

The sum of these expectations is finite. Hence almost surely $\sum_n\sqrt{A_{v_n}}<\infty$. Completeness of the half-plane metric gives a limit there for $L(H_{v_n}(u))$, and the compact-set estimate gives the same limit locally uniformly on $W$. Exponentiating yields
$H_{v_n}\to x$ locally uniformly on $W$ for a **finite** constant $x$ depending on the sequence.

### The connected sets and the forward orbits

In the sphere put $K=(W\cap\partial U)\cup\{\infty\}$. This is a continuum. Indeed the spherical boundary of the simply connected unbounded $U$ is connected and contains infinity. One can also see connectedness from the nested closures in the sphere of the images under a disk Riemann map of annuli $r<|z|<1$ as $r\uparrow1$. The dividing curve has no finite point on $\partial U$, so $W\cap\partial U$ is relatively open and closed in $\partial U$. Any separation of $K$ would give a nonempty compact relatively clopen piece away from infinity in the spherical boundary, a contradiction.

Each $H_i$ extends continuously to $K$ by sending infinity to infinity. A bounded subsequence of preimages of values tending to infinity would contradict continuity of the entire $G$ at a finite limit point. Thus $H_i(K)\subset K$. For each sequence with the finite limit above,

$$
K_*=\bigcap_{n\ge1} H_{v_n}(K)
$$

is a nested intersection of compact connected sets. It contains infinity and $x$, the latter by applying $H_{v_n}$ to any fixed finite point of $K$. In particular $x\in\partial U\cap W$. It is accessible from $U$ by concatenating the images under $H_{v_n}$ of two fixed paths in $W\cap U$ from $u$ to $H_i(u)$, choosing the next symbol each time. The path tails converge to $x$ by locally uniform convergence.

For $z\in K_*\setminus\{\infty\}$ we have $G^n(z)\in K\setminus\{\infty\}$ and $z=H_{v_n}(G^n(z))$. If a subsequence of $G^n(z)$ were bounded, a further subsequence would lie in a compact subset of $W$, since $K$ is closed in the sphere with all finite points in $W$. Local uniform convergence would force $z=x$. Thus every $z\in K_*\setminus\{x,\infty\}$ escapes under $G$. It also escapes under $f$. Otherwise a subsequence of the full orbit would stay in a compact disk, and applying at most $pm-1$ further iterates to reach multiples of $pm$ would put a subsequence of the $G$-orbit in a finite union of compact images.

For clarity, there is an unbounded connected set of these finite points. Take $R_1>|x|$ and the component $C$ of infinity in $K_*\cap\{|z|\ge R_1\}$, including infinity. By boundary bumping, $C$ meets the circle $|z|=R_1$. Every component of $C\setminus\{\infty\}$ has infinity in its closure by the same principle. Here the closed-set version follows because a component of a proper closed subset of a continuum, if disjoint from its relative boundary, could be enclosed in a relatively clopen subset away from the boundary, separating the continuum. This uses the elementary compact Hausdorff fact that components are intersections of clopen neighborhoods. For the punctured version one can apply the closed-set version to $C\cap\{|z|\le N\}$ at a fixed finite point for arbitrarily large $N$.

Different sequences give disjoint finite parts by the first differing symbol. A set of sequences of probability one is uncountable since every singleton has probability zero. This proves Lemma 4.

## 3. From finite degree to two branches

A periodic Fatou component of a transcendental entire function is simply connected. As usual $U$ is an invariant Fatou component for the return map $F$. The disk model of the proper map is a finite Blaschke product. Degree one would give an automorphism and constant positive hyperbolic step, since an interior fixed point is impossible. See [BFJK, Section 2, Theorems 2.9 and 2.11] for the classification and [JF, Section 3] for the Riemann map setup.

### Real intervals and accesses

In half-plane coordinates $h$ is rational, preserving the real circle as an unbranched covering. The triply fixed Denjoy–Wolff point of the doubly parabolic model gives $h(z)=z+O(1/z)$ at infinity. Its other poles are simple and real, with negative residues because $h(\mathbb H)\subset\mathbb H$. Hence for distinct real $b_j$ and $a_j>0$,

$$
h(z)=z+\sum_{j=1}^{d-1}\frac{a_j}{b_j-z},
\qquad
h'(t)=1+\sum_{j=1}^{d-1}\frac{a_j}{(b_j-t)^2}>1
$$

at each real nonpole $t$. The $d$ intervals separated by those poles each map increasingly onto $\mathbb R$. Induction gives exactly $d^r$ level $r$ intervals, of which $d^r-2$ are bounded for $r\ge1$. Each maps increasingly onto $\mathbb R$ by $h^r$, and splits into $d$ intervals at the next level up to the separating points.

We record why the endpoints indeed give accesses to infinity. Join $i$ to $h(i)$ by a path in $\mathbb H$ and concatenate its successive images under $h$. This path tends to infinity by Denjoy–Wolff and its image under $\phi$ tends to infinity by the Baker property. By [JF, Theorem 3.7] in disk coordinates, $\phi(iy)\to\infty$ as $y\to+\infty$. The limit holds nontangentially as well. Indeed the maps $z\mapsto\phi(yz)$ omit infinity and two fixed finite points outside $U$, so form a normal family. Any subsequential limit for $y\to\infty$ takes the value infinity at $i$ and must be identically infinity by Hurwitz applied to reciprocals after subtracting an omitted finite value. At a finite real endpoint $b$ where $h^r(b)=\infty$, the simple pole takes a vertical approach to a nontangential approach to infinity. Thus $F^r(\phi(b+iy))=\phi(h^r(b+iy))\to\infty$ as $y\downarrow0$. Entirety rules out any finite subsequential limit of $\phi(b+iy)$. This proves the assertion for the two sides of the rectangle.

The three sides map to a Jordan curve through infinity on the sphere, so each complementary side is simply connected. In $U$ the curve cuts off exactly the rectangle image on the indicated side,

$$
W(J,\delta)\cap U=\phi(E(J,\delta)).
\tag{2}
$$

Indeed the two pieces in $\mathbb H$ are connected and are on opposite local sides along the top edge. The sector contains finite points of $\partial U$ by the existence of finite angular limits almost everywhere on $J$ [JF, Theorem 3.4, and BFJK, Section 2]. Such limits cannot lie in $U$, and the finite dividing curve is in $U$.

Two disjoint open rectangles of this kind give disjoint open sectors. A sector meeting the finite frontier of the other would meet its interior in $U$ as well. Thus neither crosses the other's frontier, and (2) gives disjointness. Likewise a subrectangle gives a subsector, since the smaller sector cannot meet the larger sector's frontier in $U$ and meets its interior. These arguments allow shared vertical edges.

### Return branches

Suppose $J$ is a bounded level $m-1$ interval and a sector over it misses $S(G)$ for $G=F^m$. We may decrease its height. On each of the $d$ level $m$ subintervals of $J$, the inverse of the real map $h^m$ is defined on all of $\mathbb R$. Select two of these inverses $b_0^*,b_1^*$. Each takes the compact interval $\overline J$ strictly inside its own subinterval, has derivative strictly between zero and one there, and extends holomorphically to a neighborhood of $\overline J$ by local inversion and uniqueness.

By compactness, for sufficiently small common height $\delta$, both derivatives have modulus at most some $q<1$ and positive real part throughout the closed rectangle. The real parts of the images remain strictly in $J$. Integrating the real part of the derivative up each vertical segment gives
$0<\operatorname{Im} b_i^*(t+iy)\le qy$ for $y>0$. Thus each map sends $E=E(J,\delta)$ into $E$, and is $q$-Lipschitz on its closure by convexity.

Set $W=W(J,\delta)$. The two inverse branches $\phi b_i^*\phi^{-1}$ on $W\cap U$ extend to holomorphic inverse branches $H_i$ of $G$ on all of $W$, by the covering property off $S(G)$ and simple connectivity of $W$. They agree with the prescribed branches throughout $W\cap U$ by (2) and uniqueness. This verifies (1), so Lemma 4 applies.

### Accessibility

Here the only accessible finite point of each selected $K_*$ is $x$. In fact an access from $U$ to any finite $z\in K_*$ has a tail in $H_{v_n}(W)$ for each $n$, because $z$ lies in this open set. We have exactly

$$
H_{v_n}(W)\cap U=H_{v_n}(W\cap U)=
\phi\bigl(b_{i_1}^*\circ\cdots\circ b_{i_n}^*(E)\bigr).
$$

For the first equality apply $G^n$ to any point of the left side and use (1) for the other inclusion. The images of the closed rectangle under these compositions are nested compact sets of diameter at most $q^n\operatorname{diam}(\overline E)$, with a common point on the real axis. Thus the pullback of any such access lands at the same real point as the access to $x$ constructed in Lemma 4. By Lindelöf [JF, Theorem 3.7] the landing values agree. Consequently the connected escaping sets selected away from $x$ are inaccessible from $U$. This proves the first criterion of Theorem 2.

Finally a bounded interval $J_0$ of level $r$ contains $d^{m-1-r}$ intervals of level $m-1$ when $m\ge r+1$. Using heights at most $\delta_0$ gives that many pairwise disjoint open sectors in $W_0$. The second criterion leaves one free of $S(F^m)$ and proves Theorem 2.

## 4. Infinite degree and a horizontal strip

Here $U$ still has zero step. Suppose $F:U\to U$ is not a proper finite-degree map and that, in the half-plane normalization $\phi: \mathbb H\to U$ with the Denjoy–Wolff point of $h=\phi^{-1}F\phi$ at infinity,

$$
\phi(\{z:0<\operatorname{Im}z<\epsilon\})\cap S(F)=\varnothing
\tag{3}
$$

for some $\epsilon>0$. We do not require analytic continuation of $h$ at infinity. We prove that there are infinitely many pairwise disjoint candidate sectors for the **fixed** iterate $F^3$, and that any one missing $S(F^3)$ gives the conclusion of Theorem 1.

### Inverses over the strip

The map $h$ is inner in disk coordinates [JF, Section 3]. Over the strip in (3) it has full inverse branches. Indeed the image strip is simply connected and avoids $S(F)$, and any lifts starting in $U$ stay in $U$ since $F^{-1}(U)$ lies in the Fatou set. The strip meets the image of $h$ because an inner map has dense image in the disk. To spell out both this fact and the number of sheets, if some open disk had just finitely many inverse sheets (possibly none) over it, with no branching there, the inverse image of a smaller closed disk would be compact in the source disk. Postcompose the disk model with a disk automorphism taking the center to zero. The resulting inner map would have just finitely many zeros and be bounded away from zero near the circle. Dividing by the finite Blaschke product of its zeros gives a zero-free function bounded above and away from zero. Its log modulus is bounded harmonic with zero boundary values almost everywhere, hence zero. This would make the original map a finite Blaschke product or a unimodular constant, both excluded. Thus there are infinitely many distinct branches.

Each inverse branch $\beta$ extends across $\mathbb R$ as a map to the real circle. For a finite $t\in\mathbb R$, no cluster point of $\beta$ at $t$ is interior to $\mathbb H$, since $h\beta$ is the identity. Consequently after a Cayley map to the disk its modulus tends to one at every such $t$. Locally take the logarithm of this nonvanishing disk-valued function on a small upper half-disk. Its real part extends continuously as zero along the diameter, and odd harmonic reflection followed by a harmonic conjugate gives the analytic extension after exponentiating. The extension is locally conformal on the diameter, since in real boundary coordinates a leading power of order at least two would send part of the upper half-disk to the wrong side.

In fact $\beta(t)$ cannot equal infinity. Otherwise local inversion would extend $h$ analytically in spherical coordinates at infinity with value $t$, contradicting $h^n(i)\to\infty$ and $h^{n+1}(i)\to\infty$. Thus the extended branches map $\mathbb R$ increasingly onto pairwise disjoint real intervals. If two images met, local inversion would give the same continuation of $h$ there, hence the same input $t$ and the same inverse germ. At most two intervals are unbounded.

On these intervals $h'(t)>1$. To see this, the Denjoy–Wolff inequality gives $\operatorname{Im}h(z)\ge\operatorname{Im}z$. In disk coordinates it follows by applying Schwarz–Pick to a fixed point of evaluation and the orbit of zero, along indices where the orbit modulus does not decrease in the next step, then passing to the limit at the Denjoy–Wolff point. Equivalently the Poisson kernel there does not decrease. The harmonic difference in the half-plane is strictly positive inside, since equality would force a real translation, and vanishes along each regular interval. The boundary point lemma gives strictly positive inward normal derivative there. Thus $0<\beta'(t)<1$ for every finite real input.

### Candidate sectors for the third iterate

Fix one branch $\beta$ with bounded range $J=\beta(\mathbb R)$ on the real line. For the infinitely many other branches $\beta_j$ with bounded ranges, take the disjoint bounded intervals

$$
J_j=\beta(\beta_j(\mathbb R))\subset J.
$$

Select two distinct full branches $\gamma_0,\gamma_1$ over the strip. The inverse maps $b_i^*=\beta\circ\beta_j\circ\gamma_i$ of $h^3$ are defined near $\overline{J_j}$ by analytic continuation along the real line. Both send this compact interval strictly inside $J_j$ and have derivative strictly between zero and one there.

The finite real arguments at which $\phi$ has angular limit infinity are dense by Bargmann's theorem as stated in [BR, Theorem 6.27], also [JF, Theorems 3.14 and 4.1]. Radial limits of infinity in the disk give angular limits of infinity by the same normal family argument used in Section 3 after a change of coordinates. This fact applies to the entire return map and does not require a regular Denjoy–Wolff point. Choose an open interval $I_j$ with endpoints of this kind, with closure inside $J_j$ and containing both compact images $b_i^*(\overline{J_j})$. Use the rectangle and sector of Section 3 over $I_j$, which only need the endpoint limits. The two maps send a sufficiently thin rectangle back into itself by the same derivative estimate. All these sectors are disjoint by (2). For any one missing $S(F^3)$ the extension, Lemma 4 and the accessibility argument of Section 3 apply verbatim with $m=3$. This proves the claimed criterion.

## 5. Counting translates

Assume the symmetry and singular-value hypotheses of Theorem 1, with $s$ translation classes. We first have

$$
S(F^m)\subset\bigcup_{j=0}^{m-1}F^j(S(F)).
\tag{4}
$$

Indeed the right side is a finite union of translation orbits (taking the actual classes represented in $S(F)$, which is translation invariant), hence is closed and discrete. A small disk missing this union pulls back under $F$ to disjoint univalent sheets, each simply connected and missing the analogous union of length $m-1$. Induction proves (4). In particular at most $ms$ translation classes are needed.

Write $U_k=T^k U$. These are Fatou components of $F$, since $F$ commutes with $T$. First consider the case where they are pairwise disjoint. This always holds for a proper finite-degree return. Otherwise some nonzero power of $T$ would preserve $U$, permuting the nonempty finite critical set of $F|_U$, which is impossible for a translation. In the proper finite-degree case the critical set is finite by the finite Blaschke model and nonempty since an unbranched proper covering of simply connected $U$ would have degree one.

### Pairwise disjoint translates

Consider any collection of pairwise disjoint sectors $W_i$ as above. Each $U_k$, $k\ne0$, lies wholly on one side of the frontier of each $W_i$, since that frontier is in $U$. Call a sector occupied if it contains some $U_k$, $k\ne0$.

**At most three sectors are occupied.** The proof uses only separation by the dividing curves.

* If $U_k\subset W_i$ but $U_{-k}$ lies outside $W_i$, then $T^kW_i\subset W_i$. Its frontier lies in $U_k\subset W_i$, while it misses the frontier of $W_i$ because the latter translated back lies in $U_{-k}$. It meets $W_i$ near its own frontier, proving the inclusion. Thus $U_{nk}\subset W_i$ for every positive integer $n$. There can be at most one such sector for $k>0$ and one for $k<0$, by taking common multiples of the same sign.
* There is at most one sector containing both $U_k$ and $U_{-k}$ for some $k\ne0$. Otherwise let $W_i,W_j$ be two with respective pairs $\pm k,\pm l$. Then $T^k W_j\subset W_i$, since its frontier lies inside $W_i$ and $T^{-k}(\partial W_i)\subset U_{-k}\subset W_i$ misses $W_j$. Similarly $T^l W_i\subset W_j$. Now $U_{k+l}$ lies in both sectors, a contradiction.

Among the remaining sectors, the union meets each translation class in at most one point. Indeed for any two unoccupied sectors $W_i,W_j$, possibly equal, and $k\ne0$, the frontier of $T^k W_i$ is outside $W_j$ and vice versa. Hence $T^k W_i$ misses $W_j$, by connectedness and inspection near its frontier.

It follows from (4) that at most $ms$ unoccupied sectors can meet $S(F^m)$. For a proper finite-degree return choose $m$ with

$$
d^{m-1}-2>3+ms .
$$

Taking one sector for each bounded level $m-1$ interval leaves an unoccupied sector missing $S(F^m)$, so Theorem 2 applies.

For an infinite-degree return, $S(F)\cap U$ is finite since $U$ meets each translation class at most once. Thus (3) holds by taking $\epsilon$ small enough. Section 4 supplies infinitely many disjoint candidate sectors for $m=3$, of which at most $3+3s$ are occupied or meet $S(F^3)$. This proves Theorem 1 for pairwise disjoint translates.

### A translate preserves the component

Suppose $T^k U=U$ for a positive integer $k$. The return then cannot be proper of finite degree, as seen above. Put $A=\phi^{-1}T^k\phi$, an automorphism of $\mathbb H$ commuting with $h$. By convergence of the interior orbits to infinity, $A$ fixes infinity. Thus $A(z)=a z+b$ for $a>0$ and $b$ real. If $a\ne1$, the hyperbolic displacement $d_{\mathbb H}(z,A(z))$ is minimized on the vertical line through $b/(1-a)$, as follows directly from the half-plane distance formula. For $z$ on that line, Schwarz–Pick and commutation give

$$
d_{\mathbb H}(h(z),A(h(z)))\le d_{\mathbb H}(z,A(z)).
$$

Minimality forces equality for the distinct pair $z,A(z)$, making $h$ an automorphism. This is impossible at zero step. Hence $A(z)=z+b$, $b\ne0$.

Now $S(F)\cap U$ consists of at most $ks$ orbits under $T^k$, since $S(F)$ and $U$ are invariant under that translation and its inverse. Their pullbacks have only finitely many positive heights, proving (3). Use the bounded interval $J$ in Section 4. Its distinct translates by integer multiples of $b$ are disjoint. Indeed $h(t+nb)=h(t)+nb$ by commutation, so they are full real branch intervals. More explicitly, $\beta(z-nb)+nb$ is an inverse branch over the same strip with real range $J+nb$. Equality with $\beta$ for $n\ne0$ is impossible by boundedness of $J$.

The candidate rectangles over $I_j\subset J$ and all their translates by $nb$ are consequently disjoint. Their sectors in the plane are the translates by $T^{kn}$ by conjugacy, and are pairwise disjoint by (2). Their original union at $n=0$ thus meets each $T^k$-class at most once. By (4), $S(F^3)$ lies in at most $3ks$ such classes. Infinitely many candidate sectors remain, proving Theorem 1 in the last case.

## 6. Polynomial lifts, including a postsingular boundary point

Write $\pi(z)=e^{-z}$ and $Q(w)=w\exp(-P(w))$. Then $\pi f=Q\pi$, and $f$ commutes with $T(z)=z+2\pi i$. We include the degree and component checks so that critical relations elsewhere impose no hidden hypothesis.

### The lifted components

Write $P(w)=a w^q+O(w^{q+1})$ at zero, $a\ne0$, $q\ge1$. Then $Q(w)=w-a w^{q+1}+O(w^{q+2})$. By the Leau–Fatou flower theorem each immediate parabolic basin $V$ at zero contains an attracting petal and is invariant. It is simply connected as a periodic Fatou component of a transcendental entire function, and excludes zero. Each component $U$ of $\pi^{-1}(V)$ maps conformally onto $V$ by $\pi$. These are the logarithmic lifts used in [FH, Examples 3–4] and [JP, Section 5.4], with the sign chosen as in the statement here.

To see invariance without assuming a choice of logarithm is preserved, take a narrow sector in the petal about an attracting direction, with $a w^q$ positive on the central ray. For small $w$ on this ray, both $w$ and $Q(w)$ are in that sector, and the lifted logarithms in $U$ differ by $P(w)$ since $P(w)\to0$ and $Q(w)/w=\exp(-P(w))$. Hence $f(U)$ meets $U$, and $f(U)\subset U$ by connectedness. Locally uniformly on $U$, $\operatorname{Re} f^n=-\log |Q^n\circ\pi|\to+\infty$.

Let $A$ be the Fatou component of $f$ containing $U$. It is invariant and $\pi(A)$ is forward invariant under $Q$. This projection omits some nonzero value. Otherwise the translates of $A$ cover the plane and the Fatou set of $f$ would be the entire plane. Hence on $\pi(A)$ the iterates of $Q$ omit both zero and a fixed nonzero value. Montel implies $\pi(A)$ lies in the Fatou set of $Q$, hence in $V$. Thus $A=U$.

The step is zero. For an orbit in the petal tending to zero in its attracting direction, write $w_n=Q^n(w_0)$. The points are eventually in a narrower central sector, so $\operatorname{dist}(w_n,\partial V)\ge c_0|w_n|$ for some $c_0>0$. Meanwhile $|w_{n+1}-w_n|=O(|w_n|^{q+1})$. Comparison with the disk of radius $c_0|w_n|$ shows that the hyperbolic step in $V$ tends to zero. Transport by $\pi|_U$ gives the same conclusion in $U$.

### Singular values and finite degree

The critical points of $f$ solve $1-wP'(w)=0$ with $w=e^{-z}$, so form finitely many translation classes. There are no finite asymptotic values. Indeed if $f(z)$ remained bounded along a continuous curve with $|z|\to\infty$, then, writing $N=\deg P$ and $A_N$ for the leading coefficient,

$$
P(e^{-z})\sim-z,\qquad
A_N e^{-Nz}\sim-z,\qquad
\operatorname{Re}z=-\frac1N\log |z|+O(1).
$$

Here $|e^{-z}|\to\infty$ follows from the first relation. Thus $|\operatorname{Im}z|\to\infty$ with eventual constant sign and $z/|z|$ tends to $i$ or $-i$. The second relation would force $e^{-iN\operatorname{Im}z}$ to converge, impossible for a continuous real argument tending to either infinity. The critical values are closed discrete, and off them continuation of inverse germs along paths cannot break down. A finite accumulation point of a partial lift gives regular continuation by local inversion, and otherwise the lift tends to infinity giving a finite asymptotic value. This proves that $S(f)$ is contained in finitely many translation classes.

For completeness, the following sheet argument proves properness on $U$. Let $B$ be the set of critical values of the entire map $f$ lying in $U$. It is finite, since $\pi|_U$ is injective. The same argument gives only finitely many critical points in $U$. Then

$$
f: U\setminus f^{-1}(B)\longrightarrow U\setminus B
$$

is a connected covering. In fact the full inverse over $U\setminus B$ is a covering by the continuation just proved. Lifts starting in $U$ stay in $U$ because $f^{-1}(U)$ is in the Fatou set and $U$ is one of its components. Removing a relatively closed discrete set leaves the domain path connected.

The monodromy action on a regular fiber is transitive and generated by finitely many loops encircling the individual punctures, based using fixed paths. Each generator has finite support. To see this, lift its approach path continued radially to the puncture. A lift has a finite limiting preimage, since escape of the lift to infinity would give an asymptotic value. If a subsequence approaches a finite preimage, the local power-map form there traps the tail on a local sheet along the terminal radius and gives this limit. It lies in $U$, since its image is in $U$ and it lies in $\overline U$. A regular preimage gives a fixed sheet, and a point of local degree $e$ accounts for at most $e$ sheets. Only finitely many critical points in $U$ contribute. This also proves the assertion if the circles for individual lifts initially need to be shrunk, since this leaves the based homotopy class unchanged.

Transitivity now forces the fiber to be finite. The finite covering is proper away from $B$ and fills in properly at each puncture. Indeed the finitely many lifts of a radial approach all end in $U$, and their local power-map neighborhoods, taken relatively compact in $U$, cover all sheets over a sufficiently small punctured disk by continuation around its circles. Any additional preimage at the center would give extra regular sheets nearby. Thus $f:U\to U$ is proper of finite degree. Theorem 1 applies.

### A family beyond strong postsingular separation

Take $P(w)=c w(1-w)^2$ for any real $c>0$. On $(0,1)$ one has $0<Q(w)<w$ with iterates tending to zero. The whole interval belongs to the immediate basin since its orbits enter an attracting petal and the interval is connected. Hence a lift $U$ contains the positive real axis. The point $z=0$ is a finite boundary point since $f(0)=0$ and $f(z)=z+c z^2+O(z^3)$.

It is also postsingular, as one can check directly. For $x<0$, put $w=e^{-x}>1$. Then

$$
f'(x)=1-c w(w-1)(3w-1).
$$

There is a unique zero $x_c<0$ since the product increases strictly from zero to infinity as $w$ increases from one to infinity. The map increases on $[x_c,0]$ and $x<f(x)<0$ for $x_c\le x<0$. Thus $f^n(x_c)\uparrow0$, giving $0\in\mathcal P(f)\cap\partial U$, where $\mathcal P(f)$ denotes the closed postsingular set. This excludes the hypothesis of [JF, Theorem D]. The escaping sets supplied by the proof lie elsewhere on this boundary.
