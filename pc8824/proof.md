# Which survivors can support a slow tail?

## 1. The section and the two conclusions

Use unit speed, $a=23/50$ and
$$
 Q(q)=(1+a\cos q)(\cos q,\sin q),\qquad
 v(q)=|Q'(q)|=\sqrt{1+a^2+2a\cos q},\qquad
 P=\int_0^\pi v(q)\,dq .
$$
Take $q$ modulo $2\pi$ using $[-\pi,\pi]$ for signed arclength. On the open collision cylinder $M$ use
$$
 s=P^{-1}\int_0^q v(u)\,du,\qquad
 p=\text{signed tangential component of the outgoing unit velocity},
 \qquad d\mu=\tfrac14\,ds\,dp.
$$
Here $P$ is half the perimeter. The closed map is $T$, the time to the next hit is $l$, and **every** hit with $0.45\le s\le0.55$ kills, at every angle. Denote this closed strip in $M$ by $H$ and its interior by $I$. The first killing time from a collision counts the initial collision. We also use the first **positive** return time $R_H$ for injection from the hole in the closed system. Moving the launch to the next collision gives ordinary open survival, with a shift by one flight bounded by 3. No reflection after absorption is part of an open ray.

For $D(x,y)=|Q(x)-Q(y)|$, the momentum $Y=v(q)p$ satisfies $Y=-D_1$, $Y'=D_2$ on a flight. This follows by projecting the chord onto the endpoint tangents. Thus $dq\,dY=4P\,d\mu$ is invariant. The curvature numerator $1+2a^2+3a\cos q$ is at least $(1-a)(1-2a)>0$. Strict convexity gives interior chords, transverse endpoint hits and a smooth invertible collision map on $M$. In particular $D_{12}>0$ on distinct endpoints, as is seen by projecting the two tangents perpendicular to the chord, where they point in opposite directions. The inverse follows by reversing velocity and reflecting. The flight length is less than 3.

We distinguish an invariant set relevant to actual escape from regular islands inaccessible from the hole. Define
$$
 \mathcal A=\bigcup_{j\in\mathbb Z}T^j I,\qquad
 K=\overline{\mathcal A}\ \cap\!
    \bigcap_{j\in\mathbb Z}T^{-j}(M\setminus I).
$$
The closure is relative to $M$. The set $\mathcal A$ is open and invariant. This is an **envelope**. It can include edge contacts, and no chaos assumption is imposed on its points. To restrict to actual two-sided survivors, intersect with $\bigcap_j T^{-j}(M\setminus H)$. Boundary encounters lie in a countable union of null curves for the statistics. They are never counted as valid hits of a surviving orbit in our construction. The part outside $\mathcal A$ never escapes up to that null exception. No assertion about ergodicity of a numerically identified chaotic sea is required.

Here are the results.

1. There is a compact uniformly hyperbolic subset of $K$ disjoint from $H$, with a full seven-symbol shift for $T^{42}$ on one section of it. A specified union $E\subset I$ of **first-return** cylinders following this set satisfies
$$
 \mu\{x\in E:R_H(x)>t\}\asymp e^{-\gamma t},
 \qquad 0.19798<\gamma<0.19806 .
 \tag{1}
$$
Both multiplicative constants are independent of $t$ for large $t$. In particular this is a lower contribution to ordinary survival for initial densities bounded below on the image of these launches. The same exponential order holds for physical residence in a specified open neighborhood of the shift under 42-flight sampling, even restricted to $\mathcal A$.
2. There is an invariant partition $K=\mathcal H\sqcup\mathcal N$ by whether an orbit lies in **some compact uniformly hyperbolic invariant set**. The first side is exhausted by compact hyperbolic levels defined by derivative tests. The second side is detected by bounded tangent vectors on orbit closures. Away from any open neighborhood of the bounded-vector locus the mass of surviving accessible segments is exponentially small in physical time. A polynomial lower tail would force repeated visits to every such neighborhood, with gaps at most logarithmic in the observation time with conditional probability tending to one. Section 8 gives a further comparison between injection and accessible collision ensembles.

This is a partial decomposition. There is no claim of common hyperbolicity constants on the entire union, of two closed pieces, of an algebraic tail, or that (1) explains the measured intermediate slope.

## 2. A finite certificate for flights between two angular intervals

Use angular endpoints
$$
 J=[-r,r],\quad r=1/5000,\qquad
 V=[1.18-w,1.18+w],\quad w=10^{-10}.
$$
A loop has both endpoints in $J$. A connector $X$ goes from $J$ to $V$. For each block and each endpoint pair, solve stationarity of the sum of chord lengths at every internal vertex in specified small boxes. Equality of the incoming and outgoing tangential projections gives the specular law. Write $S(x,y)$ for the resulting length. It generates the corresponding iterate in $(q,Y)$ since all interior first variations vanish.

The following bounds use [check.py](check.py). The table gives open bounds for $|S_{12}|$ and $S$, in the indicated units. A, B, C, D use 42 flights each. Include the mirror images of B, C, D about the horizontal axis. Each of these seven symbols occurs once in sums over the alphabet. X has 33 flights and can also be traversed backwards.

| Block | $10^{14}\lvert S_{12}\rvert$ lower | upper | $10^5 S$ lower | upper |
|---|---:|---:|---:|---:|
| A | 13263 | 13267 | 8399999 | 8400001 |
| B | 7168473 | 7198856 | 8407167 | 8407169 |
| C | 2406885 | 2416617 | 8406968 | 8406970 |
| D | 158588 | 158773 | 8403503 | 8403505 |
| X | 253967094 | 257901691 | 6641854 | 6641856 |

At each $J$ endpoint the corresponding pure second derivative throughout the box is in $(-1.6576,-1.6572)$. At the middle pair of endpoints the absolute first derivative there is below $0.000207$ for a loop and $0.000282$ for X. At vertex 19 of a loop the seven possible position boxes are disjoint. The mirrors are used only after checking their clearance separately.

**Arclength check.** Integrating $1+a\cos q\le v(q)\le 1+a$ and using Cauchy-Schwarz gives $\pi\le P\le\pi\sqrt{1+a^2}$. For $1.179<q<1.181$ we have
$$
 0.45\pi\sqrt{1+a^2}<1.179+a\sin(1.179)
 \le Ps\le 1.181(1+a)<0.55\pi .
$$
Also $0.8(1+a)<0.45\pi$ and $1.6+a\sin(1.6)>0.55\pi\sqrt{1+a^2}$. These strict comparisons follow already from $3.141<\pi<3.142$, $\sqrt{1+a^2}<1.101$ and $\sin x\ge x-x^3/6$ here. Hence only raw angles in $[0.8,1.6]$ could hit the hole among the tested lifts in $[-4,4]$. A negative angle below $-\pi$ wraps to an angle greater than 1.6. The verifier excludes the entire possible interval except for the specified $V$ endpoint, which lies strictly inside $I$. This argument uses neither polar angle as normalized arclength nor an angle cutoff on $p$.

### How to audit the interval proof

All tests are finite integer arithmetic with scale $10^{80}$ and outward rounding. The trigonometric enclosure uses the two Taylor polynomials through degree 95 at zero evaluated at the interval midpoint, with error at most $4^{96}/96!$, then first order expansion about that midpoint with remainder at most half the squared displacement. Square roots use integer square roots rounded out. All constants for the powers and endpoints are integers or rational operations. Run with assertions enabled.

The integers in each seed are angular coordinates in units $10^{-14}$. For a loop reflect the half list in its last entry, without duplicating that entry. For an interior index $j=1,\ldots,n-1$, the radius is $3r(0.64)^k$ rounded down on the grid, plus $2\cdot10^{-6}$ for loops or $8\cdot10^{-6}$ for X. Here $k=\min(j-1,n-j-1)$ on loops and $k=j-1$ on X. The endpoints use $J,V$ as applicable.

Let $g$ be the interior gradient, $H_0$ the interior Hessian at the seed and $H_b$ the interior Hessian anywhere in the entire box. Write $B_0=H_0^{-1}$. All Hessians are tridiagonal. The code differentiates the Euclidean norm twice. In particular, for $d=Q(x)-Q(y)$ and $L=|d|$,
$$
 L_{11}=(|Q'(x)|^2+d\cdot Q''(x)-L_1^2)/L,\qquad
 L_{12}=(-Q'(x)\cdot Q'(y)-L_1L_2)/L .
$$
For leading minors with diagonal $d_i$ and off-diagonal $b_i$, start at $1,d_1$ and use $M_j=d_jM_{j-1}-b_{j-1}^2M_{j-2}$. The inverse entry $i\le j$ is the leading minor before $i$ times the trailing minor after $j$ times $\prod_{k=i}^{j-1}(-b_k)$, divided by the full determinant, by cofactor expansion. The seed determinant excludes zero.

The nonnegative matrix $F$ in the code bounds $|B_0|\,|H_b-H_0|$ entrywise. With $\eta=\|F\|_\infty<1/10$, the map $z\mapsto z-B_0g(z)$ of interior coordinates contracts at fixed endpoints. Its centre displacement is bounded by $|B_0|e$ where $e$ is the absolute seed residual enlarged at the two ends by the adjacent mixed derivative bounds times the respective endpoint radii. With interior radii vector $b$, the componentwise test is
$$
 |B_0|e+Fb<0.7 b.
$$
Thus it maps the closed box strictly inside itself. There is one solution there for every endpoint pair. It varies smoothly, by invertibility and the implicit function theorem. At central endpoints the displacement in sup norm is bounded by $\mathrm{corr}=\|\,|B_0|\,|g_{\rm seed}|\,\|_\infty/(1-\eta)$ with outward bounds in the code.

Eliminating the interior by a Schur complement subtracts the squared adjacent mixed derivative times the corresponding inverse diagonal from each pure endpoint derivative of order two. The error in replacing $(H_b^{-1})_{ii}$ by $(B_0)_{ii}$ is at most
$$
 \left(\sum_j F_{ij}\right)\max_j |(B_0)_{ji}|/(1-\eta)
$$
by the inverse series. The mixed magnitude is the product of all single-chord mixed derivatives divided by $|\det H_b|$, again by the cofactor formula. For $D_0=B_0(H_b-H_0)$, the trace series for $\log\det(1+D_0)$ has absolute sum bounded by
$$
 d_*=\sum_i F_{ii}+\frac{\eta\sum_{ij}F_{ij}}{2(1-\eta)}<0.01.
$$
Indeed, for powers $k\ge2$ each absolute diagonal entry is bounded by its first row factor $\sum_j F_{ij}$ times $\eta^{k-1}$. The series also follows by integrating the geometric inverse series along $1+tD_0$, whose determinant stays positive. Both the determinant ratio and its reciprocal are in $[1-d_*,1/(1-d_*)]$.

The first derivatives at the middle endpoints use the seed endpoint derivatives with the adjacent mixed bound times $\mathrm{corr}$ as error. The length correction there is at most $3(n-1)\mathrm{corr}$ by $v\le1.46$. Across the endpoint box the pure and mixed estimates give absolute first derivatives below $0.001$ at $J$, and the trivial bound 1.46 holds at $V$. Thus $10^{-6}$ more than covers the endpoint variation. These checks establish the table over continua of paths. The seeds need no assumed accuracy.

## 3. Joining the blocks

At a common $J$ vertex $x$ with neighbors $u,v$ solve
$$
 S_2(u,x)+\widetilde S_1(x,v)=0 .
 \tag{2}
$$
Its left hand side decreases with derivative between $-3.3152$ and $-3.3144$. At $x=0$ its absolute value is at most $2(0.000282+0.000003r)$, less than $3.3144r$, by varying the two neighbors from their centres. Hence the root lies strictly inside $J$. Each partial derivative of the root with respect to its neighbors is bounded in magnitude by $0.000003/3.3144$. These estimates include a reversed connector on the left.

Replacing each joint simultaneously by its root contracts in sup norm by a factor below $2\cdot10^{-6}$. This gives a unique solution for any bi-infinite sequence of loops, any finite sequence with fixed terminal coordinates, and any finite word $b$ with connectors $X^{-1}bX$ and arbitrary hole endpoints in $V$. Here $X^{-1}$ denotes traversal in reverse with reversed velocity. In all cases the paths are physical by (2). The solutions for finite strings are smooth in the terminal data.

Changes outside a common string affect its joints by at most $2r(2\cdot10^{-6})^d$ at distance $d$ updates from the affected boundary, counting the first possibly changed joint as distance zero. Indeed, start the contraction with matching joint values on the common interior, or compare the fixed point equations iteratively inwards. Interior hits and momenta on each block are uniformly Lipschitz functions of its two endpoints by smoothness on finitely many compact boxes. In particular the orbit at the central joint is continuous in the two-sided word.

Write $\Lambda$ for the resulting set at joint zero. Vertex 19 distinguishes different symbols, so invertibility gives injectivity of the coding. Compactness gives a conjugacy of $T^{42}|_\Lambda$ to the full two-sided shift. Finite strings with both connectors converge at central joints to each coded orbit when both ends recede. These finite orbits came from $I$, so $\Lambda\subset\overline{\mathcal A}$. They also show that either end of a long word can connect to the actual hole. All points of
$$
 L_*=\bigcup_{i=0}^{41}T^i\Lambda
$$
avoid $H$ in both directions, and $L_*\subset K$. In particular the collision entropy on this set is at least $\log(7)/42$. The shift and its positive entropy follow directly from distinct length-$n$ words with a fixed separation at a differing symbol. Individual periodic codes are included in this chaotic set.

For hyperbolicity, at a joint use slopes $m=\delta Y/\delta q$. The unstable cone $|m+1.6574|\le0.1$ is mapped strictly inside itself by one loop. In fact
$$
 \frac{\delta y}{\delta x}=-\frac{m+S_{11}}{S_{12}},
 \qquad m'=S_{22}+S_{12}\frac{\delta x}{\delta y}.
$$
The first absolute ratio is greater than $10^6$. The inverse carries the cone $|m-1.6574|\le0.1$ strictly inside itself with the same expansion estimate in reverse. The projective derivatives in these cones are bounded by $10^{-12}$ since area is preserved. Intersect nested cones from the past and future to get continuous transverse invariant lines and uniform exponential estimates. Transporting them over the other 41 phases costs a bounded factor. At any overlap the stable line is unique by forward boundedness, and the unstable one by backward boundedness. This proves uniform hyperbolicity for $T$ on $L_*$.

## 4. First returns and a local physical-time rate

Let $E_b$ be the set of launches in $I$ for the word $X^{-1}bX$ with the two terminal coordinates ranging over the interior of $V$. Include the empty loop word. These sets are pairwise disjoint. Equal numbers of loops are distinguished at a differing vertex 19. Different numbers give different first positive hitting counts $66+42|b|$. Each path returns for the first time at its final collision. Put $E=\bigcup_b E_b$.

For terminal coordinates $u,v$ let $T_b(u,v)$ be the stationary total length and $J_b(u,v)=|\partial_{uv} T_b|$. Denote by $h_i$ the mixed magnitude of a component block evaluated along the joined path. The joint Hessian has diagonal $-d_i$ with $3.3144<d_i<3.3152$ and adjacent entries of magnitude at most $3\cdot10^{-6}$. The absolute pivots start at $p_1=d_1$ and iterate
$$
 p_i=d_i-h_{\rm between}^2/p_{i-1},\qquad
 3.314<p_i<3.316 .
$$
The same Schur complement calculation as before gives
$$
 J_b=\frac{\prod_{\rm blocks} h_i}{\prod_{\rm joints}p_i},
 \qquad
 \mu(E_b)=\frac1{4P}\int_{V^2} J_b(u,v)\,du\,dv .
 \tag{3}
$$
Indeed the launch momentum is $-\partial_u T_b$, strictly monotone in $v$ because $J_b>0$. This proves the change of variables, including multiplicity one. The length in (3) includes **both** connectors.

To obtain a single exponent in (1), we control the change in length and Jacobian when two words are joined. Fix the central endpoint pair, denoting its length and Jacobian by $t_b,j_b$. Uniformly in words and endpoints,
$$
 \begin{aligned}
 |T_b-t_b|+|\log J_b-\log j_b|&\le C,\\
 |t_{bc}-t_b-t_c|+|\log j_{bc}-\log j_b-\log j_c|&\le C .
 \end{aligned}
 \tag{4}
$$
To see this, compare the matching loop runs, allowing arbitrary changes at the two ends of each run. The joint estimate from Section 3 sums to a bounded total displacement along each run. The block lengths, log mixed magnitudes and Hessian entries are Lipschitz on their compact endpoint boxes, using nonvanishing of the mixed derivatives. Their total differences on common runs are bounded. For the pivots the dependence on the preceding pivot has derivative below $10^{-11}$. More explicitly, the absolute pivot difference is at most the diagonal difference plus $2\cdot10^{-6}$ times the intervening mixed magnitude difference plus $10^{-11}$ times the preceding pivot difference. Summation also bounds the differences of log pivots. At a cut, an initial pivot discrepancy is bounded by the compact pivot interval, and at most a fixed number of unmatched blocks and joints occur. This proves both estimates.

For real $s'$ define
$$
 W_b(s')=j_b e^{s't_b},\qquad
 Z_n(s')=\sum_{|b|=n} W_b(s'),\qquad
 f(s')=\lim_{n\to\infty}n^{-1}\log Z_n(s').
$$
For fixed $s'$, (4) bounds $W_{bc}/(W_bW_c)$ above and below by positive constants. Consequently $\log Z_n$ is additive up to a bounded error $C_{s'}$. Adding that error makes the sequence subadditive and subtracting it makes it superadditive. Dividing long strings into fixed-length pieces and a remainder proves existence of the common limit and $|\log Z_n-nf|\le C_{s'}$. The table gives $83n\le t_b\le85n+133$. Thus $f$ is continuous and strictly increasing with slopes of secants between 83 and 85.

Use $h_i^\pm,\tau_i^\pm$ for the lower and upper mixed and time bounds of loop $i$ in the table, with mirrors counted separately. For $s'\ge0$, (3) implies
$$
 \log\sum_i\frac{h_i^- e^{s'\tau_i^-}}{3.316}
 \ \le f(s')\le\
 \log\sum_i\frac{h_i^+ e^{s'\tau_i^+}}{3.314}.
 \tag{5}
$$
The two connector factors, their times and one extra pivot disappear after division by $n$. The verifier checks that the upper sum at $0.19798$ is below one and the lower sum at $0.19806$ exceeds one. It uses the positive exponential series through term 100 and at most a quarter of that term for the remainder, since the next and subsequent ratios are at most $18/101$. There is a unique zero $\gamma$ in the claimed interval.

At that zero the $Z_n$ are bounded above and below uniformly. For a threshold $T_0$ stop each infinite forward word at its first prefix $b$ with $t_b>T_0$. The stopping lengths are uniformly bounded for each threshold, and $T_0<t_b\le T_0+C'$ for large thresholds by (4) and the finite alphabet. The sum of $W_b(\gamma)$ over this cut is bounded above and below by constants independent of $T_0$. Indeed, extend every prefix to a common larger word length, use the product comparison and the bounds on $Z_n$. Thus the sum of $j_b$ over the cut is comparable to $e^{-\gamma T_0}$.

For the lower bound in (1) take $T_0=t+C$ in (4) and use (3) for just the cut. For the upper bound take $T_0=t-C$. Every contributing word extends a cut prefix, possibly by zero symbols. The sum of $j$ over all extensions of any prefix $b$ is at most a constant times $j_b$, by (4) and $\sum_n Z_n(0)<\infty$ since $f(0)<0$. This proves (1). Middle portions of the coded runs converge exponentially in block distance to $L_*$, by extending each word arbitrarily in both directions and applying Section 3. The event is thus defined by passages near an invariant set with actual entry and exit routes.

An explicit, conservative lower bound is also available. For $t\ge132.83708$ use the cut at which the sum of lower loop times first exceeds $t-132.83708$. Its overshoot is at most $84.07169$. Since the lower sum in (5) exceeds one at $0.19806$, the sum of the products of those seven weights on any such complete cut is at least one, by expanding one prefix at a time. Formula (3) yields
$$
 \mu(E\cap\{R_H>t\})\ge
 \frac{w^2(253967094\cdot10^{-14})^2}{3.316 P}
 \exp[-0.19806(t-132.83708+84.07169)].
$$
The offset uses twice the lower connector time. This small certified contribution cannot determine how much of the observed early escape comes from other branches.

### The same rate for residence in an open neighborhood

There is also a formulation that does not select particular entrance and exit routes. At the 42-flight sampling times, take the open neighborhood $\mathcal O$ of $\Lambda$ consisting of starts whose next 42 flights have endpoints in $\operatorname{int} J$ and all intermediate vertices in the interior boxes of one loop symbol, allowing the specified angular lifts. The pieces are disjoint by vertex 19. Every such segment is a certified loop by uniqueness, and all its collisions avoid the actual aperture. Every coded orbit is strictly in the boxes by the contraction estimates. The full invariant set for $T^{42}$ in $\mathcal O$ is exactly $\Lambda$ by (2).

Let $D_{\mathcal O}$ be elapsed physical time until the first sampled state outside $\mathcal O$, zero for a start outside and infinite if there is no exit. Equivalently, it is the total duration of consecutive good blocks starting now. This sampling convention marks a phase of the horseshoe. It does not classify visits to the union of all phase images without regard to order. Then
$$
 \mu\{D_{\mathcal O}>t\}\asymp e^{-\gamma t}.
 \tag{5a}
$$
Indeed, for a nonempty word $b$, the whole set of states following those blocks is parametrized by the two terminal coordinates in $\operatorname{int} J$, with no connectors. Every solution stays strictly in the boxes and interior joints, and conversely every such trajectory satisfies the unique joint equations. Formula (3) now uses $J^2$ and only the $|b|-1$ internal pivots. Comparing this string to the connected one of the same word costs a bounded change of length and log Jacobian by precisely the common-run estimate in (4). Thus each cylinder has mass comparable to $j_b$ and duration $t_b+O(1)$ uniformly in its endpoints, for this prefix. For a fixed cut, the cylinders are disjoint by the first different symbol. The lower cut argument of Section 4 applies. Conversely every residence exceeding $t$ has a good prefix exceeding $t$ in duration, so it belongs to a cylinder on the upper cut with threshold $t-O(1)$. This proves (5a).

Even restricting the left hand side to $\mathcal A$ gives the same order. For the lower bound advance the launches on the lower cut through the reversed connector by exactly 33 collisions. The resulting sets are disjoint by invertibility, lie in $\mathcal A$, and retain their area. Their good run loses at most the two connector times from the return length, so increase the threshold by 133. Bounded densities give the corresponding upper bound, and densities bounded below on the counted sets give the lower one. The neighborhood exit and the first absorption are different events with a common exponential order.

## 5. The invariant partition

**Removing grazing from long physical segments.** A sufficiently grazing launch hits $I$ in a uniformly bounded positive time $T_g$, including when launched from $H$. To see this, use physical arclength and write $\alpha$ for the small positive angle to the tangent in the direction of traversal. A short chord subtending a forward boundary increment $b$ makes angles
$$
 \alpha=\kappa b/2+O(b^2),\qquad \alpha'=\kappa b/2+O(b^2)
$$
with the two tangents, by integrating the unit tangent and using its turning angle. Here $\kappa$ is curvature at the starting vertex. Compactness and strict positive curvature make the estimates uniform. Near tangency the next hit is local by strict convexity, and the sense of traversal persists. Thus $c\alpha\le b\le C\alpha$ and $|\log(\alpha'/\alpha)|\le C b$ for sufficiently small $\alpha$. Up to accumulated arclength $2P+1$ the angle stays within fixed factors of its initial value, by summation up to first exit from the small-angle range. Choose the initial threshold so small that throughout one circuit each step is shorter than both 1 and half the opening length. The lower increment bound gives completion in finitely many steps. One may have to go just beyond a circuit when starting at an edge, so allow the extra 1, making the steps smaller again if needed. A hit strictly inside the strip is unavoidable and the sum of flight lengths is at most the traversed arclength. We can use $T_g=2P+1$. These estimates also rule out an infinite sequence of collisions in finite time. Such a sequence would eventually consist of short chords with summable boundary increments and angles tending to zero, contradicting the logarithmic bound.

Consequently $K$ is compact in $M$. Any launch with no positive hit of $I$ in the next $T_g$ has flight length at least some $l_*>0$, by compactness away from grazing. Also $K$ has empty interior because it is disjoint from the open dense-in-its-closure set $\mathcal A$.

**Tangent criterion.** Work in the flat $(s,p)$ metric. Define
$$
 \mathcal B=\{x\in K\mid \exists\,v_0\ne0,\ \sup_{j\in\mathbb Z}
                \|DT_x^j v_0\|<\infty\}.
$$
This locus is invariant under $T$ and $T^{-1}$. It can detect a stable/unstable tangency as well as neutral dynamics. It need not consist of zero Lyapunov exponent orbits. Define $K_m$ by requiring for every point $y$ on the full orbit of $x\in K$ and every unit vector $v_0$ there that
$$
 \max_{|j|\le m}\|DT_y^j v_0\|\ge 2 .
$$
These are increasing compact invariant sets. We claim
$$
 \mathcal H=\bigcup_{m\ge1}K_m,\qquad
 \mathcal N=K\setminus\mathcal H
   =\{x\in K\mid \overline{\operatorname{orb}(x)}\cap\mathcal B\ne\varnothing\}.
 \tag{6}
$$
Each $K_m$ is uniformly hyperbolic. Every compact invariant subset of $K$ disjoint from $\mathcal B$ is in one level and conversely. The quantifier over **compact** invariant subsets matters.

Here is a proof of this area-preserving version of the quasi-Anosov criterion. On a compact invariant subset disjoint from $\mathcal B$, compactness of the unit tangent bundle gives a common $m$, using the open tests with strict expansion greater than two. On $K_m$, following jumps of at most $m$ steps that at least double the vector norm precludes a nonzero bounded full solution. To obtain uniform invariant directions, for $n>2m$ take a unit vector whose norm at step $n$ is at most one, possible by determinant one. On $[0,n]$ the first and last $m$ norms are bounded by a fixed $C_m$ using derivative and inverse bounds. From any interior index $i$, the doubling jumps must reach one of these margins since the list is finite. Hence the norm there is bounded by
$$
 2 C_m\,2^{-\min(i,n-i)/m}.
$$
Taking a subsequential unit limit at step zero as $n\to\infty$ gives an exponentially contracting forward direction. Reversing time gives the other direction. Two independent forward bounded vectors are impossible when one contracts, by conservation of area. This gives uniqueness, invariance and, by the uniform bound and subsequences, continuity. The two directions cannot coincide by the full bounded-vector test. Compactness keeps their angle positive. Conversely a compact uniformly hyperbolic invariant set has no such bounded vector, by the splitting. Applying this result to each orbit closure proves (6) and puts $L_*$ in $\mathcal H$.

One can even use a compact witness set
$$
 D_*=\{x\in K\mid \exists\,v_0,\ \|v_0\|=1,\ \|DT_x^j v_0\|\le1
                    \text{ for all }j\in\mathbb Z\}\subset\mathcal B.
$$
Any compact invariant set meeting $\mathcal B$ meets $D_*$ by taking a sequence along a bounded tangent orbit approaching its supremum norm, normalizing there and passing to a limit. This also proves that (6) is unchanged if $\mathcal B$ on the right is replaced by $D_*$. The witness set itself need not be invariant.

## 6. Exponential loss near a compact hyperbolic level

We supply the needed volume argument to avoid assumptions of local maximality, a finite Markov partition for $K$ or a pressure formula for the whole open system.

**Lemma.** For any compact uniformly hyperbolic invariant $L\subset K$ there are a neighborhood $O$ of $L$ and constants $c,C>0$ with
$$
 \mu\{x:T^i x\in O,\ 0\le i\le n\}\le C e^{-cn}.
 \tag{7}
$$

**Proof.** We may suppose $L$ nonempty. Take a fixed sufficiently large iterate $F=T^k$ so that along the stable direction the norm contracts by a factor below $1/10$, along the unstable direction it expands by more than 10, and on narrow closed cones around the unstable direction it expands by at least 2 and sends the cones strictly inside the next ones. This follows in unit bases along the splitting using the uniform angle bound. The cones and these last properties extend to a neighborhood of $L$ whenever both points are near $L$, with the expansion estimate also holding for all starting points sufficiently close. For example, locally average close orthogonal projections onto the unstable lines with a partition of unity and use the leading eigenspace. Equivalently use sufficiently close continuous approximations in finitely many charts, since all cone inequalities have slack. Use cones transverse to the stable lines throughout.

No nondegenerate $C^1$ arc tangent to these cones is contained in $L$. We give the reason in some detail. At successive points of a forward $F$ orbit in $L$, take local coordinates $(u,v)$ in the two unit stable and unstable directions. For small uniform boxes the relation between two successive coordinate pairs can be solved for $(u_{i+1},v_i)$ as a function of $(u_i,v_{i+1})$. At zero the derivative is diagonal with norm below $1/10$. Indeed the second equation expands in $v_i$ and one solves it first. By uniform continuity, shrinking the boxes gives a common Lipschitz constant below $1/2$ in sup norm on the whole input square, and output in the square. This follows also from opposite signs at the two $v_i$ faces for any prescribed $v_{i+1}$ in the square. With $u_0$ prescribed, simultaneous updates on bounded forward sequences contract. Their solution converges to zero along the orbit, by iteration of the bound inward from the initial end. It gives a local stable graph with Lipschitz constant at most $1/2$ in these bases, arbitrarily smaller on taking $k$ larger and shrinking charts. These graphs vary continuously with their base point on a short arc, by uniqueness and a diagonal subsequence on every finite segment. Signs of the unit bases can be chosen locally for each finite segment.

If an unstable-cone arc lay in $L$, saturating a small interior subarc with these stable graphs would cover an open set. In fixed local axes the graphs cross a common interval of stable coordinates, and on each such transverse slice the intermediate value theorem fills the interval between the endpoint graphs. Choose a short subarc with endpoints separated in the unstable direction, so the endpoint graphs stay separated on a smaller common interval by the slope bounds. All points covered tend to $L$ under $F$. Almost every point is recurrent under $F$ by finite invariant area, so this open set would be contained in the closed set $L$, contradicting empty interior.

Now propagate unstable-cone arcs of lengths in $[\delta,2\delta]$ with curvature bounded by a fixed $M_0$. Choose $M_0$ sufficiently large and then $\delta$ sufficiently small. The curvature bound persists. For a unit tangent $e$ the absolute curvature of the image is bounded by
$$
 \frac{|\operatorname{curv}|+|\det(DF e,D^2F[e,e])|}{\|DF e\|^3}
$$
by $\det DF=1$. All derivatives here are bounded on a compact neighborhood. Arcs meeting a sufficiently small tube about $L$ stay within the cone charts, and their images are close enough for cone invariance, by uniform continuity and small $\delta$.

There is a fixed $\epsilon>0$ and a sufficiently small tube $O$ about $L$ such that every such arc meeting $O$ has a subinterval of length at least $\epsilon$ outside $O$. Otherwise, along shrinking tubes one gets arcs with maximal missed length tending to zero. Unit-speed compactness with bounded curvature gives a $C^1$ limiting cone arc of positive length contained in $L$, just excluded. This argument can use a slightly wider closed transverse cone for the limit.

Cover $O$ by finitely many small rectangles foliated by straight cone arcs of length $\delta$, then work along each such arc. Shrink $O$ if needed. At each step apply $F$ to a retained arc and subdivide the image into arcs of lengths in $[\delta,2\delta]$, possible by expansion. Retain a child only if some point of its original preimage has visited $O$ at every sampled time up to that child. Each retained arc therefore meets $O$. All branches have bounded distortion of their arclength Jacobian from the initial arc, independent of depth. Indeed $\log\|DF e\|$ varies by at most a fixed constant times subarc length along each ancestor by the curvature and derivative bounds. Ancestor lengths of the pullbacks of a child decrease at least geometrically backwards. Summing gives a common bound on the log ratio.

Choose $b$ so that $2\delta\,2^{-b}<\epsilon/4$. In a parent, every depth-$b$ descendant pulls back to length below $\epsilon/4$. None of the retained ones can cover the middle half of the parent's missed interval, since its whole preimage in the parent would then miss $O$ at that parent time. Thus a fixed positive fraction of the parent length is lost every $b$ steps. Bounded distortion transfers this to a fixed positive fraction of its original length. Summing over parents and integrating the initial straight slices proves exponential loss for sampled times. Requiring all $T$ times implies the sampled condition, proving (7).

## 7. A constraint on any slow physical-time tail

Fix an open $U\subset M$ containing $D_*$. Let $G$ be a fixed closed strip bounded away from grazing, large enough to contain every state with no positive hit of $I$ for $T_g$ units of time. Then
$$
 \mu\{x\in\mathcal A:T^j x\in G\setminus(I\cup U),\ 0\le j\le n\}
 \le C_U e^{-c_U n}
 \tag{8}
$$
for some $C_U,c_U>0$. Indeed the compact invariant set of points of $K$ avoiding $U$ at every integer time misses $D_*$, hence is uniformly hyperbolic by Section 5. Use (7) for this set. There is a fixed margin $m$ such that every segment in (8) lies in the resulting tube between steps $m$ and $n-m$. Otherwise centre a sequence at violations with both margins diverging. Compactness of $G$ gives a subsequential limit in $\overline{\mathcal A}$ with full orbit in $G\setminus(I\cup U)$, outside the tube at time zero. This is impossible. If the invariant set is empty the argument bounds the segment length outright. Invariance of area and (7) now prove (8). The compact strip is essential for this collision-count statement.

Let $R(x)$ denote ordinary physical killing time and consider any finite initial measure $\nu$ with bounded density relative to $\mu$ on $\mathcal A\cap G$. For sufficiently large $t$,
$$
 \nu\{x\in\mathcal A:R(x)>t,
   \text{some subinterval of }[0,t]\text{ of length }b
   \text{ has no collision in }U\}
 \le C(1+t)e^{-c b},\quad 0\le b\le t .
 \tag{9}
$$
All collisions through time $t-T_g$ lie in $G$. Their number is at most $1+t/l_*$. A missed interval, clipped at $t-T_g$, loses at most $T_g$ time and contains at least $(b-T_g)/3-2$ consecutive hits if the latter is positive. Use (8) at the first such hit and sum over its possible indices by invariance of $\mu$. The bounded density is needed only on the initial compact strip. Enlarge $C$ for short intervals. In particular, survival avoiding $U$ for the **entire** time has an exponential upper bound. For injection with bounded density on $I$, advance one step and allow up to three units of extra time, using area invariance.

If $\nu(\mathcal A\cap\{R>t\})\ge c_0t^{-z}$ eventually for some $z>0$, then $\mathcal B$ is nonempty (otherwise take $U$ empty). Conditional on this survival, the probability of any missed interval of length $A\log t$ tends to zero for $A>(z+1)/c$. More generally, given an open $U$ containing $\mathcal B$ and an integer $k\ge1$, apply (9) to
$$
 U_k=\bigcap_{i=0}^{k-1} T^{-i}U .
$$
It still contains $D_*$ by invariance of $\mathcal B$. Thus, with the same type of logarithmic gap bound, each interval contains the start of a run of $k$ consecutive visits to $U$, allowing $3k$ extra time at its end to keep the run within the observed segment. Constants can depend on $U,k$. This gives a necessary localization of long passages. It does not imply that most of their time is spent in $U$, nor does it identify the bounded-vector locus with KAM boundaries. If the witness lies at a hole edge, it need not itself be an admissible orbit.

## 8. How the launch ensemble affects the tail

There is a useful additional comparison for the full-angle opening. Write
$$
 F(t)=\mu(I\cap\{R_H>t\}),\qquad
 G_0(t)=\mu(\mathcal A\cap\{R>t\}).
$$
These are unnormalized masses. For $t>T_g$,
$$
 \frac{1}{3}\int_{t+3}^\infty F(u)\,du
 \ \le G_0(t)\le\
 \frac1{l_*}\int_t^\infty F(u)\,du .
 \tag{10}
$$
To prove this, discard all edge iterates, a null set. By recurrence in both directions almost every point of $\mathcal A$ lies on exactly one segment from its latest hit in $I$ up to but excluding the next. For $x\in I$ let $n$ be its first return count and $S_i$ the elapsed time to collision $i$ with $S_0=0$, $S_n=R_H$. Partitioning by $n$ and using area invariance gives $G_0(t)$ as the integral over $I$ of the number of indices $1\le i<n$ with $S_i<R_H-t$. If this number is $m'$ and $a'=(R_H-t)_+$, we have $m'\ge (a'-3)_+/3$ because every flight is at most 3. If $m'>0$, the first $m'$ flights each depart with more than $t$ until the next hit, including the one launched from $I$. Their lengths are at least $l_*$, so $m'l_*\le a'$. Integrating proves (10). The proof works also for a measurable subfamily of excursions, counting just its tower levels on the middle side of (10).

In particular a two-sided injection power law of order $t^{-z}$ with $z>1$ would imply accessible collision survival of order $t^{1-z}$. For a return tail merely comparable to a power, the shift here is in the order bounds. Normalizing either ensemble only changes constants. The distinction between these exponents was already discussed by Altmann, Portela and Tél, Sec. V.C. Inequality (10) uses the actual collision and flight clocks without a mean-flight-time replacement or ergodicity assumption. Applied to (1), the corresponding tower contribution has the same exponential order.

## 9. Scope and prior work

[PC-8824](https://openrsi.foundation/openrsi-physics/commons/p/PC-008824/) asks for an invariant account of both regimes. [Altmann and Tél](https://arxiv.org/abs/0808.3785) describe the proposed split in maps. [Altmann, Portela and Tél](https://arxiv.org/abs/1208.0254), Secs. V.B–D and Figs. 20–22, study precisely this table and use different finite observation times to visualize the saddle. Their Fig. 21 intermediate fit is about $0.0057$ in physical time. Our restricted rate is roughly 35 times that fit. Even the entire certified family could be negligible for the observed intermediate law. The numerical fit is neither input to our proof nor a bound on the true asymptotic rate.

[Robnik](https://doi.org/10.1088/0305-4470/16/17/014) studied periodic orbits and homoclinic behavior in this closed family. [Dullin and Bäcker](https://arxiv.org/abs/nlin/0104003) studied periodic-orbit continuation and stability. We do not claim the idea of homoclinic chaos, the bounded-vector criterion, hyperbolic volume loss, the escape/pressure connection or a one-power shift as new. For related general results see [Shafikov and Wolf](https://math.sci.uwo.ca/~shafikov/papers/dcds-6.pdf) on stable sets and [Demers, Wright and Young](https://arxiv.org/abs/1107.2609) on escape and pressure. Sections 3–8 include the arguments needed here.

The corrected [PC-8826 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/14218), its [pinned proof](https://github.com/gitchw/physics-commons-contributions/blob/4403c2044655770db32144815573d9d53a32eb50/pc8826/submission/proof.md) and [community review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14218#issuecomment-8200638332) treat a cardioid with a cusp and a momentum-restricted moving hole. They illustrate the importance of both the full return time and the distinction between glancing collision counts and physical time. An isolated periodic strip estimate there does not give (1) or (9). Here the smooth positive curvature and full-angle hole make a uniform grazing-time cutoff possible, and (3) counts branching **first returns** from the prescribed hole.

The unresolved step is quantitative transport near $\mathcal N$. We have no unconditional lower bound of algebraic order, no proof that the whole hyperbolic side produces a single exponential regime, and no deduction of a crossover time. The partition is for the accessible survivor envelope, with the indicated restriction to genuine survivors. It does not presume a unique chaotic component or turn finite-time sampling into a test of invariant membership.
