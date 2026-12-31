# How thin can the physical zero-exponent locus be near an Anosov time map?

## 1. Results

Let $M$ be a closed connected smooth three-manifold, $m$ a smooth probability volume, $g^s$ a smooth $m$-preserving Anosov flow with generator $X$, and $F=g^1$. Assume for some integer $b\ge1$ and some $C,c>0$ that

$$
\left|\int u\,v\circ F^n\,dm-m(u)m(v)\right|
 \le Ce^{-cn}\|u\|_{C^b}\|v\|_{C^b}. \tag{1}
$$

All map neighborhoods below are in the **full** space of diffeomorphisms. Only the reference flow is required to preserve volume. Regularity indices for the neighborhoods are finite integers unless otherwise indicated. For nearby $f$, write $Z$ for the set of such maps admitting an ergodic invariant probability with a zero exponent and a basin of **positive** $m$-measure. This contains the target locus of PC-10748 locally. At $F$ the volume is mixing, the center exponent is zero, and the basin has full volume by the ergodic theorem and separability.

Use a smooth pointwise chart about $F$, writing $f=f_U$ with $U=(u,Z_0)$ a scalar function and a section of a smooth complement to $X$ along $F$. Explicitly,

$$
 f_U(x)=g^{u(x)}\big(\exp_{F(x)} Z_0(x)\big).
$$

The pointwise inverse function theorem and compactness give a chart in every finite $C^r$ norm. Fix a norm from finitely many smooth charts.

**Theorem A (one mixing map suffices).** For integers $p\ge2$ and $r\ge p+5$ there are a continuous polynomial $P_p$ of degree at most $p$ on this $C^r$ chart and constants $C_p,d_p>0$ such that, for $\|U\|_{C^r}\le d<d_p$, every ergodic positive-basin measure $\mu$ of $f_U$ satisfies

$$
 |\lambda_c(f_U,\mu)-P_p(U)|\le C_p d^{p+1}. \tag{2}
$$

There is a fixed smooth unit direction $V=(a,0)$ (normalized in the chosen norm) with $D^2P_p(0)[V,V]<0$. In the ball of radius $d$, on **each affine line parallel to $V$**, the part of $Z$ is covered by at most two intervals of total parameter length

$$
 C'_p d^{(p+1)/2}. \tag{3}
$$

More generally, the same two-interval statement holds with total length $O_p(\sqrt{\tau+d^{p+1}})$ if one permits $|\lambda_c|\le\tau$ instead of requiring zero.

In particular no ball contained in this part of $Z$ can have radius larger than half that bound. At each prescribed order this statement uses a finite differentiability norm. It does not give all orders in one fixed finite norm. It makes no existence or statistical stability assumption on nearby physical measures. Hypothesis (1) holds, for example, for the smooth flows in Tsujii's Theorem 1.1 [T]. For a concrete nonempty ambient space, take the mapping torus of the two-torus automorphism with matrix $\left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)$. Its suspension preserves product volume and is Anosov by the two eigenvalues $(3\pm\sqrt5)/2$. The constant-roof suspension itself fails (1) because of the circle factor. Apply [T, Theorem 1.1] to take a smooth exponentially mixing volume-preserving flow arbitrarily close to it. The argument also works at any other flow satisfying (1).

**Theorem B (local exclusion).** Suppose in addition that, on some full $C^s$ neighborhood of $F$, for smooth $f$ and smooth $u,v$,

$$
 \left|\int u\,v\circ f^n\,dm\right|
 \le C e^{-cn}\|u\|_{C^b}\|v\|_{C^b}
 \qquad(m(u)=0) . \tag{4}
$$

Constants and the finite integer $b$ are common to all those maps. For all sufficiently large finite $r$, on a smaller $C^r$ ball each map has a unique physical measure, ergodic with full basin. Its center exponent is $C^2$ in chart coordinates and has second derivative at most $-\gamma<0$ along the same parallel lines. Consequently each such line meets $Z$ at most twice. **There is no PC-10748 open family inside this ball**, including open families in higher regularity. This also excludes a lower-regularity open family passing through a smooth member of this ball, by taking the smooth line through that member. Hypothesis (4) is imposed on the whole neighborhood, including maps that need not preserve $m$.

Section 8 derives (4) from the high-frequency estimate of Tsujii–Zhang [TZ] at mixing flows meeting their explicit non-integrability hypothesis. It separates that input from the genericity assertion in their preprint. Theorem A and the implication in Theorem B need neither assertion.

Neither theorem excludes all possibilities on other regions of map space. In particular the small intervals in (3) alone need not have empty interior.

## 2. Expanding curves and the two derivative cocycles

Here and below constants can depend on $F$ and the desired finite derivative orders. Use a smooth adapted metric with $|X|=1$. We recall the details needed for the estimates. For the stable line of $F$, the squared norm given by a finite sum of squared forward norms with weights $e^{2\ell j}$ contracts strictly for small $\ell>0$ and a sufficiently long sum, by telescoping. Use backward iterates for the unstable line. Declare the three lines orthogonal, then smoothly approximate this continuous metric and renormalize $X$. Strict inequalities persist.

There are fixed narrow cones about the unstable line and the center-unstable plane, the latter viewed in the projectivization of $\wedge^2 TM$. Their projective maps contract in the fiber by a fixed $\theta<1$ and send the closed cones strictly inside themselves. Indeed in graph coordinates at $F$ the slopes are multiplied by ratios of smaller to larger expansions, also for $\wedge^2 DF$. These strict estimates persist in smooth local metrics and under small $C^1$ changes. Use nested cones if a margin is needed. Vectors in the line cone expand by at least $\Lambda>1$.

Forward graph transforms from the past give invariant sections $E^u_f,E^{cu}_f$ of these cones. Backward transforms give $E^s_f,E^{cs}_f$, and $E^c_f=E^{cu}_f\cap E^{cs}_f$. The sections are continuous by uniform contraction and have a uniform Hölder exponent for $C^2$-bounded maps. For instance compare two pasts for $k$ steps. The initial error costs $O(\theta^k)$ and the accumulated base errors at most $O(L^k d(x,y))$ for a sufficiently large fixed $L$, by smooth local formulas and the Lipschitz bound on the inverse. Take $k$ a small multiple of $|\log d(x,y)|$. Cone narrowing and shrinking the neighborhood allow, for arbitrarily small fixed $\delta>0$,

$$
 \|Df|E^{cs}_f\|\le e^\delta,\qquad
 \|Df^{-1}|E^u_f\|<\Lambda^{-1}
$$

with a possible reduction of $\Lambda$. For the first estimate one can use the invariant splitting with its max norm and $|X|=1$ at the reference map. All comparison constants are uniform. Only the center can have exponent zero.

Let $T_f$ act on triples $(x,L,P)$ by $f$ on the base and $Df$ on a line and plane in the two cones. They need not be incident. Use the smooth observable

$$
 H_f(x,L,P)=\log J_2(Df_x|P)-\log J_1(Df_x|L), \tag{5}
$$

where $J_i$ is the positive volume expansion. Its restriction $h_f$ to the invariant pair of sections has integral $\lambda_c(f,\mu)$ for ergodic $\mu$. Indeed the extra log sine of the angle between center and unstable contributes a bounded coboundary. Evaluation after $n$ steps from any admissible pair differs from $h_f\circ f^n$ by $O(\theta^n)$. This avoids taking parameter derivatives of invariant bundles.

We specify the curve estimates used throughout. Work with short unit-speed curves tangent to the line cone, having bounded derivatives through order $K+1$, and compactly supported densities in the curve coordinate with bounded $W^{K,1}$ norm (sum of the $L^1$ norms through order $K$). For a lifted starting measure take line and plane sections with bounded derivatives through order $K$ along the curve, initially available by smooth approximation. We use $K=p+2$, or $K=3$ for Theorem B. Smooth data suffice, with the stated finite bounds. Finite or integrated mixtures are measured by the sum or integral of the density norms. Bounds on integration against these mixtures scale linearly with this bound.

Here are details on uniformity under iteration, including the case of a sequence of nearby maps.

1. In arclength on the image curve, derivatives of the curve remain bounded. For order $j\ge2$, the normal component of the highest derivative is transformed by the quotient of $Df$ modulo the image tangent, divided by $|Df\,\dot x|^j$. The quotient norm is at most a fixed factor smaller than $|Df\,\dot x|$ by the narrow cone estimate, in the adapted metric. This follows also by differentiating the map on unit tangents. Lower terms are bounded inductively by the chain rule, and the tangential component is fixed by differentiating unit speed. One may use covariant derivatives, whose connection terms are of lower order. This gives a contracting recursion at each order. The lifted sections obey the same conclusion by fiber contraction and division by the arclength expansion.
2. If $y$ is final arclength and $t=t(y)$ original arclength after $i$ steps, $0<t'\le\Lambda^{-i}$ with consistent orientations. Each derivative of $\log t'$ through order $K$ is bounded independently of $i$. In fact the inverse one-step arclength maps have derivatives through order $K+1$ bounded, and derivative at most $\Lambda^{-1}$. Derivatives of orders $1,\ldots,K$ of a composition of $j$ of them are $O(\Lambda^{-j})$ by induction, since the inhomogeneous terms contain at least two factors of that size at the previous step. Sum the differentiated one-step log derivatives along these compositions. Thus $|t^{(l)}|\le C_l t'$ for $1\le l\le K+1$. This also bounds distortion on any fixed short image segment.
3. The new density is $w(t)t'$. Integrating derivatives with respect to $y$ gives a total norm bounded by

$$
 C\big(\|w\|_1+\Lambda^{-i}\|w\|_{W^{K,1}}\big). \tag{6}
$$

Indeed terms differentiating $w$ have an extra factor $t'$. A partition of unity in final arclength of bounded overlap and fixed small scale preserves this bound. Densities can be extended by zero at original endpoints. Cut the arcs short enough for a common finite collection of charts.

A smooth initial probability density times $m$ decomposes in local boxes along short straight coordinate lines in the cone by Fubini and a smooth partition. The integrated initial norm is finite, and by (6) the eventual bound is independent of the initial density. For $m$ the bound is uniform from time zero. In this proof flags can also be reset to smooth sections whenever a new initial distribution is chosen.

## 3. A finite-time derivative estimate

Fix $K$ as above. Let $f_j(s)$ be any string of $n$ nearby maps with bounded joint derivatives through order $K+2$, including strings with only a first part depending on $s$. The starting curve and flags may also vary smoothly with these same required bounds (order $K+1$ for the curve, $K$ for flags). Write $x_j(s,t)$ for the orbit from this curve and $\xi_j$ for the lifted orbit. For every $\epsilon>0$, after shrinking the map neighborhood,

$$
 \left|\partial_s^l\int H(\xi_n(s,t)) w(t)\,dt\right|
 \le C_\epsilon e^{\epsilon n}\|H\|_{C^K}\|w\|_{W^{K,1}},
 \qquad 0\le l\le K. \tag{7}
$$

The order-$l$ bound only uses the test norm through order $l$. A terminal observable depending smoothly on $s$ with bounded joint norm works as well. There is no bound required on transverse derivatives of the initial distribution.

To prove this, write $J_j=\partial_t x_j$ and take a smooth plane field transverse to the line cone, for instance a smooth approximation to $E^{cs}_F$. Locally let $\alpha$ be a smooth unit covector annihilating that field. Define

$$
 D=\partial_s+B\partial_t,\qquad
 B=-\frac{\alpha(\partial_s x_n)}{\alpha(J_n)}.
$$

The ratio is globally defined even without orientations. It imposes $\alpha(Dx_n)=0$. We explain why the material derivatives $D^l x_j$, $D^{l-1} B$ and $D^l \xi_j$ cost at most $C_\eta e^{\eta n}$ for any prescribed $\eta>0$, $1\le l\le K$, by shrinking the neighborhood. Interpret higher derivatives in local coordinates along a characteristic of $D$. Coordinate changes have bounded lower order terms.

At first order $w_j=Dx_j$ satisfies
$w_{j+1}=Df_j w_j+\partial_s f_j$. Its initial value is known modulo the tangent $J_0$ and the terminal value is in the prescribed plane. The linear boundary estimate used here is the following. With forcing, initial quotient and terminal covector data of norm at most $A$, the solution has norm at most

$$
 C(n+1)e^{\delta n} A. \tag{8}
$$

Indeed propagate first modulo $J_j$. The quotient products over $k$ steps have norm at most $C e^{\delta k}$. To see this for a string, extend it on both sides by $F$ and construct invariant unstable lines from the past and center-stable planes from the future by the same uniform cone contractions. Products on the planes grow at most $C e^{\delta k}$ since they are uniformly close to $E_F^{cs}$ and the center is isometric at $F$ in the adapted splitting norm. More explicitly, the other backward and forward cones also give invariant stable and center lines for this sequence. Their single-step factors are respectively less than one and at most $e^\delta$ in the fixed metric, and their angles are uniformly bounded below. Projecting from the planes to the quotients has uniformly bounded inverse. At the terminal end transversality bounds the missing scalar component. Solve for that component backwards using the invariant tangent lines $\mathbb R J_j$ and the expansion $\Lambda$. This proves (8).

At order $l$ the same linear recurrence holds for $D^l x_j$ with forcing involving lower derivatives. Differentiating the terminal relation $l-1$ times gives the terminal covector data. The initial expression is $J_0 D^{l-1}B$ plus known terms, so (8) bounds both the orbit derivatives and $D^{l-1} B$. For the flag coordinates one propagates forward, using the fiber contraction on the highest derivative and the already bounded base derivatives. The same applies to the normalized tangent $J_j/|J_j|$. At each of these finitely many orders the operations are finite sums, products, and a factor bounded by (8) or a geometric sum. Thus the bounds are polynomials in $n+1$ times $e^{C_K\delta n}$ for finite $C_K$ independent of $\delta$. Choose $\delta$ sufficiently small. This argument needs no derivative of a limiting foliation.

Integration costs one further quantity, $\partial_t B$. The identity

$$
 \partial_t B =
 \frac{d\alpha(Dx_n,J_n)}{\alpha(J_n)}
 -D\log|\alpha(J_n)| \tag{9}
$$

follows by pulling back the one-form, using $\alpha(Dx_n)=0$ and $[D,\partial_t]=-(\partial_t B)\partial_t$. The ratio uses only the unit tangent. In the logarithm, split off the terminal unit-tangent factor and write $\log |J_n|$ as the initial log speed plus the sum of one-step log speeds. Consequently $D^j\partial_t B$ for $0\le j<K$ has the same arbitrarily small exponential cost. Finally,

$$
 \frac{d}{ds}\int A\,dt=\int (DA+(\partial_t B)A)\,dt
$$

for compactly supported integrands. Iterate this identity with $A=H(\xi_n)w$. This proves (7), taking the intermediate exponent small enough for all the products. Smooth approximation or integration by parts with weak derivatives gives the same bounds for the stated density norms.

## 4. What mixing at the reference map buys

Let $\rho$ be a lifted curve distribution of bounded total norm as above, and $\bar m$ the lift of $m$ on the invariant pair for $F$. Then for some $\kappa>0$,

$$
 \left|\rho(H\circ T_F^n)-\rho(1)\bar m(H)\right|
 \le C e^{-\kappa n}\|H\|_{C^1}. \tag{10}
$$

Here and in bounds for mixtures the constant scales with the total norm. Even arbitrary initial flags in the cones are allowed in (10).

First consider a Lipschitz base test. In a small coordinate chart translate a short curve by a constant vector of length at most $\tau$ and average over a smooth three-dimensional mollifier. The translated tangents remain in a slightly larger cone. Estimate (7) with $K=1$ for this translation, using unit translation velocity, bounds the change of the integral after $n$ steps by $C\tau e^{\epsilon n}$ times the Lipschitz norm. The averaged starting measure has a smooth density relative to $m$ with $C^b$ norm at most $C\tau^{-b-3}$, by convolution of a finite measure. Use (1) and smooth the test as needed. More explicitly, for a Hölder test of exponent $\beta>0$ one may smooth at scale $\sigma$, paying $C\sigma^\beta$ in sup norm and bounding its $C^b$ and Lipschitz norms by $C\sigma^{-b}$ times its Hölder norm. The total error is bounded by a constant times

$$
 \sigma^\beta + \tau e^{\epsilon n}\sigma^{-b}
 +e^{-cn}\tau^{-b-3}\sigma^{-b}. \tag{11}
$$

Take $\tau=e^{-\alpha n}$, $\sigma=e^{-\alpha n/(4b)}$ with $\alpha$ small and $\epsilon<\alpha/4$. The restriction of $H$ to the invariant pair is uniformly Hölder. The flag error is $O(\theta^n)$, proving (10).

Under (4) the same argument works uniformly for each nearby $f$ with one common limiting probability $\nu_f$ per map. To see existence, the differences of successive pushforwards of $m$ use the initial density $d(f_*m)/dm-1$ of zero mass and bounded $C^b$ norm, so they are summable against smooth tests. Compactness gives the invariant probability and the exponential tail. For arbitrary smooth starting densities subtract their mass times $1$ and apply (4). This proves the uniform counterpart of (10) with $\bar\nu_f$, its lift to the invariant pair. The estimates extend from smooth maps by approximation in $C^r$, $r\ge b+2$, first at each finite time. The Hölder exponent of the sections is bounded below on a fixed initial neighborhood. Choose it first, then shrink for (7).

## 5. Derivatives at one map and passage to actual basins

Set $q=p+1$, $K=q+1$. We retain one more Taylor coefficient than is needed in (2). For a fixed unit chart direction $W$ put $T_t=T_{f_{tW}}$ and $H_t=H_{f_{tW}}$. Write $\rho_0$ for a fixed smooth-section lift of $m$ inside the cones. Such sections exist by approximating the continuous line and plane fields by smooth fields in their Grassmann bundles. We establish exponential smallness at zero of derivatives through order $q$ of both differences

$$
 \begin{aligned}
 &\rho(H\circ T_t^n)-\rho_0(H\circ T_t^n),\\
 &\rho_0(H\circ T_t^{n+1})-\rho_0(H\circ T_t^n),
 \end{aligned} \tag{12}
$$

where $\rho$ is any fixed lift in the initial curve class of mass one and bounded total norm. The bound at order $j$ is $C_j e^{-\kappa_j n}\|H\|_{C^{1+j}}$, uniformly in $W,\rho$. Constants may depend on the fixed total norm bound. We first use time-independent tests.

The zeroth order is (10). In either difference reserve the last $k=\lfloor\zeta n\rfloor$ steps, with $\zeta>0$ small. Call the earlier signed distribution $R_{n-k}(t)$, namely the same difference at length $n-k$ acting on tests. The expression is

$$
 R_{n-k}(t)(H\circ T_t^k).
$$

Consider its $j$-th derivative at zero. If $l\ge1$ derivatives fall on the last block, the test for the earlier block has $C^{1+j-l}$ norm at most $C e^{C_j k}\|H\|_{C^{1+j}}$ by the chain rule for iterates of maps with bounded joint derivatives. The inductive bounds at orders $j-l$ apply. Choose $\zeta$ small enough to retain exponential decay for these terms.

For the remaining term study the scalar function
$A(t)=R_{n-k}(t)(H\circ T_0^k)$. By (6) and (10) its sup norm on a fixed interval about zero is at most $C e^{-\kappa k}\|H\|_{C^1}$. Indeed both earlier distributions have the same mass, their base curve norms are uniformly bounded, and arbitrary entering flags are allowed. Its derivative of order $j+1$ is bounded by $C_\epsilon e^{\epsilon(n+1)}\|H\|_{C^{j+1}}$ by (7) applied to the **whole mixed string**, including the frozen final block. For a scalar function the order-$j$ forward difference of step $h$ gives

$$
 |A^{(j)}(0)|\le 2^j h^{-j}\|A\|_\infty
             + jh\|A^{(j+1)}\|_\infty. \tag{13}
$$

This follows by integrating $A^{(j)}$ over the $j$-cube of side $h$. Take $h=e^{-\kappa\zeta n/(2(j+1))}$ and $\epsilon<\kappa\zeta/(4(j+1))$. The finitely many small $n$ cost a constant. This closes the induction. At each order the estimates concern derivatives at zero, so the intermediate intervals can shrink between orders. The product rule gives the same exponential conclusion for $H_t$ in (5). The lift and this test cost one spatial derivative of $f$. The choice $r\ge p+5$ covers all mixed derivatives just used.

Define $A_n(U)=\rho_0(H_{f_U}\circ T_{f_U}^n)$. Finite iterates are $C^{q+1}$ as scalar functions of the chart variable by the ordinary chain rule with the indicated derivative reserve. The second line of (12) proves that their derivatives through order $q$ at zero converge exponentially in operator norm, by summing increments and using polarization of the symmetric derivatives. Denote the limiting Taylor polynomial through degree $q$ by $P_q$ and its degree-$p$ truncation by $P_p$. By the first line the same polynomial approximates the jets for every indicated $\rho$, uniformly. For this comparison $\rho$ is held fixed while differentiating, even if the choice of starting distribution in a later application depends on the map. More precisely, for $0<d<1$, $\|U\|_{C^r}\le d$, Taylor's theorem and (7) give

$$
 |\rho(H_{f_U}\circ T_{f_U}^n)-P_q(U)|
 \le C e^{-\kappa_* n}+C_\epsilon e^{\epsilon n}d^{q+1} \tag{14}
$$

for some $\kappa_*>0$. Take $n=\lceil A\log(1/d)\rceil$ with $A$ large enough that $A\kappa_*, A|\log\theta|>q+1$, then $\epsilon A<1/2$. Shrink the chart ball for (7) with this $\epsilon$. The same bound with an added $C\theta^n$ holds for the base test $h_f\circ f^n$. The resulting error is $O(d^{q+1/2})$ for $P_q$. Removing its last term costs at most $C d^q$ by the bounded multilinear coefficient, giving order $d^{p+1}$ for $P_p$.

Fix $f=f_U$ and a smooth probability density $w$ relative to $m$. For all sufficiently large $i$ use as input the lift with reset flags of $(f^i)_*(wm)$. By (6) the norm bound in (14) is independent of $w$ once $i$ is sufficiently large for that $w$. We get

$$
 \limsup_{j\to\infty}
 \left|\int h_f\circ f^j\,w\,dm-P_p(U)\right|
 \le C_p d^{p+1}.
$$

Here $j=i+n$ and $n$ is fixed once $d$ is fixed. This passes to any probability density in $L^1$ by approximation since $h_f$ is bounded. Use the normalized indicator of the basin of $\mu$ and take Cesàro averages. Dominated convergence on this basin proves (2). This step does not infer pointwise convergence from convergence of pushforwards.

## 6. Strictly negative curvature and the interval estimate

Use $V=(a,0)$, $a$ smooth, and write $b_0=Xa$. Along this line $f_{tV}(x)=g^{1+t a(x)}(x)$ preserves the flow direction and multiplies its generator by $1+t b_0(x)$. Choose an initial smooth line $L$ close to $E^u_F$ and the plane spanned by $L$ and $X$. For the iterated pair the observable (5) equals $\log(1+t b_0)$ on the base plus $Q\circ T_t-Q$, where $Q$ is the log sine of the angle of the line with $X$. The angle stays away from zero. The jets of the coboundary contribution to $A_n$ tend to zero by (12). Changing initial flags has no effect on the limiting jets.

The derivative at zero of $\int v\circ f_{tV}\,dm$ equals

$$
 \int a\, X(v\circ F)\,dm=-\int b_0\,v\circ F\,dm
$$

by flow invariance of $m$. Differentiate the $n$ pushforwards of $m$ one at a time, using $F_*m=m$. With $m(b_0)=0$, the second derivative at zero of the remaining term $\int \log(1+t b_0)\circ f_{tV}^n\,dm$ is
$-m(b_0^2)-2\sum_{j=1}^n m(b_0\,b_0\circ F^j)$. Thus

$$
 D^2 P_p(0)[V,V]=-\left(m(b_0^2)+2\sum_{j\ge1}m(b_0\,b_0\circ F^j)\right). \tag{15}
$$

The series converges by (1). We need strictness in a single direction. Here is a local proof that avoids any assumption on the periodic spectrum of $F$.

Choose a nonperiodic point of $F$ (each fixed set of $F^j$ is null by mixing and nonatomicity). In a flow box about it take $a_\ell(x)=\ell\,\psi(x/\ell)$ in centered coordinates with $X$ the first coordinate vector, and $\psi$ smooth compactly supported in a unit ball, with first partial derivative nonzero somewhere. For the corresponding $b_\ell=Xa_\ell$,

$$
 \|b_\ell\|_\infty\le C,\quad \|b_\ell\|_{C^b}\le C\ell^{-b},
 \qquad m(b_\ell^2)\ge c_0\ell^3 .
$$

Write $B_\ell$ for this coordinate ball of radius $\ell$. Uniformly for $j\ge1$,

$$
 m(B_\ell\cap F^{-j}B_\ell)\le C\ell^3(\ell+\Lambda^{-j}). \tag{16}
$$

Indeed, cover the initial ball by straight cone segments of length at most $C\ell$ over a transverse disk of area $O(\ell^2)$. Divide each image curve into pieces of fixed small arclength and at most one shorter remainder. Each piece meeting the ball spends at most $C\ell$ arclength there, since in a fixed larger chart its tangent has a uniformly nonzero projection onto one fixed axis. Choose the piece size small enough for this chart and cone control. The inverse arclength distortion bound of Section 2 gives a fraction at most $C\ell$ in the preimage of each full piece. On the remainder the inverse derivative is at most $\Lambda^{-j}$, giving at most $C\ell\Lambda^{-j}$ original length. Integrating proves (16).

For fixed $J$ the first $J$ returns are absent for sufficiently small $\ell$. From $J+1$ through $\lceil A_0\log(1/\ell)\rceil$ the sum of absolute correlations is at most $C\ell^3(\Lambda^{-J}+\ell\log(1/\ell))$ by (16). The rest is $O(\ell^{cA_0-2b})$ by (1), with $A_0$ fixed large enough for $cA_0-2b>3$. Choose $J$ large, then $\ell$ small. The variance in (15) is strictly positive. Fix such a bump and normalize $V$.

Consequently $D^2 P_p(U)[V,V]\le-\gamma$ throughout a smaller ball. On a parallel line, (2) forces $|P_p|\le E=C_p d^{p+1}$ at every point of $Z$. The band of a strictly concave function between $-E$ and $E$ on an interval has at most two components, by subtracting the open superlevel interval above $E$ from the superlevel interval at $-E$. For two points at distance $l$ in the same component, the midpoint value exceeds the average endpoint value by at least $\gamma l^2/8$. It can exceed it by at most $2E$. Thus the total length is at most $8\sqrt{E/\gamma}$, proving (3). For the tolerance version replace $E$ by $E+\tau$.

## 7. Uniform mixing and actual full basins

Assume (4), and take $r\ge\max(s,b+2,7)$. Section 4 gives uniform exponential convergence for the lifted observables. We verify the basin assertion as well. For a smooth $v$ put $w=v-\nu_f(v)$. The base measures $(f^i)_*m$ have bounded total curve norms uniformly by (6), as do their products with $w$ using order one for the density (the curves themselves still have uniformly bounded geometry). The base estimate in Section 4 applied to these signed mixtures gives

$$
 \left|\int w\circ f^i\,w\circ f^{i+k}\,dm\right|\le C_v e^{-\kappa k}.
$$

Only one density derivative was used in the translation argument. Passing to the limit in $i$ gives decay of the autocorrelation for $\nu_f$. This gives ergodicity, since the centered time averages converge to zero in $L^2(\nu_f)$ for a dense set of tests. With respect to $m$ the same summation gives a mean square bound $C_v/N$ for the average of length $N$. Chebyshev and Borel–Cantelli give convergence almost everywhere along $N=j^2$, and boundedness fills the gaps. A countable uniformly dense set of smooth tests proves the full-basin assertion. Every other positive-basin probability must agree with $\nu_f$.

In particular $A_n(U)$ converges uniformly exponentially to the physical center exponent. We give the regularity argument since uniform convergence of values alone would be insufficient. On a smaller ball, apply (7) through order three to $A_{n+1}-A_n$ along arbitrary unit chart directions about **each** point. The order-three bound is $C_\epsilon e^{\epsilon n}$, whereas the function is $O(e^{-\kappa n})$. Choose step $h=e^{-\kappa n/4}$ in (13) for orders one and two, with $\epsilon<\kappa/8$. Both derivative bounds are summable, also in multilinear norm by polarization. This proves $C^2$ convergence on another smaller ball. By (15) and continuity the limiting exponent has uniformly negative second derivative in direction $V$. Rolle's theorem now gives the two-point assertion of Theorem B.

The result is about unrestricted deterministic perturbations. Restricting to time maps of flows would retain a neutral direction but would miss the affine lines above. A random stationary law would not furnish the basins tested in Sections 5 and 7.

## 8. A sufficient condition from the 2026 time-map preprint

For the application take a flow satisfying (1) and [TZ, Definition 3.13] for both templates with some positive power, in the setting of their Theorem 6.4. For simplicity take orientable stable and unstable lines, as in their direct chart construction. We use the high-frequency theorem as an external input. The bound in [TZ, Theorem 1.3] is printed with $C(f)$, so citing just that statement as (4) would leave a uniformity problem. We give the argument for a common constant below. It only uses mixing of the reference map on smooth tests. In particular there is no need to exclude invariant distributions in an ordinary negative Sobolev space.

### 8.1. The estimates used

Fix the large iterate $T=t_\sharp$, then the neighborhood and frequency cutoff of [TZ, Theorem 6.4]. Write $L_f$ for pushforward by $f^T$ on densities relative to $m$, also acting on distributions by duality. Use $I_f,J_f$ for [TZ]'s analysis and synthesis operators $I,I^\dagger$, $\mathcal H_f$ for the **lifted** weighted $L^2$ space, and $\Pi_f$ for its low-frequency cutoff. Write

$$
 A_f=I_f L_f J_f,\qquad B_f=(1-\Pi_f)A_f,\qquad \|B_f\|\le q_0<1.
$$

This last estimate is precisely their Theorem 6.4. By [TZ, Lemma 6.2], $J_f I_f=1$ on smooth functions. We record the elementary companion bounds, all uniform in smooth $f$ sufficiently close in some fixed finite topology. Choose a large integer $h$ and $D=h+1$.

$$
 \begin{aligned}
 \|I_f u\|_{\mathcal H_f}&\le C\|u\|_{H^h},&
 \|J_f z\|_{H^{-h}}&\le C\|z\|_{\mathcal H_f},\\
 \|\Pi_f I_f u\|_{\mathcal H_f}&\le C\|u\|_{H^{-D}},&
 \|J_f\Pi_f z\|_{C^{b+1}}&\le C\|z\|_{\mathcal H_f}. \tag{17}
 \end{aligned}
$$

The first line is [TZ, Lemma 6.3(2)] and duality. For the second, use [TZ, Corollary 5.3] for both the chart analysis and the adjoint of chart synthesis, with negative order of arbitrarily large fixed magnitude. On the bounded frequency set the polynomial frequency factors and the weights and their inverses are bounded, and the remaining packet coordinates lie in fixed bounded boxes. Integration gives the analysis bound and, by duality and Sobolev embedding, the synthesis bound. The finite charts and cutoffs are fixed in [TZ, Section 4]. These arguments require only their estimates for fixed orders and cutoff.

Increase the finite regularity defining the neighborhood so $L_f$ is uniformly bounded on $H^{-D}$ by composition on $H^D$ for the fixed iterate. Thus
$\|\Pi_f A_f z\|\le C\|J_f z\|_{H^{-D}}$ and $\|A_f\|\le C$. Also $J_f A_f=L_f J_f$. This follows first on smooth packet inputs of bounded frequency by reconstruction, then by density and (17), with distributional equality. Equivalently all of the following estimates can first be made on finite-frequency inputs, then extended. The zero-mass subspace $\langle J_f z,1\rangle=0$ is invariant.

### 8.2. Common contraction on the zero-mass subspace

We prove that for some fixed $N$ and all sufficiently close smooth $f$ the norm of $A_f^N$ there is at most $1/2$. Otherwise take $f_j\to F$ in the chosen finite topology and unit zero-mass vectors with norm after $j$ steps greater than $1/2$. Extract a long orbit segment ending in norm one, scaled by a single scalar so all preceding norms are bounded by a common constant. Indeed if the maxima stay bounded use the final time, and if they tend to infinity use a maximizing time, which must tend to infinity since $\|A_f\|$ is uniformly bounded. Pass to a subsequence as needed.

Index these segments by nonpositive time $i$ with last index zero. Write $z_i^{(j)}$ for the vectors. For each fixed $i\le0$ extract, by (17), compact Sobolev inclusion and diagonal selection,

$$
 J_{f_j} z_i^{(j)}\longrightarrow d_i\quad\text{in }H^{-D}.
$$

Then $d_i(1)=0$ and $d_{i+1}=L_F d_i$ for $i<0$, by testing on smooth functions. Some $d_i$ is nonzero. Otherwise all the low parts $\Pi_{f_j}z_i^{(j)}$ tend to zero in norm by the bound on $\Pi_f A_f$ applied one step earlier. Iterating $z_i=B_f z_{i-1}+\Pi_f z_i$ back $l$ steps bounds the limiting final norm by $C q_0^l$, impossible.

Here is why a nonzero backward orbit of this particular kind is impossible. Suppress the varying index and decompose at time $i$ into
$\sum_{l\ge0}B_f^l\Pi_f z_{i-l}$ with the sum truncated at any available depth and remainder bounded by $C q_0^{l+1}$ after term $l$. For a fixed term start with $y=\Pi_f z_{i-l}$. Then

$$
 J_f B_f^l y
 =L_f^l a_0-\sum_{t=1}^l L_f^{l-t}a_t,\qquad
 a_0=J_f y,\qquad a_t=J_f\Pi_f A_f B_f^{t-1}y. \tag{18}
$$

This is telescoping from $J_f B_f=L_f J_f-J_f\Pi_f A_f$. By (17), $\|a_0\|_{C^{b+1}}\le C$ and $\|a_t\|_{C^{b+1}}\le Cq_0^{t-1}$ for $t\ge1$. Extract limits in $C^b$ simultaneously for each fixed $i,l,t$. For fixed $l$, (18) passes to the limit against smooth tests by finite-time continuity. The synthesized remainder in $H^{-D}$ tends uniformly to zero with the truncation depth.

Apply $L_F^k$ to the limiting series for $d_i$ and test against any smooth $v$ with $m(v)=0$. For fixed $k$ this is legitimate by convergence in $H^{-D}$. By (1) and (18) the absolute value is bounded by

$$
 C\|v\|_{C^b}e^{-cTk}
 \sum_{l\ge0}\left(e^{-cTl}+
   \sum_{t=1}^{l}q_0^{t-1}e^{-cT(l-t)}\right).
$$

Both sums converge by geometric summation, independently of $i$. Since $d_i=L_F^k d_{i-k}$, taking $k\to\infty$ shows that every $d_i$ annihilates all such $v$. It also annihilates constants. This contradicts the nonzero limit and proves the common contraction.

Iterate this bound and use (17) on $I_f u$ for $m(u)=0$. Reconstruction gives (4) at multiples of $T$, increasing the test order if necessary. The other finitely many remainders are absorbed by composition of the test with $f^j$, $0\le j<T$. Thus Theorem B applies at these reference flows.

### 8.3. Scope of the literature input

[TZ, Theorem 3.14] states a generic supply of flows meeting its condition. There is a qualification about the cited justification. In [T, Theorem 2.15, arXiv v5] the displayed result is density for one template at finite regularity. Theorem 2.16 there supplies a neighborhood with exponential mixing. Openness of the all-frequency template condition itself does not follow just from those two statements. Intersecting two merely dense sets would also be insufficient. We therefore state the application for flows satisfying the two explicit template estimates, without claiming a genericity proof or using Theorem 3.14 to count examples. The unconditional size bound in Theorem A only uses (1). For that bound [T, Theorem 1.1] itself supplies an open dense class of exponentially mixing flows in the smooth setting.

### References

- [T] M. Tsujii, [Exponential mixing for generic volume-preserving Anosov flows in dimension three](https://arxiv.org/pdf/1601.00063v5), Theorems 1.1, 2.15 and 2.16.
- [TZ] M. Tsujii and Z. Zhang, [Perturbation of the time-1 map of a generic volume-preserving 3-dimensional Anosov flow](https://arxiv.org/pdf/2604.18891v1), preprint, especially Definition 3.13, Theorems 3.14 and 6.4, Corollary 5.3 and Lemmas 6.2–6.3.

See the [README](README.md) for comparison with the earlier perturbation and physical-measure results.
