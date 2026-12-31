# Energy-preserving mixing and strong compactness of spherical Euler limit sets

**PC-15705 · Partial result.** We give an exact formula for the failure of strong compactness of the entire forward weak limit set. Its main ingredient is a uniform quantitative estimate on the sphere. The dynamical step still needed for a full answer is stated below.

## 1. Result

Use area probability measure $\mu$ on the unit sphere, real scalar vorticity of mean zero, and the nonrotating, unforced Euler evolution $S_t$ with bounded vorticity. Write
$$
G=(-\Delta)^{-1},\qquad H(f)=\langle f,Gf\rangle,\qquad Z(f)=\|f\|_2^2 .
$$
Thus $H$ is twice the kinetic energy with this area normalization. Let $V_m$ be the span of spherical harmonics of degrees $0,\ldots,m$, with orthogonal projection $P_m$. The Laplace eigenvalues for $-\Delta$ are $\lambda_j=j(j+1)$. Degree one records angular momentum up to a fixed factor.

Write $g\preceq f$ if the means agree and
$$
\int(g-s)_+\,d\mu\le \int(f-s)_+\,d\mu\qquad(s\in\mathbb R).
$$
This is the convex order on the value distributions. It gives $\|g\|_\infty\le\|f\|_\infty$ and all convex integral inequalities by piecewise linear approximation. It is the mixing order used here. For an integer $m\ge1$ define
$$
D_m(f)=Z(f)-\min\{ Z(g): g\preceq f,\ P_m g=P_m f,\ H(g)=H(f)\}. \tag{1}
$$
The minimum exists. The convex order constraints give a bounded weakly closed set in $L^2$ by convexity and norm continuity of each integral. The energy is weakly continuous on bounded sets by compactness of $G$, the admissible set contains $f$, and $Z$ is weakly lower semicontinuous. Thus $D_m$ measures how much more enstrophy can be removed while keeping the energy and every indicated coefficient **exactly**. A competitor need not occur along an Euler orbit. Degrees above one are fixed in this test only. We do not assume their dynamical conservation.

**Theorem 1 (uniform estimate).** For $\|f\|_\infty\le B$, $m\ge1$, and every integer $N\ge m$,
$$
\|(I-P_N)f\|_2^2-C_m B^2 N^{-1/(12m+17)}
\ \le\ D_m(f)\ \le\ \|(I-P_m)f\|_2^2 . \tag{2}
$$
Here and below $C_m$ depends only on $m$ and may change between occurrences. The leading coefficient on the left is one. No common distribution, steady-state relation, or uniform regularity of the fields is required. The exponent is not claimed optimal.

In particular, for each fixed $m$ the **entire family** with $D_m=0$ and a common bound $B$ has compact strong closure, even as the prescribed moments and energy vary. For $m=1$ this includes all states minimal under further convex-order mixing at fixed energy and angular momentum. For higher $m$ the test allows additional structures. For example, a mean-zero two-level patch cut out by the sign of a nonconstant polynomial in $V_m$ passes it if the two levels straddle zero. The bounds on its two values and equality of the moment against the polynomial force the field itself, since the zero set has zero area.

For a bounded nonempty set $K\subset L^2$ write $\chi(K)$ for the infimum of radii of finite covers by balls with centers in $L^2$. Let
$$
K=\Omega_+(\omega_0)
=\{f:\ S_{t_j}\omega_0\rightharpoonup f\text{ in }L^2
\text{ for some } t_j\to+\infty\}.
$$

**Theorem 2 (whole-set formula).** For every bounded mean-zero initial vorticity,
$$
\boxed{\displaystyle
\chi(K)^2
=\lim_{m\to\infty}\sup_{f\in K}D_m(f)
=\inf_{\substack{m\ge1\\0\le T<\infty}}
  \sup_{f\in K}\ \inf_{0\le t\le T}D_m(S_t f).} \tag{3}
$$
Consequently $K$ is strongly compact if and only if for each $\varepsilon>0$ there are a finite degree $m$ and a finite time $T$, common to all its members, such that for every $f\in K$ some $t\in[0,T]$ has $D_m(S_t f)<\varepsilon$. In particular, it suffices that each such trajectory reach a state minimal for one fixed test (1) within a common bounded time.

Conversely, if compactness fails, then for **each** $0<d<\chi(K)^2$, every finite degree and every finite duration, some trajectory in $K$ admits further enstrophy loss of more than $d$ in test (1) throughout that duration. Section 6 gives a version using one sequence of initial states for all fixed tests and durations.

The open issue is whether the right side of (3) always vanishes for actual spherical Euler limit sets. The distinction between a single precompact trajectory in $K$ and uniform control over $K$ is essential. Section 7 constructs a connected invariant set of exact steady solutions which saturates the leading coefficient and illustrates this distinction. It is not claimed to be an Euler limit set.

## 2. Two estimates on the sphere

It suffices to prove (2) for $B=1$ by scaling, with the zero case immediate. The upper bound follows by projecting each competitor. We prepare the lower bound.

**Rotation average.** For $0<r\le1$ let $A_r$ average pullbacks by rotations through angle $r$ about uniformly distributed oriented axes. This operator preserves means and is an average of measure-preserving maps. On degree $j$ its multiplier is
$$
a_j(r)=\frac{1}{2j+1}\sum_{k=-j}^j e^{ikr}
=\frac{\sin((j+1/2)r)}{(2j+1)\sin(r/2)} .
$$
Indeed the average commutes with rotations, hence is scalar on the irreducible degree space. Taking its trace in the standard azimuthal basis gives this expression. In particular $|a_j|\le1$, $1-a_j\le C\lambda_j r^2$ by $1-\cos x\le x^2/2$, and $|a_j|\le C/((j+1)r)$. For $b=A_r f$ and $d=Z(f)-Z(b)$ this gives
$$
\begin{aligned}
0\le H(f)-H(b)&\le C r^2, &
\|P_m(f-b)\|_2&\le C_m r^2,\\
\|(I-P_N)f\|_2^2&\le d+C(Nr)^{-2}, &
\|\nabla A_r h\|_2&\le C r^{-1}\|h\|_2 .
\end{aligned} \tag{4}
$$
The tail bound uses the multiplier estimate only above $N$. Jensen's inequality gives $b\preceq f$.

**Restriction to a measurable set.** For any spherical polynomial $q\in V_j$, $j\ge1$, and any positive-measure $U$,
$$
\int_U q^2\,d\mu\ge c_j\mu(U)^{4j+1}\|q\|_2^2 . \tag{5}
$$
To see this, normalize $\|q\|_\infty=1$ and take polar coordinates from a point where $|q|=1$. On each meridian, $e^{ij\theta}q(\theta)$ is an ordinary polynomial in $e^{i\theta}$ of degree at most $2j$. If $|q|\le\eta$ on a subset of $[0,\pi]$ of length $L>0$, choose $2j+1$ points there separated by at least $L/(4j+4)$ by successively deleting intervals of twice that length. Chord distances are at least $2/\pi$ times angular distances. Lagrange interpolation at $1$ thus gives $1\le C_j\eta L^{-2j}$. Integration over meridians yields
$$
\mu\{|q|\le\eta\}\le C_j\eta^{1/(2j)} . \tag{6}
$$
Choose $\eta=c_j\mu(U)^{2j}$ small enough that at most half of $U$ lies in this sublevel set. This proves (5) since $\|q\|_2\le\|q\|_\infty$ before normalization.

## 3. The lower energy endpoint

Put
$$
\mathcal C_f=\{z:z\preceq f,\ P_m z=P_m f\}.
$$
Let $h$ minimize $H$ on $\mathcal C_f$, which is weakly compact and convex. This minimizer is unique by strict convexity. We need a bound uniform in $f$, including when the prescribed moments are on the boundary of the attainable set.

**Lemma.** For $z\in\mathcal C_f$ and $L=H(z)-H(h)$,
$$
Z(h)-Z(z)\le C_m L^{1/(8m+2)} . \tag{7}
$$

*Proof.* Set $W_m=V_m\cap 1^\perp$. There exist $p\in W_m$ and $a\ge0$, not both zero, for which $h$ maximizes the linear functional with density
$$
u=p-aGh
$$
over **all** $z\preceq f$. Indeed, first variation gives $\langle Gh,z-h\rangle\ge0$ on $\mathcal C_f$. The compact convex set
$$
\{(P_m(z-h),\langle Gh,z-h\rangle):z\preceq f\}
 \subset W_m\times\mathbb R
$$
contains zero and misses $(0,-1/k)$ for every positive integer $k$. Strictly separate each such point from the set with a unit normal pointing toward the point. Its last component is negative. Any convergent subsequence of normals gives a supporting normal $(p,-a)$ at zero. This argument allows $a=0$.

For each level $\sigma$ that separates two positive-area parts of $h$, the essential infimum of $u$ on $\{h>\sigma\}$ is at least its essential supremum on $\{h\le\sigma\}$. Otherwise choose equal positive-area subsets on the two sides with strictly separated, reversed $u$ values. Replace $h$ on each subset by its average on the other subset. Jensen preserves admissibility for the unrestricted order constraint. The gain in the objective is the common area times the average of $(h(x)-h(y))(u(y)-u(x))>0$ over pairs from the two subsets, a contradiction. Thus each such superlevel set includes $\{u>c\}$ and lies in $\{u\ge c\}$ up to null sets for a threshold $c$. In particular for any fixed rotation $R$, using pullback notation, $Rh-h$ has the weak sign of $Ru-u$ where the latter is nonzero. This follows by using rational separating levels of $h$.

We claim that for rotations of angle $0<s\le1$,
$$
\|Rh-h\|_1\le C_m s^{1/(4m)} . \tag{8}
$$

If $a>0$, divide by $a$ so that $a=1$. First suppose $\|p\|_\infty\le s^{-1/2}$. For $w=Ru-u$, $v=Rh-h$, and $b_*=-\Delta(Rp-p)$ we have
$$
-\Delta w=b_*-v .
$$
Testing with $w/\sqrt{w^2+\eta^2}$ and sending $\eta\downarrow0$ gives $\int\operatorname{sgn}(w)(b_*-v)\,d\mu\ge0$ with sign zero at zero. On $\{w\ne0\}$ the product $\operatorname{sgn}(w)v$ equals $|v|$. On $\{w=0\}$ we have $v=b_*$ almost everywhere. Indeed $w\in W^{2,2}$ by elliptic regularity, and first and second derivatives vanish almost everywhere on its zero set. For the first derivatives this follows by absolute continuity on almost every coordinate line and differentiation at density points of the zero set. Apply the same fact to the first derivatives for the second assertion. Hence
$$
\|v\|_1\le\|b_*\|_1\le C_m s\|p\|_\infty\le C_m s^{1/2}
$$
by finite dimensionality and the rotation bound for smooth functions.

In the remaining cases ($a=0$ or $a=1$ with large $p$), divide $u$ by $\|p\|_\infty$. This changes no ordering. The resulting density differs from $q=p/\|p\|_\infty$ by at most $C s^{1/2}$ since $\|Gh\|_\infty\le C$ by the $W^{2,2}$ estimate and Sobolev embedding. Also $\|Rq-q\|_\infty\le C_m s$. A point that changes membership in a superlevel set of $h$ under $R$ must therefore satisfy $|q-c|\le C_m s^{1/2}$ for its rescaled threshold. For every real $c$, $\|q-c\|_\infty\ge 1/2$ since $q$ has mean zero and norm one in $L^\infty$. Applying (6) after normalization bounds the measure by $C_m s^{1/(4m)}$. Integrating in $\sigma\in[-1,1]$ proves (8), including levels with ties.

By the first variation, $H(z-h)\le L$. Use (8), then (4) and the spectral Cauchy–Schwarz inequality, to get
$$
\begin{aligned}
Z(h)-Z(z)&\le2\langle h,h-z\rangle\\
&\le4\|h-A_s h\|_1+2\|\nabla A_s h\|_2\sqrt L\\
&\le C_m(s^{1/(4m)}+s^{-1}\sqrt L).
\end{aligned}
$$
If $L=0$ uniqueness suffices. Otherwise $0<L\le1$ and $s=L^{2m/(4m+1)}$ proves (7). $\square$

## 4. Correcting a rotation average

For $b,d$ from (4), suppose $d>0$. There is a set $U$ of measure at least $c d^2$ such that
$$
q=0\ \text{a.e. off }U,\quad
\int q\,d\mu=0,\quad \|q\|_\infty\le d/64
\quad\Longrightarrow\quad b+q\preceq f . \tag{9}
$$
In fact let $Y=f(Rx)$ for the random rotation in $A_r$, taking expectation over $R$ at fixed $x$. Then $b(x)=\mathbb E Y$ and $\int\mathbb E(Y-b)^2\,d\mu=d$. With $a(x)=\mathbb E|Y-b|$, we have $\int a\ge d/2$ and $a\le2$. Thus $\{a\ge d/4\}$ has measure at least $d/8$. Partition $[-1,1]$ into at most $129/d$ bins of length at most $d/64$ and take the part $U$ of this set where $b$ is in the most populated bin. For any threshold $s$ in that bin enlarged by $d/64$ on both sides, $|s-b(x)|\le d/32$ on $U$. The local slack
$$
\mathbb E(Y-s)_+-(b-s)_+
$$
is nonnegative everywhere, equals $a(x)/2$ at $s=b(x)$ and changes by at most $2|s-b(x)|$. It is at least $d/16$ on $U$ for these thresholds. A perturbation as in (9) costs at most $d/64$ per point there. Outside the enlarged bin the integrated change is zero by the mean constraint or because both positive parts vanish on $U$. This proves (9).

We can consequently prescribe small moment corrections. Put
$$
k=8m+10,\qquad A=1+3k/2=12m+16 .
$$
On $V_{m+1}$ the operator $M v=P_{m+1}(\mathbf 1_U v)$ has smallest eigenvalue at least $c_m d^k$ by (5). Define
$$
Ty=\mathbf 1_U M^{-1}y .
$$
Then $P_{m+1} Ty=y$ and $\|Ty\|_\infty\le C_m d^{-k}\|y\|_2$ by equivalence of norms on $V_{m+1}$. If $y$ has mean zero, so does $Ty$. This gives a linear way to correct $P_m$ while retaining one free degree for the energy.

## 5. Proof of Theorem 1

We show
$$
d\le D_m(f)+C_m r^{1/A}. \tag{10}
$$
If $d=0$ or $r>c_m d^A$, this follows from $D_m\ge0$. Otherwise take $c_m$ sufficiently small, depending only on the preceding estimates, and set
$$
z=b+T P_m(f-b).
$$
The correction has norm in $L^\infty$ at most $C_m r^2 d^{-k}$ by (4), which is at most $d/128$ since $r\le c_m d^A$ and $0<d\le1$. Hence $z\in\mathcal C_f$ by (9). Boundedness of the quadratic forms on the unit ball and (4) give
$$
|H(z)-H(f)|+|Z(z)-Z(b)|\le C_m r^2 d^{-k}. \tag{11}
$$

**If $H(z)\le H(f)$.** Choose a real unit vector $e$ in degree $m+1$ and put $v=Te$. Then $P_m v=0$ and $H(v)\ge1/\lambda_{m+1}$ by its prescribed coefficient. Choose the sign so that $\langle Gz,v\rangle\ge0$. At
$$
t_*=\sqrt{\lambda_{m+1}(H(f)-H(z))}
$$
we have $H(z+t_*v)\ge H(f)$. For $0\le t\le t_*$,
$$
\|tv\|_\infty\le C_m r d^{-3k/2}\le d/128
$$
by the choice of $c_m$. Thus the entire segment satisfies (9) relative to $b$, and stays in $\mathcal C_f$. A point $g$ of the segment has the exact energy. It satisfies
$$
Z(g)\le Z(b)+C_m r d^{-3k/2}.
$$

**If $H(z)>H(f)$.** Take $h$ as in Section 3, $\delta=H(z)-H(f)>0$ and $L=H(z)-H(h)\ge\delta$. Convexity gives
$$
H((1-t)z+th)\le H(z)-tL .
$$
For some $0\le t\le\delta/L$ the segment therefore meets $H=H(f)$ at a point $g\in\mathcal C_f$. By convexity of $Z$ and (7), with $\beta=1/(8m+2)$,
$$
Z(g)\le Z(z)+C_m(\delta/L)L^\beta
       \le Z(b)+C_m(r^2 d^{-k})^\beta .
$$
Here (11) and $r^2d^{-k}\le1$ absorb the first correction. This step covers equality $H(h)=H(f)$, where interpolation may require going all the way to $h$.

In either case $d-D_m(f)\le Z(g)-Z(b)$. Since $d\ge(r/c_m)^{1/A}$, the first error is at most $C_m r^{1/A}$ and the second at most $C_m r^{(2A-k)\beta/A}$. We have $(2A-k)\beta\ge1$. This proves (10). Set $r=N^{-A/(A+1)}$ in (4) and (10). The two errors are bounded by $C_m N^{-2/(A+1)}$ and $C_m N^{-1/(A+1)}$, respectively. This proves (2). A uniform vanishing tail gives total boundedness by using a finite net for the bounded projection onto $V_N$. $\square$

**Strong recovery with exact constraints.** In fact if $f_j\rightharpoonup f$ on a fixed bounded vorticity ball, one can find $m_j\to\infty$ and $g_j\to f$ **strongly** with
$$
g_j\preceq f_j,\qquad H(g_j)=H(f_j),\qquad P_{m_j}g_j=P_{m_j}f_j .
$$
Indeed for each fixed $m$, (2) gives $Z(f_j)-D_m(f_j)\le Z(P_N f_j)+C_m B^2 N^{-1/(12m+17)}$. First take the upper limit in $j$, then let $N\to\infty$. The result is at most $Z(f)$. Choose $m_j$ tending to infinity sufficiently slowly that the minima stay below $Z(f)+o(1)$, by using successive cutoffs for errors $1/m$. Minimizers converge weakly to $f$ by the coefficient constraints and boundedness, hence strongly by the norm bound. This recovers the limit inside each input's own order and energy constraints even when the input laws vary.

## 6. Proof of Theorem 2

The bounded-vorticity Yudovich evolution preserves the law of vorticity by area-preserving transport. We use its usual existence and uniqueness on the sphere (see Modin–Viviani, discussion following Proposition 11). It preserves $H$ and $P_1$. For clarity, testing the equation against $Gf$ gives zero energy derivative since the velocity is perpendicular to $\nabla Gf$. For a degree-one coordinate $x_i$ the weak equation gives the pairing of $f$ with the rotation derivative of $Gf$, up to sign. This vanishes by skew-adjointness and commutation with $G$. The energy test is justified by $f_t=-\operatorname{div}(uf)$ bounded locally in $H^{-1}$, so the squared $H^{-1}$ norm obeys the Hilbert space chain rule.

On a fixed $L^\infty$ ball the weak $L^2$ topology is compact and metrizable. The flow is jointly continuous in this topology on bounded time intervals. Indeed, for weakly convergent initial values, the preceding derivative bound gives equicontinuity against smooth tests. Apply Arzelà–Ascoli on a countable dense family and use the $L^2$ bound to obtain a subsequence converging uniformly weakly on the interval. The velocities converge uniformly in time in strong $L^2$ by compactness of the velocity operator $\nabla^\perp G$ up to sign (approximate by finite spectral truncations). Thus the products in the weak equation pass to the limit by strong times weak convergence. Uniqueness identifies the limit, giving the assertion for the full sequence. In particular $K$ is nonempty, weakly compact as the intersection of weakly closed forward tails in this ball, and invariant by time translation. All members have the original $H$ and $P_1$.

For any bounded weakly compact $K$ in this ball we have
$$
\chi(K)^2=\lim_{N\to\infty}\sup_{f\in K}\|(I-P_N)f\|_2^2
=\sup_{\substack{f_j\in K\\ f_j\rightharpoonup f}}
 \limsup_j \bigl(Z(f_j)-Z(f)\bigr). \tag{12}
$$
For the first equality use finite nets on the projections in one direction. For the other, tails of finitely many ball centers tend uniformly to zero. For the second, finite projections converge strongly on a weakly converging sequence, bounding every loss by the limiting supremum of tails. Conversely choose $f_N$ within $1/N$ of the supremum of squared tails at degree $N$, and extract a weakly converging subsequence with limit $f\in K$. Its projected norms $\|P_N f_N\|_2$ have lower limit at least $\|f\|_2$ by comparison with each fixed lower degree. The resulting loss equals $\chi(K)^2$. Along this subsequence $Z(f_N)$ actually converges to $Z(f)+\chi(K)^2$.

For fixed $m$, (2) and (12) give $\chi(K)^2\le\sup_K D_m$. The opposite limiting inequality follows from the upper bound in (2). To include the time window take the same sequence realizing (12), relabeled $f_j$. For fixed $m,T$, choose $t_j\in[0,T]$ within $1/j$ of minimizing $D_m(S_t f_j)$ over the window. Along a subsequence realizing the lower limit of these values take $t_j\to t$. Then
$$
S_{t_j}f_j\rightharpoonup S_t f,\qquad
Z(S_{t_j}f_j)-Z(S_t f)\to\chi(K)^2
$$
by joint weak continuity and transport. For every fixed $N\ge m$, applying (2) to those snapshots and taking lower limits yields
$$
\liminf_j\inf_{0\le s\le T}D_m(S_s f_j)
\ge \chi(K)^2+\|(I-P_N)S_t f\|_2^2-C_m B^2 N^{-1/(12m+17)} .
$$
Send $N$ to infinity. This proves the lower bound in the time-window formula, with the same sequence for every fixed $m,T$. Taking $T=0$ gives the reverse bound. Finally $\chi(K)=0$ means total boundedness and $K$ is strongly closed by weak closedness. This proves (3). $\square$

## 7. What conservation and steady trajectories leave open

In terms of initial data we obtain
$$
\chi(\Omega_+(\omega_0))^2
\le \sup_{f\in\Omega_+(\omega_0)}D_1(f)
\le D_1(\omega_0)
\le Z(\omega_0)-Z(P_1\omega_0)-6\bigl(H(\omega_0)-H(P_1\omega_0)\bigr). \tag{13}
$$
Indeed $f\preceq\omega_0$ by weak lower semicontinuity and transport. Every competitor for $D_1(f)$ is therefore also a competitor for $D_1(\omega_0)$. On degrees at least two the enstrophy is at least six times the energy in our convention. In particular the final bound is at most $\|(I-P_2)\omega_0\|_2^2$.

Here is the limitation of such information. There exists a weakly compact, even strongly path-connected, set $\mathcal K$ of bounded mean-zero spherical Euler **steady states** with the same energy, zero angular momentum and a common two-level majorant among its own members, such that
$$
\chi(\mathcal K)^2=1-6H_*>0,\qquad H=H_*\text{ on }\mathcal K .
$$
Every individual orbit is constant. This exhibits sharpness for the static estimate and invariants, with no claim of realization by one orbit.

Let $z=x_3$, $Q(z)=(3z^2-1)/2$, choose $0<a<1$, and set $g=aQ$, $H_*=a^2/30$. For even zonal functions, integration reduces to $dz$ on $[0,1]$, and $\int Q=0$, $\int Q^2=1/5$. Such mean-zero functions have zero degree one. They are steady since their velocity is zonal and the weak transport integral of a longitude derivative vanishes.

Partition $[0,1]$ into $n$ equal cells. For $c\in[0,1]$ let $F_{n,c}$ be $+1$ on the left fraction $(1+c\bar Q)/2$ of each cell and $-1$ elsewhere there, with $\bar Q$ the cell average. Extend evenly. This has mean zero and $Z=1$, and depends continuously on $c$ in $L^2$ for fixed $n$. If $c_n\to c$ then $F_{n,c_n}\rightharpoonup cQ$ by cancellation against cell constants and density, averaging general tests over longitude and reflection. Thus $H(F_{n,c_n})\to c^2/30$. The endpoint energies bracket $H_*$ for all large $n$. By continuity choose $c_n$ giving equality. Every cluster value of $c_n$ must equal $a$, hence $f_n=F_{n,c_n}\rightharpoonup g$.

Write $f_n=b_n Q+w_n$ with $w_n\perp Q$. Then $b_n\to a$ and $30H(w_n)=a^2-b_n^2$. Discard finitely many terms so $0<b_n\le a$. Join $g$ to $f_n$ by
$$
p_n(t)=\sqrt{a^2-t^2(a^2-b_n^2)}\,Q+t w_n,\qquad 0\le t\le1 .
$$
This keeps $H_*$ exactly. Relative to $(1-t)g+tf_n$ the added coefficient of $Q$ is nonnegative and bounded above by $2t(1-t)(a-b_n)$. Indeed the difference of the squared coefficients is $2t(1-t)a(a-b_n)$ and the sum of the coefficients is at least $a$ if $b_n\ge a/2$. Thus for sufficiently large $n$ the added term fits in the margin $(1-t)(1-a)$, so $\|p_n(t)\|_\infty\le1$. The union of the retained arcs is $\mathcal K$. It is weakly compact since $p_n(t)\rightharpoonup g$ uniformly in $t$ as $n\to\infty$, and all arcs share $g$. Every member is dominated in convex order by any endpoint $f_n$, by the chord bound on $[-1,1]$ and mean zero.

By (12) the endpoint sequence gives $\chi(\mathcal K)^2\ge1-a^2/5$. Every weak limit in the set has enstrophy at least $6H_*=a^2/5$, so equality follows. Moreover $D_1(f_n)=1-a^2/5$ since $g$ is a feasible competitor attaining the spectral floor. For each fixed $N\ge2$ the squared tails of $f_n$ converge to this very same number, proving that one cannot increase the coefficient of the tail on the left of (2) while retaining an error tending to zero with $N$.

This construction does not produce a counterexample to PC-15705. It shows why even connectedness, the common invariants, domination, and compactness of all individual orbits still leave a dynamical question about which collections of states can occur together as limits.
