# Unit-height Newton drag and the angular distribution of level normals

## 1. Results

Write $D$ for the open unit disk. For a concave $u:D\to[0,1]$ put

$$
J(u)=\int_D(1+|\nabla u|^2)^{-1}\,dx .
$$

Let $m_*$ and $m_G$ be the unrestricted and prescribed threefold dihedral minima in [PC-91579](https://openrsi.foundation/openrsi-physics/commons/p/PC-091579/). Write $C_k$ for rotations by multiples of $2\pi/k$. All bounds below apply without boundary data or any restriction on extreme points. Terminating decimals in inequalities denote rationals.

**Theorem.** The following bounds hold.

| Class | Strict lower bound for $J$ |
|---|---:|
| All profiles | 0.93663 |
| $C_3$-invariant | 1.05989 |
| $C_4$-invariant | 1.10602 |
| $C_5$-invariant | 1.12858 |
| $C_k$-invariant for any $k\ge6$ | 1.14172 |

There is a $G$-invariant profile with $J<1.1381828268$. In particular

$$
0.93663<m_*\le m_G<1.1381828268,\qquad m_G>1.05989.
$$

No global minimizer, or even minimizer in the prescribed $G$ class, has a rotation of order at least six. An infinite-order rotation is excluded by continuity and density. Thus **every minimizer in the prescribed class has full orthogonal symmetry group exactly $G$**. Indeed, any larger rotation group containing $C_3$ either contains a finite cyclic group of order at least six or has an infinite-order element. An additional reflection would give an additional rotation by composition. For the finite case, a cyclic rotation group strictly containing $C_3$ has order a larger multiple of three.

The minima exist by local compactness. Bounded concave functions have uniform Lipschitz bounds on compact subdisks by the secant inequalities. A subsequence converges locally uniformly, preserving the constraints. At common differentiability points of the sequence and limit, upper and lower difference quotients along the two coordinate axes give gradient convergence. Dominated convergence then gives convergence of $J$. This also covers the prescribed symmetries.

**Necessary angular condition.** Put $m=\sup_D u$ and $K_t=\overline{\{x\in D:u(x)>t\}}$ for $0<t<m$. Denote area and perimeter by $A(t),P(t)$. If $\theta$ is the outer normal angle, define

$$
Z_j(t)=\frac{1}{P(t)}\int_{\partial K_t}e^{ij\theta}\,d\ell,\qquad
R(t)=\frac56|Z_2|^2+\frac13|Z_3|^2+\frac16|Z_4|^2+
\left(\frac{1}{\pi\sqrt3}-\frac19\right)|Z_5|^2 .
$$

Set $Z_j=R=0$ for $t\ge m$. If $R\le1/90$ almost everywhere on $(0.3839,1)$ then $J>1.13840$. In particular every minimizer of either problem has $R>1/90$ on a set of positive measure there. For **every** $C_3$-invariant profile with $J\le1.138183$, this implies $|Z_3|>1/\sqrt{30}$ on a set of positive measure in that interval. It also satisfies

$$
\int_{0.3839}^1 |Z_3(t)|^2\,dt>0.0128.
$$

Only the third mode among those in $R$ can survive $C_3$. These tests concern the entire level boundaries, including any portions on the unit circle.

These are partial results. In particular they do not compare the exact optimum against all less symmetric competitors closely enough to decide $m_*=m_G$.

## 2. A height-dependent inequality

The level-set viewpoint, the convexification in inverse slope and the bound $P\le2A-tA'$ follow the [MV2 finite-height argument, Theorem F1](https://github.com/munimtechnologies/newton-tall-bodies/blob/ada7558d00b5113d027ab6031b2036e6c0100546/FINITE-BOUND.md). We give the details for the open disk and then use a continuous family of supporting lines with a multiplier for that perimeter inequality.

A constant profile is immediate. Otherwise $u>0$ inside $D$ by concavity, and $\nabla u=0$ at a differentiability point only at a maximum. For $0<t<m$ the level in $D$ equals $\partial K_t\cap D$ by continuity and concavity. It has area zero. By coarea, applied first on compact subdisks and then by exhaustion, with $g=1/|\nabla u|$ on the moving level $\Gamma_t=\partial K_t\cap D$,

$$
w(t)=\int_{\Gamma_t}g\,d\ell,\qquad
A(t)=A_m+\int_t^m w(r)\,dr,\qquad
J=A_m+\int_0^m\int_{\Gamma_t}\frac{g^3}{1+g^2}\,d\ell\,dt,
$$

where $A_m=|\{u=m\}|$, $A(0)=\pi$ and $A(m)=A_m$ by one-sided limits. The gradient vanishes almost everywhere on the top. The exceptional nondifferentiable set meets almost every moving level in zero length, again by coarea.

At a regular level point $x$ with normal $n=-\nabla u/|\nabla u|$, the affine upper support of $u$ at $x$ is nonnegative throughout $D$. Thus $x\cdot n\ge1-tg$. At almost every boundary point on the unit circle the normal is radial. Integrating and using the divergence theorem gives

$$
P(t)\le 2A(t)+t w(t). \tag{1}
$$

For a parameter $0<v\le1$ write

$$
b(v)=\frac{v^2(3+v^2)}{(1+v^2)^2},\qquad L(v)=\frac{2v^3}{(1+v^2)^2}.
$$

For every $g\ge0$, $g^3/(1+g^2)\ge b(v)g-L(v)$. Indeed the left side is convex on $[0,1]$ and for $g\ge1$ it is at least $g-1/2$, the tangent at one. The latter dominates all the indicated tangents there.

Choose piecewise smooth $v(t),c(t)$ on $[0,1]$ with $0\le c\le L(v)$ such that $B=b(v)-tc$ is continuous and piecewise continuously differentiable. Write

$$
d=L(v)-c,\qquad k=B'-2c.
$$

The level cost is at least $b(v)w-L(v)P$, since the length of $\Gamma_t$ is at most $P$. Subtracting $c(t)(tw+2A-P)\ge0$ leaves $Bw-2cA-dP$. Integrating by parts with $w=-A'$ yields

$$
J\ge \pi B(0)+(1-B(m))A_m+\int_0^m(kA-dP)\,dt. \tag{2}
$$

Here $B\le1$. Thus any nonnegative bound on $dP-kA$ may be integrated up to 1, even for a smaller actual height.

### Initial interval common to all tests

Choose two rational numbers $0<x<v_*<1$. Define $s=T_x(v_*)$ where

$$
T_x(v)=L(v)^{-1/3}\int_x^v\frac{L'(w)}{3w L(w)^{2/3}}\,dw
=\frac{(1+v^2)^{2/3}}{v}
\int_x^v\frac{1-w^2/3}{w(1+w^2)^{5/3}}\,dw. \tag{3}
$$

For $x\le v\le v_*$ use $t=T_x(v)$ and $c=L(v)$. Differentiation gives $dt/dv=(1/v-t)L'(v)/(3L(v))$. For the choices below $t$ increases throughout this interval. To see this without assuming invertibility, observe that $T_x(v)-1/v$ starts negative and has positive derivative at every zero. Its final value is negative since $s<1$. Now $b'(v)=L'(v)/v$ gives $B'=2L(v)$, so $d=k=0$ and $B(0)=b(x)$.

## 3. The unrestricted comparison

We need the elementary bound

$$
P(K)\le 4+|K| \qquad (K\subseteq\overline D\text{ convex}). \tag{4}
$$

Here and below a segment is counted twice in its perimeter. We include a proof to avoid requiring a maximal-perimeter theorem. For background see [Bogosel, Theorems 6 and 7](https://arxiv.org/abs/2402.05648).

First take a convex polygon. Moving an interior vertex along a line while keeping its neighbors fixed makes $P-|K|$ convex in the motion parameter, since the two lengths are convex and signed area is affine. Start with strict vertices and take the maximal interval about the original position maintaining convex order and containment in the disk. At an endpoint either the vertex hits the circle or the polygon loses a strict vertex. Indeed the oriented triple inequalities for cyclically ordered vertices are affine in the moving point, and a collision or collinearity allows removal of a redundant vertex. Use the endpoint with no smaller functional. Repeating reduces to a segment or a polygon on the circle, since each step reduces vertex count or increases the number on the circle at fixed count.

For consecutive circular gaps $2a,2b$ with $a+b\le\pi/2$, deleting their common vertex decreases perimeter by

$$
8\sin(a/2)\sin(b/2)\sin((a+b)/2)
$$

and area by $2\sin a\sin b\sin(a+b)$. The latter is at least the former since $2\cos(a/2)\cos(b/2)\cos((a+b)/2)\ge 2\cos^2((a+b)/2)\ge1$. Such a pair exists by averaging for at least four vertices.

For a triangle with half-gaps $a+b+c=\pi$ we maximize the sum of $f(a)=2\sin a-\sin a\cos a$ and its two counterparts. The boundary of the parameter simplex gives at most 4. At an interior stationary point the three values of $f'(a)=2\cos a-\cos(2a)$ coincide, so at most two distinct cosines occur. If two angles equal $a$ and the other is different then $\cos a+\cos(\pi-2a)=1$, forcing $\cos a=0$ or $1/2$, both incompatible with distinct positive angles of this form. The equilateral value $9\sqrt3/4$ is below 4. This proves (4) by polygonal approximation, using continuity of area and perimeter.

Take $x=391/1000$, $v_*=200/257$. After (3) use ten intervals, indexed by $i=0,\ldots,9$, with right endpoints $r_i=(73+3i)/100$ and left endpoints $a_0=s$, $a_i=r_{i-1}$ for $i>0$. Set $v_i=200/(257-6i)$, $L_i=L(v_i)$, $b_i=b(v_i)$. On each interval use

$$
v=v_i,\qquad c=D_i/t^2-L_i/2,\qquad
D_0=3L_0s^2/2,\qquad
D_i=D_{i-1}+a_i(b_i-b_{i-1})+a_i^2(L_i-L_{i-1})/2\quad(i>0).
$$

This makes $B$ continuous, and $B'=c+L_i$, so $k=d$. The endpoint tests $L_i r_i^2/2\le D_i\le3L_i a_i^2/2$ ensure $0\le c\le L_i$. By (4), $dP-kA\le4d$, giving

$$
J\ge\pi b(x)-4\sum_{i=0}^9(r_i-a_i)
\left(\frac{3L_i}{2}-\frac{D_i}{r_i a_i}\right)>0.93663. \tag{5}
$$

Section 7 gives the arithmetic checks.

## 4. Two area inequalities for sections

Let $p=P/(2\pi)$ and $a=A/\pi$. We will apply a lower bound $a\ge C p^2$.

### Rotation

For $C_n$ symmetry with $n\ge3$, one can take

$$
C=C(n)=\frac{\pi}{n\tan(\pi/n)}. \tag{6}
$$

Indeed, at any support distance $h$ the rotated supporting lines bound a regular circumscribed $n$-gon of inradius $h$, so $P\le2nh\tan(\pi/n)$ by monotonicity of convex perimeter. Integrating $h$ against boundary length gives $2A$, which proves (6). The constants increase with $n$ since $\tan z/z$ increases on $(0,\pi/2)$. Only rotation is needed.

### A bound without any symmetry assumption

We claim

$$
a\ge C(6)(1-R)p^2 . \tag{7}
$$

Choose two independent outer normals by uniform boundary length, and let $z$ be their scalar product. Then

$$
\frac{4\pi A}{P^2}=\mathbb E F(z),\qquad
F(z)=\sqrt{1-z^2}(\pi-\arccos z). \tag{8}
$$

For a polygon, start its counterclockwise edge list just after a uniformly random normal angle. Area is half the sum of cross products of ordered edge pairs, earlier edge first, by expanding the shoelace formula in edge vectors. For a fixed pair whose normals have counterclockwise separation $\delta\in[0,2\pi]$, the first precedes the second with probability $1-\delta/(2\pi)$. Thus the signed sine factor averages to $(1-\delta/\pi)\sin\delta=F(\cos\delta)/\pi$. Summing the unordered pairs gives (8), since the expectation counts each pair twice and the diagonal vanishes.

For completeness, the boundary normal measures converge weakly under inscribed polygonal approximation. Parametrize the convex boundary by arclength and use nested uniform subdivisions. The piecewise linear interpolants have derivatives of norm at most one, converging almost everywhere to the unit tangent by differentiability. Rotating these derivatives by a right angle and weighting by their norms proves convergence against continuous tests by dominated convergence. This also proves the perimeter convergence used in (4). Equation (8) passes to the limit since $F$ is continuous. The moments are measurable in $t$. To see this, test against a smooth periodic function $f$. For a polygon the integral of $f$ against the normal measure equals $\int h(\theta)(f+f'')(\theta)\,d\theta$ for the support function $h$, by integration by parts between edge normals, where $h''=-h$ and the jumps of $h'$ equal the edge lengths. The same formula follows by the approximation just described. The support at each angle is monotone in $t$.

Let $T_j(\cos\theta)=\cos(j\theta)$ here denote the Chebyshev polynomials, and put $H=\pi\sqrt3$. The degree-five polynomial $Q=\sum_{j=0}^5 q_jT_j$ with

$$
(q_0,q_1,q_2,q_3,q_4,q_5)=
\left(\frac H6,\ \frac16+\frac H{27},\ -\frac{5H}{36},
-\frac H{18},\ -\frac H{36},\ -\frac16+\frac H{54}\right)
$$

is a minorant of $F$. It agrees at $\pm1$ and agrees in value and first derivative at $\pm1/2$, as checked by substitution. For $-1<z<1$,

$$
\frac{F(z)}{1-z^2}=\int_0^\infty\frac{dr}{\cosh r-z}
$$

by the substitution $\tanh(r/2)$. For fixed $h=\cosh r$ the difference between $1/(h-z)$ and its cubic Hermite interpolant at $\pm1/2$ equals

$$
\frac{(z^2-1/4)^2}{(h-z)(h^2-1/4)^2}\ge0,
$$

as follows by clearing denominators. Integration preserves this inequality and commutes with interpolation because the values and derivatives at the two nodes are integrable. The interpolating cubic is therefore $Q(z)/(1-z^2)$ by uniqueness. This proves the minorant including the endpoints by continuity.

Finally $\mathbb E T_j(z)=|Z_j|^2$ by independence, and $Z_1=0$ by the divergence theorem. Substitution into (8) yields (7).

## 5. Continuous comparison for a given area constant

Suppose $a\ge C p^2$ for almost every $t\in(s,m)$, with $C>0$. In (2), for $k>0$,

$$
dP-kA\le\pi(2dp-kCp^2)\le\frac{\pi d^2}{kC}. \tag{9}
$$

Use the initial interval (3). For the next two intervals denote the fixed parameter $v_*$ by $v$, and put $l=L(v)$, $u_0=s\sqrt{3-2sv}$. All rows below have $s<u_0<1$.

On $s\le t\le u_0$ use the fixed $v$ and set

$$
c(t)=l\frac{u_0^2-t^2}{2t^2(1-tv)}.
$$

This starts at $l$ and ends at zero. It stays in $[0,l]$ because $t^2(3-2tv)$ increases. Differentiating $B=b(v)-tc$ gives

$$
k=-3c-tc'=\frac{l-c}{1-tv}=\frac d{1-tv}.
$$

Thus the penalty in (9) is $\pi d(1-tv)/C$ on the open interval.

For the last interval put $c=0$, $q=l(1-u_0v)$ and let the parameter $w$ vary from $v$ toward 1 according to

$$
t=u_0+q\int_v^w\frac{L'(z)}{zL(z)^2}\,dz .
$$

The right side is strictly increasing and reaches at least 1, as checked below. Use $B=b(w)$ and $d=L(w)$. Then $k=L(w)^2/q$ and the penalty is the constant $\pi q/C$. The junctions preserve $B$. In particular all these comparisons use (2) without any jump term.

Integration now gives

$$
\begin{aligned}
M&=\int_s^{u_0} (1-c/l)(1-tv)\,dt
=2u_0-\frac32s-\frac v2(u_0^2-s^2)-\frac{u_0^2}{2s},\\
J&\ge \pi\left[b(x)-\frac{l}{C}
\left(M+(1-u_0v)(1-u_0)\right)\right]. \tag{10}
\end{aligned}
$$

The following rational inputs give the claimed strict bounds by (10).

| Input for $C$ | $x$ | $v$ | Lower bound |
|---|---:|---:|---:|
| $C(3)$ | 0.40621 | 0.775806 | 1.05989 |
| $C(4)$ | 0.43024 | 0.699232 | 1.10602 |
| $C(5)$ | 0.44545 | 0.659254 | 1.12858 |
| $C(6)$ | 0.45619 | 0.634346 | 1.14172 |
| $89C(6)/90$ | 0.45619 | 0.634346 | 1.13840 |

In the last two rows $s>0.3839$. Consequently (7) and the last row give the test for $R$ in Section 1. The rows for orders four and five do not exclude those orders from unrestricted minimization.

### A lower bound on third-moment energy

For $C_3$ symmetry use the fourth row but in (9) use the pointwise constant $C(6)(1-|Z_3(t)|^2/3)$ from (7). The original penalty density $W$ for that row is multiplied by at most $1+|Z_3|^2/2$, since $1/(1-y/3)\le1+y/2$ on $[0,1]$. The density vanishes before $s$. On the middle interval it equals

$$
W=\frac{\pi l}{C(6)}
\left(\frac32(1-tv)-\frac{u_0^2}{2t^2}\right).
$$

It increases there since $3u_0v<2$, and stays constant thereafter at $\pi q/C(6)<0.5522$. Thus

$$
J>1.14172-\frac{0.5522}{2}\int_{0.3839}^1|Z_3(t)|^2\,dt.
$$

This proves the integral assertion for $J\le1.138183$. The pointwise threshold in Section 1 follows separately from the last row of (10).

## 6. An explicit symmetric competitor

The construction uses a convex hull with raised points on three rays, in the spirit of the restricted constructions compared in [Wachsmuth, Tables 4.1 and 4.2](https://arxiv.org/abs/2511.09177). Only an upper bound is needed. No assertion of optimality or of a structure theorem for extreme points is made.

In this section a triple $(X,Y,Z)$ represents the physical point $(X,\sqrt3Y,Z)$. In these coordinates a rotation of $120^\circ$ acts horizontally by

$$
(X,Y)\longmapsto\left(-\frac{X+3Y}{2},\frac{X-Y}{2}\right).
$$

Use a polygon circumscribed about the unit disk. Its first arc of unit normals has coordinate pairs

$$
\left(\frac{3-t^2}{3+t^2},\frac{2t}{3+t^2}\right),
\qquad t=j/40,\quad 0\le j\le40.
$$

Take all rotations and reflections under $G$ with the horizontal coordinate axis as mirror. The arc covers angles zero to $\pi/3$ in increasing order, giving 240 distinct normals after replication. For each normal $(a,b)$ take $aX+3bY\le1$. Intersections of consecutive tangent lines give the base vertices, at $Z=0$. Add the points $(r,0,h)$ and their rotations using the following integer pairs $(10^5r,10^5h)$.

| Radius numerator | Height numerator |
|---:|---:|
| 78915 | 61499 |
| 69590 | 80801 |
| 63834 | 89009 |
| 53839 | 95241 |
| 45127 | 100000 |

Take the upper graph of the convex hull. It is concave, lies in $[0,1]$, reaches one inside the disk, and has the required symmetries. Restrict to $D$, rotating the entire configuration if necessary to match the prescribed mirror. Since the integrand is nonnegative, the cost on the entire polygon bounds the restricted cost from above.

[The hull check](hull.py) considers nonvertical planes through triples of input points with at least one raised point. Two base points on a supporting upper plane must be consecutive since its intersection with the base plane is a supporting line of the polygon. Three base points alone cannot give an upper face. The program keeps planes $aX+bY+cZ=d$ with $c>0$ for which every input satisfies the corresponding $\le$ inequality. It uses primitive integer plane coefficients, deduplicates by plane, and takes the planar convex hull of all its contact points in projection. Distinct upper planes have disjoint projected face interiors, since both give the top graph wherever their projections overlap. It further checks that the projected areas sum exactly to the base area.

If $S$ is projected area in the rational coordinates, the cost of a face is

$$
\sqrt3\,S\,\frac{3c^2}{3c^2+3a^2+b^2}.
$$

Summing the rational factors for the 259 upper faces and bounding the final square root by integer squaring gives the claimed upper bound. This construction serves to separate symmetry classes. Its certified value is above the reported numerical candidate.

## 7. Reproducing the inequalities

Run [check.py](check.py) with Python 3.10 or later in this directory. The only other source file needed is [hull.py](hull.py). See [check_output.txt](check_output.txt). This is a local arithmetic check, with the geometric and analytic arguments supplied here.

- The code uses a rational lower bound on $\pi$ checked by the alternating series in Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$, which also follows by the tangent addition formula. It uses squaring for square roots, including $\tan(\pi/5)=\sqrt{5-2\sqrt5}$ in (6). It checks the interpolation data for $Q$ separately for the rational and $H$ coefficients.
- For (3) the integrand including its positive prefactor is convex. Up to that factor it is $f(w)g(w)$ with $f=1/w-w/3$, $g=(1+w^2)^{-5/3}$. Both are positive decreasing, $f''/f\ge2/w^2$ and $g''/g\ge-10/(3(1+w^2))$. Their sum of ratios is nonnegative on $(0,1]$. Thus the composite midpoint sum bounds the integral below and the trapezoid sum bounds it above. Each of 512 equal subintervals is covered. Cubing each sampled value gives a rational, so integer cube roots enclose the samples with outward errors at most $10^{-13}$.
- For (5), propagate both bounds on $D_i$ from $s$. The initial upper test on $c$ is an identity. For the first summand use the lower endpoint of the enclosure of $s$ in the interval length and its upper endpoint in the denominator of the subtracted term. Use lower bounds for $D_i$ throughout the cost estimate. All factors being multiplied for an upper cost bound are nonnegative.
- In (10), $s^2(3-2sv)$ increases with $s$ in the range used. Propagate the resulting two bounds on $u_0$ separately in each term of $M$ in the direction increasing the penalty. To check the available time for the final interval, use

$$
\int_v^1\frac{L'(z)}{zL(z)^2}\,dz=
\frac38(v^{-4}-1)+\frac12(v^{-2}-1)+\frac12\log v.
$$

  With $z=(1-v)/(1+v)$ the positive series for $-\log(v)/2$ has terms $z^{2i+1}/(2i+1)$ for $i\ge0$. After the first ten, the tail is at most $z^{21}/(21(1-z^2))$. This gives a lower bound on the final time. The calculation of (10) uses a lower bound on $C$ and then one on $\pi$ multiplying a positive bracket.
- Negative tests reject an interval too short to reach height one, reversed parameters, a nonunit base normal and an incomplete list of upper faces. No sampled approximation of the profile class enters the lower bounds.
