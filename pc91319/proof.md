# Five inverse images at high speed and the boundary of attainable velocity clouds

**A partial result for Physics Commons PC-91319**

## 1. Results

Use exactly the normalization of Zhang and Cui [1]. The potential, trajectories and terminal map are

$$
 U(X)=\int_0^\infty\prod_{i=1}^3(X_i^2+s)^{-1/2}\,ds,\qquad
 X''=F(X)=-\nabla U(X),\quad X(0)=X'(0)=a,\quad V(a)=X'(\infty).
$$

We count positive labeled inputs for a fixed $0<b_1<b_2<b_3$, with no quotient by scale. Set

$$
 B=|b|,\qquad p=b/B,\qquad h=B^{-3},\qquad
 p_*=(1,1,1)/\sqrt3 .
$$

Vector norms are Euclidean. Order inequalities for vectors are componentwise. All unspecified constants in estimates are local or uniform on the compact parameter ranges indicated. Auxiliary arguments allow ties and one zero initial radius. Such zero-radius inputs are always excluded from the count.

**Theorem 1 (sharp high-speed bound).** For every $\eta>0$, for all sufficiently large $B$ depending only on $\eta$, every target with $\min p_i\ge\eta$ has at most **five** inverse images. All its inverse images are regular. No lower bound on any speed difference is required. The bound is attained on open sets of strictly triaxial targets at arbitrarily large speeds.

More precisely, one inverse image has $a/B$ near $p$, at most one has $B^2a$ bounded, and there is at most one further input for each choice $i$ of a very long axis. The latter has two exponentially short axes relative to it. Throughout a sufficiently small fixed neighborhood of $p_*$ the first two inputs both exist, and the exact count there is

$$
 M(Bp)=2+\sum_{i=1}^3 {\bf 1}\{|p_j-p_k|<W_h(p_i)\},
 \qquad \{i,j,k\}=\{1,2,3\}.                                      \tag{1}
$$

The same three indicators count the extra long-axis inputs throughout the stated compact range. The positive width $W_h$ is defined by a single limiting shape with one zero radius in Section 6. Equality with the width is excluded. Uniformly on compact subintervals of $0<s<1$,

$$
 \begin{aligned}
 \phi(s)&=s(1-s^2)/4,\qquad v(s)=\sqrt{(1-s^2)/2},\\
 C(s)&=4\int_0^1\frac{dr}{s(1-r^2)+v(s)(1+r^2)},\\
 W_h(s)&=4s\exp\left(-\frac{\phi(s)}h+
                 \frac{\phi'(s)C(s)}s\right)(1+o(1)).
 \end{aligned}\tag{2}
$$

In particular, on compact sets of positive directions with separated components the bound is two. Near $p_*$ all four counts $2,3,4,5$ occur on open sets at every sufficiently large scale. The transition occurs on the **normalized** gap scale $(4/\sqrt3)\exp[-B^3/(6\sqrt3)]$ there, in the precise sense of Section 6.

For a further localization, any sequence of strictly ordered targets with $B\to\infty$ and $M(b)>5$ must approach the two-point set of directions

$$
 \{(0,0,1),\ (0,1/\sqrt2,1/\sqrt2)\}.
$$

**Theorem 2 (all speeds).** Let $\mathcal R$ be the image of the positive octant, allowing equal velocities. Its closure in the positive velocity octant is upward closed. The open segment between any two distinct points of the closure lies in the interior of $\mathcal R$. Every attainable target has a unique coordinatewise greatest input. This input has strictly larger gaps in the same order for each pair of unequal terminal speeds. The other inputs are pairwise incomparable in coordinatewise order. The greatest input is regular in the interior. Every *attained* boundary point has a single preimage, a corank-one fold. In a full neighborhood its multiplicities are $0,1,2$ on the exterior, boundary and interior respectively.

At any speed there is also the explicit exclusion test (F) in Section 2 for pairs of inputs and critical points. The boundary assertion counts even remote inputs. An unattained boundary point may come from a vanishing initial radius and is not asserted to be a fold. Theorems 1 and 2 leave the general eight-versus-nine question open. The open set with at least eight inputs in [1] is fully compatible with them.

## 2. Ingredients and compactifications

We give the analytic details to specify the use of [1]. Its Section 2 gives, for $n$ uniform on the sphere, $Q_i=1-n_i^2$ and $D=Q\cdot X$,

$$
 U=4\,\mathbb E D^{-1},\quad F_i=4\,\mathbb E Q_iD^{-2},\quad
 H_{ij}=\partial_{ij}U=8\,\mathbb E Q_i Q_jD^{-3}.                    \tag{3}
$$

For a short derivation, write $U=2R_F(X_1^2,X_2^2,X_3^2)$ using the defining integral of the symmetric elliptic integral. Duplication [2] gives $U=4R_F(l_2l_3,l_1l_3,l_1l_2)$ with $l_i=\sum_{j\ne i}X_j$. The Gaussian integral of $\exp(-\sum d_i x_i^2)/|x|^2$ in spherical coordinates and by Laplace integration gives $R_F(d)=\mathbb E(\sum d_i n_i^2)^{-1/2}$. For the duplicated arguments the quadratic expression is the determinant of $\operatorname{diag}(l_i)$ restricted to $n^\perp$. The reciprocal square root of this determinant is the circle average of the reciprocal restricted quadratic form, by diagonalization and a tangent substitution. Averaging those circles gives (3).

Each $F_i$ is strictly convex as a scalar function of the full vector, by the positive weights and the span of $Q$. All entries of $H$ are positive, $H$ is positive definite, and $H$ is convex in quadratic-form order. Also, as in [1],

$$
 F_i-F_j=-(X_i-X_j)K_{ij},\qquad K_{ij}=16\,\mathbb E(n_i^2 n_j^2 D^{-3}).   \tag{4}
$$

This follows by integrating the infinitesimal rotation $n_i\partial_{n_j}-n_j\partial_{n_i}$ applied to $n_i n_j D^{-2}$.

The minimum of $D$ over directions is the smallest pair sum. Thus (3) is smooth even across a face with just one zero radius. We use the extension to

$$
 \mathcal A=\{a\ge0\mid a_i+a_j>0\text{ for all }i\ne j\}.
$$

The continuation at a zero uses (3) from the positive side. The force is strictly positive there. With initial velocity $\gamma a$, $\gamma\ge0$, velocities increase to positive limits and

$$
 |X'(\infty)|^2=\gamma^2|a|^2+2U(a).                               \tag{5}
$$

Indeed conservation bounds all velocities and the radii grow at least linearly after a finite time. In particular $H(X)=O((1+t)^{-3})$. The terminal map is smooth locally in the initial data and parameters, including at a face. To see this, on a small tube of relative radius $\delta(1+t)$ about a fixed trajectory the force derivatives of order $k$ are $O((1+t)^{-2-k})$. For small initial perturbations, divide the twice integrated difference equation by $1+t$ and use Gronwall with integrable weight $(1+t)^{-2}$ to stay in the tube. The same estimate on differentiated equations bounds position variations by $O(1+t)$, inductively for each fixed order. The differentiated accelerations are integrably bounded. This also works near the free trajectories $(1+t)c$ for $c\in\mathcal A$ with a force coefficient tending to zero.

For $\gamma=1$, bounded terminal speeds imply bounded inputs by (5), and two radii cannot tend to zero together. In fact $D\le m+L(1-n_i^2)$ for the complementary sum $m$ and radius $L=a_i$, so $U$ diverges if $m\to0$ and $L$ stays bounded. Thus the extended map on $\mathcal A$ is proper over compact positive targets and its image is the relative closure of $\mathcal R$.

### A quadratic-form comparison

We use the ground-state identity behind Appendix A of [1]. For two trajectories $X,Y$ with the same terminal vector and initial rule, put $Z=Y-X$, $d=Z(0)$ and

$$
 A(t)=\int_0^1 H(X+\theta Z)\,d\theta,\qquad Z''=-AZ.
$$

Then $Z$ is bounded and $Z'=O((1+t)^{-2})$. Indeed $Z=O(1+t)$ first gives $Z'=O(1/t)$ by integrating from infinity, then $Z=O(\log(2+t))$, then an integrable derivative and the claimed bounds. This works equally for a Jacobi field with zero terminal derivative, taking $A=H(X)$.

For bounded absolutely continuous $f$ with $f(0)=0$, $f=O(t)$ at zero and square-integrable derivative, write $\mathcal Q_A(f)=\int_0^\infty (|f'|^2-f^TAf)\,dt$. For $w=X'$ and $g_i=f_i/w_i$, integration by parts using $w''=-H(X)w$ gives

$$
 \mathcal Q_{H(X)}(f)=
 \int_0^\infty\left(\sum_i w_i^2(g_i')^2+
 \sum_{i<j} H_{ij}(X)w_iw_j(g_i-g_j)^2\right)\,dt .
$$

The boundary terms $\sum f_i^2 w_i'/w_i$ vanish even when some $w_i$ start at zero, since these start linearly. Apply the identity first away from the endpoints. Since $A\preceq(H(X)+H(Y))/2$, we have $\mathcal Q_A(f)\ge0$. For $\gamma>0$ equality requires $f=0$, since equality for $X$ requires a common constant multiple of $w$ and some $w_i(0)>0$.

Two consequences will be useful.

* At rest ($\gamma=0$) the map is injective **and has nonsingular derivative** throughout $\mathcal A$. For two solutions, or for a Jacobi field in the kernel, $\int AZ=0$ and $\mathcal Q_A(Z)=0$ by integration. Hence $\mathcal Q_A(Z-d)=-\int d^TAd\ge0$, forcing $d=0$. This extends the rest argument of [1] to its differential and to the faces.
* For $\gamma=1$, if $d\ge0$ then $Z\ge0$ at every time. In fact multiplying $-Z''=AZ$ by the componentwise negative part $Z_-=\max(-Z,0)$ gives $\mathcal Q_A(Z_-)=-\int Z_-^T A Z_+\le0$. Use the strict case above. Thus order at the initial time lifts to order along the full trajectories for a common target.

### A finite-scale exclusion test

There is a quantitative restriction even in the part of the image where the total count is unknown. Let $S(x)$ be the sum of its two largest coordinates. For any two different inputs $a,c$ with the same terminal velocity $b$, put $d=c-a$. Then

$$
 4\,\mathbb E\frac{(Q\cdot d)^2}{(Q\cdot a)(Q\cdot c)(Q\cdot b)}
 < |d|^2,\qquad
 S(a)S(c)S(b)>8/15.                                                  \tag{F}
$$

Both inequalities also hold with $c=a$ if $0\ne d\in\ker DV(a)$ is used in the first. In particular the region $S(a)\le\sqrt{8/(15S(b))}$ contains at most one input for $b$, and any such input is regular.

Indeed, in the comparison above with $\gamma=1$, use $X(0)=a$, $Y(0)=c$ or the corresponding kernel field. Integration gives $\int AZ=d$ and $\mathcal Q_A(Z)=-|d|^2$. Since $(Z-d)'(0)=d\ne0$, strict positivity gives

$$
 0<\mathcal Q_A(Z-d)=|d|^2-\int_0^\infty d^T A(t)d\,dt .
$$

Every component of the velocity stays below its terminal value. Thus $X(t)\le a+tb$ and $Y(t)\le c+tb$. In (3) replace the denominators along the chord by these upper bounds. Integrating $8/(\alpha+t\beta)^3$ in time gives $4/(\alpha^2\beta)$, and integrating $((1-\theta)u+\theta v)^{-2}$ on $[0,1]$ gives $1/(uv)$. This proves the first inequality of (F). Now $Q\cdot x\le S(x)$ and the smallest eigenvalue of $\mathbb E QQ^T$ is $2/15$, since its diagonal entries are $8/15$ and its off-diagonal entries $2/5$ by spherical symmetry and $\mathbb E n_i^4=1/5$. This gives the second inequality.

## 3. Global geometry and multiplicity at the boundary

Here $\gamma=1$. Write $Gf(t)=\int_0^\infty (1+\min(t,s))f(s)\,ds$. Integration using both endpoint conditions gives the exact fixed point formulation

$$
 X=T_bX,\qquad T_bY=(1+t)b-GF(Y).
$$

The operator preserves order and is concave componentwise. If there is a lower function $L\le T_bL$ in the nonnegative cone with pair sums bounded below by $c(1+t)$, iteration from $(1+t)b$ decreases to a solution dominating $L$. Indeed $L\le(1+t)b$, and dominated convergence applies for each $t$ because $F(L)=O((1+t)^{-2})$. The integral equation then gives the two endpoint conditions. The same iteration dominates every solution for this target. In particular there is a greatest solution in the extended domain for every target in the closure. Increasing the target preserves existence. If there is a positive input, the greatest one is positive as well.

For $b_i>b_j$ the starting upper function has the same strict order. By (4), whenever $Y_i>Y_j$ throughout, $(T_bY)_i-(T_bY)_j>(1+t)(b_i-b_j)$. The limit retains the weak bound, and its fixed point equation makes it strict. In particular the greatest input satisfies $a_i-a_j>b_i-b_j$.

Let $X_1,X_2$ be different solutions, possibly for different targets $b^{(1)},b^{(2)}$ in the closure. For a nontrivial convex combination $Y$ of the paths and the matching combination $b$ of targets, strict convexity of each $F_i$ gives

$$
 T_bY-Y\ge\delta{\bf 1}
$$

for some $\delta>0$ independent of $t$, since the kernel is at least one and the Jensen gap is positive on an interval. A zero component of $Y(0)$ is harmless. To see that $b$ is an **interior** target, use, for small $e>0$,
$L(t)=Y(t)-2e(t-1)_+{\bf 1}$ for all components. The delay keeps $L$ nonnegative even with an initially zero component, since $Y_i(1)>0$ and $Y_i'(1)>0$ for every $i$. Pair sums remain bounded below by $c(1+t)$. The derivative bound on $F$ gives
$G|F(L)-F(Y)|\le C e(1+\log(1+t)){\bf 1}$ componentwise. Consequently

$$
 T_{b-e{\bf 1}}L-L\ \ge\
 [\delta+e(2(t-1)_+-(1+t))-Ce(1+\log(1+t))]{\bf 1}>0
$$

for sufficiently small $e$, since the coefficient of $e$ is bounded below. Iteration yields a solution strictly positive at zero, also for every higher target. Thus the open segment assertion holds, and a boundary target has only one extended solution.

For the order constraint, suppose $Y<X$ in the sense of different, ordered initial inputs for a common target. By Section 2, $D_0=X-Y\ge0$ at all times. Define $\mathcal B f=G(H(X)f)$. Strict convexity now gives $D_0\ge\mathcal B D_0+\delta{\bf 1}$ with $\delta>0$. If $X$ were not greatest, the difference $E$ of the greatest trajectory and $X$ would satisfy $0\le E\le\mathcal B E$ by the tangent inequality at $X$. Both differences are bounded by Section 2. Taking $r=\sup_{i,t} E_i/(D_0)_i>0$ gives $E\le r(D_0-\delta{\bf 1})$, contradicting the supremum since $D_0$ is bounded. This proves the antichain assertion.

Finally let $X$ be greatest with positive input. A nonzero Jacobi field $Z$ in the kernel of $DV$ satisfies $Z=\mathcal B Z$ and is bounded. If it has both signs among all components and times, then $\mathcal B|Z|-|Z|\ge\delta{\bf 1}$ for some $\delta>0$. Indeed both positive and negative parts contribute uniformly to each component by strict positivity of $H$ and the kernel. Hence $X+e|Z|$ is a lower function strictly above $X$ somewhere for small $e>0$. The Taylor remainder after applying $G$ is uniformly $O(e^2)$ by boundedness of $Z$ and the $(1+t)^{-4}$ second derivative bound on $F$. This contradicts greatestness. Every nonzero kernel field therefore has one sign and, after choice of sign, is strictly positive with all components bounded below by a positive constant, by its integral equation. The kernel has dimension at most one by taking a linear combination vanishing in one component at zero.

For such a positive $Z$, write $\zeta=Z(\infty)>0$. For any other trajectory $Y$ with terminal vector $c$, integration of the Wronskian with $Y-X$ gives

$$
 \zeta\cdot(c-b)=
 \int_0^\infty Z^T[F(Y)-F(X)+H(X)(Y-X)]\,dt>0.                       \tag{6}
$$

The initial term is zero by the common Robin condition, and $Z'=O((1+t)^{-2})$ kills the endpoint term containing $Y-X$. The right side is strictly positive for distinct paths by strict convexity of each force component. Thus a singular greatest input can occur only on the boundary. Conversely a positive input mapping to a boundary target is singular by the inverse function theorem. Formula (6), or the corresponding variational equation, gives $\zeta^T DV=0$ and, for $d=Z(0)$,

$$
 \zeta\cdot D^2V[d,d]=
 \int_0^\infty Z^T D^2F(X)[Z,Z]\,dt>0.
$$

The uniform derivative estimates in Section 2 justify the expansion. Solve two independent output equations by the implicit function theorem. In the remaining scalar coordinate along the kernel the first derivative vanishes and the second is strictly positive after projection on $\zeta$. Its unique nearby minimum depends smoothly on the two other outputs. This gives the fold and the local counts. Properness on $\mathcal A$ and uniqueness even there exclude any further solutions approaching this target. This proves Theorem 2.

## 4. All possible high-speed limits

Use $Y(\tau)=B^2 X(\tau/B^3)$, with initial data $A=B^2a$, $Y'(0)=hA$, force $F$, and terminal vector $p$. Thus

$$
 h^2 |A|^2+2U(A)=1.                                                 \tag{7}
$$

We argue along arbitrary sequences $h\downarrow0$, extracting converging directions. Statements uniform on a compact set follow by contradiction with such sequences.

**Bounded inputs in these coordinates.** If $A$ stays bounded, any limit belongs to $\mathcal A$ by (7) and gives the limiting direction under the rest map. There is at most one such limit by Section 2. In a neighborhood it continues uniquely and regularly by the implicit function theorem, allowing extension across one face. Only a positive continuation counts. For directions near $p_*$ the limit at $p_*$ is the positive spherical input $A=(4,4,4)$, so this branch exists uniformly on a smaller fixed neighborhood.

**Unbounded inputs.** Let $L=\max A_i\to\infty$, choose its index and call this coordinate $z$, the others $x,y$. Set

$$
 \epsilon=1/L,\qquad q=hL,\qquad (z,x,y)(t)=Y(Lt)/L
$$

in this labeling. Now acceleration is $\epsilon F$, initial velocity is $q$ times position, terminal norm is one, and $z(0)=1$. Write $\rho=x(0)+y(0)$.

If $\rho$ stays bounded below, the potential of this rescaled input is bounded. Equation (7) implies $q$ is bounded below, and the limit is free motion. Equivalently $c=a/B=hA$ lies in a compact subset of $\mathcal A$ and $X(t)/B$ has initial position and velocity $c$ and force $hF$. The terminal map in $c$ at $h=0$ is the identity. Hence $c\to p$ in the sense $|c-p|\to0$, with one regular local inverse. For compact positive directions this gives exactly one such input. Local uniqueness is uniform by subsequences. We call it the free branch.

Suppose instead $\rho\to0$. If $q\to1$ the long terminal component tends to one, so the other two vanish. For $q\to q_0<1$ we show that the limiting terminal vector in this labeling is

$$
 (q_0,v(q_0),v(q_0)).                                               \tag{8}
$$

Here the case $q_0=0$ is included. To track the limit and its derivatives we record force bounds. Write
$m=x+y,\ d=x-y,\ u=z',\ w=m'$, $S=F_x+F_y$, $K=K_{xy}$. With $r=|n_z|$ uniform on $[0,1]$ and $\omega=1-r^2$,

$$
 D=m+z\omega-x n_x^2-y n_y^2,\qquad
 S=4\,\mathbb E(2-\omega)D^{-2}.
$$

Uniformly for $z$ in compact positive intervals and $0<m\le1$, $|d|\le m$, one has $D\asymp m+\omega$. In particular for small $m$,

$$
 \begin{aligned}
 U(1,x,y)&=2\log(4/m)+O(m(1+|\log m|)),\\
 F_x,F_y&\asymp 1/m,\qquad P:=mS\asymp1,\\
 |U|+|F_z|+|K|&\le C(1+|\log m|).
 \end{aligned}\tag{9}
$$

For the first line compare $D$ to $m+\omega$ at $z=1$. The error in the reciprocal is bounded by $Cm\omega/(m+\omega)^2$. The comparison integral is $4\operatorname{arctanh}(1/\sqrt{1+m})/\sqrt{1+m}$. For the rest integrate using density $1/(2\sqrt{1-\omega})$, bounded near zero, and $n_x^2 n_y^2\le\omega^2/4$. The lower bounds for $F_x,F_y$ follow by restricting to small $\omega$.

We will also use the following differentiated bounds in coordinates $(z,m,d)$. For $U,F_z,K$, each of $\partial_z,\partial_d,m\partial_m$ obeys the same logarithmic upper bound as in (9). For $P$ all three are $O(1)$. This follows directly under the integral since $|\partial_zD|,|\partial_dD|\le\omega$ and $m|\partial_m D|\le m$. These bounds remain valid for $m$ up to one by compactness away from zero.

By energy and (9), $\epsilon\log(1/\rho)\to(1-q_0^2)/4>0$. Up to the first $m=\sqrt\rho$ and while $t\le1$, we have $1\le z\le2$ and $m''\ge c\epsilon/m$. The hitting time is at most $C\sqrt{\rho/\epsilon}=o(1)$ by using $m\le\sqrt\rho$. At that time $w$ is bounded below by a positive constant by integrating $w m''\ge c\epsilon w/m$. Both short velocities are then bounded below, by comparability of their accelerations and small initial velocities. Up to the hitting time the integral of $F_z$ is $O(\sqrt{\rho/\epsilon}(1+|\log\rho|))$. After it, (9) gives an integrable logarithmic bound near time zero measured from the hit, and thereafter both short axes grow at least linearly, giving an integrable quadratic tail by (3). Thus $u(\infty)=q+O(\epsilon)$.

For $d''=-\epsilon Kd$ the energy $d'^2+\epsilon Kd^2$ decreases since $K$ decreases in time. Initially it is $O(\rho^2)$ by (9). Hence the two short terminal velocities coincide in the limit, proving (8) by energy and positivity.

For compact positive directions, every escaping sequence outside the free branch with $\rho\to0$ therefore has $q$ in a compact subinterval of $(0,1)$. The remaining task is to count these extremely thin inputs without losing control of their exponentially small splits.

## 5. Uniform control of a thin input, including its split derivative

Fix any closed interval $I\subset(0,1)$ with nonempty interior, and work uniformly for $q\in I$, $-1\le\sigma\le1$. In the coordinates of Section 4 let

$$
 (z,x,y)(0)=(1,\rho(1+\sigma)/2,\rho(1-\sigma)/2),\qquad
 \epsilon=h/q .
$$

Use the unique small solution $\rho=\rho_h(q,\sigma)$ of

$$
 1=q^2(1+\rho^2(1+\sigma^2)/2)+(2h/q)U(1,x(0),y(0)).               \tag{10}
$$

Here and below **exponentially small** means bounded by $C e^{-c/h}$ with $c>0$ uniform on $I$, possibly decreased after multiplication by fixed powers of $1/h$.

To verify uniqueness on the relevant scale, the potential derivative in $\log\rho$ with $\sigma$ fixed is $-x F_x-y F_y$, bounded above by a strictly negative constant for small $\rho$ by (9). A root tending to zero must have $-h\log\rho=\phi(q)+o(1)$ by (10). On a band $c_1\le-h\log\rho\le c_2$ strictly bracketing the range of $\phi$ with $c_1>0$, the right side decreases strictly in $\rho$ and brackets one. Moreover

$$
 \log\rho=\log 4-\phi(q)/h+o(1),\qquad
 \partial_q\log\rho=O(1/h),\qquad
 \partial_\sigma\log\rho\ \text{is exponentially small}.           \tag{11}
$$

The first estimate follows on inserting (9) again. For the last one use $U_d=Kd/2$ from (4), hence $\partial_\sigma U=O(\rho^2(1+|\log\rho|))$ at fixed $\rho$. The implicit derivative denominator in $\log\rho$ has magnitude at least $ch$.

Define the normalized split variables $D_1=d/\rho$, $E_1=d'/\rho$ and the two terminal functions

$$
 T(q,\sigma)=u(\infty),\qquad J(q,\sigma)=E_1(\infty).
$$

**Thin-input lemma.** At fixed small $h$ these functions are continuously differentiable, with one-sided derivatives allowed at the endpoints, and

$$
 \begin{aligned}
 T&=q+O_{C^1}(h),&\qquad J&=q\sigma+O_{C^1}(h),\\
 \partial_\sigma T&\text{ is exponentially small},&
 T&=q+(h/q)C(q)+o(h).
 \end{aligned}\tag{12}
$$

Here $C^1$ controls both parameters $q,\sigma$. The stronger split estimate on $T$ matters because of the $1/h$ in (11). The proof follows in three steps.

### 5.1. Reaching a fixed positive transverse speed

We first sharpen the estimate on $P=mS$ to

$$
 P=4/z+O(m(1+|\log m|)),\qquad
 m\partial_m P=O(m(1+|\log m|))                                   \tag{13}
$$

at fixed $z,d$, with $z$ in a compact positive interval and $m$ small. Indeed replace the integrand for $P$ in $\omega$ coordinates by $4m/(m+z\omega)^2$ on $0\le\omega\le1/2$. The change from the density and numerator contributes at most $Cm\omega/(m+\omega)^2$. The denominator change contributes at most $Cm^2\omega/(m+\omega)^3$, since $D-(m+z\omega)=O(m\omega)$. The same bounds hold after applying $m\partial_m$ to these differences, by the product rule and $m\partial_m(D-m-z\omega)=O(m\omega)$. The part above $1/2$ and its scaled derivative are $O(m)$, as is the tail of the comparison integral extended to infinity. Its full integral is $4/z$, proving (13).

Use the increasing variable $w=m'$ from $w_{\rm in}=q\rho$ to a small constant $w_0>0$ independent of $h$, and set $\lambda=-h\log m$. In the following system $m=e^{-\lambda/h}$ and $d=\rho D_1$:

$$
 \begin{aligned}
 \frac{d\lambda}{dw}&=-qw/P,&
 \frac{dz}{dw}&=\frac{qmu}{hP},&
 \frac{du}{dw}&=\frac{mF_z}{P},\\
 \frac{dD_1}{dw}&=\frac{qmE_1}{hP},&
 \frac{dE_1}{dw}&=-\frac{mKD_1}{P}.
 \end{aligned}\tag{14}
$$

Initially $(z,u,D_1,E_1)=(1,q,\sigma,q\sigma)$. Choose $w_0$ small enough that the change in $\lambda$ is less than half a fixed positive lower bound for its initial value. This is possible by integrating $|d\lambda/dw|\le Cw$ while $1\le z\le2$ and $m$ is small. The other four changes are exponentially small there, by (9) and (14) with the variables bounded. These estimates close a continuation argument in a fixed box about the initial values. In particular the physical solution reaches $w_0$ since $w'=\epsilon P/m>0$ with a positive lower bound along the solution while it stays in the box. Throughout, $|d|\le m$ holds by positivity of the short radii.

For clarity, the estimates survive parameter differentiation. In the last four right sides of (14), all first derivatives in the five state variables and explicit parameters remain exponentially small. A $\lambda$ derivative costs $-m\partial_m/h$, a $D_1$ derivative of a force coefficient costs $\rho\partial_d$, and explicit derivatives of $\rho$ satisfy (11). For the first right side, (13) makes its $\lambda$ derivative exponentially small. Its $z$ and explicit $q$ derivatives are bounded, and its $D_1$ and explicit $\sigma$ derivatives are exponentially small. Thus the entire linearized system has bounded coefficients on a bounded interval. The initial $\lambda$ derivatives are bounded by (11), and the moving starting endpoint contributes only exponentially small terms by (11) and (14). Gronwall bounds all parameter derivatives. Integrating the last four differentiated equations shows that at $w_0$ the four changes from $(1,q,\sigma,q\sigma)$ are exponentially small also in $C^1$. The new lower endpoint $m_*=m(w_0)$ and both its derivatives are exponentially small, with $|\log m_*|=O(1/h)$.

### 5.2. Through the short-radius range

From $m_*$ to $m=1$ use $m$ as independent variable, eliminating $w$ by energy:

$$
 \begin{aligned}
 w&=\sqrt{2-2u^2-\rho^2 E_1^2-4\epsilon U(z,x,y)}\ \ge w_0,\\
 \frac{d}{dm}(z,u,D_1,E_1)
   &=\frac1w(u,\epsilon F_z,E_1,-\epsilon K D_1),\qquad
 (x,y)=((m+\rho D_1)/2,(m-\rho D_1)/2).
 \end{aligned}\tag{15}
$$

Here $z$ stays in a compact positive interval since the elapsed time is at most $1/w_0$. The decreasing split energy gives $|E_1|\le C$, hence $|D_1|\le C$ too. At fixed $m$, the only spatial derivatives of the coefficients needed are $\partial_z$ and $\partial_d$. By (9) and $w\ge w_0$, the right side and its first state and explicit parameter derivatives are bounded by $C(1+|\log m|)^2$, integrable independently of $h$. In the equations for $(z,u)$ the derivatives in $(D_1,E_1)$ and the explicit $\sigma$ derivative have the same bound times an exponentially small factor, because they enter via $\rho D_1$, $\rho E_1$ and $\rho$. The moving lower endpoint contributes an exponentially small term even after multiplication by $O((1+|\log m_*|)^2)$.

Gronwall therefore gives bounded first derivatives of all four states and, applied to the first pair alone, exponentially small $\sigma$ derivatives of $(z,u)$. In the velocity equations the bound for both the integrands and their total parameter derivatives improves to $Ch(1+|\log m|)^2$ because of the explicit $\epsilon=h/q$. In particular at $m=1$,

$$
 u=q+O_{C^1}(h),\qquad E_1=q\sigma+O_{C^1}(h).
$$

At this section $w$ and its derivatives are bounded and $\partial_\sigma w$ is exponentially small by (15).

### 5.3. The infinite tail and the first correction

Restart physical time in the normalized system at $m=1$, calling the elapsed time $t$. Then $z\ge1+(\min I)t$, $m\ge1+w_0t$, and every pair sum is at least $c(1+t)$. In the variables $(z,m,D_1)$ the acceleration is

$$
 \epsilon(F_z,S,-KD_1).
$$

Here $|D_1|\le C(1+t)$, and the spatial derivatives of $F_z,S,K$ in $(z,m,d)$ are respectively $O((1+t)^{-3}),O((1+t)^{-3}),O((1+t)^{-4})$ by (3)–(4). Consequently the acceleration and its explicit parameter derivatives at fixed state are $O(h(1+t)^{-2})$, and its state derivative is $O(h(1+t)^{-3})$. In the first two equations the $D_1$ derivative and explicit $\sigma$ derivative have the additional exponentially small factor from (11).

Divide the integrated position variations by $1+t$ and apply Gronwall with the integrable weight $(1+t)^{-2}$, first to all three, then to the first two for $\sigma$. Position derivatives are $O(1+t)$, those for $(z,m)$ in $\sigma$ exponentially small times $1+t$. Hence the velocity increments to infinity are $O_{C^1}(h)$ and the $\sigma$ derivative of the long velocity increment is exponentially small. This proves the first three estimates in (12).

Finally the total long impulse divided by $\epsilon$ converges uniformly to

$$
 \int_0^\infty F_z(1+qt,v(q)t,v(q)t)\,dt=C(q).                      \tag{16}
$$

Here time starts again at the original initial data. To justify the limit, the part up to $w_0$ is exponentially small by (14), even after division by $\epsilon$. The time to $w_0$ is exponentially small by $dt/dw=qm/(hP)$. On each fixed interval $m\in[\delta,M]$ with $\delta>0$, (15), its continuation and the preceding bounds give $u=q+O(h)$, $\rho E_1=o(1)$ and $w=2v(q)+o(1)$ uniformly. The time from $m_*$ to $\delta$ is at most $\delta/w_0$, and the integral of $F_z$ there is at most $C\int_0^\delta(1+|\log m|)\,dm$. Thus at each fixed positive time the path approaches $(1+qt,v(q)t,v(q)t)$ uniformly in the parameters. The quadratic tail bound gives convergence on the whole half-line. To evaluate the integral, use (3) with $D=(1-r^2)+[q(1-r^2)+v(q)(1+r^2)]t$ and integrate in $t$ first. This gives (2) and completes the lemma.

## 6. Counting the thin inputs and proving sharpness

Choose an interval $I$ as above with the desired range of long output components $s$ strictly inside it. For fixed $s$ and $\sigma$, the equation $T(q,\sigma)=s$ has exactly one solution $q=Q_h(s,\sigma)\in I$ for small $h$ by (12). Uniformly,

$$
 Q_h=s-hC(s)/s+o(h),\qquad \partial_\sigma Q_h\ \text{is exponentially small}.
$$

With this choice of $q$, the remaining output coordinate is
$\Delta(\sigma)=\rho_h(q,\sigma)J(q,\sigma)$, the **actual normalized difference** of the two short-axis velocities. By (11) and (12),

$$
 \frac{\Delta'(\sigma)}{\rho_h(q,\sigma)}
 =J_\sigma+J_q\,\partial_\sigma Q_h+
 J\left(\partial_\sigma\log\rho_h+
             \partial_q\log\rho_h\,\partial_\sigma Q_h\right)
 =q+O(h)>0.                                                       \tag{17}
$$

All partials on the right are taken before substituting $Q_h$. Interchanging the short axes makes $\Delta$ odd by uniqueness. Define $W_h(s)=\Delta(1)$, a positive number. The permissible parameter range is exactly $-1<\sigma<1$. The two endpoint solutions have a zero short radius. It follows that the thin input exists uniquely precisely for $|p_j-p_k|<W_h(s)$ with $s=p_i$. The long component, this difference and the norm determine the other two positive components uniquely via their sum. Inserting $Q_h$ into (11) gives (2), including the exponential correction from the long impulse.

These solutions are regular in the full three-dimensional problem. At fixed $B$ the input coordinates $(q,\rho,\sigma)$ are nonsingular for positive radii. The norm equation has nonzero derivative in $\rho$ by Section 5. On its level surface the remaining two equations have nonzero Jacobian by $T_q>0$ and (17). The output coordinates are valid since the two complementary components have positive sum.

To spell out uniform exhaustion, for $\min p_i\ge\eta>0$ the range of all $p_i$ is contained in the interior of some such $I$. Choose the thin regions by the band in (11), the long label and $q\in I$. They are disjoint for distinct labels. The free inverse is uniform on this compact set of directions and disjoint from those regions. If the remaining inputs had unbounded $|A|$ along $h\downarrow0$, Section 4 would put a subsequence on the free branch or in one of the thin regions, a contradiction. Hence the remaining inputs have a common finite bound in $A$ for all sufficiently small $h$. Two distinct ones at the same target, or a singular one, along such a sequence would contradict the unique regular rest continuation of Section 4. This proves the upper bound and regularity, including arbitrarily small nonzero gaps. For directions approaching a single zero with two different positive components, neither a bounded $A$ nor (8) nor $q\to1$ in the thin limit is possible. Only the free continuation remains, with at most one admissible input. Compactness of the closed ordered direction sector now gives the two-point localization in Theorem 1.

For sharpness put $s_*=1/\sqrt3$ and $w_h=4s_*\exp[-1/(6\sqrt3 h)]$. For any fixed strictly increasing vector $l$, take

$$
 p=\frac{p_*+w_h l}{|p_*+w_h l|}.
$$

Since $\phi'(s_*)=0$, each $W_h(p_i)/w_h\to1$, and $(p_j-p_k)/w_h\to l_j-l_k$. The free and bounded branches are present. Take $l_1=0$ and choose the two successive differences as follows.

| Successive differences of $l$ | Pair distances below one | Exact $M(Bp)$ for all sufficiently large $B$ |
|---|---|---|
| $2,2$ | 0 | 2 |
| $1/2,2$ | 1 | 3 |
| $3/4,3/4$ | 2 | 4 |
| $1/4,1/4$ | 3 | 5 |

All comparisons are strict and persist in open neighborhoods. For the dependence on $B$ one may use the implicit equations defining the branches and the endpoint width, which are smooth at each fixed sufficiently small positive $h$. This completes the proof.

## Sources and scope

1. X. Zhang and Z. Cui, [Physics Commons proposal #12141](https://github.com/OpenRSI-Foundation/physics-commons/issues/12141), and [*Eight sources for one velocity ellipsoid*, fixed proof](https://github.com/DelicateNorman/coulomb-cloud-images/blob/d2f9f45879ffef6242ef92a75a1215671230f8f3/proof.md). We use their model, angular representation, pair identity and ground-state method. Their Appendix B studies a slender limit from rest. Here the longitudinal velocity is retained, the energy determines an exponentially small transverse scale, and parameter derivatives are needed to count inverses. Their eight-input result is background and is not needed in our proofs.
2. NIST Digital Library of Mathematical Functions, [§19.16](https://dlmf.nist.gov/19.16) for the defining integrals and [§19.26(iii), equations 19.26.18–19](https://dlmf.nist.gov/19.26#E18), for duplication.
3. O. Zandi and R. M. van der Veen, [*General formulation of Coulomb explosion dynamics of highly symmetric charge distributions*](https://arxiv.org/pdf/2003.00611), Section IV.A, equations (25)–(26), for the physical three-axis Lagrangian. The dimensionless normalization is that of [1].

The high-speed thresholds are existential. No numerical finite-speed cutoff or global bound of eight is claimed. All arguments concern the cold affine model of [Physics Commons PC-91319](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91319), with absolute scale retained.
