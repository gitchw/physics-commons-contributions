# The direction, onset and tilt stability of the optimal gravity belt

## 1. Setting and results

Use [PC-91424](https://github.com/OpenRSI-Foundation/physics-commons/issues/14096) with unit pole separation, weights $w,v=1-w$ in $(0,1)$ at heights zero and one, and write

$$
n=V/\pi,\qquad s=\sqrt n,\qquad
\mathcal G(\mathcal B)=\frac{w g_0(\mathcal B)+v g_1(\mathcal B)}{2\pi G\rho}.
$$

Let $S(z)$ be the area radius of a competitor $\mathcal B$, so its section area is $\pi S(z)^2$. The disk reduction of [Zhang and Cui](https://github.com/DelicateNorman/gravity-opposite-poles/blob/15296f0f114b312759b380eaac514756a4e6aa04/proof.md) and [Han](https://github.com/youn34756-ship-it/PC-091424/blob/3873bc3c837fd2508d89aa64fce1b4c78f78af33/Physical.md) gives a nonnegative concave $S$ with $\int_0^1 S^2=n$ and

$$
\mathcal G(\mathcal B)\le I(S)=\int_0^1 f(z,S(z))\,dz,\qquad
f(z,u)=1-\frac{wz}{\sqrt{z^2+u^2}}-\frac{v(1-z)}{\sqrt{(1-z)^2+u^2}}.
$$

Centered disks attain equality. Define

$$
K(z,u)=\frac{wz}{(z^2+u^2)^{3/2}}+\frac{v(1-z)}{((1-z)^2+u^2)^{3/2}},
\quad \phi=f-\mu u^2/2,\quad Q=\phi_u=u(K-\mu).
$$

Here $u$ denotes radius. The free profile $F(z,\mu)$ maximizes $\phi$ pointwise. It solves $K=\mu$ at positive radius if $K(z,0)>\mu$ and is zero otherwise. Use one-sided limits at the poles. Write $G(n)$ for the optimal normalized pull in the question and $G_{\rm free}(n)$ for the same supremum over arbitrary nonnegative measurable disk radii of squared norm $n$, dispensing with concavity only.

We take the [all-volume solution of Jing-Hong Han](https://github.com/OpenRSI-Foundation/physics-commons/issues/15235) as prior work. In particular the unique optimizer has radius $R$ with at most one belt $[l,r]$ on which it equals a line $L$. Outside the belt $R=F$. The following statements refine that solution.

1. **Direction and position.** Whenever $l<r$, the slope has the sign of $1-2w$. For every $s\le9/70$ there is a belt crossing the midpoint. More precisely $l<1/\sqrt\mu$ and $r>1-1/\sqrt\mu$ in this range. No lower bound on the smaller weight is needed.
2. **Onset at a positive volume.** Section 3 gives the leading contact displacements, slope and slope jumps at the birth of the belt. At each fixed weight its half-width is asymptotic to an explicit constant times $(n_*-n)^{1/2}$, where $n_*$ is the critical normalized volume. The cost $G_{\rm free}(n)-G(n)$ is asymptotic to an explicit positive constant times $(n_*-n)^{9/2}$. This comparison measures the cost of imposing convexity.
3. **Finite changes of tilt.** For $\mu\ge6$, in particular for every $0<n\le1/100$, the relaxed chord objective in Section 5 has a uniform negative second derivative in every unit slope direction with pivot in $[0,1]$, at **every** line with two positive intercepts. The lower bound on the magnitude is $M(\mu)>\mu/24000$ with $M(\mu)/\mu\to1/12$. For a convex competitor of the same volume, if its specified secant is $L+t(z-c)$ with $0\le c\le1$ and positive extrapolated intercepts, the actual loss of normalized pull is at least $M(\mu)t^2/2$. Section 5 defines the secant at two fixed heights of the optimizer and gives an additional nonnegative term for central excess. This estimate requires the pivot condition.

These claims do not assert priority for uniqueness, the interval count, the critical double inflection, qualitative stationary stability, or the small-volume equivalents of [Zequn Xie](https://github.com/OpenRSI-Foundation/physics-commons/issues/15364).

## 2. Inputs from Han and parameter dependence

Here are the results used from Han's pinned proof. This makes the dependencies of the extensions explicit.

* [Reduction, Sections 2–4](https://github.com/youn34756-ship-it/PC-091424/blob/3873bc3c837fd2508d89aa64fce1b4c78f78af33/Reduction.md) and [Tilt](https://github.com/youn34756-ship-it/PC-091424/blob/3873bc3c837fd2508d89aa64fce1b4c78f78af33/Tilt.md) give the first variation, the clamped Green potential, and uniqueness among stationary profiles at fixed multiplier. Thus a fixed-volume optimum is the penalized optimum at its own multiplier. The latter maximizes $\int\phi$ on the cone of nonnegative concave radii. In particular $\int_0^1 Q(z,R)\,dz=0$ by the two clamped endpoint derivatives.
* [Inflection, Sections 1–4](https://github.com/youn34756-ship-it/PC-091424/blob/3873bc3c837fd2508d89aa64fce1b4c78f78af33/Inflection.md) locates the unique critical event. Take $x,y>0$ with $xy=3/2$ and $w/v=((1+x^2)/(1+y^2))^{3/2}$. Set

$$
z_*=\frac{x}{x+y},\quad u_*=\frac1{x+y},\quad
\mu_*=\frac{(x+y)^3}{(1+x^2)^{3/2}+(1+y^2)^{3/2}},\quad
n_*=\int_0^1 F(z,\mu_*)^2\,dz.
$$

Here $\mu_*>1$. At $(z_*,\mu_*)$ the free radius equals $u_*$ and its derivatives satisfy

$$
F_z=2(y-x)/5,\qquad F_{zz}=F_{zzz}=0,\qquad
A:=F_{zz\mu}>0,\qquad B:=-F_{zzzz}>0. \tag{1}
$$

The critical free profile is positive inside, concave and strictly curved except at the event. For $\mu\le\mu_*$ the optimizer is free. For $\mu>\mu_*$ the optimizer has a nonempty belt. These facts and the following sign properties are in [Uniqueness, first section](https://github.com/youn34756-ship-it/PC-091424/blob/3873bc3c837fd2508d89aa64fce1b4c78f78af33/Uniqueness.md).

* With a belt, $0<l<r<1$, $L(0),L(1)>0$, and the two joins $L=F$ are transverse. On $(l,r)$ the signs of $K(z,L)-\mu$ occur in the order $+,-,+$ up to isolated zeros, each sign interval having positive length. The two moments satisfy

$$
\int_l^r Q(z,L(z))\,dz=\int_l^r z Q(z,L(z))\,dz=0. \tag{2}
$$

Han's strict stability at a stationary line says $\int_l^r Q_u(z,L)P(z)^2\,dz<0$ for every nonzero affine $P$. The proof below distinguishes this input from a quantitative bound away from stationarity.

**Continuity.** For fixed $w$, the penalized optimizer depends continuously on $\mu>0$ locally uniformly at interior heights. Indeed its squared norm is at most $2/\mu$ by comparison to zero and $f\le1$. Its maximum is at most $\sqrt3$ times its norm by integrating the two linear sides of a tent below the graph. Interior secant compactness and bounded convergence give a limiting optimizer along any convergent subsequence, and uniqueness identifies the limit. It is nonzero since a small constant $a$ gives $I=1+a-\sqrt{1+a^2}$ and costs only $\mu a^2/2$. Its squared norm $n(\mu)$ decreases strictly by comparison of penalized maxima at two different multipliers. Equality would require a common optimizer, impossible by the free equation near zero.

On the active branch the contacts vary continuously. Pass to a subsequence of the closed belts with convergent endpoints. The limiting profile is affine inside the limiting interval and free outside. Positive-length free intervals of this limiting optimizer cannot be affine, since the field on a line with positive intercepts is analytic and tends to zero at infinity, while a line with a vanishing intercept has unbounded field there. Concavity ensures nonnegative intercepts of any affine segment of the profile. Thus the limiting interval must coincide with the nonempty belt of the limit. At $\mu\downarrow\mu_*$ the belt must shrink since the limit has no affine part. It contains $z_*$ for sufficiently close multipliers, as $F_{zz}(z_*,\mu)>0$ by (1) while $R$ is concave. Its two endpoints therefore tend to $z_*$.

For later differentiation, near either pole and locally at $\mu>1$ the level radius is the pole distance to the power $1/3$ times a positive smooth factor in its cube root and $\mu$. At zero substitute $z=\xi^3$, $F=\xi U$ in $K=\mu$. The limiting equation $w/U^3+v=\mu$ has a simple positive root. The implicit function theorem and reflection prove the assertion. In particular the integral of the squared free radius on each exterior cap can be differentiated in $\mu$.

**Slope and contacts as functions of volume.** Away from onset the contact equations $K(l,L(l))=K(r,L(r))=\mu$ and (2) define an analytic system. In the moment equations the endpoint derivatives vanish, and the Jacobian in the two line coefficients is negative definite by Han's stability argument in the basis $1,z$. The contact derivatives at fixed line are nonzero by transversality. Thus the physical branch is locally analytic by continuity and the implicit function theorem. Writing $\dot L$ for the derivative of the affine line with respect to $\mu$, differentiation of (2) gives

$$
\int_l^r Q_u(z,L)\dot L P\,dz=\int_l^r LP\,dz
\quad\text{for every affine }P.
$$

Taking $P=\dot L$ gives $\int_l^r L\dot L<0$ since $\dot L=0$ would contradict the equation with $P=1$. Boundary terms cancel at both joins in the volume derivative, so

$$
n'(\mu)=2\int_{(0,l)\cup(r,1)} F/K_u(z,F)\,dz+2\int_l^r L\dot L\,dz<0. \tag{3}
$$

The analytic implicit function near the poles just described also gives analytic exterior integrals by compactness in the cube-root coordinate. Hence the contacts and slope are locally analytic in normalized volume wherever the belt is nonempty.

## 3. Birth of the belt and the price of convexity

Keep the weights fixed. Let $m=(l+r)/2$, $h=(r-l)/2$, $\delta=\mu-\mu_*$ and $\eta=n_*-n$. Define two positive constants

$$
T_*=-u_*K_u(z_*,u_*),\qquad
D_*=-2\int_0^1\frac{F(z,\mu_*)}{K_u(z,F(z,\mu_*))}\,dz.
$$

All derivatives below that carry a star are evaluated at the critical point. As $\eta\downarrow0$ from the active side,

$$
\begin{aligned}
h&=\left(\frac{10 A}{B D_*}\right)^{1/2}\sqrt\eta+O(\eta^{3/2}),\qquad m=z_*+O(\eta),\\
L'&=\frac{2(y-x)}5+\frac{F_{z\mu,*}}{D_*}\eta+O(\eta^2),\\
F_z(l,\mu)-L'&\sim L'-F_z(r,\mu)\sim B h^3/15,\\
G_{\rm free}(n)-G(n)&\sim \frac{2T_* B^2}{70875}
       \left(\frac{10 A}{B D_*}\right)^{9/2}\eta^{9/2}.
\end{aligned} \tag{4}
$$

In particular the two contacts are $z_*\mp \sqrt{10A/(BD_*)}\sqrt\eta+O(\eta)$. The free comparison has the same prescribed volume, even though $F(\cdot,\mu)$ generally does not.

### Removing the degeneracy of the two moments

In the coordinate $z=m+hq$, $-1\le q\le1$, let $L$ interpolate the free endpoint values at $m\pm h$. Write

$$
E=\frac{F(m+hq,\mu)-L(m+hq)}{h^2},\qquad
T=-L\int_0^1 K_u(z,F+\lambda(L-F))\,d\lambda .
$$

Then $Q(z,L)=h^2TE$, with $T>0$ near the event. Use $F_j=\partial_z^j F(m,\mu)$. Analyticity at positive radius gives the removable expansion, uniformly with one derivative in $q$,

$$
E=\frac{F_2}{2}(q^2-1)+\frac{h F_3}{6}(q^3-q)
 +\frac{h^2 F_4}{24}(q^4-1)+O(h^3). \tag{5}
$$

Use the two equations $U=\int_{-1}^1 TE\,dq=0$ and $W=h^{-1}\int_{-1}^1 qTE\,dq=0$, equivalent to (2) for $h>0$. Under $(q,h)\mapsto(-q,-h)$ the product $TE$ is unchanged. Thus $U,W$ extend analytically in $(m,\mu,H)$ where $H=h^2$, including at zero. Write $T_0=-F(m,\mu)K_u(m,F(m,\mu))$. Since the first-order term of $T$ is $hq\,\partial_m T_0$, at $H=0$ one obtains

$$
U=-\frac23 T_0 F_2,\qquad
W=-\frac{2}{45}T_0 F_3-\frac{2}{15}(\partial_m T_0)F_2.
$$

At the critical point $U_m=0$, $U_\mu=-2T_*A/3$, $W_m=2T_*B/45$ and $U_H=T_* B/15$ by (5). The Jacobian with respect to $(\mu,m)$ is invertible. Section 2 locates the actual contacts in this neighborhood, so they follow the unique implicit branch

$$
\delta=\frac{B}{10A}h^2+O(h^4),\qquad m=z_*+O(h^2). \tag{6}
$$

In particular $F_2=Bh^2/10+O(h^4)$ and $F_3=O(h^2)$. Substitution into (5) yields

$$
F(m+hq,\mu)-L(m+hq)
=-\frac{Bh^4}{120}\,(5q^4-6q^2+1)+O(h^5) \tag{7}
$$

in $C^1[-1,1]$. Differentiating at the endpoints gives the two slope jumps. The secant slope is $F_1+h^2F_3/6+O(h^4)$. Taylor expansion of $F_1$ using $F_{zz,*}=0$ gives $F_{z,*}+F_{z\mu,*}\delta+O(\delta^2)$. The two inner field crossings also follow from (7), at $m\pm h/\sqrt5+O(h^2)$, by the simple zeros of the quartic.

### Matching the volume

Put $N(\lambda)=\int F(z,\lambda)^2\,dz$. Since the critical free profile is positive in the open interval and $K(z,0)$ diverges at both poles, $\mu_*<\min_{0<z<1}K(z,0)$. Thus the free profile stays positive inside for all nearby parameters. By Section 2 the integral of the squared radius is smooth there and $N'(\mu_*)=-D_*$. By (7), $N(\mu)-n=O(h^5)$. Consequently $\eta=D_*\delta+O(\delta^2)$, proving the geometric parts of (4).

For the free optimization at volume $n$, select $\lambda$ by $N(\lambda)=n$. Pointwise penalized optimality proves that $F(\cdot,\lambda)$ realizes $G_{\rm free}(n)$. We have $\lambda-\mu=O(h^5)$. Define

$$
\Psi_n(\gamma)=I(F(\cdot,\gamma))-\gamma(N(\gamma)-n)/2.
$$

Then $\Psi_n'=(n-N)/2$ by the free equation, so $\Psi_n(\mu)-G_{\rm free}(n)=O(h^{10})$. Differentiation under the integral follows from the pole parametrization in Section 2. On the belt $\phi_u(z,F)=0$ and $-\phi_{uu}(z,F)=T_*+O(h)$. Thus at fixed $\mu$ the difference between the free penalized value and the optimal convex penalized value is

$$
\begin{aligned}
\Psi_n(\mu)-G(n)
 &=\int_l^r [\phi(z,F)-\phi(z,L)]\,dz\\
 &=\frac{T_* B^2 h^9}{2\cdot120^2}
    \int_{-1}^1(5q^4-6q^2+1)^2\,dq+O(h^{10}).
\end{aligned}
$$

The integral is $256/315$. The volume adjustment is of smaller order, proving the last assertion of (4).

## 4. Direction at every nonempty belt

For equal weights reflection and uniqueness give a horizontal belt. Suppose $w>v$. By (1) and (4) the belt slope is negative just above $\mu_*$ since $x>y$. By continuity on the connected interval $\mu>\mu_*$ it suffices to exclude a horizontal belt anywhere on it.

Assume $L=u>0$ is constant. Put $g(z)=z/(z^2+u^2)^{3/2}$ and $k(z)=wg(z)+vg(1-z)$. Choose a minimum $p$ in the negative part of $k-\mu$ between its two positive lobes. We claim $p>1/2$.

Indeed suppose $p\le1/2$, and put $P=p/u$, $Y=(1-p)/u$. Since $g''(z)=3z(2z^2-3u^2)/(z^2+u^2)^{7/2}$ and $k''(p)\ge0$, we have $Y\ge b_0:=\sqrt{3/2}$. Define

$$
a(t)=\frac{2t^2-1}{(1+t^2)^{5/2}},\qquad g'(z)=-u^{-3}a(z/u).
$$

Stationarity gives $w a(P)=v a(Y)$, hence $0<a(P)<a(Y)$. The function $a$ decreases on $[b_0,\infty)$, so $1/\sqrt2<P<b_0\le Y$. Write $J_0=-\log a$ on $t>1/\sqrt2$. This function has its minimum at $b_0$, and

$$
J_0''(t)=\frac{4(2t^2+1)}{(2t^2-1)^2}+\frac{5(1-t^2)}{(1+t^2)^2}.
$$

This is at least $18/5$ to the left of $b_0$ and at most $18/5$ to the right. Both terms decrease in $t^2$ up to $3$, and beyond $3$ the first is at most $28/25$ and the second nonpositive. Integrate $(J_0'^2)'=2J_0'J_0''$ on either side of $b_0$. Since $J_0(P)>J_0(Y)$,

$$
J_0'(P)^2\ge \tfrac{36}5(J_0(P)-J_0(b_0))
 >\tfrac{36}5(J_0(Y)-J_0(b_0))\ge J_0'(Y)^2.
$$

It follows that $J_0'(P)+J_0'(Y)<0$. Thus
$k''(p)=u^{-4}w a(P)(J_0'(P)+J_0'(Y))<0$, a contradiction.

Now put $j=1-r<1/2$. For $0<z<1/2$ direct comparison gives

$$
g(z)>g(1-z)\quad\Longleftrightarrow\quad
u^2<[z(1-z)]^{2/3}\big(z^{2/3}+(1-z)^{2/3}\big). \tag{8}
$$

At equality, put $a_0=z^{1/3}$, $b_1=(1-z)^{1/3}$. Both values of $g$ equal
$(a_0^4+a_0^2 b_1^2+b_1^4)^{-3/2}\le1$. Indeed the expression in parentheses factors as $(a_0^2-a_0b_1+b_1^2)(a_0^2+a_0b_1+b_1^2)=(a_0+b_1)(1-\tau)$ since $a_0^3+b_1^3=1$, where $\tau=a_0 b_1/(a_0+b_1)^2$ and $(a_0+b_1)^3(1-3\tau)=1$. Now $(1-\tau)^3\ge1-3\tau$. For larger $u$ both values only decrease.

At $j$, $k(1-j)=\mu>1$, so (8) holds strictly, and $k(j)>k(1-j)=\mu$. Outside the belt $F=R\le L$ by concavity, hence $j$ lies inside the belt. Since $j<1/2<p$, it belongs to the first positive lobe. The right side of (8) increases up to $1/2$, giving $k(z)>k(1-z)$ on $[j,1/2)$. Pairing reflected terms on $[j,r]$ and including the nonnegative surplus on $[l,j]$ gives $\int_l^r (1/2-z)Q(z,u)\,dz>0$, contradicting (2). This proves the slope sign, with the remaining case by reflection.

## 5. A uniform bound for a finite change of slope

### Locating the center inside the belt

For $U=R/\sqrt{z^2+R^2}$ one has $U(0+)=1$ by the free equation near the pole, which gives $z^2+R^2\ge(wz/\mu)^{2/3}$. Almost everywhere $R'\ge-R/(1-z)$ by concavity. Thus

$$
\frac{zR}{(z^2+R^2)^{3/2}}\ge -(1-z)U'.
$$

Integrating first on interior intervals gives a lower bound $1-\int_0^1 U$ in the limit. Since $U<1$ on $(0,1/10)$ and $U\le R/z$ elsewhere, Cauchy–Schwarz gives $\int U<1/10+3s$ using $\int_{1/10}^1 z^{-2}\,dz=9$. Reflecting and using the clamped identity from Section 2,

$$
\mu s\ge\mu\int R=\int RK>9/10-3s. \tag{9}
$$

Thus $s\le9/70$ implies $\mu>4$, and $s\le1/10$ implies $\mu>6$. For $\mu>4$, the strictly convex on-axis field $K_0(z)=w/z^2+v/(1-z)^2$ equals $\mu$ at two heights $d<1/2<e$. We have $d<1/\sqrt\mu$ and $e>1-1/\sqrt\mu$ by bounding the field by the nearer inverse square. Throughout $[d,e]$, $K(z,R)<\mu$ since $R>0$ inside the slab. Thus this closed interval is strictly inside the belt, proving the claimed position and also $r-l>1-2/\sqrt\mu$.

### A fixed secant for comparing shapes

Henceforth $\mu\ge6$. Choose the inner sign transitions $\alpha,\beta$ on the optimal line, so $l<\alpha<d<e<\beta<r$, with $Q(z,L)$ nonnegative on $(l,\alpha)\cup(\beta,r)$ and nonpositive on $(\alpha,\beta)$. These heights are fixed throughout the comparison. They follow from the sign structure in Section 2 and $K(z,L)<\mu$ throughout $[d,e]$. Outside the belt $F=R\le L$.

Through $(\alpha,S(\alpha))$ and $(\beta,S(\beta))$ draw the line $D$. A concave competitor has $S\le D$ outside $(\alpha,\beta)$ and $S\ge D$ between the two heights. Its line has nonnegative intercepts. Following the fixed-chord relaxation of Zhang and Cui, define for any line $D$ positive at both endpoints

$$
U_D(z)=\begin{cases}
\min(D(z),F(z,\mu)),&z<\alpha\ \text{or}\ z>\beta,\\
\max(D(z),F(z,\mu)),&\alpha<z<\beta,
\end{cases}
\qquad J(D)=\int_0^1\phi(z,U_D(z))\,dz .
$$

The sign of $Q$ gives the pointwise relaxed maximum. Thus $\int\phi(z,S)\le J(D)$ and $U_L=R$ almost everywhere. Let $E_D$ be the union of the outer part where $Q(z,D)>0$ and inner part where $Q(z,D)<0$. This set includes $[d,e]$. For affine $P$,

$$
J'(D)[P]=\int_{E_D}Q(z,D)P,\qquad
J''(D)[P,P]=\int_{E_D}Q_u(z,D)P^2. \tag{10}
$$

Indeed the first derivative clips $Q$ to its positive or negative part. Its zeros along the unclipped line form a finite set by analyticity up to both endpoints and strict negativity on the gap. Lines locally bounded away from zero give uniform bounds for differentiation, so dominated convergence also gives continuity of the Hessian. At the optimal line $J'(L)=0$ by (2) and the sign pattern.

### Quantitative estimate

Put $a=\mu^{-1/2}$, $H=1/2-a$, and

$$
\omega(z)=\left(\mu-\min(z,1-z)^{-2}\right)_+,\qquad
M(\mu)=\int_0^1 (z-1/2)^2\omega(z)\,dz.
$$

The weight is supported on $[a,1-a]\subset[d,e]$. We prove that **for every positive line $D$ and every $c\in[0,1]$**,

$$
-J''(D)[z-c,z-c]\ge M(\mu)>\mu/24000. \tag{11}
$$

The first bound has the optimal leading constant as $\mu\to\infty$, uniformly over the weights when taking the infimum over lines and pivots. In fact $M(\mu)/\mu\to1/12$ by dominated convergence. For the reverse comparison choose $c=1/2$ and a constant line tending to infinity. The outer region becomes inactive, the inner region active, and the magnitude tends to $\mu\int_\alpha^\beta(z-1/2)^2\,dz\le\mu/12$ at fixed $\mu$. This sharpness statement concerns the relaxed Hessian.

For the explicit lower bound, $\omega$ dominates the symmetric tent of half-width $H$ and peak $\mu-4$ by concavity on each half of the support. Hence

$$
M(\mu)\ge(\mu-4)H^3/6>\mu/24000,
$$

since $H\ge1/2-1/\sqrt6>11/120$ and $1-4/\mu\ge1/3$.

**Outer contribution.** Write $P=z-c$, $D_0=D(0)$ and $T=v(1-z)/((1-z)^2+u^2)^{3/2}$. Homogeneity about the two poles gives the weighted version of the identity in Zhang and Cui, Section 5, also used by Han,

$$
D_0 Q_u(z,D)=-(z Q(z,D))' +D(T_z(z,D)-2\mu). \tag{12}
$$

Indeed $D_0=D-zD'$ and $Q+zQ_z+uQ_u=u(T_z-2\mu)$. The subscript denotes a partial derivative. For $0<z<\alpha$ one has $K_0(z)>\mu$, hence

$$
T_z\le\frac{2v}{(1-z)^3}
<\frac{2(1-\mu z^2)}{(1-z)(1-2z)}<2\mu.
$$

The last inequality follows from $\mu(1-3z+3z^2)>1$. Integrate (12) on the active part of any initial segment of $(0,\alpha)$ with a nonnegative nonincreasing smooth weight. Each left boundary has $zQ=0$ and a right boundary can only give a nonpositive contribution. The weight derivative multiplies $zQ\ge0$. Thus the weighted integral of $Q_u$ there is nonpositive. Reflect this argument at the other end.

If $\alpha\le c\le\beta$, apply this observation with weight $P^2$ on both outer pieces. The inner active part has $Q_u=K-\mu+D K_u<0$, and on the gap $-Q_u\ge\mu-K_0\ge\omega$. Symmetry gives $\int P^2\omega\ge M(\mu)$, proving (11) in this case.

**Pivot to the left.** Suppose $0\le c<\alpha$. The preceding observation controls $[0,c]$ and the entire right outer region. The active part of $[e,\beta]$ has negative $Q_u$. On $[c,e]$ we have $\mathbf 1_{E_D}Q_u(z,D)\le K_0(z)-\mu$, since all points where the right side is negative are active. Therefore

$$
-J''(D)[P,P]\ \ge\ \int_c^e (z-c)^2(\mu-K_0(z))\,dz . \tag{13}
$$

First take $c=0$. The integral is maximized as a function of its upper limit in $[1/2,1)$ at $e$. Using $C=5/7$ instead of $e$ gives

$$
\int_0^e z^2(\mu-K_0)\,dz\ \ge\
\frac{\mu C^3}3-C-v\left(\frac{C}{1-C}+2\log(1-C)\right)
\ \ge\ A_\mu:=\frac{125\mu}{1029}-\frac57 .
$$

Indeed $\log(7/2)>5/4$ by the first four terms of $2\sum_{j\ge0}(5/9)^{2j+1}/(2j+1)$. Moreover

$$
A_\mu\ge\tfrac43 M(\mu). \tag{14}
$$

At $\mu=6$ we have $A_6=5/343$ and $M(6)\le2\int_{-1/10}^{1/10}x^2\,dx=1/750$. For larger $\mu$, $M(\mu)-M(6)\le(\mu-6)/12$ by the positive part formula, and $125/1029>1/9$.

For general $c<\alpha$ put $\theta=c/d$. In the integral from zero to $e$ multiply the integrand $z^2(\mu-K_0)$ by $(1-c/z)_+^2$. On the negative part $z<d$ the factor is at most $(1-\theta)^2$. On the positive part $z\ge d$ we have

$$
(z-c)^2=((1-\theta)z+\theta(z-d))^2
\ \ge\ (1-\theta)^2z^2+\theta^2(z-d)^2 .
$$

Thus (13) is bounded below by

$$
(1-\theta)^2 A_\mu+\theta^2\int_d^e (z-d)^2(\mu-K_0)\,dz .
$$

The last integral is at least $M(\mu)+(1/2-d)^2\int\omega\ge4M(\mu)$. Indeed $1/2-d\ge H$, and $M(\mu)\le(H^2/3)\int\omega$ since $\omega(1/2+x)$ decreases on $[0,H]$ while $x^2$ increases. This last comparison follows by integrating the product of the oppositely signed differences over pairs in $[0,H]$. Now $(4/3)(1-\theta)^2+4\theta^2\ge1$ proves (11). Reflection covers $c>\beta$.

### From the chord bound to a physical loss

Suppose the prescribed secant of the competitor is $D=L+t(z-c)$ with $c\in[0,1]$ and both intercepts positive. For a nonparallel secant with positive intercepts the pivot condition means its intersection with the extended belt line occurs in the closed slab. Along the line segment between $L$ and $D$ both intercepts stay positive. Apply Taylor's formula with integral remainder to (11) and $J'(L)=0$. On $[d,e]$ the relaxed radius is $D$ and $S\ge D$, giving the additional loss by integrating $-Q(z,u)\ge u(\mu-K_0(z))$. At equal volume the penalty cancels. Hence

$$
G(n)-\mathcal G(\mathcal B)\ \ge\
\frac{M(\mu)}2\,t^2+
\frac12\int_d^e(\mu-K_0(z))(S(z)^2-D(z)^2)\,dz . \tag{15}
$$

In particular the first term alone is at least $\mu t^2/48000\ge t^2/8000$. This controls finite changes of the specified secant slope, including for bodies whose sections are not disks. It does not give a bound for unrestricted changes of both intercepts or a norm estimate for arbitrary shape perturbations.

### Independent check of a coarser constant

The following estimate also checks the endpoint pivots directly. On $[9/20,11/20]\subset[d,e]$ the difference $\mu-K_0$ is at least $6-400/81=86/81$. Integrating against $(z-c)^2$ gives at least $43/486000$, by minimizing at $c=1/2$. This suffices by itself for $\alpha\le c\le\beta$.

For $c<\alpha$ use (13). If $c\le19d/20$, keeping only the first term of the interpolation bound gives $(5/343)/400=1/27440$. If $19d/20<c<\alpha$, the possible adverse contribution on $[c,d]$ is at most

$$
\int_c^d (z-c)^2 K_0(z)\,dz
\le \int_c^d (1-c/z)^2\,dz
\le (d-c)/400 < 1/16000,
$$

because $d<1/2$ and $d-c<d/20$. The central interval still contributes at least $43/486000$, leaving $101/3888000>1/40000$. Reflection handles the right. Thus the weaker curvature modulus $1/40000$ and corresponding loss $t^2/80000$ also follow independently of the tent and variance estimates.
