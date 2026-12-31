# A sharp time-window bound and a wall-velocity criterion for PC-3970

## 1. Statements

Let $D$ be any connected bounded planar domain with smooth boundary. Holes are allowed. Use the unforced incompressible Euler equation with $u\cdot n=0$ and $\omega=\partial_1u_2-\partial_2u_1$. Put

$$
G(t)=\|\nabla\omega(t)\|_{L^\infty(D)},\qquad
P(t)=\|\partial_\tau\omega(t)\|_{L^\infty(\partial D)},\qquad
k=2/\pi .
$$

All data are smooth up to the wall. For the estimates use $\|\omega_0\|_\infty\le1$ and zero circulations on the inner boundary components. These choices are allowed in PC-3970. The outer circulation follows from Stokes' theorem. The upper bound also holds with any fixed bound on the inner circulations, changing the constant.

**Theorem 1 (unconditional).** There is a constant $C\ge 1$ depending only on $D$ such that for every $T\ge0$ and $\log N\ge 2 C e^{CT}$ there is **one** initial velocity satisfying the above normalization, $G(0)\le N$, for which

$$
\log P(t)\ \ge\ e^{kt}\big(\log N-Ce^{CT}\big)
\qquad (0\le t\le T). \tag{1}
$$

For all normalized data with $G(0)\le N$, $N\ge 2$,

$$
\log(e+G(t))\ \le\ e^{kt}(\log N+C)
\qquad (t\ge0). \tag{2}
$$

Thus the optimal power of $N$ at each fixed $t$ is exactly $e^{2t/\pi}$, up to multiplicative constants on the gradient itself. A single construction realizes the lower estimate simultaneously over a window. In particular take $T=c\log\log N$ with $0<c<1/C$. The quotient $\log P(t)/(e^{kt}\log N)$ tends uniformly to one there. The lower bound can be localized initially near any prescribed wall point. A finite cover makes constants uniform.

The lower-bound data can in addition have **nonzero total vorticity**, ruling out any reflection symmetry of the velocity as a vector field on the domain. The tracked wall particle has strictly positive initial tangential velocity. At each time of the prescribed window there is a nearby instantaneous wall stagnation point as quantified in Section 5. The particle carrying the construction need not be that zero.

**Theorem 2 (conditional, one datum).** The test in Section 4 uses only a one-sided difference of tangential wall velocities based at a material wall point, sampled at one evolving length. For the initial plateaux specified there, a sufficiently small exponentially weighted integral of the **squared outward** difference quotient yields

$$
\liminf_{t\to\infty} e^{-kt}\log P(t)>0 .
$$

The size allowed in this test increases linearly with the initial logarithmic width of the plateaux. The test makes no assumption of a fixed stagnation point, a preserved reflection, or the sign of the vorticity outside the initial plateaux. Section 5 proves the needed estimate on finite windows for the data of Theorem 1.

**Scope.** Theorem 1 orders the quantifiers as $T$, then the initial datum. It does not provide an all-time datum on a general domain. Theorem 2 identifies a sufficient long-time estimate whose unconditional validity for suitable data remains open here.

The disk construction of [Kiselev and Šverák](https://arxiv.org/pdf/1310.4799) and its [extension by Xu](https://arxiv.org/pdf/1411.1355) use a symmetry axis. [Zlatoš](https://arxiv.org/pdf/2507.04198), Theorems 1.1–1.3 and Section 3, supplies the sharp rate, an upper bound stated also on general smooth domains, and a shrinking-region argument for the symmetric lower bound. The present proof takes that argument as a starting point. Two changes are to widen a pair of regions **away from both ends**, and to charge adverse motion to an observed outer velocity difference. A separate small-support comparison controls this charge on general domains for a prescribed interval. [Denisov](https://arxiv.org/pdf/1201.1771) gives a finite-time precedent on the torus, with a different geometry and estimate.

## 2. Local velocity estimates

We use classical global smooth 2D Euler evolution and its volume-preserving flow on a smooth compact domain with boundary (see [Shkoller, Section 1](https://arxiv.org/pdf/math/0007027), applied at arbitrarily high Sobolev orders). Curling the equation gives material conservation of $\omega$. Integrating along the material boundary components gives conservation of circulation. Standard elementary elliptic facts used below are smooth Dirichlet regularity, the Hopf lemma, and interior estimates for harmonic functions, also after odd reflection across a flat zero boundary.

Use oriented arclength $\sigma$ on each wall so that the inward unit normal $\nu$ is the positive quarter-turn of $\tau=\gamma'$. Use coordinates

$$
F(\sigma,y)=\gamma(\sigma)+y\nu(\sigma),\qquad y\ge0.
$$

Restrict to a uniform tubular radius, and use local lifts of arclength. If $\gamma(q(t))$ is a wall particle and $V(t,\sigma)=u(t,\gamma(\sigma))\cdot\tau(\sigma)$, then $q'=V(t,q)$. Coordinates relative to this particle are $(x,y)=(\sigma-q,y)$. Write $\Omega(x,y)=\omega(t,F(q+x,y))$ and suppress $t$ where convenient. Fix a sufficiently small chart size $d>0$ uniform in $q$. Define

$$
H_t(r)=\frac{V(t,q)-V(t,q+r)}r,\qquad
J(r)=-\frac2\pi\int_{r<|\xi|<d,\ 0<\eta<d}
 \frac{\xi\eta}{(\xi^2+\eta^2)^2}\,\Omega(\xi,\eta)\,d\xi\,d\eta .
$$

Positive $H_t$ means compression. For $\rho=(x^2+y^2)^{1/2}$ small, the following estimates hold along particles, with constants independent of derivatives of vorticity.

$$
(\dot x,\dot y)=(-x,y)J(\rho)+O(\rho),\qquad H_t(r)=J(r)+O(1). \tag{3}
$$

Here and below constants are uniform in time under the stated normalization.

### Derivation of (3)

Write $u=\nabla^\perp\psi=(-\psi_{X_2},\psi_{X_1})$ in physical Cartesian coordinates $X$, so $\Delta\psi=\omega$. A single-valued stream function exists because the flux through each boundary component vanishes. To construct it, solve first with zero boundary values and add harmonic measures of inner components to assign their circulations. A harmonic measure here has boundary value one on its component and zero elsewhere. The matrix of normal fluxes of these measures is invertible by Green's identity and positivity of the Dirichlet energy with outer value zero. The circulations of the zero-boundary solution on the inner walls equal, up to orientation, the integrals of $\omega$ against the respective harmonic measures, again by Green's identity. Thus the added coefficients are $O(\|\omega\|_1)$ for zero inner circulations. For bounded circulations they are uniformly bounded. This gives smooth initial velocities for all the data below.

A local conformal chart $\Phi$ to the upper half-plane exists smoothly up to the wall. For example, take the imaginary part to be a positive harmonic function with smooth boundary data vanishing on a slightly larger arc and positive elsewhere, and take a local harmonic conjugate for the real part. The Hopf lemma gives nondegeneracy. Translate and rescale so that $g(z)=\Phi(F(q+\xi,\eta))$, $z=(\xi,\eta)$, satisfies $g(0)=0$, $Dg(0)=I$. All chart bounds can be made uniform by compactness.

In chart variables, the local source for $\Delta(\psi\circ\Phi^{-1})$ is $\omega\circ\Phi^{-1}$ times $|\det D\Phi^{-1}|$. Localize it with a smooth cutoff equal to one on the smaller chart. The velocity of the resulting chart stream function is given by the image kernel

$$
K(z)=\frac{(-z_2,z_1)}{2\pi |z|^2},\qquad
K_+(z,w)=K(z-w)-K(z-\bar w),\qquad \bar w=(w_1,-w_2).
$$

The rest, after subtracting the constant wall value, is harmonic with zero value on the local wall and has bounded derivatives on smaller charts. Indeed the full stream function is bounded by the maximum principle with a quadratic barrier and the harmonic-measure correction. The localized logarithmic potential is uniformly bounded as well. Odd reflection and interior estimates give the assertion. This representation and its interior version give $\|u\|_\infty\le C_D$.

In the difference of chart velocities between $g(x,y)$ and zero the contribution from $|z|\le c_0\rho$ is $O(\rho)$ by local integrability of $1/|z|$, for a fixed large $c_0$. Farther away expand to first order at zero. The remainder is bounded by $C\rho^2\int_{c_0\rho}^{O(1)} r^{-2}\,dr=O(\rho)$. In the linear part the chart Jacobian of the source cancels against chart area, leaving physical area $(1+O(|z|))\,d\xi\,d\eta$. Replacing $g(z)$ by $z$ in the kernel derivative costs $O(1/|z|)$ in that derivative because $g(z)-z=O(|z|^2)$. Replacing $g(x,y)$ by $(x,y)$ costs $O(\rho^2(1+|\log\rho|))$. The linear kernel is

$$
D_1 K_+(0,z)=\frac{2\xi\eta}{\pi|z|^4}
 \begin{pmatrix}1&0\\0&-1\end{pmatrix},
$$

where $D_1$ differentiates in the observation point. Replacing the radial exclusion by $|\xi|>\rho$ in the fixed rectangle costs $O(1)$ in the coefficient. The annulus up to $c_0\rho$ costs a constant, and for $|\xi|\le\rho$, $\eta\gtrsim\rho$ the tail is bounded by a constant times $\int_\rho^\infty \rho^2\eta^{-3}\,d\eta$. Outer cutoff changes cost a constant. The velocity transformation to wall coordinates is the identity at zero in the chosen frames and varies by $O(\rho)$, multiplying a bounded field. Subtracting $(q',0)$ removes the constant velocity. This proves (3), including its wall specialization. In particular $q'$ is allowed to be nonzero.

## 3. The companion upper estimate

For a unit vector $e_0$ the directional kernel $e_0\cdot DK(z)e_0$ has zero average on every semicircle and absolute angular integral $k/|z|^2$. Indeed in the frame of $e_0$ it is $\sin(2\varphi)/(2\pi|z|^2)$. The distributional derivative gives no point mass in this contraction because the rotation matrix is skew. In a wall chart take the odd extension of the localized chart source across the horizontal axis. The physical directional derivative at the observation point is the chart directional derivative along the rotated unit vector with factor $|\Phi'|^2$, plus bounded terms from differentiating smooth coefficients. This factor cancels the inverse area factor frozen at the observation point. Freezing costs $O(1)$ since the inverse area factor, extended evenly, is Lipschitz. Work inside a fixed small ball about the observation point where the cutoff is one. Contributions outside it are bounded.

On radii larger than $m=(e+G(t))^{-1}$ up to the fixed radius, the absolute angular integral therefore bounds the contribution by $k\log(e+G(t))+O(1)$. On smaller radii subtract the vorticity value at the observation point times $\operatorname{sgn}(z_2)$ in absolute chart coordinates. The remainder is at most $C G(t)$ times the radius, since reflecting the source into the upper half-plane can only decrease its distance to the observation point there. This costs $O(1)$. For the subtracted sign term, write $h$ for the height of the observation point. Its angular integral vanishes for radii below $h$, and the radii between $h$ and $2h$ cost a constant. At radii $r>2h$ the discrepancy from a sign split on a diameter occupies angle $O(h/r)$, integrable against $dr/r$. The diameter split cancels by the semicircle identity. Interior charts use ordinary constant subtraction. These bounds also cover $m$ exceeding the chart radius by using the smaller cutoff. Apply the singular-integral argument at interior points and then use continuity up to the wall. Thus

$$
|e_0\cdot Du\,e_0|\le k\log(e+G(t))+C .
$$

Differentiating the vorticity transport equation along particles gives $D^+\log(e+G)\le k\log(e+G)+C$ for the upper right derivative. One can take the maximum over initial labels since the flow is smooth on compact time intervals. Integration proves (2).

## 4. Propagation in a pair of moving regions

Choose a fixed initial length $R>0$ well inside the tubular chart, small enough for all uses of (3) below. Put

$$
s=\log(R/|x|),\quad h_t(s)=H_t(Re^{-s}),\quad
v=\log(y/|x|)\quad(y>0).
$$

Suppose $|h_t(0)|\le A$ throughout the time interval considered. For fixed $R$ this always holds with $A=2\|u\|_{L^\infty_{t,X}}/R$. Section 5 gives a bound independent of the small $R$ there. Using $\int_0^\infty \xi\eta/(\xi^2+\eta^2)^2\,d\eta=1/(2\xi)$ for $\xi>0$, (3) implies

$$
|h_t(s)-h_t(a)|\le k(s-a)+C_0\qquad (s\ge a\ge0). \tag{4}
$$

The following bounds hold with one common $C_0\ge1$, enlarged as necessary. Within the small chart and for $f\ge1$, when $0\le y/|x|\le f$, and for the second estimate on $y/|x|=f$,

$$
|\dot s-h_t(s)|\le C_0 f,\qquad
|\dot v-2h_t(s)|\le C_0 f. \tag{5}
$$

Indeed (3) gives errors $O(\rho/|x|)$ and on the top also $O(\rho/y)$, with another $O(1+\log(1+f))$ for changing the cutoff.

Take $0<\theta\le\min(1,k/(2C_0))$. For $0\le a<b$ consider the two closed sets on the sides $x>0$ and $x<0$ given by

$$
a\le s\le b,\qquad 0\le y/|x|\le f(s)=1+\theta\min(s-a,b-s). \tag{6}
$$

Their heights are at most $R$, since $e^{-s}(1+s)\le1$. Require $\Omega=-\operatorname{sgn}(x)$ there. This sign convention follows from the curl in the question. If this requirement holds, then

$$
h_t(s)\ge h_t(a)+k(s-a)-C_1,\qquad a\le s\le b,\qquad
C_1=C_0+4k/\theta . \tag{7}
$$

In fact use the strip between the two cutoffs in (3). At log distance $l$ the fraction of the ideal absolute vertical kernel mass above $f(l)|\xi|$ is $1/(1+f(l)^2)$. Even allowing the opposite sign there and extending by zero above the chart, the deficit is bounded by

$$
2k\int_a^b \frac{dl}{1+f(l)^2}
 \le 4k\int_0^\infty (1+\theta l)^{-2}\,dl=4k/\theta .
$$

Here $C_0$ includes the endpoint errors in (3). The widening gives a bounded total deficit. Returning to height ratio one at the inner end also keeps the endpoint error in (5) bounded.

### The test

Use initial ends $a(0)=0$, $b(0)=B$ and require the initial plateaux in (6). Define the ends by

$$
\begin{aligned}
M(t)&=\max(0,-h_t(a(t))),\qquad Z=b-a,\\
a'&=h_t(a)+L(1+M^2),\\
b'&=h_t(a)+kZ-\beta,\qquad \beta=C_1+C_0+1 .
\end{aligned} \tag{8}
$$

Only the first ODE is needed to evaluate the test. Choose $D_0=2C_1+3C_0+k$, $Q=2(D_0+3)/(3k)$ and $L\ge1$ with $L\theta>2(1+Q)(D_0+3)$. With $A_*=A+C_0$, take

$$
B_0=\frac{32}{k}(2A_*+L+\beta+D_0+1),\qquad
E(t)=\int_0^t e^{-k\tau}M(\tau)^2\,d\tau .
$$

If $B\ge B_0+32L E(t_*)$, the plateaux persist through $t_*$ with the bound

$$
\log P(t)\ge \log(1/R)+
e^{kt}\left[B-\frac{\beta+L}{k}-L E(t)\right]
\quad (0\le t\le t_*). \tag{9}
$$

The same conclusion holds at every finite time for $t_*=\infty$ under the stated integral bound. Thus it suffices to bound the **expansive** part of the wall difference at a scale determined from that same difference. No measured velocity gradient at the inner end is required.

### Verification of the test

The first ODE has $a'>0$ since $L(1+M^2)>M$. The smooth solution makes all wall quotients bounded on each compact time interval by the wall Lipschitz norm, so this ODE exists for all finite times. By (4) and (8),

$$
\begin{aligned}
Z(t)&=e^{kt}\left[B-(\beta+L)(1-e^{-kt})/k-L E(t)\right],\\
a(t)&\le e^{kt}\left[(A_*+L)/k+L E(t)\right],\\
M(t)&\le A_*+ka(t)\le e^{kt}(2A_*+L+kL E(t)).
\end{aligned}
$$

In particular $Z\ge B e^{kt}/2$, $M\le kZ/8$ and $Z\ge 4(D_0+1)/k$ under the test. These estimates do not use persistence of the plateaux.

Assume (6) is filled with the prescribed values at the instant in question. For backward invariance of the regions the forward relative velocity must point strictly out on the free faces. At $s=a$ we have $\dot s-a'\le C_0-L<0$ by (5). At $s=b$ we have $b'-\dot s\le-\beta+C_1+C_0<0$ by (5) and (7).

On the top set $z=s-a$, $w=b-s$. The material derivatives there satisfy

$$
\begin{aligned}
\dot v&\ge 2kz-2M-2C_1-C_0 f,\\
\dot z&\le kz+C_0+C_0 f-L(1+M^2),\\
\dot w&\le kw+C_0 f .
\end{aligned}
$$

For $z\le w$ the derivative of $v-\log(1+\theta z)$ is at least

$$
\frac{3k}{2}z-2M-D_0+\frac{L\theta}{1+\theta z}(1+M^2). \tag{10}
$$

Here $C_0\theta\le k/2$ and $\theta z/(1+\theta z)\le1$. If $3kz/2\ge 2M+D_0+1$ this is positive. Otherwise $z\le Q(1+M)$, and the last term exceeds $(D_0+3)(1+M)$ by $(1+M)^2\le2(1+M^2)$ and the choice of $L$. For $w\le z$ the derivative of $v-\log(1+\theta w)$ is at least $3kz/2-2M-D_0>0$, using $z\ge Z/2$ and the bounds above. At a ridge both inequalities hold, and at a corner all active free faces have the required strict sign. The wall itself is material.

For clarity, the instantaneous strict inequalities extend for a short time by compactness and continuity of the flow and the moving faces at each finite time. During this extension a backward characteristic cannot first exit across a free face because the backward relative derivative is inward. This holds at the ridge as the region is the intersection of the two top inequalities. Vorticity transport therefore propagates the plateaux for that short time. The filled condition is closed by continuity, so continuation gives the whole interval. Finally the wall values at $q\pm R e^{-b}$ differ by two. The mean value theorem on that wall arc gives $P(t)\ge e^b/R$. Since $b\ge Z$, this proves (9) and Theorem 2.

## 5. Bounding the outward strain on a prescribed interval

The point of the comparison below is that its constants are independent of how sharply the two plateaux are joined. We need the sign of the exterior contribution only down to the **outer** moving end, far above the final compressed scale. All equations in this section describe the actual solution on $D$.

### Data and scale

Take $q(0)=0$ at a prescribed wall point and put $R=\lambda$ in (6). Let $S(X_1,X_2)=(-X_1,X_2)$, let $\chi$ be a smooth radial cutoff between zero and one, equal to one in the ball of radius 2 and supported in the ball of radius 3. Choose a smooth odd nondecreasing function $p$ with $p(r)=1$ for $r\ge1$. Let $b_+$ be a nonzero nonnegative smooth bump supported inside the ball of radius $1/4$ centered at $(-4,1/2)$. Choose $m_+>0$ as below. In wall coordinates set

$$
\omega_0(F(\lambda\alpha_1,\lambda\alpha_2))
  =W_B(\alpha)=-\chi(\alpha)p(e^B\alpha_1)+m_+\lambda b_+(\alpha),\qquad \alpha_2\ge0 ,
$$

and take zero elsewhere. The two terms have disjoint supports. Take $\lambda$ small enough for the bump amplitude to be at most one. Both terms have the required weak sign on each side of the axis. Thus $G(0)\le C_g e^B/\lambda$ for $B\ge0$, with $C_g\ge1$ independent of $\lambda,B$. The initial sets (6) lie inside the radius-2 scaled ball, and $|\alpha_1|\ge e^{-B}$ there. Solve for the initial velocity as in Section 2 with zero inner circulations.

Let $X(t,\alpha)$ denote the particle position in **fixed** scaled wall coordinates $F(\lambda X_1,\lambda X_2)$, with $X(0,\alpha)=\alpha$. In this section $X$ is a scaled coordinate. As long as the vorticity support stays in the local smaller chart we have

$$
\|u(t)\|_\infty\le C\lambda . \tag{11}
$$

In fact $\|\omega(t)\|_1\le C\lambda^2$, $\|\omega(t)\|_\infty\le1$. In the image formula, splitting at distance $\lambda$ bounds the velocity by $C\lambda+C\|\omega\|_1/\lambda$. To see the size of the smooth correction here, multiply the chart logarithmic image potential of the entire support by a fixed observation cutoff equal to one around the support, vanishing before the edge of the chart. This gives zero Dirichlet data. The error in its physical Laplacian is supported on a separated annulus and has each fixed smooth norm $O(\lambda^2)$ there, by separation from the sources. The zero-boundary Poisson correction has gradient $O(\lambda^2)$ by Dirichlet regularity, as does the harmonic circulation correction. Use fixed nested charts with a positive separation in this argument. For $\lambda(1+T)$ sufficiently small, (11) now holds through $T$ by a first-exit argument starting with the support within scaled radius $5$. It also gives $|h_t(0)|\le A$ for a constant depending only on $D$ and the fixed profiles.

### Breaking the initial reflection and checking drift

The odd core alone contributes $O(\lambda^3)$ to the total vorticity because its integral in label area vanishes and the physical area element is $\lambda^2(1+O(\lambda))\,d\alpha$ on the initial support. The bump contributes $m_+\lambda^3(\int b_+ + O(\lambda))$. Also, at time zero the initial velocity obeys

$$
\frac{V(0,0)}{\lambda}
=\int \frac{\alpha_2}{\pi|\alpha|^2}W_B(\alpha)\,d\alpha+O(\lambda)
=m_+\lambda\int \frac{\alpha_2}{\pi|\alpha|^2}b_+(\alpha)\,d\alpha+O(\lambda).
$$

Indeed this is the wall image formula at zero, with the chart errors estimated just below in (12) at initial scale, using only labels of radius at most 5. The errors are uniform in $B$ and $m_+$ subject to $|W_B|\le1$. The displayed bump integrals are strictly positive. Fix $m_+$ large enough for both total vorticity and initial tangential speed to be positive for all small $\lambda$. This is compatible with the amplitude restriction by reducing $\lambda$ afterwards. Equivariance of the velocity under a reflection preserving $D$ would force the vorticity to be odd under that reflection, hence to integrate to zero.

### A comparison of two label maps

Fix a uniform scaled speed bound $U\ge1$ from (11), including the coordinate transformation. For $0\le t\le T$ track the rectangle of labels

$$
\mathcal R=[-J,J]\times[0,J],\qquad J=20(1+U)(1+T).
$$

Decrease the bound on $\lambda(1+T)$ if needed so these labels stay in the smaller chart. The scaled particle equation holds on $\mathcal R$ with a uniform error.

$$
\dot X(t,\alpha)=
\int_{\mathcal R} K_+\big(X(t,\alpha),X(t,\zeta)\big)
 W_B(\zeta)\,d\zeta + O\big(\lambda(1+T)\big). \tag{12}
$$

Here $K_+$ is the same half-plane image kernel as in Section 2. To verify (12), use the conformal chart normalized at $q(0)$ and write $g_\lambda(Z)=g(\lambda Z)/\lambda$. On the relevant box its derivative is $I+O(\lambda(1+T))$. Extend $g_\lambda$ by reflection to the lower half for the image term. Its difference from the identity has the same Lipschitz bound there and across the axis, by splitting segments at the axis. For either kernel term with source $Y$ or $\bar Y$, the relative change in the argument vector is $O(\lambda(1+T))$. By homogeneity and the derivative bound on $K$, the absolute error is at most $C\lambda(1+T)$ times the inverse distance to that source. The observation matrix transforming chart velocity to wall coordinates differs from the identity by $O(\lambda(1+T))$ in aligned frames. In physical area the source measure is transported exactly from
$\lambda^2(1+O(\lambda|\zeta|))\,d\zeta$. The two inverse factors of $\lambda$ from the kernel and speed rescaling cancel this $\lambda^2$. The smooth correction just estimated contributes $O(\lambda)$ to the scaled speed.

For the integrals of inverse distances used here, the pushforward by $X$ of label area restricted to the ball of radius 5 has uniformly bounded density and mass, by physical area preservation and the two bounded coordinate Jacobians. The same holds after reflections. This proves the error estimate without any derivatives of $W_B$.

Since $K_+(SX,SY)=-S K_+(X,Y)$, the map $Y(t,\alpha)=S X(t,S\alpha)$ satisfies (12) with $Y$ in place of $X$ and reflected weight $-W_B(S\zeta)$. This weight differs from $W_B$ by $O(m_+\lambda)$ supported in the radius-5 ball, whose contribution is absorbed in the same error by the inverse-distance bound. Hence the two maps can be compared using exactly the same weight. No symmetry of the physical flow is asserted. Set

$$
\delta(t)=\sup_{\alpha\in\mathcal R}|X(t,\alpha)-Y(t,\alpha)|.
$$

When $\delta\le1/8$, the absolute difference of the two integral terms is bounded by $C\delta\log(e/\delta)$, interpreted as zero at zero. Indeed on the union of the two distance-$4\delta$ neighborhoods in label space (distance measured between the respective images and observation points), both distances are at most $6\delta$, and the two inverse-distance integrals cost $O(\delta)$ by the density bound. Off the union use $C\delta/r^2$ where $r$ is the first distance. The integral to radius one is logarithmic and the remaining tail uses the mass bound. The reflected-source term obeys the same argument.

With $\varepsilon=C'\lambda(1+T)$ for a sufficiently large fixed $C'$, we obtain $D^+(\delta+\varepsilon)\le C(\delta+\varepsilon)\log(e/(\delta+\varepsilon))$ while $\delta+\varepsilon\le 1/8$. Since $\delta(0)=0$, integration yields

$$
\delta(t)+\varepsilon\le e\,(\varepsilon/e)^{\exp(-Ct)}
\qquad(0\le t\le T), \tag{13}
$$

provided the right side at $T$ is less than $1/8$, which closes this comparison.

### From displacement to exterior sign

All tracked labels with $\alpha_1=0$ have $|X_1|\le\delta/2$. In particular $|q(t)|/\lambda\le\delta/2$. In the scaled support, points with $X_1>\delta/2$ must have started on the right. To verify this, follow the horizontal segment at the observation height to $X_1=J/2$. Throughout this segment the inverse flow is in the tracked rectangle by the speed bound, since the scaled support lies in the ball of radius $5+UT$. This inverse-flow assertion also follows directly by running backward until the first exit from the fixed coordinate chart, which the displacement bound precludes. The right endpoint has a positive initial first coordinate. A change of sign of that coordinate along the segment would give an image of an axial label with first coordinate greater than $\delta/2$. The left side follows by the segment to $-J/2$. Consequently in coordinates relative to $q$,

$$
-\operatorname{sgn}(x)\,\Omega(x,y)\ge0
\qquad\text{for }|x|>\lambda\delta(t)
\quad\text{in the local rectangle of (3)}. \tag{14}
$$

Outside the support the assertion is automatic. All the support remains in that rectangle after reducing the bound on $\lambda(1+T)$.

Whenever $e^{-a(t)}>\delta(t)$, (3) and (14) give $h_t(a)\ge-C_2$ with a uniform $C_2$. Thus (4) and (8) imply $a'\le ka+C_3$, hence $a(t)\le C_4 e^{kt}$ as long as this strict comparison has held from time zero. All constants here are independent of $B,\lambda,T$. Choose

$$
\lambda=\exp(-C_5 e^{C_5 T})
$$

with $C_5$ sufficiently large depending only on the preceding domain and profile constants. This satisfies the chart restrictions, and (13) gives $\delta(t)<\tfrac12\exp(-C_4 e^{kT})$ throughout. Indeed it suffices that $e^{-CT}\log(e/\varepsilon)>1+\log 2+C_4 e^{kT}$ as well as the smallness needed in (13). Thus no first failure of $e^{-a}>\delta$ occurs. In particular

$$
E(T)\le C_2^2/k . \tag{15}
$$

This proves the outer scale test without using propagation of the plateaux or the initial size of the gradient.

### Instantaneous zeros during the window

Choose a fixed $z_0>0$ with $kz_0>C_1+C_2+C_0+2$. Take $B$ large enough for the test and $Z(t)\ge z_0$. Put $r(t)=\lambda e^{-a(t)-z_0}$. At each of $x=\pm r(t)$ on the wall, (5), (7), and the bound on $h_t(a)$ give

$$
-\frac{V(t,q+x)-V(t,q)}x>2 .
$$

At the label zero, $|\dot X-\dot Y|=2|V(t,q)|/\lambda$. The pointwise velocity comparison preceding (13) bounds this by $C(\delta\log(e/\delta)+\varepsilon)$. Increasing $C_5$ in the choice of $\lambda$ if necessary gives $|V(t,q)|<r(t)$ uniformly on the window. In detail, $v\log(e/v)\le C\sqrt v$ for $0<v\le1$, and the bound in (13) can be made smaller than $c_0'\exp(-2C_4e^{kT}-2z_0)$ for any fixed $c_0'>0$ by that choice. Hence $V(t,q-r)>0$ and $V(t,q+r)<0$. There is a wall zero in this open arc at each time by continuity and tangency. This neither selects a continuous branch of zeros nor identifies a zero with the material origin. The sign $V(0,0)>0$ explicitly separates them initially.

### Conclusion

Take $B=\log(N\lambda/C_g)$. For $\log N\ge 2Ce^{CT}$ with a sufficiently large fixed $C$, $B\ge B_0+32L C_2^2/k+2z_0$, and $G(0)\le N$. Substitution of (15) into (9) proves (1), absorbing $\log(1/\lambda)+\log C_g$ and fixed constants into $Ce^{CT}$. All the estimates apply simultaneously to this one solution through $T$. At fixed $T$ the loss after division of the log gradient by $e^{kt}$ is bounded independently of $N$.

The comparison becomes inconclusive at large time with $\lambda$ fixed. In particular, the upper bound in (13) then no longer guarantees separation from the outer end in (8). Controlling (15) or the more permissive test in Section 4 for one fixed smooth datum indefinitely would change the conclusion of this work.
