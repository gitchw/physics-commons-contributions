# One plane wave distinguishes a generic planar sound-soft obstacle from every competitor

**Physics Commons PC-91347 · Partial result · 曹皓玮**

## 1. Statement and scope

Write $E=C^2(\mathbb R/2\pi\mathbb Z,\mathbb R^2)$ with its usual real Banach norm and let $\mathcal E$ be its open subset of regular embeddings. For $\gamma\in\mathcal E$ let $D_\gamma$ be the bounded Jordan domain it encloses. We identify an obstacle with its closure and use $\Omega_D=\mathbb R^2\setminus\overline D$. For $k>0$ and $d\in S^1$ write

$$
 u_D(x)=e^{ikd\cdot x}+v_D(x),\qquad
 (\Delta+k^2)u_D=0\ \text{in }\Omega_D,\qquad u_D|_{\partial D}=0.
$$

The scattered wave is outgoing with $\sqrt r(\partial_r-ik)v_D\to0$ uniformly and
$v_D(r\omega)=r^{-1/2}e^{ikr}(F_D(\omega;k,d)+o(1))$. The measurement is the complex function of **all** $\omega\in S^1$ for **one** $(k,d)$.

**Theorem 1.** There is a residual subset of $\mathcal E$ such that each of its members satisfies

$$
 \forall k>0,\quad\forall d\in S^1,\quad
 \forall\, C^2\ \text{regular Jordan domains }D',\qquad
 F_{D_\gamma}(\cdot;k,d)=F_{D'}(\cdot;k,d)
 \ \Longrightarrow\ D'=D_\gamma .
 \tag{1}
$$

The exceptional set can also be avoided almost surely by a single explicit random perturbation of arbitrarily small $C^2$ norm, added to **any** prescribed embedding (Theorem 3). For an analytic starting embedding this gives smooth examples analytic except at a single point. No bound on diameter, curvature or frequency, no convexity, no common positioning and no genericity assumption on $D'$ enter (1). The equality compares obstacles in the laboratory frame.

Here residual means containing a countable intersection of open dense sets in the specified topology. The conclusion is simultaneous in the illumination parameters. Each implication in (1) uses a single experiment. The exceptional set here concerns parametrized embeddings. The uniqueness property itself is invariant under reparametrization. This leaves exceptional shapes unresolved.

The main step concerns only the **true** exterior field. A zero arc means a nontrivial regular open curve segment on which the complex field vanishes.

**Theorem 2.** For the normalized plane wave $e^{ix_1}$, the set of embeddings whose total field has an exterior zero arc is contained, for **each** positive integer $m$, in a countable union of real analytic submanifolds of $E$ of codimension $m$ (local pieces suffice). Even allowing **some** $k>0,d\in S^1$, this set is meagre. It is contained in a Borel null set for any law obtained by adding to a fixed curve a random Fourier series with independent, absolutely continuously distributed real coefficients in every coordinate and mode, whenever the series converges in $E$ almost surely.

The proof finds an obstruction to persistent exterior zero arcs. A linear dependence between first derivatives forces a real phase relation on the wall. The logarithmic term of the Helmholtz Dirichlet-to-Neumann kernel then makes the corresponding second derivative have infinite rank. This also handles singular points of the equations defining the exceptional set.

The source discussion and links are in [references.md](references.md). In particular, Liu's fixed-pair probability statement has different quantifiers. Honda, Nakamura and Sini use nonanalyticity throughout the boundary. The boundary-contact step below uses Wu--Yang, Lemma 7.1, as prior work. We state exactly the local expansion needed here and do not claim that boundary lemma as a new result. A separate [counting argument](count.md) gives a bound even for exceptional single-wave data.

## 2. Analytic dependence and the two boundary variations

Until §7 take $k=1,d=(1,0)$. All shape differentials are real. We use $\nu$ pointing from the obstacle into its exterior. Let $W(f)$ solve the outgoing exterior equation with Dirichlet trace $f$, and $\Lambda f=\partial_\nu W(f)$. Let $G_x(y)$ denote the outgoing Dirichlet Green function with $(\Delta_y+1)G_x=-\delta_x$. Put

$$
 p_x(y)=\partial_{\nu_y}G_x(y),\qquad q(y)=\partial_\nu u(y).
$$

Green's formula gives $W(f)(x)=\int_{\partial D}p_x(y)f(y)\,ds_y$. There is **no complex conjugation** in this formula. The boundary term at infinity for two outgoing solutions vanishes. The normal to the exterior domain at its inner boundary is $-\nu$. The same identity for two boundary inputs gives bilinear symmetry of $\Lambda$.

### 2.1. Dependence on a curve and a point

The map $(\gamma,x)\mapsto u_{D_\gamma}(x)$ is real analytic on the open set $x\in\Omega_{D_\gamma}$. Here are details to specify the topology and the shape calculus being used.

Truncate at a fixed large circle of radius $R$ enclosing the obstacle and the evaluation point. On that circle use the exact outgoing Dirichlet-to-Neumann operator $T_R$ for the scattered wave. With $p=e^{ix_1}$ the outer condition on $u$ is $(\partial_r-T_R)u=(\partial_r-T_R)p$. On the space of $H^1$ functions with zero inner trace the form is

$$
 \int (\nabla u\cdot\nabla\bar w-u\bar w)
       -\langle T_R u,w\rangle_{\partial B_R}.
$$

Here and below the trace in a boundary pairing is implicit. In angular Fourier modes $n$ the multiplier of $T_R$ is
$H_{|n|}^{(1)\prime}(R)/H_{|n|}^{(1)}(R)=-|n|/R+O((1+|n|)^{-1})$ at large order, as detailed in §3. Thus replacing the volume mass term by $+\int u\bar w$ and the multiplier by $-|n|/R$ gives a coercive form with compact difference, by compact volume embedding and the trace theorem. The original operator is injective by outgoing Dirichlet uniqueness after continuing across the circle, hence invertible. This argument also gives the continuous forced solution operator used below. Nonzero inner data are handled by a trace lifting. The Green function is $\Phi_x-W(\Phi_x|_{\partial D})$, with $\Phi_x(y)=(i/4)H_0^{(1)}(|y-x|)$. In particular its pole has coefficient $-1/(2\pi)$ in front of $\log|y-x|$.

Near a base embedding extend its small displacement linearly and continuously to a compactly supported $C^1$ vector field near the wall. For instance, use the base curve's normal collar coordinates, keep the displacement constant along normals near the wall and multiply by a cutoff. For a small displacement of $x$ use an independent cutoff translation on a ball about $x$, disjoint from the collar. Adding both fields to the identity gives a diffeomorphism $\Phi$ unchanged near the outer circle. In the fixed domain the coefficients are $\det D\Phi$ and
$(\det D\Phi)(D\Phi)^{-1}(D\Phi)^{-T}$. They depend real analytically in $L^\infty$ on both displacements. Inversion by a local Neumann series gives analytic dependence in $H^1$. On a fixed small ball about the base point the pulled-back field still solves the constant-coefficient equation, since the change there is translation. Evaluation at its center is bounded on this closed solution subspace by interior estimates. This proves the assertion without evaluating arbitrary $H^1$ functions at points.

For clarity, the direct-problem facts used here follow from outgoing Hankel separation outside a circle and standard elliptic regularity. In particular a radiating field with zero far field has all outgoing coefficients zero by taking each angular Fourier component of the asymptotic expansion. For the homogeneous exterior Dirichlet problem the imaginary part of Green's identity makes the outgoing flux zero, hence all coefficients zero. Interior unique continuation then applies. Up to a $C^2$ Dirichlet wall the fields with smooth data are $C^1$ locally, by boundary regularity (one can use local $W^{2,p}$ estimates for $p>2$). They are smooth on smooth patches away from a pole.

### 2.2. Mixed derivatives on disjoint supports

For a smooth base embedding and smooth real normal speeds $h,g$ with disjoint compact supports on the boundary, take the affine two-parameter displacement $(s h+t g)\nu$ with **base** normal. The first and mixed derivatives of the field at fixed physical points are

$$
 u_h=-W(hq),\qquad
 u_{hg}=W\big(h\Lambda(gq)+g\Lambda(hq)\big).
 \tag{2}
$$

Indeed the derivatives solve the homogeneous equation and are outgoing because the incident wave stays fixed. Differentiating the moving zero trace once gives $-h q$. Twice it gives
$-h\partial_\nu u_g-g\partial_\nu u_h-hg\,\partial_{\nu\nu}u$.
The last term is multiplied by $h g$ and therefore vanishes because the two supports are disjoint. This uses an affine boundary motion, so there is no acceleration term. To justify boundary differentiation, use smooth extension fields in the pullback of §2.1. Derivatives of the pulled-back solution in $H^1$ satisfy the differentiated elliptic equations with smooth coefficients and homogeneous inner trace. Local boundary estimates applied successively to difference quotients upgrade convergence to every finite Sobolev order near the wall. More explicitly, subtract the differentiated equation from the quotient equation. The right hand side consists of coefficient remainders times derivatives of the lower variations and terms tending to zero by the preceding order of regularity. The local Dirichlet estimate on a smaller collar raises the order, starting from the $H^1$ convergence. The chain rule then gives the physical derivatives and the displayed traces. Fixed-point differentiation away from the wall and the fixed outer condition give the equation and radiation condition. Only these disjoint-support mixed variations will be used.

## 3. The local kernel on a circular patch

Suppose a smooth boundary agrees on an open arc with a circle of radius $R$, and the local exterior is on the outside of that circle. On any sufficiently short smaller arc use arclength $s,t$. Write $L(s,t)$ for the off-diagonal kernel of $\Lambda$ relative to arclength. It is smooth off the diagonal, symmetric, and satisfies

$$
 \operatorname{Re}L(s,t)=
 \frac{1}{4\pi R^2\sin^2((s-t)/(2R))}
 -\frac1{2\pi}\log\big(2|\sin((s-t)/(2R))|\big)+O(1).
 \tag{3}
$$

The imaginary part extends smoothly across the diagonal. It is important here that the coefficient of the logarithm is nonzero.

For the exterior disk, write $H_n=H_n^{(1)}$. Separation gives multipliers $b_n=H_n'(R)/H_n(R)$ for modes of absolute order $n$. The Bessel recurrences, fixed-argument large-order asymptotics and Wronskian give

$$
 b_n=-\frac nR+\frac{H_{n-1}(R)}{H_n(R)}
     =-\frac nR+\frac R{2n}+O(n^{-2}),
 \qquad \operatorname{Im} b_n=\frac{2}{\pi R |H_n(R)|^2}.
$$

For the error estimate, the ratio $H_{n-2}/H_{n-1}$ is $O(n^{-1})$ by large-order asymptotics. Take the reciprocal of $2(n-1)/R-H_{n-2}/H_{n-1}$ to get the stated ratio. The imaginary parts decrease faster than any power. In
$(2\pi R)^{-1}\sum_{n\in\mathbb Z} b_{|n|}e^{in(s-t)/R}$ the error series converges absolutely. For $\theta=(s-t)/R\ne0$ modulo $2\pi$, the Abel sums of $\sum_{n\ge1} n\cos(n\theta)$ and $\sum_{n\ge1}\cos(n\theta)/n$ are $-1/(4\sin^2(\theta/2))$ and $-\log(2|\sin(\theta/2)|)$, by the differentiated geometric series and integrated geometric series. This yields (3) off the diagonal. For general $k$ the logarithmic coefficient would be $-k^2/(2\pi)$.

Here is a localization justification. Give the disk and the actual obstacle identical data $f$ supported on a small common subarc, zero elsewhere. Cut the disk solution off in a common collar with a smooth spatial cutoff $\chi$ equal to one near the closed subarc. The difference of the actual solution and $\chi W_{\rm disk}(f)$ has zero boundary values and a volume source from the commutator with $\chi$, supported away from the data. This source has a smooth kernel in its spatial variable and the input point on a still smaller arc, up to the wall. Indeed, on the transition region local homogeneous boundary and interior estimates bound all receiver derivatives of the disk solution by $C_j\|f\|_{H^{1/2}}$. Thus the receiver kernel is smooth with values locally in $H^{-1/2}$ in the input angle. Rotation invariance transfers any number of input angle derivatives to the negative receiver angle derivative, so local Sobolev embedding gives joint smoothness. In this argument inputs are tested inside a slightly larger subarc, with the transition still separated. Solving for the difference using the bounded forced operator of §2.1 and taking its normal derivative near the subarc preserves joint smoothness, by differentiation in the input point and local elliptic estimates. This proves (3) modulo a smooth kernel and gives the claimed smooth imaginary part. For the disk the same rotation argument applies at any pair of disjoint wall subarcs. Adding the smooth correction thus gives smoothness at every off-diagonal pair in the smaller arc.

## 4. An infinite-rank obstruction

Consider $m$ distinct exterior points $x_j$ on fixed straight lines $x_j^0+\mathbb R e_j$. Suppose $u(x_j)=0$ and
$A_j=\partial_{e_j}u(x_j)$ satisfies $\operatorname{Re} A_j\ne0$. In a neighborhood in $\mathcal E$ solve

$$
 \operatorname{Re}u_\gamma(x_j^0+\tau_j(\gamma)e_j)=0,\qquad
 f_j(\gamma)=\operatorname{Im}u_\gamma(x_j^0+\tau_j(\gamma)e_j).
 \tag{4}
$$

Use the local branches through these points. All functions are real analytic by §2.1 and the implicit function theorem. Shrink the neighborhoods to keep the points distinct and exterior and the real derivatives nonzero.

**Lemma.** At a smooth embedding with a circular patch as in §3, if a nonzero real combination $f=\sum_j\lambda_j f_j$ has $Df=0$, its Hessian on $E$ has infinite rank.

**Proof.** Define the real projection
$\ell_j(z)=\operatorname{Im}z-(\operatorname{Im}A_j/\operatorname{Re}A_j)\operatorname{Re}z=\operatorname{Im}(z\,\overline{A_j}/\operatorname{Re}A_j)$.
The first derivative of $f_j$ is $\ell_j(u_h(x_j))$. Its second derivative differs from $\ell_j(u_{hg}(x_j))$ by a finite-rank form. Indeed the additional terms before projecting are

$$
 (\partial_{e_j}u_h)\tau_{j,g}
 +(\partial_{e_j}u_g)\tau_{j,h}
 +(\partial_{e_j}^2 u)\tau_{j,h}\tau_{j,g}.
$$

The term $A_j\tau_{j,hg}$ is killed by the projection, which is valid because the real part in (4) vanishes identically. Each displayed term is a product of first-order scalar functionals up to a scalar coefficient. We regard complex-valued terms as pairs of real functionals.

Set $c_j=\lambda_j\overline{A_j}/\operatorname{Re}A_j$, $P=\sum c_j p_{x_j}$, and $V=\sum c_j G_{x_j}$. Using (2) and all real test speeds gives $\operatorname{Im}(Pq)=0$ on the patch. If the Hessian had finite rank, the off-diagonal form with kernel

$$
 B(s,t)=\operatorname{Im}\left\{
 L(s,t)\,[P(s)q(t)+P(t)q(s)]\right\}
 \tag{5}
$$

would have uniformly bounded matrix ranks on disjoint row and column point sets. Indeed (2), symmetry and the formula for $W$ give precisely this kernel for disjoint supports after subtracting the finite-rank terms. Apply the form to smooth unit-integral bumps about the two finite sets and shrink their supports. Rank at most a fixed number is closed under matrix limits. This avoids making any assertion about terms supported on the diagonal.

There is an interval where $q\ne0$. Otherwise zero Cauchy data would force $u$ to vanish. Write $q=|q|e^{i\varphi}$ there and $P=\rho\, \bar q$ with $\rho$ smooth and real. On the circular patch, $q$ and $P$ are real analytic boundary traces by odd reflection across the analytic circle, so $\rho$ and a local lift of $\varphi$ are real analytic wherever $q\ne0$. Neither $\varphi$ nor $\rho$ can be constant on any subinterval. Their derivative zero sets are therefore discrete, and there is a smaller interval on which $\rho'\varphi'\ne0$.

* A constant $\varphi$ gives zero Cauchy data for $\operatorname{Im}(e^{-i\varphi}u)$. This contradicts the incident sinusoid at infinity.
* A constant $\rho$ gives zero Cauchy data for $V-\rho\bar u$. Continuation in the connected exterior minus the finitely many points contradicts the logarithmic pole at any $x_j$ with $c_j\ne0$.


The imaginary part of the bracket in (5) equals

$$
 (\rho(s)-\rho(t))\operatorname{Im}(\bar q(s)q(t))
 =(t-s)^2 a(s,t),\qquad
 a(s,s)=-\rho'(s)|q(s)|^2\varphi'(s)\ne0,
$$

with $a$ smooth. In (3) the inverse-square term times this factor extends smoothly. The imaginary part of $L$ also contributes a smooth term. After subtracting these smooth terms the row at $s$ has expansion

$$
 -\frac{a(s,s)}{2\pi}(t-s)^2\log|t-s|+O((t-s)^2).
 \tag{6}
$$

It has no $C^2$ extension at $s$, since the quotient by $(t-s)^2$ is unbounded while both the value and first-order Taylor coefficient of any such extension must vanish. A bounded remainder in (3) suffices.

Choose arbitrarily many distinct row points in this interval. Their rows as functions on the interval with those points deleted are linearly independent. At any row's own point all other rows extend smoothly. An alleged dependence would give the missing smooth extension. Independent functions admit an invertible evaluation matrix at some equally many column points in their common domain, since the evaluation vectors span. This contradicts the rank bound and proves the lemma. $\square$

## 5. From the Hessian to countably many submanifolds

We give details because smooth curves with a circular patch need only be dense **inside certain constrained families**, and an assertion of density in the ambient space alone would be insufficient.

**Patch lemma.** Every nonempty relatively open piece of a finite-codimensional $C^1$ submanifold of $\mathcal E$ contains a smooth embedding as in §3.

Locally write the submanifold as $H=0$ with $H$ a $C^1$ submersion to $\mathbb R^r$. Choose $r$ smooth directions $v_i$ on which $DH$ is invertible by density of smooth curves in $E$. Approximate a point by smooth embeddings and correct in the span of the $v_i$ by the implicit function theorem. This gives a smooth point $\eta$ on the piece. For $r=0$ no correction is needed.

There is a parameter $t_0$ with strictly positive bending toward the interior. For example, at a point farthest from an interior center the enclosing disk is tangent. Twice differentiating squared distance in arclength gives inward curvature at least the reciprocal radius. Consider $\eta_b=\eta+\sum b_i v_i$ near $b=0$. At $t_0$ all these embeddings still have positive inward curvature. Replace them near $t_0$ by their osculating circles, parametrized to agree through the second jet, using a cutoff equal to one on $|t-t_0|<\epsilon/2$ and zero for $|t-t_0|\ge\epsilon$. For the circle take signed arclength equal to the quadratic Taylor polynomial of the curve's local arclength from $t_0$. This matches the speed and tangential acceleration as well as the normal acceleration. The jet match persists after differentiating in $b$. Taylor's formula bounds the difference and its first two derivatives with respect to $t$ by $C|t-t_0|^{3-j}$ for order $j=0,1,2$, also for the first $b$ derivatives. The cutoff costs at most $C_j\epsilon^{-j}$, so the resulting families converge in $C^1_b(E)$ to $\eta_b$. Their $H$ maps therefore converge in $C^1$ on a small compact $b$-ball to one with an invertible derivative at its zero. A zero persists near zero, for example by contraction with the inverse derivative at zero. The corrected member retains a circular patch and lies in the chosen piece. $\square$

Now fix a chart (4) with $m$ distinct tracked points. Its simultaneous zero set contains no nonempty relatively open piece of a real analytic submanifold of codimension $r<m$. Otherwise apply the patch lemma within the piece. At that point the $m$ differentials annihilate a common tangent space of codimension $r$, so some nonzero real combination has derivative zero. Since the combination vanishes on the submanifold, its Hessian vanishes on tangent times tangent by differentiating a local parametrization twice. Such a form has rank at most $2r$ by splitting off an $r$-dimensional complement. This contradicts §4.

It follows that the simultaneous zero set is covered by countably many real analytic submanifold pieces of codimension $m$. Here is the elementary covering argument. Start with the open chart, of codimension zero. On each piece obtained at codimension $r<m$, at every common zero at least one restriction $f_j$ has nonzero analytic germ, by the preceding paragraph. In local coordinates let $l\ge1$ be its first nonzero Taylor degree. Some direction $v$ from a countable dense set evaluates this homogeneous polynomial nontrivially. Then $D_v^{l-1} f_j=0$ at the point and its $v$ derivative is nonzero. Its regular zero locus in the piece is an analytic hypersurface containing the point. Take all choices of chart, $j,l,v$ and continue inductively. All atlases can be chosen countable by separability and second countability. The hypersurfaces only have to **cover** the desired points. No infinite-dimensional stratification theorem is assumed.

## 6. Capturing every exterior arc

The real part of the total field is nontrivial by its behavior at infinity. At an interior zero of a nontrivial real Helmholtz solution its first nonzero homogeneous Taylor term is harmonic. In two dimensions its angular zeros are simple, and the leading gradient has constant nonzero magnitude on the unit circle, as seen from $\operatorname{Re}(c(s+it)^n)$ with $c\ne0$. Thus critical zeros are isolated. In particular there are arbitrarily many different points of any exterior zero arc where the real gradient is nonzero.

Around each of $m$ such points choose disjoint small boxes. A coordinate derivative of the real part is nonzero, so on the arc one can choose a nearby point on a coordinate-parallel line with rational transverse coordinate, where that derivative is still nonzero. The arc is locally a graph over an interval in the transverse coordinate. For each ordered tuple of these lines, the configurations of embeddings and distinct exterior simple real roots on the lines are locally parametrized by (4). This space is second countable as a subspace of $\mathcal E\times\mathbb R^m$. Choose a countable subcover of implicit charts. Requiring the imaginary parts to be zero now gives exactly the equations treated in §5. This proves the fixed-wave assertion of Theorem 2.

## 7. All frequencies and directions at once

Use the two real parameters $b=(b_1,b_2)=k d\ne0$ and put

$$
 T_b x=(b_1x_1+b_2x_2,-b_2x_1+b_1x_2).
$$

This is a rotation and a dilation by $k$. In the new coordinates the incident wave is $e^{ix_1}$, the wavenumber is one and outgoing fields remain outgoing. In particular an exterior zero arc is carried to an exterior zero arc. This is a change of variables in the proof only. In this section the exterior zero arc is tested for $D_\gamma$ at $(k,d)$ and equivalently for $D_{T_b\gamma}$ at the normalized wave. No laboratory positions are identified.

Take $m=3$ in §6. Pull each local codimension-three manifold back by $(\gamma,b)\mapsto T_b\gamma$. Its three defining differentials are still independent **in the curve variable alone**, since $T_b$ is invertible there. Choose three real vector Fourier modes on which that derivative is invertible. This is possible because trigonometric polynomials are dense in $C^2$ (apply Fejér approximation also to the derivatives). Use the ordinary real Fourier coefficient projections to split $E=Y\oplus\mathbb R^3$ into the remaining part and these coordinates. Locally the pullback is

$$
 \gamma=(y,z),\qquad z=\psi(y,b),\qquad y\in Y,\ z\in\mathbb R^3,
 \tag{7}
$$

with $\psi$ analytic. Use countably many product neighborhoods and cover the $b$ neighborhoods by countably many compact boxes inside them. On each box, for fixed $y$ the possible $z$ form a compact Lebesgue-null subset of $\mathbb R^3$ since a $C^1$ image of a compact two-dimensional box has three-dimensional measure zero. For instance, subdividing into squares of side $\epsilon$ gives $O(\epsilon^{-2})$ image balls of radius $O_y(\epsilon)$.

The projected set for a compact box is relatively closed over the open $y$ neighborhood by compactness in $b$. It has empty interior by the null sections, hence is nowhere dense there and in the ambient space. It is Borel. With independent absolutely continuously distributed Fourier coefficients, condition on all but these three coordinates. The conditional distribution of $z$ has a density, so the projected set has probability zero. A fixed translation merely translates the respective laws. Countable union proves both assertions of Theorem 2. In particular we did not take an uncountable union of fixed-wave null sets.

## 8. A competitor that lies inside the true obstacle

Suppose the true field has no exterior zero arc and $D'$ has the same data. By outgoing uniqueness in the far-field formulation (§2.1) and continuation the fields agree on the unbounded common exterior $G$.

If $D'$ has an interior point outside $\overline D$, connect a distant point to it by a path in $\Omega_D$. At the first contact with $\overline{D'}$ a small disk in $\Omega_D$ sees a regular arc of $\partial D'$ with its local exterior side in $G$. Indeed that side is connected in a small boundary chart and meets the approach path. The true field would vanish on this exterior arc. Consequently $D'\subset D$ and $G=\Omega_D$. This argument allows intersecting boundaries and arbitrary bounded components of the common exterior.

We record the needed contact fact from the proof of Wu–Yang, Lemma 7.1. If $\partial D'$ touches $\partial D$ in this nested situation then they agree locally at every contact, hence agree globally by connectedness. We use the local expansion proved in Wu--Yang, Lemma 7.1 (arXiv:2612.38266v1, p. 54). The local step in their proof treats two bounded $C^2$ Jordan domains with equality of the total fields in the unbounded common exterior and a common tangent/exterior side at the contact. In their local coordinates, with the common exterior above the graphs $t=g(s)$ and $t=f(s)$, it gives for some integer $n\ge1$ and $c\ne0$

$$
 \partial_t \operatorname{Re}u(s,t)=c s^{n-1}+o(|s|^{n-1}),\qquad g(s)\le t,\quad |t|\le C s^2 .
 \tag{8}
$$

We have checked this fixed-version lemma and use it as prior work rather than claiming its boundary regularity argument as a new theorem. Put $v=\operatorname{Re}u_{D'}$ in these coordinates.

The field $v$ vanishes at both ends of $[g(s),f(s)]$, by the inner condition and agreement from the outer exterior. Rolle's theorem and (8) preclude any strict gaps arbitrarily near zero. Thus the contact set is open and closed on the outer curve. If nonempty, the curves and their Jordan domains coincide, exactly as in the cited lemma.

It remains that $\overline{D'}\subset D$ strictly. Then $\partial D$ is a regular curve in the interior zero set of $\operatorname{Re} u_{D'}$ and is real analytic everywhere. Even at a critical zero, rotate to make the tangent horizontal and write the real analytic solution as $V(s,t)$ centered at that point. For its leading harmonic order $n$, $s^{-n}V(s,sa)$ extends real analytically to $s=0$. There it is the leading polynomial at $(1,a)$, with a simple zero at $a=0$ by tangency and simplicity of angular zeros. The analytic implicit function theorem gives a unique slope graph $a(s)$ near zero, followed by both sides of the regular curve. This proves the assertion at the critical zero too.

We have proved a deterministic implication useful on its own. **Any obstacle with at least one geometrically nonanalytic point and no exterior zero arc for the given wave is distinguished from every competitor.**

## 9. Residual and explicit probability conclusions

If the image is analytic near $\gamma(0)$, with $N$ the unit normal there, then

$$
 \left|N\cdot\left(\gamma(t)-\gamma(0)-t\gamma'(0)-\tfrac12t^2\gamma''(0)\right)\right|
 \le M |t|^3
 \tag{9}
$$

for some integer $M$ and $|t|\le1/M$. Indeed use tangent and normal coordinates. The tangential coordinate is $b t+O(t^2)$, $b\ne0$, and the analytic normal graph starts at quadratic order. This works even if the parametrization is merely $C^2$. For fixed $M$ the condition is relatively closed with empty interior. At a curve satisfying it, add a small nonzero multiple of a cut off $|t|^{5/2} N$, leaving its two-jet unchanged. The bound fails. Hence generically the image is nonanalytic at this designated point. Combining §§7–8 proves Theorem 1.

**Theorem 3 (one explicit smooth perturbation law).** Define the periodic function

$$
 B(t)=
 \begin{cases}
 \exp(-1/\sin^2(t/2)),&t\notin 2\pi\mathbb Z,\\
 0,&t\in 2\pi\mathbb Z .
 \end{cases}
$$

It is smooth, flat at zero and analytic away from zero modulo $2\pi$. Fix any $\gamma_0\in\mathcal E$. Let $e_2=(0,1)$ and take independent uniform $[-1,1]$ scalar variables for $a$ and every real coordinate of the vectors $A_0,A_n,B_n$. For every fixed sufficiently small $\epsilon>0$, with probability one the embedding

$$
 \gamma(t)=\gamma_0(t)+\epsilon\left[
 a B(t)e_2 + A_0+
 \sum_{n\ge1}2^{-n}(A_n\cos nt+B_n\sin nt)\right]
 \tag{10}
$$

satisfies (1). The perturbations have $C^2$ norm at most $C\epsilon$ with a deterministic $C$, so $\epsilon$ may be made arbitrarily small and all draws remain embeddings. For arbitrary fixed $\epsilon>0$ the conclusion holds almost surely on the event of being an embedding. If $\gamma_0$ is already nonanalytic **as a parametrized map** at zero one may set $a=0$ deterministically.

Condition on $a$ and apply Theorem 2 to the independent Fourier coordinates. It remains to check geometric nonanalyticity at zero. Almost surely $\eta=\gamma_0+\epsilon a B e_2$ is nonanalytic as a map there. Indeed, two different analytic choices would have a nonanalytic difference, since the flat germ is nonzero on both punctured sides. In the deterministic case the same nonanalyticity is assumed. The Fourier series for every realization is analytic in the strip $|\operatorname{Im} t|<\log 2$, by uniform convergence on smaller strips. Consequently $\gamma$ is nonanalytic as a parametrized map at zero for **every** Fourier realization with such $\eta$.

Write $\gamma=(X,Y)$. Almost surely $X'(0)\ne0$, by the first horizontal sine coefficient. Now hold fixed $a$ and all Fourier coordinates except the first **vertical** sine coefficient. If two distinct values produced analytic image germs, write them as graphs $Y_i(t)=g_i(X(t))$ with $g_i$ analytic. Subtracting gives

$$
 (g_1-g_2)(X(t))=c\sin t,\qquad c\ne0 .
$$

The function $g_1-g_2$ has nonzero derivative at $X(0)$, since its derivative times $X'(0)$ is $c$. Its analytic local inverse makes $X(t)$ analytic, then $Y_i(t)$ analytic too. This contradicts nonanalyticity of the parametrized map. At most one coefficient value can succeed.

For measurability, on $X'(0)\ne0$ an analytic image germ is equivalent to the existence of positive integers $M,L,j$ and real $c_n$ with $|c_n|\le M L^n$ such that on $|t|\le1/j$,

$$
 |X(t)-X(0)|\le(2L)^{-1},\qquad
 Y(t)=\sum_{n\ge0}c_n(X(t)-X(0))^n.
$$

For fixed integers these conditions project to a closed set of parametrizations, by compactness of the product of the coefficient intervals and uniform convergence from the geometric bound. The same test with $X(t)-X(0)$ replaced by $t$ applies to analytic parametrizations coordinatewise. Thus the conditional arguments use measurable events. Fubini and §8 prove Theorem 3.

For analytic $\gamma_0$ the image in (10) is almost surely $C^\infty$ with **exactly one nonanalytic point**. One can start, for example, with arbitrarily large dilates of the positive radial graph $r(t)=2+\cos(3t)$, which has inward dents since $r^2+2(r')^2-rr''<0$ at its radial minima. Small $C^2$ perturbations preserve a negative-curvature patch. The starting parametrization can be shifted to put the junction inside such a dent, where it is not a supporting point. This puts the example outside a uniqueness test based only on nonanalytic support points. There is no restriction on the competing curve.

**Smooth topology.** The residual conclusion of Theorem 1 also holds in the space of smooth embeddings with its usual $C^\infty$ topology. The projected covers in §7 are countable unions of relatively closed sets over open coordinate neighborhoods. Restricted to smooth curves they remain relatively closed with empty interior there, since the same three smooth Fourier modes can be varied by arbitrarily small amounts. The open locus $X'(0)\ne0$ is dense by a horizontal sine perturbation. On it, the analytic graph condition is covered by the closed sets just described. Each has empty interior in the smooth topology, since (10) avoids the condition almost surely and can be confined to any prescribed neighborhood. Indeed only finitely many derivative seminorms are required for a basic neighborhood and the random series has uniform bounds in every fixed order. This proof avoids inferring genericity in a finer topology by mere restriction of a residual set.

## 10. What remains

The result is a generic global identifiability theorem. It supplies neither an effective decision procedure for a given embedding nor stability for noisy data. A distinct equal-data pair could still involve a true exterior zero arc in the exceptional family of Theorem 2, or an everywhere analytic outer candidate with a strictly smaller competitor. The argument does not construct either possibility. It uses no extra illumination, reflector or change of boundary condition.
