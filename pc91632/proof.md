# A continuous path of single-core Norbury rings

## 1. Statement and inputs

**Theorem.** In [Physics Commons PC-91632](https://openrsi.foundation/openrsi-physics/commons/p/PC-091632/), the answer is yes. Every centered solution at positive flux has one contractible meridional section, with closure in the open half-plane. The space of centered solutions at positive flux is locally path connected in the prescribed topology. These statements give the requested path, allowing folds.

Put $x=(x',z)\in\mathbb R^4\times\mathbb R$, $r=|x'|$, and work throughout at speed $2$ and relative vorticity $15$ in the core. Use the notation

$$
\psi=r^2 v,\qquad F=v-1-k/r^2,\qquad
\Omega=\{x:r>0,\ F(x)>0\},\qquad D=\{(r,z):r>0,\ F(r,z)>0\}.
$$

Here $v=v(r,z)$ is nonzero, even in $z$, strictly decreasing in $z>0$ and decays at infinity. Its equation and energy space are

$$
-\Delta_5 v=15\,\mathbf 1_\Omega,\qquad v\in D^{1,2}(\mathbb R^5).
$$

Write $S$ for the space of these centered pairs $(k,v)$, $k\ge 0$, with the product of the usual topology and the gradient norm. For the zero-flux equation take $F=v-1$.

We use the following inputs from [Qin and Zhan, arXiv:2611.39903v1](https://arxiv.org/html/2611.39903v1) (QZ).

* Theorem 1.1 and Lemma 2.6 give common support bounds on bounded flux intervals and subsequential convergence to a nonzero centered solution in energy and $C^{1,\beta}$ for $0<\beta<1$ when the fluxes converge.
* Corollary 2.7 gives uniqueness at and near zero, with Hill's solution at zero. Theorem 1.2 gives the unique continuous large-flux branch.
* Corollary 2.8 and its proof give the connected Amick–Turner continuum through Hill at all fluxes, the energy identification (2.20), and the possibility of centering its members by axial translations. We use this account of the continuum. We address continuity of centering in Section 7.

Sections 2–5 prove the geometric assertion without a branch or a variational hypothesis. The key comparison is between a split dilation identity and a Dirichlet estimate on spherical belts. Sections 6–7 treat the topology of the solution set.

## 2. Angular monotonicity without prior regularity at the equator

Take $k>0$. The core is bounded by decay and stays away from $r=0$ because $v$ is bounded. As in QZ (1.2) and Lemma 2.1, local elliptic regularity gives $W^{2,p}_{\rm loc}$ for every finite $p>1$ and $C^{1,\beta}$ for every $0<\beta<1$. Uniqueness of the decaying Newtonian potential gives

$$
v(x)=\int_\Omega N(x-y)\,dy,\qquad N(\xi)=\frac{15}{8\pi^2}|\xi|^{-3}.
$$

In the meridian set $r=\rho\cos\theta$, $z=\rho\sin\theta$, $|\theta|<\pi/2$. Write

$$
L=\partial_{rr}+3r^{-1}\partial_r+\partial_{zz},\quad
X=z\partial_r-r\partial_z=-\partial_\theta,\quad
h=-F_z,\quad w=XF .
$$

We claim $w\ge 0$ for $r,z>0$. In this quadrant $h>0$, so all zeros of $F$ there are regular. With $d\mu=r^3\,dr\,dz$, use $\delta(F)d\mu=r^3 ds/|\nabla F|$ on the zero curve, locally in the quadrant. Since $r^{-2}$ is harmonic there and $[L,X]=3r^{-2}X$, distributional differentiation gives

$$
-Lh=15\delta(F)h,\qquad
(-L+3/r^2)w=15\delta(F)w .
$$

In particular, for tests $\phi$ compactly supported in the quadrant,

$$
15\int \phi^2\delta(F)\,d\mu\le\int|\nabla\phi|^2\,d\mu .
\tag{1}
$$

Indeed, test the first equation with $\phi^2/h$ and complete a square, as in the positive-derivative estimate of QZ §2.2. These identities extend to compactly supported $H^1$ tests in their linear weak formulations, and (1) to such $\phi$, by local traces on regular level curves and approximation.

The negative part $q=w_-$ is supported in a bounded region separated from $r=0$, possibly reaching $z=0$. To see this, use

$$
w=zv_r-rv_z+2kz/r^3 .
$$

The middle term is nonnegative. At small $r$ the last term dominates $z|v_r|$ by boundedness of the gradient. At large $\rho$ use $|\nabla v|\le C\rho^{-4}$ and $r\le\rho$. Moreover $q$ belongs to $H^1$ on this strip and has zero trace at $z=0$ by evenness. With a smooth cutoff $\eta$ vanishing near $z=0$, test the second equation with $-\eta^2q$ and apply (1) to $\eta q$. Cancellation gives

$$
\int (3/r^2)\eta^2 q^2\,d\mu \le \int q^2|\nabla\eta|^2\,d\mu .
$$

Take $\eta=1$ at $z\ge 2\epsilon$ and $0$ at $z\le\epsilon$, with derivative bounded by $C/\epsilon$. The right side tends to zero by the one-dimensional zero-trace Poincaré inequality on $(0,2\epsilon)$ and absolute continuity of the integral of $|q_z|^2$. This proves the claim, without taking a trace of $\delta(F)$ at a possible singular equatorial point.

Consequently each spherical slice of $\Omega$ is empty or a belt $|\theta|<b(\rho)$ with $0<b(\rho)<\pi/2$. Together with vertical monotonicity this gives

$$
(r,z)\in D\quad\Longrightarrow\quad
F(r,0)>0,\qquad F(\sqrt{r^2+z^2},0)>0 .
\tag{2}
$$

The first inequality follows by decreasing $|z|$ at fixed $r$, the second by decreasing $|\theta|$ at fixed $\rho$.

## 3. A cut would force a large mean excess

Suppose the open set $\{r>0:F(r,0)>0\}$ is disconnected. Choose $T$ between two of its points with $F(T,0)\le 0$. By (2) the cylinder $r=T$ and the sphere $\rho=T$ both miss $\Omega$. A point with $r<T<\rho$ in $\Omega$ would give a point of $\Omega$ on that sphere by vertical contraction. Thus the nonempty open pieces $I,O$ satisfy

$$
I=\Omega\cap\{r<T\}=\Omega\cap\{\rho<T\},\qquad
O=\Omega\cap\{r>T\}=\Omega\cap\{\rho>T\}.
$$

This includes a cut at a single zero. No positive distance between the pieces will be used.

For $E=I,O$ let $v_E=N*\mathbf 1_E$, and set

$$
M_E=|E|,\qquad J_E=\int_E r^{-2}\,dx,\qquad P_E=\int_E F\,dx,\qquad
C_E=\int_E (x\cdot\nabla+3/2)v_{\Omega\setminus E}\,dx .
$$

All volumes here are five-dimensional. The kernel identity

$$
(x\cdot\nabla_x+y\cdot\nabla_y+3)N(x-y)=0
$$

gives $\int_E(x\cdot\nabla+3/2)v_E=0$ and $C_I+C_O=0$ by exchange of variables. First derivatives of the kernel are locally integrable, justifying exchange even for touching closures. The functions $F_+\mathbf 1_E$ are compactly supported Lipschitz functions, since $F_+$ vanishes on the cut and near the axis. Their gradients are $\mathbf 1_E\nabla F$ almost everywhere. Integration by parts gives

$$
-5P_E=\int_E x\cdot\nabla F\,dx
=-\tfrac32(P_E+M_E+kJ_E)+C_E+2kJ_E .
$$

Hence

$$
7P_E=3M_E-kJ_E-2C_E .
\tag{3}
$$

**Sign and size of the interaction.** We have

$$
C_I\ge \tfrac32 M_I v_O(0).
\tag{4}
$$

Indeed $O$ is itself a union of spherical belts. Thus $X\mathbf 1_O=-\partial_\theta\mathbf 1_O\ge 0$ in the open quadrant in distributions, by slicing at fixed $\rho$. For $W=Xv_O$,

$$
(-L+3/r^2)W=15 X\mathbf 1_O\ge 0 .
$$

The continuous function $W$ vanishes on $z=0$ by symmetry and on $r=0$ by radial regularity. It tends to zero at infinity by the kernel gradient bound. The weak minimum principle gives $W\ge 0$. Equivalently, test on the compactly supported negative levels $(W+\epsilon)_-$ in the open quadrant and let $\epsilon$ decrease to zero.

On $\rho<T$, $v_O$ is harmonic. Its spherical mean is $v_O(0)$, and its mean on any equatorial belt is at least this large because it is even and nonincreasing in $|\theta|$. Its **radial derivative** also has nonnegative integral on each such belt. To check this separately, put $p(\theta)=\cos^3\theta$ and fix $b\in(0,\pi/2)$. The polar Laplacian gives

$$
\frac{d}{d\rho}\left(\rho^4\int_{-b}^{b}p\,\partial_\rho v_O\,d\theta\right)
=-\rho^2[p\,\partial_\theta v_O]_{-b}^{b}\ge 0 .
$$

The quantity differentiated vanishes at zero. The conclusion holds for every fixed aperture, so we may evaluate it at the aperture of $I$ on each sphere without differentiating that aperture. In fact the derivative estimate alone also recovers the mean comparison by integration from $\rho=0$. Integrate both belt estimates with $dx=|\mathbb S^3|\rho^4p\,d\rho\,d\theta$ for symmetric integrands to obtain (4).

Since $P_I>0$, $J_I/M_I>T^{-2}$ and $J_O/M_O<T^{-2}$, equations (3)–(4) give

$$
0<7P_I/M_I<3-k/T^2-3v_O(0),\qquad
7P_O/M_O=3-kJ_O/M_O+2C_I/M_O .
$$

In particular

$$
7P_O/M_O > 3-k/T^2 > 3v_O(0).
\tag{5}
$$

On the outer piece let $m(\rho)=\int_{-b(\rho)}^{b(\rho)} p\,d\theta$ (zero for an empty slice), and define the weighted area

$$
A=\int_T^\infty \rho\,m(\rho)\,d\rho .
$$

Since $|\mathbb S^3|=2\pi^2$, evaluation of the Newtonian potential at zero gives $v_O(0)=15A/4$. We have proved

$$
P_O/M_O > (45/28) A .
\tag{6}
$$

## 4. A Dirichlet bound on spherical belts

We prove an upper bound for the same mean. Use $f=F_+\mathbf 1_O$ and extend it by zero. Testing the equation for $F$ away from the axis gives

$$
\int_{\mathbb R^5} |\nabla f|^2\,dx=15P_O .
\tag{7}
$$

We first show

$$
\int_{\mathbb R^5}|\nabla f|^2\,dx
\ \ge\ \frac{27}{\sqrt{8}\,A}\int_{\mathbb R^5} f^2\,dx .
\tag{8}
$$

**Angular estimate.** On $(-b,b)$ let $m=\int_{-b}^b p\,d\theta$. For $U\in H_0^1(-b,b)$,

$$
\int_{-b}^{b} p (|U'|^2+2U^2)\,d\theta
\ge \frac{27}{8m^2}\int_{-b}^{b}p U^2\,d\theta .
\tag{9}
$$

For $b\ge\pi/3$, we have $m\ge 2(\sin(\pi/3)-\sin^3(\pi/3)/3)=3\sqrt3/4$. The term $2U^2$ suffices. For $b\le\pi/3$, put $Y=\sqrt p\,U$. Integrating by parts gives

$$
\int p(|U'|^2+2U^2)
=\int\left(|Y'|^2+(\tfrac12+\tfrac34\tan^2\theta)Y^2\right)
\ge \left(\frac{\pi}{2b}\right)^2\int Y^2 .
$$

Here $(\sqrt p)''/\sqrt p=-3/2+(3/4)\tan^2\theta$. Since the average $m/(2b)$ of the weight decreases with $b$, the product $m^2(\pi/(2b))^2$ is at least $(3/2)^2(3\sqrt3/4)^2=243/64>27/8$. This proves (9).

**Radial reduction.** Set $u=\rho^2 f$, $g(\rho)=(\int p\,u^2\,d\theta)^{1/2}$, integrating over the full angular interval. Then $g$ is compactly supported, Lipschitz and nonnegative, with $|g'|^2\le\int p\,|u_\rho|^2\,d\theta$ almost everywhere by the Hilbert norm inequality. The angular trace of $u$ vanishes at the two ends of each occupied belt. The radial square $(u_\rho-2u/\rho)^2$ integrates to $u_\rho^2+2u^2/\rho^2$ after integration by parts. Thus

$$
\begin{aligned}
\frac{1}{|\mathbb S^3|}\int f^2\,dx &=\int g^2\,d\rho,\\
\frac{1}{|\mathbb S^3|}\int|\nabla f|^2\,dx
&=\iint p\left(u_\rho^2+\frac{u_\theta^2+2u^2}{\rho^2}\right)\,d\theta\,d\rho\\
&\ge \int |g'|^2\,d\rho+\frac{27}{8}\int\frac{g^2}{\ell^2}\,d\rho,
\qquad \ell(\rho)=\rho m(\rho).
\end{aligned}
$$

All radial integrals without limits are over $(0,\infty)$. Take $\ell=0$ off the occupied outer radii and use $0/0=0$ in this integral. In particular $\int\ell=A$.

**One-dimensional estimate.** Put $B=\int g^{2/3}\,d\rho$ and $s(\rho)=\int_0^\rho g^{2/3}\,dt$. Hölder's inequality gives $B^3\le A^2\int g^2/\ell^2$. An integration by parts followed by Cauchy–Schwarz gives

$$
\begin{aligned}
\int g^2\,d\rho
&=\int g^{4/3}s'\,d\rho
=-\tfrac43\int (s-B/2)g^{1/3}g'\,d\rho,\\
\left(\int g^2\,d\rho\right)^2
&\le \tfrac{16}{9}\int |g'|^2\,d\rho\int(s-B/2)^2s'\,d\rho
=\tfrac{4}{27} B^3\int |g'|^2\,d\rho .
\end{aligned}
$$

Consequently

$$
\left(\int |g'|^2\right)\left(\int g^2/\ell^2\right)
\ge \frac{27}{4A^2}\left(\int g^2\right)^2 .
$$

The arithmetic-geometric mean inequality applied to the two terms in the radial lower bound now proves (8), since $2\sqrt{(27/8)(27/4)}=27/\sqrt8$.

Combining (7), (8) and $P_O^2\le M_O\int f^2$ yields

$$
P_O/M_O\le (15\sqrt8/27)A .
\tag{10}
$$

This contradicts (6), since $15\sqrt8/27<45/28$ (equivalently $8\cdot28^2<81^2$). Thus the equatorial positive set is a single interval at **every** positive flux.

## 5. Geometry and regularity of a single core

Write the interval as $(a,d)$, with $0<a<d<\infty$. Vertical contraction $(r,z)\mapsto (r,(1-t)z)$ retracts $D$ onto this interval, so $D$ is contractible. Its closure is compact in $r>0$.

In the open regions $0<r<a$ and $r>d$ the function $F$ is harmonic and nonpositive, hence strictly negative by the strong maximum principle and its values near the axis or infinity. At $(a,0)$ and $(d,0)$ apply the Hopf boundary lemma from these regions using tangent balls on the exterior side. This gives $F_r(a,0)>0$ and $F_r(d,0)<0$. At all other zeros $F_z\ne 0$. In particular the entire zero set is the boundary and $|\nabla F|$ has a positive lower bound there.

The upper boundary is the graph of a positive height over $(a,d)$. The height tends to zero at both ends by compactness, continuity and strict vertical decrease. The graph and its reflection therefore give one simple closed meridional curve $\Gamma$, of class $C^{1,\beta}$ for every $0<\beta<1$ by the implicit function theorem, including at the two ends. Its lift is $\partial\Omega$.

## 6. Local path connectedness at positive flux

Fix $(k_*,v_*)\in S$ with $k_*>0$ and use a star for its other data. Fix $0<\alpha<\beta<1$. We construct a local chart by deforming the boundary. Two points require care. The field equation has a discontinuous source, and restricting an analytic zero set to solutions with a sign condition could change its local topology.

### 6.1. An analytic equation for the boundary

Parametrize $\Gamma_*$ by arclength $\gamma(s)$ on $\mathbb T_L=\mathbb R/L\mathbb Z$ starting at the inner end. With $R(r,z)=(r,-z)$ we have $\gamma(-s)=R\gamma(s)$. Choose a smooth periodic vector $e(s)$ transverse and outward along $\gamma$, with $e(-s)=Re(s)$. One can mollify the continuous outward unit normal with an even periodic mollifier. The map

$$
(s,t)\longmapsto \gamma(s)+t e(s)
$$

is a $C^{1,\beta}$ collar for small $|t|$ by transversality and compact embeddedness. Keep it away from the axis. For $a\in X_0=C^{1,\alpha}_{\rm even}(\mathbb T_L;\mathbb R)$ small, let $\gamma_a=\gamma+a e$. Extend to a diffeomorphism by replacing $t$ in the collar by $t+\chi(t)a(s)$ with a smooth cutoff equal to one near zero and supported inside the collar. Use the identity elsewhere and lift by keeping the direction of $x'$ fixed. The result is

$$
\Phi_a=\mathrm{id}+E a,\qquad \Omega_a=\Phi_a(\Omega_*),
$$

where $E$ is bounded linear into compactly supported $C^{1,\alpha}$ vector fields on $\mathbb R^5$ with a common support. The construction commutes with reflection and the rotations of $x'$. Write $r_a(s)$ for the radial coordinate of $\gamma_a(s)$ and identify meridian points with a fixed ray in the first four coordinates. Put $V_a=N*\mathbf 1_{\Omega_a}$ and form

$$
\mathcal B(k,a)(s)=V_a(\gamma_a(s))-1-k/r_a(s)^2 .
\tag{11}
$$

We give details of analyticity, including an estimate used for the derivative. On a bounded closed ball containing the collar and $\overline{\Omega_*}$ define

$$
G_a(x)=\int_{\Omega_*}\nabla N(\Phi_a(x)-\Phi_a(y))\det D\Phi_a(y)\,dy .
$$

For real $a$ this is $(\nabla V_a)\circ\Phi_a$. The map $a\mapsto G_a$ is real analytic into $C^{0,\beta}$ on the ball, for the above $\beta$ even though $a$ is only $C^{1,\alpha}$. The corresponding integral with $N$ in place of $\nabla N$ is analytic there as well.

To verify this, complexify $a$ in a small ball and use the bilinear dot product for the squared distance. For $d=\Phi_a(x)-\Phi_a(y)$ the number $d\cdot d$ differs from $|x-y|^2$ by at most half the latter, by the small Lipschitz norm of $E a$. Thus use the holomorphic power on the right half-plane. Uniformly on that parameter ball, the gradient kernel is bounded by $C|x-y|^{-4}$ and its $x$ derivative by $C|x-y|^{-5}$, with bounded Jacobian factor. For $|x-\tilde x|=\delta$ small the near integrals within $2\delta$ of either point are $O(\delta)$. On the rest the difference integrates to $O(\delta(1+|\log\delta|))$ by the derivative bound. This proves the uniform $C^{0,\beta}$ bound. The undifferentiated kernel has weaker singularities. Each point evaluation is holomorphic on complex parameter lines by dominated integration. For clarity, the scalar Cauchy estimates on a line, applied also to differences of evaluations divided by $|x-\tilde x|^\beta$, bound the degree-$j$ Taylor coefficients in $C^{0,\beta}$ by $C R_0^{-j}$ on unit directions for any smaller parameter radius $R_0$ about the expansion point. They are continuous homogeneous polynomials by polarization (pointwise they are degree-$j$ polynomials by the kernel expansion). Their series converges in that norm on smaller balls.

For real parameters, ordinary differentiation along the curve gives

$$
\partial_s\mathcal B(k,a)=
\left[G_a(\gamma(s))+2k r_a(s)^{-3}\mathbf e_r\right]
\cdot\left[\gamma'(s)+a'(s)e(s)+a(s)e'(s)\right],
\tag{12}
$$

where $\mathbf e_r$ is the fixed radial unit vector on our ray. Thus the derivative is analytic into $C^{0,\alpha}_{\rm odd}$, and the value of (11) at $s=0$ is analytic by the volume integral. The map $u\mapsto(u(0),u')$ is an isomorphism from $X_0$ to $\mathbb R\times C^{0,\alpha}_{\rm odd}$, by periodic integration of odd functions. It follows that (11) is real analytic with values in $X_0$.

### 6.2. Finite-dimensional reduction

In these value and derivative coordinates, $D_a\mathcal B(k_*,0)$ is a compact perturbation of

$$
b\longmapsto (b(0),\,c\,b'),\qquad
c(s)=\nabla F_*(\gamma(s))\cdot e(s) .
$$

Indeed, the first coordinate has finite rank. In (12) variation of $G_a$ restricted to $\gamma$ is bounded into $C^{0,\beta}$, compactly embedded in $C^{0,\alpha}$. All remaining terms except $cb'$ involve $b$ without differentiation and are compact by the same embedding and bounded multiplication. The even coefficient $c$ is bounded away from zero by Section 5 and transversality. Thus the displayed map is an isomorphism, and $D_a\mathcal B(k_*,0)$ is Fredholm of index zero.

In particular its kernel is finite dimensional and its range closed of finite codimension. Split $X_0$ in the domain into the kernel and a closed complement, and in the target into the range and a finite-dimensional complement. Project (11) onto the range and use the real analytic implicit function theorem to solve for the domain complement in terms of $k$ and the kernel variable. The remaining finite-dimensional equation is real analytic. This realizes the nearby zeros of (11) as a graph over a finite-dimensional real analytic zero set. By [Łojasiewicz, *Triangulation of semi-analytic sets*, §3, Theorem 2](https://www.numdam.org/article/ASNSP_1964_3_18_4_449_0.pdf), such a set is locally path connected. Indeed it is relatively closed in its open parameter neighborhood, so a compatible locally finite triangulation makes it a subcomplex. No invertibility of the full linearization is assumed.

### 6.3. All nearby zeros give centered solutions

For small real $a$, $\Omega_a$ converges in measure to $\Omega_*$ with common bounded support. Consequently $V_a\to v_*$ uniformly with its gradient, by splitting the Newtonian integrals into a small ball and its complement. For $(k,a)$ close to $(k_*,0)$ the function $F_{k,a}=V_a-1-k/r^2$ is strictly decreasing along increasing collar coordinate $t$ in a fixed smaller collar, by uniform transversality. If (11) vanishes, $F_{k,a}$ is therefore positive on the inside and negative on the outside in that collar. Off the collar the signs persist by compactness and the absence of other zeros of $F_*$. Near the axis use $k\ge k_*/2$ and boundedness, and at infinity use common decay. Hence $\{F_{k,a}>0\}=\Omega_a$, with a uniform lower bound for $|\nabla F_{k,a}|$ on $\Sigma_a=\partial\Omega_a$. This gives the exact patch equation.

Evenness holds by construction. To prove strict decrease, write $H=-\partial_z V_a$ and $\bar y=(y',-y_z)$ for reflection. The outer normal to $\Sigma_a$ is $-\nabla F_{k,a}/|\nabla F_{k,a}|$, with last component $H/|\nabla F_{k,a}|$. Differentiation of the volume potential by integration by parts and reflection give, for $x_z>0$,

$$
H(x)=\int_{\Sigma_a\cap\{y_z>0\}}
\big[N(x-y)-N(x-\bar y)\big]\,
\frac{H(y)}{|\nabla F_{k,a}(y)|}\,dS_y .
\tag{13}
$$

This also holds on the surface. The volume integration by parts can omit a ball of radius $\delta$ about $x$, whose new boundary term is $O(\delta)$, and the surface singularity is integrable. The bracket is strictly positive for $x_z,y_z>0$ off the diagonal.

Here are uniform estimates for the possible negative part. The compact surfaces are uniformly bi-Lipschitz deformations of $\Sigma_*$, so $|\Sigma_a\cap B_\delta(x)|_4\le C\delta^4$ for small $\delta$ (surface measure). Thus by dyadic summation the integral of $N(x-y)$ over that part is at most $C'\delta$, uniformly in $x$. The area of $\Sigma_a\cap\{0<y_z<\epsilon\}$ can be made arbitrarily small by first taking $\epsilon$ small and then the deformation small. Indeed the equatorial set on $\Sigma_*$ consists of two three-spheres of zero four-dimensional area, and the deformations have uniformly bounded surface Jacobians. Outside $B_\delta(x)$ the kernel is bounded by $C\delta^{-3}$. Choosing $\delta$, then $\epsilon$, then the neighborhood, we get

$$
\sup_x\int_{\Sigma_a\cap\{0<y_z<\epsilon\}}
\frac{N(x-y)}{|\nabla F_{k,a}(y)|}\,dS_y <1/2 .
$$

Choose $\epsilon$ below half the maximum height of $\Sigma_*$. On $\Sigma_a\cap\{y_z\ge\epsilon\}$, $H>0$ by compactness and uniform convergence to $-\partial_z v_*$. Taking the negative part in (13) on the upper surface bounds its supremum by half itself. Thus $H\ge0$ there. Positivity on a surface patch and (13) now give $H>0$ everywhere in $x_z>0$, including the axis.

### 6.4. The topology in the chart

Nearby zeros map continuously into $S$ by $(k,a)\mapsto(k,V_a)$. For convergence in energy, use convergence in measure of the domains, common bounded support and

$$
\|\nabla(V_a-V_b)\|_2
\le C\|\mathbf 1_{\Omega_a}-\mathbf 1_{\Omega_b}\|_{10/7}
$$

by testing the difference equation and applying Sobolev's inequality. The potentials themselves belong to the energy space by bounded local gradients and Newtonian decay.

Conversely, convergence in $S$ to the base point implies convergence in $C^{1,\beta}$ by QZ Lemma 2.6, since every convergent subsequence in the stronger topology must have the given energy limit. The same holds at any point of $S$. The support bound and $k_*>0$ exclude zeros escaping to infinity or the axis. Every sufficiently nearby solution therefore has its boundary in the collar, with exactly one zero on each transverse segment. The resulting height $a$ is even and tends to zero in $C^{1,\alpha}$. In detail, the zero heights converge uniformly by strict transversality. Their derivatives are the ratios $-\partial_s F/\partial_t F$ in collar coordinates evaluated at the heights, so converge uniformly as well. The denominators stay away from zero and the heights are uniformly Lipschitz, giving uniform $C^{0,\beta}$ bounds on their derivatives. Interpolation gives the claimed convergence. The same argument gives continuity of the inverse near any nearby graph. The potential is determined by its domain, so this is a local homeomorphism between the zero set and $S$ after restriction to neighborhoods. Equivalently, one can restrict the zero set to the preimage of a sufficiently small open solution neighborhood covered by the graph construction.

This proves local path connectedness in the required topology at each positive flux.

## 7. From the continuum to a path

At small flux, existence and uniqueness from QZ Corollaries 2.7–2.8 and compactness from Lemma 2.6 imply that the centered family is a continuous graph, including its endpoint $(0,v_H)$. Hence $S$ is locally path connected there as well.

We verify that the connected set supplied by QZ gives a connected subset of $S$ containing both prescribed endpoints. In the stream-function formulation, (2.20) of QZ identifies the energy of differences by

$$
\int_{r>0}\frac{|\nabla(\psi_1-\psi_2)|^2}{r}\,dr\,dz
=\frac{1}{2\pi^2}\|\nabla(v_1-v_2)\|_2^2 .
$$

Centering on this continuum is continuous. Indeed let $(k_n,u_n)\to(k,u)$ before centering, in flux and energy after the displayed identification. Write $u_n=\tau_{t_n}v_n$ for axial translation of the unique centered representative. Every subsequence admits a further one on which $v_n$ converges strongly in energy to a nonzero centered solution $v$ at flux $k$ by QZ Lemma 2.6. Unbounded shifts would allow a further subsequence with $|t_n|\to\infty$, giving weak limit zero for the translated gradients. This follows by approximating the fixed limiting gradient and an $L^2$ test by compactly supported functions. It contradicts $u\ne0$. Thus along a further subsequence $t_n\to t$, and translation continuity gives $u=\tau_t v$. The center is unique by strict axial monotonicity. This identifies every subsequential centered limit and proves continuity.

The centered image is connected, meets flux zero and meets flux $K$. By endpoint uniqueness it contains $(0,v_H)$ and $(K,v_K)$. In a locally path connected space path components are open, so this connected image lies in one path component of $S$. We have used local path connectedness of the ambient solution space, without assuming the chosen continuum itself is locally path connected.

Choose a path in $S$ between the two points. The last zero of its continuous flux exists and occurs before the final time. At that zero the solution is Hill's by uniqueness. Restrict to the segment from this last zero to the endpoint and reparametrize linearly. Every positive time now has positive flux, and Section 5 supplies the required single simply connected section. If desired one may also stop at the first subsequent hit of $K$ by uniqueness there. The known large-flux branch extends the path to arbitrarily thin rings.

This proves the assertion with the original normalization. The proof allows turning in flux and leaves uniqueness and the existence of a global continuous selection indexed by flux open.
