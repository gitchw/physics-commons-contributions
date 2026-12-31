# Quantitative selection for moving monotone vortex cores

## 1. A comparison criterion for PC-3975

Use the domain, no-penetration condition and fixed smooth nonnegative friction coefficient of [PC-3975](https://openrsi.foundation/openrsi-physics/commons/p/PC-003975/). Let $J(x_1,x_2)=(-x_2,x_1)$, $K=J\nabla\Delta_D^{-1}$ with zero Dirichlet stream function, and $1<p<\infty$. Simple connectivity gives $u_0=K\omega_0$ and $u^\nu=K\omega^\nu$. The viscous flows solve the unforced problem with

$$
u^\nu(0)=u_0,\qquad u^\nu\cdot n=0,\qquad
2(Du^\nu)n\cdot\tau+\alpha u^\nu\cdot\tau=0 .
$$

**Theorem.** Fix $0<T<\infty$. Suppose one can exhibit $W\in C([0,T];L^p(\Omega))$, $W(0)=\omega_0$, and $U=KW$ with the following properties.

1. A finite collection of closed disks of radii $R_i$, centered at $C^1$ paths $c_i(t)$, stay mutually separated and in the interior. Write $r_i=|x-c_i(t)|$. On $0<r_i<R_i$, for a sign $\sigma_i\in\{-1,1\}$ and a fixed nonincreasing real profile $f_i$,

   $$
   W=\sigma_i f_i(r_i),\qquad
   U=\dot c_i(t)+v_i(t,r_i)e_{\theta_i},\qquad
   e_{\theta_i}=J(x-c_i)/r_i .
   $$

   Equalities of fields are almost everywhere. Plateaus and jumps of $f_i$ near zero are allowed. The size condition there is $\int_0^{R_i}|f_i(r)|^p r\,dr<\infty$.
2. For some $0<d_i<R_i$, outside $\bigcup_i\{r_i<d_i\}$, $W$ has bounded continuous first time and first two space derivatives up to the wall and satisfies

   $$
   \partial_tW+U\cdot\nabla W=0 .
   $$

   In particular each disk has a smooth outer annulus. No sign or radial ordering is required in the region outside the disks.

Define

$$
b_p=\min\left\{\frac{p-1}{2p},\frac14\right\},\qquad
h_p=\frac{p-1}{2p-1}.
$$

For every $0<\lambda<b_p h_p$ the entire family satisfies

$$
\sup_{0\le t\le T}
\left(\|\omega^\nu(t)-W(t)\|_1+\|u^\nu(t)-U(t)\|_2\right)
\le C_{\lambda,T}\nu^\lambda .
\tag{1}
$$

In fact $\omega^\nu\to W$ in $C([0,T];L^p)$ and $u^\nu\to U$ in $C([0,T];W^{1,p})$, with no endpoint rate claimed. Thus $U$ is the unique selected Euler flow. The criterion concerns a single comparison field. No assumption of radial structure, confinement or a common rate for the viscous solutions or possible competitors is made. Section 7 gives initial data for which all comparison conditions can be checked by explicit formulas.

**Scope.** This proves selection for a class of data, leaving arbitrary finite-$p$ data open. The velocity may be unbounded. Section 7 includes an initial vorticity in $L^p$ that lies in no $L^q$ for $q>p$. There is no need to solve the general Euler uniqueness problem to use the test.

## 2. Inputs and order of limits

We use [Demmel, arXiv:2611.05212](https://arxiv.org/pdf/2611.05212), abbreviated D, at friction growth parameter $q=0$. Its notation for exponents is local to that paper. Fix $0<\beta<b_p$, then choose

$$
1<s<\min(p,2),\qquad 1/s<\gamma<1,\qquad
\eta=\frac{\gamma-1/s}{1+\gamma}>\beta .
\tag{2}
$$

This is possible by taking $s$ and then $\gamma$ close to their upper limits.

For the estimates first work at fixed sufficiently small $\nu>0$ with compatible strong solutions $(u,\omega)$ approximating $(u^\nu,\omega^\nu)$. D, Lemma 3.3 and Theorem 3.4 give initial curls converging in $L^p$ and regularity $\omega\in C_tH^1_x\cap L^\infty_{t,x}$ for each approximant. Use a common bound on the initial $L^p$ norms. Corollary 5.5, Proposition 6.1 and the proof of Lemma 6.2 in D give uniformly in the approximation index

$$
\sup_t\|\omega(t)\|_p\le C,\qquad
|u(t,x)\cdot\nabla d(x)|\le B(t)d(x)^\gamma,\qquad
B(t)=C_0(\nu t)^{-1/s},
\tag{3}
$$

where $d$ is distance to the wall in a fixed collar and $C_0>0$. The wall curl is $g=(2\kappa-\alpha)u\cdot\tau$ in the convention of D. The trace theorem and D, Lemma A.2, imply $\sup_t\|g(t)\|_{L^1(\partial\Omega)}\le C$. All constants below may depend on the fixed profiles, geometry, paths, regularity bounds, exponents, $T$ and $\alpha$. None requires a uniform $L^\infty$ bound on the curls.

For each fixed $\nu$, D's proof of Lemma 6.2 gives subsequential convergence of the approximating velocities in $C_tL^2_x$ to the unique viscous solution and weak $L^p$ convergence of the curls at every time. We pass through this limit in Section 6 **before** letting $\nu$ tend to zero. These approximants only justify estimates for the original datum.

## 3. A convex cost adapted to each disk

Choose $d_i<a_i<b_i<e_i<R_i$. Let $\chi_i$ be a smooth radial cutoff in the moving coordinates, equal to one through $b_i$, zero from $e_i$ on, between zero and one. Set $\chi_0=1-\sum_i\chi_i$. Define

$$
I_i=\{r_i<a_i\},\qquad
G=\Omega\setminus\bigcup_i I_i,\qquad
E=\Omega\setminus\bigcup_i\{r_i<b_i\}.
$$

These sets move with time. The gap $b_i-a_i$ will be used when estimating velocity on $E$.

Suppress the disk index for a moment. For $z\in\mathbb R$ let $\rho_z\in[0,R]$ be the radius of the superlevel disk $\{f>z\}$ inside $r<R$, up to null sets. Set

$$
A(r)=1-\frac{2r^2}{R^2},\qquad
P(y)=\int_0^{\sigma y} A(\rho_z)\,dz .
$$

The integrand is nondecreasing in $z$, so $P$ is convex and 1-Lipschitz. It differs from $|y|$ by a bounded function. Indeed, the two tail integrals of the deviations of the slopes from $1$ and $-1$ are bounded by a constant times

$$
\int_0^\infty \rho_z^2\,dz+
\int_{-\infty}^0(R^2-\rho_z^2)\,dz
=\pi^{-1}\int_{r<R}|f|\,dx .
$$

By monotonicity $\sigma A(r)\in\partial P(W)$ almost everywhere. More precisely the gap is

$$
H_i(y)=P_i(y)-P_i(W)-\sigma_i A_i(r_i)(y-W)
=\frac{2}{R_i^2}\int_{\mathbb R}|r_i^2-\rho_{i,z}^2|\,
\left|\mathbf{1}_{\sigma_i y>z}-\mathbf{1}_{f_i(r_i)>z}\right|\,dz .
\tag{4}
$$

To see this, integrate the slope difference between $f_i(r_i)$ and $\sigma_i y$. The sign is fixed on that interval. This argument also covers constant radial bands.

Use $L(h)=\sqrt{1+h^2}-1$ and introduce the deviation and cost

$$
\delta=\omega-W,\quad w=u-U=K\delta,\quad
D(t)=\int_\Omega\left(\sum_i\chi_i H_i(\omega)+\chi_0 L(\delta)\right)dx .
\tag{5}
$$

Here and below a term with a disk cutoff only uses the concentric profile on its support. The cost is nonnegative, continuous in time, and bounded uniformly by (3) and the fixed $L^p$ bound of $W$.

### 3.1. Exterior control

On $a_i\le r_i\le e_i$, if $\rho_{i,z}$ is sufficiently close to $r_i$, the crossing is inside a compact smooth annulus and $f_i(\rho_{i,z})=z$. The Lipschitz bound there gives $|r_i^2-\rho_{i,z}^2|\ge c|z-f_i(r_i)|$. If the radii are farther apart, the left side is bounded below by a positive constant. Thus (4), integrated over the interval between the two values, gives $H_i(y)\ge c\min(|y-W|^2,|y-W|)$ on this annulus. The same lower bound holds for $L(y-W)$ everywhere. Consequently

$$
\int_G\min(|\delta|^2,|\delta|)\,dx\le CD,\qquad
\|\mathbf{1}_G\delta\|_{q_*}\le C\sqrt D,\quad q_*=\frac{2p}{p+1}>1 .
\tag{6}
$$

For the second estimate use $L^2$ on $|\delta|\le1$, and interpolate $L^1$ with $L^p$ at equal weights on $|\delta|>1$. Also $\|\mathbf{1}_G\min(1,|\delta|)\|_2\le C\sqrt D$.

### 3.2. First absolute moment inside a core

We claim

$$
\int_{I_i} r_i|\delta|\,dx\le C\sqrt D .
\tag{7}
$$

Again omit $i$. For each $z$ let $S_z$ be the mismatch set of the two indicators in (4) inside $I$, with area $m_z$ and $k_z=\int_{S_z}|r^2-\rho_z^2|\,dx$. The planar area with $|r^2-\rho_z^2|<t$ is at most $2\pi t$. Integration of $(m_z-2\pi t)_+$ over $t>0$ gives $k_z\ge m_z^2/(4\pi)$. Hence

$$
\int_{S_z} r\,dx\le \rho_z m_z+\sqrt{m_z k_z}
\le (2\sqrt\pi\,\rho_z+\sqrt{m_z})\sqrt{k_z}.
$$

Choose a finite $z_0$ so low that $\rho_z\ge (a+R)/2$ for $z<z_0$, possible by monotonicity and finiteness at interior radii. For these levels $m_z\le Ck_z$. For $z\ge z_0$, $\int_{z_0}^\infty\rho_z^2\,dz<\infty$ by integrability of $f$. Also $\int_{\mathbb R}m_z\,dz=\int_I|\delta|\le C$ and $\int_{\mathbb R}k_z\,dz\le CD$ by (4). Cauchy–Schwarz in $z$ now gives (7), using boundedness of $D$ to absorb a term $CD$.

A separate unweighted consequence is

$$
\|\delta\|_1\le C D^{h_p}.
\tag{8}
$$

For $K_0\ge1$ the contribution from $|z|\le K_0$ in each inner disk is at most $C\sqrt{K_0 D}$ by $m_z^2\le4\pi k_z$. The remaining levels contribute at most $CK_0^{1-p}$ by the two $L^p$ bounds. Take $K_0=D^{-1/(2p-1)}$ when $0<D\le1$, and use (6) on $G$. The cases $D=0$ and $D>1$ follow by a limit and boundedness, respectively.

## 4. Local circulations and the velocity seen outside

For each disk put $M_i=\int\chi_i\delta$. Then

$$
\|\mathbf{1}_E w\|_2^2\le C\left(D+\sum_i M_i^2\right).
\tag{9}
$$

Here is a duality proof which includes the boundary correction in the Biot–Savart operator. Given $F\in L^2(\Omega;\mathbb R^2)$ supported on $E$ with norm at most one, solve for $\phi\in H^1_0(\Omega)$ by

$$
\int\nabla\phi\cdot\nabla\zeta=-\int F\cdot J\nabla\zeta
\quad(\zeta\in H^1_0).
$$

The variational energy bound is $\|\nabla\phi\|_2\le1$. Testing with $\Delta_D^{-1}\delta$ yields $\int F\cdot w=\int\phi\delta$. The planar Sobolev inequality bounds $\|\phi\|_{q_*'}$, where $q_*'$ is dual to $q_*$. In each disk $r_i<b_i$ the function is harmonic. The mean value bound for $\phi$ and its first derivatives gives $|\phi(c_i)|+\sup_{I_i}|\nabla\phi|\le C$ by the fixed gap to $b_i$. Subtract $\sum_i\phi(c_i)\chi_i$ from $\phi$ in the pairing. The remainder is bounded by $Cr_i$ on $I_i$ and in $L^{q_*'}$ on $G$. Equations (6) and (7) give the bound $C(\sqrt D+\sum_i|M_i|)$ on the pairing. This proves (9).

For either of the compactly supported tests $\psi=\chi_i$ or $\psi=\chi_i\sigma_i A_i$, we have

$$
\frac{d}{dt}\int\psi\delta
=-\int (w\otimes w):\nabla(J\nabla\psi)+\nu\int\omega\Delta\psi .
\tag{10}
$$

Indeed $\int\psi W$ is constant by translation. With $V=u-\dot c_i(t)$ the viscous vorticity equation gives $\int\omega V\cdot\nabla\psi$ for the transport part. For a divergence-free field $V$ with curl $\omega$ this is $-\int(V\otimes V):\nabla(J\nabla\psi)$ by integration by parts, using $(V\cdot\nabla)V=\nabla(|V|^2/2)+\omega JV$. This calculation at a fixed time applies to the regular viscous approximants.

The matrix $\nabla(J\nabla\psi)$ is skew on $r_i<b_i$ because $\psi$ is constant or affine in $r_i^2$ there. In the remaining annulus, contraction with $V\otimes V$ equals $(\psi''-\psi'/r_i)V_r V_\theta$. Replacing $V$ by $w$ subtracts a purely tangential radial swirl. The change integrates to zero because $\int_0^{2\pi}w_r(r,\theta)\,d\theta=0$ for almost every radius, by incompressibility on the full disk. This proves (10) without ever estimating $W U$ near a singularity. In particular

$$
|M_i'|+\left|\frac{d}{dt}\int\chi_i\sigma_i A_i\delta\right|
\le C\left(\|\mathbf{1}_E w\|_2^2+\nu\right).
\tag{11}
$$

## 5. Evolution of the cost at the physical wall

We give the wall estimate explicitly because simply dropping the vorticity diffusion flux at a Navier wall would be incorrect. Put

$$
S(t)=\int\left(\sum_i\chi_i P_i(\omega)+\chi_0 L(\delta)\right)dx .
$$

The difference between $D$ and $S$ consists of constants $-\int\chi_iP_i(W)$ and the negative of the linear moments in (11). We claim, for every $0<t\le T$,

$$
S(t)\le S(0)+C\nu^\beta+
 C\int_0^t\left(D+\|\mathbf{1}_E w\|_2^2\right)dh .
\tag{12}
$$

### 5.1. A boundary weight

Use the backward test of D, proof of Lemma 4.1. Take a collar of width $\xi$ disjoint from all disks for all times, small enough for (3) and $\xi\|\Delta d\|_\infty\le1/4$ there. At time $0<h<t$ define

$$
\ell(h)=\min\left\{\xi,\sqrt{\nu(t-h)},
\left(\frac{\nu}{4B(h)}\right)^{1/(1+\gamma)}\right\},
\qquad
\Phi=1-(1-d/\ell)_+^2 .
$$

Extend $\Phi=1$ beyond the collar. Write $\mathcal L=\partial_h+u\cdot\nabla+\nu\Delta$. We have $0\le\Phi\le1$, $\Phi=0$ and $-\nu\partial_n\Phi=2\nu/\ell$ at the wall, and $\mathcal L\Phi\le0$. Indeed, inside $d<\ell$,

$$
\mathcal L\Phi=
\frac{2}{\ell}(1-d/\ell)
\left(-\frac d\ell\ell'+u\cdot\nabla d+\nu\Delta d\right)
-\frac{2\nu}{\ell^2}.
$$

The three terms in parentheses are bounded above by $\nu/(2\ell)$, $\nu/(4\ell)$, $\nu/(4\ell)$, respectively. The first derivative matches across $d=\ell$ and the estimates hold almost everywhere. Also

$$
\int_0^t\frac{\nu}{\ell(h)}\,dh
\le C_T\left(\nu+\sqrt{\nu}+\nu^\eta\right)
\le C_T\nu^\beta ,
\tag{13}
$$

since $h^{-1/[s(1+\gamma)]}$ is integrable at zero. In particular the integrated wall term with $L(g-W)$ is bounded by $C\nu^\beta$ by (3) and the trace bound.

### 5.2. Adding the transport terms before estimating them

For each core use convexity in the scalar equation $\partial_h\omega+u\cdot\nabla\omega=\nu\Delta\omega$, tested with cutoff $\chi_i$. This gives

$$
\frac{d}{dh}\int\chi_iP_i(\omega)
\le\int P_i(\omega)(w\cdot\nabla\chi_i+\nu\Delta\chi_i).
\tag{14}
$$

Here $(\partial_h+U\cdot\nabla)\chi_i=0$. For the exterior use the test $\chi_0\Phi$ and the equation on a neighborhood of its support

$$
(\partial_h+u\cdot\nabla-\nu\Delta)\delta
=-w\cdot\nabla W+\nu\Delta W.
$$

Only smooth values of $W$ occur here. If needed extend the exterior $W$ smoothly into $r_i<b_i$ by a radial cutoff that vanishes through $d_i$. The chain rule and integration by parts give

$$
\begin{aligned}
\frac{d}{dh}\int\chi_0\Phi L(\delta)
&\le \int L(\delta)\mathcal L(\chi_0\Phi)\\
&\quad+\int\chi_0\Phi L'(\delta)(-w\cdot\nabla W+\nu\Delta W)\\
&\quad+\frac{2\nu}{\ell}\int_{\partial\Omega} L(g-W)\,dS .
\end{aligned}
\tag{15}
$$

One may use smooth convex convolutions of the 1-Lipschitz $P_i$ in (14). Their derivatives are bounded by one, their values converge uniformly, and the dropped diffusion terms have favorable sign. On closed subintervals of $(0,t)$ the weights have bounded time derivatives and bounded spatial second derivatives in the weak sense. Time mollification as in D, Lemma 4.1, justifies (14)–(15) for the strong approximants. In particular the advective products converge in $L^1$ by the $L^2$ bounds on $u$ and $\nabla\omega$ for each fixed approximant. The exterior source is integrable and $L'$ bounded. The test vanishes at the wall, leaving only the displayed trace term.

Since $\Phi=1$ near every disk and $L\ge0$, the first term of (15) is bounded above by $\int L(\delta)(w\cdot\nabla\chi_0+\nu\Delta\chi_0)$. All terms with an explicit factor $\nu$ in the bulk are $O(\nu)$ after integration, by linear growth and the regularity of $W$ where used. The source with $w\cdot\nabla W$ is bounded by $C\sqrt D\,\|\mathbf{1}_E w\|_2$ by (6) and $|L'(z)|\le\min(1,|z|)$.

The remaining cutoff flux after summation is

$$
\sum_i\int \left[P_i(\omega)-P_i(W)-L(\delta)\right]w\cdot\nabla\chi_i .
\tag{16}
$$

The inserted $P_i(W)$ contributes zero by radiality and the circle flux identity. On the cutoff annuli the bracket is bounded by $C\min(1,|\delta|)$. For small differences use Lipschitz continuity. For large differences use the boundedness of $W$ there and the facts that $P_i(y)-|y|$ and $L(y)-|y|$ are bounded. This common linear growth on **both** tails is essential for this estimate. Thus (16) is bounded by $C\sqrt D\,\|\mathbf{1}_E w\|_2$, even for $p$ close to one.

Integrate, use (13) and Young's inequality, and take the endpoints. The terminal test tends to one in the interior, and the initial test is bounded by one on the nonnegative exterior term. Continuity in $L^1$ of the approximant and of $W$ justifies these limits. This gives (12).

## 6. Closing the estimate

Write $Y=D+\sum_iM_i^2$. The moments are uniformly bounded by (3) and the $L^p$ bound for $W$. Combining (9), (11) and (12) yields

$$
Y(t)\le Y(0)+C\nu^\beta+C\int_0^tY(h)\,dh,\qquad
\sup_{[0,T]}Y\le C_T(Y(0)+\nu^\beta).
\tag{17}
$$

The last step is Gronwall's inequality. Since all the costs grow at most linearly in the difference, $Y(0)\to0$ as the approximation index tends to infinity for fixed $\nu$. By (8) and weak lower semicontinuity in the fixed-viscosity limit from Section 2,

$$
\sup_{[0,T]}\|\omega^\nu-W\|_1\le C_T\nu^{\beta h_p}.
$$

The weak lower semicontinuity used here follows by duality against bounded functions, all in $L^{p'}$ on the bounded domain. The bound holds at every time with one constant. For $1<q<p$, the Biot–Savart estimate and planar Sobolev embedding give

$$
\|u^\nu-U\|_2\le C_q\|\omega^\nu-W\|_q
\le C_{q,T}\|\omega^\nu-W\|_1^\theta,\qquad
\theta=\frac{1/q-1/p}{1-1/p}.
$$

Choose $\beta$ just below $b_p$ and $q$ just above one so that $\beta h_p\theta>\lambda$. This proves (1).

Finally D, Theorem 1.1 with $\rho=p$ and friction growth parameter zero, gives strong subsequential compactness in $C_tW^{1,p}_x$ for velocity and $C_tL^p_x$ for vorticity. Its Section 7 extraction applies to any given null sequence of viscosities. Estimate (1) identifies every extracted limit. A sequence staying a fixed positive distance away in either strong topology would contradict that extraction. This proves the endpoint assertions and the weak Euler property.

## 7. Initial data with moving, unbounded, sign-changing vorticity

Here are explicit initial-data tests requiring no information from a viscous run.

**Rigid rotation with embedded swirls.** In the unit disk start with $U_B(x)=\Omega_B Jx$. Put finitely many disjoint closed disks of radii $l_i$ strictly inside it. Use initial centers $c_i^0$ and define

$$
c_i(t)=\operatorname{Rot}(\Omega_B t)c_i^0,\qquad
U(t,x)=U_B(x)+\sum_i k_i(r_i)J(x-c_i(t)).
\tag{18}
$$

Here $\operatorname{Rot}$ denotes the usual planar rotation and $k_i=0$ from $l_i$ on. For the power examples take $C_i\ne0$, $0<\mu_i<2/p$, $z=(r/l_i)^2$, and

$$
k_i(r)=C_i z^{-\mu_i/2}(1-z)^4\quad (0<r<l_i).
$$

The added curl equals

$$
g_i(r)=2k_i(r)+r k_i'(r)
=C_i z^{-\mu_i/2}(1-z)^3
\left[(2-\mu_i)(1-z)-8z\right].
\tag{19}
$$

Its signed integral vanishes because $r^2 k_i$ vanishes at both ends. The sign reverses in the outer layer. The curl is $C^2$ across $l_i$, and $U$ is divergence free and tangent at the wall. At each center the circulation on a circle shrinks like $O(r^{2-\mu_i})$, so the distributional curl has no point mass. The derivative bound $O(r^{-\mu_i})$ gives $W^{1,p}$ velocity. Consequently $W=\operatorname{curl}U=2\Omega_B+\sum_i g_i$ and $U=KW$. Translation gives continuity of the curl in $L^p$.

Choose $R_i<l_i$ with $(R_i/l_i)^2<(2-\mu_i)/(10-\mu_i)$. On this core all three factors of $g_i/C_i$ are positive decreasing functions of $z$. Take $\sigma_i=\operatorname{sign} C_i$ and $f_i=\sigma_i(2\Omega_B+g_i)$. On the full swirl disk $U-\dot c_i=(\Omega_B+k_i)J(x-c_i)$, so the exterior transport equation holds there wherever smooth. Elsewhere the curl is constant. This verifies the theorem with $u_0=U(0)$ for all times. Only the comparison solution is prescribed by (18).

For example, use $p=6/5$, $\Omega_B=1$, $c_1^0=(1/3,0)$, $c_2^0=(-1/2,0)$, $l_1=l_2=1/8$, $R_i=l_i/8$, $(C_1,C_2)=(1,-2)$ and $\mu_i=3/2$. With fixed $\alpha(x)=2+x_1$ on the unit circle, the friction is strictly positive and breaks rotational symmetry. The initial boundary velocity is nonzero and no initial stress compatibility is needed. This curl is in $L^{6/5}$ but fails $L^{4/3}$, and the velocity is unbounded. The limit actually moves. Equation (1) holds for any $0<\lambda<1/84$.

**Arbitrary domains and multiple angular speeds.** In any domain of the question choose finitely many disjoint interior container disks. In each, centered at $o$, use $U_B=\Omega_B\zeta(|x-o|)J(x-o)$ with $\zeta$ a smooth radial cutoff equal to one on an inner disk and zero near the container rim. Place the closed swirl disks strictly inside that inner disk and rotate their centers about $o$ as in (18). Extend by zero outside the containers. The transition annuli have stationary radial curl and tangential velocity. All previous verifications apply, and different containers can rotate at different speeds. The same argument also works for any circular profile with the stated central monotonicity, $L^p$ curl, smooth exterior and zero extension of the swirl velocity with $C^2$ curl across the rim.

**Only one finite exponent need be available at the upper endpoint.** For the last variant take $a=2/p$ and replace $z^{-\mu_i/2}$ by $(r/l_i)^{-a}[\log(e l_i/r)]^{-a}$. With $H=\log(e l_i/r)$, the new curl is $k_i(2-a+a/H-8z/(1-z))$. Near zero the bracket tends to $2-a>0$, and the logarithmic radial derivative $r g_i'/g_i$ tends to $-a$. Thus a small enough monotone core exists with the same sign convention. The critical $p$-integral near zero is comparable to $\int_0^\epsilon dr/(rH^2)$, whereas every higher exponent diverges. The regularity and transport checks are unchanged.

## 8. Relation to earlier work

- [Maekawa and Mazzucato, Section 3.1](https://arxiv.org/pdf/1610.05372) discuss selection at a Navier wall. [Demmel and Wiedemann, Proposition 1.2](https://arxiv.org/pdf/2511.04368) give subsequential vorticity convergence for $p>2$. [Demmel](https://arxiv.org/pdf/2611.05212) supplies the finite-$p$ estimates and compactness used here. The wall weight is his. The moving costs, circulation closure and resulting rate are the additional steps.
- [Binz and Coiculescu, Section 7](https://arxiv.org/pdf/2612.10078) use radial monotonicity and impulse to treat single-sign radial vortices on the plane. Here ordering is local to several moving disks. The exterior can reverse sign. Local circulations need control because there is no separate conservation of each disk's impulse.
- [Hou, Qin, Song and Zhang, Theorem 1.3](https://arxiv.org/pdf/2610.40552) study stationary neutral arrays in the plane under an envelope on all high moments, with a branching result beyond the stated threshold. Our finite collection has a different structural hypothesis at singular centers. No all-moment estimate or bounded velocity is imposed. [Propagation of singularities by Osgood vector fields, Theorem 5](https://link.springer.com/article/10.1007/s00208-022-02498-2) assumes Gevrey control of the velocity difference for its conditional uniqueness estimate. The present comparison makes no singularity assumption on competing limits.
- [Coiculescu's unforced Euler construction](https://arxiv.org/abs/2611.10211) illustrates why a radial datum and preservation of level distributions alone would be insufficient. [Albritton, Colombo and Mescolini](https://arxiv.org/abs/2507.19257) study forcing and perturbations of the initial data. Neither observation gives two viscosity limits for the fixed unforced problem considered here.

The comparison requires co-moving circular flow on each entire core and a regular exterior. It gives no conclusion for a core deformed by an external strain, a collision of cores or a general rough exterior.

## 9. A second check through renormalized Euler solutions

There is also a qualitative argument independent of the viscous wall estimate once compactness is granted. Under Section 1's hypotheses, any tangent weak Euler velocity $u\in C_tW^{1,p}_x$ with the given datum and renormalized vorticity $\omega$ equals $U$. Here renormalization means that bounded smooth functions of $\omega$ with compactly supported derivative solve the transport equation with the corresponding initial trace. D, Theorem 1.1, gives this property for extracted limits. The following steps verify the argument at small $p$, where testing the untruncated vorticity equation directly could fail.

First, (10) with $\nu=0$ follows from weak **velocity** tests. Let $Z=J\nabla\psi$ and $c=\dot c_i(t)$. Use $\int\psi\omega=-\int Z\cdot u$ and $\partial_t Z=-(c\cdot\nabla)Z$. Differentiation against time tests gives

$$
\frac{d}{dt}\int\psi\omega
=\int u\cdot(c\cdot\nabla)Z-\int(u\otimes u):\nabla Z
=-\int((u-c)\otimes(u-c)):\nabla Z .
$$

The extra cross term vanishes by incompressibility and compact support. This only pairs products of $L^2$ velocities with smooth coefficients. Section 4's annular cancellation proves (11).

Second, truncate the scalar argument in $S$ by a smooth $T_N(z)$ equal to $z$ on $[-N,N]$, constant separately on the two tails beyond $2N$, with $|T_N(z)|\le |z|$. Write $S_N$ for $S$ with $T_N(\omega)$ in place of $\omega$ and leave $W$ unchanged. Renormalization gives

$$
\begin{aligned}
S_N'={}&\sum_i\int [P_i(T_N(\omega))-L(T_N(\omega)-W)]w\cdot\nabla\chi_i\\
&-\int\chi_0 L'(T_N(\omega)-W)w\cdot\nabla W .
\end{aligned}
$$

For clarity, bounded transported scalars can be tested up to the wall. With a distance cutoff in a strip $d<\epsilon$, the error is bounded at fixed $N$ by a constant times the integral of $|u\cdot\nabla d|/d$ over that shrinking strip in space-time. This is integrable by the zero trace and $p>1$. Indeed in normal coordinates the normal component is bounded by $d^{1-1/p}$ times the $L^p$ norm of its normal derivative along that normal. The resulting $d^{-1/p}$ is integrable in the collar, and Hölder controls the other variables. For the variable scalar function $L(T_N(z)-W)$, use a smooth partition of unity in $T_N(z)\in[-2N,2N]$ and values $L(z_j-W)$ at mesh points. The function and its explicit space and time derivatives converge uniformly as the mesh tends to zero on the support of $\chi_0$. Each partition weight is a bounded renormalization. The same approximation handles continuous $P_i$.

On the cutoff annuli the square bracket is uniformly bounded in $N$ because both functions differ from $|T_N(\omega)|$ by uniformly bounded amounts there. Thus dominated convergence against $|w|$, and against $1+|\omega|$ in $S_N$, permits passage to the untruncated sum. Subtract $P_i(W)$ in the flux as in (16) and apply (6). This gives (12) with zero viscosity and no wall term. Now (9) and (11) imply $Y(t)\le C\int_0^tY(h)\,dh$ with zero initial cost. By (8) the curls agree, hence the velocities agree. This proof gives no rate and makes no uniqueness claim for weak Euler solutions outside the specified class.
