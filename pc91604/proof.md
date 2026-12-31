# A mass flux for the Yang–Li–Cai inequality

## 1. Result and hypotheses

Write $R_H=\sqrt{A/(4\pi)}$. We prove

$$
3M\ \ge\ \kappa R_H^2+R_H
$$

with Schwarzschild rigidity for the class below. This is a partial result for [PC-91604](https://openrsi.foundation/openrsi-physics/commons/p/PC-091604/), specifically Eq. (3) of [Yang, Li and Cai](https://arxiv.org/pdf/2205.08246). The gap is exactly an integral of nonnegative terms, including a rotational contribution. Section 6 proves that the geometric hypothesis is stable under general small nonspherical perturbations of radial data, with no smallness assumption on matter in the main theorem. Section 7 gives rotating examples with negative local energy density, including examples with nonround horizons.

Assume the spacetime hypotheses in the question, in particular the **full** null energy condition (NEC), with the following precise slice and end conditions.

* Use a smooth complete exterior slice $(X,h)$ with one end and a compact connected minimal boundary $B$ at the horizon, with area $A$ and topology $S^2$. In the interior the metric is
  $g=-N^2dt^2+h_{ij}(dx^i+\beta^i dt)(dx^j+\beta^j dt)$,
  independent of $t$, with $N>0$. In the static case $\beta=0$. In the rotating case use a circular slice, with $\beta=-\omega\Phi$, $\Phi=\partial_\phi$ axial Killing for $h$, and $N,\omega$ axisymmetric. All fields are regular at the axis in nonsingular charts.
* $N$ extends smoothly to the boundary with $N=0$ and inward-to-$X$ derivative $\kappa>0$. In the rotating case $\omega|_B=\Omega_H$, with generator $\partial_t+\Omega_H\Phi$. The lapse derivative condition is part of our nondegenerate slice hypotheses. For instance it holds in a smooth bifurcation collar with $N=\kappa\rho+O(\rho^2)$ and $\omega-\Omega_H=O(\rho^2)$ in proper distance $\rho$, where the corotating shift has no linear term.
* Use a rest end with $h_{ij}=\delta_{ij}+O_2(r^{-p})$, $N=1+O_2(r^{-p})$, $1/2<p<1$, in asymptotically Cartesian coordinates. The subscript means each derivative up to order two gains one inverse power. Faster falloff is included. The shift vanishes at infinity, and $M$ is the finite ADM energy in this rest frame. For the circular data one can, for example, take $\omega=O_1(r^{-3})$ so the ADM momentum vanishes. No monopole coefficient of $N$ is prescribed.
* **Additional foliation condition.** There is a continuous proper function $s:X\to[0,\infty)$ vanishing exactly on $B$, smooth in the interior, with $|ds|_h=N$, whose positive levels $\Sigma_s$ are smooth spheres exhausting the end and tend to $B$ in $C^2$ as $s\downarrow0$. Equivalently for the argument, they sweep out the slice with outward normal speed $1/N$. The relevant distance is measured in $N^2h$. No restriction is imposed on the intrinsic curvature, shear or angular lapse variation of the leaves.

The last condition is significant. We do not continue through a cut locus or deduce this condition from the NEC. Degenerate horizons are also outside the theorem.

## 2. Passing from spacetime NEC to a slice inequality

Use signature $(-,+,+,+)$, $n=N^{-1}(\partial_t-\beta)$ and $K=-\tfrac12\mathcal L_n h$ on spatial vectors. Set

$$
 S=N\operatorname{Ric}_h-D^2N+(\Delta_h N)h,\qquad
 q=\frac{|\Phi|_h}{2N}d\omega,\qquad e=\frac{\Phi}{|\Phi|_h}.
$$

Use $q=0$ in the static case and omit terms involving $e$ there. Off the axis $q(e)=0$ and $K=-(e^\flat\otimes q+q\otimes e^\flat)$, so $\operatorname{tr} K=0$. The stationary normal and spatial Ricci identities are

$$
 \operatorname{Ric}_g(n,n)=N^{-1}\Delta_h N-|K|^2,\qquad
 \operatorname{Ric}_g|_{TX}=\operatorname{Ric}_h-N^{-1}D^2N-2K^2+N^{-1}\mathcal L_\beta K .
$$

These follow by tracing the normal evolution of $K$ and by the spatial Gauss and normal evolution equations, respectively, with $\partial_t K=0$. Here $K^2$ contracts a spatial index. Directly, $|K|^2=2|q|^2$, $K^2=q\otimes q+|q|^2 e^\flat\otimes e^\flat$, and $\mathcal L_\beta K=-d\omega\otimes K(\Phi,\cdot)-K(\Phi,\cdot)\otimes d\omega=4Nq\otimes q$ by axial invariance. Thus

$$
 \frac{S}{N}=P+C,\qquad
 P=\operatorname{Ric}_g|_{TX}+\operatorname{Ric}_g(n,n)h,\qquad
 C=2\left(|q|^2 h-q\otimes q+|q|^2 e^\flat\otimes e^\flat\right).
$$

For each unit spatial $v$, $P(v,v)$ is the average of the two Ricci contractions on $n\pm v$. Einstein's equation and NEC give $P\ge0$, with no assumption on the momentum density. The eigenvalues of $C$ are $0,2|q|^2,4|q|^2$. In particular $S\ge0$ and $\operatorname{tr}_{\Sigma} C\ge 2|q|^2$ on any two-plane. The inequalities extend by continuity across the axis. Averaging here gives a necessary condition. For the examples we check the mixed component separately.

## 3. Monotonicity and the remainder

Let $\nu$ be the outward unit normal in $h$, $H=\operatorname{div}_{\Sigma}\nu$, $L$ the second fundamental form, and $K_\Sigma$ the intrinsic Gauss curvature. Define

$$
 F=\int_{\Sigma_s}\left(\nu N-\tfrac12 NH\right)dA_h,\qquad
 V=\int_{\{0<s(x)<s\}} N\,dV_h,\qquad
 z=\left(R_H^3+\frac{3V}{4\pi}\right)^{1/3}.
$$

We use [Borghini and Fogagnolo, Corollary 1.1](https://arxiv.org/pdf/2307.14618). Its hypotheses hold here since $(X,h,N)$ is a complete substatic triple ($S\ge0$) of dimension three, with smooth minimal horizon boundary, nonvanishing boundary gradient and one asymptotically flat end in their Definition 4.8. Applied to each compact swept region, their weighted isoperimetric inequality gives

$$
 |\Sigma_s|^{3/2}-A^{3/2}\ge 3\sqrt{4\pi}\,V,\qquad
 z'=\frac{|\Sigma_s|}{4\pi z^2}\ge1.
$$

The second statement uses $V'=|\Sigma_s|$. This step is global. A lower bound for the average of $H/N$ on an arbitrary leaf is unnecessary.

For any normal speed $f$, the flux of $DN$ varies by $\int f\Delta_hN\,dA_h$ by the divergence theorem. Using $H'=-\Delta_\Sigma f-f(|L|^2+\operatorname{Ric}_h(\nu,\nu))$ and $dA_h'=fH\,dA_h$, we get

$$
 F'=\int_{\Sigma_s}f\left[\Delta_hN+\tfrac12\left(
 \Delta_\Sigma N+N\operatorname{Ric}_h(\nu,\nu)
 +N|L|^2-H\nu N-NH^2\right)\right]dA_h .
$$

The Gauss equation $2K_\Sigma=R_h-2\operatorname{Ric}_h(\nu,\nu)+H^2-|L|^2$ and $\operatorname{tr}_{\Sigma}D^2N=\Delta_\Sigma N+H\nu N$ make the bracket exactly $\tfrac12\operatorname{tr}_{\Sigma}S+\Delta_\Sigma N-N K_\Sigma$. With $f=1/N$, integration by parts and Gauss–Bonnet give

$$
 \mathcal M(s)=\frac{F(s)}{4\pi}+z(s),\qquad
 \mathcal M'(s)=
 \frac1{4\pi}\int_{\Sigma_s}
 \left(\tfrac12\operatorname{tr}_{\Sigma_s}(P+C)+
 |D_{\Sigma_s}\log N|^2\right)dA_h+
 \frac{|\Sigma_s|}{4\pi z^2}-1\ \ge 0. \tag{1}
$$

One local check on the integrations is useful. Under normal transport at speed $1/N$, differentiating the flux density $(\nu N)dA_h$ gives $(\Delta_h N/N-\Delta_\Sigma\log N)dA_h$. Keeping also the unintegrated mean-curvature variation, the pointwise derivative of the full density defining $F$, divided by $dA_h$, is
$\operatorname{tr}_\Sigma(S/N)/2-K_\Sigma+|D_\Sigma\log N|^2-\Delta_\Sigma\log N$. The last term integrates to zero on the closed leaf.

The horizon limit is $\mathcal M(0+)=\kappa R_H^2+R_H$. Section 4 proves $\mathcal M(\infty)=3M$. Hence the integral of the right side of (1) over $0<s<\infty$ equals the gap $3M-\kappa R_H^2-R_H$, including at least $(4\pi)^{-1}\int_X N|q|^2\,dV_h$ from rotation.

## 4. The ADM endpoint without assuming asymptotically round derivatives of the leaves

### 4.1. A lapse estimate on coordinate spheres

Write $k=h-\delta$ and let $\langle\cdot\rangle$ be the normalized average over unit directions $\theta=x/r$. Put

$$
 a=\langle k_{rr}\rangle,\quad
 b=\langle\operatorname{tr}_{\delta}k-k_{rr}\rangle,\quad
 u=\langle N-1\rangle,\quad
 m(r)=\frac r4(2a-b-rb').
$$

Here primes in this subsection denote radial differentiation. The ADM integral $(16\pi)^{-1}\int_{|x|=r}(\partial_j k_{ij}-\partial_i k_{jj})\theta^i\,dA_\delta$ equals $m(r)$ exactly. Indeed this linear functional is rotationally invariant, so one can use the rotation average $a\,dr^2+\tfrac b2 r^2 d\Omega^2$ of $k$. The radial component of its divergence is $a'+(2a-b)/r$. Thus $m(r)\to M$.

The averages of the radial and half-tangential traces of $S$ in the Euclidean frame are nonnegative. In these averages, linearize at $(\delta,1)$ with remainder $O(r^{-2-2p})$ by the two-derivative decay. The linearized operator commutes with rotations, so one can again substitute the averaged fields. For clarity, in the averaged metric a first-order radius change $r\mapsto r(1+b/4)$ makes the angular coefficient the squared new radius and the radial perturbation $a-(b+rb')/2=2m/r$. Such a gauge change leaves the linearization of $S$ unchanged since the background tensor vanishes. For the metric $(1+2m/r)dr^2+r^2d\Omega^2$ to first order, radial and unit tangential Ricci are $2(m/r)'/r$ and $m'/r^2+m/r^3$. These follow from the warped metric curvatures $-r_{\ell\ell}/r$ and $(1-r_\ell^2)/r^2$ in proper distance $\ell$. The lapse adds $2u'/r$ and $u''+u'/r$, respectively. We obtain

$$
 \frac2r(u+m/r)'\ge -O(r^{-2-2p}),\qquad
 u''+\frac{u'}r+\frac{m'}{r^2}+\frac m{r^3}\ge -O(r^{-2-2p}).
$$

Integration of the first estimate to infinity gives $u\le -m/r+O(r^{-2p})$. For $W=r^2u'+m$, the second estimate reads $(W/r)'\ge-2m/r^2-O(r^{-1-2p})$. Since $W/r\to0$, this gives $W\le 2M+o(1)$ and $r^2u'\le M+o(1)$. Integrating the latter to infinity gives the reverse bound on $u$. Consequently

$$
 u=-M/r+o(r^{-1}),\qquad
 (4\pi)^{-1}\int_{|x|=r}\nu_h N\,dA_h\le M+o(1). \tag{2}
$$

The Euclidean-to-$h$ flux error is $O(r^{1-2p})$. In particular (2) was derived from ADM mass and substaticity, without using a Komar mass identification.

### 4.2. Comparison at large levels

Our eikonal function is distance from the collapsed boundary in $N^2h$. In fact its change along any curve is bounded by length in that metric, and following its unit descending gradient to levels tending to zero realizes the bound. Properness and regularity on every closed positive level interval ensure continuation. On the end $N^2h=\delta+O(r^{-p})$. Integrating the radial length bounds gives $s=r+O(r^{1-p})$ uniformly. For the lower bound use the last crossing of a fixed large sphere and integrate $(1-Cr^{-p})|dr|$ on the final segment. A radial comparison curve gives the upper bound. Thus $\Sigma_s$ lies in a shell of thickness $O(s^{1-p})$ around radius $s$. Since $\Delta_h N=O(r^{-2-p})$, changing the flux from the coordinate sphere to the leaf costs $O(s^{1-2p})$ by the divergence theorem on the difference regions. Define

$$
 J(s)=\frac{1}{4\pi}\int_{\Sigma_s}\nu N\,dA_h,\quad
 B_2(s)=\frac{1}{4\pi}\int_{\Sigma_s}N^2\,dA_h .
$$

Using the same flux error estimate as in (2), on the end $J(s)=s^2u'(s)+O(s^{1-2p})$. Integrating by parts using (2) shows

$$
 \int_0^s J(t)\,dt=M s+o(s),
$$

since $s^2u(s)-2\int_{s_0}^s t u(t)\,dt=M s+o(s)$ for any fixed large $s_0$. We also have $z=s+O(s^{1-p})$ by the shell bounds on $V$. Set $v=z-s$. Then $v$ is nondecreasing by weighted isoperimetry.

The coarea formula and $|ds|_h=N$ give

$$
 \begin{aligned}
 \int_0^s B_2(t)\,dt
 &=\frac{z(s)^3-R_H^3}{3}
 +\frac1{4\pi}\int_{\{0<s(x)<s\}}(N^2-1)N\,dV_h\\
 &=\frac{s^3}{3}+s^2v(s)-M s^2+o(s^2).
 \end{aligned} \tag{3}
$$

Indeed the second integrand, relative to Euclidean volume, is $2(N-1)+O(r^{-2p})$ on the end. Replacing the region by the coordinate ball there costs $O(s^{3-2p})=o(s^2)$ for this integrand. The main integral is $2\int_{s_0}^s r^2u(r)\,dr=-M s^2+o(s^2)$, and $sv^2=o(s^2)$.

Independently, first variation gives $B_2'=4J-2F/(4\pi)=4J+2z-2\mathcal M$. Integrating twice and using the integrated estimate for $J$ yields

$$
 \int_0^s B_2(t)\,dt
 =\frac{s^3}{3}+2Ms^2+
 2\int_0^s(s-t)\left(v(t)-\mathcal M(t)\right)dt+o(s^2).
$$

The lower endpoints are harmless by the collar limits, in particular $B_2(0+)=0$. Write $\mathcal A_s w=2\int_0^1(1-x)w(sx)\,dx$. Comparing the two evaluations gives

$$
 0\le v(s)-\mathcal A_s v=3M-\mathcal A_s\mathcal M+o(1). \tag{4}
$$

Because $\mathcal M$ is nondecreasing, its weighted averages tend to its supremum by monotone convergence after subtraction of the initial value. This already proves $\mathcal M(s)\le3M$ and hence the conjectured bound in our class.

### 4.3. Exact endpoint and gap identity

We show further that $\lim_{s\to\infty}\mathcal M(s)=3M$. First $v(s)=o(\log s)$, as follows. On the Cartesian end define

$$
 I(r,\theta)=\int_{r_0}^r\left(N(t,\theta)-1+\tfrac12 k_{rr}(t,\theta)\right)dt,\qquad
 \sigma=r+I.
$$

Uniformly $I$ and its angular derivatives of first order are $O(r^{1-p})$. Thus $|d\sigma|_h=N+O(r^{-2p})$ by the inverse metric expansion, the linear radial metric term canceling. In fact

$$
 s(x)=\sigma(r,\theta)+O(1).
$$

For the upper bound follow the radial comparison curve, whose length integrand is $N\sqrt{h_{rr}}=\partial_r\sigma+O(r^{-2p})$. For the lower bound subtract $C\int_{r_0}^r t^{-2p}\,dt$ from $\sigma$ to obtain a function with gradient norm at most $N$ on the end. This works because $\langle d\sigma,dr\rangle_h\to1$ uniformly. Take $r_0$ sufficiently large and use the last crossing of that sphere. The correction is bounded since $2p>1$.

For the coordinate ball (including the compact core) write $V_c(r)$ for its weighted volume and put $y(r)=r(1+b(r)/4)$. The determinant expansion gives

$$
 \frac{V_c'(r)}{4\pi}-y^2 y'
 =r^2\left[u+\tfrac12(a+b)-\tfrac14(3b+rb')+O(r^{-2p})\right]
 =r^2\left[u+m/r+O(r^{-2p})\right]=o(r).
$$

Thus $V_c(r)/(4\pi)=y^3/3+o(r^2)$. In the shell around radius $s$ we have $I(r,\theta)-I(s,\theta)=O(s^{1-2p})$. Hence the swept domain is sandwiched between the radial graphs $r=s-I(s,\theta)\pm C'$ for a fixed constant. Integrating $r^2(1+O(r^{-p}))\,dr\,d\Omega$ over the difference from the coordinate ball gives

$$
 \frac{V(s)}{4\pi}=\frac{V_c(s)}{4\pi}-s^2\langle I(s,\cdot)\rangle+O(s^2),\qquad
 v(s)=s b(s)/4-\langle I(s,\cdot)\rangle+O(1).
$$

The quadratic errors in the volume calculation are $O(s^{3-2p})=o(s^2)$. The derivative of $\langle I\rangle-r b/4$ is $u+m/r=o(1/r)$ by (2), proving $v=o(\log s)$.

Finally (4) has a limit on the right. Its left side has logarithmic average tending to zero. In fact, with $L>0$,

$$
 0\le\int_0^L \left(v(e^y)-\mathcal A_{e^y} v\right)dy
 \le \left(v(e^L)-v(0)\right)\int_0^1 2(1-x)|\log x|\,dx=o(L).
$$

For each $x$ the two $y$-integrals differ by a translation of length $|\log x|$, and monotonicity gives the displayed bound. This forces the limit in (4) to vanish. It proves the exact identity

$$
 \boxed{\displaystyle 3M-\kappa R_H^2-R_H=\int_0^\infty \mathcal M'(s)\,ds}
$$

with the explicit sum of nonnegative terms in (1). No asymptotic expansion of the mean curvature of the leaves is required.

## 5. Rigidity

Equality in the mass bound forces every nonnegative term in (1) to vanish at every positive level. In particular $q=0$ off the axis. The shift therefore vanishes by constancy of $\omega$ and its normalization at infinity. Also $|\Sigma_s|=4\pi z^2$, so every swept domain is an equality case of the weighted isoperimetric inequality.

For clarity, equality implies $H/N$ constant on each leaf by the first variation of the sharp inequality for arbitrary variations, giving $H/N=2/z$. The tangential gradient term in (1) makes $N$ constant there too. In coordinates transported by the normal flow, $z=R_H+s$ and $h=ds^2/N^2+h_s$. The normal variation of $H$ with leafwise constant speed and the definition of $S$ give

$$
 \frac{d}{ds}(H/N)=-\frac{|L|^2}{N^2}-\frac{S(\nu,\nu)}{N^3}.
$$

The left side is $-2/z^2$ and $|L|^2\ge H^2/2=2N^2/z^2$. Thus $L=(N/z)h_s$, $S(\nu,\nu)=0$, and $\partial_s h_s=2h_s/z$, so $h_s=z^2\gamma$ for one fixed two-metric of area $4\pi$. The tangential trace of $S$ vanishes as well. Writing $U=N^2$ as a function of $z$, either the tangential trace formula or the warped metric equations give

$$
 0=\frac{\operatorname{tr}_{\Sigma}S}{2N}
   =\frac{K_\gamma-U}{z^2}+\frac{U''}{2}.
$$

Consequently $K_\gamma$ is constant and equals one by Gauss–Bonnet. The unit-curvature sphere is round. The equation $z^2 U''=2(U-1)$ gives $U=1+c_1z^2+c_2/z$, and the end and boundary values give $U=1-R_H/z$. This is Schwarzschild. Conversely the normalized Schwarzschild exterior has $R_H=2M$, $\kappa=1/(4M)$ and $s=z-R_H$, and attains equality.

## 6. An open class where the foliation exists

Here is a sufficient small-perturbation criterion with no eikonal hypothesis in its statement. It concerns just $(h,N)$, independently of the field equations. The other assumptions in Section 1, including NEC, are still required for the mass conclusion.

Use a fixed product $[0,\infty)\times S^2$ with radial parameter $r$, a Cartesian end $x=r\theta$, and Gaussian collar gauge $h=dr^2+h_r$ near zero. Start with any smooth radial reference $h_*=a_*^2dr^2+b_*^2d\Omega^2$, $N_*=N_*(r)$, with $a_*,b_*>0$, $N_*(0)=0$, $N_*'(0)>0$, $N_*>0$ away from zero, and the decay of Section 1. For all sufficiently small smooth perturbations in that collar gauge preserving a simple zero and positivity, the foliation exists. It suffices to take $C^4$ closeness on a sufficiently large compact interval including the collar and weighted $C^2$ closeness on the end (weights $r^{p+j}$ on differences at derivative order $j$). Angular dependence of the perturbations is unrestricted.

**Collar.** Put $N=r\,a(r,y)$ with $a>0$ and use local angular coordinates $y$. The outward Hamilton–Jacobi equation is

$$
 s_r=F(r,y,s_y),\qquad
 F(r,y,\xi)=r\,G(r,y,\xi/r),\qquad
 G(r,y,w)=\sqrt{a^2-h_r^{AB}w_Aw_B}.
$$

The characteristic system with initial label $\eta$ is $y'=-G_w$, $\xi'=rG_y$, with $y(0)=\eta$, $\xi(0)=0$. More explicitly, solve

$$
 y(r)=\eta-\int_0^r G_w(t,y(t),w(t))\,dt,\qquad
 w(r)=r^{-1}\int_0^r tG_y(t,y(t),w(t))\,dt .
$$

At zero set $w=0$. This is a contraction in the sup norm on a small closed neighborhood of the constant pair $(\eta,0)$ on a sufficiently short interval. Both Lipschitz bounds are $O(r_{\max})$ and the radicand stays uniformly positive. Parameter differentiation of the fixed point (or solving the differentiated integral equations by the same contraction) gives continuous dependence through two angular derivatives, with $w=O(r)$ and $y=\eta+O(r^2)$ in those norms. In the latter estimate use $G_w(r,y,0)=0$. Finitely many collar charts suffice. At each small $r$ the angular map is a diffeomorphism by closeness to the identity.

Integrate $ds/dr=F+\xi\cdot y'$ from zero along these curves. Differentiation in the initial label shows that $d_\eta s-\xi\cdot d_\eta y$ has zero derivative and zero initial value, so $s_y=\xi$ and the required equation holds. The construction agrees on chart overlaps. In particular $s_r\asymp r$, $s_y=O(r^2)$, $s_{yy}=O(r^2)$, $s_{ry}=O(r)$ and $s_{rr}=O(1)$ (differentiate the displayed equations for positive $r$). Implicit differentiation gives $C^2$ convergence of the small level graphs to the boundary. Smooth data give interior smoothness by repeated angular differentiation and the equations for $r>0$.

**Compact region.** On the reference the outgoing unit geodesics of $\bar h=N^2 h$ are radial with $ds/dr=a_*N_*$. Continue the collar characteristics as these unit normal geodesics for the perturbed metric, starting on a fixed small coordinate sphere with their already determined covectors. Up to any fixed large coordinate radius $R$, smooth dependence for the geodesic equation on the compact annulus keeps $dr/ds>0$ and the angular maps on each coordinate sphere $C^1$ close to the identity. The compact part of the required closeness can depend on $R$. The gradient property persists by the same characteristic identity, or by the first variation of geodesic length with the initial value of $s$ included.

**Tail.** The Cartesian Christoffel symbols of $\bar h$ satisfy $|\Gamma|\le C r^{-1-p}$ and $|\partial\Gamma|\le C r^{-2-p}$ with uniform $C$. Choose $R$ large first, then the perturbation small. Relabel rays by the crossing point $R\theta$ and let $\tau$ be additional unit length on each ray. At crossing their velocities are $C^1$ close to $\theta$ with error $\epsilon$ as small as desired by the choice of $R$ and closeness. For $X(\tau,\theta)$ the Cartesian position, put $\delta=\epsilon+R^{-p}$. Uniformly for all $\tau\ge0$,

$$
 |\dot X-\theta|+\big|D_\theta\dot X-D_\theta\theta\big|\le C'\delta,\qquad
 \|X-(R+\tau)\theta\|_{C^1(S^2)}\le C'\delta\,\tau .
$$

Indeed, bootstrap $|X|\ge(R+\tau)/2$, $|\dot X|\le2$, $|D_\theta X|\le 3(R+\tau)$, $|D_\theta\dot X|\le3$, using unit tangent directions for the angular derivatives. The geodesic equation and its angular derivative bound both accelerations by a constant times $(R+\tau)^{-1-p}$. Integration proves the estimates and strictly improves the bootstrap bounds. This gives continuation for every $\tau$.

In particular $d|X|/d\tau>1/2$. On a fixed sphere $|X|=r$ the implicit crossing time satisfies $|D_\theta\tau|=O(\delta r)$ by the position and velocity bounds. The map $\theta\mapsto X/|X|$ at that time is $C^1$ close to the identity and hence a diffeomorphism. This proves global coverage without intersection. The accumulated $s$ is proper, and the regular level sets stay spheres by gradient transport on compact positive intervals. This completes the criterion. It allows the radial reference to carry arbitrary radial matter and does not require the perturbed metric to agree with it near infinity.

## 7. Rotating examples outside the weak energy condition

Here is a family verifying that the geometric and matter hypotheses can hold together. Use areal coordinate $r\ge1$ for the round member, with

$$
 m_0=\frac{109}{200}-\frac1{10r}+\frac{11}{200r^2},\qquad
 f=1-\frac{2m_0}{r}=\frac{(r-1)(100r^2-9r+11)}{100r^3},\qquad
 \psi=-\frac1{15r^2}.
$$

Set $j=1/20$ and choose $\omega(\infty)=0$, $\omega'=-3j e^\psi/r^4$. Let $\gamma_0=d\vartheta^2+\sin^2\vartheta\,d\phi^2$ be the unit sphere metric and put

$$
 \gamma_r=e^{2d\chi(r)P_2(\cos\vartheta)}\gamma_0,\qquad
 P_2(t)=(3t^2-1)/2 ,
$$

where $\chi$ is a smooth cutoff equal to one for $r\le2$ and zero for $r\ge3$. Take any sufficiently small real $d$ and

$$
 g=-e^{2\psi}f\,dt^2+\frac{dr^2}{f}
   +r^2\gamma_r(d\vartheta,d\phi-\omega\,dt).
$$

The last notation substitutes $d\phi-\omega\,dt$ for $d\phi$ in the quadratic form. Set $T=G_g/(8\pi)$, with zero cosmological constant. No equation of state is prescribed. Axial smoothness follows from the smooth spherical conformal factor and axial Killing field. Both stationarity and the simultaneous reflection hold, and the nonconstant $\omega$ gives genuine dragging. For example $g_{t\phi}=-j\sin^2\vartheta/r+O(r^{-2})$ at infinity.

**End and horizon.** The lapse is $N=e^\psi\sqrt f$ and $s=\int_1^r e^\psi\,dr$ gives the required foliation. The ADM integral gives $M=109/200$ since $f^{-1}=1+2M/r+O(r^{-2})$ and the angular metric is round at infinity. The shift is $O(r^{-2})$ in Cartesian components, with $K=O(r^{-3})$. The axis is regular and $f>0$ for $r>1$. In proper distance at the simple root, $r-1$ is smooth and even to leading order (indeed analytic in distance squared), so the slice has a smooth minimal boundary.

Ingoing coordinates $dv=dt+e^{-\psi}dr/f$ and $d\tilde\phi=d\phi+\omega e^{-\psi}dr/f$ give the regular radial block $-e^{2\psi}f\,dv^2+2e^\psi dv\,dr$ and angular form with $d\tilde\phi-\omega\,dv$. Continue the same functions for $0<r<1$. There $f<0$ and future causal curves move to smaller $r$ since $dr$ is timelike and $-\partial_r$ is ingoing future null. At $r=1$ the causal inequality gives $dr/dv\le e^\psi f/2$ wherever $dv>0$, and segments with $dv=0$ are ingoing. The simple root and scalar comparison prevent future escape across $r=1$. Outside, outgoing radial curves with $d\tilde\phi=\omega\,dv$ and $dr/dv=e^\psi f/2$ reach the asymptotically flat null end. Thus the connected $r=1$ hypersurface is the future event horizon for this end. The Killing generator $\xi=\partial_v+\omega(1)\partial_{\tilde\phi}$ has covector $e^{\psi(1)}dr$ there. Using $d(\xi^2)=-2\kappa\xi^\flat$ gives

$$
 \kappa=\tfrac12 e^{\psi(1)}f'(1)=\frac{51}{100}e^{-1/15},
 \qquad A=\int_{S^2}e^{2dP_2(\cos\vartheta)}d\Omega .
$$

The time translation is unit normalized at infinity. For small nonzero $d$, the horizon curvature is $e^{-2dP_2}(1+6dP_2)$, which is nonconstant.

**All null directions for $d=0$.** In the orthonormal radial, polar and axial frame, $S/N$ has diagonal entries $(D,T_*,T_*)$. Using the radial warped metric and lapse gives

$$
 D=\frac{2f\psi'}r=\frac{4f}{15r^4},\qquad
 T_*=\frac{2m_0'}{r^2}-\frac{m_0''}r+
 f\left(\psi''+(\psi')^2+\frac{\psi'}r\right)+\frac32 f'\psi'.
$$

For example the tangential entry is $(1-f)/r^2-f'/(2r)+(fN''+(f'/2+f/r)N')/N$. Here $q$ is radial, $|q|^2=9j^2\sin^2\vartheta/(4r^6)$. The mixed Ricci component vanishes by the momentum identity since $\operatorname{tr}K=0$ and $\operatorname{div}_h K=0$. Indeed only the axial divergence can be nonzero by reflection and axial invariance, and it is proportional to $\partial_r(\sqrt{\det h}\,K^r{}_\phi)$, with

$$
 \sqrt{\det h}\,K^r{}_\phi
 =-\tfrac12 r^4\sqrt{\det\gamma_r}\,(\gamma_r)_{\phi\phi}e^{-\psi}\omega' .
$$

This is independent of $r$ wherever $\gamma_r$ is independent of $r$. Section 2 now gives the actual diagonal entries of $P$ as $D,T_*-2|q|^2,T_*-4|q|^2$. For $x=r-1$ direct expansion gives

$$
 90000 r^9(T_*-9j^2/r^6)
 =2835+21837x+67241x^2+92695x^3+56280x^4+12000x^5 .
$$

Thus all three entries are strictly positive outside. Since every future null direction is proportional to $n+v$ for some spatial unit $v$, and the mixed term vanishes, this proves NEC in all directions. Regular ingoing coordinates and continuity extend it to the horizon. Yet the Hamiltonian constraint gives
$8\pi T(n,n)=R_h/2-|K|^2/2=2m_0'/r^2-|q|^2<0$
for $1<r<11/10$. This rules out using the weak energy condition.

**Nonround members.** For $1<r\le2$, $\gamma_r$ is independent of $r$. The same warped metric formulas leave $D$ unchanged and replace $T_*$ by $T_*+(K_{\gamma_r}-1)/r^2$, with $\sin^2\vartheta$ replaced by $(\gamma_r)_{\phi\phi}$ in $|q|^2$. The divergence computation still applies. The tangential margin above has a strictly positive minimum on $[1,2]$, so small $|d|$ preserves it uniformly, and the radial entry stays strictly positive for $r>1$. On $2\le r\le3$ strict NEC for $d=0$ persists by continuity on the compact bundle of spatial unit directions, including the mixed component. Beyond this annulus the metric is unchanged. The negative density persists at a fixed interior point of the negative-density region. These examples therefore include rotating exteriors with nonround horizon geometry and general NEC matter.

## Scope

The argument uses the weighted isoperimetric **inequality** of Borghini and Fogagnolo. Rigidity above was derived directly from the equality of the swept volumes and (1). The open step for unrestricted exteriors is controlling the flux in the absence of the regular foliation. A distance function that is merely Lipschitz does not justify the mean curvature variation or the Gauss–Bonnet step at singular levels. The claim also leaves degenerate ends untreated.
