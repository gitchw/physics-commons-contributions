# Bounded open arcs of escaping points at every order above two

**Theorem.** For each real $\rho>2$ there exist a transcendental entire map $f$, a constant $\gamma>0$ and an embedding
$$
\Psi\colon \{1,2\}^{\mathbb N_0}\times[0,1]\longrightarrow\mathbb C
$$
with the following properties.

* $\log M(R,f)=100R^\rho-\gamma+o(1)$ as $R\to\infty$.
* For each code $\sigma$, the set $\Psi(\{\sigma\}\times(0,1))$ is a whole connected component of $I(f)=\{z:|f^n(z)|\to\infty\}$.
* The two endpoints of each arc have unbounded orbits with bounded subsequences. They belong to the bungee set.

Thus at continuum many disjoint bounded open arcs, **every** point fails the conclusion of [PC-14992](https://openrsi.foundation/openrsi-physics/commons/p/PC-014992/). The image of a continuous map from $[0,\infty)$ into $I(f)$ starting at such a point is connected and stays on its arc. Even an unbounded connected subset of $I(f)$ through that point is impossible. This does not exclude curves elsewhere, including small curves through the point itself. Even a compact connected subset of $I(f)\cup\{\infty\}$ on the sphere cannot contain that point and infinity together. The argument at the end of §8 explains the additional topological step.

**Priority and method.** [Uyar, §§2–6](https://github.com/aliuyar1234/eremenko-conjecture-finite-order-lean4/blob/104620231588f760e10136cba188b8160c6cfbbc/PAPER.tex) already gives a negative answer at order eight. [Physics Commons #14696, fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/a6f18dd069a0524dda4461b0740f00c2a6b87a3e/pc14993/proof.md) gives bounded components containing arcs for every order above three. We use Uyar's fold, pole removal and component argument, and the scales, filters, sector approximation and two labels from #14696. We include the estimates needed here.

There are two changes. We fit a single fold region and a separate small-value sector around the circle. Loss of reflection symmetry causes a phase error that a long power iteration could magnify without bound. We match the critical phase by a fixed point and straighten the resulting angle correction through the branched map $2\cosh$. Then we pull back **whole** rectangles, including the region near the turning point. The two endpoint itineraries have a different size recurrence from the escaping itineraries. This identifies the entire component and both points missing from its closure.

## 1. Parameters and charts

Fix $\rho>2$. Put $d_0=\pi/(2\rho)$ and choose $0<h<\min(d_0/100,(2\pi-8d_0)/100)$. Set
$$
\omega=3d_0+20h,\qquad \chi=6d_0+40h,\qquad
p\in\mathbb N,\quad p>100\pi/h.
$$
The power direction is 0, the fold direction is $\omega$, and the small-value direction is $\chi$. Use the angle interval $(\chi-2\pi,\chi)$ around 0 whenever a cut is needed. Write
$$
k=32,\quad \theta_1=\pi/8,\quad\theta_2=\pi/4,\quad d=\pi/k,\qquad
\lambda=e^{-(p-1)\gamma},\quad C=e^{\gamma+100}.
$$
We take $\gamma$ sufficiently large after fixing the angles and $p$, then take $a_0$ sufficiently large. Put $b_0=a_0^{3/2}$. At stage $j\ge0$ omit the index and use primes for the next stage. Define
$$
\begin{gathered}
A=e^a,\qquad D=e^b,\qquad H=A/100,\qquad Y=a^{50},\\
N=\min\{n\ge1:p^n\ge a^{20}\},\qquad P=p^N,\\
a'=50\rho P,\qquad b'=\rho P\big(100+k(b-3a/2)\big).
\end{gathered} \tag{1}
$$
Then $a^{20}\le a'\le a^{21}$ and $b/2\le b'/a'\le b$ once $b/a\ge1000$. Induction gives $2^j\sqrt{a_0}\le b_j/a_j\le a_j$, since $b\le a^2\le a'$. All large-stage estimates are uniform from stage zero on taking $a_0$ large. In particular $P\le p a^{20}$.

Use the argument $\vartheta$ of $z$ near $\omega$, with
$$
\zeta=i(e^{-i\omega}z)^\rho=x+iy,\qquad r=|\zeta|=|z|^\rho,\qquad s=\log r.
$$
The **sheet** $|\vartheta-\omega|<2d_0$ maps bijectively onto the plane slit along the downward imaginary ray including zero. There $\alpha=\pi/2+\rho(\vartheta-\omega)$ lies in $(-\pi/2,3\pi/2)$. On this sheet put
$$
U=\frac{\zeta+A+iH}{D-\zeta-iH},\qquad
\zeta=(D+A)\frac{U}{1+U}-A-iH,\qquad W=e^{-\gamma+100i\zeta}.
$$
For label $m=1,2$, the cap has $y\ge0$ and $|\arg U-\theta_m|\le d$. Write
$$
q=u+iv=k(\log|U|+i(\arg U-\theta_m)),\quad J(q)=2\cosh q,\quad B=e^u+e^{-u}.
$$
The lift back to $z$ via $U=\exp(q/k+i\theta_m)$ is denoted by $Z_{j,m}(q)$ wherever the sheet is specified. We use phases $|\phi_j|\le h$ selected in §3. Since $k\theta_m\in 2\pi\mathbb Z$, both caps use the same rational model
$$
G=C e^{i\phi_j}(U^k+U^{-k})=C e^{i\phi_j}J(q).
$$

## 2. An entire family with one fold region

We need the following estimates for every phase sequence. Take $\epsilon=h/1000$. All angular distances in sector conditions are circular.
$$
\begin{aligned}
|f|&<1 && (|z|\le1\ \text{or}\ |\arg z-\chi|\le4h),\\
|f(z)-\lambda z^p|&<\epsilon && (|z|\ge1,\ |\arg z|\le4h),\\
|f-G-W|&\le P^{-2}(B+|W|) && (A/20\le r\le3D,\ y\ge-Y),\\
|f-W|&\le P^{-2}|W| && (|x|\le2D,\ y\le-Y).
\end{aligned} \tag{2}
$$
The last two apply on the sheet, with $B=|U|^k+|U|^{-k}$. The map from phases in the product topology to $f$ in the compact-open topology will be continuous.

### 2.1. Filters

In the $\zeta$-plane take $n=\lceil a^4\rceil$, $\nu=(100n^2)^{-1}$ and $l=A/1000$. Form
$$
G\left(1-\left(\frac{il}{\zeta+il}\right)^n\right)^n
\left(1-\left(\frac{\zeta}{\zeta+iD}\right)^n\right).
$$
Expand using $U=-1-(D+A)/(\zeta-D+iH)$, $U^{-1}=-1+(D+A)/(\zeta+A+iH)$ and $\zeta/(\zeta+iD)=1-iD/(\zeta+iD)$. In this polynomial in four reciprocals replace each $1/w$ by $(1-e^{i\nu w})/w=-i\int_0^\nu e^{itw}\,dt$. This produces an entire $R_j(\zeta)$. With $u_-=\max(0,-y)$ we have
$$
\begin{array}{lll}
|R_j|\le e^{a^{11}+u_-} & &\text{everywhere},\\
|R_j|\le e^{-a^5/5} &&r\le\sqrt A,\\
|R_j|\le e^{a^{11}+u_-}/r &&r\ge4D,\\
|R_j-G|\le e^{-a} &&A/20\le r\le3D,\ y\ge-Y.
\end{array} \tag{3}
$$
Indeed the coefficient norm is at most $(10CD)^{2n^2+100}$ with logarithm $O(a^{10})$, the degree is at most $n^2+n+k$, and each replacement has modulus at most $\nu e^{\nu u_-}$. Every monomial contains the last reciprocal, whose replacement is at most $4e^{\nu u_-}/r$ when $r\ge4D$.

On the small disk and on the last region the imaginary parts of the denominators exceed $l/2$. The relative errors in the reciprocals are at most $e^{-\nu l/2}$. On the small disk the regularized inner ratio differs from 1 by at most $3000/\sqrt A$, so its filter contributes at most $(6000n/\sqrt A)^n\le e^{-an/3}$. The other filter is bounded by 2 and the regularized Möbius expressions by $2D$. In the last region the two ratios before regularization have moduli below $0.1$ and $0.98$, respectively, using $|\zeta+iD|^2=r^2+D^2+2Dy$. The filters together differ from 1 by $O(n(0.99)^n)$ after regularization. The error from the Möbius substitutions is at most $\exp(O(b)-\nu l/2)$, and $|G|\le\exp(O(b))$. This proves (3).

### 2.2. Sector models

Let $S(w)=1/2+\pi^{-1/2}\int_0^w e^{-t^2}\,dt$. For $\Re w\ge0$,
$$
|1-S(w)|\le 2e^{-\Re(w^2)}/(1+|w|).
$$
Use the integral $e^{-w^2}\pi^{-1/2}\int_0^\infty e^{-2wt-t^2}\,dt$, estimated directly or by parts. Also $S(-w)=1-S(w)$. On $|\vartheta-\omega|\le3d_0+2h$ take
$$
W+\sum_{j\ge0} S(w_j)R_j(\zeta),\qquad
w_j=(e^{-i\omega}z)^{\rho/2}/A_j^{1/8},\quad
\Re(w_j^2)=y/A_j^{1/4}.
$$
The fractional powers use the continuous angle $\vartheta-\omega$. If $r\ge\sqrt{A_j}$ then $a_j^{11}+a_j\le r$, and the term is at most $3e^{3r-a_j}$. Otherwise it is bounded by $3\exp(-a_j^5/5+u_-/A_j^{1/4})$. This gives local uniform convergence and a total perturbation $O(e^{3r})$.

Multiply by a smooth angular cutoff, one up to $3d_0+h$ on either side and zero from $3d_0+2h$ on. In its transition intervals $y\ge r\sin(\rho h)$ and $\Re w_j<0$. For $r\ge\sqrt{A_j}$ each term is at most
$$
2\exp(a_j^{11}-r^{1/2}\sin(\rho h))\le 2e^{-a_j-c r^{1/2}}
$$
for a fixed $c>0$. Otherwise use (3) and $|S|\le3$, with $(1+|z|)^4\le(1+e^{a_j/(2\rho)})^4$. The weighted supremum of the model with weight $(1+|z|)^4$ on the transition intervals can therefore be made arbitrarily small. The same is true on $1\le|z|\le2$ since $W$ there is small for large $\gamma$.

For the power term we need two angular transitions. The first overlaps a growth sector of the fold model. The second occupies separate angular space. Use centers
$$
m_1=\omega-2d_0-4h,\qquad m_2=2\pi-d_0-12h.
$$
For either center $m$, put $L=m-d_0$, $R=m+d_0$. On $[L-2h,R+2h]$ put $v_*=-\kappa(ze^{-im})^\rho$ with angle $\pi+\rho(\vartheta-m)$, where $0<\kappa<\sin(2\rho h)$. An analytic step is
$$
T(v_*)=\frac{J_0(v_*)-\log v_*-c_0}{-2\pi i},\qquad
J_0(v)=\int_0^v\frac{1-e^{-t}}t\,dt,\qquad
c_0=\lim_{x\to+\infty}(J_0(x)-\log x),
$$
with logarithmic angle in $(0,2\pi)$. The limit exists by differentiation. In the right half-plane with principal log, $J_0(v)-\log v-c_0=\int_0^\infty e^{-v-t}/(v+t)\,dt$ by continuation. Hence for $|z|\ge1$ the step is $O(e^{-c r})$ on $[L-2h,L-h]$ and $1+O(e^{-c r})$ on $[R+h,R+2h]$ since there the log adds $2\pi i$. Throughout, $|T|=O((1+r)e^{\kappa r})$ by integrating $(1-e^{-t})/t=\int_0^1e^{-st}\,ds$.

Blend smoothly from 0 to $T$ and from $T$ to 1 on these two collars, extending by the appropriate constants. Use **one minus** this step at $m_1$ and the increasing step at $m_2$, joining by zero between the two transitions and by one across angle zero. Multiply by $\lambda z^p$. In these collar formulas we use $\vartheta$ in $[0,2\pi]$. The result equals the power on $|\arg z|\le4h$. The first transition ends at $\omega-d_0-2h$. The second starts at $2\pi-2d_0-14h>\chi+4h$, while the fold model ends at $6d_0+22h<\chi-4h$. Both models vanish around $\chi$. The power model has $\bar\partial$ bounded in the collars by $O(\lambda |z|^{p-1}e^{-cr})$ for $|z|\ge1$ and vanishing elsewhere away from zero.

### 2.3. Correction and accuracy

Add the two models and use a smooth radial cutoff from zero on $|z|\le1$ to one on $|z|\ge2$. Denote this sum after cutoff by $F$. Angular cutoff derivatives cost $O(1/|z|)$. The preceding estimates, first increasing $\gamma$ then $a_0$, give $|\bar\partial F|\le\eta(1+|z|)^{-4}$ for arbitrarily small fixed $\eta>0$. Define
$$
f(z)=F(z)-\frac1\pi\int_{\mathbb C}\frac{\bar\partial F(\xi)}{z-\xi}\,dA(\xi).
$$
Cauchy–Pompeiu applied with a local cutoff, the remaining tail being holomorphic, shows that $f$ is entire. The correction is $O(\eta/(1+|z|))$ by splitting at distance $|z|/2$ from $z$ for $|z|\ge2$ and at distance one otherwise. Local convergence and the uniform integrable tail give the asserted continuity in the phases. This proves the first two estimates of (2), taking $\lambda 2^p<\epsilon/2$. On the ray $\vartheta=\omega+2d_0$ the wave has modulus $e^{100r-\gamma}$, its global upper bound. All other contributions are $O(e^{4r})$ for large $r$. The two triangle inequalities give the stated maximum modulus. In particular the order is $\rho$ and $f$ is transcendental.

In the first sheet region in (2), $|\vartheta-\omega|\le d_0+o(1)$. Only the fold model is present. Here $\Re w_j>0$, $|w_j|\ge A^{3/8}/\sqrt{20}$ and $\Re(w_j^2)\ge-Y/A^{1/4}$. The error for the current summand is $O(e^{-a}+A^{-3/8}CB)$. Earlier indices have $r\ge4D_i$, $a_i^{11}\le a^{11/20}$ and contribute at most $e^{-a/2+2u_-}$ altogether by (3). Later indices have $r\le\sqrt{A_i}$ and contribute at most $e^{-a+u_-}$. Use $e^{2u_-}=O(1+|W|)$, the correction $O(e^{-a/\rho})$ and $P\le p a^{20}$.

In the other sheet region $u_-\ge a^{50}$ and $r\le2D+u_-$. Indices with $r\ge\sqrt{A_i}$ have $a_i\le2\log r$, and $(2\log r)^{11}=o(u_-)$ since $\log r\le b+\log(3+u_-)$ and $b\le a^2$. There are at most $2\log r$ such indices. Their sum and the small-disk tail are bounded by $e^{3u_-}$ together. A power contribution on the sheet requires $\vartheta\le\omega-d_0-2h$, so $u_-\ge r\sin(2\rho h)$ and this term is at most $e^{2u_-}$. The wave has modulus $e^{100u_--\gamma}$. This completes (2).

## 3. Correcting the angular error of the power block

A passage starts at a visit $z$ on the sheet. Let $v_0=f(z)$, $v_{\ell+1}=f(v_\ell)$ and $v_N=z'$ on the sheet. It is **central** if all these moduli exceed one and for $\ell<N$ the angles $\tau_\ell$ of $v_\ell$ are in
$$
I_p=((\chi-2\pi)/p,\ \chi/p).
$$
Use $\tau_N=\vartheta'$ on the sheet. Write $L_\ell=\log|v_\ell|-\gamma$. From (2), $L_{\ell+1}\le\max(0,pL_\ell)+1$, hence
$$
s'/\rho\le\gamma+P(\max(0,L_0)+1). \tag{4}
$$
When $\Re w\ge\gamma+20$ and $|\Im w|\le2h$, the principal log
$$
E(w)=\operatorname{Log}\frac{f(e^w)}{\lambda e^{pw}}
$$
satisfies $|E(w)|+|E'(w)|\le e^{-\Re w}$. Indeed on disks of radius $h$ the relative error is at most $\epsilon e^{(p-1)\gamma-p(\Re w-h)}$, and Cauchy's estimate applies. For $L_0\ge40$, induction gives $L_{\ell+1}\ge2L_\ell$ and the exact equations
$$
w_{\ell+1}=\gamma+p(w_\ell-\gamma)+E(w_\ell),\qquad
w_\ell=\gamma+L_\ell+i\tau_\ell.
$$
The possible output angles, both intermediate and final, stay a fixed distance inside $(\chi-2\pi,\chi)$. Since $p\tau_\ell$ lies in that interval, no multiple of $2\pi$ intervenes. In particular
$$
\left|(s'/\rho-\gamma)/P-L_0\right|\le 2e^{-\gamma-L_0}. \tag{5}
$$

For any stage define $F_N(\xi+iT/P)=w_0-\gamma$ by solving backwards from $w_N=\gamma+P\xi+iT$, for $\xi\ge30$, $|T|\le8$. Here the equations alone specify the logarithms. For each inversion the disk of radius $1/(10p)$ about $\gamma+(w_{\ell+1}-\gamma)/p$ contains one simple root by Rouché's theorem. The cumulative errors of affine inversion are at most $\sum_{n\ge1}(10p^n)^{-1}<1$, so all input disks have real part at least $\gamma+p^\ell \xi-1$ and imaginary part bounded by $9/p<2h$. Uniqueness in the disks gives holomorphic dependence in a neighborhood, and any central passage as above gives these same roots. Conversely, for a target angle on the sheet these backward roots are central, by the fixed angular margins and the small errors. Summing the errors and differentiating the inversions gives, for $w=\xi+iT/P$,
$$
|F_N(w)-w|+|F_N'(w)-1|\le 20e^{-\gamma-\xi}. \tag{6}
$$
Indeed the derivative is $\prod_{\ell<N}(1+E'(w_\ell)/p)^{-1}$ and the sum of $e^{-p^\ell \xi}$ is at most $2e^{-\xi}$.

For $L\ge40$ and $|T|\le8$ solve $\Re F_N(\xi+iT/P)=L$ uniquely for $\xi$ and let $\beta_N(L,T)$ be the resulting imaginary part. Put $\beta_N(L)=\beta_N(L,\omega)$. Monotonicity and (6) give
$$
|\beta_N(L)-\omega/P|+|\partial_L \beta_N(L)|\le 100e^{-\gamma-L},\qquad
0.99<P\partial_T \beta_N(L,T)<1.01. \tag{7}
$$
For the last derivative use $|F_N'|^2/\Re F_N'$ after multiplying by $P$. Extend $\beta_N$ constantly below 40. Consequently on any central passage with $L_0\ge40$,
$$
\tau_0-\beta_N(L_0)=c\,\frac{\alpha'-\pi/2}{\rho P},\qquad 0.99<c<1.01. \tag{8}
$$

**Simultaneous choice of phases.** Put $L_*=100+\log 2$. We require
$$
\phi_j=\beta_{N_j}(L_*) \quad\text{for all }j. \tag{9}
$$
Each right hand side depends on the whole family through $f$. It belongs to $[-h,h]$ by (7) and depends continuously on the sequence by §2, simple root selection and strict monotonicity in $\xi$. Freeze phases after index $n$ at zero and apply Brouwer's fixed point theorem on $[-h,h]^{n+1}$ to the first $n+1$ coordinates. A coordinatewise convergent diagonal subsequence as $n\to\infty$ solves every equation by continuity. Fix such a solution. This is where the loss of real symmetry is handled.

### 3.1. Lifting an angular change through the fold

The change of angle below is used to mark regions in the plane. It never alters the entire function. At each stage let $H_0(0)=0$ and
$$
H_0(w)=w\exp\!\big(i[\phi_j-\beta_N(100+\log|w|)]\big),\qquad w\ne0.
$$
This radius-preserving homeomorphism and its inverse are 2-Lipschitz. In polar orthonormal coordinates the differential, up to rotation, is a shear of size at most $100e^{-\gamma-40}$, and the formula is a rotation near zero. Integrate along segments, splitting at the cutoff circle if necessary. By (9) the entire circle of radius 2 is fixed.

There is an orientation-preserving homeomorphism $\mathcal L\colon \mathbb C\to\mathbb C$, depending on the stage, such that
$$
J(\mathcal L(q))=H_0(J(q)),\qquad |\mathcal L(q)-q|<10^{-3}. \tag{10}
$$
The estimates are uniform in the phases, so before selecting a fixed point we may increase $\gamma$ and $a_0$ in the uniform construction. To see (10), multiply the change of angle by a parameter from 0 to 1. Off $J^{-1}(\{-2,2\})=i\pi\mathbb Z$ lift this isotopy starting at the identity. This is ordinary covering path lifting since $J$ factors as exponentiation followed by $w\mapsto w+1/w$ on $\mathbb C^*$. The reverse paths supply the inverse. At each omitted point a local square coordinate for $J$ extends the lifts continuously by fixing that point. Indeed a sufficiently small target disk about the branch value lifts locally into disjoint small neighborhoods, and the whole motion of a nearby target stays in the disk by the uniform Lipschitz bound. The lift commutes with translation by $2\pi i$ by uniqueness.

For the uniform displacement, on bounded real strips use periodicity and compactness. Off the critical points use local inverse charts, and near them use the small neighborhoods just described. For large $|\Re q|$, one exponential dominates. On each disk of radius $10^{-3}$ about such a $q$, a log of $J$ has derivative within $1/10$ of $1$ or $-1$. The change of the log is uniformly arbitrarily small by (7) and (9), so the lifted path remains inside by the lower distance bound on the boundary. This proves (10). Use the corrected coordinates
$$
X+iV=\mathcal L(q).
$$
In particular if $J(q)\ne0$, the corrected argument of the model value, $\arg G-\beta_N(\log|G|-\gamma)$, is exactly $\arg J(X+iV)$ modulo $2\pi$. Where $|u|$ is large, (7) and $J'/J=\tanh q$ also give
$$
\|D\mathcal L-I\|=O(e^{-2|u|}+e^{-\gamma-100-|u|}). \tag{11}
$$
Differentiate the lifted log identity using the real differential of the angular change and $\tanh(\mathcal L(q))=\operatorname{sgn}(u)+O(e^{-2|u|})$. All differentiations here occur above the cutoff.

## 4. The barriers

### 4.1. Bands on the sheet

Fix one label. In $y\ge0$, $0<\arg U<\pi$ and the sign of
$$
g_\theta=(x+A)(D-x)-(y+H)^2-(D+A)(y+H)\cot\theta
$$
is the sign of $\theta-\arg U$. For $\theta=\theta_m\pm d$ these two zero curves are the sides. At $y=0$ the roots are
$$
-A+H\cot\theta+O(A^2/D),\qquad D-H\cot\theta+O(A^2/D).
$$
The middle set in the cap is $V=0$. It has one endpoint between the two side roots on each end of the cap. To verify this, on the intervals between the side roots at $y=0$ one has $|u|=k(b-a)+O(1)$, $|dq/dx|=O(1/A)$ and $|dv/dx|\ge c/A$, with constant sign on each interval. Indeed differentiate $k(\log(x+A+iH)-\log(D-x-iH))$ there. By (10)–(11) $V$ has the same strict monotonicity with opposite signs at the two ends of each interval. The zero set in the cap is a single arc between the roots. In the $q$-plane it is the portion of the simple proper line $\mathcal L^{-1}(\mathbb R)$ in the cap. This line stays in $|v|<0.001$, meets the cap at $q=0$, and lies below $y=0$ for $|u|$ sufficiently large by the inverse formula for $\zeta$. It crosses $y=0$ only at the two roots just found. The three roots on each end are separated by at least $c_1 A$ using (10) and the derivative bound for $v$. Here and below constants can depend on the fixed angular parameters.

For each of the six roots choose a new abscissa within distance one such that
$$
e^{100ix}=-1\quad\text{on the sides},\qquad e^{100ix}=e^{i\omega/P}\quad\text{in the middle}.
$$
Interpolate each root linearly to this value as $y$ decreases from zero to $-1$, and keep it fixed below that. This extends the three curves down both ends. Extend each side function $g_\theta$ for $y<0$ by $(x-X_L(y))(X_R(y)-x)$ for its two interpolated roots. The extensions are continuous. With signs $-,+$ denoting the two angles, let
$$
\mathcal B_m=\{g_-<0<g_+\}.
$$
Above the real axis this is $|v|<\pi$ in the cap. Below it there are two strips, in $-A<x<-A/2$ and $D-A/2<x<D$. The closure misses the slit and zero since $g_->0$ there. Removing the middle curve separates the band by sign. Use $\mathcal B_m^+$ for $V>0$ in the cap, continued below on the part between the middle and the $+$ side. This sign is locally constant off the middle and agrees at $y=0$ by the monotonicity just proved. We identify these bands with their lifts when discussing visits.

Here are the size and angle facts used below.

**Cap bounds.** On a cap $A/10\le r\le3D$. For $r<A/10$, $(x+A)(D-x)>0.89AD$ whereas $(y+H)^2+(D+A)(y+H)\cot(\arg U)<0.4AD$, since $3\pi/32\le\arg U\le9\pi/32$. This contradicts the defining identity. The upper bound follows from $\Re U>0$. If $r\ge e^6 A$ then $\alpha\le9\pi/32+0.02$ since the unshifted term $(D+A)U/(1+U)$ has angle between 0 and $\arg U$ and the shift has size less than $2A$.

**Chart bounds.** When $-b+5a/4-0.01\le u/k\le0.01$ and $|v|\le\pi$, the lift is defined, $y>0$, $|s-b-u/k|\le2$ and $0<\alpha\le9\pi/32+0.02$. Before the shift, the modulus is between $De^{u/k}/3$ and $2De^{u/k}$. The imaginary part is at least $De^{u/k}/20$ by the inverse formula and hence dominates $2A$. Conversely, in a cap at $2A\le r\le D/2$, $|u/k-(s-b)|\le3$ by the two distances defining $U$.

**Two consequences.** In particular
$$
\begin{aligned}
\zeta\in\mathcal B_m,\ s\ge a+6 &\ \Longrightarrow\ |\alpha-\pi/2|>1/2,\\
\zeta\in\mathcal B_m^+,\ 2a+10\le s\le b-110,\ \alpha\le\pi/2+0.1
&\ \Longrightarrow\ y>0,\quad -b+2a<X/k<-100 .
\end{aligned} \tag{12}
$$
For the second implication the left lower strip has $\alpha\ge\pi$ and the right lower strip has $s>b-1$, including their ends at zero height. Then apply the chart bounds and (10).

### 4.2. What happens on the three curves

On either side $f$ is outside the sector of angles $I_p$. On the middle curve,
$$
L_0\ge 99,\qquad \arg f-\beta_N(L_0)=O(P^{-2})\pmod{2\pi}. \tag{13}
$$
Indeed on the cap sides $G=-Ce^{i\phi_j}B$, and in the middle $J(X)=2\cosh X\ge2$, with exact corrected argument zero by (10). Also $|J(X)|\ge e^{-0.001} B$ there. For $y\ge Y$ the wave is negligible. For $-1\le y\le Y$ on the curves, $B\ge A$ for large stages. For nonnegative $y$ use
$$
|\zeta+A+iH|\,|D-\zeta-iH|\sin(\arg U)=(D+A)(y+H).
$$
The larger factor is at least $D/2$, so the smaller is $O(A)$ and $B\ge A$ by the bound on $b/a$. The same estimates hold at the nearby interpolated roots. Hence $|W|\le e^{100}$ is absorbed into the relative error there.

Throughout $-Y\le y<0$ each root moves in the plane by at most $Y+1$ from its endpoint. Both distances in $U$ are at least $H/2$, so its logarithm changes by $O(Y/A)=o(P^{-2})$. On this portion $B\ge A$ and (7) makes the middle model direction $\omega/P+O(P^{-2})$. Below $-1$ the wave has exactly the chosen direction on each curve. It therefore reinforces the middle model, and on the sides both terms point within $2h$ of the negative ray. Their sum has magnitude comparable to the sum of magnitudes. For $y\le-Y$ use just the last estimate of (2) and (7). These facts, (2) and the Lipschitz bound in (7) prove the assertions. In particular (5), (8) and (13) force $s'\ge a'+6$ and $|\alpha'-\pi/2|<0.01$ for a central passage from the middle, precluding either next band by (12).

### 4.3. Rectangles

At a visit with a specified label take the compact set $K_j$ in the corrected coordinates given by
$$
-k(b-5a/4)\le X\le0,\qquad 0\le V\le2\pi/3.
$$
Let $\mathcal V_j$ denote its open subregion $-b+2a<X/k<-100$, $0<V<2\pi/3$. By (10) and the chart bounds of §4.1 these are well-defined lifted sets inside the band. The chart $Z_{j,m}$ is holomorphic and injective on a neighborhood of the corresponding physical $q$-region, by the explicit inverse and the angular width. In $K_j$ the wave is negligible and
$$
f(Z_{j,m}(q))/C=e^{i\phi_j}J(q)+O(P^{-2} B). \tag{14}
$$
This holds also on small fixed disks about its points, by the same bounds with slightly enlarged margins.

For any cap point with $-b+5a/4\le X/k\le-100$, $0<V$ and a central passage, one has
$$
V<2\pi/3,\qquad |L_0-(100-X)|<1,\qquad \alpha'\le\pi/2+0.1. \tag{15}
$$
Indeed the estimates giving (14) hold up to $|v|=\pi$ in this real range. The negative exponential dominates, so the small central angle, $|\phi_j|\le h$ and $|v|\le\pi$ imply $|v|<0.1$. By (10), $V<2\pi/3$. The corrected model has modulus $|J(X+iV)|=e^{-X}|1+e^{2X+2iV}|$, and its imaginary part is $2\sinh X\sin V<0$. Its real part is positive. Thus $\tau_0-\beta_N(L_0)\le O(P^{-2})$ by (7) and (14). Apply (8).

It follows that a point of $\mathcal V_j$ whose central passage ends in the prescribed next positive band $\mathcal B_{m'}^+$ satisfies
$$
2a'+10<s'<b'-110,\qquad -b'+2a'<X'/k<-100,\qquad V'>0. \tag{16}
$$
The lower bound uses $L_0\ge99+100k$, and the upper uses $L_0\le101+k(b-2a)$, leaving slack $ka/2-1$ in (1) before the small errors from (5) and $\gamma/P$. Apply (12). If another central passage follows, (15) also gives $V'<2\pi/3$, hence membership in $\mathcal V_{j+1}$.

## 5. A unique pullback of every point in the next rectangle

For any successive pair of labels and every $z'\in K_{j+1}$, there is exactly one $z\in K_j$ making a central passage to $z'$. It is in the interior and depends continuously on $z'$.

Indeed $s'\ge 5a'/4-3$ and $s'\le b'+3$. The backward construction in §3 gives the central input $v_0^*=e^{w_0^*}$ with
$$
60<L^*=\Re w_0^*-\gamma\le 101+k(b-3a/2).
$$
The bounds follow by (6) since $(s'/\rho-\gamma)/P$ is between $62.5-o(1)$ and $100+k(b-3a/2)+o(1)$. Any central passage to this target must have $L_0>40$ by (4) and hence this same input. Put $w_*=H_0(e^{-i\phi_j}v_0^*/C)$. By (8) and $0<\alpha'\le9\pi/32+0.02$,
$$
e^{-40}<|w_*|\le e^{1+k(b-3a/2)},\qquad
-2/(\rho P)<\arg w_*<-0.5/(\rho P). \tag{17}
$$

The equation $J(X+iV)=w_*$ has exactly one solution in the corrected rectangle, in its interior. In fact $J$ takes $X<0$, $0<V<\pi$ bijectively onto the lower half-plane. The two roots of $\xi+1/\xi=w_*$ are reciprocal with one inside the unit circle, and this one has positive imaginary part. Its logarithm gives the solution. Positive real part of $w_*$ gives $V<\pi/2$. At or to the left of the left edge $|J|\ge e^{k(b-5a/4)}-1$, too large. By (10) this proves the same count for $G=v_0^*$ in the physical rectangle. The root is simple since the critical values in corrected coordinates are real.

We check the margin before perturbing the equation. On the corrected boundary,
$$
|J(X+iV)-w_*|\ \ge\ c\,P^{-1}(e^X+e^{-X})
$$
for a fixed $c>0$. On the left edge this follows from the exponential gap. On the upper edge the real parts have opposite signs and $|\Re J|=(e^X+e^{-X})/2$. On the bottom and right edges $J$ is real. There the imaginary part of $w_*$ suffices when $|w_*|\ge (e^X+e^{-X})/4$, and on the bottom the complementary case follows by magnitudes. On the right $X=0$, so (17) also handles arbitrarily small model values with a fixed constant. The Lipschitz bound on $H_0$ and (10) transfer the margin to $|G-v_0^*|/C$ in units of $P^{-1}B$. Thus (14) and Rouché's theorem on the physical Jordan region give one simple root for $f(Z_{j,m}(q))=v_0^*$ and none on its boundary. Equivalently use homotopy of the boundary values and the argument principle. Compactness and uniqueness give continuity. Notice in particular that **two consecutive rectangle visits in a central passage force the first visit to be interior**.

## 6. The entire trapped set for a code

Fix a code and use its successive labels. Put $T_0=0$, $T_{j+1}=T_j+1+N_j$. Let $A_\sigma$ be the points with visits $z_j=f^{T_j}(z)$ in every $K_j$ and all intervening passages central. The finite sets of constraints through visit $n$ give compact nonempty nested sets by §5, being continuous pullbacks of the final compact rectangle by the specified unique branches. In particular the strict angular constraints cause no loss of compactness. This proves compactness and nonemptiness of $A_\sigma$. Write $q_j$ for its physical coordinates and put
$$
r_j^*=-\Re q_j,\qquad x_j=r_j^*/(k b_j),\qquad
L_j^*=\log |f(z_j)|-\gamma .
$$
Here $r_j^*$ is a signed logarithmic coordinate, distinct from $r=|\zeta|$. In the next estimates use $r^*,(r^*)'$ at successive visits. By §5, $L_j^*>60$. Uniformly on these trapped sets,
$$
\begin{aligned}
L_j^*&=100+r_j^*+O(1),\\
(r^*)'&=k b'-k\rho P L_j^*+O(1)+O(Pe^{-\gamma-L_j^*}),\\
|x_{j+1}+x_j-1|&\le C_1 a_j/b_j .
\end{aligned} \tag{18}
$$
In the first line, for $r^*\ge1$ the error is $O(e^{-2r^*}+P^{-2})$ by (14). For $r^*<1$ use $r^*\ge-0.001$, the lower bound on $L_j^*$ and (14). In the second line use $s'=b'-(r^*)'/k+O(1)$ from §4.1 and (5), absorbing fixed $\gamma$ into the constant. Substitution of (1) gives the last line.

The numbers $x_j$ for even $j$ and $1-x_j$ for odd $j$ therefore converge uniformly to a continuous parameter $t\in[0,1]$ on $A_\sigma$. The range follows from (10) and the rectangle bounds as $j\to\infty$. The error at stage $j$ is $O(a_j/b_j)$ since the ratios decrease at least geometrically. These estimates are uniform in the code.

**Surjectivity.** For any desired $t\in[0,1]$, prescribe at even terminal stages $n$ a corrected coordinate with $X=-k(b_n-5a_n/4)t$, $V=\pi/4$. Pull back and take a convergent subsequence at stage zero. Compactness of every fixed finite constraint set puts the limit in $A_\sigma$. The terminal normalized value differs from $t$ by $O(a_n/b_n)$. Telescoping (18) back to any fixed stage $j$ bounds the difference there by $O(a_j/b_j)$, so the limit has the desired parameter.

**Interior escape.** For $0<t<1$, at all late visits both $r_j^*$ and $k b_j-r_j^*$ exceed $c_t b_j$ with $c_t>0$. Hence $L_j^*\to\infty$. At visits $s_j\ge5a_j/4-3$ and within each block the excess logarithms at least double. This proves escape at all times.

**Endpoint behavior.** For $t=0$ or 1, along one parity we have $r_j^*=O(a_j)$ and $r_{j+1}^*=k b_{j+1}+O(a_{j+1})$. Along this parity
$$
L_j^*+\delta_j=75+O(1/P),\qquad \delta_j=(s'/\rho-\gamma)/P-L_j^*. \tag{19}
$$
Indeed by (5) $|\delta_j|\le2e^{-\gamma-L_j^*}$. More precisely $(r^*)'=k b'-k\rho P(L_j^*+\delta_j)+O(1)$ by the chart estimate. At the next stage $L_{j+1}^*+\delta_{j+1}=100+r_{j+1}^*+o(1)$ since $r_{j+1}^*$ is large. Thus (1) gives
$$
\begin{aligned}
r_{j+2}^*&=k\rho P'\big(k b'-3ka'/2-r_{j+1}^*\big)+O(P'),\\
&=k^2\rho^2 P'P\big(L_j^*+\delta_j-75\big)+O(P').
\end{aligned}
$$
Here $75$ comes from $3a'/2=75\rho P$. Since $r_{j+2}^*=O(a_{j+2})=O(P')$, we obtain $L_j^*+\delta_j=75+O(1/P)$. The first inverse step error at bounded $L_j^*$ need not tend to zero. In particular we have the bound
$$
|L_j^*-75|\le 2e^{-\gamma-60}+O(1/P). \tag{20}
$$
This suffices to bound $|f(z_j)|$ along this parity, while the visits themselves go to infinity. Moreover for large such $j$,
$$
|q_j-i\pi/2|<10^{-6}. \tag{21}
$$
Indeed (14) and (20) first give $r^*<1$ by dominance for $r^*\ge1$, then $|J(q_j)|\le e^{-23}$. Use $|J(u+iv)|^2=4(\sinh^2 u+\cos^2 v)$ and $-0.001\le v\le2\pi/3+0.001$.

## 7. Uniqueness, including both ends

Compare two trapped points of the same code and parameter. Write $\Delta$ for the difference between their corresponding quantities. At each stage $w_N=\log|z'|+i\vartheta'$ with the sheet angle. The inverse relation (6) along the segment of normalized targets, where $\xi\ge60$, gives
$$
|\Delta w_0|\le P^{-1}\big(1+20e^{-\gamma-\xi_{\min}}\big)|\Delta w_N|, \tag{22}
$$
where $\xi_{\min}$ is the smaller of the two values of $(s'/\rho-\gamma)/P$.

There are two elementary comparison estimates in the physical charts.

**Next chart.** On a line segment of next coordinates with $-b'+5a'/4-0.01\le \Re q'/k\le0.01$ and $|\Im q'|\le\pi$, the lifted log derivative is
$$
\frac{dw_N}{dq'}=\frac{(D'+A')U'}{k\rho(1+U')^2\zeta'}.
$$
Here $U'$ is the next Möbius coordinate. Its fraction after removing $1/(k\rho)$ is bounded by 4 by §4.1, since the shift divided by $D'|U'|$ is $O(e^{-a'/4})$ and $\Re U'>0$. If $-\Re q'\ge c b'$ on the segment, that fraction is $1+O(e^{-c' b'}+e^{-a'/4})$ for some $c'>0$.

**Current chart.** For two actual inputs with $r^*\ge c b$ ($c>0$ fixed), centrality and (14) give $|v|<0.1$ at both endpoints. On the segment between them and on a small fixed neighborhood,
$$
f(Z_{j,m}(q))=Ce^{i\phi_j-q}(1+O(P^{-2}+e^{-2cb})).
$$
The error is holomorphic with derivative of the same order by Cauchy's estimate, using a fixed enlargement and adjusting the constant. The logarithm $\log C+i\phi_j-q$ plus the small log correction agrees with the chosen $w_0$ at both ends since the angles are small. Integration along the segment gives
$$
|\Delta q|\le(1+O(P^{-2}+e^{-2cb}))|\Delta w_0|. \tag{23}
$$

For $0<t<1$ the hypotheses of both refined estimates hold at every sufficiently large stage. Also $\xi_{\min}\ge c_t' b$ by (18) and (5). Consequently
$$
\frac{|\Delta q_j|}{b_j}
\le (1+\eta_j)\frac{|\Delta q_{j+1}|}{b_{j+1}},\qquad
\eta_j\ge0,\quad \sum_j\eta_j<\infty.
$$
Indeed $b'/(k\rho P b)=1-3a/(2b)+100/(kb)$ and all remaining error terms are summable. At large terminal indices the normalized difference tends to zero by equality of parameters and boundedness of the imaginary coordinates. The product of the factors stays bounded. Hence the two orbits agree at every sufficiently late visit, and §5 pulls equality back to time zero.

For $t=0,1$ one parity satisfies (21) and the other satisfies $r^*\ge k b/2$ at late visits. In the first case on $|q-i\pi/2|\le10^{-6}$ the derivative of $e^{-i\phi_j} f(Z_{j,m}(q))/C$ differs from $2i$ by less than $1/2$, by (14), Cauchy's estimate on a fixed larger disk and $J'=2\sinh$. Integration gives $|\Delta q|\le|\Delta e^{w_0}|/C\le|\Delta w_0|$ by (20), using the segment between the two logs. In the other case (23) applies. Thus (22) and the coarse chart bound give $|\Delta q_j|\le C_2|\Delta q_{j+1}|/P_j$ eventually with a fixed $C_2$. At infinitely many terminal visits both inputs satisfy (21), so the terminal differences are bounded. Taking the product again gives equality, including all early visits.

The union of the trapped sets is compact. More explicitly, the pairs $(\sigma,z)$ satisfying the finite constraints through any fixed visit form a closed subset of the product of the code space with the two initial compact rectangles, by §5 and finite dependence on the code. Intersect these sets. Projection to $z$ is injective because the first differing labels require disjoint angular caps. The uniform convergence in §6 gives a continuous map $(\sigma,z)\mapsto(\sigma,t)$. By surjectivity and uniqueness this is a homeomorphism onto the product by compactness. Its inverse followed by projection to $z$ is the asserted embedding. We have proved
$$
A_\sigma\cap I(f)=\Psi(\{\sigma\}\times(0,1)).
$$

## 8. No other points in the connected component

Fix any interior parameter on an arc and call its component in the full escaping set $Q$. Every forward image of $Q$ is connected, consists of escaping points and avoids the closed unit disk.

First, at each intermediate time $T_j+1+\ell$ for $0\le\ell<N_j$ the entire image lies in the sector $I_p$. On either boundary ray outside the unit disk, (2) places the next value within $\epsilon$ of the ray of angle $\chi$. If its modulus exceeds 1 then its angular distance to $\chi$ is at most $\arcsin\epsilon<4h$, precluding escape by (2). The reference point starts in the sector at that time. Connectedness proves the assertion.

At every visit $T_j$ the image therefore avoids both sides of its designated band, since §4.2 would put the first intermediate angle outside $I_p$. The lift of the band is open, and its only possible finite boundary points lie on the sides. Indeed a finite approach to a sheet edge or the origin would send $\zeta$ to the slit or zero, excluded from the closure in §4.1. The reference visit lies inside the band, so all visits of $Q$ lie in the designated bands. All passages are now central. By (13) and (12) they avoid the middle, since the next visit is also in its band. The middle sign is positive by the reference point and §5, so all visits lie in the positive bands.

Let $Q_*$ be the subset of $Q$ having all visits in their $K_j$. It is relatively closed, nonempty and relatively open. To see openness, for a point of $Q_*$ the interior parameter gives $z_j\in \mathcal V_j$ for all sufficiently late $j$ by §6, (10), (15) and §5. Every earlier visit is interior to its rectangle by §5. By continuity a relative neighborhood satisfies this finite list of earlier conditions and the selected $\mathcal V_j$ condition. Equation (16) and the following passage at each step keep all later visits in the corresponding $\mathcal V_i$. Thus $Q=Q_*$ by connectedness. It is contained in $A_\sigma\cap I(f)$, and that open arc is connected and contains the chosen point. Equality follows. This argument requires no uniform escape on $Q$.

Finally suppose a compact connected set $E$ in the sphere consists of infinity and escaping points and contains this point $z$. The component in $E\setminus\{\infty\}$ through $z$ would be bounded by the result just proved. Take a closed disk with this component in its interior. In the compact metric space $K$ obtained by intersecting $E$ with the disk, the component of $z$ is still that component. It has a relatively clopen neighborhood in $K$ missing the boundary circle. Indeed the classes of $z$ under finite chains of steps smaller than $1/n$ in $K$ are clopen and decreasing, and their intersection is its component. The intersection is connected because a separation into two compact sets of positive distance would put every sufficiently late class inside disjoint neighborhoods a positive distance apart, contradicting the chain property. Compactness then gives a class missing the circle. This class is clopen also in $E$ and misses infinity, a contradiction. Thus even this spherical continuum version fails through the displayed escaping points.

The construction imposes no boundedness condition on the inverse singular values. In fact their set is unbounded by [Rottenfußer, Rückert, Rempe and Schleicher, Theorem 1.2](https://arxiv.org/pdf/0704.3213v2), since the order is finite and the escaping-curve conclusion fails. No assertion is made for $\rho\le2$.
