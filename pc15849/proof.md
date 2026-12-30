# A single excluded cotangent fibre for the free Hamiltonian

## 1. Result

Write $X=\mathbb T^d\times\mathbb R^d$, with $\mathbb T^d=\mathbb R^d/\mathbb Z^d$ and the product flat distance. All derivative bounds include **both** variables. Let $\omega$ be continuous and nondecreasing on $[0,1]$, positive away from zero, with

$$
\omega(0)=0,\qquad \lim_{t\downarrow0}\frac{\omega(t)}t=+\infty.
$$

Use the sum of the uniform norms through order $d$ plus the supremum of $\|D^d f(z)-D^d f(z')\|/\omega(t)$ for $0<t=\operatorname{dist}(z,z')\le1$ as the $C^{d,\omega}$ norm.

**Theorem.** For every $d\ge2$, every such $\omega$ and every $\varepsilon>0$, there is a real-valued autonomous $f$ with an entire, angle-periodic extension to the complexified variables such that

$$
\|f\|_{C^{d,\omega}(X)}<\varepsilon,\qquad
H(x,p)=\tfrac12 |p|^2+f(x,p),\qquad H_{pp}\ge\tfrac12 I .
$$

For **every** $p_0\in\mathbb R^d$ the orbit through $(0,p_0)$ has a finite segment with negative second variation of the Lagrangian action in a fixed-endpoint direction. In particular $H$ has no invariant $C^1$ Lagrangian graph. The perturbation can be taken even in $x$ and even in $p$. If only smoothness is required, it can instead be supported in a fixed small angular ball times $\mathbb R^d$.

The same construction can additionally make the global $W^{2d-\sigma,1}(X)$ norm arbitrarily small for any fixed $0<\sigma<1$ (Section 8). Only real norms are controlled. Section 9 also rules out boundedness of these examples on any fixed full complex strip, by Cauchy estimates.

Taking $\omega(t)=t^\beta$, $0<\beta<1$, gives the full range $1\le r<d+1$ of uniform $C^r$ smallness by elementary embeddings. For instance, in dimension two, $\omega(t)=t\log(e/t)$ gives arbitrarily small log-Lipschitz seminorm of the second derivatives. The result does not reach the uniform $C^{d+1}$ endpoint or determine the supremum in PC-15849.

## 2. The variational test

Here is the action obstruction in the form used below. It belongs to the classical variational approach to converse KAM theory (see MacKay, cited in the README). For a bounded smooth $f$ with $H_{pp}\ge I/2$ let $\mathcal L$ be the fibrewise Legendre transform of $H$. It is globally defined by strict convexity and superlinearity. Along a trajectory write $v_{\rm orb}=H_p$. Differentiating this identity gives $\delta p=H_{pp}^{-1}(\dot\xi-H_{px}\xi)$ for a variation $\xi$ of the path. Since $\mathcal L_v=p$ and $\mathcal L_x=-H_x$, the second variation is

$$
Q(\xi)=\int \left[
(\dot\xi-f_{px}\xi)^T H_{pp}^{-1}(\dot\xi-f_{px}\xi)
-\xi^T f_{xx}\xi \right]\,dt .
$$

For the standard basis $e_j$ and a scalar piecewise linear test function $\phi$ vanishing at the endpoints this gives

$$
\sum_{j=1}^d Q(\phi e_j)
\le \int \left(4d|\dot\phi|^2-\phi^2\,\mathcal B_f\right)\,dt,
\qquad
\mathcal B_f=\Delta_x f-4\|f_{px}\|_F^2 . \tag{1}
$$

Here $F$ as a norm subscript denotes the Frobenius norm. The estimate uses $H_{pp}^{-1}\le 2I$ and $|a-b|^2\le 2|a|^2+2|b|^2$. One can also smooth the test function in $H^1_0$ on the finite interval.

If the graph $p=u(x)$ is invariant and Lagrangian of class $C^1$, the vector field is tangent to it, and the symplectic form vanishes on pairs of its tangent vectors. Thus $H(x,u(x))=E$ is constant. The one-form $u\cdot dx$ is closed, so its lift is exact. On the cover,

$$
\mathcal L(x,v)\ge u(x)\cdot v-E
$$

with equality along the graph trajectories. The integrated right side is fixed by the lifted endpoints and duration. Consequently each graph trajectory minimizes on every finite interval and has $Q\ge0$. A negative sum in (1) on the orbit from $(0,u(0))$ suffices for a contradiction.

## 3. Profile and length scales

Fix $\tau=1/64$, $N=16d^2$ and put $P=(1+|p|^2)^{1/2}$. Let $g(P)>0$ be smooth, with derivatives through order $2d$ bounded by fixed constants and with

$$
g(P)\le \eta e^{-P},\qquad P\ge1 .
$$

We may impose any further positive upper bounds on individual unit $P$-intervals. Indeed, use a smooth nonnegative partition of unity by translates of one compactly supported function with bounded overlap, multiplying each translate by a positive constant at most the smallest required bound on its support. The derivative bounds are then independent of the prescribed upper bounds for $\eta\le1$. Below $C,c$ denote positive constants independent of the free large parameter $K\ge1$ and the choice of such a small profile. Constants can change between estimates.

Define

$$
a=g(P)^N,\quad v=\tau p/P,\quad
A=KP^2a,\qquad M=KP^2a^2,\qquad M=Aa.
$$

Our short segment is $S_p=\{sv:-1\le s\le1\}$ in the angle torus. Define its radius $\delta=\delta(p)>0$ by

$$
\delta^{d-1} b=a,\qquad b=(\delta^2+|v|^2)^{1/2}. \tag{2}
$$

The left side increases strictly from zero to infinity. Smoothness follows by implicit differentiation, including at $p=0$, where $\delta=a^{1/d}$. For $\eta$ small we have

$$
\delta\le b\le1,\qquad a^{1/(d-1)}\le\delta\le a^{1/d}.
$$

In particular $P\le g^{-1}$ and $\ell=1+|\log\delta|\le C(1+|\log g|)$. The useful derivative bounds for $1\le j\le 2d$ are

$$
|D_p^j M|\le C_j M g^{-j},\quad
|D_p^j v|\le C_j/P,\quad
|D_p^j\delta|\le C_j\delta^{1-j},\qquad |D_p\delta|\le C/P . \tag{3}
$$

For the first two estimates use the product rule and bounded positive-order derivatives of $P$. For the third, at fixed $p$ write $\delta_0=\delta(p)$ and substitute $p+\delta_0 y$ and $\delta_0 w(y)$ in (2), dividing by $a(p)$. The equation becomes

$$
w^{d-1}\sqrt{(\delta_0/b(p))^2 w^2+|v(p+\delta_0 y)/b(p)|^2}
=\frac{a(p+\delta_0 y)}{a(p)} .
$$

In expressions with argument $p$, $a(p)$ denotes $g(P(p))^N$. At $y=0,w=1$ the radicand equals one and the derivative of the left side in $w$ is at least $d-1$. The partial derivatives of the data at this point are bounded through order $2d$ since $\delta_0/b(p)\le1$ and $\delta_0/g\le1$. Successive implicit differentiation proves the third estimate. Finally logarithmic differentiation of (2) yields $|D_p\delta|\le C\delta(g^{-1}+1/(Pb))\le C/P$.

## 4. A regularized potential averaged along the segment

Let $\chi$ be a smooth radial cutoff equal to one for $|y|\le1/16$ and zero for $|y|\ge1/8$, with values in $[0,1]$. Define the following function in this coordinate ball and extend by zero and periodicity.

$$
W_\delta(y)=\chi(y)
\begin{cases}
\tfrac12\log(\delta^2+|y|^2),&d=2,\\
-\dfrac{(\delta^2+|y|^2)^{(2-d)/2}}{d-2},&d>2 .
\end{cases}
$$

Define the segment integral and the smooth perturbation by

$$
G(x,p)=\int_{-1}^1 W_{\delta(p)}(x-sv(p))\,ds,\qquad F(x,p)=M(p)G(x,p). \tag{4}
$$

This is one function on phase space. The integration variable is internal to the formula. There is no time dependence or frequency selection. For $|y|\le1/16$ the gradient of the uncut kernel is $y(\delta^2+|y|^2)^{-d/2}$, giving

$$
\Delta W_\delta(y)=\frac{d\delta^2}{(\delta^2+|y|^2)^{d/2+1}} . \tag{5}
$$

On the cutoff annulus all errors are bounded independently of $\delta$. The negative background in $\Delta_x F$ is therefore bounded in magnitude by $CM$.

Write $D=\operatorname{dist}(x,S_p)$ (a scalar when used without a differentiated function) and $\rho_s=\delta+\operatorname{dist}(x,sv)$. For $m>1$,

$$
\int_{-1}^1\rho_s^{-m}\,ds\le C_m(\delta+D)^{1-m}/b,\qquad
\int_{-1}^1\rho_s^{-1}\,ds\le C\ell/b. \tag{6}
$$

If $|v|\le\delta$, use the interval length. Otherwise the set of $s$ at distance at most $r$ has length at most $C r/|v|$ by projection onto the segment line in the covering space. Only a bounded number of lattice translates are needed for bounded $r$. Summing dyadic shells starting at $\delta+D$ proves (6).

For each fixed $L\ge1$ and $D\le L\delta$, choose a closest parameter and an adjacent subinterval of length $\delta/b\le1$ on one side of it. On this subinterval the distance is at most $(L+1)\delta$. Taking $\eta$ sufficiently small depending on $L$ puts it inside the uncut ball. Equations (2) and (5) imply

$$
\Delta_x F\ge c_L M\delta^{-d}\delta/b-CM=c_L A-CM. \tag{7}
$$

One may take $c_L=d(1+(L+1)^2)^{-d/2-1}$. On $D\le\delta$ we can always apply this estimate with $L=1$, independently of $K$.

## 5. Uniform and mixed derivative estimates

For $\rho=\delta+\operatorname{dist}(y,0)$, direct differentiation gives

$$
|W_\delta|\le C\ell \rho^{2-d},\qquad
|D_{y,\delta}^j W_\delta|\le C_j\rho^{2-d-j}\quad(j\ge1),
\qquad |\partial_\delta W_\delta|\le C\delta\rho^{-d}.
$$

The following bounds use total derivatives in phase space.

$$
|G|+|DG|\le C\ell\delta/a,\qquad
|D^jG|\le C_j\delta^{2-j}/a\quad (2\le j\le2d). \tag{8}
$$

For the zeroth bound use $\delta^{2-d}=b\delta/a$. For one derivative apply (6) with exponent $d-1$ and use (3). For higher derivatives consider a term with $k$ derivatives on the kernel. The factors from the chain rule cost at most $C\delta^{k-j}$ by (3). If $k\ge2$, the integral of the kernel derivative is at most $C\delta^{3-d-k}/b=C\delta^{2-k}/a$. If $k=1$ and the derivative is in $\delta$, its integral is bounded by $C\delta^{2-d}/b=C\delta/a$ by the sharper estimate above. A lone spatial derivative has integral at most $C\ell\delta/a$, and its inner factor for $j\ge2$ is bounded, since it differentiates $v$. This proves (8), including the logarithmic case $d=2$.

Using (3) on the prefactor now gives

$$
|F|+|DF|\le CA g^{-1}\delta\ell,\qquad
|D^j F|\le C_j A\delta^{2-j}\quad(2\le j\le2d). \tag{9}
$$

Indeed, if $k\ge2$ derivatives fall on $G$ the relative cost is at most $C(\delta/g)^{j-k}$. For $k=0,1$ it is bounded by $C\ell\delta^{j-1}g^{-j}$, uniformly bounded for $j\ge2$ since $\delta\le g^{N/d}$. In particular

$$
\max_{0\le j\le d}|D^j F|\le CKP^2\delta,\qquad
|D^{d+1}F|\le CKP^2 . \tag{10}
$$

These follow from $a\delta^{2-d}=b\delta$ and $a\delta^{1-d}=b$. Also $|F|+|DF|=o(g^2\delta)$ and $|D^2 F|=o(1)$ uniformly as $\eta\downarrow0$ for each fixed $K$.

The mixed derivative needs a spatial decay estimate. Differentiating the weight after one spatial derivative costs at most $CAg^{-1}\delta\ell$. Inside the integral the extra momentum derivative produces a second kernel derivative with a factor at most $C/P$ by (3). From (6) with $m=d$ we get

$$
\|F_{px}\|_F\le \frac{CA}{P}
\left[(1+D/\delta)^{1-d}+P g^{-1}\delta\ell\right]. \tag{11}
$$

The second term in brackets tends uniformly to zero. Since $(A/P)^2=KM$, a global bound without the first term's decay would cost an extra factor $K$ in the negative background.

## 6. An obstruction over one entire fibre

We prove this part for $f=F$ and for any smooth approximation with

$$
\max_{0\le j\le 2d}|D^j(f-F)(x,p)|\le g(P)^{4N}. \tag{12}
$$

Errors at this scale are bounded by $M$, are $o(g^2\delta)$ and are $o(A/P)$, by (2) and the bounds on $\delta$. In particular $H_{pp}\ge I/2$ and $|f|+|Df|\le g^2\delta$ for small $\eta$. Completeness follows from energy conservation, bounded $f$ and compactness of the angle torus.

There exist $C_0,c_0>0$ independent of $K$ such that, for every fixed $K\ge1$ and all sufficiently small $\eta$,

$$
\mathcal B_f\ge -C_0 M\quad\text{everywhere},\qquad
\mathcal B_f\ge c_0 A\quad\text{if } D\le\delta . \tag{13}
$$

To see this, choose $L=L(K)\ge1$ so large that the square of the first contribution on the right of (11), multiplied by $4$ and allowing for the square-of-sum inequality, is at most $M$ for $D>L\delta$. This uses $d>1$. Decrease $\eta$ to make the residual squared contributions at most $M$. Outside the tube the lower bound follows from (5) and the cutoff estimate. Inside $D\le L\delta$, (7) dominates the entire mixed derivative cost $CKM$ because $M/A=a$ can be made arbitrarily small after $L,K$ are fixed. On $D\le\delta$ use (7) with $L=1$ to retain, for example, $c_0=c_1/2$. This order of choices keeps both constants in (13) independent of $K$.

Consider now an arbitrary orbit with $x(0)=0$, $p(0)=p_0$, and denote initial quantities by a subscript zero. For all times conservation gives

$$
|P(t)^2-P_0^2|\le 2(g(t)^2\delta(t)+g_0^2\delta_0),
\qquad g(t)=g(P(t))\ \text{in time-dependent expressions}.
$$

Since $P\ge1$ and $g$ has bounded derivative, $|g(t)-g_0|\le C\max(g(t),g_0)^2$. Thus both $g(t)/g_0$ and $P(t)/P_0$ are $1+o(1)$ uniformly, even if $g_0$ is extremely small. With $N$ fixed we obtain $M(t)\le2M_0$ and $A(t)\ge A_0/2$.

For $|t|\le T=\tau/P_0$, Hamilton's equations give

$$
|p(t)-p_0|+|x(t)-tp_0|\le Cg_0^2\delta_0 \tag{14}
$$

on a lift starting at zero. Indeed, while $\delta(t)\le 2\delta_0$ integrate $|\dot p|\le g(t)^2\delta(t)$ and $|\dot x-p|\le g(t)^2\delta(t)$ for $|t|\le1$. By (3), $|\delta(t)-\delta_0|\le Cg_0^2\delta_0$, closing the estimate by continuity in both time directions. Now $tp_0=(t/T)v(p_0)$, and $v$ is uniformly Lipschitz. Hence (14) puts $x(t)$ within $\delta(t)$ of $S_{p(t)}$ throughout this interval. This includes $p_0=0$.

Use a plateau $\phi=1$ on $[-T,T]$ with two linear ramps of length $R=M_0^{-1/2}$ down to zero. The integral of $|\dot\phi|^2$ is $2/R$, and that of $\phi^2$ on the ramps is $2R/3$. Consequently (1) and (13) yield

$$
\begin{aligned}
\sum_j Q(\phi e_j)
&\le 8d/R+(4C_0/3)M_0 R-c_0 A_0 T\\
&=\sqrt{M_0}\left(8d+4C_0/3-c_0\tau\sqrt K\right).
\end{aligned} \tag{15}
$$

Choose $K$ with $c_0\tau\sqrt K>8d+4C_0/3$ and then make the preceding choices of $L$ and $\eta$. All momenta are excluded by the same perturbation. The finite test intervals can depend on the initial momentum. At no point is a rotation vector assumed to exist.

## 7. The prescribed modulus and entire approximation

The local estimates (10) also hold for $f$ satisfying (12), with an enlarged constant. For each integer $n\ge1$, consider pairs at distance $0<t\le1$ with the first point in $n\le P\le n+1$. Both points and the shortest joining segment lie in $\max(1,n-1)\le P\le n+2$ since $P$ is 1-Lipschitz. Write $B_n=CK(n+2)^2$ with $C$ large enough for (10). The mean value estimate and the endpoint bounds give

$$
\|D^d f(z)-D^d f(z')\|\le B_n\min(t,2\sup_{\rm enlarged\ shell}\delta).
$$

Choose $0<t_n<1$ so that $B_nt/\omega(t)<\varepsilon/3$ for $0<t<t_n$. On that enlarged shell impose

$$
2B_n\sup\delta<\varepsilon\omega(t_n)/3,\qquad
(d+1) B_n\sup\delta<\varepsilon/3 .
$$

These are feasible upper bounds on $g$ by $\delta\le g^{N/d}$ and local finiteness of the enlarged shells. For $t\ge t_n$ use monotonicity of $\omega$. This proves the uniform norm claim. It explains why even extremely slowly divergent ratios $\omega(t)/t$ are allowed and why this argument stops at the Lipschitz modulus.

For completeness we construct an entire approximation with the position-dependent error in (12). We give the details because a single uniform smoothing scale could erase the obstruction at large momentum.

Let $m=2d$ and $e(p)=g(P)^{4N}$. Start with $U_0=0$. For $n\ge1$ take a smooth radial cutoff $\psi_n(p)$ supported on $|p|\le n+1$, equal to one on $n-1\le|p|\le n$, and vanishing for $|p|\le n-2$ when $n\ge3$. Use cutoffs equal to one throughout $|p|\le n$ for $n=1,2$. They can have uniformly bounded derivatives through order $m$ by using fixed smooth transitions of width one. Write $C_{\rm cut}$ for a uniform bound on the product-rule cost of multiplication by $1-\psi_n$ on jets through order $m$, using the maximum of derivative norms at a point.

At step $n$ put $V_n=\psi_n(F-U_{n-1})$ and take $U_n=U_{n-1}+J_n$, where $J_n$ is the convolution of $V_n$ with the normalized Gaussian of variance $s_n^2$ in all $2d$ real variables, using the periodic lift in $x$. Choose $s_n>0$ so small that

$$
\max_{0\le j\le m}\|D^j(J_n-V_n)\|_\infty
\le \alpha_n,\qquad
\alpha_n=\frac{2^{-n}}{C_{\rm cut}+2}\min_{|p|\le n+1} e(p).
$$

This is possible by uniform continuity of the lifted derivatives and the approximate identity property. Each $J_n$ is entire by the Gaussian integral with complex argument, using the sum of squares without complex conjugation in its exponent. It retains reality, angle periodicity and both even symmetries.

For $n\ge3$ also require $|J_n|\le2^{-n}$ on the complex region where $|\operatorname{Re}p|,|\operatorname{Im}p|,|\operatorname{Im}x|\le(n-2)/5$. In fact the real momentum separation from the support of $V_n$ there is at least $4(n-2)/5$. Bounding half the real Gaussian by this separation pays for the imaginary growth factor $\exp((|\operatorname{Im}x|^2+|\operatorname{Im}p|^2)/(2s_n^2))$ and leaves exponential decay in $s_n^{-2}$. The remaining Gaussian integrates to a dimension-dependent constant times the normalization factor's reciprocal. Thus this extra requirement is possible even if $V_n$ is large. The sum $f=\sum_n J_n$ converges locally uniformly on complex space with all derivatives.

On $n-1\le|p|\le n$, the error $F-U_n$ through order $m$ is at most $\alpha_n$ since the cutoff is one there. The next step leaves an error at most $C_{\rm cut}\alpha_n+\alpha_{n+1}$ by the product rule. All later cutoffs vanish there with their jets, so the final bound is $C_{\rm cut}\alpha_n+\sum_{j>n}\alpha_j\le e(p)$. This proves (12) and finishes the entire version.

## 8. An additional integral regularity estimate

Here $W^{2d-\sigma,1}$ uses the $L^1$ norms through $m=2d-1$ and the Slobodeckij seminorm of $D^m f$ at order $1-\sigma$, with respect to the same product metric. We give the estimates independently of the variational argument.

For $j=2d-1,2d$, integration in $x$ at fixed $p$ gives

$$
\|D^j f(\cdot,p)\|_{L^1_x}
\le C M\ell\delta^{2-j}
=CKP^2 b^2\ell\delta^{2d-j}. \tag{16}
$$

Indeed, for $k\ge2$ the kernel derivatives of order $k$ have $L^1_x$ norm at most $C\ell\delta^{2-k}$ by radial integration of $\rho^{2-d-k}$. The integral for one spatial derivative or no derivatives is bounded by a constant (use local integrability of the logarithm for $d=2$). A single $\delta$ derivative has integral at most $C\delta\ell$. Translations in $x$ preserve these integrals. Applying the chain rule as in (8) therefore gives $\|D^i G\|_{L^1_x}\le C\ell\delta^{2-i}$ for $2\le i\le 2d$ and bounded norms through order one. Multiplying by $M$ costs the same relative factors $(\delta/g)^{j-i}$ for $i\ge2$. For $i=0,1$ use $g^{-j}\le\delta^{2-j}$ for $j\ge3$. The error in (12) is smaller than the bound in (16).

Lower orders through $d$ are integrable and arbitrarily small by (10), since $\delta\le(\eta e^{-P})^{N/d}$. For any intervening orders $d<j<2d-1$ the proof of (16) also applies. For the fractional estimate let $h$ be a displacement in the product space with $|h|<1/4$, using a local lift. Set $B=D^m f$. On $|h|\le c\delta(p)$, with $c$ small enough in (3), the radii along the segment are comparable to $\delta(p)$. Bound the difference by $|h|\int_0^1|DB(z+th)|\,dt$ and translate $z$ to $z+th$. In the complementary region use $|B(z)|+|B(z+h)|$, noting $\delta(p+h_p)\le C|h|$ there by (3). Integrating the weight $|h|^{-2d-1+\sigma}$ in polar coordinates bounds the short-distance seminorm by

$$
C_\sigma\int_X \left(\delta^\sigma |D^{2d}f|+
\delta^{\sigma-1}|D^{2d-1}f|\right)\,dz
\le C_\sigma K\int_{\mathbb R^d} P^2\ell\delta^\sigma\,dp .
$$

Longer displacements cost at most a constant times the $L^1$ norm of $B$. The last integral tends to zero uniformly over the allowed profiles as $\eta\downarrow0$, since $\ell\delta^\sigma\le C_\sigma\delta^{\sigma/2}$. This proves the additional assertion. This integral estimate is separate from smallness in the uniform Hölder norm of order $2d-\sigma$.

## 9. Why this construction stops short of the endpoint

There is a matching lower bound for the highest derivative in (10) at large $|p|$. The argument uses only estimates on the angular Laplacian at fixed momentum.

Fix $|p|\ge1$ and a smooth periodic function $w(x)$. Suppose $\Delta w\ge-B$ everywhere for $B>0$ and set

$$
J=\frac12\int_{-1}^1\Delta w(sv(p))\,ds,\qquad
U=\|D_x^{d+1} w\|_\infty .
$$

Then, for a constant depending only on $d$ and $\tau$,

$$
J\le C(B+\sqrt{BU}). \tag{17}
$$

Indeed, let $n=d-1$ and identify $\mathbb R^n$ isometrically with the hyperplane orthogonal to $v(p)$. On the transverse ball $|y|<1/8$ put

$$
h(y)=\tfrac12\int_{-1}^1(\Delta w(sv(p)+y)+B)\,ds .
$$

This function is nonnegative, $h(0)=J+B$, and $\|D^n h\|_\infty\le C U$. Also $\int h(y)\,dy\le CB$ on this ball. The cylinder embeds in the torus, the Jacobian is $|v(p)|\ge\tau/\sqrt2$, and the integral of $\Delta w+B$ on the torus is $B$.

For $0<r\le1/8$, take the degree $n-1$ Taylor polynomial of $h$ at zero. Its value at zero is at most $C r^{-n}$ times its absolute integral over $|y|<r$, by finite dimensional norm equivalence on the rescaled unit ball. The remainder there is at most $CUr^n$. Hence $h(0)\le C(B r^{-n}+U r^n)$. Choose $r^n=\min(8^{-n},\sqrt{B/U})$ for $U>0$, and $r=1/8$ for $U=0$. This gives (17).

For our $w=f(\cdot,p)$, (13) implies the hypotheses with $B=C_0 M$ and $J\ge c_0 A$, since $\Delta_x f\ge\mathcal B_f$. As $|p|\to\infty$, $B/A=C_0 a\to0$. Thus (17) forces

$$
U\ge c A^2/M=cKP^2
$$

for large momenta, matching the upper estimate. In particular the constructed examples fail uniform $C^{d+1}$ boundedness. This limitation uses the lower bound on a straight segment at **fixed** momentum. Other mechanisms for destroying graphs need not have that property, so (17) gives no upper bound for $r_d$.
