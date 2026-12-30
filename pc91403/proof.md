# The first loss from the pure occultation exponent in PC-91403

## 1. Result and conventions

Write $L_-(\delta)$ and $L_+(\delta)$ for the lower and upper limits of $-n^{-1}\log s_n(\delta)$ in [PC-91403](https://openrsi.foundation/openrsi-physics/commons/p/PC-091403/). All logarithms are natural. Put

$$
g=\operatorname{arcosh}\frac{1+\delta}{1-\delta}=2\operatorname{artanh}\sqrt\delta,
\qquad A_*=\operatorname{arcosh}(1+4/\delta).
$$

For $0<\sigma<1$ define

$$
t=\operatorname{arcosh}\frac{1+\delta-2\sigma\delta}{1-\delta},\qquad
\rho=\tanh\left(\frac18\log\frac{1-\sigma\delta}{1-\sigma}\right),
\qquad \beta=\operatorname{arsinh}(1/\rho).
$$

**Theorem.** For every fixed $0<\delta\le 1/2$,

$$
\boxed{\displaystyle
\sup_{0<\sigma<1}\frac{A_*t}{A_*+\beta}
\ \le L_-(\delta)\le L_+(\delta)<g.}
\tag{1}
$$

The left endpoint strictly improves the lower estimate in [Zhang and Cui, Eq. (1)](https://github.com/DelicateNorman/grazing-self-lens/blob/9bdea88f2f91304ee1b5bcf50b84e17a38464614/proof.md). Their upper estimate is $8g$. The last inequality in (1) separates the full signal from their exponent $g$ for the blocked part alone. With $\ell=\log(1/\delta)$ we also have

$$
\boxed{\displaystyle
\ell\left(1-\frac{L_\pm(\delta)}{g}\right)=\log\ell+O(1)\qquad(\delta\downarrow0).}
\tag{2}
$$

In (2) the remainder is bounded for each sign. Degree tends to infinity first. In particular, the deficit relative to $g$ is asymptotic to $\log\ell/\ell$ for both limits. These bounds leave open whether $L_-=L_+$ at a given positive miss distance.

We use exactly the uniform $dx$ and $dy$ norms. In particular $r=(1+x)/2$, $d=(3+y)/2$, and $2\pi r\,dr$ times the brightness perturbation $f(x)/(\pi r)$ gives $f(x)\,dx$. The domain consists of real polynomials of degree at most $n$ with $\int_0^1 f=0$ and $\|f\|_2=1$. Write

$$
w=d^2+r^2-2dr\cos\theta,\quad
A(w)=\tfrac12\left(1+\frac{w+2}{\sqrt{w(w+4)}}\right),\quad
K(d,r)=\frac1\pi\int_0^\pi A(w)\,d\theta,\quad
G(d)=\int_0^1 f(x)K(d,r)\,dx .
$$

Use $G_y=G((3+y)/2)$ with the subscript denoting evaluation. The two image radii at separation $s$ are $(\sqrt{s^2+4}\pm s)/2$ [Agol, Eqs. (1)–(6)](https://arxiv.org/pdf/astro-ph/0207228). The inner image is hidden and the outer one passes the stated lens radius when $s>1$. The observable is $T_\delta f=G_y-Vf$, where $V$ integrates the same magnification over $w\le1$. For $y\ge1$ the blocked sector has zero measure. Set $\varepsilon=\|T_\delta f\|_{L^2[\delta,3]}$, so $\|G_y\|_{L^2[1,3]}\le\varepsilon$. We keep both terms throughout.

We use a few elementary polynomial estimates. On an interval $I$, the degree-$N$ Legendre projection kernel has modulus at most $(N+1)^2/|I|$ by summing the normalized squares and using $|P_j|\le1$ on $[-1,1]$. Thus a polynomial of degree at most $N$ has supremum at most $(N+1)|I|^{-1/2}$ times its $L^2$ norm, or $(N+1)^2/|I|$ times its $L^1$ norm. For $J(z)=(z+z^{-1})/2$, the maximum principle applied to $z^{-N}p(J(z))$ outside the unit disk gives

$$
|p(J(z))|\le |z|^N\|p\|_{\infty,[-1,1]}\qquad (|z|\ge1).
\tag{3}
$$

A function bounded by $M$ and holomorphic on and inside an ellipse $J(|z|=e^b)$ has a Chebyshev expansion with coefficients bounded by $2M e^{-jb}$ at order $j$. This follows by Laurent expansion after composition with $J$. We use affine versions on other intervals. The second derivative is bounded by $CN^4/|I|^2$ times the supremum by (3). The ellipse of log parameter $1/N$ has boundary distance at least $|I|/(4N^2)$ from $I$ by the sum of focal distances. On it the polynomial is bounded by $e$ times its real supremum, so apply Cauchy estimates. Polynomial factors in $n$ will always be taken at fixed $\delta$.

## 2. A space of concentrated trial functions

We adapt the moment cancellation of Zhang and Cui, Section 7. The main issue is to retain concentration for every vector of a sufficiently large trial space.

Set $\xi(x)=(1+\delta-2x)/(1-\delta)$. On $[0,\sigma\delta]$, write $\xi=\cosh u$ with $t\le u\le g$. Let $\phi(z)=(z-c)/(1-cz)$ with $c$ the hyperbolic midpoint of $e^{-g},e^{-t}$, that is,

$$
\operatorname{artanh} c=
\frac{\operatorname{artanh}(e^{-g})+\operatorname{artanh}(e^{-t})}{2}.
$$

This automorphism of the disk maps $[e^{-g},e^{-t}]$ onto $[-\rho,\rho]$, since $\operatorname{artanh}(e^{-u})=-\tfrac12\log\tanh(u/2)$.

Take $m=\lfloor nt/(A_*+\beta)\rfloor$. For a real polynomial $P$ of degree at most $m+1$, expand $P(\phi(z))=\sum_{j\ge0}a_j z^j$ and form

$$
F(x)=\sum_{j=0}^n a_j T_{n-j}(\xi(x)),\qquad T_j(\cos v)=\cos(jv).
$$

Impose the $m$ linear conditions $\int_0^\delta F(x)x^j\,dx=0$ for $0\le j<m$ and the one additional condition $\int_0^1 F=0$. There is a nonzero $P$ since there are $m+2$ real coefficients and at most $m+1$ independent equations. Normalize its supremum on the closed unit disk to one. Then $|a_j|\le1$, and $\|F\|_{\infty,[\delta,1]}\le n+1$.

By (3), $\sup_{[-\rho,\rho]}|P|\ge e^{-(m+1)\beta}$. Indeed, the ellipse with semiminor axis $\rho\sinh\beta=1$ contains the disk. At a corresponding $u\in[t,g]$,

$$
2F(x)=e^{nu} P(\phi(e^{-u}))+O_t(1).
$$

The missing Taylor tail after multiplication by $e^{nu}$ is bounded by $1/(e^t-1)$ and the reflected sum $\sum_{j=0}^n a_j e^{-(n-j)u}$ by $1/(1-e^{-t})$. Consequently $F$ is nonzero for large $n$ and

$$
\|F\|_{2,[0,1]}\ge \frac{e^{nt-(m+1)\beta}}{4(n+1)}.
$$

For $f=F/\|F\|_2$, the swept part of the input is therefore exponentially small with rate at least $A_*t/(A_*+\beta)$.

For $x$ in an ellipse about $[0,\delta]$ with log parameter $b<A_*$, we have $|1+x|\le 1+\delta/2+(\delta/2)\cosh b<3+\delta$. Thus $|r|<d$ uniformly for all observed $d$. The zeros in $r$ of $w$ have modulus $d$ and those of $w+4$ have modulus $\sqrt{d^2+4}$. Analytic square roots continued from the real interval give a uniform kernel bound on this ellipse. Approximating $K$ there by its first $m$ Chebyshev terms leaves error $O_b(e^{-bm})$ on the missed interval, where the polynomial part integrates to zero. The swept interval contributes at most a constant times its input norm to each of $G_y,Vf$. This proves the lower bound in (1) by taking $b\uparrow A_*$.

For comparison let $h=\operatorname{arcosh}(1/(1-\delta))$, $a=\log(3/(2\delta))$, $b_0=\log(8/\delta)$. At $\sigma=1/2$, $t=h$ and $\rho>1/20$ since $(21/19)^4<3/2$. Thus $\beta<\log41$, while $A_*>b_0$ and

$$
(A_*/a)(b_0+h)> b_0+\log(16/3)>\log41 .
$$

It follows that $A_*h/(A_*+\beta)>ah/(a+b_0+h)$ for the entire stated range.

Finally choose $\sigma=1/\ell$ for large $\ell$. Then $A_*=\ell+O(1)$, $\rho\sim1/(8\ell)$, $\beta=\log\ell+O(1)$ and $t/g=1-O(1/\ell)$ using $\tanh^2(t/2)=\delta(1-\sigma)/(1-\sigma\delta)$. This proves

$$
L_-/g\ \ge\ 1-\frac{\log\ell+O(1)}{\ell}.
\tag{4}
$$

## 3. An integral of order two for the swept input

Use $l=d-r=1-(x-y)/2$. For $x<y$ the entire outer image is visible. For $y\le x\le1$, substitute $\sin(\theta/2)=qv$, $q^2=(1-l^2)/(4dr)$ in the blocked sector. This gives the edge formula of Zhang and Cui, Section 3,

$$
Vf(y)=\int_y^1\sqrt{x-y}\,H(y,x)f(x)\,dx,\qquad
H(y,x)=\frac2\pi\sqrt{\frac{1-(x-y)/4}{4dr}}
\int_0^1 \frac{A(l^2+(1-l^2)v^2)}{\sqrt{1-q^2v^2}}\,dv .
\tag{5}
$$

In particular $H(y,y)=A(1)/(\pi\sqrt{dr})>0$ and tangencies contribute no angular mass.

Let $Ih(y)=\int_y^1(s-y)^{-1/2}h(s)\,ds$ and
$F_2(y)=\int_y^1(x-y)f(x)\,dx$. Thus $F_2''=f$ and the two terminal data vanish at 1. Fubini followed by two integrations by parts gives

$$
IVf=BF_2,\qquad Bp(y)=D(y,y)p(y)+\int_y^1 E(y,x)p(x)\,dx,
$$

$$
D(y,x)=\int_0^1 v^{-1/2}(1-v)^{1/2}H(y+v(x-y),x)\,dv,\qquad
E(y,x)=\partial_x^2[(x-y)D(y,x)].
\tag{6}
$$

Indeed the inner integral after Fubini is $(x-y)D(y,x)$. The lower endpoint in the second integration by parts gives $+D(y,y)F_2(y)$. The diagonal is $(\pi/2)H(y,y)$. After division by it the integral part has bounded kernel. The $j$th iterate has kernel bounded by $C^j|x-y|^{j-1}/(j-1)!$ by induction. The resulting Neumann inverse and $I$ are bounded on $L^2[\delta,1]$ uniformly in $\delta$ (use the integrable kernel for $I$). In particular

$$
\|F_2\|_{2,[\delta,1]}
\le C(\varepsilon+\|G_y\|_{\infty,[\delta,1]}).
\tag{7}
$$

The same inverse works along complex line segments from $y$ to 1 on compact subsets of $\Re y>-1$. To verify this, take any ordered pair $s,x$ on such a segment, with $x$ between $s$ and 1. In (5) use $d=(3+s)/2$, $r=(1+x)/2$. Then $\Re d>1$, $\Re r>0$, $\Re(d-r)>0$, $\Re(d+r)>1$. The quantity $v^2+(1-v^2)(d-r)^2$ avoids the nonpositive real axis. The two terms

$$
(1-v^2)4dr+v^2((d+r)^2-1)=4dr(1-q^2v^2)
$$

have imaginary parts of the same weak sign, and their sum is positive when both $d,r$ are real. Otherwise the sum has nonzero imaginary part. Also $\Re(1-(x-s)/4)>0$. These facts allow the square roots in (5) to be taken consistently, combining the $4dr$ factors first. This supplies joint holomorphy in a neighborhood of each ordered pair, with uniform bounds on compact families, including for the derivatives in (6). The diagonal has no zeros. Straight segment iteration, with the same factorial estimate, proves analytic dependence on $y$ for analytic input. In the reversed real direction $1<y\le 3$, the oriented integrals run from $y$ down to 1. The inverse is bounded on that wing as well.

## 4. What the outer wing determines about moments

Here and in Section 5, constants in the analytic continuation estimates are independent of $\delta$ and $n$. Put $a_0=0.49$, $a_1=1.01$, $\omega(x)=r-a_0>0$. For a sufficiently large fixed $R$, write $|P|_R=\sup_{|z|\le R}|P(z)|$.

### 4.1 The logarithmic coefficient

On a complex neighborhood of $[a_0,a_1]^2$ there are holomorphic $U,W$ such that for real $d>r$ in this square,

$$
K(d,r)=U(d,r)\log(d-r)+W(d,r),\qquad U(r,r)=-\frac1{2\pi r}.
\tag{8}
$$

To see this, put $v=\sin(\theta/2)$, $b=(d-r)/(2\sqrt{dr})$, and $B_0(w)=(w+2)/(2\sqrt{w+4})$. The constant term in $A=1/2+B_0(w)/\sqrt w$ is regular. In the other term $w=4dr(v^2+b^2)$. The part $1/2\le v\le1$ is holomorphic by uniform separation from zero and the integrable endpoint weight. On $0\le v\le v_0=1/2$ expand

$$
\frac{B_0(w)}{\pi\sqrt{dr}\sqrt{1-v^2}}=\sum_{j\ge0} c_j(d,r)v^{2j}.
$$

On a small complex neighborhood $|b|<0.4$ and $|w|<4$ for $|v|\le0.7$, so $|c_j|\le C(0.7)^{-2j}$. For real $b>0$, the integrals $J_j=\int_0^{v_0}v^{2j}(v^2+b^2)^{-1/2}dv$ satisfy

$$
J_0=\log(v_0+\sqrt{v_0^2+b^2})-\log b,\qquad
J_j=\frac{v_0^{2j-1}\sqrt{v_0^2+b^2}}{2j}
-\frac{2j-1}{2j}b^2J_{j-1}\quad(j\ge1).
$$

This follows by differentiating $v^{2j-1}\sqrt{v^2+b^2}$. The regular and log coefficients are separately holomorphic and bounded by $C v_0^{2j}$ by the recurrence. Summing after multiplication by $c_j$ gives (8), since $\log b=\log(d-r)-\log(2\sqrt{dr})$ and only $-c_0$ contributes on the diagonal, with $B_0(0)=1/2$.

### 4.2 Continued data and an adjoint equation

For $\Re d>1$, real $1/2\le r\le1$, the defining integral is holomorphic since $w=(d-r\cos\theta)^2+r^2\sin^2\theta$ avoids the nonpositive axis. Use (8) near the square to continue from $a_1$ to $a_0$ along two paths $\gamma_\pm$, one above and one below the interval. Take the three other sides of narrow rectangles with base $[a_0,a_1]$. Use the branches reached from $d>1$, continuing slightly beyond the endpoints on each sheet. The paths stay a fixed positive distance from all $r\in[1/2,1]$.

Fix a finite collection of small neighborhoods covering these paths, their connection along the real axis to the wing $2\le d\le3$, and $1.5\le d\le3$. Work on the appropriate sheet in each. We may take nested smaller neighborhoods still covering the paths. Throughout, $K$ is holomorphic also for $x$ in a common thin neighborhood of $[0,1]$, with uniformly bounded derivatives on smaller neighborhoods. This follows from (8) on the detours and compactness in the original integral away from the source. Overlaps along either continuation chain agree by uniqueness. At the left endpoint the two branches may differ.

Suppose $|G|\le M_0$ on the covering neighborhoods. For some fixed $0<\kappa<1$,

$$
\sup_{\gamma_+\cup\gamma_-\cup[1.5,3]}|G|
\le C M_0^{1-\kappa}\varepsilon^\kappa .
\tag{9}
$$

Here is a justification of the power estimate. Zero wing norm gives the result by the identity theorem. When $0<\varepsilon<M_0$, a Cauchy derivative bound $CM_0$ on a middle wing interval and the wing $L^2$ bound give the supremum bound $C M_0^{1/3}\varepsilon^{2/3}$ on a smaller interval by averaging over lengths proportional to $(\varepsilon/M_0)^{2/3}$. On a fixed ellipse about this smaller interval, bound each Chebyshev coefficient both by twice that real supremum bound and by $2M_0e^{-jb}$ with fixed $b>0$. Taking the geometric mean and summing on the ellipse of log parameter $b/4$ gives a positive power of $\varepsilon/M_0$ times $CM_0$ on a disk. One propagates along a finite chain of overlapping disks by the three-circles inequality (compare the subharmonic log modulus on an annulus with an affine function of log radius), using the larger bound $M_0$ on each outer disk. For example a bound on radius $r_0$ propagates to radius $2r_0$ using an outer radius $4r_0$, then one can shift centers by $r_0$. Radii may be chosen uniformly small by compactness on the respective sheets. This proves (9), with the other case immediate.

For any polynomial $P$ solve on $[a_0,a_1]$

$$
\int_{a_0}^r U(d,r)\psi(d)\,dd=(r-a_0)P(2r-1).
\tag{10}
$$

Differentiate in $r$. This is a second-kind Volterra equation with multiplier $U(r,r)$ bounded away from zero. On a sufficiently thin convex complex neighborhood the same straight-segment Neumann argument as in Section 3 gives a holomorphic solution, bounded by $C|P|_R$ by Cauchy's estimate on the derivative of the right side. Integration recovers (10) by its initial value. Choose the two detours inside this neighborhood.

Integrate $G(d)\psi(d)$ from $a_0$ to $a_1$ along the upper detour and subtract the integral along the lower one. For each $r$ deform the paths to the two banks of the real interval. The logarithm in (8) has difference $2\pi i$ for $d<r$, zero for $d>r$, and the shrinking semicircles give $O(h|\log h|)$ at radius $h$. One can interchange the original detour integrals with $x$ first, as their kernels are bounded. Thus (10) gives exactly $2\pi i\int_0^1 \omega f P$ for the difference. Together with (7) and (9) this proves, for $M_0\ge\varepsilon$,

$$
\|F_2\|_{2,[\delta,1]}+
\left|\int_0^1 \omega(x)f(x)P(x)\,dx\right|/|P|_R
\le C M_0^{1-\kappa}\varepsilon^\kappa\quad(P\ne0).
\tag{11}
$$

The original input norm gives an absolute $M_0$ on this cover. In particular an exactly vanishing observation forces $f=0$ by taking $P=f$. Compactness in finite dimension gives $s_n>0$.

## 5. A sharper estimate for small miss distances

For integers $m\ge2$ and all sufficiently small $\delta>0$ we claim, with an absolute $C_1>1$,

$$
\|F_2\|_{2,[\delta,1]}+
\max_{0\le j<m}\left|\int_0^1\omega f(x)(x-\delta)^j\,dx\right|
\le C_1^m(\varepsilon+\delta^m).
\tag{12}
$$

Taylor expansion at the contact $x=\delta$ eliminates the two lower boundary terms on the swept interval. Let $M$ be the left side plus $\varepsilon+\delta^m$. On the cover of Section 4, expand $K(d,r)/\omega(x)$ at $x=\delta$ through degree $m-1$, calling the polynomial $S$. The fixed complex neighborhood can be narrowed to keep $\omega$ nonzero. Taylor coefficients are bounded by $C^{j+1}$ uniformly, and the error on $[0,\delta]$ is at most $C^m\delta^m$ for sufficiently small $\delta$.

On $[\delta,1]$ the remainder $J=K-\omega S$ and its first derivative vanish at $\delta$. We only need the coarse bound $\|J''\|_\infty\le C^m$ there, which follows directly from the polynomial coefficients and bounded kernel derivatives. Hence

$$
\int_\delta^1 J f=\int_\delta^1 J'' F_2
$$

by the two terminal conditions at 1. The integral of $\omega S$ over the full input against $f$ uses the moments in $M$. Combining the three bounds gives $|G|\le C^m M$ on the cover. Apply (11) with $M_0=C^m M$ and $P=(x-\delta)^j$, using $|P|_R\le (R+1)^m$. Enlarging $C$ gives

$$
M\le C^m M^{1-\kappa}\varepsilon^\kappa+\varepsilon+\delta^m .
$$

Either $M\le2(\varepsilon+\delta^m)$ or division by $M^{1-\kappa}$ proves (12) after adjusting the constant. This step avoids a fixed fractional loss in the exponent as $\delta$ tends to zero.

## 6. Removing the contact branch at a fixed miss distance

For the strict inequality at every fixed $\delta$ we need a polynomial that is small on the swept interval to the full exponential accuracy of the data. The estimate (7) by itself loses accuracy when $G_y$ and $Vf$ cancel.

On $[0,1]$ put $J_*=B^{-1}IG_y$, with $B,I$ from Section 3. Then

$$
\|J_*-F_2\|_{2,[\delta,1]}\le C\varepsilon,\qquad
\|J_*\|_{2,[0,1]}\le C\varepsilon^\kappa.
\tag{13}
$$

The first estimate follows by applying $B^{-1}I$ to $G_y-Vf$ on the swept interval. The second uses (9) with bounded $M_0$. In the half-plane $\Re y>-1$ we have

$$
J_*(y)=\sqrt{1-y}\,S_*(y)
$$

for a holomorphic factor bounded on compact subsets uniformly in the input. Indeed $IG_y$ has this form by substituting $s=y+v(1-y)$. In the inverse series of Section 3 each integration along $[y,1]$ preserves this form, since $\sqrt{1-s}=\sqrt{1-y}\sqrt{1-v}$. Here the square root is positive to the left of 1 and the region is slit along the real ray from 1 to the right. On the cut $1<y\le3$, the two boundary values have $L^2$ norms at most $C\varepsilon$. In fact $IG_y$ there equals, up to a factor $\pm i$, $\int_1^y (y-s)^{-1/2}G_s\,ds$. Each inverse uses only the segment between 1 and $y$ and is bounded on the wing.

Take the ellipse about $[\delta,1]$ with left vertex $-1/2$, right vertex $b_*=3/2+\delta$ and log parameter

$$
b=\operatorname{arcosh}\frac{2+\delta}{1-\delta}>g .
$$

Cauchy's formula in the ellipse slit along $[1,b_*]$ splits $J_*$ on $[0,1)$ into an outer contour integral $H_*$ and an integral of the jump over the slit, both with the Cauchy kernel and factor $1/(2\pi i)$. The small circle at 1 contributes zero in the limit by the square root, and the one-sided limits at the contour intersection are bounded. The slit part has $L^2[0,1]$ norm at most $C\varepsilon$. Indeed the absolute kernel after translation and reflection is $1/(s+t)$ on positive intervals. It is bounded on $L^2$ by the weighted Schur test with weight $t^{-1/2}$, since $\int_0^\infty t^{-1/2}/(s+t)\,dt=\pi s^{-1/2}$ and the transposed bound is identical.

The outer contour part is holomorphic and uniformly bounded on any smaller closed ellipse, by its integral formula and the distance to the contour. Fix $g<b'<b$ and let $Q$ be its degree-$(n+2)$ Chebyshev truncation on $[\delta,1]$. Take the real part of the coefficients if necessary, with the same estimates for real data. The approximation errors for $H_*$ are $O(e^{-nb'})$ there and $O(e^{-n(b'-g)})$ on $[0,1]$ by (3) and the coefficient bound (for a complex $H_*$ approximate its real part on the real axis). Thus (13) gives

$$
\|F_2-Q\|_{2,[\delta,1]}\le C(\varepsilon+e^{-nb'}),\qquad
\|Q\|_{2,[0,1]}\le C(\varepsilon^\kappa+\varepsilon+e^{-n(b'-g)}).
\tag{14}
$$

Let $p=(F_2-Q)''$. By the polynomial estimates in Section 1, for $\varepsilon\le e^{-ng/2}$ there is $w_\delta>0$ such that for all large $n$

$$
\|p-f\|_{\infty,[0,1]}\le e^{-nw_\delta},\qquad
\|p\|_{\infty,[\delta,1]}\le C_\delta(n+2)^5(\varepsilon+e^{-nb'}).
\tag{15}
$$

Shrinking $w_\delta$ if necessary, (11) with bounded $M_0$ gives

$$
\left|\int_0^1\omega pP\right|\le e^{-nw_\delta}|P|_R
\tag{16}
$$

for all polynomials $P$. Only this auxiliary polynomial $p$ replaces $f$ in the argument below. It need not have zero mean.

## 7. A weighted Taylor test for concentration

All parameters here are fixed as $n\to\infty$. Let $W_0>0$, $R_0\ge1$, $0<\lambda<1$, and $D>0$ satisfy

$$
\begin{aligned}
D &<\lambda\log\frac{g}{16\lambda},\\
2D+\lambda\log 2 &<g/16,\\
D+\lambda\log(2R_0/\delta)&<\min(W_0,g-D).
\end{aligned}
\tag{17}
$$

**Obstruction.** For all large $n$, no real polynomial $p$ of degree at most $n$ can satisfy all of

$$
\|p\|_{2,[0,1]}\ge1/2,\qquad
\|p\|_{\infty,[\delta,1]}\le e^{-n(g-D)},\qquad
\left|\int_0^1\omega(x)p(x)x^j\,dx\right|\le R_0^j e^{-nW_0}
\quad(0\le j<m),\qquad m=\lfloor n\lambda\rfloor .
\tag{18}
$$

**Proof.** Put $u(x)=\operatorname{arcosh}\xi(x)$ for $0\le x\le\delta$, with $\xi$ as in Section 2. Then

$$
g-u(x)=\int_0^x\frac{ds}{\sqrt{(\delta-s)(1-s)}}\ge x/\sqrt\delta
\ge gx/(4\delta),
$$

using $g=2\operatorname{artanh}\sqrt\delta\le4\sqrt\delta$. In $|z|\le\delta/2$ the branch $u(z)$ with positive real part is holomorphic since $\Re\xi(z)>1$. The extrapolation bound (3) at $e^{u(z)}$ gives

$$
|\chi(z)|\le e^{nD},\qquad \chi(z)=p(z)e^{n(g-u(z))}.
$$

On the whole real missed interval it gives $|p(x)|\le e^{nD-n(g-u(x))}$. Thus $\|p\|_{\infty,[\delta/4,\delta]}\le e^{nD-ng/16}$. By (18), $\int_0^{\delta/4}p^2$ is bounded below by a positive constant for large $n$.

Take the degree-$(m-1)$ Taylor polynomial $P=\sum_{j<m}c_j x^j$ of $\chi$ at zero. Its coefficients satisfy $|c_j|\le e^{nD}(2/\delta)^j$. On $I_0=[0,\delta/4]$ set $v=e^{-n(g-u)}$, so $0<v\le1$ and $p=v\chi$. The weighted remainder satisfies

$$
\begin{aligned}
\sup_{I_0}\sqrt v\,|\chi-P|
&\le 2 e^{nD}\sup_{x\ge0}(2x/\delta)^m e^{-ng x/(8\delta)}\\
&=2 e^{nD}\left(\frac{16m}{e n g}\right)^m=o(1)
\end{aligned}
\tag{19}
$$

by (17). The first inequality sums the geometric Taylor tail and the maximum is at $x=8m\delta/(ng)$. Write $Y^2=\int_{I_0}\omega v\chi^2$. It is bounded below by $\int_{I_0}\omega p^2$, hence by a positive constant. Cauchy–Schwarz gives

$$
\int_{I_0}\omega pP\ge Y^2-o(1)Y.
$$

On $[\delta/4,\delta]$ use $|P|\le m e^{nD}2^m$, and on $[\delta,1]$ use $|P|\le m e^{nD}(2/\delta)^m$. The two corresponding integrals of $|\omega pP|$ are bounded by constant multiples of

$$
m e^{n(2D-g/16)}2^m,\qquad
m e^{n(2D-g)}(2/\delta)^m,
$$

respectively. Both tend to zero by (17). But (18) and the coefficient bounds give

$$
\left|\int_0^1\omega pP\right|\le m e^{n(D-W_0)}(2R_0/\delta)^m=o(1),
$$

a contradiction.

## 8. Applying the test

### Any fixed miss distance

Take $W_0=w_\delta$ from (16) and $R_0=R\ge1$. Choose $0<\lambda<g/16$ sufficiently small so that (17) holds at $D=0$. Then choose a sufficiently small $D>0$ retaining all strict inequalities. If $\varepsilon\le e^{-n(g-D/2)}$ for arbitrarily large $n$, (15) gives the first two conditions of (18) for the corrected polynomial, since $b'>g$. Also (16) with $P(x)=x^j$ gives the moment condition. The contradiction proves $L_+\le g-D/2<g$, finishing (1).

### The first correction as the miss distance shrinks

For all sufficiently small fixed $\delta$, put

$$
D=g\frac{\log\ell-4}{\ell},\qquad
\lambda=\frac g\ell\left(1-\frac{3\log\ell}{\ell}\right),\qquad
W_0=g-D,\qquad R_0=2.
$$

These satisfy (17). In the first inequality the right side times $\ell/g$ equals $\log\ell-\log16+o(1)$, and $\log16<4$. The second left side is $o(g)$. In the third, the right side minus the left side, multiplied by $\ell/g$, is $\log\ell+8-\log4+o(1)$.

Set $C_2=5+\log C_1$ with $C_1$ from (12). Suppose for arbitrarily large $n$ some admissible input satisfies

$$
\varepsilon\le\exp\left[-ng\left(1-\frac{\log\ell-C_2}{\ell}\right)\right].
$$

Apply (12) at order $M=\lceil ng/\ell\rceil$. Then $\delta^M\le e^{-ng}$ and the bound in (12) is at most

$$
2C_1\exp[-n(g-D+g/\ell)]
$$

for $\log\ell>C_2$. The margin $g/\ell$ is positive at fixed $\delta$. It absorbs all polynomial factors when passing from $F_2$ to $f=F_2''$ in the swept supremum norm by Section 1. Thus (18) holds with $p=f$ itself, including the moment condition since $m=\lfloor n\lambda\rfloor<M$ and the expansion of $x^j$ in powers of $x-\delta$ has coefficient sum $(1+\delta)^j\le2^j$. This contradicts Section 7.

Consequently $\ell(1-L_+/g)\ge\log\ell-C_2$ for all sufficiently small $\delta$. Together with (4), this proves (2). The argument gives neither uniform finite-degree asymptotics in a joint limit nor a new claim at $\delta=0$.
