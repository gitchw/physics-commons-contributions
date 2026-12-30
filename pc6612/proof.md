# Hearing convex drums up to the onset of zero curvature

A partial result on [Physics Commons PC-6612](https://openrsi.foundation/openrsi-physics/commons/p/PC-006612/).

## 1. Statement

Use counterclockwise arclength $s$, curvature $k\ge 0$, perimeter $L$ and area $A$. Normalize $L=2\pi$. Consider

$$
 f_b(k)=k^2/2+bk^3/3,\qquad
 J_{b,\mu}=\int f_b(k)\,ds+\mu A .
$$

**Theorem.** There exist $\epsilon>0$ and a real analytic function $\mu_*(b)$ for $0\le b<\epsilon$, with $3(1+2b)<\mu_*(b)<4$, such that for

$$
 0\le b<\epsilon,\qquad 3(1+2b)<\mu\le\mu_*(b)
 \tag{1}
$$

there is a unique minimizer of $J_{b,\mu}$ among smooth bounded convex plane domains of perimeter $2\pi$, modulo Euclidean isometries. It is a real analytic, centrally symmetric, nonelliptical oval. Its curvature has two maxima and two minima. The minima are positive for $\mu<\mu_*(b)$. At equality they are quadratic zeros. Section 6 specifies the parameters by quadratures. There is no numerical claim for $\epsilon$.

Each of these domains, and each dilation, has **exactly one** congruence class in its smooth convex Dirichlet isospectral set, allowing zero curvature and straight pieces on competitors. In fact the four numbers

$$
  L,\quad A,\quad \int k^2\,ds,\quad \int k^3\,ds
 \tag{2}
$$

suffice. Different pairs in (1) give noncongruent drums. In particular there is a continuum of distinct spectra at the two-zero endpoint as $b$ varies. More explicitly, **for every fixed perimeter and area with $0.819470\le4\pi A/L^2<1$** there is a continuum of distinct spectra with singleton fibers at that area and perimeter. This asserts existence on each such slice. It gives no uniqueness test based on the ratio alone.

Indeed (2) is audible. With heat time $u$, the Dirichlet trace has coefficients at powers $-1,-1/2,1/2,1$ respectively

$$
 \frac{A}{4\pi},\qquad -\frac L{8\sqrt\pi},\qquad
 \frac{1}{256\sqrt\pi}\int k^2\,ds,\qquad
 \frac{1}{315\pi}\int k^3\,ds .
$$

See [Vassilevich, (5.29)–(5.33)](https://arxiv.org/pdf/hep-th/0306138), with $\Pi_-=1$, unit smearing and flat interior. In boundary dimension one the quadratic and cubic numerators reduce to $-7+10=3$ and $(40-264+320)/21=96/21$, and the integrated tangential derivative vanishes. Thus equality of the full Dirichlet spectrum with multiplicities gives equal perimeter, permits the same rescaling, and transfers global minimality. There is no assumption on the symmetry or analyticity of an isospectral partner.

### Context and scope

[Sarnak, after Question 2.2](https://publications.ias.edu/sites/default/files/Determinants%20of%20Laplacians.pdf) discusses the expectation of finiteness for planar drums. The smooth convex formulation occurs in [Avila, De Simoi and Kaloshin, p. 529](https://annals.math.princeton.edu/wp-content/uploads/annals-v184-n2-p05-p.pdf) and [Kaloshin and Sorrentino, p. 323](https://annals.math.princeton.edu/wp-content/uploads/annals-v188-n1-p06-p.pdf). We give singleton fibers for a specific family. Finiteness for arbitrary spectra remains open here.

- Spectral determination via quadratic curvature energy has a history. See [Watanabe, Theorem 2](https://www.researchgate.net/publication/27363865_Plane_Domains_Which_Are_Spectrally_Determined), [Matsumoto, Murai and Yotsutani, Theorems 3–4](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1315-13.pdf) (including their computer-aided assertion about mode two), and [Murai, §1](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1856-04.pdf). We make no priority claim for hearing quadratic elasticae.
- [Bianchini, Henrot and Takahashi](https://arxiv.org/pdf/1406.7305), abbreviated BHT, study precisely $J_{0,\mu}$. Their Theorem 3.1 gives the halving argument, §2 gives the optimality equation and §6 numerically investigates the pressure where segments appear. We use halving, rederive the equation including the obstacle, prove pressure monotonicity on both branches at $b=0$, and continue through first contact for a **cubic perturbation**. Section 7 proves that every $b>0$ example escapes the classical quadratic equation.
- [Marvizi and Melrose](https://pubmed.ncbi.nlm.nih.gov/16593254/) describe spectrally isolated regions via wave invariants. Isolation alone would leave other components of an isospectral set uncontrolled. We use global minimization. Compare the ellipse theorems of [Hezari and Zelditch](https://par.nsf.gov/servlets/purl/10558107), [Koval](https://link.springer.com/article/10.1007/s00222-025-01397-y), and the [PC-8850 ellipse submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/11186). The [centrally symmetric analytic theorem of Hezari and Zelditch](https://arxiv.org/pdf/2104.08534) requires hypotheses on both domains. Generic uniqueness as in [Hu, Theorem 1.1](https://hexagonmath.org/pdf/2612.02166v2) or the [PC-8246 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/11134) need not cover a specified finite-dimensional family. The [PC-10299 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/14692) selects asymmetric near-disks by low Fourier modes and doublet gaps. No such completion or deformation argument is used here.

## 2. Halving and the obstacle equation

Enlarge the central class by taking nonnegative $\pi$-periodic $k$ with $\int_0^\pi k\,ds=\pi$, in $L^2$ for $b=0$ and $L^3$ for $b>0$. Put $\theta' = k$, $T=(\cos\theta,\sin\theta)$, $N=(\sin\theta,-\cos\theta)$ and let $X'=T$ with $X(s+\pi)=-X(s)$. The tangent is antiperiodic, so the primitive with this centering exists. This is a convex boundary traversed once. Indeed the displacement from each tangent line towards the interior first increases and then decreases to zero over one circuit, since the angle turns monotonically by $2\pi$. Equality away from the base point occurs only along the same straight face, with no retracing. The continuous tangent takes every direction. This also shows that flat intervals cause no problem.

Conversely, central symmetry of a smooth convex boundary pairs points at arclength distance $\pi$ preserving $k$. A central minimum exists. The disk bounds the minimizing energies, giving weak compactness in the indicated space. Fixing $\theta(0)=0$, the angles are equicontinuous and converge uniformly along a subsequence to the primitive of the weak limit. The area converges, and convexity gives lower semicontinuity of the integral.

On any smooth convex boundary of perimeter $2\pi$ there is an arc of length $\pi$ turning through $\pi$. The excess turn over $\pi$ changes sign after shifting the start by $\pi$. Complete each of the two halves by a half-turn about the chord midpoint as in BHT. Both completions belong to the enlarged central class, even if their curvature jumps. The original functional is the average of their functionals, by area additivity across the chord and doubling each curvature integral. Thus a smooth central minimizer is globally minimizing. Equality forces both completions to minimize. We will verify uniqueness across this cut in Section 7.

For a central minimizer set $g=|X|^2/2$. Under a mean-zero periodic curvature variation with primitive $\delta\theta$, area varies by

$$
 \delta A=\int X\times\delta T\,ds
 =\int X\cdot T\,\delta\theta\,ds=-\int g\,\delta k\,ds .
$$

The cross denotes the oriented determinant. The first equality follows by integration by parts in the area formula. The one-sided derivative toward every feasible curvature is nonnegative. Hence $f_b'(k)-\mu g$ equals a constant $-h$ on $\{k>0\}$ and is at least $-h$ elsewhere, almost everywhere. Indeed its average weighted by $k$ must equal its essential infimum, by testing normalized indicators on a period. First variations here only need the segment joining the minimizer to the test curvature, along which the energy is a polynomial and the tangent varies differentiably under the area integral. Write

$$
 q=\mu g-h,\quad
 K_b(q)=\begin{cases}0&q\le0,\\ (f'_b)^{-1}(q)&q>0,\end{cases}
 \qquad G_b(q)=\int_0^q K_b(v)\,dv .
$$

Thus $k=K_b(q)$ continuously, and $G_b=k^2/2+2bk^3/3$. We drop the subscript when unambiguous. Since $q'=\mu X\cdot T$ and $(\mu X\cdot N)'=k q'$, for a constant $\lambda$ we obtain

$$
 \mu X\cdot N=\lambda+G(q),\qquad
 q''=\mu-K(q)(\lambda+G(q)),\qquad
 (q')^2+(\lambda+G(q))^2-2\mu q=\text{constant}. \tag{3}
$$

The right side of the ODE is locally Lipschitz. A nonconstant periodic solution has simple turning points (nonzero second derivative) and reflects evenly at each. It runs monotonically from minimum to maximum in half a least period. If its minimum is zero, $q''=\mu$ there, and the positive-side analytic formulas for $K,G$ extend through zero, so $k$ is analytic with $k''=\mu$ there. Negative minima produce straight intervals.

We record compactness for later use. For $b\to0^+$ and $\mu\to\bar\mu\in[3,4]$, a sequence of central minimizers has a subsequence converging to a central minimizer at $(0,\bar\mu)$, with uniform convergence of $k$ and $C^2$ convergence of $q$. Indeed weak $L^2$ compactness and the preceding argument suffice for the lower bound after dropping the cubic term. A minimizer at $b=0$ has continuous bounded curvature by (3), hence gives the matching upper bound. The constants $h$ stay bounded since $X$ is bounded and $k$ takes value 1. Passing to a subsequence gives uniform convergence of $q$ and then $K_b(q)$, as the inverses converge uniformly on bounded intervals. Equation (3) gives convergence of $\lambda$ and of the derivatives. If the limit is circular then $q\equiv1$.

## 3. Only the two-period pattern can minimize

For $3(1+2b)<\mu\le4$ the disk fails to minimize. Use $\theta=s+\delta\sin 2s$ for small $\delta$. Identifying the plane with $\mathbb C$, write $T=e^{i\theta}=\sum T_m e^{ims}$. Then, summing over nonzero modes,

$$
 \sum |T_m|^2=\sum m|T_m|^2=1,\qquad
 A/\pi=\sum |T_m|^2/m,\qquad
 (2\pi)^{-1}\int k^2\,ds=\sum m^2 |T_m|^2 .
$$

Here $T_0=0$. These follow from unit speed, total turn, integration of $T$, and Parseval applied to $T'$. For the test, the side modes $-1,3$ have squared modulus $\delta^2/4+O(\delta^3)$ each and all other modes except 1 together have squared mass $O(\delta^4)$. The change of $J_{b,\mu}/\pi$ is $(2(1+2b)-2\mu/3)\delta^2+O(\delta^3)$.

For nonconstant $q$, the number $n$ of least periods around the boundary is even, since $\pi$ is a period. Thus $T$ has frequencies $m\equiv1\bmod n$, by the turn $2\pi/n$ in one period. The change from the disk of $J_{0,\mu}/\pi$ equals

$$
 \sum_m (m-1)\left(m-1-\mu(1/m+1/3)\right)|T_m|^2 ,
$$

subtracting $(2+\mu/3)(m-1)$ from the unreduced multiplier. If $n\ge4$ the only possible modes other than 1 have $m\le-3$ or $m\ge5$, with strictly positive multipliers for $0<\mu\le4$. Jensen's inequality makes the cubic increment nonnegative. This excludes $n\ge4$ even at the lower threshold. For $n=2$ the passage between successive extrema takes length $\pi/2$ and carries turn $\pi/2$, by reflection. We call $\mu$ the pressure.

## 4. Quadratic energy, no straight interval

First take $b=0$ and $\min q\ge0$, so $q=k$. Denote the extreme values by $C(1\pm t)$, $0<t\le1$. By (3), writing $k=C(1+t x)$ gives

$$
 D=\lambda/C^2+3/2+t^2/4,\quad
 d(x)=D+t x+t^2 x^2/4,\quad P=D-1+t^2/4,
 \qquad \mu=C^3P .
$$

Indeed evaluating the first integral at both ends gives $\mu$, then $(k')^2=C^4t^2(1-x^2)d(x)$. The turning points are simple and the speed does not vanish between them, so $d>0$ including the endpoints. With brackets denoting probability average against $dx/(\pi\sqrt{1-x^2})$ on $[-1,1]$, turn and length become

$$
 \left\langle(1+t x)d^{-1/2}\right\rangle=1/2,\qquad
 C=2\langle d^{-1/2}\rangle . \tag{4}
$$

The first equation determines $D$ analytically for $0\le t\le1$. On the region $d>0$ it is strictly decreasing in $D$. Jensen with probability weight $1+t x$ forces $D\ge4-5t^2/8$ and gives a left side at least $1/2$ at this lower bound, where $d>0$. At infinity the left side vanishes.

We show $\mu'(t)/t>0$ with a strictly positive limit at zero. Let $E$ be expectation with density proportional to $d^{-3/2}$ relative to the brackets, and set

$$
 a=-E[x]/t,\quad v=E[x^2],\quad H=E[d]=D-t^2a+t^2v/4 .
$$

In the pair $x,-x$ for $x>0$, the relative excess weight on $-x$ is $\tanh(\tfrac32\operatorname{arctanh}z)$ with $z=t x/(D+t^2x^2/4)$. It lies between $z$ and $3z/2$ by monotonicity and concavity of $\tanh$ on the positive axis. Hence

$$
 \frac{v}{D+1/4}\le a\le\frac{3v}{2D}.
$$

For the first equation of (4), after differentiation and multiplication by $2$, the terms independent of $D'$ have numerator
$2x d-(1+t x)(x+t x^2/2)=(2D-1)x+t x^2/2$
over $d^{3/2}$. Differentiating both equations gives

$$
 U=-D'/t=\frac{(2D-1)a-v/2}{1-t^2a}>0,\qquad
 \frac{C'}{Ct}=\frac{U+a-v/2}{2H}.
$$

In particular $27/8\le D\le D(0)=4$. We have $P<H$ since $a\le4/9$, and $3P-2H=D-3+t^2(3/4+2a-v/2)>0$. Consequently

$$
 \frac{\mu'}{C^3t}
 =\frac12+\left(\frac{3P}{2H}-1\right)U+\frac{3P}{2H}(a-v/2)
 \ \ge\ \frac12-\frac32(1/2-4/17)>0 . \tag{5}
$$

The functions $D,C,\mu$ are even analytic at zero by changing $x$ to $-x$, so the bound persists in the limit. The pressure increases from $3$ to $\mu_*(0):=\mu(1)$.

## 5. Quadratic energy, straight intervals

Keep $b=0$ and now allow $\min q\le0$. Set $M=\max q$, $p=\mu/M^3$, $l=\lambda/M^2$, and let $c$ be $(q')^2/M^4$ at $q=0$. Thus $c=0$ at first contact, and $c>0$ for a straight interval. On the increasing positive part use $x=q/M$. Equation (3) gives

$$
 l=2p+c-1/4,\qquad
 (q')^2/M^4=x(1-x)d(x),\qquad
 d(x)=2p+x(1+x)/4+c(1+1/x).
$$

In this section write $[\,\cdot\,]$ for probability average with $dx/(\pi\sqrt{x(1-x)})$ on $[0,1]$. Turn and the integral of $q''$ over the **entire** half-period give

$$
 [x/\sqrt d]=1/2,\quad B=[x^3/\sqrt d],\quad
 pM=l+B,\quad \mu=(l+B)^3/p^2 . \tag{6}
$$

Indeed $\mu\pi/2=\lambda\pi/2+\frac12\int k^3\,ds$ on that half-period. This form automatically includes the time spent below zero.

For any solution at $c\ge0$, (6) determines a unique positive $p$ all the way back to $c=0$, by strict decrease of the first average in both parameters and its vanishing as $p\to\infty$. All derivatives below extend continuously from the right at zero. The factors $x$ or $x^3$ cancel the possible $1/x$ in a first derivative for $p$ bounded away from zero. Put

$$
 a=\frac{[x d^{-3/2}]}{[d^{-3/2}]},\qquad
 V=[x^2(x-a)d^{-3/2}]\ge0 .
$$

The sign follows by covariance of two increasing functions under the normalized weight. Differentiation with respect to $c$ yields

$$
 p'=-\tfrac12(1+1/a),\qquad l'=-1/a,\qquad B'=V/(2a).
$$

We need the following elementary initial bounds, with decimals exact:

$$
 .336<p_0=p(0)<.337,\qquad a(0)>.397,\qquad .300<B(0)<.301 . \tag{7}
$$

**Rational check of (7).** At each endpoint $p=.336,.337$ put $z=1-2p-x(1+x)/4$, so $|z|\le r=1/3$. Replace $(1-z)^{-s}$ for $s=1/2,3/2$ by $\sum_{j=0}^{26} (s)_j z^j/j!$ with rising factorial. For either series the coefficient is at most $2j+1$, so the absolute remainder is bounded by

$$
 R=r^{27}\left(\frac{55}{1-r}+\frac{2r}{(1-r)^2}\right).
$$

For each integral below the outside factor has absolute value at most one. Averaging the polynomial by $[x^m]=\binom{2m}m/4^m$ (the substitution $x=\sin^2 u$) and allowing $\pm R$ gives the following outward bounds. The finite rational operations are reproduced in [verify.py](verify.py).

| $p$ | Quantity at $c=0$ | Bound |
|---|---|---|
| $.336$ | $[x/\sqrt d]$ | $\ge .5001522$ |
| $.337$ | $[x/\sqrt d]$ | $\le .4996436$ |
| $.336$ | $[(x-.397)d^{-3/2}]$ | $\ge .0012926$ |
| $.337$ | $[x^3/\sqrt d]$ | $\ge .3002884$ |
| $.336$ | $[x^3/\sqrt d]$ | $<.301$ |

At $c=0$ the weighted mean $a$ increases with $p$ since the ratio of new weight to old is increasing in $x$ for an increase of $p$. This proves (7), including the bracket for the unique root. At $c=0$ the quadrature is exactly (4) at $t=1$ in the new variable, with $M=2C$. In particular $3<\mu_*(0)<4$ by (6)–(7).

**Contact bounds.** The same polynomial estimates at $p=.33629898,.33629899$ bound the first average in (6) strictly above and below $1/2$, respectively. At the root this gives

$$
 .33629898<p_0<.33629899,\qquad
 .30048432<B(0)<.30048433,\qquad
 .36540298<Y_0=[x^2/\sqrt d]<.36540300 .
$$

For the last two brackets use the larger $p$ for the lower bound and the smaller $p$ for the upper. At this zero-minimum profile integration of $\mu X\cdot N=\lambda+k^2/2$ gives

$$
 \frac{A_*(0)}{\pi}=\frac{l M^2+M Y_0}{\mu_*(0)} ,
$$

where $A_*(b)$ denotes the contact area at perimeter $2\pi$. Indeed $\int X\cdot N\,ds=2A$ and the four equal quarter integrals of $k^2$ are each $\pi M Y_0$. Using $l=2p_0-1/4$, $M=(l+B(0))/p_0$ and (6), interval substitution gives

$$
 3.342812<\mu_*(0)<3.342814,\qquad
 .819468<A_*(0)/\pi<.819470 .
$$

All decimals here denote rational endpoints. The pressure bracket refines the numerical indication in BHT §6. The existence argument below identifies this profile with the minimizing one.

**Propagation.** We claim $a>.397$ everywhere along (6). Up to a putative first equality, for $c>0$ let $D_0(x)=2p_0+x(1+x)/4$ and $F=c^{-1}\int_0^c a(v)^{-1}\,dv\le1/.397$. Then

$$
 \frac{d(x)}{D_0(x)}=1+c\,\frac{1/x-F}{D_0(x)} .
$$

The ratio decreases on $(0,1]$. The derivative has the sign of $-D_0+(F x^2-x)D_0'$. For $Fx\le1$ this is negative. For $Fx\ge1$ the latter expression is increasing since its derivative is $(2Fx-2)D_0'+(Fx^2-x)D_0''\ge0$. Even at 1 it is at most $-2(.336)-1/2+(1/.397-1)3/4<0$. The new weight relative to the initial one thus increases in $x$, so $a\ge a(0)$, ruling out the equality. Both uses of weight ratios follow by the same covariance inequality as above.

Finally $\mu'>0$ in (6) is equivalent to $2(l+B)(1+a)>3p(2-V)$, since $l+B=pM>0$. The excess is bounded below by

$$
 2(2p+.050)(1+.397)-6p
 \ \ge\ 2(2\cdot .337+.050)(1+.397)-6\cdot .337
 =107/125000>0 . \tag{8}
$$

Thus every straight interval requires pressure strictly above contact, with a strictly positive right derivative at contact. Together with Sections 2–4, this proves central uniqueness at $b=0$ for $3<\mu\le\mu_*(0)$, and uniqueness of the disk at $\mu=3$. Existence gives a minimum, and the quadratures fix the extrema and $\lambda$, hence the entire $q$ up to phase by (3).

## 6. Continuing the family to positive cubic weight

We give the continuation argument in detail because an ordinary turning-point computation on strictly positive curvature alone could miss competing minimizers with straight sides.

### 6.1. Nonnegative minimum of $q$

Write $q_\pm=C(1\pm t)$, $q=C(1+t x)$ and $\lambda=C^2(D-3/2-t^2/4)$. Here $C$ is the midpoint of the extreme $q$ values, even for $b>0$. Use the analytic inverse of $k+bk^2$ near the compact nonnegative range of interest, including its analytic extension at zero, for the following formulas only. Put $W(q)=(\lambda+G_b(q))^2$. Define

$$
 2\mu=\frac{W(q_+)-W(q_-)}{q_+-q_-},\qquad
 R(q)=\frac{\operatorname{chord}_{[q_-,q_+]}W(q)-W(q)}
 {(q-q_-)(q_+-q)} ,
$$

where the chord is linear interpolation in $q$. These divided differences are analytic through coinciding nodes, by Taylor series or integration of the derivatives over simplices. By (3), $(q')^2=(q-q_-)(q_+-q)R(q)$. Impose, with the brackets of Section 4,

$$
 \left\langle K_b(q)R(q)^{-1/2}\right\rangle=1/2,\qquad
 \left\langle R(q)^{-1/2}\right\rangle=1/2 . \tag{9}
$$

At $b=0$, $R=C^2d$ is uniformly positive on the compact branch, and (9) reduces to (4). The first row then depends on $D,t$ only and has strictly negative $D$ derivative. The second has strictly negative $C$ derivative at fixed $D,t$. Thus the analytic implicit function theorem gives $D,C$ and pressure $\mu_b(t)$ along $0\le t\le1$ for all sufficiently small $b$, with local uniqueness in a neighborhood of the original graph. Compactness gives uniform neighborhoods by a finite cover and uniqueness on overlaps (equivalently use the uniformly invertible Jacobian along the graph).

At $t=0$ the equations give $K_b(C)=1$ and $R(C)=W''(C)/2=4$. Hence $1+(\lambda+G_b(C))/(1+2b)=4$ and $\mu_b(0)=3(1+2b)$. The pressure is even analytic near $t=0$, since changing the sign of $t$ exchanges the endpoints and changes $x$ to $-x$ in the averages. Therefore $\partial_t\mu_b(t)/t$ extends continuously to zero, and stays strictly positive on the compact interval for small $b$ by (5). Set

$$
 \mu_*(b)=\mu_b(1).
$$

Shrinking the range of $b$ keeps $\mu_*(b)<4$.

### 6.2. Negative minimum of $q$ near contact

Now use $M=\max q$, $p=\mu/M^3$, $c=(q')^2/M^4$ at $q=0$, with $c\ge0$. The positive arc starts at zero and ends at $M$. To respect the sign in (3), set

$$
 2\lambda G_b(M)=M^4(c+2p)-G_b(M)^2,\qquad
 S(x)=c+2p x-\frac{2\lambda G_b(Mx)+G_b(Mx)^2}{M^4} .
$$

Then $(q')^2=M^4 S(x)$ on this arc, with $x=q/M$. Near the contact values at $b=c=0$ we have $S(x)=(1-x)U(x)$ with $U$ analytic in all variables including $x\in[0,1]$. Here $U(0)=c$ and $U(x)\ge d_1(c+x)$ uniformly for some $d_1>0$, since at the base point $U(x)=x(2p_0+x(1+x)/4)$ and $(U(x)-c)/x$ extends analytically. In particular the first derivatives of $U$ are bounded.

For a function $\phi$ of $q$ put

$$
 I(\phi)=\frac1M\int_0^1 \frac{\phi(Mx)}{\sqrt{S(x)}}\,dx .
$$

Turn and integrated acceleration in (3) require

$$
 I(K_b)=\pi/2,\qquad
 p M^3\pi/2=\lambda\pi/2+I(K_b G_b) . \tag{10}
$$

The integrals only use the positive arc. The pressure term on the left of the second equation uses the whole half-period, including any negative part. Conversely once the turn is fixed this identity fixes the half-period, since both endpoint velocities vanish and $\mu>0$.

For these two integrands the numerators and their parameter derivatives vanish at least linearly in $x$ at zero. Differentiating once under the integral, even in $c$, costs at most a constant times $x^{-1/2}(1-x)^{-1/2}$. Thus (10) is $C^1$ up to $c=0$ from the right. A $C^1$ extension to negative $c$ for the implicit function theorem is obtained for each left-minus-right expression $F$ by $2F(0)-F(-c)$ there, holding the other variables fixed.

At $b=0$ these equations are precisely (6), after division of the second by $\pi M^2/2$. The first has strictly negative derivative in $p$ and is independent of $M$. The second in reduced form $pM-l-B=0$ has derivative $p>0$ in $M$. We obtain a unique nearby $C^1$ branch $p,M$ in $(b,c)$. At $c=0$ its pressure equals $\mu_b(1)$ since the solution of (9) at $t=1$ satisfies (10) by integration of (3). Explicitly, the positive radicand between the two simple zeros defines the half-orbit by separation of variables and differentiation recovers (3). By (8) the derivative $\partial_c(pM^3)$ at $(0,0)$ is strictly positive. It remains positive for small $b,c\ge0$. A nearby solution with $c>0$ thus has pressure **above** $\mu_*(b)$.

### 6.3. Global exclusion of other minimizing branches

If minimizers in (1) escaped these arguments for arbitrarily small $b>0$, take such a sequence with $b\to0$ and convergent pressures. Section 2 gives convergence to a quadratic minimizer in the closed range $[3,\mu_*(0)]$. Each member has $n=2$ by Section 3.

- If $\min q<0$ along a subsequence, the limit has minimum zero by the quadratic classification, so is the contact solution. The maxima and pressures converge, and $c\to0$ by $C^1$ convergence at crossings or by the first integral. This contradicts Section 6.2.
- Otherwise the parameters of (9) converge along a subsequence to the original graph, since the extrema and $\lambda$ converge. In the possible circular limit $\mu=3$, $q=1$, $\lambda=5/2$, so $C=1$, $D=4$, $t=0$. Local uniqueness and strict pressure increase give exactly the branch of Section 6.1.

Consequently for all sufficiently small $b$ every central minimizer at a pressure in (1) has the same extrema, $\lambda$ and profile up to phase. Existence from Section 2 ensures the branch represents genuine minimizers throughout. For construction, solve (9) and $\mu_b(t)=\mu$, start (3) at the maximum with zero velocity, and integrate $k=K_b(q)$ to get the tangent angle and then the curve. The period and turn enforce closure. The only zeros of curvature occur at $t=1$ and have the order claimed in Section 2.

## 7. Recovering arbitrary competitors and separating the examples

For a smooth convex competitor attaining the minimum, both half-turn completions in Section 2 are central minimizers. On both open halves the original curvature satisfies the same analytic equation

$$
 (k+bk^2)''+k(\lambda+k^2/2+2bk^3/3)=\mu . \tag{11}
$$

The parameters agree by central uniqueness and the branch formulas. The original boundary is smooth, so the two pieces have matching values of $k,k'$ at the cuts. Since $1+2bk>0$, uniqueness of the initial value problem gives one continued periodic profile. Integration determines the boundary up to isometry. This proves global uniqueness in the required class, without imposing a symmetry on that class.

No nonconstant solution of (11) for $b>0$ can also satisfy an ordinary quadratic elastica equation $k''=\nu-\eta k-k^3/2$. Otherwise $(k')^2=\text{constant}+2\nu k-\eta k^2-k^4/4$. Substitution in (11) gives a polynomial identity on an interval of $k$ with fourth-degree coefficient $-b-b/2+2b/3=-5b/6$, impossible. If a profile were shared by two different $b$ values, eliminating their cubic-energy terms by a linear combination would give just such a quadratic equation. At fixed $b$, (11) fixes $\lambda,\mu$ separately since $k$ is nonconstant.

For completeness, a noncircular ellipse with semiaxes $a>d>0$ has $k=ad/Y^{3/2}$ where $Y=a^2\sin^2 u+d^2\cos^2 u$ in eccentric anomaly $u$, and $ds/du=\sqrt Y$. Hence

$$
 (k')^2=9k^2(Y-d^2)(a^2-Y)/Y^3 .
$$

Substitute $Y=(ad/k)^{2/3}$. This expression is real analytic for $k>0$ and is $o(k)$ at zero, also after multiplication by $(1+2bk)^2$. But (3) would give

$$
 (1+2bk)^2(k')^2=\text{constant}+2\mu(k+bk^2)
                 -(\lambda+k^2/2+2bk^3/3)^2 .
$$

An identity on the curvature interval continues to all positive $k$. Taking the limit forces the constant term on the right to vanish, but the linear coefficient $2\mu$ is nonzero. Thus these examples are nonelliptical.

Finally, at each fixed $b$ area decreases strictly with pressure on (1). Comparing the two minimizing inequalities gives nonincrease, with equality forcing a common minimizer, just excluded. The curves and their areas are continuous in $(b,t)$ by (9), (3) and continuous dependence, including the disk limit at $t=0$. Section 5 shows $A_*(0)<.819470\pi$, hence $A_*(b)<.819470\pi$ for all sufficiently small $b$. Every area in $[.819470\pi,\pi)$ therefore occurs for every such $b$. Under the common dilation to perimeter $L$ this gives exactly the stated range of ratios as a sufficient condition. Distinct profiles have distinct spectra by (2) and uniqueness. This proves the parameter assertions and completes the partial result.
