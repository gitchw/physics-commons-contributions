# Rigidity from maximal marked billiard lengths at higher odd harmonics

## 1. Results

Consider the tables in [Physics Commons PC-8849](https://openrsi.foundation/openrsi-physics/commons/p/PC-008849/), with regular $C^3$ boundary and strictly positive curvature. Denote the maximal total length with reduced label $p/q$ by $M_{p,q}$, and put $M_q=M_{1,q}$. In particular $M_2$ is twice the diameter. Congruence allows reflections. Normalize perimeter to $2\pi$, write $\theta$ for outward normal angle and write $\rho=1+r$ for the radius of curvature. Define

$$
 \langle z\rangle=\frac1{2\pi}\int_0^{2\pi}z(\theta)\,d\theta,
 \qquad G=9(1-\langle\rho^{1/3}\rangle).
$$

**Theorem 1.** For each odd integer $k\ge3$ there are the following real analytic, nonelliptic reference tables for all sufficiently small $e>0$.

* There is a branch $D_{k,e}$ with $G=e^2/2$ and $r=-e\cos(k\theta)+O_k(e^2)$.
* There is also a family $D^{\rm w}_{k,e,t}$ of width two, with $-1\le t\le1$, the same $G$ and leading term, and pairwise noncongruent members as $(e,t)$ varies.

Both constructions are specified in Section 4. The estimates hold in $H^1$ for $r$. Each reference has rotation group of exact order $k$ and reflections. None has a finite Fourier expansion of its support in normal angle.

**Every deformation through any such table with fixed maximal marked lengths consists of congruent tables.** The other tables need only be positively curved and $C^3$. We impose no symmetry or Fourier restriction on the deformation. In fact let $D$ be a reference and let $B$ be any comparison table. It suffices that

$$
 \begin{aligned}
 M_q(B)-M_q(D)&=o(q^{-4}) &&\text{along some unbounded sequence},\\
 M_j(B)&\le M_j(D) &&(2\le j<k),\\
 M_k(B)&\ge M_k(D).
 \end{aligned} \tag{1}
$$

For the width family impose in addition

$$
 M_{(q-1)/2,q}(B)-M_{(q-1)/2,q}(D)=o(q^{-1})
 \quad\text{along some unbounded sequence of odd }q . \tag{2}
$$

Then $B$ and $D$ are congruent. The first line of (1) already forces equal perimeter, so a common scaling suffices. For the width family, even $j>2$ in (1) may be omitted. For $t=0$ one can omit (2).

**Theorem 2.** In the first construction one can add a penalty
$e\sum_{q\ge2} b_q M_q/c_q$, where $c_q=2q\sin(\pi/q)$, to the objective in Section 4, for *any* nonnegative sequence with sufficiently small sum, including infinite support. The resulting references have $C^{4,1}$ boundary. The same rigidity holds with the additional test

$$
 \sum_{q\ge2} b_q M_q(B)/c_q\ \le\ \sum_{q\ge2} b_q M_q(D)/c_q. \tag{3}
$$

The bounds on $e$ and $\sum b_q$ for rigidity depend only on $k$. At fixed $k$ and for every $m\ge1$, for all sufficiently small fixed $e>0$ there is a continuous $m$-parameter box of pairwise noncongruent such references with the **same perimeter and $G$**, using weights at $k,2k,\ldots,mk$. These particular examples have no finite Fourier cutoff. We do not claim injectivity for arbitrary sequences.

**Weaker tests along paths.** In both theorems, along a Hausdorff-continuous path of $C^3$ tables one can drop the separate lower test at $k$ in (1) while keeping all other required tests against the initial reference. Thus the analytic branch $D_{k,e}$ needs only the grazing comparison and $k-2$ one-sided bounds for the entire deformation. See Section 7.2.

Sections 5–6 give a stability estimate and a version for general nearby profiles with a stationarity error. Section 7 proves the parameter assertions and exhibits actual analytic deformations through $D_{k,e}$ that preserve the three grazing coefficients used here. Thus an argument using only those coefficients would fail even locally on this branch.

The point of using odd order is that every smaller count sees at least three distinct phases after rotation. A maximizing polygon provides a supporting linear functional at each of its rotated copies. The resulting inequalities restrict the directions in which the second curvature energy can decrease. No differentiable tracking of the best polygon, preservation of a lower critical value or membership in an integrable family is needed.

## 2. The inputs obtainable from maxima

### 2.1 Support and polygons

Write $N=(\cos\theta,\sin\theta)$, $T=N'$ and $h$ for support. The boundary is $X=hN+h'T$, with $X'=\rho T$, $\rho=h+h''$ and $ds=\rho\,d\theta$. A $C^3$ boundary gives $\rho\in C^1$ by inversion of normal angle. With translations removed and perimeter $2\pi$, write

$$
 h=1+Jr,\qquad (Jr)_n=\frac{r_n}{1-n^2}\quad (|n|\ge2),
 \qquad r_0=r_{\pm1}=0, \qquad r_n=\langle r e^{-in\theta}\rangle .
$$

Here $Jr$ has no other modes. Conversely $\rho>0$ in this parametrization gives a strictly convex closed curve since the normal turns once and every linear projection attains its maximum at the corresponding normal. The map $J:H^1\to H^3$ is bounded.

A longest ordered inscribed $j$-gon has distinct vertices by the strict gain on splitting a nonzero chord. At a maximum stationarity gives equality of tangential velocity components and hence reflection. Conversely a once-around ray gives such a polygon. We use the support generating function of [Baranzini, Bialy and Sorrentino, §3.1.1](https://arxiv.org/pdf/2509.06915) with the positive length sign, including $j=2$. For nondecreasing angles $x_i$ with $x_{i+j}=x_i+2\pi$ define

$$
 L_x(h)=\frac{2}{c_j}\sum_{i=0}^{j-1}
 \sin\frac{x_{i+1}-x_i}{2}\ h\left(\frac{x_i+x_{i+1}}2\right),
 \qquad m_j(h)=M_j/c_j=\max_x L_x(h). \tag{4}
$$

Indeed $T(x_i)-T(x_{i+1})$ points along the mid-angle normal with magnitude twice the displayed sine, with zero terms allowed. Using the support points for these directions and summing by parts gives the projection of the successive ordered sides on the directions $T(x_i)$, divided by $c_j$. This is at most the normalized maximal perimeter. Conversely the oriented edges of a longest polygon have ordered directions turning once. Taking their projections onto themselves and then replacing each vertex by a support point can only increase the sum. The doubled segment gives the same identity.

The function $m_j$ is convex and 1-Lipschitz in uniform support norm, since $L_x$ is a positive measure of mass at most one by concavity. At the disk equality requires equal gaps. Thus for fixed $j$, any maximizing list as $h\to1$ has a subsequence converging modulo a turn to a regular one. At such a limit

$$
 L_x(z)=\frac1j\sum_{i=0}^{j-1} z(\alpha+2\pi i/j)
       =\sum_{\ell\in\mathbb Z} z_{\ell j} e^{i\ell j\alpha} . \tag{5}
$$

We only use the Fourier expression for functions with absolutely converging series.

### 2.2 Grazing at low regularity

Set

$$
 dx=\rho^{1/3}d\theta,\quad L=\int dx,\quad v=\frac{d\theta}{dx}=\rho^{-1/3},
 \quad y=\rho^{-1/6},\quad
 U=\langle y^2+32(y')^2\rangle
   =\left\langle\rho^{-1/3}+\frac89\rho^{-7/3}(\rho')^2\right\rangle.
$$

Primes here denote normal-angle derivatives. With $P$ the perimeter, the two facts needed are

$$
 M_q=P-\frac{L^3}{24q^2}+o(q^{-3}),\quad
 \liminf q^4\left(M_q-P+\frac{L^3}{24q^2}\right)
 \ge \frac{L^4}{1920}\,2\pi U. \tag{6}
$$

For $C^4$ the liminf is a limit with equality. All limits in (6) are for $q\to\infty$. These are the first curvature integrals in the classical grazing expansion. We give the averaged argument at $C^3$ since the direction of the inequality matters.

For an interval in $x$ centered at $x$ of length $a$, put $V=v^{-2}=ds/dx$, $\phi(t)=\theta(x+t)-\theta(x)$ and integrate for $|t|\le a/2$. Its arc length minus chord is

$$
 D(x,a)=\int V(x+t)(1-\cos\phi(t))\,dt
  -\frac{(\int V(x+t)\sin\phi(t)\,dt)^2}{2aV(x)}+o(a^5).
$$

The component along the central tangent is $aV(x)+o(a)$, and the sine integral is $-a^3 v_x/(8v^2)+o(a^3)$ by expansion through $t^2$. Thus the norm expansion gives the formula. Uniformly $D=a^3/24+o(a^4)$ by odd cancellation. To get the next term after integration in $x$, put $z=x+t$, $W_t(z)=\int_0^1 v(z-st)\,ds$. The quadratic cosine term uses

$$
 \int_0^L (W_t/v)^2 dz=L+\frac7{12}t^2\int_0^L(v_x/v)^2 dx+o(t^2).
$$

In fact $(W_t-v)/t\to -v_x/2$ uniformly. The cross term uses periodicity and

$$
 \int \frac{v(z-d)-v(z)}{v(z)}\,dz
 =-\int_0^d\int\frac{v_x(z)}{v(z+r)}\,dz\,dr
 =\frac{d^2}{2}\int(v_x/v)^2dx+o(d^2).
$$

Averaging $d=st$ and doubling gives $1/3$, and the square gives $1/4$. Since $\int t^4dt=a^5/80$, in units $a^5/1920$ the quadratic, quartic and projection corrections give respectively $7\int(v_x/v)^2$, $-\int v^2$ and $-15\int(v_x/v)^2$. Now $\int (v^2+8(v_x/v)^2)\,dx=2\pi U$. Hence

$$
 \int_0^L D(x,a)dx=La^3/24-2\pi U a^5/1920+o(a^5).
$$

The optimal total deficit is at most the mean over translates of the equal grid, proving the liminf in (6).

For the leading equality, the equal grid implies $\max a_i=H=o(1)$ for the optimal steps by strict arc excess and compactness, and $\sum a_i^3=O(q^{-2})$. With $a=L/q$,

$$
 \sum a_i^3-qa^3=\sum(a_i-a)^2(a_i+2a)=o(Hq^{-2})
$$

by optimality and the uniform fourth-order remainder. A largest step $H\ge2a$ would contribute at least $H^3/4$, which is impossible eventually. This proves the first estimate in (6). At $C^4$, $v\in C^2$ and symmetric expansion yields $D=a^3/24+f(x)a^5+o(a^5)$ with continuous $f=-v_{xx}/(240v)-v^2/1920$, $\int f=-2\pi U/1920$. Indeed the coefficient of $t^4$ in $V(x+t)(1-\cos\phi(t))$ is $5(v_x/v)^2/8-v_{xx}/(3v)-v^2/24$. After integration, the first term cancels the squared projection correction. The cubic excess is then $O(q^{-4})$, so $\max|a_i-a|=O(q^{-3/2})$. Consequently the fifth-order sum equals $a^4(\int f+o(1))$ by midpoint Riemann sums, both on the optimal and equal grids. Nonnegative cubic excess and optimality give equality in the limit.

It follows that the first line of (1) gives equal $P,G$ and **$U(B)\le U(D)$**. Only this direction is available from (6) at the comparison regularity.

### 2.3 The other end of the marked interval

At perimeter $2\pi$ the mean width is two, and the largest width equals the diameter by maximizing projected separations. Thus $M_2\le4$ forces constant width two. In these coordinates this is equivalent to $r(\theta+\pi)=-r(\theta)$, by applying $1+\partial_\theta^2$ to the support or inverting it. For such tables put

$$
 B_0=\langle\sqrt{1-r^2}\rangle,\qquad K=1-B_0-G/2.
$$

We claim that for odd $q\to\infty$,

$$
 q(2q-M_{(q-1)/2,q})\ \longrightarrow\ \pi^2 B_0^2/4 . \tag{7}
$$

In fact $X(\theta+\pi)=X(\theta)-2N(\theta)$ and only opposite normals realize a diameter. For the latter assertion a diameter must maximize projection in its own direction at one end and minimize it at the other. For a forward step $\pi+d$ the chord vector is
$-2N(\theta)-\int_0^d \rho(\theta+\pi+s)T(\theta+s)\,ds$.
Its squared length is $4+(\rho_-^2-2\rho_-)d^2+o(d^2)$, $\rho_-=1-r(\theta)$. The deficit from two is therefore $(1-r^2)d^2/4+o(d^2)$ uniformly.

Let $F'=\sqrt{1-r^2}>0$, so $F(\theta+\pi)-F(\theta)=H=\pi B_0$. The deficit is $(1+o(1))u^2/4$ with $u=F(\theta+\pi+d)-F(\theta)-H$. Maximize the sum of chords on forward lists with increments in $[0,2\pi]$ and total $(q-1)\pi$. Then $\sum u_i=-H$. Equal increments $H-H/q$ in $F$ close with the desired winding and give total deficit $(1+o(1))H^2/(4q)$. At any maximizing list all steps then approach $\pi$ uniformly by the diameter characterization. The list is interior, so stationarity gives reflection at every vertex and the maximum is the marked length (the label is reduced). Cauchy–Schwarz gives $\sum u_i^2\ge H^2/q$, proving (7). At the disk the exact length $2q\cos(\pi/(2q))$ has this limit.

Thus (2) determines $K$ given $G$ and constant width. On the odd-frequency subspace,

$$
 G=\langle r^2+\tfrac{10}{27}r^4\rangle+O(\|r\|_{H^1}^6),\qquad
 K=-\tfrac{13}{216}\langle r^4\rangle+O(\|r\|_{H^1}^6). \tag{8}
$$

Both expansions are analytic on a small $H^1$ ball. The quartic term will distinguish an extra direction on the constraint surface.

## 3. Inequalities from cyclic copies

The following estimate works at every odd order, including composite orders. Let $w$ be real in $H^1$, with modes $0,\pm1$ absent. Write $z=Jw$ and put

$$
 X_-^2=\sum_{2\le j<k}(k^2-j^2)|w_j|^2,\qquad
 X_+^2=\sum_{n>k}(n^2-k^2)|w_n|^2 .
$$

Suppose that for each $2\le j<k$ there is some $\alpha_j$ such that

$$
 \sum_{\ell\in\mathbb Z} z_{\ell j}
    \exp(i\ell j(\alpha_j+2\pi s/k))\le0
 \quad (s=0,\ldots,k-1). \tag{9}
$$

Also suppose that

$$
 k |w_k|\le \sqrt{7/240}\,X_+ . \tag{10}
$$

**Lemma.** These assumptions imply $X_-<X_+$ if $X_+>0$, and $w=0$ if $X_+=0$.

**Proof.** For each row put $g=\gcd(j,k)$, $h=k/g$, $a=j/g$. Thus $h\ge3$ is odd, $1\le a<h$ and $\gcd(a,h)=1$. The modulus of any discrete Fourier coefficient of a nonpositive list is at most the absolute mean. Apply this to frequency $j$ modulo $k$ in (9). The coefficient selects $\ell\equiv1\bmod h$ and the mean selects $\ell\equiv0\bmod h$. Since $1$ and $-1$ are distinct modulo $h$, isolating $\ell=1$ gives

$$
 |w_j|\le \sum_{\ell\ge h-1} c_\ell\,\ell^{-2}|w_{\ell j}|,\qquad
 c_\ell=
 \begin{cases}
  2& h\mid \ell,\\
  1& \ell\equiv 1,-1\bmod h,\\
  0&\text{otherwise}.
 \end{cases} \tag{11}
$$

Indeed $(j^2-1)/((\ell j)^2-1)\le \ell^{-2}$. No cancellation of unknown phases is required.

Multiply each row by $\sqrt{k^2-j^2}$ and take the Euclidean norm of the rows. Split the right side into frequencies below, equal to, and above $k$.

Below $k$, only $a=1,\ell=h-1$ contributes. The index is $k-j$, different for different rows. The squared weight relative to the corresponding entry in $X_-$ is

$$
 \frac{h^2-1}{(h-1)^4(2h-1)}\le\frac1{10}
$$

by monotonicity for $h\ge3$.

At $k$ only $a=1,\ell=h$ contributes. The squared norm relative to $k|w_k|$ is at most $4\sum_{h\ge3,\ h\ {\rm odd}} h^{-4}\le 2/27$, by the first term plus the integral with spacing two.

Above $k$, Cauchy–Schwarz bounds each squared row by $S_{h,a}X_+^2$, with

$$
 S_{h,a}=\sum_{\ell\ge h-1,\ \ell>h/a}
 \frac{c_\ell^2((h/a)^2-1)}{\ell^4(\ell^2-(h/a)^2)} .
$$

Each pair $(h,a)$ occurs at most once for fixed $k$. For $a=1$, bound $\ell^2-h^2\ge2h$ and $\sum_{\ell>h}\ell^{-4}\le1/(3h^3)$. This gives $S_{h,1}\le2/(3h^2)$, summing to at most $5/27$ over odd $h\ge3$. For $a\ge2$ we have $h/(a\ell)\le3/4$ and $c_{h-1}=1$. Hence

$$
 S_{h,a}\le \frac{16}{7}((h/a)^2-1)
 \left((h-1)^{-6}+\tfrac45(h-1)^{-5}\right).
$$

For $h=3,a=2$ this is $13/112$. For odd $h\ge5$, sum over $a$ using $\sum_{a\ge2} a^{-2}\le3/4$ and $h/(h-1)\le5/4$. The total for these $h$ is at most

$$
 \frac{16}{7}\frac34\frac{25}{16}
 \left(\frac14+\frac45\right)
 \sum_{d=4,6,\ldots} d^{-3}\le\frac{45}{512},
$$

using $4^{-3}+\frac12\int_4^\infty x^{-3}dx=1/32$.

Together the bounds imply

$$
 X_-\le \sqrt{1/10}\,X_-+
 \left(\sqrt{\tfrac{2}{27}\tfrac7{240}}+
 \sqrt{\tfrac5{27}+\tfrac{13}{112}+\tfrac{45}{512}}\right)X_+ . \tag{12}
$$

The three coefficients are strictly below $317/1000,47/1000,624/1000$, respectively, whose sum is $988/1000$. This proves the lemma, using (10) for the zero case. $\square$

For even $k\ge4$ the row $j=k/2$ would conflate a mode with its conjugate. In fact a pure sine at that frequency, with $\alpha_j=0$ for all rows, gives zero in (9) for every $s$, satisfies (10), and has $X_->0=X_+$. This disproves the even-order estimate only. The billiard question for such orders is separate.

## 4. Constructing the references

Use the real Hilbert space $\mathcal H$ of $H^1$ functions with modes $0,\pm1$ absent. For the width construction restrict it further to odd frequencies. Write

$$
 V=U+tK,\qquad R_b(r)=\sum_{q\ge2} b_q m_q(1+Jr).
$$

The $K$ term is used only on the width space, where $b=0$. In the other construction take $V=U$. Use the maximum in (4) to extend each $m_q$ to all continuous support arguments, even outside the convexity region. The series defines a convex function with Lipschitz bound $\|b\|_1\|J\Delta r\|_\infty$ by (4). Let $f=-\cos(k\theta)$ and set

$$
 \alpha_n=(2+8n^2)/9 .
$$

The quadratic parts of $G$ and $V-1$ are, respectively,

$$
 \langle r^2\rangle,\qquad
 \left\langle \tfrac29 r^2+\tfrac89 (r')^2\right\rangle
 =\sum_n\alpha_n|r_n|^2 . \tag{13}
$$

The functions are analytic on a small ball by the one-dimensional Sobolev algebra property, uniformly for $|t|\le1$.

### 4.1 Minimization in the symmetry class

Let $\mathcal H_k$ be the subspace fixed by reflection about zero and translation of angle by $2\pi/k$. In this space choose $r=e v$ near $ef$ by minimizing

$$
 V(r)+eR_b(r)\qquad\text{subject to}\qquad G(r)=e^2/2 . \tag{14}
$$

Here "near" means a fixed small ball in the following coordinates. Write $v=a f+z$ with $z\in\mathcal H_k$ orthogonal in $L^2$ to $f$. Solve $G(ev)/e^2=1/2$ for $a=a(e,z)$ near one. Analyticity at zero follows from (13) and the implicit function theorem. At $e=0$ we have $a=(1-2\langle z^2\rangle)^{1/2}$. After subtracting constants and dividing (14) by $e^2$, the smooth part at zero is

$$
 \alpha_k/2+\sum_{|n|>k}(\alpha_n-\alpha_k)|z_n|^2 .
$$

This is uniformly strongly convex in the $H^1$ norm. The same lower Hessian bound, reduced by a fixed factor, holds on a small closed $z$ ball for all sufficiently small $e$. The scaled penalty is
$[R_b(e v(e,z))-R_b(0)]/e$. It has Lipschitz constant $O_k(\|b\|_1)$ in $z$. Its value at a midpoint is bounded above by the mean of the endpoint values plus $C_k\|b\|_1\|z_1-z_2\|_{H^1}^2$. Indeed the midpoint defect of the smooth map $z\mapsto v(e,z)$ is bounded by a constant times this squared distance, and $R_b$ is convex before composition.

For sufficiently small $\|b\|_1$ there is still a uniform strong midpoint inequality. A minimizing sequence is Cauchy by that inequality, and quadratic growth of the smooth part away from zero with gradient $O_k(e)$ at zero puts the unique minimum in the interior. We obtain

$$
 v=f+O_{H^1,k}(e+\|b\|_1). \tag{15}
$$

The minimizer depends continuously on the weights by uniform convergence of objectives and quadratic growth. When $b=0$ it is analytic in $e$ and in the applicable parameter $t$ by the analytic implicit function theorem for the gradient, whose derivative at zero is an isomorphism on the $z$ space. Its nonzero real negative coefficient at $k$ makes the rotation group exactly of order $k$. An isometry between centered copies acts orthogonally, since eliminating the first support harmonic fixes translations. In particular odd $k$ excludes any ellipse.

### 4.2 Stationarity on the ambient space

There is a scalar $\lambda=\alpha_k+O_k(e+\|b\|_1)$ and a continuous linear functional $p$ such that, at the constructed $r$,

$$
 D(V-\lambda G)(r)=-e p,\quad
 p(d)\le R_b(r+d)-R_b(r),\quad
 |p(d)|\le\|b\|_1\|Jd\|_\infty
 \quad(d\in\mathcal H). \tag{16}
$$

Indeed on the tangent space $\ker DG(r)$ in $\mathcal H_k$, differentiation of (14) along a constraint curve gives $-DV(r)[d]/e\le R_b'(r;d)$ with the right directional derivative. The latter is sublinear by convexity and finite by the Lipschitz bound. The curve's higher order error is immaterial by the same bound. The dominated extension theorem gives a linear functional on $\mathcal H_k$ with the same domination. The remaining smooth linear functional $DV+ep$ vanishes on that tangent space, hence is $\lambda DG$. Evaluate on $f$ using (13) and (15), with $DG(r)[f]/e$ close to one, to get the stated estimate. Extend $p$ to all of $\mathcal H$ by applying it to the average of $d$ over the rotations and reflections fixing $r$ used above. The smooth derivatives at $r$ are invariant and convexity gives $R_b(r+\operatorname{avg} d)\le R_b(r+d)$. This proves (16) even with ties. In the width case the ambient space here is the odd subspace, since the diameter test enforces that restriction.

### 4.3 Regularity

We detail the regularity needed to use (6) on the references. Write the smooth functional $V-\lambda G$ as

$$
 \langle A(r)(r')^2+C(r)\rangle,\qquad A(r)=\tfrac89(1+r)^{-7/3},
$$

where $C$ collects the zero-order terms. In the width case replace both scalar functions by their even parts, which leaves the integral unchanged on the odd subspace. They are analytic near zero with $A>0$. Its variational derivative in mean pairing is

$$
 Z=-2A(r)r''-A'(r)(r')^2+C'(r). \tag{17}
$$

Products with $r''\in H^{-1}$ are defined by the $H^1$ algebra. In the width case $Z$ has odd frequencies only. If $b=0$, (16) makes $Z$ a combination of the excluded low modes, in fact constant by symmetry. If $b\ne0$, the bound in (16) represents $p$ as integration of $Jd$ against a finite signed measure by extension to continuous functions. Consequently $(1+\partial_\theta^2)Z$ is a finite measure plus low harmonics. On $|n|\ge2$ inversion gives coefficients $O(n^{-2})$, so $Z$ is continuous, and then $Z''$ is a measure. Thus $Z$ is Lipschitz since its first derivative has bounded variation.

Equation (17) gives $r''\in L^1$ first, then a continuous and finally a Lipschitz second derivative. This gives $r\in C^{2,1}$ and $h\in C^{4,1}$. In arclength the tangent $T(\theta(s))$ is $C^{3,1}$ by $\theta_s=1/\rho$, so the boundary is $C^{4,1}$. The estimates are locally uniform for bounded parameters in the construction, by (15)–(17) and testing the low modes of $Z$ in (17). Thus the continuous dependence above also holds in $C^4$ support by compactness. If $b=0$ the analytic ODE in (17) gives real analyticity.

The analytic references cannot have trigonometric-polynomial support. Otherwise the nonconstant Laurent polynomial $\rho$ has a complex zero at a finite complex angle, since it has both positive and negative powers of $e^{i\theta}$. Continue the constant equation (17) along a path to such a zero avoiding all intervening zeros of $\rho$ and, in the width case, $2-\rho$. Away from these zeros all powers admit analytic continuation along the path. In the unaveraged expression the derivative terms are

$$
 -\tfrac{16}9\rho^{-7/3}\rho''+\tfrac{56}{27}\rho^{-10/3}(\rho')^2 .
$$

At a zero with local expression $\rho=c u^d(1+O(u))$, $d\ge1$, their sum has nonzero leading coefficient $\tfrac8{27}d(d+6)c^{-4/3}$ at power $u^{-4d/3-2}$ on the chosen branch. The potential derivative has at worst order $\rho^{-4/3}$. In the width case the reflected derivative terms involving $2-\rho$ are regular, the original singular term is halved, and the square root derivative is at worst of order $\rho^{-1/2}$. This contradicts constancy.

The two width parameters give distinct shapes. Equality after a rigid motion first gives the same $e$ from $G$. All the representatives are even, with negative real mode $k$ and only multiples of $k$, so such a motion leaves the representatives identical. If two $t$ values differ, (16) implies $DK$ is proportional to $DG$ on the width space. By (8), $e^{-3}DK$ tends to pairing with $-(13/54)f^3$, while $e^{-1}DG$ tends to pairing with $2f$. Testing on $\cos(k\theta)$ and $\cos(3k\theta)$ gives a nonzero limiting determinant, uniformly in $t$. This proves the assertion for small $e$.

## 5. Stability without a cutoff

We prove a comparison that also applies to profiles with free higher harmonics. In addition to the references already constructed, allow a $C^4$ reference $D$ of perimeter $2\pi$ with $r$ invariant under rotation by $2\pi/k$ and $r_k<0$ real. In the width version assume $D$ and $B$ have width two. Write $s$ for the comparison radius minus one. Use $V,G,R_b$ in the corresponding spaces of Section 4. Let $p$ satisfy the two inequalities in (16), so it is any subgradient of the convex penalty at $r$ (zero for zero penalty). Define the error in stationarity by

$$
 \sigma=\|D(V-\lambda G)(r)+e p\|_{\mathcal H^*}.
$$

For this statement both perimeters are $2\pi$. With $[x]_+=\max(x,0)$ use

$$
 \begin{aligned}
 \eta={}&|G(s)-G(r)|+[U(s)-U(r)]_+
    +e[R_b(s)-R_b(r)]_+\\
 &+|t|\,|K(s)-K(r)|\\
 &+\sum_{2\le j<k}[m_j(B)-m_j(D)]_+^2
    +[m_k(D)-m_k(B)]_+^2 .
 \end{aligned} \tag{18}
$$

Omit the $K$ term outside the width space and the even rows on the width space. In $m_j(B)$ the support of $B$ is understood. There are constants $\delta,C>0$ depending on $k$ such that for

$$
 0<e,\qquad e+\|r/e-f\|_{H^1}+|\lambda-\alpha_k|+\|b\|_1<\delta,\qquad \eta\le e^2,
$$

we have, after rotating $B$ so that $s_k$ is real nonpositive,

$$
 \|s-r\|_{H^1}\le C(\sqrt\eta+\sigma). \tag{19}
$$

If $s_k=0$ any angle is allowed. In particular (19) controls the centered support in $H^3$. The estimate is in the geometric quantities extracted or bounded by the marked data. We do not assert stability in an unweighted norm on the entire list of lengths.

**Proof.** Otherwise for fixed $k$ take a sequence with the smallness bound tending to zero, $d=\|s-r\|_{H^1}>0$ and $(\sqrt\eta+\sigma)/d\to0$. We can pass to one of the two spaces. Since $\langle 1+s\rangle=1$, Jensen gives $\langle (1+s)^{-1/3}\rangle\ge1$. Hence $U(s)-1\le U(r)-1+\eta=O(e^2)$ implies that the $L^2$ norm of the derivative of $(1+s)^{-1/6}$ is $O(e)$. This function equals one somewhere and is therefore uniformly $1+O(e)$. Inverting the power gives $\|s\|_{H^1}=O(e)$ without any preliminary proximity assumption. In particular $d=O(e)$.

Let $w^{(i)}=(s-r)/d$ on the sequence, and pass to a weak $H^1$ limit $w$ and a strong $L^2$ limit. Then $Jw^{(i)}\to Jw$ uniformly, and $d/e\to l\ge0$ on a further subsequence. We first verify the two hypotheses of the lemma.

For each $2\le j<k$ take a maximizing list in (4) for $D$. Its $k$ rotations through multiples of $2\pi/k$ are maximizing lists as well. On each such list $x$,

$$
 dL_x(Jw^{(i)})\le m_j(B)-m_j(D)\le\sqrt\eta=o(d).
$$

Taking a common subsequence of these finitely many lists and using (5) gives (9). The omitted even rows in the width case vanish in (5) since $Jw$ has only odd harmonics.

At the principal mode, (13) gives

$$
 o(1)=\frac{G(s)-G(r)}{ed}
  =2\langle (r/e)w^{(i)}\rangle+(d/e)\langle (w^{(i)})^2\rangle+O(e).
$$

Here the cubic remainder has derivative $O(e^2)$ along the segment. Thus $w_k$ is real and $2w_k=l\langle w^2\rangle\ge0$, since $f=-\cos(k\theta)$. If $l=0$ this already proves (10).

For $l>0$, use the following first-order formula at a fixed count $k$. If the supports are $1+e u_i$ and $u_i\to u$ uniformly, then

$$
 \frac{m_k(1+e u_i)-1}{e}
 \ \longrightarrow\
 \max_\alpha \frac1k\sum_{j=0}^{k-1} u(\alpha+2\pi j/k).
$$

A regular trial gives the lower bound, while $L_x(1)\le1$ on a maximizing list and compactness give the upper bound. For $D$ the limit is $1/(k^2-1)$. For $B$ the scaled support tends to $J(f+l w)$ with $(f+l w)_k=-1/2+l w_k\le0$ by alignment, including equality. Since $m_k(B)\ge m_k(D)-o(e)$, the triangle inequality for (5) yields

$$
 \frac{1}{k^2-1}
 \le \frac{1-2l w_k}{k^2-1}
      +2l\sum_{a\ge2}\frac{|w_{ak}|}{(ak)^2-1}.
$$

Consequently $w_k\le\sum_{a\ge2}a^{-2}|w_{ak}|$, and

$$
 k^2|w_k|^2
 \le X_+^2\sum_{a\ge2}\frac{1}{a^4(a^2-1)}
 \le X_+^2\,\frac43\left(2^{-6}+\tfrac15\,2^{-5}\right)
 =\tfrac7{240}X_+^2.
$$

This proves (10) in all cases. In particular the lower test at $k$ deals with comparisons a whole amplitude away, where a tangent-space calculation alone would not suffice.

## 6. Finishing the comparison

Let $F=V-\lambda G$. The upper bounds in (18) give

$$
 F(s)-F(r)+e(R_b(s)-R_b(r))\le C_k\eta.
$$

On the other hand convexity and the definition of $\sigma$ bound the left hand side below by

$$
 F(s)-F(r)-DF(r)[s-r]-\sigma d .
$$

Divide by $d^2$. Along the whole segment $D^2F$ converges in operator norm to the Hessian at the disk of $U-\alpha_k G$, by (8), (13) and the smallness assumptions. Hence

$$
 \limsup_i\ \sum_{n\ge2}(n^2-k^2)|w^{(i)}_n|^2\le0 . \tag{20}
$$

The negative part is finite dimensional. Weak lower semicontinuity for the positive part gives $X_+\le X_-$ for $w$. The lemma forces $w=0$. Then (20) forces strong convergence in $H^1$, since $n^2-k^2$ controls $1+n^2$ on $n>k$ for fixed $k$ and every other coefficient converges to zero. This contradicts the unit norm of $w^{(i)}$ and proves (19).

For the constructed references (15) and (16) make the smallness conditions hold and $\sigma=0$. Equations (6) and (1) supply the required grazing comparison. In the width case $M_2(B)\le4$ forces width two, and (7) supplies the extra equality when $t\ne0$. In the weighted case (3) is exactly the penalty test. Thus $\eta=0$ and (19) proves congruence. The labels used are all reduced. In particular any family in PC-8849 through the reference satisfies these comparisons at **each** parameter, regardless of how the maximizing orbits change or how the symmetry group varies. This proves rigidity on the whole parameter interval.

For a free $k$-fold profile satisfying the smallness condition, using $b=0$, $\lambda=\alpha_k$ and $V=U$ in (19) gives an additional consequence. If $r=ef+O_{H^1}(e^2)$ then $\sigma=O(e^2)$ by (13), and all partners satisfying (1) lie within $O(e^2)$ in $H^1$ radius after alignment. The remainder of the profile may have arbitrary Fourier support. This last estimate by itself leaves the possibility of nonconstant paths.

## 7. Independent parameters and the need for finite marked tests

### 7.1 A box of independently varying penalties

Fix $k,m$. We work in the first construction, so the variations used in (16) are unrestricted in $\mathcal H$. We first describe a limiting problem on $\mathcal H_k$. Fix a sufficiently small weight $b_k=\beta>0$, all others zero, and take $e\downarrow0$. For $v$ near $f$ the limiting normalized objective on $\langle v^2\rangle=1/2$ is

$$
 \sum_n\alpha_n|v_n|^2+\beta\max_\theta (Jv)(\theta).
$$

Indeed the $k$-grid average of $Jv$ is $Jv$ itself. The first-order formula of Section 5 holds uniformly here because bounded $H^1$ sets have relatively compact image under $J$ in $C^2$. The $e$-dependent constraint chart also converges uniformly on the small ball, by its bounded derivatives there. Thus the unique minimizers converge strongly in $H^1$ to the unique limit minimizer $v^0$, by the strong midpoint bound. That bound holds for the limit by passage to it.

The maximum of $Jv$ occurs at zero modulo $2\pi/k$ in this chart, shrinking the chart if necessary. This follows from evenness, the strict gap and negative second derivative at the peak of $Jf$. Hence the limiting penalty is linear there. For $n=ak$, $a\ge2$, write $x_n$ for the cosine amplitude of $v^0$ at $n$. The Lagrange equation in these coordinates gives

$$
 x_n=\frac{\beta}{(n^2-1)(\alpha_n-\lambda_0)},\qquad
 \lambda_0=\alpha_k+O_k(\beta). \tag{21}
$$

In fact the quadratic term and constraint have derivatives $\alpha_n x_n$ and $x_n$, and the penalty derivative is $\beta/(1-n^2)$. Testing at $k$ gives the bound on $\lambda_0$ since $x_k$ is near $-1$.

For $q=ak$, $2\le a\le m$, the function in (5) applied to $Jv^0$ is

$$
 -\sum_{l\ge1} d_{lq}\cos(lq\theta),\qquad
 d_n=\frac{\beta}{(n^2-1)^2(\alpha_n-\lambda_0)}>0 .
$$

We have $2/9<\lambda_0<\alpha_{2k}$ for small enough $\beta$, so $d_{lq}/d_q\le l^{-6}$. In the variable $q\theta$, $\sum_{l\ge2}l^2 d_{lq}/d_q\le 1/16+1/24<1$. Using $|\sin(lu)|\le l\sin u$ for $0<u<\pi$ gives a unique nondegenerate maximum at $\pi$ modulo $2\pi$. For $q=k$ the maximum was already shown to be nondegenerate.

Here we justify passage to the actual polygons. At a fixed count $q$ write
$x_i=\theta+(2i-1)\pi/q+\xi_i$, $\sum \xi_i=0$, near a regular list. At the disk the Hessian in $\xi$ in (4) is negative definite by strict negativity of the second sine derivative at the equal gap and injectivity of the cyclic difference on this subspace. Write the value for $h=1+eJv$ as $S_0(\xi)+e S_1(v,\theta,\xi)$. The transverse critical equation has a unique small solution $\xi=O(e)$ with $\partial_\theta\xi=O(e)$, by the implicit function theorem and the invertible Hessian. All maximizers have this form by compactness. After subtracting one and dividing by $e$, the transverse critical value converges in $C^2$ of phase to $S_1(v,\theta,0)$ in the sense of an error tending uniformly to zero for bounded $v$ here. Indeed the first derivative of this scaled value is $\partial_\theta S_1$ at the solution and the second is $\partial_{\theta\theta}S_1+O(e)$. The second derivatives have a common modulus by the $H^3$ bound on $Jv$. The scaled zeroth-order error is $O(e)$ by stationarity of $S_0$ at zero. Phases are taken modulo $2\pi/q$ by cyclic relabeling. Thus a strict unique nondegenerate maximum of the limiting average persists as a unique maximizing list up to relabeling.

For each of the finitely many counts this conclusion now holds for all sufficiently small $e$ and all weights in a small box around the above choice, intersected with the nonnegative cone. To see uniformity, the other scaled penalties are uniformly bounded per unit weight on the chart by (4). Thus for any sequence of weights tending to the initial choice and $e\to0$, uniform convergence and the common quadratic growth imply $v\to v^0$ in $H^1$. This gives a neighborhood and an $e$ threshold by contradiction. Choose a closed box of positive side lengths in this neighborhood with all $m$ coordinates positive, keeping the weight sum below the threshold in Theorem 2.

At a unique maximizing list the directional derivative of $m_q$ on support variations is the measure $L_x$, by testing on the old maximizer and taking limits of new maximizers. Consequently in (16) the penalty derivative in support coordinates is a sum of the corresponding finite atomic measures. The measures for our counts are linearly independent on support variations with modes $0,\pm1$ absent. At regular limits test on the complex modes $k,2k,\ldots,mk$. The matrix is triangular by (5), with diagonal entries of modulus one. This persists uniformly at small $e$ by compactness of phases.

If two references in the box are congruent their representatives agree by the same alignment as in Section 4. Subtract their equations (16), testing on $d=(1+\partial_\theta^2)u$ with $u$ a smooth support variation. The difference of the weighted measures is a scalar multiple of the support derivative of $G$, up to the excluded smooth low harmonics. The latter derivative has continuous density since $r\in C^{2,1}$ and $DG$ in $r$ has density $-3(1+r)^{-2/3}\in C^{2,1}$. A finite atomic measure with continuous density vanishes. Independence gives equality of all weights. Likewise, trigonometric-polynomial support would make the whole smooth part of (16) have smooth density in support variations, impossible with these positive weights. This proves the box statement of Theorem 2.

### 7.2 What fails without the smaller counts

At the analytic reference $D_{k,e}$ there is a nontrivial real analytic path of analytic tables preserving $P,G,U$ exactly. Here are details showing that the obstruction in the lower modes is genuine.

Take $r_*=r(D_{k,e})$, $u=\cos(2\theta)$ and $v=\cos((k+1)\theta)$. Both are tangent to the constraint $G=G(r_*)$ by $k$-fold symmetry. In

$$
 r(x,y)=r_*+xu+yv+a(x,y)f
$$

solve that constraint for $a(0,0)=0$ by $DG(r_*)[f]\ne0$. We have $Da(0,0)=0$. The restriction of $U$ is stationary by (16). Its Hessian is the restriction of $D^2(U-\lambda G)$ to the two directions, indefinite for sufficiently small $e$ by (13). Set $y=xz$. The difference $[U(r(x,xz))-U(r_*)]/x^2$ extends analytically to $x=0$ and its value there is a quadratic polynomial of $z$ with two simple real roots, since the diagonal coefficients have opposite signs. Continue either root analytically. The mode at two changes, which excludes congruence to $r_*$, and positivity persists for small $x$. By (6) the first line of (1) holds all along this path. This is only a deformation with fixed leading grazing data.

After reducing the common smallness thresholds if necessary, there is a sharper local statement for all the constructed references. For each fixed reference the principal lower test $m_k(B)\ge m_k(D)$ can be removed in a sufficiently small $H^1$ neighborhood of its radius modulo rotations, if all the other required tests are kept. Indeed in the contradiction proof of (19) for exact data one can impose $d/e\to0$ by shrinking the relative neighborhood, so (10) follows from the $G$ equation alone. More explicitly, failure for every sufficiently small simultaneous choice of the construction bounds and the relative neighborhood would give examples with $e+\|b\|_1\to0$, $0<d/e\to0$, $\sigma=0$ and all errors except the principal one zero. Sections 5–6 give a contradiction without using that row. Alignment into $s_k\le0$ is continuous locally modulo the rotations of $D$ because $r_k\ne0$.

Even Hausdorff continuity of the closed tables suffices for this path assertion. Suppose the tables tend in Hausdorff distance to a congruent copy of $D$. Center their supports and rotate the limit to $D$. The supports converge uniformly because they are maxima of unit linear projections and centering uses just the first harmonic. Write $\rho_i$ for the corresponding radii. The retained grazing comparison gives $U_i\le U(D)$ by (6). The Jensen estimate in Section 5 gives uniform $H^1$ bounds on $\rho_i$ and a common positive lower bound, since $U(D)-1$ is small. By compactness in $C^0$ the radii converge uniformly to $\rho_D$, the only possible limit by $\rho_i=h_i+h_i''$ in distributions. Now $y_i=\rho_i^{-1/6}$ converges weakly in $H^1$ to $y_D$, while $U_i\le U(D)$ bounds its squared norm in the equivalent Hilbert norm of Section 2.2 by that of its limit. This forces strong $H^1$ convergence and hence strong $H^1$ convergence of the radii. The local assertion therefore makes the set of congruence times open. It is closed by compactness of the centered orthogonal orbit, so it is the whole interval.

Here each retained comparison is with the initial reference. In the weighted version (3) is still imposed even if $b_k>0$. In particular in the first construction with $b=0$, just the grazing match and the $k-2$ upper inequalities below $k$ suffice for deformation rigidity.

## 8. Relation to earlier work and limits

* [Fierobe, Kaloshin and Sorrentino, journal §1.3](https://link.springer.com/article/10.1007/s00039-026-00760-2) and [preprint §1.3](https://arxiv.org/pdf/2511.20062v3) discuss deformations with constant maximal marked lengths. Their Main Theorem uses the length set and imposes two symmetry conditions throughout the deformation. Here the initial analytic examples have odd rotation order and no central symmetry. There is no symmetry assumption on the path. We never deduce preservation of the unmarked set from marked data. [Kaloshin and Sorrentino, Corollary 14(i)](https://arxiv.org/pdf/1612.09194) cover ellipses as initial domains. [Fierobe, Theorem 1](https://arxiv.org/pdf/2603.09439) compares two ellipses. Our references are outside those classes.
* [Marvizi and Melrose, §§8–9, in particular Propositions 9.18–9.19](https://projecteuclid.org/journals/journal-of-differential-geometry/volume-17/issue-3/Spectral-invariants-of-convex-planar-regions/10.4310/jdg/1214437138.pdf) establish the precedent of minimizing the second curvature integral at fixed first integral and perimeter. Their small minimizers are $\pi$-periodic in normal angle. At our higher branches the constrained Hessian on unrestricted variations has negative directions. The new ingredient is control of those directions by **one-sided** measurements of actual maxima, including the divisor coupling in (11). The width version also uses the far end of the rotation interval. See [Sorrentino, Theorem 1](https://arxiv.org/pdf/1309.1008) for smooth formal coefficients and [Vig, Theorems 1.1 and 1.3, Example 1.4](https://arxiv.org/pdf/2310.05426) for compactness, higher invariants and the sliding-bump limitation. [Buhovsky and Kaloshin, Theorem 1](https://arxiv.org/pdf/1801.00952) give pairs sharing all asymptotic invariants and certain reflected lengths. [Fierobe, Kaloshin and Trujillo, Theorem 3.4 and Corollary 3.5](https://arxiv.org/pdf/2608.15401) address continuation of KAM action data in the analytic setting. We use no such continuation.
* [Baranzini, Bialy and Sorrentino](https://arxiv.org/pdf/2509.06915) give the support formalism and circle comparisons. [Huang, Kaloshin and Sorrentino](https://arxiv.org/pdf/1603.08838) extract dynamical information for generic tables. We use the multiplicity of optimizing configurations forced by symmetry, without a generic simplicity hypothesis.
* [PC-10303, #14693](https://github.com/OpenRSI-Foundation/physics-commons/issues/14693) uses a common finite Fourier cutoff on support, the support action and a high grazing jet ([fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/8d7f4751fb9dab7bb87389299364eb74ff720503/pc10303/proof.md)). Here neither side has a cutoff requirement, and finite marked tests enter beyond the low-order grazing information. [PC-13455, #14361](https://github.com/OpenRSI-Foundation/physics-commons/issues/14361) detects flat points, recovers winding information and obtains congruence in a class with a prescribed repeated profile ([fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/60b222fc7ac611f52c9aa594d72db8919d327e61/pc13455/proof.md)). We assume positive curvature and labels but no profile for a comparison table. [PC-10299, #14692](https://github.com/OpenRSI-Foundation/physics-commons/issues/14692) uses stationary completions of low harmonics and Dirichlet heat and eigenvalue data ([fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/1085bef61ee7073b59787fbb6c01437d72c81bcb/pc10299/proof.md)). Here control of the saddle comes from the rotated polygon inequalities. No spectral transfer from the Laplacian is used.
* The companion work on PC-8848, *Asymmetric convex billiards determined by unmarked lengths*, is the source of the averaged $C^3$ mesh comparison in Section 2.2 and a precedent for summable convex penalties. We include the low-regularity argument here in full. That construction uses a lower critical value after transverse maximization as well as upper values. Such a selection is unavailable here. Our analytic branches, the width invariant (7), the cyclic estimate, and independence of arbitrarily many weights at fixed $G$ use different information.
* [PC-8134, #5517](https://raw.githubusercontent.com/fykuang02/PC-8134/v1/README.md) and [#11256](https://raw.githubusercontent.com/bochencs/pc8134-formal-mather-series-ellipse-recognition/78231c3101e8fac6b083b697acc4da852f667fd5/README.md) concern ellipse recognition from formal length data. In particular #5517 already notes the limitations of low-order coefficients for ellipse comparison. Section 7.2 here concerns paths through higher critical branches. [PC-12152, #8855](https://github.com/OpenRSI-Foundation/physics-commons/issues/8855) concerns maximal polygon **areas** in symplectic billiards. The observable here is Euclidean length.

These results do not establish rigidity through an arbitrary smooth table, through all tables with a given rotation group, or through a table with trivial symmetry group. The smallness thresholds are qualitative. Section 3 explains why this proof does not cover even orders.
