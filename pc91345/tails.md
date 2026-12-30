# Two zero tails for all real street lengths

## Statement and plan

Write $X=s+1$ and $H_X(z)=zP_{X-1}(z)$. For $X>2$ write
$m_0=\lfloor X/2\rfloor+1$, $m_1=\lceil X\rceil-1$.
These are the smallest and largest exponents in $H_X$, as proved below.

**Theorem.** There are absolute constants $0<a<b<\infty$ such that, for **every** real $s>1$, every zero of $P_s$ with $0<|z|<a$ or $|z|>b$ is simple and negative. Each of these two regions contains at least $c s$ such zeros for all sufficiently large real $s$, for some $c>0$. The constants are existential. This leaves a compact annulus unresolved.

Here is a more precise counting statement. Two real analytic functions $r(p)>0$ and $q(p)$, constructed below on the two tails of the real $p$-axis, are strictly increasing there. For fixed $p$ sufficiently negative or sufficiently positive, respectively, the numbers of **nonzero** roots of $P_s$ in the indicated regions are

$$
\begin{array}{ll}
0<|z|<r(p) & X(q(p)/\pi-1/2)+O(1),\\
|z|>r(p)   & X(1-q(p)/\pi)+O(1).
\end{array}
$$

For all sufficiently large $X$ all the roots counted here are simple and negative. On the left $q/\pi=1/2+1/(4|p|)+O(|p|^{-2})$ and on the right $q/\pi=1-1/(2p)+O(p^{-3/2})$.

In terms of the radius alone, the two limiting counts divided by $X$ are each asymptotic to $1/(2|\log r|)$ as $r\downarrow0$ and $r\uparrow\infty$, respectively. Here one first sends $X$ to infinity at fixed $r$. This follows from the displayed expansions and $\log r(p)=hp+O(\log |p|)$ in §2.

We use the augmented length and count of [Eriksson, §§1–2](https://airr.science/papers/ARR-2026-3DP3C0DP6284P9HN/ARR-2026-3DP3C0DP6284P9HN-v1.pdf). The two tilt scales and competing dense branches also occur in §§4–5 of that work. We derive the needed bounds below from a scalar denominator. The new steps concern *negative* count arguments, the ordering and phases of the poles in the **length** transform, and matching alternating signs to a winding number. The latter prevents extra complex roots in the tails. Keeping just two poles without a uniformity argument would miss a transition at $|p|\asymp\sqrt X$.

## 1. Scalar denominator

Set $H_X=0$ below 1, $H_X=z$ on $[1,2)$, and $H_2=z^2$. On $X>2$ the prescribed first split gives

$$
(X-2)H_X=(H*H)(X)
$$

where convolution is in the length variable. With $h_m(X)=[z^m]H_X$, we have $h_1=\mathbf{1}_{[1,2)}$ and $h_2(2+v)=1$ for $0\le v\le1$, $(2-v)/v$ for $1<v<2$, and zero outside. For $m\ge3$, $h_m$ is continuous, supported on $[m,2m]$, and strictly positive precisely on $(m,2m)$. Indeed each convolution in the recursion is continuous and vanishes outside that interval, and the split $1+(m-1)$ gives positivity throughout the interior. This proves the support assertion. The single value at 2 does not affect any integral.

Use a hat for the Laplace transform in length with kernel $e^{-wX}$. Put

$$
A(x)=(2-x)\mathbf{1}_{[1,2]}(x),\qquad
c_1(x)=x^{-1}\mathbf{1}_{[1,2]}(x),\qquad
c_j(x)=\frac{(A*c_{j-1})(x)}{x(x-2)}\quad(j\ge2,\ x>2)
$$

and put $c_j=0$ elsewhere for $j\ge2$. Values at jumps are immaterial. Define

$$
D(w,z)=1-\sum_{j\ge1}z^j\widehat c_j(w).
$$

The kernels are nonnegative and supported on $[j,2j]$. For $c_2$ the apparent singularity at 2 is removable from the right. In fact

$$
 c_2(2+v)=1/2+O(v),\qquad c_2(4-v)=O(v^2),\qquad
 c_3(3+v)=v/6+O(v^2)\qquad(v\downarrow0).
$$

For the first two formulas integrate $(2-y)/(x-y)$ over $[1,2]\cap[x-2,x-1]$ and divide by $x(x-2)$. The integral is $v+O(v^2)$ at the left and $O(v^2)$ at the right. It is piecewise analytic up to the one-sided endpoints. The third follows by integrating $1/2+O(v)$ over an interval of length $v$ and dividing by $3+O(v)$. For $j\ge3$, convolution costs at most $\|A\|_1/[j(j-2)]$ in either the $L^1$ or the supremum norm. Thus $D$ is entire in both variables and its defining kernels and their length multiples converge in both norms after any fixed exponential weighting.

For fixed $z$ and $\Re w$ large, $U=\widehat H(w,z)$ converges by the support bound. The split gives $U_w+2U+U^2=z\widehat A$ and the kernel recursion gives $D_{ww}+2D_w=z\widehat A D$. Consequently

$$
 U(w,z)=D_w(w,z)/D(w,z). \tag{1}
$$

Indeed $V=D_w/D$ satisfies the same Riccati equation and $e^{2w}(U-V)\to0$ along the positive real axis. Both have first term $z\widehat h_1$, with the other contributions supported from 2 on and no atom at 2. Equivalently, use the convergent geometric series for $1/D$ at large $w$. Since $(U-V)'=-(2+U+V)(U-V)$ and $U,V$ are integrable there, the difference vanishes. In particular (1) continues the transform meromorphically. Its coefficient of $z^m$ is the entire function $\widehat h_m(w)$, first by expansion far to the right and then by analytic continuation. Every zero of $D$ in $w$ is simple by uniqueness for the linear equation and $D(+\infty,z)=1$. The residue of (1) is one.

## 2. The count branches and uniform estimates

Let $p$ be real, $T=|p|$ large. We refer to $p<0$ as sparse and $p>0$ as dense. Write

$$
\begin{array}{c|ccc|c}
 & h & \lambda & \alpha & \rho(w)\\ \hline
 \text{sparse}&2&1&1& -2w e^{2w}\\
 \text{dense}&1&1/2&1/2& \sqrt{2w}\,e^w
\end{array}
$$

with square root positive on the positive axis. Uniformly for $w$ in any closed sector $|\Im w|\le K|\Re w|$ in the corresponding half-plane, as $|\Re w|\to\infty$, and for $u$ in any fixed disk,

$$
D(w,\rho(w)u)=
\begin{cases}
 1-u+O(|w|^{-1}),\\
 1-u^2-\sqrt{2/w}\,(u+u^3/3)+O(|w|^{-1}).
\end{cases} \tag{2}
$$

The first line is sparse and the second is dense. To check this, for real $p$ let $C_j=\rho(p)^j e^{-px}c_j(x)$ and $B=\rho(p)e^{-px}A(x)$. The endpoint estimates above give

$$
\begin{array}{c|ccc}
 &\|C_1\|_1&\|C_2\|_1&\|B\|_1\\ \hline
 \text{sparse}&O(1)&O(T^{-1})&O(T^{-1})\\
 \text{dense}&O(T^{-1/2})&O(1)&O(T^{-1/2}).
\end{array}
$$

For $j\ge3$ use $C_j=(B*C_{j-1})/[x(x-2)]$. Replacing $\rho(p)$ by $|\rho(w)|$ for $p=\Re w$ only changes the scale by a bounded factor. Integrating the displayed endpoint expansions against the exponential gives (2), using $c_1(2-)=1/2$ and $c_1(1+)=1$. For example the dense third term comes from $(2w)^{3/2}/(6w^2)$. Remainders follow by absolute integration. The estimates also hold after $u$ differentiation on smaller disks, and $w$ derivatives of analytic error terms cost $O(|w|^{-1})$ per derivative on smaller sectors by Cauchy's estimate.

Thus on any sufficiently large fixed scaled disk there is one sparse zero in $u$, and there are two dense zeros, all simple, by Rouché's theorem. Write their unscaled positions as $r(w)=e^{\theta(w)}$ and, in the dense case only, $-e^{\theta_-(w)}$, taking the logarithms real on the real axis after stripping the sign. These branches are analytic in the sectors sufficiently far out by uniqueness near each limiting root. We have

$$
\theta=\log\rho+O(T^{-\alpha}),\qquad
\theta_\pm=\log\rho\mp(2/3)\sqrt{2/w}+O(T^{-1})\quad\text{in the dense case},
$$

where $\theta_+=\theta$ and here $T=|\Re w|$. In particular on either available branch $\psi$,

$$
 \psi'=h+\lambda/w+O(T^{-1-\alpha}),\quad
 \psi''=-\lambda/w^2+O(T^{-2-\alpha}),\quad
 \psi'''=O(T^{-3}). \tag{3}
$$

For real $p$ the positive root $r(p)$ is strictly increasing on each tail and is the first positive zero. At $z$ of modulus $r(p)$ there are no length poles in $\Re w>p$, by positivity of the $c_j$ and $\sum r(p)^j\widehat c_j(p)=1$.

## 3. Inverting in length at a complex count argument

Fix $z=r(p)e^{i\phi}$, $-\pi\le\phi\le\pi$. We describe the poles near the right edge. Constants below can be chosen independently of large $T$ and of $\phi$.

For small fixed $\eta>0$ and $|b|\le\eta T$, let $f(b)$ solve

$$
 \theta(p+f(b))=\theta(p)+ib.
$$

In the dense case let $g$ solve the same equation with $\theta_-$ on the left. We suppress $p$ in this notation. These are the unique inverses in the disk specified next. Indeed on $|v|\le 2\eta T$ the derivative in (3) differs from $h$ by $O(1/T)$, so the map is injective by integration along chords, and its image after subtracting $\theta(p)$ contains $|y|\le\eta T$ by comparison with $hv$ on the boundary. We have $f(0)=0$ and $g(0)\le-c/\sqrt T$ by the dense branch separation. Both inverses $F$ satisfy $F(-b)=\overline{F(b)}$ and

$$
 -C/T^2\le \Re F''(b)\le-c/T^2,\qquad
 \Im f(b)=b/\theta'(p)+O(|b|^3/T^3).
 \tag{4}
$$

In fact $F'=i/\psi'$, $F''=\psi''/(\psi')^3$, and $F'''=O(T^{-3})$ by (3), with derivatives evaluated at $p+F$. Take $\eta$ small so $\Re (p+F)^{-2}$ is bounded below by a positive multiple of $T^{-2}$. Define

$$
 q(p)=\Im f(\pi)=\pi/h-\lambda\pi/(h^2 p)+O(T^{-1-\alpha}).
$$

Differentiating the implicit equation gives $\partial_p f(\pi)=\theta'(p)/\theta'(p+f(\pi))-1$. By (3), $q'(p)=\lambda\pi/(h^2p^2)+O(T^{-2-\alpha})>0$.

There is a small fixed $\delta>0$ such that every pole in $\Re w\ge p-2\delta$ belongs to the lists

$$
 w=p+f(\phi+2j\pi),\qquad
 w=p+g(\phi+(2j+1)\pi)\quad\text{(dense only)},\quad j\in\mathbb Z, \tag{5}
$$

using just arguments in $[-\eta T,\eta T]$. To see this, fix $\epsilon>0$ much smaller than $\eta/(h+1)$. For $-2\delta\le d\le0$ and **all** real $y$, at $w=p+d+iy$ the dominant contribution to $1-D$ has modulus bounded by

$$
 e^{-2d}\frac{T}{|p+d+iy|}+O(T^{-\alpha}).
$$

This follows in the sparse case by replacing $c_1(2-u)$ by $1/2$ and in the dense case by replacing $c_2(2+u)$ by $1/2$, extending the constant integrals to $u=\infty$ in both cases. Use absolute weighted norms for the errors and other terms, as in (2). Thus $D$ stays separated from zero for $|y|\ge\epsilon T$ if $e^{4\delta}<\sqrt{1+\epsilon^2}$. For $|y|\le\epsilon T$ the scaled argument is bounded, and (2) and (3) give precisely (5), with $|b|<\eta T$ since the imaginary increment is at most $(h+o(1))|y|$. Conversely each listed pole in the strip occurs, by its defining equation.

For $X>2$ one has, for a choice $d_*\in[-2\delta,-\delta]$,

$$
 H_X(z)e^{-pX}
 =\sum_{\Re w>p+d_*:\ D(w,z)=0} e^{(w-p)X}
   + O\big((1+T)^C e^{-\delta X}\big). \tag{6}
$$

Here are details of uniform inversion. There are $O(T)$ listed poles. One can choose $d_*$ at distance $\ge c_0/T$ from the real parts of **all** the increments in (5), by deleting intervals of that radius with sufficiently small $c_0$. On this line $|D|\ge c_1/T$. Indeed outside $|y|<\epsilon T$ use the preceding separation. Inside, the scaled analytic function in (2) is uniformly bounded away from zero off small disks about the limiting zeros, and within the disks it is bounded below by a constant times distance to the corresponding actual zero, by the simple limiting derivative and uniform derivative convergence. There that distance is comparable to $|\psi(w)-\theta(p)-ib|$ for the matching phase lift $b$ in (5), by the logarithm near 1. The chord bound for $\psi$ gives the claimed estimate.

For clarity set $d_z(x)=-\sum z^j c_j(x)$. On the chosen line, $D-1$ and $D_w$ are Fourier transforms of $e^{-(p+d_*)x}d_z(x)$ and $-x$ times it. Both kernels have $L^1$ and supremum norms bounded by a polynomial in $1+T$. Indeed the first two terms have such bounds by the endpoint estimates, and for subsequent terms one uses the norm of $B$ from §2 and the product of the factors $1/[j(j-2)]$ from §1, allowing a fixed factor per index from the line shift and $x\le2j$. By Plancherel and Cauchy–Schwarz,

$$
 U-D_w=-D_w(D-1)/D
$$

has polynomially bounded $L^1$ norm in frequency on this line. Invert this difference first on a line sufficiently far right, where the same integrability holds and the inverse is continuous for $X>2$. Shift to the chosen line, gaining unit residues. For each fixed $p,z$ the horizontal sides vanish by uniform Fourier decay of $D-1,D_w$ on the intervening compact range of real parts (the weighted kernels vary continuously in $L^1$). The omitted inverse of $D_w$ is $-X d_z(X)$ and satisfies the same error bound after scaling on the chosen line. This proves (6).

## 4. A winding count at a fixed cutoff

For $p$ in any fixed compact interval sufficiently far out on either tail, suppose $Xq(p)=k\pi$ with $k$ integral. For all large $X$, **exactly $k$ zeros of $H_X$**, including its zero at the origin with multiplicity, lie in $|z|<r(p)$, and there are none on the circle.

Indeed along $0\le\phi\le\pi$ the first term of (6) is $e^{Xf(\phi)}$. Choose the tails sufficiently far out that the terms $f(\phi),f(\phi-2\pi)$ are always to the right of the shifted line, with real parts greater than $-\delta/2$. By (4) the remaining $f$ terms have a strictly positive uniform gap behind the first on this compact parameter set. The $g$ terms also do, since their real parts are at most $-c/\sqrt T$ whereas $\Re f(\phi)\ge-C/T^2$. The second term relative to the first has modulus at most $\exp[-c_K X(\pi-\phi)]$ by (4), with $c_K>0$ on the compact set. If $\pi-\phi\le X^{-2/3}$, its argument is

$$
 X\Im(f(\phi-2\pi)-f(\phi))=-2k\pi+O(X(\pi-\phi)^2)
$$

by symmetry. Elsewhere its modulus tends uniformly to zero. Thus $H_X(r(p)e^{i\phi})e^{-X(p+f(\phi))}$ lies in the open right half-plane. At both ends of this semicircle the quotient is positive real. The change in argument of $H_X$ is $k\pi$, and conjugation doubles it on the full circle. The argument principle proves the claim. In particular $(-1)^k H_X(-r(p))>0$.

## 5. A coefficient estimate for very large tilts

We give the estimates needed when adjacent phases represent very different radii. Uniformly in $X$ for $T$ and $m$ sufficiently large,

$$
 0\le h_m(X)e^{-pX}r(p)^m \le C T/\sqrt m. \tag{7}
$$

If $T\to\infty$, $T=O(m)$ and $(X-m\theta'(p))T/\sqrt m\to0$, the middle expression is asymptotic to

$$
 \frac{h T}{\sqrt{2\pi m\lambda}}. \tag{8}
$$

These are local versions of the count inversion estimates. We include details to avoid assuming a uniform approximation to an alternating sum.

First take $w=p+iy$, $|y|\le KT$ for a fixed large $K$. Extract $[z^m]D_w/D$ on $|z|=2|\rho(w)|$, subtracting the poles from (2). Their contribution is

$$
 \theta'(w)e^{-m\theta(w)}
 \quad\text{plus, in the dense case,}\quad
 (-1)^m\theta_-'(w)e^{-m\theta_-(w)}.
$$

Indeed at a simple count root $z_*(w)$ the singular part is $(z_*'/z_*)/(1-z/z_*)$. The contour error after multiplication by $r(p)^m$ is $O((3/4)^m)$, since $|\rho(w)|\ge\rho(p)$ and (2) and its derivatives bound the quotient on the circle. On $|y|\le\epsilon T$, (3) gives

$$
 \Re(\psi(p+iy)-\psi(p))\ge c y^2/T^2
$$

by two integrations, for $\epsilon$ small. For $\epsilon T\le |y|\le KT$ the gap is bounded below by a positive constant from $\lambda\log|1+iy/p|$ and the vanishing error in $\psi-\log\rho$. The extra dense term has in addition $\theta_-(p)-\theta(p)\ge c/\sqrt T$.

Here is a bound for the discarded high frequencies, including its dependence on $T$. Write $Y=|y|/T\ge K$. For $t\ge0$, the absolute transforms of $c_1,c_2,A$ at $w+t$, multiplied by $r(p),r(p)^2,r(p)$ respectively, are bounded by

$$
 C e^{-jt}/Y
$$

with $j=1,2,1$ respectively. The same holds with a factor $x$ in the kernels. To verify this, at $t=0$ the weighted kernels have total variation and supremum at most $CT$. In the dense case the first two scales are $O(\sqrt T)$ and $O(T)$ times a decaying exponential in $x-j$ with a piecewise smooth factor. In the sparse case the only larger prefactor is $O(T^2)$ for $c_2$, where $c_2(4-v)=O(v^2)$ with derivative $O(v)$ near zero. Integrating the absolute derivative there gives $O(1)$, and away from zero the exponential absorbs the prefactor. The same reasoning applies to $A$ and the bounded length factors. Multiplying by $e^{-tx}$ costs at most a constant times $e^{-jt}$ in variation by monotonicity on $x\ge j$. Integration by parts gives the bound.

For $j\ge3$ use

$$
 \widehat c_j(w+t)=\int_0^\infty
 \frac{e^{2v}-1}{2}\,\widehat A(w+t+v)\widehat c_{j-1}(w+t+v)\,dv.
$$

This follows from the Laplace representation of $1/[x(x-2)]$, and for $x c_j$ the factor in the integral is $e^{2v}$. Absolute convergence follows from $x\ge j$. Induction gives for either transform, after multiplication by $r(p)^j$, the bound $C^j e^{-jt}Y^{-(j-1)}$ since $\int_0^\infty e^{-(j-2)v}dv\le1$. Hence on $|z|\le c_0 r(p)\sqrt Y$ for small fixed $c_0$, $|D-1|<1/2$ and $|D_w|$ is bounded. Cauchy's estimate bounds $r(p)^m|\widehat h_m(w)|$ by $C(c_0\sqrt Y)^{-m}$. With $K$ large, the integral over this outer region is $O(T\,2^{-m})$ for $m\ge4$.

In detail, Fourier inversion reads

$$
 h_m(X)e^{-pX}r(p)^m=\frac{1}{2\pi}\int_{\mathbb R}
 e^{iyX}r(p)^m\widehat h_m(p+iy)\,dy .
$$

The integrand is absolutely integrable by the outer bound. The weighted $h_m$ is continuous for $m\ge3$. The Gaussian bound on the central arc and the exponentially small remainders now give (7). For (8) put $y=vT/\sqrt m$ in the central integral. The phase error tends to zero by hypothesis, and the quadratic term tends to $-\lambda v^2/2$ by (3), with Taylor remainder $O(|v|^3/\sqrt m)$ for fixed $v$. The multiplier tends to $h$. The extra branch is negligible since $m/\sqrt T\to\infty$. Dominated convergence gives (8).

## 6. Uniform alternating signs all the way to the edges

For **every** sufficiently large $X$, for either tail of $p$, and for every integer

$$
 m_0<k<m_1,\qquad Xq(p)=k\pi,
$$

we claim that $(-1)^k H_X(-r(p))>0$. Prove this by considering any putative sequence of failures as $X\to\infty$. Bounded $p$ is excluded by §4. Pass to a subsequence with $T\to\infty$ on one tail. The expansion of $q$ and the interior condition imply $T=O(X)$, since $k-X/2>1$ on the sparse side or $X-k>1$ on the dense side.

**First suppose $T/\sqrt X$ is bounded.** In (6) with $\phi=\pi$, divide by $\exp(X\Re f(\pi))$ and pair conjugates. For odd positive integers $l$ in the list the pair gives

$$
 2\exp\{X\Re[f(l\pi)-f(\pi)]\}\cos(X\Im f(l\pi)).
$$

The real part cutoff in (6) includes both members of any such pair or neither. The first cosine is $(-1)^k$. The exponential is at most $\exp[-c(l^2-1)X/T^2]$ by (4). The sum of the $g$ terms in this normalization is $O(T\exp[-cX/\sqrt T])$, decreasing $c$ if necessary. The shifted-line error is exponentially small even after the normalization. If $T/\sqrt X\to0$, only the first pair matters. Otherwise pass to a subsequence on which the ratio has a finite positive limit. For each fixed odd $l$, the pair eventually occurs and

$$
 X(\Im f(l\pi)-l\Im f(\pi))=O_l(X/T^3)=o(1).
$$

After multiplication by $(-1)^k$ all these fixed-index cosines tend to 1. The Gaussian bound makes the omitted tail uniformly summable, so the first pair cannot be canceled.

**Now suppose $T/\sqrt X\to\infty$.** In this regime $|X-k\theta'(p)|=O(X/T^3)$ by (4), and $(X-k\theta'(p))T/\sqrt k=o(1)$. Equation (8) gives the central term at $m=k$. For each other feasible $j$ put $u=\operatorname{sgn}(j-k)\gamma T^2/X$ with a sufficiently small fixed $\gamma>0$. Since $T=O(X)$, $|p+u|$ is comparable to $T$ on the same tail. By (3),

$$
\begin{aligned}
 uX-j(\theta(p+u)-\theta(p))
 &= u(X-k\theta'(p))-(j-k)u\theta'(p)+O(Xu^2/T^2)\\
 &\le -c|j-k|\,T^2/X.
\end{aligned}
$$

Indeed the first error is $o(|u|)$ and the last is $O(\gamma |u|)$, while $\theta'(p)$ stays bounded below. Apply (7) at $p+u$ and undo the tilt. The sum of all other absolute contributions to $H_X(-r(p))e^{-pX}$ is at most

$$
 C\frac{T}{\sqrt X}\sum_{d\ge1}2e^{-cdT^2/X}=o(T/\sqrt X).
$$

This proves the sign in the remaining case. Every sequence admits a subsequence covered by these cases.

## 7. Exhausting the root count

Fix a sufficiently negative $p_0$ in the interior of the sparse tail. Let $k=\lceil Xq(p_0)/\pi\rceil$. For large $X$ there is a unique nearby $p\ge p_0$ with $Xq(p)=k\pi$, by strict increase. By §4 there are exactly $k-m_0$ nonzero roots inside $r(p)$. For every integer from $m_0+1$ to $k$, §6 supplies ordered witnesses since $q/\pi$ increases from $1/2$. Together with the sign $(-1)^{m_0}$ at sufficiently small positive radius, these give $k-m_0$ distinct negative real roots **inside** that circle. Thus each is simple and no other nonzero roots occur there. Using the floor as well gives the stated estimate at $r(p_0)$, with either boundary convention.

For a sufficiently positive $p_0$ take $k=\lfloor Xq(p_0)/\pi\rfloor$ and the nearby $p\le p_0$. There are exactly $m_1-k$ roots outside $r(p)$. The signs at indices $k$ through $m_1-1$, followed by the sign $(-1)^{m_1}$ at large radius, account for all of them since $q/\pi$ increases to 1. The ceiling gives the other bound on the count. This proves both estimates. Removing the extra factor of $z$ does not change any nonzero zero.

Finally on a bounded range of $X>2$, the two radii can be made more extreme if necessary to exclude every exceptional nonzero root. On each closed unit band $[n,n+1]$, $n\ge 2$, divide $H_X$ by $z^{\lfloor n/2\rfloor+1}$ and use nominal top exponent $n$ before division. The coefficients are continuous from inside the band, including the right limit at 2. At either endpoint at most one lowest or one highest coefficient can disappear, by the exact support. Consequently at a limiting length a zero at the origin of the divided polynomial, or of its reversal in the nominal degree, has multiplicity at most one. If exceptional roots tended to zero or infinity along that band, pass to a convergent subsequence of lengths and reverse when needed. A small disk about zero would then contain at least two roots counting multiplicity (a multiple root or a conjugate pair), contradicting continuity of the root count there by Rouché's theorem. Positive real roots are impossible. Finitely many bands suffice. Reapplying the counting estimates to the adjusted fixed radii gives the linear lower bounds. This proves the theorem.
