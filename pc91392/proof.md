# A certified interval for the critical mean cover constant

**Theorem.** For the walk of PC-91392 with repeat probability $3/4$, symmetric first step, unit increments and the initial site counted, the limit

$$
 C=\lim_{L\to\infty}\frac{\sqrt{\log L}}{L^2}\mathbb E T_L
$$

satisfies

$$
 \boxed{\quad 0.705 < C < 0.709.\quad}
$$

The existence and Brownian formula are due to Yitzchak Shmalo [3]. The new part is the bound, using a residual estimate for a killed diffusion and finite rational arithmetic. It improves the bounds in [4] and answers Question 1 on p. 36 of that supplement. It determines neither a closed form nor an error bound at a particular finite $L$. All decimal endpoints below denote rationals.

## 1. Which expectation is being bounded?

Here is a verification of the reduction used from [3, §§1–4], specialized to criticality. Put $\ell=\log L$ and let $B$ be standard Brownian motion. Define

$$
 F_y=\operatorname{osc}\big(\{0\}\cup
       \{e^{-u/2}(y+B_u):u\ge 0\}\big),\qquad
 d_0=\frac1{2\sqrt\pi}.
$$

Oscillation means maximum minus minimum. The set is compact almost surely by Brownian growth. The formula is

$$
 C=d_0\int_{\mathbb R}\mathbb E F_y^{-2}\,dy. \tag{1}
$$

In particular a supremum of absolute values would give a different stopping rule.

**Rare paths.** By nearest-neighbor steps, noncoverage at time $m$ is equivalent to oscillation of the walk through $m$ being strictly less than $L-1$. Write $\mu_j=S_j/(2j)$ for the conditional mean of the next step. With $\alpha_j=\Gamma(j)/\Gamma(j+1/2)$ and $M_j=\alpha_j S_j$ for $j\ge1$ the differences after the first step are $\alpha_i(X_i-\mu_{i-1})$, where $X_i=S_i-S_{i-1}$. Thus $M$ is a martingale, $\alpha_j=j^{-1/2}(1+O(1/j))$ by Stirling's formula, and $\mathbb E M_j^2=O(1+\log j)$.

For any fixed $A\ge1$ put $k=\lceil\ell^{12}\rceil$ and $V_j=\sum_{k<i\le j}\alpha_i^2=\log(j/k)+O(1/k)$ for $j\ge k$. On a coupling with Brownian motion $B'$ independent of the initial $k$ steps, $Y_j=M_k+B'(V_j)$ satisfies

$$
 \Pr\left(\max_{k\le j\le AL^2}|M_j-Y_j|>\ell^{-1}\right)
 =o(\ell^{-1/2}). \tag{2}
$$

Indeed, successively embed each difference by stopping fresh Brownian increments at $-\alpha_i(1+\mu_{i-1})$ or $\alpha_i(1-\mu_{i-1})$. The upper hitting probability is $(1+\mu_{i-1})/2$. The conditional mean duration is $\alpha_i^2(1-\mu_{i-1}^2)$ by stopping the square minus time. Its second moment is $O(\alpha_i^4)$ by comparison with exit from $(-2\alpha_i,2\alpha_i)$ and Brownian scaling (the unit interval exit time has a geometric tail in integer time). The centered sum has maximal second moment $O(1/k)$ by Doob's inequality. The cumulative mean deficit is nonnegative with expectation $O((1+\log k)/k)$ by the bound on $\mathbb E M_j^2$. The probability of a clock error exceeding $\ell^{-3}$ is therefore $O(\ell^6/k+\ell^3(1+\log k)/k)$. The deterministic clock has length $O_A(\ell)$. On overlapping intervals of length $2\ell^{-3}$ starting at multiples of $\ell^{-3}$, reflection bounds the probability of oscillation above $\ell^{-1}$ by $O(e^{-c\ell})$ per interval. This proves (2).

Fix $t>0$, $m=\lfloor L^2t\rfloor$, $r=\lceil m e^{-\sqrt{\ell}}\rceil$ and $b_j=1/(L\alpha_j)$. The probability that any $|S_j|/L$ through $r$ exceeds $\ell^{-1}$ is $O_t(\ell^3 e^{-\sqrt\ell})$ by the same maximal inequality. Away from these two exceptional events, the scaled oscillation differs from that of $\{0\}\cup\{b_jY_j:r\le j\le m\}$ by at most $2(1+b_m)/\ell$. Include a further $1/L$ in the threshold error for the ring.

Let $f_r$ denote the density of $Y_r$. The Gaussian mixture with shifts $M_k$ and variance $V_r\sim2\ell$ gives $\sqrt\ell f_r\le K$ and $\sqrt\ell f_r(z)\to d_0$ for $z=o(\sqrt\ell)$, since $\mathbb E M_k^2=O(\log\ell)$. For $u_j=V_m-V_j$, the reversed increments $Y_j-Y_m$ have the joint law of $B_{u_j}$ and are independent of $Y_r$. This uses the deterministic clock in (2). Changing the integration variable from $Y_r$ to $Y_m=y$ puts the factor $f_r(y+B_{u_r})\,dy$ on the random set

$$
 \{0\}\cup\{b_j(y+B_{u_j}):r\le j\le m\}.
$$

The clock mesh tends to zero, $u_r\sim\sqrt\ell$, and $b_j=(1+o(1))\sqrt t\,e^{-u_j/2}$ uniformly in this segment. Brownian continuity and $B_u=o(u)$ imply that the oscillation tends to $\sqrt t F_y$ and the scaled density tends to $d_0$. For a fixed path, $F_y$ is a maximum of affine differences in $y$, using also the value zero at infinity. Any affine function attaining a positive maximum has nonzero slope, because the two times must differ. Consequently a given positive level can occur at most twice, by considering an active line at the middle of any three candidate points. Both perturbed tests for survival restrict $y$ to a common bounded interval for large $L$, since $0,b_my$ are included. Dominated convergence and the $o(\ell^{-1/2})$ exceptions now yield

$$
 \sqrt\ell\,\Pr(T_L>\lfloor L^2t\rfloor)
 \longrightarrow d_0\int_{\mathbb R}\Pr(\sqrt t F_y<1)\,dy. \tag{3}
$$

**Integrating (3).** Write $\tau$ for exit at $|S|=L$. For $0<t\le1$ even $\sqrt\ell\,\Pr(\tau>m)$ is bounded by $Kt^{-1/2}$. This is trivial for $m<L$. Otherwise $V_m\ge c\ell$ and on the good event in (2) survival requires $|Y_m|\le 1/b_m+\ell^{-1}\le Kt^{-1/2}$, so the Gaussian density bound suffices. After any step $j\ge1$ the conditional drift of the square is $1+S_j^2/j\ge1$. Stopping at exit and summing gives $\mathbb E[(\tau-n)_+\mid\mathcal F_n]\le L^2\mathbf 1_{\{\tau>n\}}$ for $n\ge1$. Conditional Markov inequality in blocks of $2L^2$ steps starting at $L^2$ and $T_L\le\tau$ bound the scaled tail by $K2^{-\lfloor(t-1)/2\rfloor}$ for $t\ge1$. These integrable bounds justify passage under the tail integral. Tonelli then gives (1). This controls the scaled survival functions. The random variables $\sqrt\ell\,T_L/L^2$ themselves are not uniformly integrable, since they tend to zero in probability by [1, Proposition 1.2(ii)] and their means have a positive limit.

## 2. A probability on a fixed interval

We use the interval averaging in [4, Appendix J]. For $0<h<1$, $0<x<1$, $z>0$ set

$$
 X_u=h+e^{-u/2}(x-h+zB_u),\qquad
 q(z,x,h)=\Pr(0<X_u<1\text{ for all }u\ge0).
$$

We use strict containment throughout. Including the endpoints of the admissible interval of translations would leave its length unchanged.

For $r>0$, the length of the set of left endpoints of open intervals of length $r$ containing the compact set in (1) is $(r-F_y)_+$. Write a left endpoint as $-rh$, set $x=h+y/r$ and $z=1/r$. Integrating over $y$ gives

$$
 \int_{\mathbb R}\mathbb E(r-F_y)_+\,dy
 =r^2\int_0^1\int_0^1 q(1/r,x,h)\,dx\,dh .
$$

Since $v^{-2}=6\int_0^\infty(r-v)_+ r^{-4}\,dr$ for $v>0$, (1) becomes

$$
 C=\frac3{\sqrt\pi} I,\qquad
 I=\int_0^1\int_0^\infty\int_0^1 q(z,x,h)\,dx\,dz\,dh. \tag{4}
$$

In particular the measure in $z$ is flat. Reflection exchanges $(x,h)$ with $(1-x,1-h)$.

## 3. An occupation weight that controls numerical error

During the motion $X_u$ the scale decreases from $z$ to $s=z e^{-u/2}$. Stop on leaving $(0,1)$. Denote by $P_{z,s}g(x)$ the expectation of $g(X_{2\log(z/s)})$ with survival to that time, for fixed $h$. The Markov property gives $q(z)=P_{z,s}q(s)$.

For a nonnegative test function $g$ we have the exact identity

$$
 \int_0^1 P_{z,s}g(x)\,dx
 =\frac zs\int_0^1 g(y)\Pr_{s,y,h}(\tau_*>z^2)\,dy, \tag{5}
$$

where $\tau_*$ is the first exit time from $(0,1)$, in the physical time variable $v\ge s^2$, of

$$
 Z_v=h+\sqrt v\left((y-h)/s+W_{\log(v/s^2)}\right).
$$

Here $W$ is standard Brownian motion. To see (5), set $U=2\log(z/s)$ and for each Brownian path substitute $y=h+s((x-h)/z+B_U)$, so $dx=(z/s)\,dy$. At intermediate scale $\sqrt v$ the Brownian increment that remains in the formula is $B_{U-\log(v/s^2)}-B_U$. As a process in the subtracted time this is Brownian motion in law. The survival test includes both endpoints, and the substitution leaves no conditioning on the final Brownian value.

By deterministic time change, $dZ_v=d\widetilde W_v+(Z_v-h)\,dv/(2v)$, where $\widetilde W$ has unit variance rate. Thus the drift of $(Z_v-h)^2$ is $1+(Z_v-h)^2/v$. Stopping at exit or at an arbitrarily large deterministic time gives $\mathbb E(\tau_*-s^2)\le1$. The same remaining-time bound holds conditionally at any later deterministic time on survival. Integrating (5) in $z$ from $s$ to infinity gives the weight

$$
 w(s,y,h)=\frac{\mathbb E_{s,y,h}(\tau_*-s^2)}{2s}
 \le\frac1{2s}. \tag{6}
$$

Thus a unit error at scale $s$, propagated upward in scale and integrated over all starting positions and larger scales, costs precisely this weight in the integral.

**Refinement away from the center.** Suppose $a\le s\le2a$, $a\ge2^{-16}$ and $|y-h|\ge\delta\ge64a$ with $\delta\le1$. Take $v_0=(4s/\delta)^2$. On survival to $v_0$, $|Z_{v_0}-h|\le1$ requires a Gaussian fluctuation in a specified direction of size at least $3\delta/(4s)$ in $W$, at time $\log(16/\delta^2)$. Hence

$$
 \Pr(\tau_*>v_0)
 \le \exp\!\left(-\frac{9\delta^2}{32s^2\log(16/\delta^2)}\right)
 <2^{-21}.
$$

Indeed $\delta\ge2^{-10}$, $\delta/s\ge32$, and $288/(24\log 2)>21\log 2$. Splitting the mean lifetime at $v_0$ and using (6) for the conditional remaining time gives

$$
 w(s,y,h)\le\min\left(\frac1{2a},
           \frac{16a}{\delta^2}+\frac{2^{-21}}{2a}\right). \tag{7}
$$

We used $v_0/(2s)=8s/\delta^2\le16a/\delta^2$. This accounts for the full slab, including its upper end.

## 4. Certification inequality

Write $s_0=2^{-16}$ and $\eta=2^{-14}$. Work first at fixed $h\in[\eta,1-\eta]$. Use a piecewise polynomial $f(s,x,h)$ on $s_0\le s\le2$, zero at $x=0,1$, continuous in $x$ within each scale slab, and extend by zero for $s>2$. Allow both spatial derivative jumps inside a slab and function jumps at scale seams. Use the differential expression

$$
 \mathcal D f=s f_s+(x-h) f_x-s^2 f_{xx}.
$$

Let $J$ be the integral of $f$ over the retained $h$ interval, all $x\in(0,1)$ and $s\ge s_0$. Define three nonnegative errors, integrated in $h$ on that same interval. In the following formulas $dx$ and $ds$ range over $(0,1)$ and $[s_0,2]$, respectively.

* $E_R$ is the integral of $w|\mathcal D f|\,dx\,ds/s$ on open cells.
* $E_X$ integrates $\sum_\xi (s^2/(2s))|[f_x]_\xi|\,ds/s$ at interior spatial knots $\xi$.
* $E_S$ integrates $\sum_c |[f]_c|\,dx/(2c)$ at the scale seams $c$. Use 1 for the outside value at $s_0$ and 0 for the outside value at 2.

With $E=E_R+E_X+E_S$, we claim

$$
 J-E-s_0(1+\log(1/s_0^2))
 \ \le I\le\
 J+E+s_0+3\eta . \tag{8}
$$

**Analytic justification.** At any starting scale $z\ge s_0$, first replace $q(z)$ by $P_{z,s_0}1$. For the smooth part of $f$ the drift of $f(s,X_u,h)$ in Brownian time $u$ is $-\mathcal D f/2$, since $ds=-s\,du/2$ and the infinitesimal variance of $X_u$ is $s^2\,du$. Apply Itô's formula up to killing or the lower scale on each slab. For a smooth slab $[l,r]$ containing $z$, the resulting difference $f(z)-P_{z,l}f(l)$ is the integral of $P_{z,s}\mathcal D f(s)\,ds/s$ from $l$ to $z$. Concatenate slabs by the Markov property. Each mismatch at scale $c$ contributes the propagated difference of the two traces there, including the prescribed outer values. Integrate absolute errors over starting positions and $z$ by (5)–(6). This proves the residual and scale terms for spatially smooth slabs.

For clarity, one can justify the spatial knots without regularity assumptions on $q$. First bound starting scales by a finite $R>2$. Extend each slab polynomial across the two external endpoints by its adjacent polynomial, and smooth only in $x$ by convolution with a nonnegative smooth kernel of mass one supported in $[-\epsilon,\epsilon]$. The endpoint values of the smoothed function are $O(\epsilon)$ uniformly on each compact slab, so the error at killing tends to zero for fixed $R$. The time traces converge uniformly in $x$. The ordinary pieces of the spatial derivatives converge almost everywhere with uniform bounds on the finite set of cells, including the classical second derivatives convolved as bounded functions. In addition, each delta mass $[f_x]_\xi$ of the distributional second derivative contributes a translate of the kernel times this jump. Using $w\le1/(2s)$ and mass one bounds these terms by $E_X$. There is no derivative of a delta since $f$ is continuous in $x$. Passing to the limit first in $\epsilon$, then in $R$ by monotone convergence of the integrated absolute error, proves the asserted comparison. The cutoff at 2 thus charges the entire remote tail through its jump.

It remains to restore survival after reaching $s_0$. In the definition of $q(s_0,x,h)$ a left failure requires that $x+s_0 B_u+h u/2\le0$ at some $u$, since $e^{u/2}-1\ge u/2$. The exponential martingale for this drifted Brownian motion, stopped at zero or a fixed time, gives

$$
 1-q(s_0,x,h)\le e^{-hx/s_0^2}+e^{-(1-h)(1-x)/s_0^2}.
$$

For example the first probability is at most $e^{-hx/s_0^2}$ by using the exponential of $-h(x+s_0B_u+hu/2)/s_0^2$. Each exponential integrates over the unit square to at most $s_0^2(1+\log(1/s_0^2))$, by integrating first in $x$ and bounding by $\min(1,s_0^2/h)$ after reflection if needed. Propagating by (6) gives the subtraction on the left in (8). This error has one sign. The part $z<s_0$ costs at most $s_0$ on the upper side. Finally for any omitted $h$ the integral over $z\le1$ is at most 1 and the integral over $z>1$ is at most $1/2$ by (5)–(6) with $s=1$, $g=1$. The omitted length is $2\eta$. This proves (8).

## 5. Finite certificate and arithmetic

The scripts regenerate the polynomials and verify the inequalities. Numerical collocation chooses a candidate. All subsequent bounds use the resulting integers. Any collection of integers passing the same tests suffices.

### Boxes and coefficients

Reflect about $h=1/2$, doubling contributions from $h\in[\eta,1/2]$. Use slabs $s\in[a,2a]$, $a=2^p$, $-16\le p\le0$, and strips $h\in[b,2b]$, $b=2^j$, $-14\le j\le-2$. There is no differentiation in $h$, so strip traces need not match. In a slab use spatial knots

$$
 0,\quad 2^e,2^{e+1},\ldots,2^{-1},\qquad e=\min(2p-1,-2),
$$

and their reflections in $1/2$ without duplicating the midpoint. On a spatial cell $[l,l+d]$ write

$$
 h=b(1+v),\quad x=l+du,\quad s=a(1+r),\qquad (v,u,r)\in[0,1]^3 .
$$

Use tensor Bernstein coefficients of degrees $(K,N,M)=(7,10,10)$ in that order, stored as integers divided by $D=2^{46}$. Here $B_i^n(u)=\binom ni u^i(1-u)^{n-i}$. The generator solves collocation equations using interior Gauss points in space and Radau points in scale, interpolates across the strip, rounds and sets the boundary and shared coefficients. The checker tests the shape, coefficient size, zero boundary values and equality of adjacent spatial traces. It uses Python integers in object arrays for the polynomial arithmetic. The integral of a Bernstein polynomial over its unit cube is the arithmetic mean of its coefficients. Thus each box contributes $2b\,a\,d$ times that mean to $J$.

### Residual and jump bounds

In local coordinates the checker computes

$$
 d\mathcal D f=d(1+r)f_r+(l+du-b(1+v))f_u
 -\frac{a^2}{d}(1+r)^2 f_{uu}. \tag{9}
$$

A derivative replaces degree-$n$ coefficients by $n$ times their forward differences. Multiplication by $\alpha(1-u)+\beta u$ takes coefficients $c_i$ to $((n+1-i)\alpha c_i+i\beta c_{i-1})/(n+1)$ with missing entries zero. Setting both constants to one gives degree elevation. The function named **mul** keeps the factor $n+1$ in its numerator. In **residual**, the spatial coordinates are scaled by $G=2^{33}$. All $Ga^2/d$ are integral, which is tested. The three terms use final degrees $(K+1,N,M+2)$ and common denominator

$$
 GD(K+1)N(N-1)M(M+1)(M+2).
$$

The integral of the square of (9) on the unit cube is computed with one Bernstein Gram matrix per axis. Integrating each product of two basis elements gives exactly

$$
 H^n_{ij}=\frac{\binom ni\binom nj}{(2n+1)\binom{2n}{i+j}}.
$$

For squared norm $A/B$ the checker uses the upper bound $(1+\lfloor\sqrt{\lfloor U^2 A/B\rfloor}\rfloor)/U$ for the norm, with $U=10^{24}$. Cauchy–Schwarz on the unit cube bounds the integral of the absolute polynomial by this norm. In $E_R$, the factor $d$ has already been included, and $ds/s=dr/(1+r)\le dr$. Hence the contribution is at most $2b$ times this norm times the bound in (6) or (7), with $1/(2a)$ as the generic bound and $\delta=\max(0,b-l-d,l-2b)$.

For $E_X$ the scale factor reduces to $ds/2$. The endpoint derivatives in $x$ are given by the adjacent coefficient differences times $N/d$. Multiply the mean of the absolute coefficients of the derivative difference by $2b\cdot a/2$. At scale seams the coarser grid is restricted to the finer one by at most two midpoint subdivisions of a spatial cell. The de Casteljau averages on the two edges of the subdivision triangle are the exact traces on the two halves by the binomial theorem. The checker uses a common extra denominator $2^{2N}$ even for unsplit cells. On the finer cells the two-dimensional Gram norm bounds the absolute difference integral. At the two outer scales the mean absolute coefficients suffice. Multiply these unit-square bounds by $2b$ times the spatial width and divide by twice the seam scale.

### Outcome

The exact comparisons in **verify.py** establish

| Quantity | Verified range or upper bound |
|---|---:|
| $J$ | $(0.417710,0.417730)$ |
| $E_R$ | $<0.000520$ |
| $E_X$ | $<0.000030$ |
| $E_S$ | $<0.000170$ |

Use $E<0.000720$ in (8). Since $\log 2<7/10$ by the first four terms of the exponential series,

$$
 0.417710-0.000720-2^{-16}(1+32\cdot0.7)
 < I <
 0.417730+0.000720+2^{-16}+3\cdot2^{-14}.
$$

Equation (4) gives the theorem. The final comparisons use squares and $3.141<\pi<3.142$, checked by the alternating arctangent series through terms of degrees seven and nine in $\pi=16\arctan(1/5)-4\arctan(1/239)$ (the tangent addition formula). The printed integer floors in **check_output.txt** are diagnostics only. The comparisons use exact fractions independently of the reported floors.

## References

1. S. Qin, [Cover times and ranges of elephant random walks](https://arxiv.org/pdf/2609.17264v1), Theorem 1.1, Proposition 1.2(ii), Question 1.
2. H. Mohamed, [Escape times of the elephant random walk: moments, the critical constant, and the density of the limit at the origin](https://arxiv.org/pdf/2612.09061v1), Theorem 1.7 and Open Question 8.3. This distinguishes interval exit from cover.
3. Y. Shmalo, [Cover and exit times of elephant walks in the critical window](https://zenodo.org/records/25389002), December 18, 2026, Theorem 1.1 and Corollary 1.2. [Fixed PDF](https://zenodo.org/api/records/25389002/files/elephant-walk-cover-exit-critical-window.pdf/content).
4. Y. Shmalo, [Cover and exit for elephant walks approaching criticality](https://raw.githubusercontent.com/yspennstate/elephant-walk-cover-exit-critical-window/c632466352e7729fc8ab29249c50ad6b814d10be/supplement/correction.pdf), supplementary draft, Theorem 1.1, Appendices I–K and open problems, p. 36. The author describes this version as pending human review.
