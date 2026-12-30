# The order of the range of the planar balanced excited walk

## 1. Statements and conventions

Let $Z_n=(X_n,Y_n)$ start at $Z_0=0$ on $\mathbb Z^2$. At a site with no previous departure the step is horizontal, including the step at time zero. Every other step is vertical. In either direction the sign is an independent fair coin. Put

$$
R_t=|\{Z_0,\ldots,Z_t\}|,\qquad H_t=|\{Z_0,\ldots,Z_{t-1}\}|,\qquad L=\log(2+t).
$$

Thus $H_t$ counts the horizontal steps up to time $t$ and $H_t\le R_t\le H_t+1$. All logarithms are natural. Letters $c,C$ denote positive absolute constants that may change between uses.

**Theorem.** For all sufficiently large integers $t$,

$$
\mathbb P\{H_t>C t/L^2\}\le C\exp(-c t^{1/8}). \tag{1}
$$

This bound for the number of horizontal steps holds conditionally for the next $t$ steps after any finite history. For the walk started with a fresh lattice, there is an absolute $c_0>0$ such that for integers $4\le r\le c_0 t/L^2$,

$$
 e^{-C I_t(r)}\ \le\ \mathbb P\{R_t\le r\}\ \le\ C e^{-c I_t(r)},
 \qquad I_t(r)=\max\{\sqrt{t/r},\,t/r^2\}. \tag{2}
$$

In particular, almost surely for all sufficiently large $t$,

$$
 c\,t/L^2 \le R_t\le C\,t/L^2. \tag{3}
$$

This is an order estimate. It gives neither a limiting constant nor a decision between recurrence and transience for PC-91371.

**Prior work and proof plan.** Angel, Holmes and Ramírez [1] proved the dichotomy for the set of recurrent sites and gave range bounds, using the opposite axis convention. Shmalo [2, Theorems 1 and 2] gives a zero-one law and eventual almost sure bounds with lower scale $t/(L^2(\log L)^3)$ and upper scale $t/\log L$. His equation (1) gives a lower-tail bound at scale $t/[L(L+x)^2]$ with failure probability $Ce^{-x}$. His Open Problem 2 asks for the order of the range and discusses $t/(\log t)^2$ based on simulations.

Peres and Qin [3, Section 5.3, Eq. (5.6)] use $N_t$ for our $R_t$. With one coordinate on subsequent departures, their estimates are $\exp[-C(r+t/r^2)]$ from below and $\min(1,\exp[Cr-ct/r^2])$ from above for sufficiently large $r$. These already give the $t/r^2$ rate for $r$ sufficiently far below $t^{1/3}$. The additional range in (2) includes $t^{1/3}\ll r\le c_0 t/L^2$, with rate $\sqrt{t/r}$ on both sides. We use the interval eigenfunction estimate of [3, Eq. (5.8)] on both independent sign streams, with unequal time horizons and optimized widths.

We use the Fourier occupation equation, resolvent energy method and anisotropic decomposition of [2, Sections 2–4]. We give the estimates needed here in full. Two ingredients are a spatial eighth-moment bound for a field generated at adaptively selected distinct sites, and a test of the occupation equation on a narrow sector where the horizontal noise must carry substantial energy. For (1) this noise forces a cost in vertical steps. For (2) we estimate the noise against vertical occupation over successively narrower sectors, avoiding a loss from spatial maxima. The rectangular confinement argument supplies the other direction of (2).

## 2. Two martingale estimates

We use finitely many steps and the usual filtration just before each coin. Predictable quantities are known then. Terms may be turned off predictably, in particular by stopping. For predictable real $d_i$, fresh signs $\epsilon_i$ and $y,v>0$, we use

$$
 \mathbb P\{\textstyle\sum_i\epsilon_i d_i\ge y,\ \sum_i d_i^2\le v\}
 \le e^{-y^2/(2v)}. \tag{4}
$$

Indeed $\cosh u\le e^{u^2/2}$ gives the exponential supermartingale, followed by optimization. We use the same argument with any deterministic finite horizon.

**Vector estimate** ([2, Lemma 6], sign case). For predictable vectors $w_i$ in a real Hilbert space, all in a fixed finite-dimensional subspace, put $S=\sum_i\epsilon_i w_i$ and $Q=\sum_i w_i\otimes w_i$. For positive $d,\lambda,x$,

$$
 \mathbb P\{\|S\|^2> 2d+4\lambda x,\ \mathrm{tr}\,Q\le d,\ \|Q\|_{\rm op}\le\lambda\}
 \le e^{-x}. \tag{5}
$$

Apply the exponential estimate before optimization to the scalar products with a fixed vector, then integrate that vector against a centered Gaussian of covariance $\lambda^{-1}$ times the identity. Completing the square gives expectation at most one for

$$
 \det(1+Q/\lambda)^{-1/2}
 \exp\big(\langle S,(\lambda+Q)^{-1}S\rangle/2\big).
$$

On the indicated event its logarithm exceeds $x$, by $\log(1+y)\le y$ and the operator bound. Complex function spaces use the real part of the inner product. Only finitely many translations are possible at a fixed time horizon.

**Spatial estimate.** Let $K$ be a real kernel in $\ell^{8/5}(\mathbb Z^2)$. Use at most $r$ predictable active times. At each such time select a predictable site $z_i$, distinct from all previously selected sites. Set

$$
 F_n(z)=\sum_{i\le n,\ {\rm active}}\epsilon_i K(z-z_i),\qquad
 M_n(z)=\max_{k\le n}|F_k(z)|,\quad F_0=0.
$$

Then for $x\ge1$, at the terminal time $N$,

$$
 \mathbb P\!\left\{\|M_N\|_8>
 C\left(r^{1/8}\|K\|_2+\sqrt{x}\,\|K\|_{8/5}\right)\right\}\le e^{-x}. \tag{6}
$$

In particular this estimate does not condition on the final set of sites.

*Proof.* For $|f|\le M$ put $P(M,f)=3M^8/4-M^6 f^2+f^8$. It dominates $cM^8$ since the minimum of $3/4-y+y^4$ on $[0,1]$ is positive. After a step from $f$ to $f'$ the update of $M$ to $\max(M,|f'|)$ can only decrease $P(M,f')$, since the partial derivative in $M$ is $6M^5(M^2-(f')^2)$ on the interval of change. Taylor expansion in $f$ therefore bounds the increase by

$$
 (8f^7-2M^6 f)\epsilon_i k+C(M^6 k^2+|k|^8),
 \qquad k=K(z-z_i),
$$

where $M,f$ are the preceding values. Sum over space and up to any time $n$. Write $q(z)=\sum_{i\le n,\ {\rm active}}K(z-z_i)^2$. Distinctness gives $q\le\|K\|_2^2$ and $\sum_z q(z)\le r\|K\|_2^2$. The remainders are bounded in sum by

$$
 C\sum_z(M_n(z)^6 q(z)+q(z)^4)
 \le (c/2)\|M_n\|_8^8+C' r\|K\|_2^8 .
$$

Consequently $(c/2)\|M_n\|_8^8\le C'r\|K\|_2^8+\sum_{i\le n}\epsilon_i d_i$, where $d_i$ is the spatial sum of the linear coefficient, zero when inactive. All sums converge absolutely by the finite horizon and Hölder's inequality.

Stop on first reaching $\|M_n\|_8\ge B$, or at $N$ if that never happens. The running maximum $M_*$ just before the last included step has norm at most $B$ and dominates the pre-step maxima at all included times. Pathwise, by distinctness again and Young's convolution inequality,

$$
 \sum_{i\ {\rm included}} d_i^2
 \le C\||\check K|*M_*^7\|_2^2
 \le C\|K\|_{8/5}^2 B^{14},\qquad \check K(z)=K(-z).
$$

Indeed $5/8+7/8=1+1/2$. The envelope enters only after the predictable coefficients have been formed. If $B$ exceeds a sufficiently large multiple of $r^{1/8}\|K\|_2$, reaching it requires the stopped scalar martingale to exceed $c'B^8$. Applying (4) gives (6), with the zero kernel immediate. $\square$

## 3. Sector estimates on the lattice

Use $k=(u,s)\in[-\pi,\pi]^2$ with normalized measure $dk=du\,ds/(2\pi)^2$, and $\widehat f(k)=\sum_z f(z)e^{ik\cdot z}$. Let $a=1-\cos u$, $b=1-\cos s$. Write $\|\cdot\|_p$ for spatial norms and use $L^p$ for frequency norms.

We record the multiplier estimates explicitly to track uniformity for thin sectors. Let $0<\beta\le1$. Suppose a multiplier $U$ is a sum over a finite set of dyadic scales $h$ between $h_0>0$ and a fixed constant, with each smooth periodic piece supported in

$$
 |u|\le C h,\qquad |s|\le C\beta h,\qquad
 |\partial_u^i\partial_s^j U_h|\le C_{ij}h^{-i}(\beta h)^{-j}. \tag{7}
$$

Assume bounded overlap of supports. The constants in the estimates below may depend on these fixed bounds. We use

$$
 \|UV\|_{8/7}\le C\|V\|_1^{3/4}\|UV\|_2^{1/4}, \tag{8}
$$

where $UV$ in space denotes the inverse transform of $U\widehat V$. If instead a multiplier $W$ has the same bounds with an extra factor $1/h$ in the derivative estimates (including order zero), then its inverse kernel $K$ satisfies

$$
 \|K\|_2^2\le C\beta\big(1+\log^+(1/h_0)\big),\qquad
 \|K\|_{8/5}\le C\sqrt\beta\,(\beta h_0^2)^{-1/8}. \tag{9}
$$

Here $\log^+ y=\max(0,\log y)$.

*Proof.* Put $d(z)=|z_1|+\beta|z_2|$. By integration by parts up to four times in the coordinate with greater scaled distance, the inverse kernels of (7) satisfy

$$
 |K_h(z)|\le C\beta h^2(1+h d(z))^{-4}. \tag{10}
$$

The bound follows also at small distance by integrating the absolute value. Periodicity removes boundary terms. For $W_h$ multiply the right side by $1/h$. The sum of the fourth-power decay factor over the lattice is at most $C/(\beta h^2)$, by counting points in expanding rectangles. Thus the $8/5$ norm of the latter kernel is at most $C\beta^{3/8}h^{-1/4}$. Geometric summation proves the second bound in (9), and bounded overlap plus Parseval gives the first.

For (8) we give the weak $(1,1)$ argument as in [2, Lemma 10]. For the kernel of $U$, a unit difference in either coordinate gives an extra factor $h$ or $\beta h$ in (10), respectively, by multiplying the symbol by $e^{iu}-1$ or $e^{is}-1$. Hence for $d(z')\le w$ the sum of $|K_h(z-z')-K_h(z)|$ over $d(z)\ge2w$ is bounded by $C h w$ by telescoping. For $hw\ge1$, summing the tails of (10) gives $C(hw)^{-2}$. Summing the better bounds over $h$ gives an absolute constant.

Take a power of two $n_0$ with $1\le\beta n_0<2$. Use aligned dyadic rectangles of side lengths $(2^j,n_0 2^j)$, $j\ge0$, and $(1,2^j)$ for $1\le 2^j<n_0$. For $\lambda>0$ take maximal rectangles where the average of $|V|$ exceeds $\lambda$. They are disjoint and have total cardinality at most $\|V\|_1/\lambda$. Replace $V$ there by its average. Since singletons occur in the grid, the resulting function has supremum at most $4\lambda$ by the parent bound, and $\ell^1$ norm at most $\|V\|_1$. By the $L^\infty$ multiplier bound and Parseval its image exceeds $\lambda$ in absolute value on a set of cardinality at most $C\|V\|_1/\lambda$. The differences on each rectangle have mean zero and total $\ell^1$ norm at most $2\|V\|_1$. With $w$ twice $\beta$ times the vertical side, the rectangle lies in a $d$-ball of radius $w$ around any of its points. Doubling that radius yields a set of cardinality at most a constant times that of the rectangle, including the single-column case. Off these enlarged sets the difference estimate just proved and cancellation bound the $\ell^1$ norm of the image of all differences by $C\|V\|_1$. This proves the weak bound. Finally integrate the distribution bound

$$
 \#\{|UV|>\lambda\}\le\min(C\|V\|_1/\lambda,\ \|UV\|_2^2/\lambda^2)
$$

against $(8/7)\lambda^{1/7}d\lambda$ to obtain (8). $\square$

## 4. Occupation equation

Take a segment of at most $t$ steps, stopped predictably in the sense that inclusion of each step is decided before its coin. Denote the horizontal and vertical departure counts at $z$ by $H(z),V(z)$, with transforms $h,v$. In the rest of the proof $h$ denotes this transform except where a dyadic scale is explicitly specified. Always $H(z)\in\{0,1\}$. Write $z_i$ for the departure site of step $i$ and put

$$
 S_H=\sum_{i\ {\rm horizontal}}\epsilon_i e^{ik\cdot z_i},\qquad
 S_V=\sum_{i\ {\rm vertical}}\epsilon_i e^{ik\cdot z_i}.
$$

Telescoping $e^{ik\cdot Z}$ along the segment gives the specialization of [2, Eq. (6)]

$$
 ah+bv=i\sin u\, S_H+i\sin s\, S_V+E,\qquad
 E=e^{ik\cdot Z_{\rm start}}-e^{ik\cdot Z_{\rm end}},\quad |E|\le2. \tag{11}
$$

Here and below the $i$ multiplying a sine denotes the imaginary unit. On a fresh start at time zero, $V(z)>0$ implies $H(z)=1$, so $\int\operatorname{Re}(\bar h v)\,dk=\sum V(z)$. We use this last identity only for the lower bound.

A useful estimate, also underlying [2, Lemma 8], is that except with probability $Ce^{-x}$, for $x\ge1$,

$$
 \max_y\sum_{z_1}V(z_1,y)\le C\sqrt{t(L+x)}. \tag{12}
$$

The vertical signs may be read in order from a separate simple walk, completed to length $t$. After its first visit to a given level, the successive return times are independent copies of one plus a passage time from 0 to 1. The sum of $q$ such passage times has the law of the time to reach $q$, by the strong Markov property. The probability of $q$ returns within $t$ steps is thus at most $2e^{-q^2/(2t)}$ by reflection and the sign bound. Sum over at most $2t+1$ levels relative to the start. This construction works conditionally after any history.

## 5. Upper bound by a sector with large horizontal noise

Fix constants $A,D\ge1$ to be chosen, set $\alpha=A/L$, $\theta=\alpha^2$, $r=\lceil D\theta t\rceil$, and stop at $t$ or just after horizontal step $r$, whichever comes first. We work for large $t$ so $\alpha$ is small and $r\le t$. This proof permits an arbitrary preceding history. Let $n_H\le r$ be the number of included horizontal steps.

Let $d_0=t^{-1/16}$. Use a smooth real cutoff $0\le\psi\le1$, even in each variable, supported on

$$
 d_0\le |u|\le 1,\qquad 1\le |s|/(\alpha |u|)\le 2,
$$

equal to one on $2d_0\le|u|\le 1/2$ and $5/4\le |s|/(\alpha |u|)\le 7/4$. Take a product of smooth cutoffs in $|u|/d_0$, $|u|$ and $|s|/(\alpha|u|)$ with fixed transition shapes. Set

$$
 P=i\psi\sin u/a,\quad W=P S_H,\quad N=i\psi(\sin s/a)S_V,\quad
 U=\psi b/(\theta a),\qquad J_H=\int |P|^2\,dk.
$$

All ratios are extended by zero off the support. By $a\asymp u^2,\ b\asymp s^2$ there,

$$
 cA\le J_H\le CA,\quad
 \int|\psi\sin s/a|^2\,dk\le C\theta A,\quad
 \|P\|_{L^\infty}+\|\psi\sin s/a\|_{L^\infty}\le C/d_0. \tag{13}
$$

All constants in (13) are independent of $A,D$ once $t$ is sufficiently large relative to them. For the first estimate integrate a constant multiple of $\alpha\,du/u$ between the cutoff scales. Decomposing dyadically in $|u|$ gives (7) for $U$ with $\beta=\alpha$, and (9) for $P$ with $h_0$ comparable to $d_0$. Indeed the rescaled symbols on each piece, with coordinates $u/h,s/(\alpha h)$, have uniformly bounded derivatives after multiplication of $P$ by $h$. The inverse kernel of $P$ is real.

Take $x=t^{1/8}$. We work off events with combined probability at most $Ce^{-cx}$. The following estimates have absolute constants for any fixed $A,D$ and all sufficiently large $t$.

* **Vertical noise.** We have $\|N\|_{L^2}^2\le C t\theta A$. In (5) the trace is at most $Ct\theta A$ by (13). By Bessel's inequality the operator norm is at most $C d_0^{-2}\max_z V(z)$, since each exponential occurs with multiplicity $V(z)$. By (12) this is at most $Ct^{11/16}$. Its product with $x$ is $O(t^{13/16})=o(t\theta A)$.
* **Horizontal energy.** On $\{n_H=r\}$,
  $$
  \tfrac12 r J_H\le \|W\|_{L^2}^2\le \tfrac32 r J_H. \tag{14}
  $$
  To see this, the squared norm increases by $J_H+2\epsilon_i B_i$ on a horizontal step, where $B_i$ is the real inner product of the previous field with $P e^{ik\cdot z_i}$. For each fixed candidate site $z$ and time, the same inner product with $z_i$ replaced by $z$ is a sign sum over preceding distinct sites. The sum of squared coefficients is at most $\int |P|^4\,dk\le C d_0^{-2}J_H$ by Parseval. A union bound in (4) over at most $t(2t+1)^2$ choices gives $|B_i|\le C d_0^{-1}\sqrt{J_H x}$ simultaneously outside an event of probability $Ce^{-cx}$. Hence on this good event the sum of squares of the martingale coefficients $2B_i$ is at most $C r d_0^{-2}J_H x$. Apply (4) at threshold $rJ_H/2$ with this variance bound, using both signs. The exponent is at least $c r J_H d_0^2/x$, which exceeds $x$ for large $t$. This proves the stated exceptional probability without conditioning the signs on $\{n_H=r\}$.
* **Spatial norm.** Write $W^\vee$ for the inverse transform. Equations (6), (9) and (13) give
  $$
  \|W^\vee\|_8\le C r^{1/8}\sqrt A+
  C\sqrt{x}\,\alpha^{3/8}d_0^{-1/4}\le C r^{1/8}\sqrt A . \tag{15}
  $$
  The power of $t$ in the second term is $5/64<1/8$.

Now suppose $n_H=r$ on the good event. Multiplication of (11) by $\psi/a$ yields

$$
 \psi h+\theta U v=W+N+\psi E/a. \tag{16}
$$

Write $w=\|W\|_{L^2}$. By (13)–(14), $w\asymp\sqrt{Ar}$. We have $\|\psi h\|_{L^2}\le\sqrt r$, $\|N\|_{L^2}\le C\sqrt{A\theta t}$ and $\|\psi E/a\|_{L^2}\le C d_0^{-2}$. Choose $A$ and $D$ large enough that their sum is at most $w/2$ for large $t$. Then $\|UV\|_2\le 2w/\theta$ by (16). Taking the inner product with $W$ in (16) and using (8) and (15) gives

$$
 w^2/2\le \theta\,|\langle W^\vee,UV\rangle|
 \le C \theta\sqrt A\,r^{1/8}t^{3/4}(w/\theta)^{1/4}.
$$

After division by $w^2$ the right side is at most $C A^{-3/8}(\theta t/r)^{3/4}\le C A^{-3/8}D^{-3/4}$. Increasing the fixed constants makes this less than $1/2$, a contradiction. Thus reaching $r$ horizontal steps is exceptional, proving (1).

## 6. Lower bound by a resolvent and shrinking sectors

### 6.1. Parameters and occupation energy

We first prove, for integers $t^{1/3}\le r\le c_1 t/L^2$,

$$
 \mathbb P\{H_t<r\}\le C\exp(-c\sqrt{t/r}). \tag{17}
$$

Use the fresh start. Take small absolute $\delta,\kappa>0$, and set

$$
 \alpha=\sqrt{r/(\delta t)},\quad\theta=\alpha^2,\quad m=1/(\alpha t),\quad
 x=\kappa/\alpha,\qquad c_1=\delta\kappa^2 .
$$

Thus $r=\delta\theta t$, $\alpha L\le\kappa$, $x\ge L$, and $m\le\theta$ since $\alpha^3 t\ge1$. Stop as in Section 5 at the earlier of time $t$ and the completion of horizontal step $r$. Put $B=\sum_z V(z)$ and define

$$
 G=(m+\theta a+b)^{-1},\qquad I=\int G\,dk,\qquad J=\int G^2\,dk .
$$

Since the denominator is comparable to $m+\alpha^2 u^2+s^2$, rescaling $u$ by $\alpha$ and integrating over a bounded disk gives

$$
 I\le C L/\alpha,\qquad J\le C/(\alpha m). \tag{18}
$$

Write $E_H=\int G|S_H|^2\,dk$, $E_V=\int G|S_V|^2\,dk$ and $D_v=\theta\int Gb|v|^2\,dk$. With $F$ the real field of transform $\theta G i\sin u\,S_H$, we have

$$
 B+D_v/2 \le 2(r+\theta t)I+C E_H+C\theta E_V+
 \sqrt{2r E_V}+m t\sqrt{rJ}+\langle V,F\rangle . \tag{19}
$$

For completeness, multiply (11) by $G(\bar h+\theta\bar v)$ and integrate real parts. The left side equals

$$
 \int Ga|h|^2\,dk+D_v+B-m\int G\operatorname{Re}(\bar h v)\,dk .
$$

Here we used $\sum H(z)V(z)=B$. Absorb the two same-direction noise terms using $\sin^2 u\le2a$, $\sin^2 s\le2b$ and the first term and half of $D_v$. Pairing $h$ with vertical noise costs at most $\sqrt{2r E_V}$ by $Gb\le1$ and $\|h\|_{L^2}\le\sqrt r$. The endpoint uses $|h|\le r, |v|\le t$ and the mass correction uses Cauchy–Schwarz. This proves (19), the occupation estimate of [2, Eqs. (7), (16)] in the present notation.

### 6.2. Bounds for the two noise energies

With failure probability at most $Ce^{-x}$,

$$
 E_H\le C(rI+x/m),\qquad
 E_V\le C(tI+x\Lambda),\qquad
 \Lambda=C\sqrt{t(L+x)}/\sqrt{m\theta}. \tag{20}
$$

Here are details of the argument of [2, Lemmas 7–8]. Use (5) with vectors $\sqrt G e^{ik\cdot z_i}$. The trace bounds are $rI,tI$. Horizontal distinctness gives operator norm at most $1/m$ by Bessel's inequality. For vertical steps the Gram matrix has entries $g(z_i-z_j)$ with $g=G^\vee$. The kernel is nonnegative by expanding in powers of $(\theta\cos u+\cos s)/(m+\theta+1)$ and is bounded by $g(0,y)$ at $(z_1,y)$. For the latter fact write $G$ as the integral over $\tau\ge0$ of $e^{-m\tau} e^{-\theta a\tau} e^{-b\tau}$. Each factor in a single coordinate has nonnegative Fourier coefficients by its exponential series, with maximum at zero by the triangle inequality. Also

$$
 \sum_y g(0,y)=\int_{-\pi}^{\pi}\frac{du}{2\pi(m+\theta a)}
 \le C/\sqrt{m\theta}.
$$

The series for $G$ is absolutely summable in coefficients since $m>0$. Thus by (12) the maximal row sum of the vertical Gram matrix is at most $\Lambda$ outside an event of probability $Ce^{-x}$. This bounds its operator norm, giving (20).

Since $L+x\le2\kappa/\alpha$ and $m=1/(\alpha t)$, we obtain

$$
 E_H\le C\kappa t,\qquad
 \theta E_V\le C(\kappa+\kappa^{3/2})t,\qquad
 m\sqrt{rJ}\le C\sqrt\delta .
$$

Indeed $\Lambda\le Ct\sqrt\kappa/\alpha$. Thus all terms on the right of (19) other than the field pairing sum to at most $C(\sqrt\delta+\sqrt\kappa)t$ for $0<\delta,\kappa\le1$.

### 6.3. The horizontal field paired with vertical occupation

Let $d(u)=\sqrt{m/\theta+a}$ and $q=b/(\theta d(u)^2)$. Then $Gb=q/(1+q)$. Choose a smooth nonincreasing function $\chi$ on $[0,\infty)$ equal to one on $[0,1]$ and zero on $[4,\infty)$. Use a head multiplier $1-\chi(q)$ and the bands

$$
 \psi_j=\chi(4^j q)-\chi(4^{j+1}q),\quad
 \rho=2^{-j},\qquad j=0,1,\ldots .
$$

They sum with the head to one almost everywhere, the omitted line $s=0$ having measure zero. On the head $Gb\ge1/2$ and $\|\widehat F\|_{L^2}^2\le2\theta E_H$ since $\theta aG\le1$. Its contribution to the pairing has absolute value at most $C\sqrt{D_v E_H}$.

For a band write $F_j=(\psi_j\widehat F)^\vee$. Let $U_j$ be a smooth multiplier equal to one on that band, supported on $1/8\le q/\rho^2\le8$ and bounded by one, using a fixed cutoff profile. Then

$$
 \langle V,F_j\rangle=\langle U_j V,F_j\rangle,\qquad
 \|U_j V\|_2\le C\rho^{-1}\sqrt{D_v/\theta}.
$$

The latter follows from $Gb\ge c\rho^2$ there. The inverse kernel $K_j$ of $\psi_j\theta G i\sin u$ is real. We claim

$$
 \|K_j\|_2^2\le C\rho\alpha L,\qquad
 \|K_j\|_{8/5}\le C\sqrt{\rho\alpha}\left(\frac{\alpha}{\rho m}\right)^{1/8}. \tag{21}
$$

Indeed decompose with a smooth dyadic partition in $d(u)$ into scales $h$ from a constant times $\sqrt m/\alpha$ to a constant. On a piece, $|u|\le Ch$, $|s|\asymp\rho\alpha h$. In the scaled variables $u/h,s/(\rho\alpha h)$ the functions $a/h^2$, $b/(\rho\alpha h)^2$ and $\sin u/h$ have bounded derivatives of every fixed order. Also $d(u)^2/h^2$ is bounded above and away from zero. Hence $q/\rho^2$ and $h\theta G\sin u=(\sin u/h)/[(d(u)/h)^2(1+q)]$ have uniformly bounded scaled derivatives. This gives (7) for $U_j$ and (9) for $K_j$, with $\beta=\rho\alpha$ and $h_0\asymp\sqrt m/\alpha$. The overlap bound follows from the dyadic partition in $d(u)$. This proves (21).

Apply (6) to $F_j$ with parameter $x+j$. Outside a combined event of probability at most $Ce^{-x}$, simultaneously for all $j$,

$$
\begin{aligned}
 \|F_j\|_8
 &\le C\sqrt{\rho\alpha}\left(\sqrt L\,r^{1/8}
      +\sqrt{x+j}\left(\frac{\alpha}{\rho m}\right)^{1/8}\right)\\
 &\le C\sqrt\kappa\,(1+j)^{1/2}\rho^{3/8}(\theta t)^{1/8}.
\end{aligned} \tag{22}
$$

We used $\alpha/m=\theta t$, $x\ge1$ and $\alpha x=\kappa$. By (8) and Hölder,

$$
 |\langle V,F_j\rangle|
 \le C t^{3/4}\left(\rho^{-1}\sqrt{D_v/\theta}\right)^{1/4}\|F_j\|_8
 \le C\sqrt\kappa\,(1+j)^{1/2}2^{-j/8} t^{7/8} D_v^{1/8}. \tag{23}
$$

The factor $2^{-j/8}$ is summable even with the square root in $j$. The decomposition also converges in $L^2$ by dominated convergence. Including the head term gives

$$
 |\langle V,F\rangle|\le C\sqrt\kappa\,(t+D_v).
$$

Choose $\delta$ and then $\kappa$ sufficiently small in (19). We obtain $B+D_v/4\le t/4$ off events of total probability at most $Ce^{-x}$. On $\{H_t<r\}$ the stopped segment has length $t$ with $B\ge t-r\ge t/2$, a contradiction. Since $x=\kappa\sqrt{\delta t/r}$ this proves (17).

## 7. Completing the probability bounds

For $r\ge t^{1/3}$ in (2), $\{R_t\le r\}$ implies $H_t<r+1$. Apply (17) to $r+1$, reducing $c_0$ to at most $c_1/2$. For $r<t^{1/3}$, $X_n+Y_n$ is a one-dimensional simple walk. If $R_t\le r$ it has stayed within $[-r,r]$ throughout. The expected exit time from this interval starting at $j$ is $(r+1)^2-j^2$, as follows from the finite difference equation. In each successive block of $2(r+1)^2$ steps the conditional survival probability is therefore at most $1/2$. This gives $C\exp(-ct/r^2)$. The two rates coincide at $r=t^{1/3}$.

For the reverse inequality use independent horizontal and vertical simple walks as sign streams. For integers $w,h'\ge2$ with $wh'\le r$, require the horizontal walk to remain in a fixed interval of $w$ sites for $r$ steps and the vertical walk to remain in one of $h'$ sites for $t$ steps, each started at a middle site. The planar walk cannot take horizontal step $r+1$ by time $t$ on this event. Otherwise its first $r+1$ horizontal departure sites, including the one just before that step, would be distinct and all in a rectangle of at most $r$ sites. Thus $R_t\le r$.

The probability of confinement for $n$ steps on $k\ge2$ sites is at least $\cos(\pi/(k+1))^n\ge e^{-Cn/k^2}$. Indeed the killed transition matrix on $1,\ldots,k$ has positive eigenfunction $\sin(\pi j/(k+1))$, maximal at a middle site. Normalize it to maximum one and apply the matrix $n$ times to the constant one. The last inequality follows from boundedness of $-\log(\cos y)/y^2$ for $0<y\le\pi/3$. Independence gives a lower bound of $\exp[-C(r/w^2+t/(h')^2)]$.

Take $w=\max(2,\lfloor(r^3/t)^{1/4}\rfloor)$ and $h'=\lfloor r/w\rfloor$. Since $4\le r\le t$, $w\le\sqrt r$ and $h'\ge2$. For $r\ge t^{1/3}$ the sides are comparable to $(r^3/t)^{1/4}$ and $(rt)^{1/4}$. Below this threshold $w=2$ and $r\le t/r^2$. This proves the remaining half of (2).

Finally apply (2) at $\lfloor a_0t/L^2\rfloor$ with fixed $a_0>0$ small enough that $a_0\le c_0$ and $c/\sqrt{a_0}>2$ in that inequality. Both failure bounds are summable over integer $t$. The first Borel–Cantelli lemma and $R_t\le H_t+1$ give (3). They also imply $\mathbb E R_t\asymp t/L^2$ since $R_t\le t+1$.

## 8. Scope for PC-91371

The estimate identifies the order of the horizontal clock and hence $\mathbb E X_t^2\asymp t/L^2$ and $\mathbb E Y_t^2=t-\mathbb E H_t$ by martingale orthogonality. It does not control the vertical coordinate at visits to a specified column well enough to decide infinitely many returns to a specified site. The all-or-none statement in [1] and the zero-one law in [2] serve as context only. No implication from the order of the range to recurrence is assumed.

## References

1. O. Angel, M. Holmes and A. Ramírez, [Balanced Excited Random Walk in Two Dimensions](https://researchers.ms.unimelb.edu.au/~mholmes1%40unimelb/BERW_main.pdf), author manuscript, Theorems 1.1 and 1.5.
2. Y. Shmalo, [The range of balanced excited random walks and a zero–one law in the plane](https://zenodo.org/records/25566180), fixed preprint, December 2026, especially Theorem 2, Sections 2–4 and Open Problem 2. See also the [pinned source](https://github.com/yspennstate/range-of-balanced-excited-random-walks/blob/22b172d85182747bc5d0f89e759b9a015ab20ca9/paper.tex).
3. Y. Peres and S. Qin, [Transience of a balanced excited random walk with vertical motion on return visits](https://arxiv.org/pdf/2611.41119), arXiv:2611.41119v1, Section 5.3, Eqs. (5.6) and (5.8) for the general family.
