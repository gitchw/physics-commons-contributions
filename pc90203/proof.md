# Exact two-particle coupling on a supercritical interval in three dimensions

## 1. Result and relation to prior work

For Physics Commons [PC-90203](https://openrsi.foundation/openrsi-physics/commons/p/PC-090203/), use the unitary Fourier transform with phase $e^{-iP\cdot X}$, complex scalar antisymmetric states on $(\mathbb R^3)^N$, and
$$
 b=3+a=2s,\qquad K_N=\int\sum_i |p_i|^b|\widehat\Psi(P)|^2\,dP,\qquad
 V_N=\int\sum_{i<j}|x_i-x_j|^{-b}|\Psi(X)|^2\,dX.
$$
Write $\kappa_N(a)=\inf_{\Psi\ne0} K_N/V_N$ in the antisymmetric $H^s$ space and $A(a)=\lim_{N\to\infty}\kappa_N(a)$. For $N\ge3$ let $\tau_i$ be the **second** smallest of the distances from $x_i$ to the other particles, and set
$$
 S=\int\sum_i \tau_i^{-b}|\Psi(X)|^2\,dX.
$$

**Theorem.** If $0<\delta=(2-a)/2\le10^{-30}$, then for every $N\ge2$
$$
 \boxed{\displaystyle
 \kappa_N(a)=A(a)=P(a)=2^{4+a}
 \left(\frac{\Gamma(2+a/4)}{\Gamma(1/2-a/4)}\right)^2.}
$$
For $N\ge3$ and all antisymmetric $\Psi\in H^s$ one has the stronger estimate
$$
 K_N-P(a)V_N\ \ge\ 10^{-18}S. \tag{1}
$$
Thus no nonzero state at $N\ge3$ attains the infimum there. The interval is a sufficient range. Its size reflects coarse estimates. The theorem leaves the coupling elsewhere, including $a=1$, open.

[Visconti, Theorem 1, (8) and remark (b)](https://arxiv.org/pdf/2612.15229) gives existence and positivity and poses the supercritical question. We use the regional seminorm viewpoint of his (11). The [Zhang–Cui proposal #2135](https://github.com/OpenRSI-Foundation/physics-commons/issues/2135) supplies the [sharp pair benchmark and dimension shift](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/2d062fcf14f4bd8f4bfb275e2d5ace35b162e4d3/hardy/pair.md) and proves strict improvement on the gas. [Qian, PCR-2341](https://openrsi.foundation/openrsi-physics/commons/r/PCR-2341/), [proof, Sections 3–4 and 7](https://github.com/QingyunQian/OpenProblemHunter/blob/6740ddd061bcc11817b80df98be307d56e3010cf/problems/PC-090203-supercritical-fermion-hardy/proof.md), studies both endpoint limits, including $A/P\to1$ at the upper endpoint, and asks about equality on an interval. The same work reports $A<P$ through $0.748615$ using pairing trials.

We take from Qian the separation of isolated pairs from second-neighbour costs and the bounded-overlap packing idea. Two stronger estimates are needed. Section 3 keeps the **exact** one-coordinate coefficient $P(a)/2$ on a ball, with an additive error vanishing at the endpoint. Sections 4–5 pay for the second neighbours from just the kinetic differences left **outside the squares of those balls**. This avoids reusing kinetic energy. No endpoint limit, numerical certificate or uniform-in-exponent estimate from PCR-2341 is assumed.

We first work with smooth compactly supported states. Write
$$
 s=2+\sigma,\qquad \sigma=1/2-\delta,\qquad
 H=P(a)/2,\qquad B=B(0,1).
$$
Throughout, $1/4\le\sigma<1/2$. With $D^2$ the full Hessian and the Frobenius norm, put
$$
 E_D(u)=c\iint_{D\times D}\frac{|D^2u(x)-D^2u(y)|^2}{|x-y|^{3+2\sigma}}\,dx\,dy,\qquad
 c^{-1}=2\int_{\mathbb R^3}\frac{1-\cos z_1}{|z|^{3+2\sigma}}\,dz .
$$
Plancherel gives $E_{\mathbb R^3}(u)=\int |p|^b|\widehat u|^2$. We use $1/150\le c\le10$, obtained by splitting at one, using $\min(|z|^2/2,2)$ above and $z_1^2/4$ below on the unit ball. In particular $c^{-1}\le 8\pi(1/2+4)<150$.

## 2. A regional fractional estimate for two angular degrees

Denote by $J_D(f)$ the same double integral with $f$ in place of $D^2u$, including $c$. For a smooth scalar function on the closed ball in spherical harmonic degree $l=1$ or $3$ we prove
$$
 J_B(f)\ \ge\ h_l\int_B W(\log |x|)|x|^{-2\sigma}|f(x)|^2\,dx, \tag{2}
$$
where
$$
 h_l=2^{2\sigma}\left(\frac{\Gamma((3+2l+2\sigma)/4)}
 {\Gamma((3+2l-2\sigma)/4)}\right)^2,\qquad
 W(t)=\max(10^{-11},1-10^{31}e^{t/2}),\quad t\le0 .
$$
We use $10^{-3}\le h_l\le10^4$. Indeed the gamma arguments lie in $[1,3]$, where integration on $[1,2]$ gives $\Gamma>1/10$ and $t^{x-1}\le1+t^2$ gives $\Gamma\le3$. For $l=1$ both arguments are in $[1,3/2]$, where $\Gamma\le1$ by log convexity between 1 and 2 and $\Gamma\ge(2/3+1)/e>1/2$ by splitting its integral at one. Thus $h_1\le8$.

### 2.1. Angular reduction and normalization

Let $P_l$ denote the Legendre polynomial with $P_l(1)=1$. For $r=|x|>0$, set
$$
 A_l v(r)=2c\,\mathrm{pv}\int_B
 \frac{v(r)-P_l(\hat x\cdot\hat y)v(|y|)}{|x-y|^{3+2\sigma}}\,dy.
$$
For a positive radial $\psi$ as below, the ground-state inequality is
$$
 J_B(f)\ \ge\ \int_B\frac{A_l\psi}{\psi}|f|^2 . \tag{3}
$$
Here and below $\hat x=x/|x|$ for a direction. To see (3), replace the kernel by $(|x-y|^2+\varepsilon^2)^{-(3+2\sigma)/2}$. At fixed radii the angular integral operator acts on degree $l$ by the eigenvalue $2\pi\int_{-1}^1 P_l(u)(r^2+\rho^2+\varepsilon^2-2r\rho u)^{-(3+2\sigma)/2}du$. This follows by rotating a zonal harmonic and integrating about its axis. The eigenvalue is nonnegative by Rodrigues' formula and $l$ integrations by parts, since the $l$th derivative of the kernel in $u$ is nonnegative. For each radial coefficient $F$ bound its cross term by
$$
 2\operatorname{Re}\overline{F(r)}F(\rho)
 \le |F(r)|^2\psi(\rho)/\psi(r)+|F(\rho)|^2\psi(r)/\psi(\rho).
$$
This proves the regularized inequality. The limiting justification is given below. This is the quadratic ground-state substitution, cf. [Frank–Seiringer, Section 2](https://arxiv.org/pdf/0803.0503).

Put $\alpha=3/2-\sigma$. The whole-space version of $A_l$ satisfies
$$
 A_l^{\mathbb R^3}(r^{-\alpha})=h_l r^{-\alpha-2\sigma}. \tag{4}
$$
Indeed the Fourier transform of $r^{-\lambda}Y_l(\hat x)$ is
$$
 (-i)^l 2^{3/2-\lambda}
 \frac{\Gamma((3+l-\lambda)/2)}{\Gamma((l+\lambda)/2)}
 |p|^{\lambda-3}Y_l(\hat p),\qquad 0<\lambda<3 .
$$
For a derivation write the function as the solid harmonic $r^lY_l$ times the Gaussian integral for $r^{-\lambda-l}$ with weight $t^{(\lambda+l)/2-1}/\Gamma((\lambda+l)/2)$. Transforming the product with $e^{-t|x|^2}$ gives $(2t)^{-3/2}(-i/(2t))^l |p|^lY_l(\hat p)e^{-|p|^2/(4t)}$, since all trace terms vanish by harmonicity. Integrate in $t$ by substitution. Both integrals are justified against Schwartz tests by the locally integrable power bounds. The multiplier $|p|^{2\sigma}$ gives (4) by taking the ratio at $\lambda=\alpha,\alpha+2\sigma$. Equivalently, the singular integral with coefficient $2c$ has this multiplier by symmetrizing differences. The identity extends to these powers by testing away from zero, with local second differences integrable and the tails absolutely convergent. For detail, one can truncate the difference kernel to $\epsilon<|z|<R$, whose multiplier is bounded by $|p|^{2\sigma}$ and tends to it, and pass to the limit on both sides.

### 2.2. Boundary control without a loss in the leading coefficient

Use $M=10^{30}$, $z(r)=r^{-\alpha}\chi(r)$ and $\psi=M+z$. Take $\chi=1$ up to $1/4$, zero from $1/2$ onwards and $1-3v^2+2v^3$ for $v=4r-1$ between these radii. This is $C^{1,1}$. The following bounds suffice.
$$
 \begin{aligned}
 A_l1&\ge10^{-5} r^{-2\sigma} &&(0<r<1),\\
 A_l z&\ge h_l r^{-2\sigma}z-10^4 z &&(0<r<1/4),\\
 A_l z&\ge-10^{10} &&(1/4\le r<1).
 \end{aligned} \tag{5}
$$
For the first, use $r/2<|y|<r$ in the opposite hemisphere, of volume greater than $r^3$, where $1-P_l\ge1/2$ and $|x-y|\le2r$. The rest contributes nonnegatively. For the second use (4). Cutting the radial power down at other radii only improves the bound by angular positivity. Removing the exterior diagonal contribution costs at most $2cz\int_{|h|\ge3/4}|h|^{-3-2\sigma}dh\le10^4z$.

For the third, at $1/4\le r\le3/4$ use $|h|=|y-x|<1/8$ for the local part. On radii at least $1/8$ the cutoff formula gives $|z|\le64$, $|z'|\le2000$, $|z''|\le10^5$ a.e. The linear term in $z(|x+h|)-z(r)$ integrates to zero. The remaining numerator, including the angular correction, is bounded by $10^6|h|^2$, using $|P_l'|\le6$ and $1-\hat x\cdot\hat y\le2|h|^2/r^2$. For the rest use $8^4$ for the kernel, $z(r)\le16$ and $\int_B z\le10$. At $r>3/4$ the support of $z$ is at distance at least $1/4$. These estimates give the stated bound. They apply also to the regularized kernels for this third estimate. Near zero, splitting at $|h|=r/2$ gives $|A_{l,\varepsilon}z|\le C r^{-\alpha-2\sigma}$ by Taylor cancellation inside and scaling outside. The same split gives $|A_{l,\varepsilon}1|\le C r^{-2\sigma}$, also up to the boundary by the quadratic angular correction alone. Thus the regularized quotient is dominated by $C r^{-2\sigma}$, sufficient for bounded smooth data in (3).

For $r<1/4$, dividing (5) by $\psi h_l r^{-2\sigma}$ yields a lower bound
$$
 1-Mr^\alpha-10^7r^{2\sigma}\ge1-10^{31}r^{1/2}.
$$
There is also a uniform positive floor. If $z\ge M$, then $r^{2\sigma}\le M^{-2/5}=10^{-12}$, so the quotient is at least $(1-10^{-5})/2$. If $z\le M$ inside $1/4$, then $zr^{2\sigma}\le M^{3/5}$. The quotient is at least $(10^{-5}M-10^4 M^{3/5})/(2M\,10^4)>10^{-11}$. For $r\ge1/4$ use $(10^{-5}M-10^{10})/(2M\,10^4)>10^{-11}$. This proves (2).

## 3. Point inequality with the sharp coefficient

We prove for smooth $u$ on $\overline B$ with $u(0)=0$ that
$$
 E_B(u)\ \ge\ H\int_B |x|^{-b}|u(x)|^2\,dx-10^4\delta\int_B |u|^2 . \tag{6}
$$
The zero at the centre is the only symmetry input here. We will apply (6) on one-particle slices, which need not be odd.

All rotationally invariant quadratic forms used to split $u$ are orthogonal between different angular degrees. Indeed their polarized versions intertwine rotations, and the spherical Laplacian, the sum of squares of the rotation generators, has distinct eigenvalues on different degrees. Within a degree, different orthonormal harmonics have identical radial forms and zero cross terms by rotational irreducibility. One may first take finite harmonic sums. Smooth angular projections converge in every fixed smooth norm on the closed ball by repeated integration by parts in the rotation variables (the rotation group acts smoothly on the data). In particular they preserve the zero at the centre and convergence of the weighted integrals for $b<5$.

### 3.1. Degree one

Take $u=x_1 h(t)$, $t=\log r$, with primes on $h$ denoting $t$ derivatives. Normalize angular integrals temporarily by dividing by $\int_{S^2}\omega_1^2\,d\omega=4\pi/3$. Define
$$
 T_{ij}=\delta_{i1}\omega_j+\delta_{j1}\omega_i+\delta_{ij}\omega_1,\qquad
 U_{ij}=\omega_i\omega_j\omega_1 .
$$
Here $\delta_{ij}$ is the Kronecker delta. Then $rD^2u=T h'+U(h''-2h')$. The degree-one projection of $U$ is $T/5$, by the fourth moments on $S^2$, and the remainder is degree three. In our angular normalization $\|T\|^2=15$, $\|U\|^2=1$, $\|U-T/5\|^2=2/5$. Thus (2) on Hessian components gives
$$
 E_B(u)\ \ge\ \int_{-\infty}^0 W e^{2\delta t}
 \left(\frac{3}{5} h_1 |h''+3h'|^2+\frac{2}{5} h_3 |h''-2h'|^2\right)dt. \tag{7}
$$
Set $p=e^{\delta t}h'$, $m=h_1(3-\delta)^2$. In $h_1$ the gamma arguments are $(3-\delta)/2$ and $1+\delta/2$. Passing to $h_3$ increases both by one. Passing from $h_1$ to $H$ increases the upper argument by one, decreases the lower one by one, and multiplies the power of two by 16. Gamma recurrence gives
$$
 \frac{h_3}{h_1}=\left(\frac{3-\delta}{2+\delta}\right)^2,\qquad H=m\delta^2,\qquad m\le72 .
$$
After changing to $p$, the coefficient of $|p|^2$ is $m$ and the coefficient of $(|p|^2)'$ is
$$
 \frac{3}{5} h_1(3-\delta)-\frac{2}{5} h_3(2+\delta)
 =h_1\frac{(3-\delta)\delta}{2+\delta}\ge0 .
$$
Its integrated contribution is nonnegative since $W$ decreases and $p(-\infty)=0$. Discarding also the nonnegative $|p'|^2$ term gives $E_B(u)\ge m\int W|p|^2$.

Put $v=e^{\delta t}h$. Then $\int |x|^{-b}|u|^2=\int |v|^2$ and $\int |u|^2=\int e^{bt}|v|^2$ in the same normalization. Smoothness gives bounded $h,h'$ at $-\infty$, hence vanishing boundary values for $v,p$ there. Since $p=v'-\delta v$, integration by parts gives
$$
 \int W|p|^2-\delta^2\int |v|^2
 =\int W|v'|^2-\delta\int |v|^2\,d\mu,\qquad
 d\mu=W(0)d\mathsf{Dirac}_0+(-W'+\delta(1-W))dt .
$$
One has $\int(1+|t|)d\mu\le10^5$. Indeed on $[-200,0]$ use $|W'|\le1/2$ and $1-W\le1$, and to the left integrate $2\cdot10^{31}e^{t/2}$ with the same weight. Averaging the fundamental theorem of calculus over $[-1/5,0]$ and using $e^{bt}\ge e^{-1}$ there gives
$$
 |v(t)|^2\le 10e\int e^{bt}|v|^2+2(1+|t|)\int |v'|^2.
$$
For the mass term only $\int d\mu\le 1+201\delta\le2$ is needed, since $\int -W'=1-W(0)$ and $\int(1-W)\le201$. The derivative cost $2\cdot10^5\delta$ is absorbed by the floor $10^{-11}$. The remaining mass coefficient after multiplication by $m$ is at most $72\cdot20e\,\delta<10^4\delta$. Restoring angular measure changes both sides by the same factor.

### 3.2. All remaining degrees

Here we give crude estimates to keep constants independent of $\delta$. For any scalar $f$,
$$
 \int_B r^{-2\sigma}|f|^2\le 10^6\left(J_B(f)+\int_B|f|^2\right). \tag{8}
$$
For $r<1/8$ average $|f(x)|^2\le2|f(x)-f(y)|^2+2|f(y)|^2$ over $4r<|y|<8r$. Since $|x-y|\le9r$ the first cost is at most $2\cdot9^4 J_B(f)/(c\,|B|(8^3-4^3))$. After exchanging integrals the second is bounded by the left side times $6\int_4^8 t^{2\sigma}dt/t\,/(8^3-4^3)\le24/448$. Outside $1/8$ use $r^{-2\sigma}\le8$.

Also $\int_B |D^2u|^2\le10^6(E_B(u)+\|u\|_2^2)$. In fact average each Hessian entry against $\eta=105(1-r^2)^2/(32\pi)$ on $B$, of integral one. The squared difference from its average integrates to at most $2\cdot16 J_B(f)/c$ by Jensen and $\eta\le2$. For the average itself integrate by parts twice, since $\eta$ and its first derivatives vanish at the boundary. Use $|\partial_{ij}\eta|\le24$, $|B|<5$ and sum over nine entries, including a factor two for splitting off the average.

In degree zero write $u=g(r)$, $g(0)=0$. Integration by parts and Cauchy–Schwarz yield
$$
 \int_0^1 r^{-2-2\sigma}|g|^2 dr\le
 \frac{4}{(1+2\sigma)^2}\int_0^1 r^{-2\sigma}|g'|^2 dr ,
$$
with favourable outer boundary term. The two tangential Hessian entries are $g'/r$. For degree $l\ge2$ the trace-free tangential Hessian is $r^{-2}$ times the trace-free spherical Hessian. On the unit sphere its squared angular norm before the $r^{-2}$ factor equals $\lambda(\lambda-2)/2$ times the squared norm of the function, $\lambda=l(l+1)$. Indeed integrating the Hessian square by parts gives the Laplacian square minus the gradient square by the unit Ricci curvature, and taking out the trace removes half the Laplacian square. Thus on the complement of degree one,
$$
 \int_B r^{-b}|u|^2 \le 4\int_B r^{-2\sigma}|D^2u|^2
 \le10^{14}(E_B(u)+\|u\|_2^2).
$$
Since $H\le10^5\delta^2$, this implies (6) on that complement, completing the proof.

On a ball of radius $R$ about a zero of $u$, (6) holds with the inverse power measured from the centre and error coefficient $10^4\delta R^{-b}$ by dilation.

## 4. Which kinetic differences are available?

Let $N\ge3$. For each $i$, fix the spectator configuration $X_{\ne i}$ off the null set of coincidences. Define
$$
 D_{ij}=\min_{k\ne i,j}|x_j-x_k|,\qquad
 R_{ij}=D_{ij}/32,\qquad B_{ij}=B(x_j,R_{ij}),\quad j\ne i .
$$
These balls are disjoint for fixed $i$. In the kinetic integral for particle $i$ put aside all squares $B_{ij}\times B_{ij}$ for (6). Denote by $L$ the sum over $i$, integrated over spectators, of the remaining kinetic integrals. More explicitly, with $u_i(x)=\Psi(X_{\ne i},x)$ meaning insertion in slot $i$,
$$
 L=\sum_i\int dX_{\ne i}\ c\iint_{(x,y)\notin\bigcup_{j\ne i}B_{ij}^2}
 \frac{|D^2u_i(x)-D^2u_i(y)|^2}{|x-y|^{3+2\sigma}}\,dx\,dy .
$$
We will prove
$$
 S\le10^{17}L. \tag{9}
$$
The following observation matters when $L$ is used below. If a ball $D$ of radius $R$ contains at least two spectators, then **all** differences $x,y\in D$ with $|x-y|>R/4$ are available in $L$. Indeed if $B_{ij}$ meets $D$, one spectator in $D$ differs from $j$, so $D_{ij}\le2R+D_{ij}/32$. Thus $\operatorname{diam} B_{ij}\le4R/31<R/4$.

### 4.1. Approximating by quadratics from the available differences

Let $\Pi$ be orthogonal projection in $L^2(D)$ onto polynomials of total degree at most two and $Q=1-\Pi$. We claim
$$
 \|Qu\|_2^2\le 256 R\ I_D(u),\qquad
 I_D(u)=\iint_{\substack{x,y\in D\\ |x-y|>R/4}}
 |D^2u(x)-D^2u(y)|^2\,dx\,dy. \tag{10}
$$
The mean-subtracted Poincaré inequality on $D$ holds with squared constant $16R^2$. Write variance as a double integral divided by $2|D|$ and integrate the gradient on segments, with the factor $(2R)^2$ from their lengths. For each interpolation parameter change the variable with coefficient at least $1/2$, at cost at most eight. Subtract a quadratic chosen successively to give zero mean Hessian, gradient and value for the residual. Applying Poincaré twice bounds its norm squared by $256R^4$ times the integrated Hessian variance. The unrestricted double integral of Hessian differences squared is at most eight times $I_D$. Indeed average through a third point at distance more than $R/4$ from both arguments, available on at least half the volume, and split the square with factor two. Hence the right-hand coefficient is at most $256R^4\cdot8/(2|D|)<256R$.

### 4.2. Antisymmetry and the probability of close triples

For $m\ge3$ particles inside $D$ let $w\in L^2_{\mathrm{as}}(D^m)$ and let $T_D$ count particles with at least two **other** particles in $D$ at distance less than $R/q$, where $q=50$. No normalization is required. We have
$$
 \int_{D^m} T_D |w|^2
 \le 22\sum_{i=1}^m\|Q_i w\|^2+
 5\cdot10^6 q^{-10} m\|w\|^2 . \tag{11}
$$
For $m\ge11$ the first term alone suffices. The space of quadratics has dimension ten, so $\sum_i\|\Pi_i w\|^2\le10\|w\|^2$ by expanding in wedges of an orthonormal basis starting with these ten modes. Thus $\sum_i\|Q_i w\|^2\ge(m-10)\|w\|^2$ and $T_D\le m$.

For $3\le m\le10$, project all slots to obtain $w_0=\prod_i\Pi_i w$. This remains antisymmetric and $\|w-w_0\|^2\le\sum_i\|Q_i w\|^2$ by commutation. For a quadratic $f$ one has
$$
 |f(y)-f(x)|\le16\frac{|y-x|}{R}|D|^{-1/2}\|f\|_{L^2(D)}. \tag{12}
$$
To check this, use normalized volume on the unit ball and write the polynomial as $c_0+v\cdot x+x^\top A x$ with symmetric $A$. The linear variance is $|v|^2/5$, and the quadratic variance is $2\|A\|_F^2/35-2|\operatorname{tr}A|^2/175\ge4\|A\|_F^2/175$, by the second and fourth ball moments. The derivative bound follows from $\sqrt5+\sqrt{175}<16$.

Fix a counted slot at $x$ and two other slots at $y,z$. On the polynomial subspace in these two variables, evaluation at $y,z$ on $w_0$ equals the tensor product of the differences of evaluations at $y,x$ and at $z,x$. All subtracted values vanish by antisymmetry. By (12) the squared operator norm on the two slots for $|y-x|,|z-x|<R/q$ is at most $16^4 q^{-4}|D|^{-2}$. Integrating these two positions gives a further factor $|D|^2 q^{-6}$. Integrate the fixed variables and sum over the $m$ counted slots and at most $\binom{9}{2}=36$ choices of the two neighbours. Splitting $|w|^2\le2|w_0|^2+2|w-w_0|^2$ gives (11) since $72\cdot16^4<5\cdot10^6$.

## 5. Averaging over centres and scales

Write $T(r)=\int\sum_i{\mathbf{1}}_{\tau_i<r}|\Psi|^2$. For $D=B(u,R)$ apply (11) on each sector defined by which labels lie in $D$, fixing the exterior positions. On sectors with fewer than three inside, the count is zero and we use no kinetic differences. Integrate and sum, then average centres with $du/|D|$.

* Each particle with $\tau_i<R/q$ is counted for every centre within $(1-1/q)R$ of that particle. Since $(49/50)^3>4/5$, this gives at least $4T(R/q)/5$ on the left.
* The average integral of $m{\mathbf{1}}_{m\ge3}|\Psi|^2$ is at most $T(2R)$, since each particle in such a ball has two neighbours at distance less than $2R$ and its possible centres have volume $|D|$.
* For the first term on the right apply (10). At fixed $i$ the spectators determine the sector whenever the moving slot lies in $D$. There are at least two spectators inside, so Section 4 permits all the long differences in (10). The centres containing both $x,y$ have volume at most $|D|$ and require $|x-y|/2\le R<4|x-y|$.

Let $d\Lambda$ denote the positive measure in $L$ **without** the factor $c|x-y|^{-3-2\sigma}$, including the sum over slots and spectator integrations. We obtain
$$
 \frac{4}{5} T(R/q)\le 22\cdot256 R\int {\mathbf{1}}_{|x-y|/2\le R<4|x-y|}\,d\Lambda
 +5\cdot10^6 q^{-10}T(2R).
$$
Multiply by $b q^b R^{-b}dR/R$ and integrate over all positive radii. We have $b\int T(r)r^{-b}dr/r=S$, finite on the smooth compact core because two relative coordinates have dimension six and $b<6$. For $d=|x-y|$, direct integration gives
$$
 \int_{d/2}^{4d} R^{1-b}\,\frac{dR}{R}
 =\frac{2^{b-1}-4^{1-b}}{b-1}d^{1-b}\le 5d^{1-b},\qquad 1-b=-3-2\sigma .
$$
It follows that
$$
 S\le \frac{5}{4}\cdot22\cdot256\, b q^b\cdot5 c^{-1} L
 +\frac{5}{4}\cdot5\cdot10^6\,2^b q^{b-10} S .
$$
The last coefficient is at most $0.64$, since $2^b q^{b-10}$ increases with $b$. The coefficient of $L$ divided by $1-0.64$ is less than $10^{17}$ by $q=50$, $b\le5$, $c^{-1}\le150$. This proves (9).

## 6. Assembly, sharpness and domain

The identity $K_N=L+\sum_i\int dX_{\ne i}\sum_{j\ne i}E_{B_{ij}}(u_i)$ holds by disjointness and Plancherel. Since $u_i(x_j)=0$, (6) applies in each ball. On $x_i\in B_{ij}$ we have $\tau_i\le33R_{ij}$ by taking the nearest spectator to $x_j$ other than $j$. At most one such ball is active for each $i$. Thus
$$
 K_N\ge L+H\int\sum_{i\ne j}
 {\mathbf{1}}_{x_i\in B_{ij}}|x_i-x_j|^{-b}|\Psi|^2
 -10^4\delta\,33^5 S. \tag{13}
$$

For omitted ordered terms let $d=|x_i-x_j|$. If $x_i\notin B_{ij}$ then $\tau_i\le d+D_{ij}\le33d$. Charge the term to the endpoint with smaller second-neighbour distance $\tau$ (break ties by label). At that endpoint group the other ends in shells $2^n\tau/33\le d<2^{n+1}\tau/33$ for $n\ge0$. Balls of radius $\tau/4$ about these other ends have multiplicity at most two, since three covering a point would put two neighbours of one centre within $\tau/2$, contradicting its second-neighbour distance at least $\tau$. The number of ends in the shell is therefore at most
$$
 2(1+8\cdot 2^n/33)^3\le16\cdot2^{3n}.
$$
Allowing both orientations gives a total at most $32\cdot33^5\sum_{n\ge0}2^{(3-b)n}\tau^{-b}\le10^{10}\tau^{-b}$ per charged endpoint, since $b\ge9/2$. Hence the omitted sum integrated against $|\Psi|^2$ is at most $10^{10}S$.

The full ordered potential with coefficient $H$ is $2H V_N=P(a)V_N$. Using (9) and (13),
$$
 K_N-P(a)V_N\ge
 \left(10^{-17}-10^4\,33^5\delta-10^{15}\delta^2\right) S
 \ge 10^{-18}S.
$$
This proves (1) on the core. Smooth compactly supported functions are dense in $H^s$, with antisymmetry preserved by projection. Apply Fatou to the two nonnegative weighted terms along an a.e. convergent subsequence, using convergence of the kinetic form. No uniform smoothness in $N$ is needed.

For completeness, the pair upper bound used here can be obtained by the [proposal's argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/2d062fcf14f4bd8f4bfb275e2d5ace35b162e4d3/hardy/pair.md). We detail the normalization. In dimension $d>2s$, convolution with $k_t(x)=c_t|x|^{t-d}$, $c_t=\Gamma((d-t)/2)/(2^t\pi^{d/2}\Gamma(t/2))$, has multiplier $|p|^{-t}$ for $0<t<d$, by integrating the heat kernel against $u^{t/2-1}du/\Gamma(t/2)$. Thus $k_t*k_r=k_{t+r}$ for $t+r<d$, also directly by the heat semigroup. The integral operator $T f=|x|^{-s}(k_s*f)$ and its adjoint both map $w=|x|^{-d/2}$ to
$$
 C_d w,\qquad C_d=2^{-s}\Gamma((d-2s)/4)/\Gamma((d+2s)/4).
$$
Schur's test gives norm at most $C_d$. It is sharp on radial data. Truncate $w$ to $e^{-n}<|x|<e^n$. On the annulus with $m$ removed at each end in log radius, the output divided by $w$ is bounded below by the integral for $Tw/w$ restricted to $e^{-m}<|y|/|x|<e^m$. This lower bound tends to $C_d$ with $m$ by scaling and monotone convergence, while the inner annulus carries fraction $1-m/n$ of the squared input norm. Take $n$ then $m$ to infinity. Convolution of the truncated data with $k_s$ belongs to $H^s$ since the Fourier data are bounded near zero and $2s<d$. For the lower inequality one can start with Fourier transforms supported away from zero and pass by density and Fatou.

In relative position $x_1-x_2$ only odd degrees $l$ occur. The map from radial dimension $d=3+2l$ to degree $l$ multiplies by $r^lY_l$, with constant harmonics and $Y_l$ normalized on their spheres. It preserves radial potential integrals and intertwines the Laplacians by differentiation. For $d\ge5$ smooth radial data supported off zero are an operator core by cutting off a smooth compact core at radius $\epsilon$ with second derivative error $O(\epsilon^{d/2-2})$ in norm. Thus the correspondence holds for fractional powers by self-adjointness. The smallest $C_d^{-2}$ is at $d=5$ by log convexity of gamma, and equals $H$. With total and relative momenta $p,q$, convexity gives $|p/2+q|^b+|p/2-q|^b\ge2|q|^b$. The reverse bound in the infimum follows by taking a relative near-extremizer of degree one and scaling a normalized Schwartz centre-of-mass factor to concentrate its momentum at zero, by dominated convergence. This gives $\kappa_2=2H$.

Finally one may take a compact smooth antisymmetric two-body trial arbitrarily close to this quotient. The pair inequality controls the weighted approximation error. For any fixed $N>2$, wedge it with $N-2$ normalized smooth one-body packets of mutually disjoint supports disjoint from the pair's support in each slot. Dilate and translate these packets so their total kinetic cost tends to zero. In the normalized antisymmetrization the one-body kinetic expectations add, even for the nonlocal symbol. Distinct assignments of the packet supports differ in at least two slots, leaving a disjoint spectator in each cross term. All other potential terms are nonnegative and the original pair contribution survives. This gives $\kappa_N\le P(a)$ and completes the proof.
