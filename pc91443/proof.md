# Finite beam tests and the critical variation exponent

## 1. Question and results

In [PC-91443](https://github.com/OpenRSI-Foundation/physics-commons/issues/14208), the force increments form a probability measure $\mu$ on $[0,T]$. The beam is undamped and simply supported, of length $\pi$ and unit stiffness and mass density. The irrational relative force position gives nonzero coupling $b_n=\sqrt{2/\pi}\sin(nx_0)$ to every sine mode. Superposing the unit step responses gives the residual displacement relative to the new equilibrium and the velocity at $T$ as

$$
-\frac{b_n}{n^4}\int\cos(n^2(T-t))\,d\mu(t),\qquad
 \frac{b_n}{n^2}\int\sin(n^2(T-t))\,d\mu(t).
$$

The residual modal energy is $b_n^2|\widehat\mu(n^2)|^2/(2n^4)$, where $\widehat\mu(v)=\int e^{ivt}\,d\mu(t)$. Thus the exact requirement is

$$
\widehat\mu(n^2)=0\qquad(n=1,2,\ldots).
\tag{1}
$$

Let $T_*$ be the minimum duration for (1). A finite test requires only $1\le n\le J$. We prove a necessary condition for the finite tests of Zhang and Cui and use it to get a new exclusion at equality in a regularity exponent. The unrestricted singularity question remains open.

### Theorem A. A uniform series for finite tests

Fix $0<\beta\le1$. Let $V_\ell=4^\ell$, $s_\ell=1/V_\ell$ and

$$
e_T(\mu,w)=\min\{\mu([0,w]),\,\mu([T-w,T])\}.
$$

At level $\ell\ge2$ allow **all** triples $(J,h,\mu)$ satisfying

- $0\le h\le4s_\ell$, $T=T_*+h$, and $\mu$ is a probability on $[0,T]$.
- $J$ is an integer with $J\ge4\sqrt{\ell V_\ell}$, and the first $J$ equations of (1) hold.
- There exists $0\le\nu\le\mu$ with $\nu\le dt$ and $\nu([0,T])\ge\beta$, where $dt$ is ordinary time measure.

Define $m_\ell$ as the infimum of $e_T(\mu,s_\ell+h)$ over the triples, using $1$ for an empty family. Then for some $\ell_0$ the numbers $m_\ell$ are positive for all $\ell\ge\ell_0$, and

$$
\boxed{\displaystyle \sum_{\ell\ge\ell_0}
 \frac{2^{-\ell}}{\ell\,m_\ell^4}<\infty.}
\tag{2}
$$

Each level permits an independent choice of measure, duration, mode count and submeasure. The infimum need not be attained. The domination assumption is the one used in the original finite tests. For arbitrary densities, a lower bound on total absolutely continuous mass alone gives no uniform lower bound on $\int\min(f,1)\,dt$. For example $f=j\mathbf{1}_{[0,1/j]}$ has mass one and clipped mass $1/j$. This example concerns domination alone.

In particular, (2) holds if the cutoff is replaced by $J\ge1/(4s_\ell)$ or by $J\ge c s_\ell^{-1/2-\delta}$ for any fixed $c,\delta>0$, with the starting level adjusted. Section 3 gives the exact grouping for the original test intervals.

### Theorem B. Trimmed variation on a moving range of scales

Fix a finite set $S\subset[0,T_*]$ containing $0,T_*$. Write $d(t)=\operatorname{dist}(t,S)$. For $r>0$ put

$$
W_\mu(r)=\operatorname{Var}_{\mathbb R}\!\left(\frac{d(\mu|_{\{d>r\}})}{dt}\right),
$$

using the density extended by zero, with variation the total mass of its distributional derivative in absolute value. Use $+\infty$ if there is no such BV density. The sites are fixed even when $h>0$.

There exists $\rho>0$ depending only on $S$ such that, for $r_k=\rho\,2^{-k}$ and every fixed $0<\gamma<7/8$,

$$
\boxed{\displaystyle
\inf_{(J,h,\mu)\text{ at level }L}
\frac1L\sum_{k=\lceil\gamma L\rceil}^{L}
 r_k^{7/4}W_\mu(r_k)\longrightarrow+\infty .}
\tag{3}
$$

The infimum here is $+\infty$ for an empty family. The conclusion uses only this moving range. When the family is nonempty this bounds the normalized sum for every candidate, with the same threshold level for a given lower bound. In fact it holds with the variation terms replaced by averages of trimmed square moments defined in (10) below, which also apply to singular measures.

For an exact optimizer with any nonzero absolutely continuous part there can be no bound

$$
 W_\mu(r)=O\!\left(r^{-7/4}(\log\log(1/r))^{1/4}\right)
 \quad(r\downarrow0).
\tag{4}
$$

Section 5 rules out (4) using the full series. In particular the critical exponent $7/4$ is included. A stronger conclusion concerning averages over scales is given there.

### Comparison and dependencies

- [Zhang and Cui, §§1–4 and 6](https://github.com/DelicateNorman/monotone-beam-loading/blob/730ea7e88f43fccd3221e9d324a0f1abb8f16986/proof.md) give the model, the positive separator on the optimal arc, the extension bound for durations and the finite test for a submeasure dominated by $dt$.
- [Titov, #15479](https://github.com/OpenRSI-Foundation/physics-commons/issues/15479), [pinned proof, equations (1)–(2)](https://github.com/DTitovAI/physics-commons-research/blob/2d6c5718a87447ab35e7f051619b107f3f066fde/pc-91443/proof.md), proves the series for each exact optimizer with positive absolutely continuous mass. We use his two kernel estimates as a theorem. We claim no improvement to his exact-optimizer endpoint series or weak-$L^{8/7}$ exclusion.
- [Xie, #15599](https://github.com/OpenRSI-Foundation/physics-commons/issues/15599), [pinned proof, equations (2)–(6)](https://github.com/zqxie77/physics-commons/blob/b158adf946cac70d1206707225f68ef7dfa21b24/solutions/zqxie77/PC-91443/submission/proof.md), groups rationally related sites and recovers local transforms by polynomial fits. The resulting mass exponents are strictly below $\min(1,g-b/2)$ for trimmed transform decay $O(r^{-b}|v|^{-g})$ at the squares. Xie excludes variation growth with $b<3/2$. The [official check report for #15599](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15599/) already observes that combination with Titov reaches $b<7/4$. At $g=1$, $b=7/4$, the strict inequality on the mass exponent loses the needed $1/8$.
- Our additions are the series **after** taking finite-test infima, the cutoff $4\sqrt{\ell/s_\ell}$ in the number of modes, and recovery at the critical radius by controlling a weighted maximum of the local transforms. Frequency localization then gives (3) and the exclusion in (4). We do not change either bound on the minimum duration.

## 2. Proof of Theorem A

### A common summable bound for both directions

Use the $2\pi$-periodic real $D\in L^1(dt/(2\pi))$ of Zhang and Cui, §3. Its Fourier spectrum lies in $\{\pm n^2:n\ge1\}$ and $D>0$ almost everywhere on $(0,T_*)$. Fix a nonnegative smooth probability density $K$ compactly supported in $(0,1)$ and set

$$
D_a^\pm(x)=\int K(u)D(x\pm au)\,du.
$$

By **Titov (2)**, for each of the two signs,

$$
\sum_{j\ge2}\frac{\|D_{4^{-j}}^\pm\|_\infty^4}{j\,2^j}<\infty .
\tag{5}
$$

This is an input about a single separator and fixed kernel. It does not depend on the tested loading.

Write $s=s_\ell$. Let $Z$ be the sum of $\ell$ independent uniform variables on $[0,3s/(4\ell)]$. Use the two smooth functions

$$
H_R(x)=\mathbb E D_{s/4}^+(x+Z),\qquad
H_L(x)=\mathbb E D_{s/4}^-(x-h-Z).
$$

All rightward offsets lie in $[0,s]$ and all leftward ones in $[h,h+s]$. Hence $H_R\ge0$ on $[0,T_*-s]$ and $H_L\ge0$ on $[h+s,T_*+h]$. Each leaves only its indicated endpoint strip of width $s+h$ without sign control. The translation by $h$ in $H_L$ is essential when the test interval is longer than the optimal one.

Set $B_\ell=1+\max_\pm\|D_{4^{-(\ell+1)}}^\pm\|_\infty$. Both norms are at most $B_\ell$ by averaging. Shifting the index by one in (5) gives

$$
\sum_{\ell\ge2}\frac{B_\ell^4}{\ell\,2^\ell}<\infty .
\tag{6}
$$

Indeed $2(\ell+1)/\ell$ is bounded and the two fourth powers control the fourth power of the maximum.

### The finite pairing error

Both tests have the same spectral restriction as $D$. Each uniform variable contributes a multiplier at $\pm n^2$ of absolute value at most $\min(1,8\ell/(3sn^2))$ by direct integration. The other averaging factor has modulus at most one. Absolute Fourier convergence, the two signs, and the first $J$ zeros give for either $H$

$$
\begin{aligned}
\left|\int H\,d\mu\right|
&\le 2\|D\|_1\left(\frac{8\ell}{3s}\right)^\ell
\sum_{n>J}n^{-2\ell}\\
&\le 2\|D\|_1\,\frac{J}{2\ell-1}
       \left(\frac{8\ell}{3sJ^2}\right)^\ell
\ll \ell^{-1/2}3^{-\ell}.
\end{aligned}
\tag{7}
$$

For the last inequality the expression decreases in $J$ and at $J=4\sqrt{\ell/s}$ the parenthesis is $1/6$ while $s^{-1/2}=2^\ell$. All omitted constants are independent of the triple. The extra uniform convolutions allow a cutoff of order $\sqrt{\ell/s}$. We apply (5) only to the original fixed kernel.

For comparison, using just $D_s^\pm$ with the same translation on the left also works at a power cutoff. Integrating the Fourier multiplier by parts $B\ge1$ times gives a tail $O_B(s^{-B}J^{1-2B})$. At $J\ge c s^{-1/2-\delta}$ this is $O_{B,c}(s^{(2B-1)\delta-1/2})$, which tends to zero if $(2B-1)\delta>1/2$. Equality in that last condition alone gives no decay from this estimate.

### A lower bound independent of all candidates

Choose a fixed closed interval $I\subset(0,T_*)$ omitting length less than $\beta/4$ in $[0,T_*]$. For all sufficiently large $\ell$, domination by $dt$ and $h\le4s$ imply $\nu(I)\ge\beta/2$. Fix $a>0$ such that $|\{t\in I:D(t)<a\}|<\beta/4$. This uses strict positivity almost everywhere.

Both $H$ converge to $D$ in $L^1(dt)$ uniformly for the indicated shifts, by continuity of translation in $L^1$ and offsets bounded by $5s$. For large $\ell$ both sign-controlled intervals contain $I$ and

$$
\int_I H\,d\nu\ \ge\ a\beta/4-\int_I|H-D|\,dt\ \ge\ a\beta/8.
$$

Integrate against $\mu$ on the sign-controlled interval, using $\mu\ge\nu$ and nonnegativity there. The absolute pairing error (7) is eventually below $a\beta/16$. The complementary strip must therefore carry mass at least $a\beta/(16B_\ell)$, since $|H|\le B_\ell$. Including either boundary point in the closed strip only increases this lower bound on its mass. With both tests this proves

$$
m_\ell\ge \min(1,a\beta/16)/B_\ell
$$

for every sufficiently large $\ell$, including empty families by convention. Now apply (6). This proves (2) without passing to a weak limit or interchanging an infimum with a series.

## 3. Grouping the original finite tests

Zhang and Cui take $T_J$ to be the shortest duration for the first $J$ moments and $U_J=T_J+\pi/J$. Their tail convolution gives $T_J\le T_*\le U_J$ since $\sum_{n>J}n^{-2}\le1/J$. At level $\ell$, group precisely the integers with

$$
 s_\ell\le\pi/J<4s_\ell.
\tag{8}
$$

These half-open groups partition the sufficiently large indices. Here $h=U_J-T_*\in[0,\pi/J]$, $s_\ell+h\le2\pi/J$, and $J>\pi/(4s_\ell)$, which eventually exceeds $4\sqrt{\ell/s_\ell}$. Let $u_\ell$ be the infimum of $e_{U_J}(\mu,2\pi/J)$ over all such $J$ and all candidates of the original tests with dominated mass at least $\beta$, again taking $1$ for an empty family. Then $u_\ell\ge m_\ell$ for large $\ell$ and

$$
 \sum_{\ell\ \mathrm{large}}\frac{2^{-\ell}}{\ell u_\ell^4}<\infty .
\tag{9}
$$

This controls the worst endpoint value in each group. It does not assert summability with one term per integer $J$ at that same weight. For example, for any fixed $C>0$ the levels admitting even one such candidate with minimum endpoint mass at most $C J^{-1/8}$ have finite harmonic sum. In fact $J^{-1/8}\ll 2^{-\ell/4}$ on (8), so each such level costs at least a fixed multiple of $1/\ell$ in (9).

## 4. Localization without losing the critical exponent

This section applies to a probability with the first $J$ zeros. It needs no assumption on $\nu$. Keep $S$ fixed. At $V=V_k$ write $r=r_k=\rho/\sqrt V$ and put

$$
\begin{aligned}
\mathcal N_k&=\{n\ge1: V/16\le n^2\le2V\},\\
R_{k,n}&=\int_{d(t)>r_k}e^{in^2t}\,d\mu(t),\\
A_k&=\frac{V_k^{1/8}}{\sqrt{V_k}}
       \sum_{n\in\mathcal N_k}|R_{k,n}|.
\end{aligned}
\tag{10}
$$

Use only bands with $J^2\ge2V_k$. The number of indices is comparable to $\sqrt{V_k}$. By integration by parts for a BV density extended by zero, $|R_{k,n}|\le W_\mu(r_k)/n^2$ including all jumps at the trim. Consequently

$$
 A_k\le C V_k^{-7/8} W_\mu(r_k)
      \le C_\rho\, r_k^{7/4}W_\mu(r_k).
\tag{11}
$$

The next argument keeps the trimming radius proportional to the inverse square root of the frequency. In Xie's fixed-degree Taylor approximation the bound on the remainder is of order $(\sqrt V r)^B$ at degree $B-1$. For a fixed $\rho$ that estimate does not decay in $V$. We bound the local derivative relative to the size of the transform near the frequency being estimated.

### 4.1. Stable phase samples

As in Xie, group the sites by rational differences in units of $2\pi$. Choose an integer $q\ge1$ clearing the within-group denominators and representatives $x_1,\ldots,x_p$. Choose $k$ large so the radius-$r$ site neighborhoods are disjoint. Translate each restricted measure by minus its site and sum within group $j$, obtaining a measure $\lambda_j$ on $[-r,r]$. Let $F_j(v)=\int e^{ivy}\,d\lambda_j(y)$. For $q\mid n$ in the band, the phases within each group agree. Thus (1) through mode $J$ gives

$$
 \sum_j e^{in^2x_j}F_j(n^2)=-R_{k,n}.
\tag{12}
$$

There exist an integer $H$ and a constant $C_S$ such that for every integer $m$, the matrix

$$
 M_{uj}=\exp(iq^2(m+u)^2 x_j),\qquad 0\le u<H,
$$

has $\|z\|_\infty\le C_S\|Mz\|_\infty$. Indeed the diagonal of $M^*M/H$ is one. Each off-diagonal entry is a mean of $\exp(i(\alpha u^2+\theta u+\zeta))$ over $0\le u<H$ with $\alpha/(2\pi)$ irrational. The means tend to zero uniformly in the linear and constant coefficients. To see this, replace each term by the average of $K$ consecutive shifts, at cost at most $2K/H$ in the mean. Cauchy–Schwarz bounds the squared absolute shifted mean by the mean of the squared shift averages. The diagonal contributes $1/K$. For each fixed unequal pair of shifts the geometric sum divided by $H$ tends uniformly to zero, since its ratio $\exp(2i\alpha a)$ for a nonzero integer difference $a$ is not one. Let $H$ grow, then $K$ grow. Choose one sufficiently large $H$ that every off-diagonal row sum in absolute value is at most $1/2$. Then $\|Mz\|_\infty^2\ge \|Mz\|_2^2/H\ge\|z\|_2^2/2$.

### 4.2. A weighted maximum on the real frequency line

For $v_0\in[V/8,V]$ set

$$
 w(v)=(1+r|v-v_0|)^4,\qquad
 B=\max_j\sup_{v\in\mathbb R}\frac{|F_j(v)|}{w(v)}.
$$

Each $|F_j|\le1$, so a maximum is attained if $B>0$. There is an absolute constant $C$ such that

$$
 |F'_j(v)|\le C r B w(v).
\tag{13}
$$

Indeed choose a Schwartz function $\psi$ with $\int \psi(t)e^{-ity}\,dt=1$ on $[-1,1]$, by taking the inverse transform of a smooth compactly supported cutoff. Then $\psi_r(t)=r\psi(rt)$ reproduces every $F_j$ by convolution in $v$, by Fubini and $|y|\le r$. Differentiating the kernel and using $w(v-t)\le w(v)(1+r|t|)^4$ proves (13) with $C=\int|\psi'(z)|(1+|z|)^4\,dz$.

If $B=0$ the bound (14) below is immediate. Otherwise let $z$ attain the maximum. If $z$ lies outside $[V/12,3V/2]$, then $|z-v_0|\ge V/24$, so $B\ll_\rho V^{-2}$. Otherwise set $m=\lfloor\sqrt z/q\rfloor$ and $n_u=q(m+u)$ for $0\le u<H$. For some constant $C_0$ depending only on $S$,

$$
 |n_u^2-z|\le C_0\sqrt V,\qquad n_u\in\mathcal N_k
$$

for all sufficiently large $k$. Along each intervening segment $w(v)\le (1+C_0\rho)^4 w(z)$. By (13),

$$
 |F_j(n_u^2)-F_j(z)|\le C C_0\rho(1+C_0\rho)^4 B w(z).
$$

Apply the phase matrix bound to the vector $(F_j(z))_j$ using (12) at the sample points. Since its maximum norm is $B w(z)$,

$$
 B w(z)\le C_S\max_u|R_{k,n_u}|
       +C_S p C C_0\rho(1+C_0\rho)^4 B w(z).
$$

Fix $\rho>0$ sufficiently small that the second coefficient is at most $1/2$. This choice is independent of $k,v_0,\mu,J$. Absorb the second term and use $w(n_u^2)\le(1+C_0\rho)^4 w(z)$. In both cases use $\max_j|F_j(v_0)|\le B$ to obtain

$$
 \max_j |F_j(v_0)|
 \ll_S V^{-2}+\sum_{n\in\mathcal N_k}
 \frac{|R_{k,n}|}{(1+r|n^2-v_0|)^4}.
\tag{14}
$$

Integrating a weight in $v_0$ costs at most $C/r$. By conjugation the negative band gives the same estimate. It follows that

$$
 \int_{V/8\le |v|\le V}\sum_j|F_j(v)|\,dv
 \ll_S V\left(V^{-2}+ V^{-1/8} A_k\right).
\tag{15}
$$

Only the measured square indices in the indicated band entered this argument.

### 4.3. From the bands to a mass estimate

Let $y(t)$ be $t$ minus a nearest site, breaking ties by the smaller site. Thus $|y(t)|=d(t)$. For any large $k_0\le\ell$ with $2V_\ell\le J^2$ we claim

$$
 \mu\{d(t)\le 5/V_\ell\}
 \ll_S \frac{V_{k_0}}{V_\ell}
 +\sum_{k=k_0+1}^{\ell}\frac{V_k}{V_\ell}
    \left(V_k^{-2}+V_k^{-1/8} A_k\right).
\tag{16}
$$

Choose $K_0(x)=\int b(u)e^{iux}\,du\ge0$ on the line with $K_0\ge1$ on $[-5,5]$ and $b$ smooth supported in $[-1/5,1/5]$. For instance take $b$ the self-convolution of an even smooth probability bump supported in $[-1/10,1/10]$, divided by $\cos^2(1/2)$. Its transform is a real square times that normalization. The original bump has cosine transform at least $\cos(1/2)$ for $|x|\le5$. Majorize the mass by $\int K_0(V_\ell y(t))\,d\mu(t)$.

Take a smooth $\phi$ supported in $[-1,1]$, equal to one on $[-1/2,1/2]$. Decompose the Fourier weight $b(v/V_\ell)/V_\ell$ by the partition

$$
 \phi(v/V_{k_0})+
 \sum_{k=k_0+1}^{\ell}[\phi(v/V_k)-\phi(4v/V_k)].
$$

The sum telescopes to $\phi(v/V_\ell)$, identically one on the support of the weight. The low term costs $O(V_{k_0}/V_\ell)$ by the probability normalization. Each difference is supported where $V_k/8\le |v|\le V_k$. For $d(t)\le r_k$ the Fourier integral of the measure in variable $y(t)$ is precisely $\sum_j F_j(v)$ for this band. Hence (15) bounds this part as in (16).

For $d(t)>r_k$, first integrate the smooth difference against $e^{ivy(t)}$. Changing variables $v=V_k u$ and integrating by parts four times gives a bound

$$
 C(V_k/V_\ell)(1+V_k|y(t)|)^{-4}
 \ll_\rho (V_k/V_\ell)V_k^{-2}.
$$

Derivatives in $u$ of $b(V_k u/V_\ell)$ are bounded uniformly. The remaining integration uses total mass at most one. This proves (16), allowing a different trimming radius in every band.

## 5. Proof of Theorem B

### Uniform divergence for changing candidates

Take $0<\gamma<7/8$ and choose $8\gamma/7<\theta<1$. Set $k_0=\lceil\gamma L\rceil$. A level-$L$ triple is admissible at **every** level $\lceil\theta L\rceil\le\ell\le L$, since the required mode count decreases and the allowed excess duration increases as $\ell$ decreases. It also has $J^2\ge2V_\ell$. The initial strip $[0,s_\ell+h]$ is contained in $\{d\le5/V_\ell\}$ as $0\in S$. Therefore (16) gives, with $a=4^{-7/8}<1$,

$$
 4^{\ell/8}m_\ell
 \le 4^{\ell/8}\mu\{d\le 5/V_\ell\}
 \le C_S Y_\ell,\qquad
 Y_\ell=1+\sum_{k=k_0+1}^{\ell}a^{\ell-k}A_k.
\tag{17}
$$

Indeed the scaled low term is $4^{k_0-7\ell/8}$, bounded by the choice of $\theta$, and the scaled $V_k^{-2}$ errors sum to a bounded quantity. All estimates apply for sufficiently large $L$ independent of the triple.

Let $I_L=[\lceil\theta L\rceil,L]\cap\mathbb Z$. By (2) and (17),

$$
 \frac1L\sum_{\ell\in I_L}Y_\ell^{-4}
 \le C_S^4\sum_{\ell\ge\lceil\theta L\rceil}
 \frac{2^{-\ell}}{\ell m_\ell^4}\longrightarrow0.
\tag{18}
$$

The right side is independent of the triple. Since $|I_L|\asymp_\theta L$, Jensen's inequality for $x^{-4}$ forces the mean of $Y_\ell$ on $I_L$ to tend uniformly to infinity. Yet

$$
 \sum_{\ell\in I_L}Y_\ell\le |I_L|
        +(1-a)^{-1}\sum_{k=k_0+1}^{L}A_k.
$$

This proves (3) with $A_k$ in place of $r_k^{7/4}W_\mu(r_k)$. Equation (11) gives (3). For example, fixing any finite cap on the average in (3) rules out a dominated mass $\beta$ for all sufficiently large levels, even if no control at all is imposed off the moving range. By (8) this applies to the original finite tests as well.

### Harmonic averages for an exact optimum

If $\mu$ attains $T_*$ with any nonzero absolutely continuous component $f\,dt$, take $\nu=\min(f,1)\,dt$ and $\beta=\nu([0,T_*])>0$. Use $h=0$ and arbitrarily many modes. With $k_0$ now fixed sufficiently large, (16) gives (17) for every large $\ell$ with the **same** $A_k$. Thus $\sum_{\ell\ \mathrm{large}}1/(\ell Y_\ell^4)<\infty$. We obtain the stronger necessary growth condition

$$
 \boxed{\displaystyle
 \frac{1}{(\log L)^{5/4}}\sum_{k=k_0+1}^{L}\frac{A_k}{k}
 \ \longrightarrow\ +\infty .}
\tag{19}
$$

To verify this, for a fixed large $M$ apply Hölder's inequality to get

$$
 \sum_{\ell=M}^L\frac{Y_\ell}{\ell}
 \ \ge\
 \frac{(\sum_{\ell=M}^L 1/\ell)^{5/4}}
 {(\sum_{\ell=M}^\infty 1/(\ell Y_\ell^4))^{1/4}} .
$$

The left side is bounded above by $O(1+\log L)+(1-a)^{-1}\sum_{k=k_0+1}^L A_k/k$, since $\ell\ge k$ in the convolution. Divide by $(\log L)^{5/4}$, take the lower limit as $L\to\infty$, then let $M\to\infty$. This proves (19).

In particular (4) would imply $A_k\ll(\log k)^{1/4}$ for all large $k$ by (11), giving only $O((\log L)^{5/4})$ for the numerator in (19), a contradiction. More generally, even an upper bound $O((\log L)^{5/4})$ on the sum of the normalized variations $r_k^{7/4} W_\mu(r_k)/k$ over all sufficiently large $k\le L$ is incompatible with that absolutely continuous component. For a fixed optimizer the domination requirement follows automatically from the component, unlike for arbitrary varying candidates.

## 6. Separating the regularity tests

Here is a profile illustrating what the critical threshold adds. It is **not** asserted to obey the moments. On $(0,T_*)$ take the density proportional to

$$
 [t(T_*-t)]^{-9/10}
 +\sum_{j\ge j_0} u_j^{-7/4}\,
    \mathbf 1_{[u_j,\,u_j+u_j^2/8]}(t),
 \qquad u_j=2^{-j},
$$

with $j_0$ large. The added masses are $u_j^{1/4}/8$ before normalization, a convergent sum. Both endpoint masses are comparable to $s^{1/10}$ for small $s$, since the spikes there contribute at most $O(s^{1/4})$. Such masses pass Titov's series as a size test. For $S=\{0,T_*\}$ the variation after trimming is comparable to $r^{-7/4}$ by summing the geometric jump sizes and taking one whole spike with $2r\le u_j\le4r$. The background costs $O(r^{-9/10})$. Thus the profile lies at the critical power in (4), outside the earlier strict power range.

Even a trimmed Fourier hypothesis as in Xie (2) with $g-b/2>1/8$ would fail for this profile. For any fixed finite $S$ as above, difference the trims at $u_j$ and $u_j+u_j^2/8$ and take $n=1/u_j$. The phase varies by only $1/8$ across the selected spike, giving a modulus at least a constant times $u_j^{1/4}$ from it alone. The remaining parts of that shell have mass $O(u_j^{2-9/10})$ for large $j$, since all other fixed sites are separated from zero and the other spikes near zero are outside the shell. The two transform bounds would instead give $O(u_j^{2g-b})=o(u_j^{1/4})$. This comparison uses no claim about feasibility of the profile.

The conclusions do not force Zhang and Cui's maximal dominated masses to vanish in unrestricted finite tests. Fast oscillations without the stated control, or a singular component persisting after every finite-site trim, may evade the variation criterion. The residual square-moment conditions are unchanged throughout.
