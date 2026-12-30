# A strict improvement of the planar field-uniform Riesz bounds

## 1. Result

Let $V=|\Omega|\in(0,\infty)$ for an open $\Omega\subset\mathbb R^2$, and let $A\in L^2_{\rm loc}(\Omega;\mathbb R^2)$. Write $H$ for the Dirichlet operator defined by closing $\|(-i\nabla-A)u\|_2^2$ on $C_c^\infty(\Omega)$. List its eigenvalues $\lambda_j$ in nondecreasing order with multiplicity. Put

$$
S_\gamma(E)=\sum_{\lambda_j<E}(E-\lambda_j)^\gamma,\qquad E>0,
$$

so $S_0(E)$ excludes the whole eigenspace at $E$. Define

$$
\sigma=\frac32,\qquad c=\sqrt{\frac35},\qquad
\varepsilon=\frac1{3500},\qquad
w_\gamma=
\begin{cases}
1 & 0\le\gamma\le1,\\
1-3^{3/2}(1-1/\gamma)^\gamma & 1<\gamma<3/2 .
\end{cases}
$$

**Theorem.** For every such $\Omega,A,E$ and $0\le\gamma<3/2$,

$$
S_\gamma(E)\le
(1-\varepsilon w_\gamma)c^{-3}
\left(\frac{\gamma}{\gamma+1}\right)^\gamma
\frac{VE^{\gamma+1}}{4\pi(\gamma+1)}. \tag{1}
$$

The power factor at zero means $1$. The saving is strictly positive at each order in the question. It tends to zero at $3/2$. In particular, for every positive integer $N$,

$$
\sum_{j=1}^N \lambda_j \ \ge\
\frac{4\pi c^3}{1-\varepsilon}\frac{N^2}{V}. \tag{2}
$$

This improves the general upper factor of [Frank–Loss–Weidl, Appendix A](https://arxiv.org/pdf/0710.1078) and [Frank, Theorem 3.1](https://arxiv.org/pdf/0903.0561) by the relative amount $\varepsilon w_\gamma$. The constant-field examples of the former paper remain lower bounds. In particular (2) still falls short of $2\pi N^2/V$. We do not determine the optimal factors.

The mechanism is a discrepancy between two norms of a kernel. The sharp one-dimensional operator inequality makes a nearly saturating projection close in a weighted norm to a fixed radial profile in modulus. Its unweighted squared norm, fixed by its rank, would be too large. We control the change of weight using a second operator with a continuous spectral cutoff. All constants in the argument are independent of the magnetic field.

## 2. A slice estimate with a remainder

First suppose $\Omega$ is bounded with smooth boundary and $A$ is real, smooth and compactly supported on the plane. Kernels of operators on the domain are extended by zero outside the domain in either argument. For a finite-rank operator $Q=\sum q_j |u_j\rangle\langle u_j|$ with $q_j\ge0$ and orthonormal Dirichlet eigenfunctions $u_j$, put $h(x,y)=|Q(x,y)|$, $r=|x-y|$, and write

$$
J(F)=\frac1V\int_\Omega dx\int_{\mathbb R^2}\frac{F(x,y)}{|x-y|}\,dy .
$$

We also use $J$ on functions of $r$ alone. Define

$$
k(t)=\frac1{2\pi}\int_{-1}^1 (1-p^2)e^{ipt}\,dp,\qquad
g(r)=\frac{|k(r)|}{4}
=\frac{|\sin r-r\cos r|}{2\pi r^3},\qquad M=\frac1{10\pi}.
$$

The value at $r=0$ is given by continuity. We will use both estimates

$$
\frac{3}{\pi} J(h^2)\le
\frac1V\left(\frac34\operatorname{Tr}(HQ)+\frac12\operatorname{Tr}Q^3\right), \tag{3}
$$

$$
\frac{3}{\pi} J((h-g)^2)\le
M-\frac1V\left(\frac32\operatorname{Tr}[(1-H)Q]-\frac12\operatorname{Tr}Q^3\right). \tag{4}
$$

To prove them, choose orthogonal coordinates $(s,t)$, with $s$ longitudinal. Gauge away $A_s$ on lines parallel to the $s$ axis by multiplying the functions by $\exp(-i\int_0^s A_s(v,t)\,dv)$. Denote the resulting functions by $v_j$ and the longitudinal energy by $T_s=\sum q_j\|\partial_s v_j\|^2$. Write $T_t=\operatorname{Tr}(HQ)-T_s$ for the transverse magnetic energy. Let

$$
\rho_s=\sum_j q_j |v_j(s,\cdot)\rangle\langle v_j(s,\cdot)|
\quad\text{on }L^2(\mathbb R_t).
$$

The functions are in $H^1$ after zero extension. In particular $\|v_j(s,\cdot)\|_{L^2_t}$ is bounded in $s$ by one-dimensional Sobolev embedding, and $\rho_s$ is a positive Hilbert–Schmidt field with integrable squared norm.

For $U_s=4\rho_s$, the one-dimensional operator-valued Lieb–Thirring inequality of [Laptev and Weidl, (2.1)–(2.2) and Theorem 2.2](https://arxiv.org/pdf/math-ph/9903007) gives

$$
\operatorname{Tr}(-\partial_s^2-U_s)_-^{3/2}
\le\frac3{16}\int\operatorname{Tr} U_s^2\,ds .
$$

For a real number $a$ and $q\ge0$, $a_+^{3/2}\ge 3qa/2-q^3/2$. Apply this in the spectral measure of each $v_j$ to $a=\partial_s^2+U_s$ and sum, using orthonormality. This gives

$$
\frac32\left(\int\operatorname{Tr}(U_s\rho_s)\,ds-T_s\right)
-\frac12\operatorname{Tr}Q^3\le\frac3{16}\int\operatorname{Tr} U_s^2\,ds,
$$

or

$$
3\int\|\rho_s\|_{\rm HS}^2\,ds\le\frac32 T_s+\frac12\operatorname{Tr}Q^3. \tag{5}
$$

For each fixed $s$, the remaining transverse magnetic momentum is also gauge equivalent on the full line to $-i\partial_t$. Thus $1$ minus its square is bounded above in form sense by the gauged Fourier multiplier $W_s$ with symbol $(1-p^2)_+$. Its kernel has modulus $|k(t-t')|$. With $\chi_s(t)=\mathbf1_\Omega(s,t)$, the kernel $K_s=\chi_s W_s$ has

$$
\int\|K_s\|_{\rm HS}^2\,ds=V\int_{\mathbb R}|k(t)|^2dt=\frac{8V}{15\pi}
$$

by Plancherel. Only the left variable is cut off. Since $\rho_s=\chi_s\rho_s\chi_s$, the transverse form inequality gives

$$
\operatorname{Tr}Q-T_t\le\int\operatorname{Re}\langle K_s,\rho_s\rangle_{\rm HS}\,ds.
$$

Combining with (5) and completing a square yields

$$
\frac32\operatorname{Tr}[(1-H)Q]-\frac12\operatorname{Tr}Q^3
\le\frac3{16}\int\|K_s\|_{\rm HS}^2\,ds
-3\int\|\rho_s-K_s/4\|_{\rm HS}^2\,ds . \tag{6}
$$

The first term on the right is $VM$. In the second, the squared modulus of a difference bounds the squared difference of moduli from below. The modulus of $K_s/4$ at $(t,t')$ is $\chi_s(t)g(|t-t'|)$. All gauge phases disappear in this bound.

Finally average over the direction $e$ of the $t$ axis with uniform probability measure on the circle. For any nonnegative integrand supported in the first variable on $\Omega$,

$$
\operatorname{avg}_e \int_\Omega dx\int_{\mathbb R}F(x,x+te)\,dt
=\frac{V}{\pi}J(F).
$$

This is polar integration with both signs of $t$. The modulus of the kernel of $\rho_s$ is $h$ on pairs on the same line. The average of $T_s$ is $\operatorname{Tr}(HQ)/2$. Thus (5) gives (3) and (6) gives (4). In particular, taking $q_j=(1-\lambda_j)_+^{1/2}$ in (4) gives $S_{3/2}(1)\le VM$. Dilation gives $S_{3/2}(E)\le VME^{5/2}$.

## 3. The profile and the rank constraint

The needed radial moments are

$$
J(g^2)=\frac1{30},\qquad J(rg^2)=\frac1{8\pi},\qquad J(r^2g^2)=\frac1{12}. \tag{7}
$$

Indeed $J(F(r))=2\pi\int_0^\infty F(r)\,dr$. The first and third identities follow from Plancherel on the line applied to $(1-p^2)_+$ and its weak derivative $-2p\mathbf1_{(-1,1)}$, respectively, with prefactor $1/32$ in the momentum integrals. For the middle identity, put $u=\sin r-r\cos r$. Then

$$
\int_0^\infty \frac{u^2}{r^5}\,dr
=\frac12\int_0^\infty\frac{u\sin r}{r^3}\,dr
=-\frac14\int_0^\infty\left(\frac{\sin^2 r}{r^2}\right)'dr
=\frac14 .
$$

The first integration by parts has zero boundary terms since $u=O(r^3)$ at zero and $O(r)$ at infinity.

Fix $N$ and dilate so that $N^{-1}\sum_{j\le N}\lambda_j=2/5$. This is possible since the first eigenvalue is positive by diamagnetism and Dirichlet Poincaré. Under $\Omega\mapsto s\Omega$, $A(x)\mapsto s^{-1}A(x/s)$, the area is multiplied by $s^2$ and each eigenvalue by $s^{-2}$. Continue to use $V$ for the normalized area. Take $P$ to project onto the first $N$ eigenfunctions, choosing any orthonormal completion inside a tied eigenspace, and set

$$
Q=cP,\qquad n=N/V,\qquad D=M-c^3 n .
$$

The rank identity and (3)–(4) now give

$$
J(rh^2)=c^2 n=\frac{M-D}{c},\qquad
J(h^2)\le\frac{\pi}{3}c^3n\le\frac1{30},\qquad
J((h-g)^2)\le\frac{\pi D}{3}. \tag{8}
$$

Here $D\ge0$ follows first from (4). If $D$ were zero, the first identity would contradict (7) since $M/c>1/(8\pi)$. To give a uniform positive lower bound, we need to control the factor $r$ in the first integral even on very large domains.

## 4. Controlling long distances without a gap

Let

$$
f(\lambda)=\min\{c,(1-\lambda)_+/c\},\qquad L=f(H),\qquad \ell(x,y)=|L(x,y)|.
$$

We claim

$$
J(r(h-\ell)^2)\le4D,\qquad J(r^3\ell^2)<\frac{29}{100}. \tag{9}
$$

For the first estimate, let $q_j=c$ for $j\le N$ and $0$ otherwise. Put

$$
d_j=(1-\lambda_j)_+^{3/2}-\frac32(1-\lambda_j)q_j+\frac12q_j^3 .
$$

These numbers are nonnegative and $\sum d_j=S_{3/2}(1)-Vc^3n\le VD$. We verify $(q_j-f(\lambda_j))^2\le4d_j$ individually.

* For $j\le N$ and $\lambda_j\le2/5$ the difference vanishes. For $2/5<\lambda_j<1$, put $v=\sqrt{1-\lambda_j}/c$. Then $d_j=c^3(1-v)^2(v+1/2)$ and the squared difference is $c^2(1-v^2)^2$. The squared difference divided by $d_j$ is at most $8/(3c)<4$, since $(1+v)^2/(v+1/2)$ increases on $[0,1]$. For $\lambda_j\ge1$ one has $d_j\ge c^3/2$.
* For $j>N$, $\lambda_j\ge2/5$ by the mean constraint. If $\lambda_j<1$, the ratio is $\sqrt{1-\lambda_j}/c^2\le1/c$. Otherwise both sides vanish.

Now $VJ(r(h-\ell)^2)\le\|Q-L\|_{\rm HS}^2$ by the reverse triangle inequality. This proves the first part of (9), including ties.

For the second part let $X$ be multiplication by either coordinate, $X_{ij}=\langle u_i,Xu_j\rangle$ and $f_i=f(\lambda_i)$ in a complete eigenbasis adapted to $P$. The coordinate sum rule is

$$
\sum_j(\lambda_j-\lambda_i)|X_{ij}|^2=1 .
$$

Indeed, subtract the real part of the weak eigenvalue identity tested on $X^2u_i$ from the form on $Xu_i$. The product rule leaves $\int|\nabla X|^2|u_i|^2=1$. Since $f$ is nonincreasing and $1/c$-Lipschitz,

$$
\begin{aligned}
\|[X,L]\|_{\rm HS}^2
&=\sum_{i,j}(f_i-f_j)^2|X_{ij}|^2\\
&\le\frac1c\sum_{i,j}(f_i-f_j)(\lambda_j-\lambda_i)|X_{ij}|^2
=\frac2c\operatorname{Tr}L .
\end{aligned}
$$

The expansion is justified by finite spectral support of $f$ and the form domain property of $Xu_i$. The kernel of $[X,L]$ is $(X(x)-X(y))L(x,y)$. Summing over both coordinates and using $f(\lambda)\le(1-\lambda)_+/c$ gives

$$
J(r^3\ell^2)\le\frac4{c^2 V}S_1(1).
$$

The unrefined bound $S_1(1)\le V/(16\pi c^3)$ follows already from $D\ge0$ for every normalized rank. Undoing the dilation with $s^2=(5/2)N^{-1}\sum_{j\le N}\lambda_j$ gives $\sum_{j\le N}\lambda_j\ge4\pi c^3N^2/V$ in the original variables. Use $S_1(1)=\max_{N\in\mathbb Z_{\ge0}}(N-\sum_{j\le N}\lambda_j)$ with the empty sum allowed. Maximize $N-4\pi c^3N^2/V$ over real $N\ge0$ to obtain the bound. Consequently $J(r^3\ell^2)\le1/(4\pi c^5)<29/100$, proving (9).

## 5. A quantitative separation

Set $a=6/5$, $b=72$, $z=r-a$. The following scalar inequality holds pointwise for $r\ge0$.

$$
z(h^2-g^2)\le
b(h-g)^2+\frac{z^2}{b}g^2+r(h-\ell)^2+\frac{r^3}{b^2}\ell^2 . \tag{10}
$$

In fact, completing the square in $g$ bounds the left side minus the first two terms on the right by

$$
\frac{z^3}{b^2+bz+z^2}h^2.
$$

This is nonpositive for $z\le0$. For $0<z\le r$ its coefficient is at most $r^3/(b^2+r^2)$ by monotonicity of $t^3/(b^2+t^2)$ on the positive axis. This last coefficient times $h^2$ is the minimum of the last two terms of (10) over $\ell$.

Since $J(h^2)\le J(g^2)$, we have $J(r(h^2-g^2))\le J(z(h^2-g^2))$. By (7),

$$
J(z^2g^2)=\frac1{12}-\frac{a}{4\pi}+\frac{a^2}{30}<\frac{36}{1000}.
$$

Equations (8)–(10) thus imply

$$
\frac{M-D}{c}-\frac1{8\pi}
\le \frac{b\pi D}{3}+\frac{36}{1000b}+4D+\frac{29}{100b^2}. \tag{11}
$$

If $D\le\varepsilon M$, the left side is greater than $129/100000$ and the right side is less than $128/100000$. Explicitly,

$$
\frac7{22}\left(\frac{1-\varepsilon}{10(7746/10000)}-\frac18\right)
>\frac{129}{100000},\qquad
\frac{b\varepsilon}{30}+\frac{36}{1000b}
+\frac{4\varepsilon}{10(314/100)}+\frac{29}{100b^2}
<\frac{128}{100000}.
$$

Here and in (9) we need only $314/100<\pi<22/7$ and $774/1000<c<7746/10000$. The companion script verifies the rational comparisons. Hence $D>\varepsilon M$. Undoing the same dilation as in Section 4 proves (2) in the smooth case.

## 6. Removing regularity and boundedness

The heat trace bound $\operatorname{Tr} e^{-tH}\le V/(4\pi t)$ for $t>0$ in the generality of Section 1 follows from diamagnetic domination, as in [Frank, Appendix A](https://arxiv.org/pdf/0903.0561). In particular the spectrum is discrete and all sums at a finite cutoff are finite.

For any fixed $N$ take $N$ orthonormal test functions in $C_c^\infty(\Omega)$ and a bounded smooth open set $U$ with their joint support compactly inside $U$ and $\overline U\subset\Omega$. One can use a regular superlevel set of a smooth compactly supported cutoff. Approximate $A$ on $U$ in $L^2$ by real smooth compactly supported potentials on the plane. By the variational principle for eigenvalue sums, (2) for $U$ and each approximant bounds the sum of the test energies from below with denominator $|U|\le V$. The energies converge because the test functions are bounded. Taking the infimum gives (2) on $\Omega$, since one may approximate any finite orthonormal family in the form norm by core functions and then orthonormalize by the inverse square root of the Gram matrix.

For the order $3/2$ bound used below, the same transfer works with any finite orthonormal core family and nonnegative weights $q_j$. The spectral-measure inequality used in Section 2 bounds the sum of $\frac32 q_j(E-\langle H\rangle_j)-q_j^3/2$ by $S_{3/2}(E)$ on each smooth approximant, where $\langle H\rangle_j$ denotes form energy. Pass to the limit in these test expressions and approximate the eigenfunctions below $E$ with weights $\sqrt{E-\lambda_j}$. This gives $S_{3/2}(E)\le VME^{5/2}$ without a global gauge or an extension hypothesis on $A$.

## 7. All orders and the strict count

Using $S_1(E)=\max_{N\in\mathbb Z_{\ge0}}(NE-\sum_{j\le N}\lambda_j)$ and (2), maximizing $NE-4\pi c^3N^2/((1-\varepsilon)V)$ over real $N\ge0$ gives

$$
S_1(E)\le\frac{(1-\varepsilon)VE^2}{16\pi c^3}.
$$

For $p>0$ define $\phi_p(u)=(1-u/p)_+^p$ and set $\phi_0(u)=\mathbf1_{\{u<0\}}$. For $t>0$ write $u_j=\lambda_j/t-1$. The two established bounds take the common normalization

$$
\sum_j\phi_1(u_j)\le (1-\varepsilon)\frac{Vt}{4\pi c^3},\qquad
\sum_j\phi_\sigma(u_j)\le\frac{Vt}{4\pi c^3}. \tag{12}
$$

Indeed the respective cutoffs are $2t$ and $(1+\sigma)t$, and the divisors are $t$ and $(\sigma t)^\sigma$. For $0<p\le1$, the tangent bound for a concave power gives $\phi_p\le\phi_1$ on $u<p$, and the inequality is automatic elsewhere. It also holds with the strict indicator $\phi_0$.

For $1<p<\sigma$ we show

$$
\phi_p\le w_p\phi_1+(1-w_p)\phi_\sigma. \tag{13}
$$

On $u<\sigma$ put $F_q(u)=1-\phi_q(u)/\phi_\sigma(u)$ for $q=1,p$. Both vanish at zero. On $u<1$ away from zero, direct differentiation gives

$$
\frac{F_p'(u)}{F_1'(u)}
=\frac{\sigma-p}{p(\sigma-1)}(1-u/p)^{p-1}.
$$

The right side is positive and decreasing in $u$. On $0<u<1$, $F_1'>0$, so $F_p/F_1$ is a weighted average of this decreasing function over $[0,u]$ and decreases to $F_p(1)=w_p$. On $u<0$ the average over $[u,0]$ with weight $-F_1'$ is at least the derivative ratio at zero. On $1\le u<\sigma$ one has $F_1=1$ and $F_p$ is nondecreasing, reaching $1$ at $p$. In particular $F_p\ge w_p F_1$, and $0<w_p<1$ since $F_p$ increases strictly from zero to one on $[0,p]$. At $u=0$ there is equality in (13), and at $u\ge\sigma$ all three powers vanish. Equality at $u=1$ precludes any larger weight on $\phi_1$ in this particular comparison.

Sum the bounds with $t=E/(\gamma+1)$ in (12). For $\gamma>0$ multiply by $(\gamma t)^\gamma$ to get (1). For $\gamma=0$ use $t=E$ directly, so that an eigenvalue exactly at the cutoff contributes zero regardless of multiplicity. The weights agree continuously at order one, and $w_\gamma\to0$ as $\gamma\uparrow3/2$. This completes the proof.
