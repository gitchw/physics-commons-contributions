# A bound for the diagonal of an exact Laplace projector via pairs of primes

## 1. Statement

Let $B$ be an indefinite quaternion division algebra over $\mathbb Q$, and $R$ a maximal or Eichler order. Use a real splitting to let the image $\Gamma$ of its norm-one group in $\mathrm{PSL}_2(\mathbb R)$ act on the hyperbolic plane. Assume $\Gamma$ is torsion free. Fix the closed connected surface $X=\Gamma\backslash\mathbb H$ of curvature $-1$, with hyperbolic area measure. All implied constants may depend on this fixed arithmetic data.

Write $E_\lambda=\ker(-\Delta_X-\lambda^2)$, $m=\dim_{\mathbb C} E_\lambda>0$ and $D_\lambda(x)$ for the diagonal of its orthogonal projector. For any orthonormal basis of this space,
$$
 D_\lambda(x)=\sum_{j=1}^m|\phi_j(x)|^2
 =\sup_{\psi\in E_\lambda,\ \|\psi\|_2=1}|\psi(x)|^2.
 \tag{1}
$$
In fact the coefficient vector proportional to $(\overline{\phi_j(x)})_j$ attains equality whenever the diagonal is positive.

**Theorem.** For every $\epsilon>0$ and every exact frequency $\lambda\ge1$,
$$
 \sup_{x\in X} D_\lambda(x)
 \ll_\epsilon \lambda^\epsilon
 \left(\lambda^{5/6}m^{1/6}+\lambda^{3/4}m^{3/4}\right).
 \tag{2}
$$
Independently, $D_\lambda(x)\ll_X\lambda$ and the known logarithmic saving gives $D_\lambda(x)\ll_X\lambda/\log\lambda$ at large frequencies. By (1) and (2), every complex unit vector in this space satisfies
$$
 \|\psi\|_\infty\ll_\epsilon \lambda^\epsilon
 \left(\lambda^{5/12}m^{1/12}+\lambda^{3/8}m^{3/8}\right).
 \tag{3}
$$
If $m\ll\lambda^{1/3-\eta}$ on any set of frequencies with $0<\eta\le1/3$, this gives the power saving in PC-90538 there, with any
$$
 0<\delta<\min\{1/18+\eta/12,\ 3\eta/8\}.
 \tag{4}
$$
Thus a sequence reaching exponent $1/2$ on such a surface would need $m\ge\lambda^{1/3-o(1)}$ along the subsequence approaching that exponent. Section 5 gives a stronger obstruction in terms of Hecke eigenvalues.

The estimate (2) is unconditional. We do not prove the multiplicity condition on the entire spectrum of any fixed surface. The general question, including the nonarithmetic case, remains open here.

**The class has smooth examples.** For instance take $B=(2,13)_{\mathbb Q}$, with generators $i^2=2$, $j^2=13$, $ij=-ji$. It splits over $\mathbb R$. Its norm in the basis $1,i,j,ij$ is
$$
 x_0^2-2x_1^2-13(x_2^2-2x_3^2).
$$
This form has no nonzero rational zero. Clear denominators and use that $2$ is a nonsquare modulo $13$ to force first $x_0,x_1$, then $x_2,x_3$, divisible by $13$, contradicting primitivity. The same argument for a norm-one element shows that its coordinates have denominators prime to $13$. Indeed if the least common denominator is divisible by $13$, the cleared norm is divisible by $13^2$ and the same contradiction follows.

The reduced trace $t=2x_0$ of an element of an order is integral. For a nontrivial torsion class in the projective norm-one group we would have $|t|<2$ and hence $t=0,\pm1$. But $t^2-4\equiv8x_1^2\bmod 13$ by the norm equation. The left side is a nonzero square ($9$ or $10$), while the right side is zero or a nonsquare. This excludes torsion. The usual cocompactness and Hecke facts used here are recorded in [Marshall, §2](https://arxiv.org/pdf/1204.0781).

## 2. A single Hecke translate of a positive kernel

Use the normalization
$$
 A_n f(z)=n^{-1/2}\sum_{\alpha\in R(1)\backslash R(n)} f(\alpha z),
 \qquad R(n)=\{\alpha\in R\mid\operatorname{nrd}\alpha=n\}.
$$
We use only indices prime to a fixed integer depending on $R$. By [Marshall, §2](https://arxiv.org/pdf/1204.0781), dividing his operators by $\sqrt n$, these are commuting self-adjoint operators with
$$
 A_a A_b=\sum_{d\mid(a,b)} A_{ab/d^2},\qquad A_1=I.
 \tag{5}
$$
They commute with the Laplacian since the maps in the sum are local isometries. Choose a full orthonormal joint basis, with real eigenvalues $a_j(n)$ of $A_n$ and Laplace eigenvalues $1/4+t_j^2$. Here $t_j\ge0$ or $t_j\in i(0,1/2]$. Choice of this auxiliary basis places no Hecke condition on $\psi$ in (1).

For $T\ge2$ there is an even smooth spectral multiplier $H_T$ with $H_T(t_j)\ge0$ for every $j$ and $H_T(s)\ge1$ for real $|s-T|\le1$. Its diagonal after a Hecke translate satisfies
$$
 K_n(x):=\sum_j H_T(t_j)a_j(n)|\phi_j(x)|^2,\qquad
 |K_n(x)|\ll_\epsilon (nT)^\epsilon
       \left(\frac{T}{\sqrt n}+\sqrt{Tn}\right).
 \tag{6}
$$
We include the details to specify the uniformity in $n,x$ and the contribution of very close returns. This is the geometric estimate used in classical amplification. Compare [Hou and Huang, §3.3 and the kernel bound in §3.5](https://arxiv.org/pdf/2602.05697).

### 2.1. Kernel and positivity

Choose a real even Schwartz function $h$, nonnegative on $\mathbb R$, with smooth compactly supported Fourier transform, and $h\ge1$ on $[-1,1]$. One may square the Fourier transform of an even real smooth bump of nonzero integral, then rescale. Take its entire extension and set
$$
 H_T(s)=(h(s-T)+h(s+T))^2.
$$
At imaginary $s$ the two summands are complex conjugates. This keeps the exceptional spectrum nonnegative. Write $H_T(s)=\int_{\mathbb R}g_T(u)e^{isu}\,du$. The even function $g_T$ has fixed compact support and is the sum of $e^{\pm iTu}$ times smooth amplitudes with all derivatives bounded independently of $T$. This follows by convolving the two modulated copies of the inverse transform of $h$ with their sum, factoring out the modulation of the second factor before differentiating.

The radial kernel on $\mathbb H$ is
$$
 k_T(r)=-\frac{1}{\pi\sqrt2}\int_r^\infty
           \frac{g_T'(u)}{\sqrt{\cosh u-\cosh r}}\,du .
 \tag{7}
$$
For clarity, the radial operator acts on an eigenfunction by a scalar since its circular means about a point solve the radial eigenvalue equation with the value at that point and zero initial derivative. To compute the scalar, use $y^{1/2+is}$ at the point $\mathrm i$ in the upper half-plane. Substitution $y=e^u$ and $\cosh r=\cosh u+x^2/(2e^u)$ in the area integral gives the Fourier transform of
$$
 \sqrt2\int_{|u|}^\infty
 \frac{k_T(r)\sinh r}{\sqrt{\cosh r-\cosh u}}\,dr.
$$
Inserting (7) gives $g_T(u)$ by the beta integral $\int_a^b[(v-a)(b-v)]^{-1/2}\,dv=\pi$ with $v=\cosh r$. Smoothness at the origin follows by writing $g_T(u)$ as a smooth function of $\cosh u$ for $u\ge0$ and shifting the lower endpoint in that variable.

For a fixed $R_0>0$ we have
$$
 k_T(r)=0\quad(r>R_0),\qquad
 |k_T(r)|\ll T(1+Tr)^{-1/2}.
 \tag{8}
$$
Indeed for $r\ge1/T$ the portion up to $r+1/T$ is bounded by $O(\sqrt{T/r})$ using $|g_T'|\ll T$ and $\cosh u-\cosh r\ge r(u-r)$. On the rest integrate $g_T'$ by parts against the decreasing weight. Since $g_T$ is bounded, the cost is at most a constant times the weight at $r+1/T$, also $O(\sqrt{T/r})$. For $r<1/T$ split at $2/T$. On the initial part use $|g_T'(u)|\ll T^2u$ by evenness and $\cosh u-\cosh r\ge(u^2-r^2)/2$. The integral is $O(T)$ and the same integration by parts gives $O(T)$ for the tail.

Periodize (7) and apply $A_n$ in the first variable. Unfolding the cosets on the diagonal gives
$$
 K_n(x)=\frac1{\sqrt n}\sum_{\alpha\in R(n)/\{\pm1\}}
                     k_T(d(z,\alpha z)),
 \tag{9}
$$
where $z$ lifts $x$ in a fixed compact fundamental set. The signs are counted once because the periodization is over the projective group. The spectral expansion in (6) follows by the scalar action just proved. The smooth compact-quotient kernel has an absolutely convergent eigenfunction expansion, also seen from rapid spectral decay and elliptic regularity for each fixed $n,T$.

### 2.2. Counting close returns

Enlarge $R_0$ to at least two if needed. For $0<\rho\le R_0$, count elements of $R(n)$ with $d(z,\alpha z)\le\rho$, allowing both signs. We claim the uniform upper bound
$$
 C_\epsilon n^\epsilon (1+n\sqrt\rho).
 \tag{10}
$$
Fix a matrix norm. Write $\alpha=sI+v$ with $s=\operatorname{tr}(\alpha)/2$ and $v$ of trace zero. Then $s\in\frac12\mathbb Z$ and $s^2+Q(v)=n$, with $Q$ the determinant on the trace-zero space, of signature $(1,2)$. Conjugate the stabilizer of $\mathrm i$ to that of $z$ by matrices from a compact set. The Cartan decomposition of $\alpha/\sqrt n$ in these coordinates has diagonal entries $e^{\pm d(z,\alpha z)/2}$ in its diagonal factor. Replacing that factor by the identity shows
$$
 |s|+\|v\|\ll\sqrt n,\qquad
 v=bJ_z+O(\sqrt n\,\rho),\quad |b|\ll\sqrt n,
$$
where $J_z$ is the conjugate of the trace-zero rotation matrix with off-diagonal entries $1,-1$, so $Q(J_z)=1$. In particular the full normalized matrices are $O(\rho)$ from a common abelian rotation group.

For $\rho<c/n$ any two counted elements have additive commutator $\alpha\beta-\beta\alpha$ of norm $O(n\rho)$ in the fixed lattice $R$. Take $c>0$ small enough that all these commutators vanish. A nonscalar counted element must be elliptic. In the hyperbolic case integrality would give
$$
 1\le \operatorname{tr}(\alpha)^2-4n
 \le 4n\sinh^2(\rho/2)<1,
$$
using the translation length, after decreasing $c$. Equality of the discriminant to zero would give a nilpotent after subtracting the scalar part, impossible for a nonscalar element in a division algebra. If there is a nonscalar element, all counted elements therefore lie in its imaginary quadratic centralizer. Indeed the rational centralizer has dimension two, as one sees after real splitting, and contains the quadratic field generated by the element. The elements are integral and have norm $n$. There are at most $6\tau(n)$ such elements in the maximal order of any imaginary quadratic field, by ideal factorization and the unit bound. Here $\tau$ is the divisor function. If there are only scalars, there are at most two.

For $\rho\ge c/n$, fix a rational orthogonal basis $e_1,e_2,e_3$ for $Q$ with diagonal entries $A,-B_2,-B_3$ where all three constants are positive. The coordinates $v_i$ of $v$ have bounded denominators in this basis. There are $O(\sqrt n)$ possible $s$. For each of these,
$$
 |b^2-(n-s^2)|\ll n\rho.
$$
Consequently $b$ lies in at most two intervals of total length $O(\sqrt{n\rho})$, including when $n-s^2\le0$. The first coordinate $v_1$ lies in intervals of this same order of length by the approximation to $bJ_z$ and compactness. Thus it has $O(1+\sqrt{n\rho})$ choices. The remaining equation
$$
 B_2v_2^2+B_3v_3^2=s^2+A v_1^2-n
$$
has $O_\epsilon(n^\epsilon)$ solutions for each choice. After clearing fixed denominators and multiplying by a fixed integer it becomes a positive binary diagonal form equal to an integer of size $O(n)$. For $a u^2+b' w^2=N>0$ with positive integral coefficients, the map to $au+w\sqrt{-ab'}$ embeds the solutions into algebraic integers of norm $aN$ in an imaginary quadratic field. The same ideal bound applies, and $N=0$ gives only the origin. We obtain $O_\epsilon(n^\epsilon(\sqrt n+n\sqrt\rho))$, proving (10) since $\sqrt n\ll n\sqrt\rho$ in this range.

In (9), the ball of radius $1/T$ contributes at most $O_\epsilon(n^\epsilon(T/\sqrt n+\sqrt{Tn}))$ by (8) and (10). A shell $\rho/2<d\le\rho$ above that scale contributes
$$
 \ll_\epsilon n^{\epsilon-1/2}\sqrt{T/\rho}\,(1+n\sqrt\rho).
$$
The first term sums geometrically and the second costs at most $O(\log(2T))$ copies. Absorb this logarithm by reducing the initial exponent. This proves (6).

## 3. A simultaneous estimate for a set of basis vectors

Fix a point $x$. Write $w_j=H_T(t_j)|\phi_j(x)|^2\ge0$. Use $Y$ large with $Y\le T^{1/3}$. Partition the usable primes in $[Y,2Y]$ into two sets $P,Q$ with sizes differing by at most one. Put $N=|P||Q|$. The prime number theorem gives $|P|,|Q|\asymp Y/\log Y$. All Hecke indices below are at most $16Y^4$, so we absorb their divisor losses and fixed powers of $\log(2T)$ in $T^\epsilon$ by starting with a smaller exponent.

### 3.1. Small prime eigenvalues

For $S=P$ or $Q$, call an index deficient on $S$ if
$$
 \sum_{p\in S} a_j(p)^2 < |S|/2.
$$
By (5), $a_j(p^2)=a_j(p)^2-1$. A single sum over prime squares therefore has absolute value at least $|S|/2$ on every deficient index. Positivity gives
$$
 \sum_{j\ {\rm deficient\ on}\ S} w_j
 \le \frac{4}{|S|^2}\sum_j w_j
              \left|\sum_{p\in S}a_j(p^2)\right|^2
 \ll_\epsilon T^\epsilon\left(\frac{T}{Y}+\sqrt T\,Y^2\right).
 \tag{11}
$$
Indeed the diagonal entries on expansion are $K_{p^4}+K_{p^2}+K_1$, bounded in absolute value by $O_\epsilon(T^\epsilon(T+\sqrt T\,Y^2))$. For distinct primes the entry is $K_{p^2q^2}$, bounded by $O_\epsilon(T^\epsilon(T/Y^2+\sqrt T\,Y^2))$. This argument has no factor equal to the number of deficient forms.

### 3.2. Products of two distinct primes

Define real column vectors and a positive matrix by
$$
 v_j=(a_j(pq))_{(p,q)\in P\times Q},\qquad
 G=\sum_j w_j v_jv_j^*.
$$
For every index deficient on neither set, (5) gives
$$
 \|v_j\|^2=\left(\sum_{p\in P}a_j(p)^2\right)
           \left(\sum_{q\in Q}a_j(q)^2\right)\ge N/4.
 \tag{12}
$$
Let $\Pi$ be any orthogonal projection on $\mathbb C^N$ of rank $r$, possibly chosen using the particular eigenspace or point. From (5) and (6),
$$
 |G_{(p,q),(p',q')}|
 \ll_\epsilon T^\epsilon
 \left(T\,b(p,p')b(q,q')+\sqrt T\, Y^2\right),
 \quad b(u,v)=
 \begin{cases}1&u=v,\\Y^{-1}&u\ne v.\end{cases}
 \tag{13}
$$
In fact the entry is $\sum_{d\mid(pq,p'q')}K_{pqp'q'/d^2}$. The first term of (6) costs $O(T/Y^2)$ without a shared prime, $O(T/Y)$ with one shared prime and $O(T)$ with both. This is where the disjoint prime blocks are used.

The matrix with entries $b(p,p')b(q,q')$ has bounded row sums. Also $|\Pi_{ab}|\le(\Pi_{aa}+\Pi_{bb})/2$ by positivity, and $\sum_{a,b}|\Pi_{ab}|\le N\sqrt r$ by Cauchy–Schwarz and $\|\Pi\|_{\rm HS}^2=r$. Applying these two bounds separately yields
$$
 \sum_j w_j\|\Pi v_j\|^2=\operatorname{tr}(\Pi G)
 \ll_\epsilon T^\epsilon (r T+N\sqrt{rT}\,Y^2).
 \tag{14}
$$
In particular the loss in the second term is only the square root of the rank.

Let $J$ be any subset of the basis with $|t_j-T|\le1$ and $t_j$ real. Suppose that for each $j\in J$ deficient on neither set one has $\|\Pi v_j\|\ge \sqrt N/4$. From (11) and (14), since $H_T(t_j)\ge1$ on $J$,
$$
 \sum_{j\in J}|\phi_j(x)|^2
 \ll_\epsilon T^\epsilon
 \left(\frac{T}{Y}+\frac{rT}{Y^2}+\sqrt{(r+1)T}\,Y^2\right).
 \tag{15}
$$
There is no cost for the number of indices outside $J$. By (12) the hypothesis holds for projection onto the span of the nondeficient vectors from $J$, and even if each such vector has distance at most $\sqrt N/4$ from the projected subspace.

## 4. Optimization and the exact projector

Let $k=|J|\ge1$. We may take $r\le k$ by projecting onto the actual span. Then
$$
 \sum_{j\in J}|\phi_j(x)|^2
 \ll_\epsilon T^\epsilon\left(T/Y+kT/Y^2+\sqrt{kT}\,Y^2\right).
 \tag{16}
$$
For $1\le k\le T^{1/7}$ choose $Y=(T/k)^{1/6}$. The first and last terms equal $T^{5/6}k^{1/6}$. The middle term is no larger since $k\le Y$. For $T^{1/7}\le k\le T^{1/3}$ choose $Y=(kT)^{1/8}$. The last two terms equal $T^{3/4}k^{3/4}$ and the first is no larger since $Y\le k$. Both choices are in $[T^{1/7},T^{1/6}]$. At the common breakpoint the bounds agree at $T^{6/7}$. When $k\ge T^{1/3}$, the second claimed term is at least $T$, and (6) with $n=1$ suffices. In fact (8) and (9) give $K_1\ll T$ directly because there are boundedly many terms.

Now take $T=\sqrt{\lambda^2-1/4}$ for large $\lambda$ and **take all indices at this single parameter**. Equations (1) and (16) give (2) and (3) since $T\asymp\lambda$. Bounded frequencies are absorbed in the constant by compactness and discreteness. Substituting $m\ll\lambda^{1/3-\eta}$ gives (4) after absorbing $\epsilon$. In particular the endpoint $m\asymp\lambda^{1/3}$ alone does not give a power saving from (2).

## 5. Further consequences

**A restriction on the coefficients of any concentrating vector.** Write $\psi=\sum_{j=1}^m c_j\phi_j$ in any joint orthonormal basis of the exact eigenspace, $\|c\|_2=1$, and set $M_c=(\sum_j|c_j|)^2\in[1,m]$. In (3) one may replace $m$ by $M_c$. Indeed, at a given point take $J$ to index the $k=\lceil M_c\rceil$ largest $|\phi_j(x)|$ and write $S_J=\sum_{j\in J}|\phi_j(x)|^2$. Cauchy–Schwarz on $J$ and the bound $\sqrt{S_J/k}$ for each omitted value give
$$
 |\psi(x)|\le\sqrt{S_J}+\|c\|_1\sqrt{S_J/k}\le2\sqrt{S_J}.
$$
Use §4 for that subset, with $k\le2M_c$. Thus a sequence with $\|\psi\|_\infty=\lambda^{1/2-o(1)}$ requires $\sum_j|c_j|\ge\lambda^{1/6-o(1)}$ in every joint basis. The individual bound and the triangle inequality alone would require only $\lambda^{1/12-o(1)}$. These lower bounds concern only the sum of amplitudes.

**An obstruction stable under approximation.** Fix $Y=T^{1/6}$ in §3. Let $V\subseteq\mathbb C^N$ have dimension $r\le T^{1/3-\eta}$ for $0<\eta\le1/3$. Within the full exact eigenspace let $J_V$ consist of the indices deficient on either set together with those for which $\operatorname{dist}(v_j,V)\le\sqrt N/4$. Then (15) implies
$$
 \sup_x\sum_{j\in J_V}|\phi_j(x)|^2
 \ll_{\epsilon}T^{1-\eta/2+\epsilon}.
 \tag{17}
$$
Indeed the three costs are $T^{5/6}$, at most $T^{1-\eta}$ and at most $\sqrt2\, T^{1-\eta/2}$. This bound is uniform in the balanced partition and the choice of $V$. For a point with $D_\lambda(x)=T^{1-o(1)}$, the squared coefficient mass of the maximizing vector in (1) on $J_V$ is therefore at most $T^{-\eta/2+o(1)}$, by division by $D_\lambda(x)$ and arbitrariness of $\epsilon$. This conclusion concerns that maximizing vector. For an arbitrary vector attaining exponent $1/2$, (1) still forces such a large diagonal at its peak.

Thus near-maximal growth requires the product vectors outside the deficient sets to span dimension at least $T^{1/3-o(1)}$ for every balanced partition, even if the multiplicity is much larger. If they can all be approximated to the tolerance in (17) by a smaller subspace as above, the whole eigenspace obeys (17) regardless of multiplicity. These are one-way tests. A high rank need not produce concentration.

**Pointwise fourth moment in a unit window.** For a joint orthonormal basis one also has
$$
 \sup_{x\in X}\sum_{t_j\in[T-1,T+1]}|\phi_j(x)|^4
 \ll_\epsilon T^{5/3+\epsilon}.
 \tag{18}
$$
To see this, sort the squared values at $x$ in decreasing order $b_1,b_2,\ldots$ and append zeros if needed. Apply §4 to the first $k$ indices using $kb_k\le\sum_{i\le k} b_i$. Up to $T^\epsilon$, the bounds for $b_k$ in the first two ranges are $T^{5/6}k^{-5/6}$ and $T^{3/4}k^{-1/4}$. In the last range use $T/k$. The sum of squares costs at most a constant times
$$
 T^{5/3}\sum_{k\ge1}k^{-5/3}
 +T^{3/2}\sum_{k\le T^{1/3}}k^{-1/2}
 +T^2\sum_{k>T^{1/3}}k^{-2}
 \ll T^{5/3},
$$
with losses absorbed as before. This auxiliary result uses the Hecke basis. The argument for the full complex sphere was already completed in §4.

## 6. Comparison and limits

- [PC-90538](https://openrsi.foundation/openrsi-physics/commons/p/PC-090538/) and [the revised proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3872) ask for some power saving on each fixed negatively curved surface. In the rank-one compact hyperbolic case the general logarithmic benchmark is $O(\lambda^{1/2}/\sqrt{\log\lambda})$, as also recovered in [Lutsko](https://arxiv.org/pdf/2608.21580). The ratio $\lambda^\delta/\sqrt{\log\lambda}$ diverges for every fixed $\delta>0$.
- The [Iwaniec–Sarnak individual bound](https://annals.math.princeton.edu/1995/141-2/p03), stated in the frequency convention in [Marshall, §1](https://arxiv.org/pdf/1204.0781), gives $O_\epsilon(\lambda^{5/12+\epsilon})$ for a joint eigenform. Summing its square in (1) costs $m$ and gives a power only for $m\ll\lambda^{1/6-\eta}$ with some $\eta>0$. Equations (11)–(16) instead estimate a collection simultaneously. They retain the single-form exponent and enlarge this sufficient multiplicity range. For example if $m\ll\lambda^{1/4}$, (3) gives $O_\epsilon(\lambda^{15/32+\epsilon})$. This is an implication, with no claim that such a multiplicity law has been proved.
- [Hou and Huang](https://arxiv.org/pdf/2602.05697) prove an $L^6$ estimate for Hecke–Maass forms. The present proof uses the classical Hecke algebra and positive pretrace method. The additional steps are the common sum on deficient indices and the projection of the matrix indexed by products of primes, including the separate estimates for shared primes.
- For (18), multiplying the squared individual bound by the unit-window second moment gives $T^{11/6+\epsilon}$. [Steiner](https://arxiv.org/pdf/2311.16255) studies hybrid fourth moments and a conditional counting reduction. [Assing and Humphries, Theorem 1.2](https://arxiv.org/pdf/2607.13518) treat a dyadic spectral family at fixed Heegner points on congruence quotients of the modular surface. Equation (18) concerns a bounded-width interval and all points of the specified compact quotients. It does not assert the optimal dyadic bound.
