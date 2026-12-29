# A covering condition giving large gaps in every high energy shell

We use the notation of [Theorem 1](proof.md). The result here is independent of its Baire argument. Write $M_K(r)$ for the minimum number of closed disks of radius $r$ covering $K$, with $M_\varnothing(r)=0$. Let $G_\Omega(X)$ denote the supremum of the lengths of open subintervals of $[X,2X]$ missing the Dirichlet spectrum of $\Omega$.

**Theorem 2.** Suppose the number of **distinct** Dirichlet eigenvalues of $D$ at most $Y$ satisfies
$$
S_D(Y)\le C_D Y/\sqrt{\log Y}
$$
for all large $Y$. For any compact $K\subset D$, and all sufficiently large $X$,
$$
G_{D\setminus K}(X)\ \ge\
c_D\,\frac{\sqrt{\log X}}{1+M_K(X^{-2})/\log X}. \tag{5}
$$
The threshold may depend on $K$ through its distance from the boundary. In particular if
$$
M_K(r)=o\big((\log(1/r))^{3/2}\big)\qquad(r\downarrow0), \tag{6}
$$
then $D\setminus K$ is connected and $G_{D\setminus K}(X)\to\infty$. Indeed the covers in (6) give Hausdorff dimension zero and the path argument of Section 4 of the first part applies. Each empty interval high enough in the spectrum is flanked by two consecutive levels with at least that separation, using the last copy of the lower level. Their indices tend to infinity because the spectrum is discrete and unbounded.

The parent hypothesis holds for a rectangle with rational squared aspect ratio, a right isosceles triangle, an equilateral triangle or its half cut along an altitude. None of the conclusions about the perforated domains requires a formula for their eigenvalues.

## 1. The two arithmetic inputs for the parent

The rectangle spectrum is $\pi^2(m^2/L_1^2+n^2/L_2^2)$ for $m,n\ge1$. On the stated rectangles this is a fixed positive multiple of values of an integral positive definite form. On an equilateral triangle of side $L$ the spectrum is
$$
\frac{16\pi^2}{9L^2}(m^2+mn+n^2),\quad m,n\ge1
$$
by the classical formula recorded by Laugesen and Siudeja, proof of Lemma 5.1 and Appendix A [in their paper](https://arxiv.org/pdf/1008.1316v1). The half triangles have spectra contained in those of the square and equilateral triangle respectively, by odd reflection in the cut. Indeed the odd extension has matching zero trace across the cut and solves the weak equation by testing on the half with the difference of a test function and its reflection.

Here are brief derivations of the number-theoretic estimates, including the familiar lower bound needed for the examples of Theorem 1. No record constant is used. Write $Q(x,y)=Ax^2+Bxy+Cy^2$ with integer coefficients, $A>0$ and $\Delta=B^2-4AC<0$. Take $q=8A|\Delta|$. On units modulo $q$ let $\chi(n)=(\Delta/n)$ for positive odd $n$, the Jacobi symbol, and extend by zero off the units. Quadratic reciprocity and its supplements make this a real Dirichlet character modulo $q$ with $\chi(-1)=-1$. Explicitly, factor $\Delta$ into its sign, powers of two and odd prime factors. For $n\equiv-1\bmod q$, the sign gives $-1$, the two-symbol gives $1$, and each odd prime $\ell\mid\Delta$ gives $(\ell/n)=(-1)^{(\ell-1)/2}(-1/\ell)=1$. In particular $\chi$ is nonprincipal.

For any prime $p$ with $\chi(p)=-1$, the identity
$$
4A Q(x,y)=(2Ax+By)^2-\Delta y^2
$$
implies that $p\mid Q(x,y)$ forces $p\mid x,y$. Dividing out $p^2$ and repeating shows that every positive represented integer has even valuation at each such prime.

**Logarithmic gaps.** Use the congruence construction of Richards as developed in the [arithmetic sources](sources.md). Given $k\ge1$ set $L_0=qk$ and let
$$
P=\prod_{\substack{p\le L_0\\\chi(p)=-1}}
p^{1+\lfloor\log L_0/\log p\rfloor}.
$$
For any $y$ satisfying $qy\equiv-1\bmod P$, all $y+j$, $1\le j\le k$, fail to be represented when positive. In fact $\chi(qj-1)=-1$, so some prime in the product has odd valuation in $qj-1$. The extra power in $P$ preserves that exact valuation in $q(y+j)$, and $p\nmid q$.

The elementary Chebyshev bound $\sum_{p^e\le t,\ e\ge1}\log p=O(t)$ follows by bounding the sum over primes in $(m,2m]$ by $\log\binom{2m}{m}\le 2m\log2$, summing over dyadic ranges and adding the $O(\sqrt t\log t)$ contribution from exponents at least two. Hence $\log P=O_Q(k)$. Taking $k=\lfloor\delta\log Y\rfloor$ with sufficiently small fixed $\delta>0$ gives $P\le\sqrt Y$ for large $Y$. There is an admissible $y$ between $Y$ and $Y+P+1$. This gives an empty interval of length at least $k-1$ in $[Y,2Y]$. A fixed spectral scaling preserves logarithmic order. In particular, the corresponding parent has positive $\limsup g_n/\log(n+1)$ since the flanking lower index is $O_D(Y)$ by square comparison. No use is made of multiplicity to enlarge a gap.

**Distinct-value upper bound.** Let $f(n)$ be the indicator of even valuations at all primes with $\chi(p)=-1$. For real $s>1$ its Dirichlet series $F(s)$ satisfies
$$
F(s)^2=\zeta(s)L(s,\chi)
\prod_{\chi(p)=-1}(1-p^{-2s})^{-1}
\prod_{p\mid q}(1-p^{-s})^{-1}
$$
by the three types of Euler factors. The first product on the right is bounded by $\zeta(2)$, the second is bounded for fixed $q$, and $L(s,\chi)=O_q(1)$ near one by partial summation of the bounded periodic character sums. Taking $s=1+1/\log Y$ and comparing positive terms gives
$$
\sum_{n\le Y}\frac{f(n)}n\le eF(s)\ll_Q \sqrt{\log Y}.
$$
To recover the counting bound, expand $\log n$ using the exact prime powers of $n$. Removing the full power $p^e\Vert n$ preserves the condition $f(n)=1$, so
$$
\sum_{n\le Y} f(n)\log n
\le \sum_{m\le Y}f(m)\sum_{p^e\le Y/m,\ e\ge1}e\log p
\ll Y\sum_{m\le Y}f(m)/m.
$$
The inner estimate follows from the same Chebyshev bound, since the extra weight on exponents at least two contributes $O(\sqrt t(\log t)^2)=O(t)$ up to $t$. Split at $\sqrt Y$ to get $\sum_{n\le Y} f(n)\ll_Q Y/\sqrt{\log Y}$. This bounds distinct represented values and proves the required parent estimate.

## 2. A bound for the total displacement and extraction of an empty interval

Set $E=3X$ and use the first Riesz mean
$$
R_\Omega(E)=\sum_i(E-\lambda_i(\Omega))_+.
$$
We claim that for all sufficiently large $X$, writing $M=M_K(X^{-2})$,
$$
0\le R_D(E)-R_{D\setminus K}(E)\le C X M/\log X. \tag{7}
$$
Only the lower inequality uses domain monotonicity at this step.

For the upper bound, let $(u_i)$ be an orthonormal parent eigenbasis. On any fixed compact neighborhood of $K$ inside $D$, for large $E$,
$$
\sum_{\lambda_i<E}|u_i(x)|^2\le CE.
$$
Indeed, for $\sum|a_i|^2=1$, the finite sum $v(y,t)=\sum_{\lambda_i<E}a_i u_i(y)e^{\sqrt{\lambda_i}t}$ is harmonic on $D\times\mathbb R$. Apply the mean-value inequality to $|v|^2$ at $(x,0)$ on the three-dimensional ball of radius $E^{-1/2}$. Each horizontal slice has integral over $D$ at most $e^2$ by orthogonality. Dividing by the ball volume yields the bound $CE$ after taking the supremum over the coefficients.

Take a minimal cover of $K$ by radius-$X^{-2}$ disks. Around each center use a cutoff zero through radius $2X^{-2}$, one from radius $X^{-1}$, linear in the logarithm of radius between them. Their pointwise minimum $\chi$ satisfies $0\le\chi\le1$,
$$
|\{\chi<1\}|\le \pi M X^{-2},\qquad
\int |\nabla\chi|^2\le 2\pi M/\log(X/2).
$$
For the gradient bound use that the squared gradient of a finite minimum is a.e. at most the sum of the squared gradients. Each covering disk meets $K$, so the exceptional set stays in the fixed interior neighborhood for large $X$. For the empty set use $\chi=1$.

The functions $\chi u_i$ for $\lambda_i<E$ belong to the perforated form domain. Expansion in an orthonormal perforated eigenbasis $(v_j)$ gives
$$
R_{D\setminus K}(E)\ge
\sum_{\lambda_i<E}\big(E\|\chi u_i\|_2^2-\|\nabla(\chi u_i)\|_2^2\big).
$$
Indeed, discard terms with $E-\mu_j<0$, then use $\sum_{\lambda_i<E}|\langle\chi u_i,v_j\rangle|^2\le1$ by Bessel's inequality and zero extension. This is the discrete averaged variational argument. The cutoff identity of the first part makes the deficit at most
$$
\int_D\sum_{\lambda_i<E}|u_i|^2\big[E(1-\chi^2)+|\nabla\chi|^2\big]
\le C E\big(E M X^{-2}+M/\log X\big),
$$
which proves (7).

By monotonicity all summands of the ordered Riesz-mean difference are nonnegative, and the $i$-th summand is exactly $\mu_i-\lambda_i$ whenever $\mu_i\le2X$. Thus the number of such indices with displacement greater than $T$ is at most $C X M/(T\log X)$. This counts **all copies**, even if multiplicities split.

Take $T=\varepsilon_D\sqrt{\log X}$ with $\varepsilon_D>0$ small enough that $T S_D(2X)\le X/2$. Remove from $[X,2X]$ the intervals $[\lambda,\lambda+T]$ for distinct parent levels $\lambda\le2X$. These cover all perforated levels in the shell with displacement at most $T$. Remove the remaining exceptional levels as individual points. The length left is at least $X/2$ and the number of components is at most
$$
1+S_D(2X)+C X M/(T\log X)
\le C_D\frac{X}{\sqrt{\log X}}\left(1+\frac{M}{\log X}\right).
$$
Taking the interior of a longest component proves (5). This last step converts a bound on total motion into a gap between actual levels. $\square$

## 3. Explicit nonpolar examples

Fix $1<\beta<3/2$. In a line segment inside $D$ construct a binary Cantor set with level-$j$ interval length
$$
\ell_j=L\exp[-A(2^{j/\beta}-1)],\qquad j=0,1,\ldots,
$$
keeping the two end intervals in each parent. Take $A$ large enough that $\ell_{j+1}\le\ell_j/4$. For $\ell_j\le r<\ell_{j-1}$, at most $2^j$ disks suffice, hence $M_K(r)=O((\log(1/r))^\beta)$. Two independent points from the fair binary measure first split after $j$ common choices with probability $2^{-j-1}$, and then their distance is at least $\ell_j/2$. Thus the positive part of the logarithmic energy is bounded by a constant times
$$
\sum_{j\ge0}2^{-j}(1+2^{j/\beta})<\infty.
$$
These obstacles have positive logarithmic capacity. The first eigenvalue increases strictly since the positive parent ground state cannot vanish for this measure, by the testing argument in Section 5 of [the first part](proof.md). On each of the listed parents (5) gives
$$
G_{D\setminus K}(X)\gg_{D,K,\beta}(\log X)^{3/2-\beta}.
$$
No assertion about strict motion of every level for an arbitrary such Cantor set is needed. In fact, on a square an obstacle on a nodal line can leave some old eigenfunctions in the form domain.

## 4. An irrational-rectangle consequence

Fix **one** compact $K$ in the unit square satisfying (6). For $t>0$ let $\Omega_t$ be the image of the perforated square under $(x,y)\mapsto (tx,y)$. There is a residual set of $t$ with $t^2$ irrational for which the consecutive gaps on $\Omega_t$ are unbounded. The same set of parameters can be required to work for a prescribed countable collection of such $K$.

Indeed each fixed ordered eigenvalue varies continuously in $t$ by min-max on the common space with energy $\int(t^{-2}|u_x|^2+|u_y|^2)$ and unchanged squared norm after canceling the Jacobian. Every rational $t>0$ gives a parent with the required arithmetic spectrum and (6) is invariant under a fixed invertible linear map by the covering inequality. Thus for each integer $m$ the open union over $i\ge m$ where gap $i$ exceeds $m$ is dense. Intersect over $m$ and remove the countably many parameters with $t^2$ rational. This last observation is only a category consequence. It gives no almost-everywhere result and no specified algebraic irrational ratio.
