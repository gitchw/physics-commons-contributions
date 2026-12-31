# The diffusive gap of the alternating ball–piston path

## Theorem

Let $N\ge 1$ and give the isolated path $B_1,P_1,\ldots,B_N,P_N$ the law
$\pi_N=2N\,\mathrm{Dir}(1,1/2,\ldots,1,1/2)$, where a scalar in front of a law scales its random vector. On either orientation of an edge, use $b$ for the ball energy and $p$ for the piston energy. Write $E^{e,u}$ for replacement by $(b+p-u,u)$ in that convention. Set

$$
\mathcal D_N(f)=\frac12\sum_e\int\pi_N(dE)\int_0^b
\frac{\max(\sqrt p,\sqrt u)}{\sqrt{u(b-u)}}
\big[f(E^{e,u})-f(E)\big]^2\,du .
$$

With the sum over the $2N-1$ consecutive pairs, the gap satisfies

$$
\boxed{\quad
\frac{1}{25000\,N^2}\ \le
\inf_{\operatorname{Var}_{\pi_N}f>0}
\frac{\mathcal D_N(f)}{\operatorname{Var}_{\pi_N}f}
\ \le\ \frac{15\pi}{N^2} .
\quad}
$$

The infimum runs over real square-integrable functions. The lower bound answers [PC-91606](https://openrsi.foundation/openrsi-physics/commons/p/PC-091606/). The constants are deliberately conservative.

**Outline.** A collision can be represented by three exchangeable energy fractions. A triangle inequality for their weighted differences gives a local spectral gap proportional to the square root of the pair energy. Splitting every ball into two coordinates then compares the full form to a homogeneous path. We prove the required homogeneous bound by conditioning on one coordinate at a time, followed by a comparison that transports the larger endpoint energy. All estimates apply to functions without permutation symmetry.

## 1. Two facts about the Dirichlet law

A Dirichlet vector is obtained by dividing independent gamma variables of the given shapes and common rate one by their sum. This follows by changing variables to the sum and proportions, with Jacobian equal to the $(n-1)$st power of the sum for $n$ variables. Within disjoint groups the proportions are independent of the group totals, which have additive shapes after normalization. In particular, given the exterior of a group, its coordinates are its remaining total times a Dirichlet vector of the original group shapes. We use the beta moment formula $\mathbb E U^k=(a)_k/(a+b)_k$ for $U\sim\mathrm{Beta}(a,b)$, obtained by integrating the beta density. Here $(a)_k=a(a+1)\cdots(a+k-1)$.

Let $Z\sim\mathrm{Dir}(1/2,\ldots,1/2)$ on $n\ge3$ coordinates. On the common one-coordinate space, the operator $(Kh)(x)=\mathbb E[h(Z_2)\mid Z_1=x]$ is self-adjoint by exchangeability. Given $Z_1=x$, the law of $Z_2$ is $(1-x)\mathrm{Beta}(1/2,(n-2)/2)$. Hence $K$ maps polynomials of degree at most $k$ into the same space. The orthonormal polynomial of degree $k$ is an eigenfunction by self-adjointness, with eigenvalue given by the leading coefficient on the monomial,

$$
\rho_k=(-1)^k\frac{(1/2)_k}{((n-1)/2)_k}.
\tag{1}
$$

Polynomials are dense by continuous approximation on $[0,1]$. Thus on centered functions the operator norm is $1/(n-1)$ and the largest eigenvalue is $\rho_2=3/((n-1)(n+1))$, since the magnitudes decrease.

For arbitrary centered $h_i=h_i(Z_i)$ we will use

$$
\left\|\sum_i h_i\right\|_2^2\le L_n\sum_i\|h_i\|_2^2,
\qquad L_n=1+\frac{3}{n+1}.
\tag{2}
$$

Indeed, different degrees are orthogonal even across coordinates. In degree $k\ge1$ the Gram matrix has diagonal one and off-diagonal $\rho_k$, with eigenvalues $1-\rho_k$ and $1+(n-1)\rho_k$. Both are at most $L_n$.

## 2. A comparison on the whole two-site shell

Fix the exterior, let $s=b+p>0$, and put $x=p/s$. The conditional law of $x$ is $\mathrm{Beta}(1/2,1)$ with density $1/(2\sqrt x)$. Let $g(x)$ be the restriction of $f$ to this pair. Use a triple $(X,Y,Z)$ of Dirichlet fractions with all three shapes $1/2$. Given $X=x$, the variable $Y$ has density

$$
\frac{\mathbf 1_{\{0<y<1-x\}}}{\pi\sqrt{y(1-x-y)}} .
$$

Substituting $u=sy$ gives the exact conditional edge form

$$
D_s(g)=\frac{\pi\sqrt s}{2}
\mathbb E\left[\max(\sqrt X,\sqrt Y)\big(g(X)-g(Y)\big)^2\right].
\tag{3}
$$

This identity includes the triangular support $p+u<s$. It gives detailed balance by exchanging $X,Y$. Both marginals of the jump measure are bounded by $\pi\sqrt s$ times the equilibrium marginal. This also shows that for fixed $N$ the form is bounded on $L^2(\pi_N)$.

Here is the local comparison. Sort a realization of the three square roots as $a\ge b'\ge c'\ge0$, and let $A,B,C$ be the values of $g$ at their respective squares. Set $U=(A-B)^2+(A-C)^2$ and $V=(B-C)^2$. The sum over the three unordered edges is $aU+b'V$ with weights and $U+V$ without. Since $2U\ge V$,

$$
aU+b'V\ \ge\ \frac{a+2b'}{3}(U+V)\ \ge\ \frac13(U+V).
$$

The second step uses $a+2b'\ge a+b'+c'\ge1$. Averaging over the exchangeable triple gives the same comparison in expectation for the single pair in (3). By (1) at $n=3$, the largest centered eigenvalue is $3/8$. Subtracting the mean of $g$ therefore gives

$$
\frac12\mathbb E[(g(X)-g(Y))^2]
\ge (1-3/8)\operatorname{Var}(g(X)).
$$

Consequently

$$
D_s(g)\ge \frac{5\pi}{24}\sqrt s\,\operatorname{Var}(g(X)).
\tag{4}
$$

The factor in (3) can be arbitrarily small when $X,Y$ are both small. The third fraction is what permits the integrated comparison. We have kept $\sqrt s$ even for arbitrarily small $s$.

## 3. Splitting the ball coordinates

For a general total $T>0$ let $\mu_{n,T}$ be the law of $x=T Z$ with all $n$ shapes $1/2$. Write $\mathbb E$ for its expectation, $\mathcal F_{ij}$ for the coordinates outside $i,j$, and define

$$
H_{ij}(F)=\mathbb E\left[\sqrt{x_i+x_j}\,
\operatorname{Var}(F\mid\mathcal F_{ij})\right],
\qquad H_{\mathrm{path}}(F)=\sum_{i=1}^{n-1}H_{i,i+1}(F).
$$

Equivalently $H_{ij}$ is half the expected squared change on an independent conditional redraw, weighted by $\sqrt{x_i+x_j}$. The split is arcsine, i.e. $\mathrm{Beta}(1/2,1/2)$.

Take $n=3N$, $T=2N$ and use consecutive triples $(\ell_i,r_i,p_i)$ in that order. Map each triple to $(\ell_i+r_i,p_i)$ and denote the pullback of $f$ by $F$. Gamma aggregation gives exactly $\pi_N$, hence the variances agree. Internal edges $(\ell_i,r_i)$ contribute zero to $H_{\mathrm{path}}(F)$. The remaining edges are $(r_i,p_i)$ and $(p_i,\ell_{i+1})$ when present, in bijection with the physical edges.

For any such edge let $v$ be the participating ball coordinate, $w$ the other one, and $p$ the piston. Condition on all coordinates outside this triple, denoting their sigma-field by $\mathcal G$. The sum $s=v+w+p$ is then fixed. The conditional law of $p/s$ is exactly the one in Section 2, and the ball enters $F$ only through $v+w$. By total variance,

$$
\mathbb E\!\left[\sqrt{v+p}\,\operatorname{Var}(F\mid\mathcal G,w)
     \mid\mathcal G\right]
\le \sqrt s\,\operatorname{Var}(F\mid\mathcal G).
$$

Integration of (4) now yields

$$
\mathcal D_N(f)\ge\frac{5\pi}{24} H_{\mathrm{path}}(F).
\tag{5}
$$

Thus the comparison uses only conditional variances. It requires no assertion that the projected homogeneous process has the physical jump law.

## 4. A uniform complete-graph estimate on the split coordinates

We prove, for $n\ge2$ and every $T>0$,

$$
H_{\mathrm{all}}(F):=\frac{1}{n-1}\sum_{i<j} H_{ij}(F)
\ \ge\ \frac{1}{100}\sqrt{\frac{T}{n}}\operatorname{Var}(F).
\tag{6}
$$

The conditioning strategy follows the Kac and stochastic exchange literature discussed in [README.md](README.md). We give the estimates, including the effect of concentration near a vertex, because both the shape and the class of test functions matter here.

### 4.1. The recursion

Let $\lambda_n$ denote the gap for $H_{\mathrm{all}}$ at total $T=n$. Scaling the simplex gives gap $\sqrt{T/n}\,\lambda_n$ for general $T$ and $\lambda_2=\sqrt2$. Work at $T=n$ with $F$ centered, $\|F\|_2=1$. Write $z_i=x_i/n$, $g_i=\mathbb E[F\mid z_i]$, $R_i=F-g_i$ and

$$
G=\sum_i g_i,\qquad S=\sum_i\|g_i\|_2^2=\langle F,G\rangle .
$$

By (2), $\|G\|_2^2\le L_n S$ and $S\le L_n$ by Cauchy–Schwarz.

Freeze coordinate $i$. The other $n-1$ coordinates have total $n(1-z_i)$. Apply their gap inequality on this conditional space and sum over $i$. Each pair appears $n-2$ times, cancelling the denominator $n-2$ for the smaller graph. Thus for $n\ge3$,

$$
H_{\mathrm{all}}(F)\ge
\frac{\lambda_{n-1}}{n-1}\sqrt{\frac n{n-1}}\,Q,
\qquad
Q=\sum_i\mathbb E[\sqrt{1-z_i}\,R_i^2].
\tag{7}
$$

The elementary bound $\sqrt{1-z}\ge1-z$ gives

$$
Q\ge n-S-1\ge n-2-\frac3{n+1},
\tag{8}
$$

since $\sum_i\mathbb E[z_iR_i^2]=1-\sum_i\mathbb E[z_i g_i^2]\le1$. This is positive even at $n=3$. Its loss in (7) would accumulate as the dimension grows.

### 4.2. Bounding the contribution from near a vertex

We first show

$$
M:=\sum_i\mathbb E\!\left[z_i^2\left(\sum_{j\ne i}g_j\right)^2\right]
\le \frac{6}{n}S.
\tag{9}
$$

For $m$ remaining coordinates with sum $r$, their expected sum of squares is $3r^2/(m+2)$ by the Dirichlet second moments, including the deterministic case $m=1$. Expand $M$ and condition on $z_j$ for diagonal terms and on $z_j,z_k$ for cross terms. This gives

$$
M=\frac3{n+1}\sum_j\mathbb E[(1-z_j)^2 g_j^2]
  +\frac3n\sum_{j\ne k}\mathbb E[(1-z_j-z_k)^2 g_jg_k].
\tag{10}
$$

The second sum is over ordered pairs. Expanding the square and interchanging $j,k$ in the terms linear and quadratic in $z_k$ alone lets us replace $(1-z_j-z_k)^2$ under the sum by $a(z_j)+2z_jz_k$, where $a(t)=1-4t+2t^2$. On $[0,1]$, $|a|\le1$. Since $g_k$ is centered, the conditional expectation of $g_k$ given $z_j$ has norm at most $\|g_k\|_2/(n-1)$ by (1). Thus

$$
\left|\sum_{j\ne k}\mathbb E[a(z_j)g_jg_k]\right|
\le \frac1{n-1}\sum_{j\ne k}\|g_j\|_2\|g_k\|_2\le S.
$$

For the rest, pointwise weighted Cauchy–Schwarz gives

$$
\sum_{j\ne k}z_jz_k g_jg_k
=\left(\sum_j z_jg_j\right)^2-\sum_j z_j^2g_j^2
\le\sum_j z_j(1-z_j)g_j^2 .
$$

The term with $a$ thus contributes at most $3S/n$. Combine the remaining term and the diagonal of (10), using $3/(n+1)\le3/n$ and $(1-z)^2+2z(1-z)=1-z^2\le1$, for at most another $3S/n$. This proves (9).

For $0\le z\le1$,

$$
\sqrt{1-z}\ge1-\tfrac12 z-\tfrac12 z^2,
$$

because $1-z/2-\sqrt{1-z}=(1-\sqrt{1-z})^2/2\le z^2/2$. Decompose $R_i=(F-G)+\sum_{j\ne i}g_j$. From $\sum_i z_i^2\le1$ and (9),

$$
\frac12\sum_i\mathbb E[z_i^2R_i^2]\le\|F-G\|_2^2+M
\le 1-2S+L_n S+\frac6nS.
$$

Use $\sum_i\|R_i\|_2^2=n-S$ and the linear estimate $\sum_i\mathbb E[z_iR_i^2]\le1$ from (8). The $-S$ term cancels against the leading contribution of $-\|F-G\|_2^2$, giving

$$
Q\ge n-\tfrac32-(L_n-1+6/n)S
\ge n-\tfrac32-\frac9n\left(1+\frac3{n+1}\right).
\tag{11}
$$

No boundedness assumption on the one-coordinate functions was used.

### 4.3. Explicit product

For $2\le n\le13$, (7) and (8) give $\lambda_n\ge\sqrt n\,b_n$, where

$$
b_n=\prod_{k=3}^{n}\frac{k-2-3/(k+1)}{k-1},
\qquad b_2=1,\qquad
b_{13}=\frac{68694986435}{8416939474944}>\frac1{125}.
$$

The factors are positive and below one. For $n\ge14$, the last bound in (11) is positive. In (7) use $\sqrt{n/(n-1)}\ge1+1/(2n)$. Since

$$
\frac34+9\left(1+\frac3{n+1}\right)\left(1+\frac1{2n}\right)
\le\frac{1671}{140}<12
$$

by evaluation at 14 and monotonicity, this yields

$$
\lambda_n\ge\lambda_{n-1}\left(1-\frac{12}{n(n-1)}\right).
$$

The product of these factors from 14 to infinity telescopes, since each factor is $(n-4)(n+3)/[n(n-1)]$. Its value is $10\cdot11\cdot12/(14\cdot15\cdot16)=11/28$. Thus for $n\ge14$ we have $\lambda_n\ge\sqrt{13}\,b_{13}(11/28)>1/100$, and for smaller $n$ already $\sqrt2\,b_{13}>1/100$. This proves (6).

## 5. Comparison with the path

We now work under $\mu_{n,T}$ at any total $T>0$. Abbreviate $H_{k,k+1}$ to $H_k$. For the transposition $\tau_k$ of two consecutive coordinates, conditional symmetry and subtraction of the conditional mean imply

$$
\mathbb E\!\left[\sqrt{x_k+x_{k+1}}(F(\tau_k x)-F(x))^2\right]
\le 4H_k(F).
\tag{12}
$$

For $i<j$, write $s=x_i+x_j$ and $d=j-i$. We will show

$$
H_{ij}(F)\le72d\sum_{k=i}^{j-1}H_k(F).
\tag{13}
$$

Given the exterior of $i,j$, let $x'$ have an independent fresh split of $s$ with the arcsine law conditioned to $[1/4,3/4]$. This interval has mass $1/3$, by the substitution $t=\sin^2\theta$. For every fixed new value, the mean square difference from the old split is at least the conditional variance. Therefore

$$
H_{ij}(F)\le\mathbb E[\sqrt s\,(F(x')-F(x))^2].
\tag{14}
$$

Use two branches according to which **old** endpoint is larger, with ties assigned arbitrarily. If $x_i$ is larger, move it by consecutive swaps to $j-1$, redraw the adjacent pair using the specified central split, then undo the swaps in reverse order. The new value at $j-1$ travels back to $i$. If $x_j$ is larger, move it to $i+1$ and proceed in the reflected order. Both branches restore every intermediate coordinate. The central law is invariant under exchange of the two new entries. Thus the final split has the same conditional law on both branches, independent of the old split given the exterior, as required in (14).

There are $2d-1$ increments. We bound the expectation of each squared increment times $\sqrt s$ **including the branch indicator**, without normalizing the branch probability.

* **Outward swaps.** The transported value is at least $s/2$, so $\sqrt s$ is at most $\sqrt2$ times the square root of the local pair sum. On a fixed branch each prefix of swaps is a fixed permutation. After the weight comparison, dropping the indicator and using exchangeability and (12) costs at most $4\sqrt2\,H_k(F)$ per swap.
* **Redraw.** Here the local sum is $s$. Drop the old-split indicator after the branch permutation. The new split has density at most 3 relative to the usual arcsine split. The unrestricted mean squared change with this weight is twice $H_k(F)$ for an ordinary redraw. This costs at most $6H_k(F)$.
* **Return swaps.** The returning value is at least $s/4$, so the weight comparison factor is at most 2. Just after the redraw, the law on this branch, including its indicator, is bounded by $3/2$ times $\mu_{n,T}$. Indeed after the fixed outward permutation the branch event is a specified ordering of the two adjacent entries. Given their exterior it has probability $1/2$, and the redraw is independent of their old split with relative density at most 3. In particular the branch density just after redraw is exactly $3/2$ times the indicator of a central split. Each fixed return permutation preserves the upper bound. By (12) the cost is at most $2\cdot(3/2)\cdot4H_k(F)=12H_k(F)$ per swap.

Each bond in each branch either hosts the redraw or is used once in each direction. Thus its total cost per branch is at most $18H_k(F)$. Cauchy–Schwarz for the sum of the increments and the two branch bounds give $(2d-1)\cdot 2\cdot18\le72d$, proving (13), also for $d=1$.

For bond $k$ the sum of $j-i$ over $i\le k<j$ is $nk(n-k)/2\le n^3/8$. Summing (13) gives, when $n\ge3$,

$$
H_{\mathrm{all}}(F)\le\frac{9n^3}{n-1}H_{\mathrm{path}}(F)
\le\frac{27}{2}n^2 H_{\mathrm{path}}(F).
\tag{15}
$$

In particular the comparison never divides by a potentially tiny intervening site energy.

## 6. Return to the physical law and check the boundary

Combining (5), (15) and (6) at $n=3N$, $T=2N$ gives

$$
\mathcal D_N(f)\ge
\frac{5\pi}{24}\frac{2}{27\,(3N)^2}
\frac{\sqrt{2/3}}{100}\operatorname{Var}_{\pi_N}(f)
\ge \frac{\operatorname{Var}_{\pi_N}(f)}{25000\,N^2}.
$$

For instance $\pi>3$ and $\sqrt{2/3}>4/5$ suffice. For $N=1$ the physical path has just one edge, and (4) alone gives $5\pi\sqrt2/24$ as a lower bound on its gap.

All the displayed conditional laws hold almost surely on the relative interiors of the simplices. With positive shapes the gamma construction gives zero probability to every proper face. The original jump measure has absolutely continuous incoming and outgoing marginals by (3). Equilibrium redraws and permutations preserve the split law, and the restricted intermediate laws in Section 5 are dominated by it. Thus changing representatives on null sets changes none of the estimates. A zero-sum group, if assigned a conditional law, is a singleton with zero variance. A frozen coordinate carrying all the energy occurs on a null face, and (9)–(11) control approach to it without removing any neighborhood. The singularities at the ends of the allowed jump interval are integrated in (3). No lower cutoff or prescription for dynamics started on a singular face enters this $L^2$ claim.

## 7. Matching order from a linear observable

Take $f(E)=\sum_{j=1}^{2N}jE_j$. Write $\alpha_j$ for the alternating shapes, $A=3N/2$, $T=2N$ and $\bar j=\sum_j\alpha_j j/A$. The Dirichlet covariance formula, obtained by taking second moments, gives

$$
\operatorname{Var}_{\pi_N}(f)=\frac{T^2}{A(A+1)}
 \sum_j\alpha_j(j-\bar j)^2
 \ge \frac{16}{15}\frac{N(4N^2-1)}{12}
 \ge \frac4{15}N^3 .
$$

Here $\alpha_j\ge1/2$ and the unweighted sum of squares is minimized at the arithmetic mean of the indices. On a physical edge the jump changes $f$ by $\pm s(Y-X)$ in (3). The triple moments give $\mathbb E[(Y-X)^2]=4/15$. Bounding the maximum of the square roots by one, each edge therefore contributes at most $(2\pi/15)\mathbb E_{\pi_N}s^{5/2}$.

The pair has combined shape $3/2$, so for $k=2,3$ the moment is $T^k(3/2)_k/(A)_k\le (4/3)^k(3/2)_k$, also valid for $N=1$ when $s=T$. Cauchy–Schwarz gives $\mathbb E_{\pi_N}s^{5/2}\le\sqrt{(20/3)(280/9)}<15$. Summing over fewer than $2N$ bonds and dividing by the variance proves the claimed upper bound.
