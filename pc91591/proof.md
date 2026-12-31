# A finite-square criterion for the bond-diluted planar XY model

**Theorem (PC-91591).** For every $1/2<p<1$ there is a finite $\beta_{\star}(p)>0$ with

$$
\beta_{\exp}(p)=\beta_\chi(p)=\beta_{\rm alg}(p)=\beta_{\star}(p).
$$

Below $\beta_{\star}$ the averaged correlation decays exponentially. At and above
$\beta_{\star}$ its sum diverges and it has a uniform polynomial lower bound.
An exponent of 8 suffices. Section 5 gives a stronger estimate, including
a positive power lower bound for the free-box susceptibility at criticality.

## 1. Model and finite-graph inputs

Use the nearest-neighbor edges of $\mathbb Z^2$, retained independently with
probability $p$. In any finite vertex set $D$ keep the induced open edges,
including all vertices even when isolated. Write $C_D(a,b)$ for the
expectation of $\cos(\theta_a-\theta_b)$ under the **normalized** free
XY measure with density proportional to

$$
\exp\left(\beta\sum_{\{i,j\}\subset D,\,i\sim j}
\omega_{\{i,j\}}\cos(\theta_i-\theta_j)\right)
$$

against product uniform angles. Dependence on $\omega$ and $\beta$ is
implicit. By angle reversal $C_D(a,b)$ also equals the expectation of $\exp(i(\theta_a-\theta_b))$.
Write $B_n=[-n,n]^2\cap\mathbb Z^2$ and $|x|=\|x\|_\infty$.

By Ginibre's inequality, $0\le C_D\le1$ and the correlation is nondecreasing
in each coupling, hence also under free enlargement (add isolated vertices
first). See [Dario–Garban, Theorem 2.3 and Remark 5](https://arxiv.org/pdf/2311.16546v2)
and [Pei, (10)](https://arxiv.org/pdf/2609.14201v1). The increasing limit
$C_\omega(a,b)$ is independent of the exhaustion by cofinality. Thus

$$
F(b-a)=F_\beta(b-a)=\mathbb E_p C_\omega(a,b)
=\lim_{N\to\infty}\mathbb E_p C_{B_N}(a,b).
$$

Here we used bounded convergence and translation invariance in law.
The average is invariant under sign changes and coordinate exchange. We impose no symmetry
on individual samples and give each environment its original probability.

We use the Lieb–Rivasseau inequality, [van Engelenburg–Lis, published
Lemma 17](https://link.springer.com/article/10.1007/s00220-022-04550-3)
([arXiv v2, Lemma 20](https://arxiv.org/pdf/2110.09465v2)). On a finite
open graph $G$, for an induced subgraph $H$ containing $a$ and excluding $b$,

$$
C_G(a,b)\le\sum_{u\in\partial_G H} C_H(a,u) C_G(u,b).
\tag{1}
$$

The boundary consists of vertices **in** $H$ with an open neighbor in
$G\setminus H$. Enlarging the sum to the geometric inner boundary is valid
by nonnegativity. All retained edges have the same interaction $\beta$.
Disconnected components factor, with zero correlation between distinct
components. The case $\beta=0$ also follows by continuity.

## 2. Two applications on complementary vertex sets

For $n\ge1$ let $S_n=\{u:|u|=n\}$ and let $T_n$ be all sites outside $B_n$
with a lattice neighbor in $B_n$. The four sides give $|S_n|=8n$ and
$|T_n|=4(2n+1)=8n+4$. The four corners of $S_{n+1}$ are absent from $T_n$.
Define

$$
b_n=\sum_{u\in S_n}\mathbb E_p C_{B_n}(0,u),\qquad
q_n=(8n+4)b_n.
$$

Fix $|x|>n$ and $N\ge |x|$. In the open graph on $B_N$ use (1) from
$0$ with $H=B_n$. For each resulting full-volume correlation use (1)
**from $x$** with $H=D=B_N\setminus B_n$. Every $u\in S_n$ is outside
$D$. The only boundary of $D$ relative to $B_N$ faces the hole. At fixed
disorder this gives

$$
\begin{aligned}
 C_{B_N}(0,x)
 &\le\sum_{u\in S_n} C_{B_n}(0,u)\, C_{B_N}(x,u)\\
 &\le\sum_{u\in S_n}\sum_{v\in T_n}
 C_{B_n}(0,u)\,C_D(x,v)\,C_{B_N}(v,u).
\end{aligned}
\tag{2}
$$

Bound the last factor by one **before** averaging. The two remaining
factors depend respectively on edges internal to $B_n$ and edges internal
to $D$. Neither uses any crossing edge. They are independent, including
their separate normalizations. Now average their product, then bound
$\mathbb E_p C_D(x,v)$ by $F(x-v)$ via free enlargement. Taking $N$ to
infinity proves

$$
 F(x)\le b_n\sum_{v\in T_n} F(x-v),\qquad |x|>n.
\tag{3}
$$

This order matters. The first line of (2) alone has a factor that still
uses the interior disorder.

## 3. Exact criterion and the endpoint

If $q_n<1$ at one scale, put $L=n+1$ and $M(r)=\sup_{|x|\ge r} F(x)$
for integers $r\ge0$. Since $|v|=L$ in (3),

$$
 M(r)\le q_n M(r-L)\quad(r\ge L).
$$

Thus for any $q_n<\rho<1$, $M(r)\le \rho^{\lfloor r/L\rfloor}$, an
exponential bound with prefactor $\rho^{-1}$ and rate $-\log(\rho)/L$.
This implies summability. Conversely, if $q_n\ge1$ at every scale,
monotonicity under enlargement gives for every $R\ge1$

$$
\sum_{x\in B_R} F(x)
\ \ge\ \sum_{x\in B_R}\mathbb E_p C_{B_R}(0,x)
\ \ge\ 1+\sum_{n=1}^R b_n
\ \ge\ 1+\sum_{n=1}^R\frac1{8n+4}.
\tag{4}
$$

The last sum diverges as $R$ tends to infinity. This is where the linear perimeter in dimension
two is decisive. We have proved at each $\beta$

$$
\text{exponential decay}\quad\Longleftrightarrow\quad
\sum_x F(x)<\infty\quad\Longleftrightarrow\quad
\exists n\ge1\ \ q_n<1.
\tag{5}
$$

Each $q_n$ is continuous in $\beta$ by finite integration and finite
disorder averaging. It is nondecreasing and vanishes at $\beta=0$.
Hence the exponential region is a relatively open initial interval
containing a neighborhood of zero. For $p>1/2$ it has a finite upper
endpoint by the averaged low-temperature result for supercritical bond
percolation in [Dario–Garban, Theorem 1.3 and Remark 2](https://arxiv.org/pdf/2311.16546v2)
(also [Pei, Theorem 1.1 and Corollary 4.2](https://arxiv.org/pdf/2609.14201v1)).
Write that interval as $[0,\beta_{\star})$. In particular (4) holds at $\beta_{\star}$
itself. No continuity of the infinite-volume sum is needed.

## 4. From a shell maximum to every point

We need a product lower bound. For a fixed finite open graph,

$$
 C_G(a,b)\ge C_G(a,c)C_G(c,b).
\tag{6}
$$

This is the first inequality of [van Engelenburg–Lis, arXiv v2,
Lemma 19](https://arxiv.org/pdf/2110.09465v2). Here is a separate check.
Set $\phi_i=\theta_i-\theta_c$. The cosine addition formula splits the
left side into the expectations of $\cos\phi_a\cos\phi_b$ and
$\sin\phi_a\sin\phi_b$. Ginibre's cosine covariance inequality bounds
the first from below by the product in (6). For the second, rotation
invariance allows us to pin $\theta_c=0$ without changing angle differences.
Fix all the cosines in the frame $\phi_c=0$. Before Gibbs weighting the remaining
signs of the sines are independent fair signs, up to null sets. After
weighting they have zero-field Ising interactions
$\beta\omega_{\{i,j\}}|\sin\phi_i||\sin\phi_j|\ge0$. Their pair
expectations are nonnegative, as is seen by expanding each edge weight
as $\cosh(J)\,(1+\sigma_i\sigma_j\tanh J)$ and summing the signs. The
pinned site has zero sine. This proves (6).

Pass to the free limit. The two right-hand factors in (6) are nondecreasing
in the independent bonds. Their covariance is nonnegative by product
association. Indeed, for one Bernoulli bit the covariance is
$p(1-p)$ times the product of the increments. For finitely many bits use
total covariance conditioning on the last bit and induction on the rest.
Conditional means are still nondecreasing. Bounded convergence handles
the limit. Taking $a=0,c=z,b=z+w$ yields

$$
 F(z+w)\ge F(z)F(w).
\tag{7}
$$

Suppose now that $\beta\ge\beta_{\star}$. For every $n\ge1$, (5) gives $q_n\ge1$, so
$\sum_{u\in S_n}F(u)\ge b_n\ge 1/(8n+4)$. Thus some point of $S_n$
has $F$ at least $[8n(8n+4)]^{-1}$. By symmetry
we may write this point as $(n,j)$, $|j|\le n$. Reflecting across the
horizontal axis and adding, we obtain

$$
 F(2n,0)\ge F(n,j)F(n,-j)\ge[8n(8n+4)]^{-2}.
\tag{8}
$$

No ordering of correlations along a side is assumed. Let $h=F(1,0)$.
It is positive by retaining just the single bond in the comparison,
since $p>0$, $\beta>0$ and the one-bond cosine mean is positive
(pair opposite cosines in the integral). For $m=2n+\epsilon\ge0$ with
$\epsilon\in\{0,1\}$, (7) gives $F(m,0)\ge h^\epsilon F(2n,0)$.
Using $F(0)=1$, $8n(8n+4)\le96n^2$ for $n\ge1$, and symmetry, each
axis has the bound $h\,96^{-2}(1+|m|)^{-4}$. Applying (7) to the two
coordinate vectors gives

$$
 F(x)\ge h^2\,96^{-4}(1+|x|)^{-8}.
\tag{9}
$$

An exponential upper bound excludes any such polynomial lower bound.
Together with (5) this proves the stated equality and attainment of both
infima. Divergence came from (4) independently of the exponent in (9).

## 5. A power bound on finite-volume susceptibility

This refinement is optional for equality. Put
$\delta=1/[32(1+\beta)]$. We prove, at every finite $\beta\ge\beta_{\star}$,

$$
 b_n\ge\frac{(n+1)^{-1+\delta}}{16\sqrt e},\qquad
 \sum_{x\in B_R}\mathbb E_p C_{B_R}(0,x)
 \ge 1+\frac{R^\delta}{32\sqrt e}\quad(R\ge1).
\tag{10}
$$

Keep the last factor connecting $u$ and $v$ in (2) long enough to
bound it deterministically by distance. We give the details of the
McBryan–Spencer complex shift for these constants (for context see
[Dario–Garban, (4.9) and following paragraph](https://arxiv.org/pdf/2311.16546v2)).

For two vertices $u,v$ at distance $d=|u-v|\ge1$, put $a=2\delta$ and

$$
 f(z)=a\max\{0,\log((1+d)/(1+|z-u|))\}.
$$

In the numerator for $\exp(i(\theta_u-\theta_v))$, move each integration
contour by $i f(z)$. The integrand is entire and periodic in each angle,
so the vertical sides cancel. Taking absolute values gives

$$
 C_{B_N}(u,v)
 \le (1+d)^{-a}
 \exp\left(\beta\sum_{\{z,z'\}\text{ open in }B_N}
 [\cosh(f(z)-f(z'))-1]\right).
$$

Indeed $\operatorname{Re}\cos(t+i s)=\cos(t)\cosh(s)$, and the original
positive Gibbs weight integrates to the original denominator. Only edges
between radii $k$ and $k+1$ for $0\le k<d$ contribute. There are at most
$8k+4$ such edges, with difference at most $a/(k+1)\le1$. Using
$\cosh t-1\le t^2$ for $|t|\le1$, the exponent in the last display is
at most $8\beta a^2(1+\log d)\le (a/2)(1+\log d)$. Consequently

$$
 C_{B_N}(u,v)\le \sqrt e\,(1+|u-v|)^{-\delta}.
$$

For fixed $u\in S_n$, each side of $T_n$ has a running coordinate in
$[-n,n]$. Of its $2n+1$ possible values, at most $2j+1$ are within
$j$ of the corresponding coordinate of $u$. Thus the sum of the
distance weights on one side is at most twice
$\sum_{j=0}^n(1+j)^{-\delta}$. Indeed the sorted coordinate distances
dominate $0,1,1,2,2,\ldots,n,n$ term by term. Summing all sides and
bounding the decreasing power sum by the integral from $0$ to $n+1$ gives

$$
 \sum_{v\in T_n}\sqrt e\,(1+|u-v|)^{-\delta}
 \le \frac{8\sqrt e}{1-\delta}(n+1)^{1-\delta}
 \le 16\sqrt e\,(n+1)^{1-\delta}.
$$

Insert the deterministic bound in (2), factor the same two expectations,
and bound each exterior average by $M(r-n-1)$ when $|x|\ge r\ge n+1$.
The contraction coefficient is now $16\sqrt e\,(n+1)^{1-\delta} b_n$.
It cannot be less than one outside the exponential region. This proves
the first part of (10). Summing over $1\le n\le R$ and using
$R(R+1)^{-1+\delta}\ge R^\delta/2$ proves the second. All these lower
bounds at $\beta_{\star}$ continue to hold with their critical constants at
larger $\beta$ by monotonicity.

## 6. Scope

The proof concerns the ordinary mean of normalized correlations specified
in [PC-91591](https://openrsi.foundation/openrsi-physics/commons/p/PC-091591/).
Below the common threshold, finiteness of the mean susceptibility also
implies almost sure finiteness at the origin by nonnegativity.
At or above the threshold, (4) gives an infinite **mean**. For example, with probability
$(1-p)^4$ the origin is isolated and its susceptibility equals one.
The conditional almost sure question given membership of the origin in
the infinite cluster, posed separately in [Pei, Section 7](https://arxiv.org/pdf/2609.14201v1),
is left open here. A spatial average over many origins has a different
quantifier, as in [Dario–Garban, Corollary 1.4](https://arxiv.org/pdf/2311.16546v2).
