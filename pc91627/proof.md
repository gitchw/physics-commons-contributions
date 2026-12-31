# Persistence at the critical diamond fixed point

Write

$$
 p=(\sqrt5-1)/2,\qquad b=1-p=p^2,\qquad
 H(x)=x_1x_2+x_3x_4-x_1x_2x_3x_4,\qquad
 \zeta=4p^2 .
$$

Throughout the proof, $c,C$ denote positive constants independent of depth and observation time and may change between estimates. The same symbol $H$ denotes the Boolean gate and its multilinear extension. On the diagonal it gives $F$, with $F(p)=p$ and $F'(p)=\zeta$. At level $k$ use observation time $T$ and independent bond **redraws** at rate $\zeta^{-k}$. This is precisely rate one over the time interval $[0,T/\zeta^k]$. Let $A_k$ be the conducting set and $q_k(T)$ the stationary probability of staying in it for the entire observation. The conducting path may change.

## Results

1. For every fixed $T\ge 0$, $q_k(T)$ increases weakly to $q(T)$. The limit extends to an entire function of time and is completely monotone on the positive real axis. For $T\ge 1$ and $\zeta^k\ge T$,

$$
 0\le \log\frac{q(T)}{q_k(T)}
 \le C T^{5/2}(2/\zeta^2)^k . \tag{1}
$$

2. Put $a=4p^4$, $\alpha=\log(1/a)/\log\zeta$ and $\beta=\alpha/(1+\alpha)$. Then $\alpha>1$, $\beta=0.5595799\ldots$, and

$$
 \max\{p e^{-bT},\,0.54 e^{-0.26121 T}\}\le q(T)\le C e^{-cT^\beta}\qquad (T\ge 1). \tag{2}
$$

There is a logarithmic rate $\lambda=\lim_{T\to\infty} -T^{-1}\log q(T)$ in $[0,0.26121)$. It equals the infimum of the scaled finite-level lowest Dirichlet eigenvalues. Whether $\lambda>0$ remains undecided. A separate certificate gives $0.441165<q(1)<0.441589$.

3. Here is a more precise comparison if a recursively specified function of $T$ is used. It only involves static algebraic coefficients and scalar exponentials. Sections 4 and 5 define a table of positive weights $w_{n,j}$ and nonnegative nodes $x_{n,j}$ independent of $T$ by a recursion on binary words and a symmetric generalized eigenvalue problem of dimension at most $n$. Put

$$
 d=\log_4\zeta,\qquad n=n(T)=\left\lceil (4096 T^2)^{1/(1+d)}\right\rceil,\qquad
 B(T)=\sum_j w_{n,j}\exp(-T x_{n,j}).
$$

Then

$$
 B(T)\le q(T)\le B(T)\left(1+\frac{6}{p} e^{-(2-b)T}\right)
 \qquad (T\ge1). \tag{3}
$$

Thus $q(T)\sim B(T)$. The table uses neither finite-network survival probabilities nor values of the unknown limit. Its entries are algebraic. The number of exponentials in the comparison is $O(T^{2/(1+d)})$, though computing the word data can be very expensive. This gives a multiplicative asymptotic in a constructive form. The elementary bounds in (2) leave a gap between powers of $T$ in the exponent.

## 1. Monotonicity for the whole interval

First work with any finite list of times. If all other edge histories are fixed, joint conduction at the listed times is either impossible, automatic, or requires one specified edge to be open on a subset of those times. This follows by monotonicity of the network in that bit at each time. Hence we can replace edges independently as soon as the probabilities of **all** such demands increase.

Compare a rate-one edge with a diamond of four rate-$1/\zeta$ edges. Let $U$ be the open set of the diamond. Its stationary probability is $p$. At a time gap $s$, the conditional probability of being open at the second time given $U$ at the first is at least $p+b e^{-s}$. Indeed the stationary covariance divided by $pb$ is a mixture of $e^{-ms/\zeta}$, $1\le m\le4$. Expand the centered indicator in products of centered, variance-one bits. Each degree-$m$ product is multiplied by $e^{-ms/\zeta}$ under the semigroup. The mean of the rates in the mixture is one. To see this, the sum of the variances from resampling individual coordinates, with the other coordinates fixed, is $pb$ times the sum of the four pivotal probabilities. Each pivotal probability is $p(1-p^2)=p^2$, so this sum of variances is $pb\zeta$. Apply Jensen's inequality.

To pass to a list of times, condition on the configuration at the penultimate time being in $U$. Given that configuration, the earlier demands and the last demand are independent. The two conditional probabilities are increasing and invariant under the gate symmetries. This uses the monotone coupling by common redraws, and reversibility for the earlier times. On $U$ the unordered pair of branch counts has just three possibilities,

$$
 (2,0),\quad (2,1),\quad (2,2).
$$

The symmetries are transitive on each class, and representatives can be chosen in increasing order. The two functions therefore have nonnegative covariance under the conditional law on $U$ (use two independent samples and multiply their differences). Inducting on the length of the list gives the lower bound $p\prod_i(p+b e^{-s_i})$ with successive gaps $s_i$. This is exactly the single-edge probability.

Rescale all gaps by $\zeta^{-k}$ and replace every level-$k$ edge. The comparison passes to the interval by decreasing events on nested dyadic grids including both endpoints. A finite chain has finitely many jumps there almost surely, and a failure before the last endpoint occupies a right interval of positive length. No uniform mesh assumption across levels is used. Consequently

$$
 q_{k+1}(T)\ge q_k(T)\ge q_0(T)=p e^{-bT}.
$$

Taking the level limit proves existence and the first lower bound.

## 2. Relative error of a finite depth

Use a finite grid as above. Write $N=4^k$ and $h=T/\zeta^k\le1$. In the time units of a level-$k$ edge, independently use the replacement diamond for each of the $N$ positions with probability $\theta$ and the single edge otherwise. Denote the product law by $P$, the success event by $A$, its probability by $Z$, and $P(\cdot\mid A)$ by $Q$.

For any nonempty demand with span $u\le h$, the single edge gives probability at least $p e^{-bu}\ge p(1-bu)$. The diamond gives at most its two-endpoint probability, which is at most $p(1-bu)+9pu^2/2$ by the spectral expansion above, since $4/\zeta<3$ and $e^{-v}\le1-v+v^2/2$. Thus the gain is at most $9ph^2/2$ and either conditional success probability is at least $pe^{-b}$. Let $D_i$ be the event that the other histories leave a feasible nonempty demand at $i$. Differentiating the finite product in $\theta$ gives

$$
 0\le (\log Z)' \le (9e^b/2)h^2\sum_{i=1}^N Q(D_i).
$$

Indeed each term in $Z'$ is the expected gain against the other histories, and $ZQ(D_i)\ge pe^{-b}P(D_i)$.

Let $I_i$ indicate that position $i$ is open at least once on the grid, and set $r=E_P I_i$. Its probability is at most $p+pbh$ since either process has stationary entrance intensity $pb$ in these time units. For the diamond this follows from the same pivotal sum as in Section 1. In particular $1-r\ge b^2$. On $D_i$ success forces $I_i=1$, while on an automatic demand position $i$ keeps its original law. Thus

$$
 (1-r)\sum_i Q(D_i)=E_Q\sum_i(I_i-r)
 \le \sqrt{N\log(1/Z)/2}.
$$

For the inequality, independence and the Bernoulli log moment generating function give $\log E_P e^{s\sum_i(I_i-r)}\le Ns^2/8$ (the second derivative per term is at most $1/4$). Restrict to $A$, apply Jensen and optimize over $s>0$.

Throughout interpolation $Z\ge p e^{-bT}$. Integrating, then passing to dense grids, gives a bound on $\log(q_{k+1}/q_k)$ of

$$
 \frac{9e^b}{2 b^2}\sqrt{(b-\log p)/2}\ T^{5/2}(2/\zeta^2)^k .
$$

Sum the geometric series, using $\zeta^2>2$, to obtain (1).

## 3. Stretched-exponential upper bound

We bound the probability that the **conditional** chance of future conduction is atypically high. This allows sampling separated times for an upper bound only.

### A one-sided gate inequality

Let $r=199/100$ and let $M_r$ denote the power mean of order $r$ with equal weights. For $x_i\in[0,1]$,

$$
 (H(x)-p)_+\le\zeta\, M_r\big((x_i-p)_+:1\le i\le4\big). \tag{4}
$$

By monotonicity, raise each input below $p$ to $p$. Average the two inputs within each branch. This increases the product on that branch and can only decrease the right side. Write the two new inputs as $p+u,p+v$, with $0\le v\le u\le b$. The left side is at most

$$
 2p^2(u+v)+p(u-v)^2-(4p^2-2p)uv .
$$

If $u>0$, convexity with second derivative at least $r(r-1)u^{r-2}$ on $(0,u]$ gives, for $M=M_r(u,v)$,

$$
 M-(u+v)/2\ge
 \frac{(r-1)(u-v)^2}{8u(M/u)^{r-1}} .
$$

This follows by bounding the Jensen gap of $s^r$ from below by the quadratic gap and from above by $rM^{r-1}(M-(u+v)/2)$. Multiplication by $\zeta$ gives at least $0.495(u-v)^2/(M/u)^{r-1}$. For $v\ge u/4$, use $uv\ge 4(u-v)^2/9$ and $p-(4p^2-2p)4/9<0.495$. Otherwise $M/u\le\sqrt{17/32}$ by the quadratic mean, and $(17/32)^{99/200}<3/4$, so $0.495/(M/u)^{r-1}>p$. This proves (4), including the immediate case $u=0$.

### A stationary predictor

Let $f_k=1_{A_k}$, let $P_t$ be the time semigroup at level $k$ in observation units, and write $Y=P_t f_k$ on a stationary initial configuration. We show, with uniform positive constants,

$$
 \Pr(Y\ge p+b/2)\le C e^{-ct^\alpha},
 \qquad 1\le t\le\zeta^k . \tag{5}
$$

Take $n=\lfloor\log_\zeta t\rfloor$, $m=k-n$. Each of the bottom level-$m$ networks supplies a conditional probability $Y_0$. At the next levels $Y_{j+1}$ has the law of $H$ on four independent copies of $Y_j$. This uses conditional independence of future descendant redraws as well as independence of stationary inputs. Each mean is $p$ and $Y_n$ has the law of $Y$.

Set $S(s)=\sum_{\ell=1}^4 c_\ell s^\ell$, where $c_\ell$ is the fraction of the gate variance at degree $\ell$ in Section 1. All coefficients are nonnegative, their sum is one, $S'(1)=\zeta$ and $c_1=4(p^2)^2=a$. The singleton coefficient for each bit in the orthonormal expansion is $\sqrt{pb}\,p^2$. For independent inputs of mean $p$ and common variance $pb\,s$, multilinearity and orthogonality show that the normalized output variance is $S(s)$. At a single bond the normalized variance of its conditional probability is $e^{-2t/\zeta^k}$. Consequently

$$
 \operatorname{Var}(Y_j)/(pb)= S^{\circ(m+j)}(e^{-2t/\zeta^k}).
$$

The normalized variance at $j=0$ is at most some fixed $s_*<1$. In detail, $D(x)=1-S(1-x)$ satisfies $D(x)\ge\zeta x/(1+C x)$ on $[0,1]$, since it is positive for $x>0$ and $D(x)=\zeta x+O(x^2)$ at zero. Thus reciprocal deficits after $m$ steps are bounded above by $\zeta^{-m}/(1-e^{-2t/\zeta^k})+C/(\zeta-1)$, uniformly bounded since $t/\zeta^n\ge1$ and $t/\zeta^k\le1$. On $[0,s_*]$ we have $S(s)\le \eta s$ for some $\eta<1$ and $S(s)\le as(1+C' s)$. The product of the latter correction factors stays bounded by geometric summability. This proves $\operatorname{Var}(Y_j)\le C'' a^j$.

Define $Z_j=((Y_j-p)_+/a^{j/2})^r$. The variance bound gives $E Z_j\le K$ uniformly. By (4), with four independent copies on the right,

$$
 Z_{j+1}\le \gamma\sum_{i=1}^4 Z_{j,i},
 \qquad \gamma=2^{r-2}<1,
$$

since $\sqrt a=\zeta/2$. There is a fixed $\delta>0$ such that $E e^{\delta Z_j}\le2$ for all $j$. Indeed $Z_0\le1$. If the bound holds at $j$, then $E e^{\delta Z_{j+1}/\gamma}\le16$. The inequality $e^x-1\le x^{1-\gamma}e^x$ for $x\ge0$ and Hölder give

$$
 E e^{\delta Z_{j+1}}-1\le (\delta K)^{1-\gamma}16^\gamma.
$$

Choose $\delta$ sufficiently small once. Repeating the independent-copy bound $l$ times gives $E\exp(\delta\gamma^{-l} Z_n)\le 2^{4^l}$ for $0\le l\le n$.

For clarity, put $y=(b/2)a^{-n/2}$. For all sufficiently large $n$ take $l=\lfloor\log_2(y/L)\rfloor$ where $\delta L^r\ge2\log2$. This is in $[0,n]$ since $1/\sqrt a<2$. Markov's inequality now gives

$$
 \Pr(Z_n\ge y^r)
 \le\exp\{4^l[\log2-\delta (y/2^l)^r]\}
 \le e^{-c y^2}.
$$

Adjusting constants for bounded $n$ and using $a^{-n}\ge a t^\alpha$ gives (5).

### Separated samples

Take $t=T^{1/(1+\alpha)}$ and $J=\lfloor T/t\rfloor$. For fixed $T\ge1$ take $k$ large enough for (5). In bounding the chance of success at times $t,2t,\ldots,Jt$, condition on the full past through the preceding sample. Outside the bad predictor event the next success probability is at most $\theta=p+b/2<1$. The unconditional probability of a bad predictor is bounded by (5) at each step by stationarity. Thus the successive joint probabilities satisfy $u_j\le\theta u_{j-1}+Ce^{-ct^\alpha}$ with $u_0=1$. Since $q_k(T)\le u_J$, the geometric sum gives (2) upon taking the fixed-$T$ limit.

## 4. A time-independent coefficient table

Use the real stationary $L^2$ inner product. At depth $k$, the positive operator opposite the Markov generator is

$$
 L_k=\zeta^{-k}\sum_e (I-E_e),
$$

where $E_e$ averages over a fresh Bernoulli-$p$ bit at $e$. Write $P_1,P_0$ in this section (distinct from the time semigroup in Section 3) for multiplication by the open and closed indicators of the **network**, respectively. Put $K_k=P_1 L_k P_1$ restricted to functions supported on $A_k$. A chain killed at exit has the original diagonal and only the within-set off-diagonal entries. Its finite matrix exponential therefore gives

$$
 q_k(T)=\langle f_k,e^{-TK_k}f_k\rangle
       =\int_{[0,\infty)} e^{-Tx}\,d\mu_k(x).
$$

Here $\mu_k$ is the positive spectral measure of $K_k$ at $f_k$ and has mass $p$. The compression at each generator factor is essential.

### Recursion on words

For a binary word $w=(s_0,\ldots,s_h)$ of order $h$, define

$$
 U_k(w)=\langle 1,P_{s_0} L_k P_{s_1}\cdots L_k P_{s_h}1\rangle.
$$

Order zero is $(b,p)$. At level zero, with $\pi=(b,p)$, the entries are $\pi_{s_0}\prod_{j=1}^h(1_{s_{j-1}=s_j}-\pi_{s_j})$. In particular the order-one matrix is

$$
 pb\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
$$

The following finite instructions **define** a table $U$ without a network-depth parameter. Use the preceding order-zero and order-one entries. For each $h\ge2$ initialize a zero array $R$ on words of order $h$.

* For each nonconstant string $(i_1,\ldots,i_h)\in\{1,2,3,4\}^h$, let $h_i$ be the multiplicity of $i$. Take all quadruples of words $w_i$ of orders $h_i$.
* Start four cursors at the first letters. Record $H$ of the four current letters. At step $j$, advance cursor $i_j$ by one letter and record $H$ again, even when its value stays unchanged.
* For the resulting word $w$, add $\prod_i U(w_i)$ to $R(w)$. After summing, set

$$
 U(w)=R(w)/(\zeta^h-\zeta),\qquad m_h=U(1,\ldots,1). \tag{6}
$$

Also use $m_0=p$ and $m_1=pb$. All these numbers belong to $\mathbb Q(\sqrt5)$.

To verify the recursion, substitute $L_{k+1}=\zeta^{-1}\sum_i L_k^{(i)}$ on the four independent subspaces. Expand each parent projection into the sum of four-bit configuration projections giving that gate value. For a fixed generator string, a child projection must keep its bit unchanged except at steps assigned to that child. This gives the cursor rule with $U_k$, including constant generator strings, divided by $\zeta^h$. For $h\ge1$, the constant strings give exactly $\zeta U_k(w)$ before division. Indeed at fixed other bits, the gate is the identity on the active bit when pivotal. Otherwise the sum over unrestricted active words is $\langle 1,L_k^h1\rangle=0$ for a compatible constant parent word, and there is no contribution for an incompatible word. The sum of pivotal probabilities is $\zeta$. This proves invariance at order one. At every higher order the multiplier $\zeta^{1-h}$ is strictly below one and the other terms involve lower orders only. Induction yields $U_k(w)\to U(w)$. In particular $m_h=\lim_k\int x^h\,d\mu_k(x)$.

### Growth and determinacy

Set $B_k(s)=\sum_{h\ge0}\sum_{|w|=h+1}|U_k(w)|s^h/h!$ for $s\ge0$, where $|w|$ counts letters. This generating function is separate from the comparison sum $B(T)$. These series are entire at finite depth by finite dimensionality. Writing $v=B_k(s/\zeta)-1$, the expansion gives

$$
 B_{k+1}(s)\le 1+\zeta v+6v^2+4v^3+v^4
 \le B_k(s/\zeta)^4 .
$$

In fact the constant strings were summed before taking absolute values. For terms with two or more active children the multinomial number of strings cancels the factorials in the exponential generating functions.

For $0\le s\le 1/64$ we have $B_k(s)\le1+s+16s^2$. At level zero each positive-order absolute sum is $4pb$ because the absolute matrix of $I-E$ is rank one with trace one and is idempotent. Thus $B_0(s)=1+4pb(e^s-1)$. For induction use $\zeta>3/2$, $v\le(7/6)s/\zeta$, $6+4v+v^2\le7$ and $16/\zeta+7(7/6)^2/\zeta^2<16$.

Put $\rho=1/d=\log_\zeta 4$. For $s\ge1/64$, iterate the fourth-power bound $\lceil\log_\zeta(64s)\rceil$ times, or stop on reaching level zero. More explicitly, if there are fewer levels than iterations, use $B_0(u)\le e^u$ at the remaining argument $u\ge1/64$ and $\log B_0(u)\le(64u)^\rho/8$. Otherwise use $B_j(1/64)\le e^{1/32}$. Either way,

$$
 \log B_k(s)\le (64s)^\rho/8 .
$$

In particular substituting $s=h^d/64$ and $h!\le h^h$ gives, for $h\ge1$,

$$
 \int x^h\,d\mu_k(x)\le (80 h^{1-d})^h . \tag{7}
$$

The same bound holds for the limiting moments. The finite measures are tight by the common first moment, and every weak subsequential limit has these moments by uniform integrability from the next moment bound. The moment series divided by factorials converges absolutely for every complex argument by (7). It determines all Laplace transforms by termwise integration, hence determines the measure (equivalently, compare polynomials after the substitution $y=e^{-x}$ on $[0,1]$). Thus for a unique positive measure $\mu$ on $[0,\infty)$,

$$
 q(T)=\int e^{-Tx}\,d\mu(x),\qquad
 \int x^h\,d\mu(x)=m_h.
$$

This proves the asserted analyticity and complete monotonicity.

The logarithmic rate is $\inf\operatorname{supp}\mu$, by upper bounding the integral at the support edge and lower bounding with the mass within any positive distance of it. Equivalently it is $\inf_{T>0}[-\log(q(T)/p)]/T$ by the same bounds. Monotonicity in depth lets us interchange two infima, over $k$ and $T$, giving the infimum of the corresponding finite-level rates. Each such rate is the lowest eigenvalue of $K_k$ because replacing a minimizing unit vector by its absolute value cannot increase the quadratic form (off-diagonal entries are nonpositive), and a nonnegative minimizer has positive overlap with $f_k$. Finally (6) gives $m_2=(3p-1)/5>pb^2$. Hence $\mu/p$ has nonzero variance and its lower edge is strictly less than its mean $b$.

## 5. A positive exponential sum at multiplicative precision

For each $n$ form two $n$-by-$n$ arrays

$$
 G_{il}=m_{i+l},\qquad J_{il}=m_{i+l+1},\qquad 0\le i,l<n.
$$

Take the inner product with matrix $G$, quotienting out its nullspace. Let $X_n$ be the self-adjoint map with form $J$ in that inner product. The table in (3) consists of its distinct eigenvalues $x_{n,j}$ and the squared norms $w_{n,j}$ of the projections of the first coordinate vector onto their eigenspaces. Omit zero weights. These are algebraic data computable from (6) by finite linear algebra. In the polynomial model the inner product is integration against $\mu$ and $X_n$ is multiplication by $x$ followed by orthogonal projection onto polynomials of degree below $n$. This proves well-definedness even in the singular case, and nonnegativity.

The measure $\nu_n=\sum_j w_{n,j}\delta_{x_{n,j}}$ integrates all polynomials through degree $2n-1$ exactly as $\mu$ does. Indeed $X_n^i1=x^i$ for $0\le i<n$. Take scalar products of two such vectors, with at most one extra multiplication between them. The first vector is cyclic. If the space has dimension below $n$, a nonzero polynomial of degree below $n$ vanishes $\mu$-almost everywhere. Then $\mu$ has fewer than $n$ support points and $\nu_n=\mu$ by interpolation. In full dimension there are $n$ distinct nodes by cyclicity. For $e^{-Tx}$ the polynomial interpolating value and first derivative at all $n$ nodes lies below the function on $[0,\infty)$. In fact at a non-node the error is the $2n$-th derivative at an intermediate point times $\prod_j(x-x_{n,j})^2/(2n)!$, by repeated Rolle's theorem. This is nonnegative, so integration gives the lower bound in (3).

For the upper bound, fix $T\ge1$, $n=n(T)$, $L=1024 n^{1-d}$. We construct a polynomial of degree at most $n$ approximating $e^{-Tx}$ in both integrals. Let $W$ be the sum of a Poisson number of independent symmetric signs, with mean count $LT/2$. Its characteristic function is $\exp((LT/2)(\cos u-1))$. With $C_j$ the Chebyshev polynomial $C_j(\cos u)=\cos(ju)$, set

$$
 R(x)=\sum_{|j|\le n}\Pr(W=j)\, C_{|j|}(1-2x/L).
$$

On $[0,L]$ the missing tail bounds the uniform error. For $0\le v\le1$, $\cosh v-1\le v^2$, so exponential Markov with $v=\min(1,n/(LT))$ gives

$$
 \Pr(|W|>n)\le 2\exp\big(-\min(n/2,n^2/(2LT))\big)\le 2e^{-2T}.
$$

Here $n^{1+d}\ge4096 T^2$ and $n\ge4T$. For $x>L$, $|C_j(1-2x/L)|\le(4x/L)^j$ for $j\ge0$, by the hyperbolic cosine formula. Hence $|e^{-Tx}-R(x)|\le2(4x/L)^n$. In either measure the tail integral of this bound is at most $2(320/1024)^n$ by exactness and (7). Subtract the equal integrals of $R$. The total absolute difference is at most $4p e^{-2T}+4(320/1024)^n\le6e^{-2T}$. Since $\nu_n$ has mass $p$ and first moment $pb$, Jensen gives $B(T)\ge p e^{-bT}$, proving (3).

All depth limits above are taken at fixed $T$. The growing order $n(T)$ is used only after the limiting coefficients have been constructed.

## 6. Two small exact certificates

The first six moments from (6), in ascending order, are

$$
 p,\quad 2p-1,\quad (3p-1)/5,\quad (60-41p)/145,\quad
 (224003-12454p)/427025,\quad
 (1512253183+936477399p)/1523198175 .
$$

For $n=3$, $G$ is positive definite by its leading minors. Substitution in $\det(J-sG)$ gives signs $(+,-)$, $(-,+)$ and $(+,-)$ on the respective endpoint pairs

$$
 (0.26120,0.26121),\qquad(1.21906,1.21907),\qquad(3.37569,3.37570).
$$

They bracket all three roots. Using the mass and first moment, the first weight satisfies

$$
 w_{3,1}\ge\frac{1.21906p-pb}{1.21906-0.26120}>0.54 .
$$

Indeed the first node is above $0.26120$ and both others exceed $1.21906$. The lower quadrature inequality of Section 5 applied with this fixed dimension gives $q(T)\ge0.54 e^{-0.26121T}$ for every $T\ge0$, and even $\lambda\le x_{3,1}<0.26121$.

For the value at one, integrate the degree-five Hermite interpolant to $e^{-x}$ with double nodes $0.261,1.219,3.375$ for a lower bound. For an upper bound use the degree-four interpolant with a simple node at zero and double nodes at $0.440,2.449$. The errors have the indicated signs because the nodal products are nonnegative on $[0,\infty)$, the sixth derivative is positive and the fifth negative.

For reproducibility, the [check script](check.py) solves for weights of the interpolation functionals by imposing exactness on successive monomials using the displayed moments. Each derivative datum contributes minus the function value. For each resulting signed coefficient, use the appropriate Taylor bound of degree $59$ or $60$ for $e^{-x}$ at zero, lower or upper respectively by the remainder sign. This gives the outward bounds $0.441165<q(1)<0.441589$. All certificate comparisons use rational arithmetic in $\mathbb Q(\sqrt5)$, including the determinant signs. The [recorded output](check_output.txt) also covers direct finite-chain tests.

## Context

The [proposal and its checks](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868) specify the stationary loss flux. [Alves, Baldasso, Moreira and Teixeira](https://arxiv.org/html/2606.11503v1) prove an endpoint limit in Theorem 4.1 and pose the continuous question in Section 12, Problem 7. [Hammond, Mossel and Pete](https://arxiv.org/abs/1111.6618) relate exit tails to decorrelation and discuss critical planar dynamical percolation. Here (4) uses the particular diamond gate to control the upper tail of a conditional predictor. The proof of persistence and the coefficient construction above are self-contained.
