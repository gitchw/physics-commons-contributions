# The boundary corner law through inverse temperature two

## 1. Result and strategy

Let $\eta$ be a simple closed curve of capacity one with regular analytic arcs and the corners of [PC-91575](https://openrsi.foundation/openrsi-physics/commons/p/PC-091575/). The interior angles are $\pi\alpha_p$, the exterior angles are $\pi\gamma_p$ with $\gamma_p=2-\alpha_p$, and $0<\alpha_p<2$, $\alpha_p\ne1$. Set $h(x)=(x-1)^2/x$, $b=\beta/2$, $a=1/b$, and

$$
L_\beta=\frac{1}{12}\sum_p h(\alpha_p)
 +\frac{(\sqrt b-1/\sqrt b)^2}{4}\sum_p h(\gamma_p).
$$

**Theorem.** For the arclength partition function

$$
Z_{n,\beta}(\eta)=\frac{1}{n!}\int_{\eta^n}
 \prod_{i<j}|z_i-z_j|^\beta\prod_i |dz_i|,
\qquad F_n=\log\frac{Z_{n,\beta}(\eta)}{Z_{n,\beta}(\mathbb T)},
$$

the following bounds hold as $n$ tends to infinity at fixed $\beta$.

$$
\begin{aligned}
0<\beta\le 2 &\quad\Longrightarrow\quad F_n=L_\beta\log n+O(1),\\
2<\beta<\infty &\quad\Longrightarrow\quad
 L_\beta\log n-O(1)\le F_n\le O((\log n)^2).
\end{aligned}
$$

Constants can depend on the entire curve and on $\beta$. In particular the coefficient for a capacity-one square at $\beta=2$ is $1/6$. The upper coefficient for $\beta>2$ remains open here.

The proof has three parts.

1. A holomorphic function of power sums encodes both the interaction and the length element. The circular Jack norm compares its finite-particle integral to a Gaussian norm. Low total degrees give a lower bound at every temperature.
2. We evaluate the Gaussian norm to bounded error using the corner matrix of Johansson and Viklund [JV]. We control the error after summing all powers by working with operator norms strictly below one.
3. For the upper bound we construct an outer contour that moves appreciably only near the prevertices. A polynomial inequality transfers the **original** integral to a weighted integral on this contour. At width $1/n$, the capacity cost and the change in the Gaussian log norm are bounded. Above two we need a wider contour to absorb the finite Jack factors.

All smooth-contour estimates below are finite inequalities. In particular no large-$n$ remainder from a fixed smooth curve is assumed uniform. With no corners, the fixed smooth formula [JV, (1.26)] suffices. Assume henceforth there is at least one corner.

## 2. From circular norms to a Gaussian integral

For an exterior map $f(z)=c z+O(1)$ with $c>0$, define

$$
\log\frac{f(z)-f(w)}{c(z-w)}
  =-\sum_{k,l\ge1} A_{kl}z^{-k}w^{-l},
\qquad B_{kl}=\sqrt{kl}A_{kl},
\qquad \log(f'(z)/c)=-\sum_{k\ge1}d_k z^{-k}.
$$

Thus $d_k=\sum_{i+j=k}A_{ij}$. Write $D=(\sqrt{k}d_k)_k$. Dependence on $f$ is indicated by a subscript when needed. For a real analytic real-valued weight exponent on the parameter circle use the convention

$$
V(t)=V_0+2\operatorname{Re}\sum_{k\ge1}v_ke^{-ikt},
\qquad W=(\sqrt{k}v_k)_k .
$$

Initially $f$ is univalent on an exterior neighborhood of the closed exterior disk. Put $p_k=\sum_j e^{-ikt_j}$ and define the formal symmetric function

$$
\mathcal F=\exp\left\{
 -\frac b2\sum_{k,l}A_{kl}p_kp_l
 +\sum_k\left(\frac{b-1}{2}d_k+v_k\right)p_k\right\}.
\tag{1}
$$

Indeed the sum over distinct pairs equals half the full double sum less half its diagonal. The latter correction combines with the Jacobian to give the factor $b-1$. Taking $|\mathcal F|^2$ and integrating in the circular $\beta$ law gives exactly

$$
\frac{Z_{n,\beta}(f(\mathbb T),V)}{Z_{n,\beta}(\mathbb T)}
 =c^{b n(n-1)+n} e^{nV_0}\ \mathbb E_{n,\beta}|\mathcal F|^2 .
\tag{2}
$$

Here $V$ inserts $\prod_j e^{V(t_j)}$ and the circular expectation is a probability. This cancels the same $1/n!$ on both curves.

Use the stable scalar product in which the $p_k$ are independent complex Gaussians of variance $ak$, meaning $\mathbb E|p_k|^2=ak$ with rotationally invariant law. On monomials this gives squared norm $\prod_k(ak)^{m_k}m_k!$ for multiplicities $m_k$. Expand each weighted homogeneous part of (1), giving $p_k$ degree $k$, in stable orthonormal Jack functions of parameter $a$. Denote the squared moduli of these coefficients by $q_\lambda$. They are independent of $n$. By [JM, (4.3) and Lemma 4.2],

$$
\mathbb E_{n,\beta}|\mathcal F|^2
 =\sum_{\ell(\lambda)\le n}q_\lambda R_n(\lambda),
\qquad
R_n(\lambda)=\prod_{(i,j)\in\lambda}
 \frac{n+1-i+a(j-1)}{n-i+aj}.
\tag{3}
$$

Rows and columns start at one. For the analytic maps the series on the torus converges by expansion in a common radial parameter beyond radius one. Alternatively use orthogonality under simultaneous rotation and Parseval. This use of Jack orthogonality for a quadratic exponential is related to the multiplicative expansion in [G].

Three consequences will be useful.

- For $a\ge1$ every factor is at most one.
- For every $a>0$, $R_n\ge c_a>0$ when $|\lambda|\le n/2$. Indeed each log factor is $O_a(1/n)$ there.
- For $0<a<1$ we have $R_n\le\exp(C_a|\lambda|\log(en)/n)$. In a column of height $h$ the log is bounded by $(1-a)\sum_{i=1}^h(n-i+a)^{-1}$. Its average per box is largest at $h=n$.

Identify a complex sequence with its pair of real and imaginary parts and use the real inner product $\langle u,v\rangle=\operatorname{Re}\sum_k\bar u_k v_k$. Define the real symmetric operator $K_B u=B\bar u$. For Hilbert–Schmidt $B=B^t$ with $\|B\|<1$, and $U\in\ell^2$, put

$$
\begin{aligned}
\mathcal J(B,U)&=-\tfrac12\log\det(I-BB^*)
   +\langle U,(I+K_B)^{-1}U\rangle,\\
U&=\tau D+\sqrt a W,\qquad \tau=\frac{\sqrt b-1/\sqrt b}{2}.
\end{aligned}
\tag{4}
$$

Then $\log\sum_\lambda q_\lambda=\mathcal J(B,U)$. To see this take $p_k=\sqrt{ak}\,\bar x_k$ with standard complex Gaussians. Including their density, the real exponent is $-\langle x,(I+K_B)x\rangle+2\langle U,x\rangle$. The eigenvalues of $K_B$ come in opposite pairs, with magnitudes the singular values of $B$, by squaring and using multiplication by $i$. Completing the square gives (4). More precisely, truncate the variables first. In finite dimension, integrating the Taylor expansion over the independent phases gives the sum of squared monomial norms by Parseval and monotone convergence. These sums increase to the stable norm as variables are added. Each fixed degree stabilizes, and the determinants and inverses converge by Hilbert–Schmidt convergence of the matrices and the strict norm gap. In particular this computation only needs square summability after the cutoffs used below.

## 3. Estimating the Gaussian norm with a sharp frequency cutoff

Write $g$ for the exterior map of $\eta$ with $c=1$, $B=B_g$, $D=D_g$, and $\zeta_p=e^{it_p}$ for the prevertices. The strong Grunsky inequality gives $\|B\|\le\kappa<1$ [JV, (2.5) and Section 4]. Let $P_N$ retain indices $1,\ldots,N$. We prove

$$
\mathcal J(P_N B P_N,\tau P_N D)=L_\beta\log N+O(1).
\tag{5}
$$

### 3.1. Corner data and stability under summable errors

For $\rho=\min(1,\min_p\gamma_p)$, [JV, Theorem 1.7, (4.2)–(4.5)] gives

$$
B_{kl}=\sum_p \zeta_p^{k+l}
 \frac{H_p(\log(k/l))}{\sqrt{kl}}+E_{kl},
\qquad |E_{kl}|\le \frac{C}{\sqrt{kl}\max(k,l)^\rho},
\tag{6}
$$

$$
H_p(x)=\frac{\gamma_p\sin(\pi\gamma_p)}
 {2\pi(\cos(\pi\gamma_p)-\cosh(\gamma_p x))},
\qquad
\widehat H_p(\xi)=
 \frac{\sinh((1-1/\gamma_p)\pi\xi)}{\sinh(\pi\xi/\gamma_p)}.
$$

The error bound follows by multiplying [JV, (1.20)] by $\sqrt{kl}$ and ordering $k,l$. The Fourier convention is $\widehat H(\xi)=\int e^{-ix\xi}H(x)\,dx$. In particular $H_p$ has constant sign, integral $\gamma_p-1$, and $|H_p|+|H'_p|\le C e^{-\rho |x|}$. This implies

$$
|B_{kl}|\le \frac C{\sqrt{kl}}\left(\frac{\min(k,l)}{\max(k,l)}\right)^\rho,
\qquad
D_k=\frac{1}{\sqrt k}\sum_p(\gamma_p-1)\zeta_p^k+O(k^{-1/2-\rho/2}).
\tag{7}
$$

For the second estimate sum (6) along $i+j=k$ after dividing by $\sqrt{ij}$. The error in $k d_k$ is $O(k^{-\rho}\log(ek))$. The main sum for each corner, apart from its phase, is the mesh $1/k$ Riemann sum for $H_p(\log(x/(1-x)))/(x(1-x))$. Its integral is $\gamma_p-1$. At distance $u$ from the nearer endpoint the function and derivative are $O(u^{\rho-1})$ and $O(u^{\rho-2})$. Dropping the two end cells and integrating the derivative bound on the rest gives error $O(k^{-\rho}\log(ek))$.

Use blocks $I_j=[2^j,2^{j+1})\cap\mathbb N$, $j\ge0$, with projections $Q_j$. Write $\|\cdot\|_2$ for Hilbert–Schmidt norm on operators and Hilbert norm on vectors, and set

$$
\mathcal E(A,u)=\sum_{i,j}\|Q_i A Q_j\|_2+\sum_i\|Q_i u\|_2 .
$$

By (7), $\|Q_i B Q_j\|_2\le C2^{-\rho|i-j|}$ and $\|Q_i D\|_2\le C$.

**Stability estimate.** Start with a symmetric Hilbert–Schmidt matrix $A$ and vector $u$ satisfying these two block estimates with any fixed positive decay exponent. Let $A'$ be symmetric with $\mathcal E(A'-A,u'-u)\le M$. If both operator norms are at most a fixed $q<1$, then

$$
|\mathcal J(A',u')-\mathcal J(A,u)|\le C(M+M^2).
\tag{8}
$$

For the determinant, $A'A'^*-AA^*$ has trace norm at most $C(M+M^2)$ by expanding, using $\sup_j\|A Q_j\|_2\le C$ and multiplying Hilbert–Schmidt factors block by block. Interpolate between the two positive products and use the inverse bound $(1-q^2)^{-1}$ in the log determinant derivative.

For the vector term, $x=(I+K_A)^{-1}u$ has uniformly bounded block norms. Indeed the inverse has exponentially decaying operator blocks. Conjugate by the scalar block weights $\exp(\delta\min(|i-j|,R))$ on block $i$ for a fixed center $j$. The change in $K_A$ has norm at most $C\sum_{l\ge0}2^{-\rho l}(e^{\delta l}-1)$ by the row and column sum bound, with $\rho$ replaced by the block exponent if needed. Choose $\delta>0$ small and let $R$ increase. Applying the conjugated inverse to block $j$ proves the assertion. Now $r=u'-u-K_{A'-A}x$ has sum of block norms $O(M)$. Completing the square at $x$ changes the quadratic expression by

$$
2\langle u'-u,x\rangle-\langle x,K_{A'-A}x\rangle
 +\langle r,(I+K_{A'})^{-1}r\rangle .
$$

This proves (8), including the case of constants uniform in $N$.

### 3.2. The determinant

Restrict the sharp cutoff to $M_0\le k\le N$ for a sufficiently large **fixed** $M_0$. Removing the initial rows and columns costs $O(1)$ by (8). On this interval let $S_p$ have entries $H_p(\log(k/l))/\sqrt{kl}$ and let $Z_p$ be diagonal with entries $\zeta_p^k$. Replacing the restricted matrix by $A=\sum_p A_p$, $A_p=Z_p S_p Z_p$, costs $O(1)$ as well. Indeed the sum of the block norms of $E$ on this interval tends to zero as $M_0$ grows, by (6) and summation of $C2^{-\rho\max(i,j)}$. Thus $\|A\|$ stays strictly below one.

Each $S_p$ also has norm uniformly below one for large $M_0$. Identify index $k$ with the unit vector $\mathbf 1_{[k,k+1)}$ in $L^2([M_0,N+1])$, acting by zero on the orthogonal complement. Replace the step kernel by the continuous kernel $H_p(\log(x/y))/\sqrt{xy}$. The sum of Hilbert–Schmidt block errors tends to zero as $M_0$ grows. On dyadic blocks $i,j$ the derivative bound from (6) gives error at most $C(2^{-i}+2^{-j})2^{-\rho |i-j|}$ in that norm. Under $x=e^t$ with the unitary factor $e^{t/2}$ the continuous operator is convolution by $H_p$ compressed to an interval of length $T=\log((N+1)/M_0)$. Its norm is at most $\|H_p\|_1=|\gamma_p-1|<1$. The same block product argument as in (8) therefore compares the two log determinants for each single corner to $O(1)$.

To separate the corners, for $p\ne q$ both $A_p A_q^*$ and $A_p^* A_q$ have bounded trace norm. After removing unitary diagonal factors these are sums of rank-one matrices $u_k v_k^t$ times a nonconstant geometric phase $(\zeta_p/\zeta_q)^{\pm k}$, where $u_k,v_k$ are columns of $S_p,S_q$. Their norms are $O(k^{-1/2})$ and the norms of their successive differences are $O(k^{-3/2})$, by differentiating the kernel in its second argument and summing its squared bound. The differences of the rank-one matrices thus have trace norm $O(k^{-2})$. Abel summation proves the claim. Consequently

$$
I-AA^*=\prod_p (I-A_p A_p^*)+R,\qquad \|R\|_1=O(1),
$$

where $\|\cdot\|_1$ here is trace norm. Indeed every product involving two different adjacent corners has a bounded trace-norm factor. Both sides before adding $R$ have bounded inverses, since the number of corners is fixed. Applying $|\det(I+X)|\le e^{\|X\|_1}$ to the ratio and its inverse separates the log determinants with bounded error.

For completeness let $C$ be full-line convolution by $H_p$, $P$ the interval projection and $q_p=|\gamma_p-1|$. Then $\|(I-P)CP\|_2^2\le 2\int |t||H_p(t)|^2dt$. For $m\ge2$,

$$
\|PC^mP-(PCP)^m\|_1\le C_p m^2 q_p^{m-2}.
$$

Insert $P+(I-P)$ just before the final $C$ in $PC^mP$ and iterate. The factor $PC^{j}(I-P)$ has Hilbert–Schmidt norm at most $j q_p^{j-1}\|[P,C]\|_2$ by the commutator identity, giving the bound. For even $m$ the trace of $PC^mP$ is $T\int\widehat H_p(\xi)^m\,d\xi/(2\pi)$ by Plancherel applied to $C^{m/2}P$. The trace errors are summable in the logarithm. The contribution to the first term of (4) is therefore

$$
-\frac{T}{4\pi}\int_{\mathbb R}\log(1-\widehat H_p(\xi)^2)\,d\xi+O(1)
=\frac{h(\alpha_p)}{12}\log N+O(1).
$$

For the last equality substitute $x=\pi\xi/\gamma_p$ and use [JV, Lemma 4.3] with parameter $\gamma_p-1$. The coefficient is $\gamma_p(\gamma_p-1)^2/[12(1-(\gamma_p-1)^2)]$.

### 3.3. The linear source

On $1\le k\le N$ take $u_p(k)=\zeta_p^k/\sqrt k$ and set $A=P_N B P_N$. Then

$$
\sum_i\|Q_i(K_A u_p-(\gamma_p-1)u_p)\|_2=O(1).
\tag{9}
$$

In fact the error $E$ in (6) has summable blocks and the $u_p$ have bounded block norms. The matching phase leaves, after removing $u_p(k)$, the sum of $H_p(\log(k/l))/l$ for $1\le l\le N$. Its integral over $0<l<\infty$ is $\gamma_p-1$. The tails below $1$ and above $N$ cost $O(k^{-\rho}+(k/N)^\rho)$. The derivative integral on $[1,N]$ and the endpoint terms cost $O(k^{-\rho}\log(ek))$, using $C l^{-2}\min(l/k,k/l)^\rho$ for the derivative. For a different corner the same bound on variation and endpoints suffices by Abel summation. These errors give (9) by geometric summation of the block bounds from the two ends.

Set $x=\sum_p(\gamma_p-1)u_p/\gamma_p$. By (7) and (9), $P_N D-(I+K_A)x$ has summable block norms bounded independently of $N$. Completing the square as in (8) gives

$$
\langle P_N D,(I+K_A)^{-1}P_N D\rangle
=\langle P_N D,x\rangle+O(1)
=\sum_p h(\gamma_p)\log N+O(1).
$$

The cross inner products of different $u_p$ are bounded by the geometric phase. Multiplication by $\tau^2$ and Section 3.2 prove (5).

## 4. The lower bound on the given curve

Take (1) formally for $g$ and $V=0$. Damping each degree $k$ by $e^{-tk}$ corresponds exactly to the capacity-one exterior map $e^{-t}g(e^t z)$. With $R_t=\operatorname{diag}(e^{-tk})$ define

$$
M(t)=\sum_\lambda q_\lambda e^{-2t|\lambda|}
 =\exp\mathcal J(R_t B R_t,\tau R_t D).
$$

For $N=\lfloor1/t\rfloor$, (7) implies
$\mathcal E(R_t B R_t-P_N B P_N,\tau(R_t-P_N)D)=O(1)$.
Indeed the block supremum of the diagonal difference is $O(t2^i)$ below the cutoff, exponentially small in $t2^i$ above it, and bounded on the straddling block. Inserting one such difference at a time and summing the other block index gives the estimate. By (5) and (8),

$$
M(t)\asymp t^{-L_\beta}\qquad (t\downarrow0).
\tag{10}
$$

For fixed $n$ the damped curve integral converges to the original one. The maps converge uniformly, the pair factors are bounded and the Jacobians are dominated near each prevertex by $C(1+|x-t_p|^{\gamma_p-1})$ in angular coordinates, by the corner expansion [L]. This is integrable for every allowed angle. Thus (2)–(3) and monotone convergence of the nonnegative series give

$$
e^{F_n}=\sum_{\ell(\lambda)\le n}q_\lambda R_n(\lambda).
\tag{11}
$$

For a large fixed $A_0$ take $t=A_0/n$. The portion of $M(t)$ with $|\lambda|>n/2$ is at most $e^{-A_0/2}M(t/2)$, hence less than half of $M(t)$ for $A_0$ large enough by (10). Every remaining partition fits and has $R_n\ge c_a$. It follows from (11) that $e^{F_n}\gtrsim n^{L_\beta}$. This argument first takes the boundary limit at fixed $n$. The ensuing comparison only uses stable coefficients.

## 5. An outer contour and an inequality for polynomials

The goal here is to dominate the integral on $\eta$ by one on an analytic curve, with a weight whose mean is small. All constants below are uniform for $0<s<s_0$ and $m=ns\ge1$. Throughout Sections 5–7 the symbol $m$ denotes $ns$. Put $\delta=\min(1,\beta)$ and choose an integer $J$ with $2J\delta\ge 6$. Define

$$
w_{s,p}(x)=\frac{s^2}{s^2+2-2\cos(x-t_p)},\qquad
w_s=\sum_p w_{s,p},\qquad
b_s=\epsilon s\sum_p w_{s,p}^{J}.
$$

Let $H_s$ be holomorphic outside the unit disk, real at infinity, with boundary real part $b_s$. It is the mean plus twice the negative Fourier modes. Set

$$
\phi(z)=z\exp H_s(z),\qquad f=g\circ\phi,\qquad y(x)=f(e^{ix}).
\tag{12}
$$

Here $\epsilon>0$ is sufficiently small and fixed independently of $s$. Then $\log c_f=\log c_\phi=(b_s)_0=O(s^2)$. For $k\ge0$ the exterior coefficients of $H_s$ are bounded by $C\epsilon s^2 e^{-csk}$, and the Fourier coefficients of $w_s$ by $Cs e^{-cs|k|}$. Indeed shifting the integral by a small constant times $s$ in either imaginary direction preserves the bound $C s^2/(s^2+|x-t_p|^2)$ for each $w_{s,p}$, using circular distances. It follows that $\phi$ differs from the identity in derivative by $O(\epsilon)$ throughout $|z|\ge e^{-c's}$ for some $c'>0$. It is bi-Lipschitz there, since two points in this exterior can be joined in it by a path of length at most $\pi/2$ times their separation. In a fixed bounded collar of the circle, $|\phi(z)-z|\le C\epsilon s$.

### 5.1. Geometry and continuation

Write $d(x)=\min_p |x-t_p|$ using circular distance. The curve $\phi(\mathbb T)$ has radius $e^{b_s(x)}$ at angle $\psi(x)=x+\operatorname{Im}H_s(e^{ix})$, with $\psi'=1+O(\epsilon)$ and $|\psi(x)-x|\le C\epsilon s$. It encloses the unit disk, so $f(\mathbb T)$ encloses $\eta$.

We specify the geometric facts used below. The exterior map $g$ extends univalently across the circle away from the prevertices to a collar of width proportional to distance from them. Near $\zeta_p$ use a flattened analytic coordinate $u$, zero at $\zeta_p$, with the exterior locally a half-plane. In a slightly wider sector at the corner the leading term of $g-g(\zeta_p)$ is $c_p u^{\gamma_p}$ with $c_p\ne0$, with smaller order differentiated remainders [L, Theorem 1 and the differentiation statement], [JV, Lemmas 5.2–5.3]. In particular

$$
|g'(z)|\asymp |u|^{\gamma_p-1},\qquad
|g''(z)/g'(z)|\le C/|u|,\qquad
|g(z)-g(z')|\asymp |u-u'|(|u|+|u'|)^{\gamma_p-1}.
\tag{13}
$$

For the last bound choose sector aperture strictly less than $\min(2\pi,2\pi/\gamma_p)$ and greater than $\pi$. For separation bounded below by a fixed fraction of the larger radius use compactness after rescaling and injectivity of the leading power, including when one scaled point tends to zero. At smaller separation use the first derivative and a second derivative bound in a slightly larger sector. Analytic reflection handles regular arcs. Shrinking the collar makes the extension globally injective there and on the exterior together. Otherwise a sequence of colliding pairs would limit to the same boundary point by the original homeomorphism and violate local injectivity or the sector bound.

For $z=re^{ix}$ with $1\le r\le1+c_0$ and $c_0$ small, the distance from $\phi(z)$ to the prevertices is comparable to $r-1+s+d(x)$ up to fixed constants. For $r-1+d(x)$ larger than a sufficiently large multiple of $\epsilon s$ this follows from the displacement estimate. In the remaining region, the real part of $H_s$ on the circle is at least $c\epsilon s$ near that prevertex and its change radially is $O(\epsilon(r-1))$. Thus $\phi(z)$ stays a distance at least $c_\epsilon s$ outside the circle there. By the collar and the bi-Lipschitz bound, $f$ extends univalently to the exterior together with disks of radius $c_1(s+d(x))$ about $e^{ix}$ for a fixed $c_1>0$.

For clarity, the derivative bound for $\phi$ above only gives continuation by $c's$ without further argument. For larger disks away from the prevertices use the rational functions defining $b_s$. As a function of $z=e^{ix}$ each $w_{s,p}^J$ has poles only at $\zeta_p e^{\pm\lambda_s}$, where $2\cosh\lambda_s=2+s^2$. The negative Laurent part is precisely the principal part at the inner pole, since the function vanishes at infinity and the outer principal part has only nonnegative powers on the circle. The coefficients of $(z-\zeta_p e^{-\lambda_s})^{-l}$ in $H_s$ are $O(\epsilon s^{l+1})$ by Cauchy's formula on a circle of radius $s/4$ around that pole. Consequently on the larger disks, taken sufficiently small relative to $s+d(x)$, $|\phi'-1|\le C\epsilon$ and $|\phi-z|\le C\epsilon s$. The disks may equivalently be taken inside a radial collar $r>1-c_2(s+d(x))$ with small $c_2$. This domain has paths of length at most a fixed multiple of chord distance. Indeed lift the endpoints radially to the larger of their radii plus $c_2$ times their angular distance, then join by an arc, using the Lipschitz bound on $d$. For large radii the same path estimate holds since the smaller radius times angular distance and the difference of radii are controlled by the chord. Thus the extension of $\phi$ stays injective by integrating $\phi'-1$. Near $d(x)\lesssim\epsilon s$ choose $c_2$ small compared with $\epsilon$, so that the extended image stays in the allowed domain of $g$. Elsewhere the width follows by taking a small fraction of the available collar at $\phi(e^{ix})$. This proves the assertion, decreasing $c_1$ if needed.

Write $\ell_x=s|f'(e^{ix})|$. In a fixed small neighborhood of a prevertex,

$$
\ell_x\asymp s(s+|x-t_p|)^{\gamma_p-1}.
\tag{14}
$$

On regular parts $\ell_x\asymp s$. In particular there exist $c,C,\nu>0$, uniformly in $s$, such that for $D_{xt}=1+|x-t|/s$,

$$
1+\frac{|y(x)-y(t)|}{\ell_t}\ge c D_{xt}^{\nu},\qquad
\ell_t/\ell_x\le C D_{xt}^{C},\qquad
\ell_x\le C(\ell_t+|y(x)-y(t)|).
\tag{15}
$$

For two points near the same prevertex at angular separation $u\ge s$, (13) makes their chord comparable to $u(s+|t-t_p|+u)^{\gamma_p-1}$. Dividing by (14) gives the first bound with $\nu=\rho$ and also controls $\ell_x$ by the chord, using the estimate with the roles exchanged. For $u<s$ the lengths are comparable. On regular arcs use the corresponding linear estimate, and for points separated by a fixed positive distance use compactness and (14). These facts also give the middle inequality.

### 5.2. A weighted maximum bound

Fix a polynomial $P$ of degree at most $n$ and a parameter $t$. For an integer $K$ to be chosen large, put

$$
M_t=\max_x |P(y(x))|(1+|y(x)-y(t)|/\ell_t)^{-K}.
$$

We claim, for any prescribed $R>0$ by taking $K$ sufficiently large,

$$
\ell_t M_t^\beta\le C_R m\int_0^{2\pi}
 D_{xt}^{-R}|P(y(x))|^\beta |y'(x)|\,dx .
\tag{16}
$$

Let $z_t=f((1+\sigma s)e^{it})$ with $\sigma>0$ small and fixed. Its distance to the contour and its distance to $y(t)$ are both comparable to $\ell_t$. This follows from the univalent disk in Section 5.1 and the Koebe distortion and quarter theorems, also applied on a disk about $(1+\sigma s)e^{it}$ lying outside the unit circle. Hence $|y(x)-z_t|\asymp\ell_t+|y(x)-y(t)|$. By the maximum principle inside the contour,

$$
|P(z)|\le C M_t (|z-z_t|/\ell_t)^K.
\tag{17}
$$

Outside, apply the maximum principle in $|\xi|>1$ to

$$
\xi^{-n}\frac{P(f(\xi))}{(f(\xi)-z_t)^K}
 \left(\frac{\xi-u_t}{1-\bar u_t\xi}\right)^K,\qquad
u_t=(1+\sigma s)e^{it}.
$$

The pole cancels and the last factor has modulus one on the circle. For $1\le|\xi|\le 1+c/n$ with $c$ small compared with $\sigma$, its modulus is bounded below by a positive constant, since $s\ge1/n$. Also $|\xi|^n$ stays bounded there. Thus (17), with another fixed constant, holds in this exterior strip as well.

By univalence in Section 5.1, a physical disk of radius $c'\ell_x/m$ about $y(x)$ lies in the union of the interior, the curve and that strip's image. Indeed use the quarter theorem on a disk of radius $c/n$ about $e^{ix}$ and injectivity of the extension. Equations (15), (17) and Cauchy's estimate bound $|P'|$ on a half-sized disk by

$$
C(m/\ell_x) M_t (1+|y(x)-y(t)|/\ell_t)^K.
\tag{18}
$$

At a maximizing parameter $x_0$, the modulus of $P$ thus stays at least $|P(y(x_0))|/2$ on an arc $|x-x_0|\le c''/n$ by distortion in the parameter disk. That arc has length comparable to $\ell_{x_0}/m$ and $D_{xt}\asymp D_{x_0 t}$. In particular the right side integral in (16), before the factor $C_R m$, is bounded below by

$$
c D_{x_0t}^{-R}(\ell_{x_0}/m)M_t^\beta
 (1+|y(x_0)-y(t)|/\ell_t)^{K\beta}
 \ge c' (\ell_t/m) M_t^\beta
$$

by (15) once $\nu K\beta$ exceeds $R$ plus the exponent in the middle bound of (15). In particular (17) at distance $O(\ell_t)$ from $y(t)$ on the inside gives $|P|\le C M_t$, and (18) at $x=t$ gives a derivative bound $C m M_t/\ell_t$ near $y(t)$.

### 5.3. Restoring the original arclength

Parametrize the original curve by $y_0(t)=g(e^{i\psi(t)})$. If $d(t)\ge C_0 s$ for a sufficiently large fixed $C_0$, writing $D_t=1+d(t)/s$ gives

$$
 |y_0(t)-y(t)|\le C\ell_t D_t^{-2J},
\qquad
\left|\frac{|y_0'(t)|}{|y'(t)|}-1\right|\le C D_t^{-2J}.
\tag{19}
$$

Indeed the radial logarithmic displacement is $b_s(t)\le C sD_t^{-2J}$, $|b_s'(t)|\le C D_t^{-2J}$, and the relative variation of $g'$ is controlled by (13). The tangential reparametrization by $\psi$ is essential here. Both polynomial values are bounded by $C M_t$. If their argument separation is within the disk of (18), integrate the derivative there, and otherwise use the bound on both values. The inequality for powers on a bounded interval with Hölder exponent $\delta$ yields

$$
\big||P(y_0(t))|^\beta-|P(y(t))|^\beta\big|
 \le C M_t^\beta m^\delta D_t^{-2J\delta}.
$$

Outside the small arcs the resulting excess in the original integral is at most
$C m^\delta\int D_t^{-6}\ell_t M_t^\beta\,dt/s$.
Use (16) with $R\ge 8$ and convolution of the two decaying bounds on the circle to majorize this by

$$
C m^{1+\delta}\int (1+d(x)/s)^{-6}
 |P(y(x))|^\beta |y'(x)|\,dx.
$$

For the convolution, at least one of $d(t)$ and $|x-t|$ is at least $d(x)/2$, and the other factor has integral $O(s)$.

On $|t-t_p|\le C_0s$ the original arc has length $O(s^{\gamma_p})=O(\ell_{t_p})$ and lies inside the contour within $O(\ell_{t_p})$ of $y(t_p)$ by (13). Use (17) centered at $t_p$, then (16) with that center. This adds at most the same bound, since $m\ge1$. Altogether, for a sufficiently large fixed $C_*$ and $V=C_*m w_s$,

$$
\int_\eta |P(z)|^\beta |dz|
 \le \int_0^{2\pi}|P(y(x))|^\beta e^{V(x)}|y'(x)|\,dx .
\tag{20}
$$

Indeed $e^V-1\ge V^2/2$ dominates the excess density just obtained. There is no constant multiplying the entire right side. The weight satisfies

$$
nV_0=O(m^2),\qquad |v_k|\le C m s e^{-csk}.
\tag{21}
$$

Apply (20) one variable at a time, holding the others fixed. The polynomial for each variable is the product of its differences from the other $n-1$ points, even when these lie on different curves. Thus

$$
Z_{n,\beta}(\eta)\le Z_{n,\beta}(f(\mathbb T),V).
\tag{22}
$$

## 6. Gaussian cost of the comparison contour

We show uniformly in $s$ that $\|B_f\|\le q<1$ and, for $N=\lfloor 1/s\rfloor$,

$$
\mathcal E(B_f-P_N B P_N,\ D_f-P_N D)=O(1).
\tag{23}
$$

The low frequencies use conformal composition and the high frequencies use the distance to the nearest obstruction to continuation.

### 6.1. Composition and the low frequencies

Use the Dirichlet space on the exterior disk, zero at infinity, with norm squared $\pi^{-1}\int |u'|^2 d^2z$ and orthonormal basis $z^{-k}/\sqrt k$. Composition $u\mapsto u\circ\phi$ has matrix $T$ of norm at most one by change of area, since $\phi$ maps the exterior into itself. It is lower triangular with diagonal $c_\phi^{-k}$. Hence

$$
\|(T-I)P_l\|_2^2\le 2\sum_{k\le l}(1-c_\phi^{-k})\le C s^2 l^2 .
\tag{24}
$$

The same Hilbert–Schmidt bound holds for $P_l(T-I)$ by triangularity. Factoring the two difference quotients and the two derivatives gives the identities

$$
 B_f=B_\phi+T B T^t,\qquad D_f=D_\phi+T D .
\tag{25}
$$

The second identity is coefficientwise, with finite sums in each row. No square summability of $D$ is presumed.

Here are bounds for $\phi$ itself. In $\phi(z)/c_\phi=z+\sum_{j\ge0}c_j z^{-j}$ we have $|c_j|\le C\epsilon s^2 e^{-c s j}$, decreasing $c$ if necessary. To see this, in the weighted coefficient norms with weight $e^{csk}$ the nonconstant part of $H_s$ has sum norm $O(\epsilon s)$ and supremum norm $O(\epsilon s^2)$. Use one supremum and the remaining sum norms in each convolution in the exponential. The difference quotient for $\phi/c_\phi$ minus one now has double coefficients $-c_{k+l-1}$, of weighted sum norm $O(\epsilon)$ and supremum norm $O(\epsilon s^2)$. The power series for the logarithm gives the same estimates for $A^\phi_{kl}$ for small enough $\epsilon$. It follows that

$$
 |(B_\phi)_{kl}|\le C\epsilon s^2\sqrt{kl}e^{-cs(k+l)},\qquad
 |(D_\phi)_k|\le C\epsilon s^2 k^{3/2}e^{-csk}.
\tag{26}
$$

In particular $\|B_\phi\|_2=O(\epsilon)$, so choose $\epsilon$ small enough for $\|B_f\|\le\kappa+C\epsilon=q<1$.

For $u=2^i s\le1$ there is a fixed $\omega>0$ such that

$$
\|Q_i(B_f-B)\|_2+\|Q_i(D_f-D)\|_2\le C u^\omega.
\tag{27}
$$

The terms from (26) are $O(u)$. The term $Q_i(T-I)B T^t$ is $O(u)$ in Hilbert–Schmidt norm by (24). In $Q_i B(T^t-I)$ insert the blocks between the two factors. By (7) and (24) the sum of the bounds is
$C\sum_j2^{-\rho |i-j|}\min(1,2^j s)\le C u^{\rho/2}$.
For $Q_i(T-I)D$ only $j\le i$ contribute, and their bounds sum to $C\sum_{j\le i}2^j s$. This proves (27). Replacing the comparison in (27) by the sharp cutoff costs at most another $C u^{\rho/2}$ by (7), including a bounded error on the straddling block.

### 6.2. High frequencies and a small backward dilation

For $0\le v\le c_3 s$ with a sufficiently small fixed $c_3$, use the map $f_v(z)=e^v f(e^{-v}z)$, of unchanged capacity. By Section 5.1 it is univalent on the exterior and has univalent disks about the circle of radii comparable to $s+d(x)$. We claim

$$
\sum_{k,l\ge1}k |(B_{f_v})_{kl}|^2+\sum_{k\ge1} k |(D_{f_v})_k|^2\le C/s .
\tag{28}
$$

For the vector, distortion on those disks gives $|f_v''/f_v'|\le C/(s+d(x))$ on the circle. Integrating its square and using Parseval gives the estimate. For the matrix write $h_0=f_v$, $z=e^{ix}$, and use the kernel

$$
\mathcal K(z,w)=
 \frac{h_0'(z)h_0'(w)}{(h_0(z)-h_0(w))^2}-\frac1{(z-w)^2}.
$$

Its squared area integral in $|w|>1$ is $O((s+d(x))^{-2})$. In detail, let $r$ be a small fixed multiple of $s+d(x)$ with the disk of radius $4r$ univalent. On $|w-z|\le r$ the difference has a removable singularity and size $O(r^{-2})$, by distortion on the bounding circle and the maximum principle. Outside that disk the second kernel has the asserted squared integral. For the first use the area change $w\mapsto h_0(w)$. The image avoids a disk of radius $c r |h_0'(z)|$ about $h_0(z)$ by the quarter theorem and injectivity on the enlarged domain. Integrating the inverse fourth power proves the estimate. Now the mixed derivative of the log quotient has coefficients $-kl A_{kl}^{h_0}$ on $z^{-k-1}w^{-l-1}$. Parseval in $x$ and exterior area orthogonality in $w$ give exactly the first sum in (28) with normalized measures.

At $v=0$ this gives the high block bound $C(2^i s)^{-1/2}$ for the row and vector when $2^i s>1$. Together with (27), the block row errors for the matrix in (23) are bounded by a sequence $e_i$ decaying geometrically away from $\log_2(1/s)$. By symmetry each double block has Hilbert–Schmidt norm at most $\sqrt{e_i e_j}$. The two geometric sums prove (23).

In particular (21), (23), (5) and (8) imply, when $s=1/n$,

$$
 \mathcal J(B_f,\tau D_f+\sqrt a W)=L_\beta\log n+O(1),
\tag{29}
$$

since $\sum_i\|Q_i W\|_2\le C m$ by (21). We will also need a rougher uniform bound at positive $v$. The coefficients of $B_{f_v}$ and $D_{f_v}$ are those for $f$ multiplied by $e^{v(k+l)}$ and $e^{vk}$ respectively. From (28),

$$
\|B_{f_v}-B_f\|_2^2+\|D_{f_v}-D_f\|_2^2\le C v/s
$$

by $(1-e^{-x})^2\le x$ and symmetry. Decreasing $c_3$ makes $\|B_{f_v}\|\le q'<1$ uniformly. By (23), (7) and (21), with $W_v=(e^{vk}W_k)_k$, we get

$$
 \mathcal J(B_{f_v},\tau D_{f_v}+\sqrt a W_v)
 \le C\big(1+\log(1/s)+m^2\big).
\tag{30}
$$

Indeed $\|B_{f_v}\|_2^2+\|D_{f_v}\|_2^2=O(1+\log(1/s))$, $\|W_v\|_2\le C m$ and (4) has a fixed norm gap. We take $c_3$ smaller than the Fourier decay constant of (21).

## 7. Completing the bounds

When $0<\beta\le2$, use $s=1/n$ in (22). The total log cost from the capacity and mean in (2) is $O(n^2s^2+m^2)=O(1)$. By (3) all the finite norm factors are at most one. Adding all the omitted stable degrees and using (29) proves $F_n\le L_\beta\log n+O(1)$.

When $\beta>2$, take $v=C_a\log(en)/n$ with $C_a$ large enough that $R_n(\lambda)\le e^{2v|\lambda|}$, and $s=v/c_3$. Thus $m=O(\log n)$. For the function (1) of the comparison contour, the sum of $q_\lambda e^{2v|\lambda|}$ over **all** partitions is the exponential in (30), because this is exactly the backward dilation of the stable coefficients. Using (22), then (2)–(3), costs $O(m^2)$ more in the logarithm and proves the stated upper bound. The lower bound in Section 4 applies in both cases.

For $\beta>2$ the bound by the stable norm alone can fail for individual Jack functions. The column $(1^n)$ alone has $R_n=\prod_{j=0}^{n-1}(j+1)/(j+a)$, which grows like a positive constant times $n^{1-a}$. This illustrates the obstruction to using the norm contraction in this range. It gives no counterexample to the proposed corner law.

## References

- [JV] K. Johansson and F. Viklund, [Coulomb gas and the Grunsky operator on a Jordan domain with corners](https://doi.org/10.1007/s00222-026-01417-5), also [arXiv:2309.00308v2](https://arxiv.org/abs/2309.00308v2). We use their coefficient theorem, strong Grunsky bound, Hardy kernels and integral evaluation. Their Conjecture 1.11 is the target.
- [JM] T. Jiang and S. Matsumoto, [Moments of traces of circular beta-ensembles](https://arxiv.org/pdf/1102.4123), Section 4.
- [G] S. M. Gorbunov, [Gessel-Type Expansion for the Circular beta-Ensemble and Central Limit Theorem for the Sine-beta Process for beta at most two](https://arxiv.org/abs/2510.15172). Related use of the Jack norm for multiplicative observables.
- [L] R. S. Lehman, [Development of the mapping function at an analytic corner](https://msp.org/pjm/1957/7-3/pjm-v7-n3-p12-p.pdf), Pacific Journal of Mathematics 7 (1957), 1437–1449.
