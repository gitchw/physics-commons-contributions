# Finite bounds for candidate-list pretty good measurements

## 1. Claims and conventions

Consider the finite-dimensional problem [PC-91387](https://openrsi.foundation/openrsi-physics/commons/p/PC-091387/).
Let $N\ge3$, $2\le k<N$ and $A_i=p_i\rho_i$. For each nonempty list $S$ put

$$
T_S=\sum_{i\in S} A_i,\qquad
E_i(S)=T_S^{-1/2}A_iT_S^{-1/2},\qquad
e(S)=\sum_{i\in S}\operatorname{Tr}A_i(I-E_i(S)).
$$

The inverse vanishes on the kernel. We keep the original weights and recompute every measurement. Write $e=e([N])$ and
$B_k=\binom{N-2}{k-2}^{-1}\sum_{|S|=k}e(S)$.
All statements are homogeneous under a common scaling of the $A_i$.

Factor $A_i=V_i^*V_i$, stack the rows into $V$ and put $G=VV^*$. Use the direct sum of the ranges of the $V_i$ as the label space, so the diagonal blocks of $G$ are positive definite. In particular, redundant zero directions inside individual labels are discarded before counting eigenvalues. Denote block pinching by $\Delta$, its complementary projection by $\mathcal O=I-\Delta$ and the Hilbert–Schmidt norm by $\|\cdot\|_2$. For a principal block compression use the subscript $S$.

**Theorem 1 (two spectral values).** Suppose $G=\lambda(I-\theta Q)$ for an orthogonal projection $Q$, $\lambda>0$ and $0<\theta\le1$. Then

$$
e\le
\left(\frac{1+\sqrt{1-\theta k/N}}{1+\sqrt{1-\theta}}\right)^2 B_k.
\tag{1}
$$

For each $\theta$ this is best possible. Section 2 characterizes equality with $e>0$ under this hypothesis. In particular, the proposed simplex bound holds whenever $G$ has at most two distinct eigenvalues, counting zero if present. This includes $T_{[N]}$ proportional to a projection, by equality of the nonzero spectra of $VV^*$ and $V^*V$. The one-eigenvalue case is trivial. More precisely the dimension of $G$ is $\sum_i\operatorname{rank}A_i$, so a sum $T_{[N]}$ with two distinct **positive** eigenvalues and a redundant family of rows may give three distinct values for $G$.

For a mixed, unequal-prior example, use the Pauli matrices $X,Z$ on a qubit and take $A_1=(I+X/2)/8$, $A_2=(I+Z/2)/8$, $A_3=(2I-(X+Z)/2)/8$. These matrices are positive definite since $(X+Z)^2=2I$. Their traces are $1/4,1/4,1/2$, their sum is $I/2$ and $[A_1,A_2]\ne0$. They fall under (1) with $\theta=1$.

**Theorem 2 (arbitrary spectrum).** No assumption on ranks, priors or commutation is needed. For pairs,

$$
e\le\left[\left(1+\sqrt{1-1/N}\right)^2-\frac{1}{64N^2}\right]B_2.
\tag{2}
$$

For $3\le k<N$ put $u=\sqrt{(N-k)/(N-2)}$. Let $z$ be the unique positive root of

$$
\left(1+\frac{(1+u)(2-u)}{2(N-1)}\right) z^2+(1-u)z=u.
\tag{3}
$$

Then $e\le(1+z)^2B_k$.

Lee and Lami [LL, Appendix D, Prop. 7] obtain the lower bound $(1+\sqrt{1-k/N})^2$ from the regular simplex. Rødgaard [R, Thm. 1.1 and the final remark, “A tighter numerical envelope”] proves strict monotonicity and gives upper bounds. At $k=2$ his squared coefficient is the first term in (2). His stronger interior estimate in that remark has $N/(N-1)$ as the quadratic coefficient in (3). Our coefficient exceeds it by $u(1-u)/(2(N-1))$, giving a strictly smaller positive root. These are uniform improvements for every size asked about. The bounds in Theorem 2 still allow a gap above the simplex. We do not settle PC-91387 for general spectra.

### The Gram representation

For every list, polar decomposition gives $V_S^{\rm row} T_S^{-1/2}(V_S^{\rm row})^*=\sqrt{G_S}$, where $V_S^{\rm row}$ retains the indicated block rows of $V$. The squared Hilbert–Schmidt norm of block $ji$ is $\operatorname{Tr} A_i E_j(S)$. Summing over incorrect labels gives the identity used in [LL, R],

$$
e(S)=\|\mathcal O\sqrt{G_S}\|_2^2.
\tag{4}
$$

This also works when a list loses rank. Every positive block matrix can be realized by taking the block rows of its square root, with a common rescaling for unit total mass. If $B_k=0$, every list root is block diagonal. Squaring and covering every pair gives $e=0$.

## 2. A sharp bound from row moments

Set $\lambda=1$. Define

$$
\phi(x)=1-\sqrt{1-\theta x}=x f(x),\qquad
f(x)=\frac{\theta}{1+\sqrt{1-\theta x}}\quad(0\le x\le1).
$$

The function $f$ is strictly increasing and strictly convex. Indeed the denominator is positive, strictly decreasing and strictly concave, and the reciprocal is decreasing and convex on the positive half-line. For the full root the off-block part is $-f(1)\mathcal O Q$. For a list it is $-\mathcal O\phi(Q_S)$.

Choose a basis diagonalizing each $Q_{ii}$. For a basis vector in label $i$ with diagonal entry $d$ and a list containing $i$, take the spectral probability measure of $Q_S$ at this vector. Let $x$ be the spectral variable. Its mean is $d$ and its variance $v$ is the squared norm of the off-block part of this row of $Q_S$. The contribution of that row to $\operatorname{Tr}(\mathcal O Q_S)\phi(Q_S)$ is $\operatorname{Cov}(x,\phi(x))$. Indeed all same-label entries of the row except its diagonal are zero. For $d>0$, change measure by the density $x/d$ and denote the new expectation by $\mathbb E_*$, with mean $\mathbb E_*x=d+v/d$. Thus

$$
\operatorname{Cov}(x,\phi(x))
=d\,\operatorname{Cov}_*(x,f(x))+v\,\mathbb E_* f(x)
\ \ge\ v f(d+v/d).
\tag{5}
$$

The covariance is nonnegative by taking two independent copies and pairing their differences. The last step uses Jensen's inequality. A row with $d=0$ or $1$ has zero variance and contributes zero.

For a uniform $k$-set conditioned to contain $i$, each other label is present with probability $p=(k-1)/(N-1)$. The full row variance is $d(1-d)$ by $Q^2=Q$, so $\mathbb E v=p d(1-d)$. The map $v\mapsto v f(d+v/d)$ is convex for $0\le v\le d(1-d)$, by monotonicity and convexity of $f$ (or by two differentiations in the interior). Conditional averaging of (5) therefore gives at least

$$
p d(1-d) f\big(p+(1-p)d\big).
$$

We need the following weighted mean over all rows, with $w=\sum d(1-d)=\|\mathcal O Q\|_2^2$,

$$
\sum d^2(1-d)\ \ge\ w/N .
\tag{6}
$$

To see it, write $Q=BB^*$ with $B$ an isometry on the range coordinates and set $D_i=B_i^*B_i$ using block rows. Then $\sum D_i=I$ and the nonzero eigenvalues of $D_i$ are those of $Q_{ii}$. For each $i$,

$$
\sum_{j\ne i}D_j^2\ \succeq\ \frac{(I-D_i)^2}{N-1}
$$

by expanding the sum of the squares of $D_j-(I-D_i)/(N-1)$. Test against $D_i$ and sum in $i$. This gives $\sum d^2(1-d)\ge\sum d(1-d)^2/(N-1)$, which is (6). No simultaneous diagonalization is used.

Assume $w>0$, as otherwise all errors vanish. Write $p_2=kp/N$. Sum the conditional estimates, multiplying by the probability $k/N$ of inclusion. Jensen's inequality with weights $d(1-d)/w$, (6) and $p+(1-p)/N=k/N$ yield

$$
\mathbb E_S\operatorname{Tr}(\mathcal O Q_S)\phi(Q_S)
\ \ge\ p_2 w f(k/N).
$$

By Cauchy–Schwarz the left side is at most
$\sqrt{p_2 w}\sqrt{p_2 B_k}$, since each pair is retained with probability $p_2$. Hence $B_k\ge w f(k/N)^2$, while $e=w f(1)^2$. This proves (1). It is at most the conjectured coefficient because
$\sqrt{1-\theta k/N}\le\sqrt{1-k/N}+\sqrt{1-\theta}$.

### Sharpness and equality within Theorem 1

Let $J_N$ denote the all-ones matrix. For $Q=J_N/N$ every compression has just one nonzero eigenvalue $k/N$, so $\phi(Q_S)=f(k/N)Q_S$. Equality holds. At $\theta=1$ this is precisely the known simplex example. At $0<\theta<1$ it gives a nonsingular Gram matrix.

Conversely, equality with $w>0$ requires equality in the final weighted Jensen estimate. Since $p<1$ and $f$ is strictly convex and increasing, every $d$ with $0<d<1$ must equal $1/N$. Directions with $d=0$ or $1$ are eigenvectors of $Q$ and split off locally. On the remaining space, refactor the remaining projection as $BB^*$ as above. Each $D_i\preceq I/N$ and $\sum_i D_i=I$, hence all $D_i=I/N$. Each $\sqrt N B_i$ is an isometry onto its remaining label space since $B_iB_i^*=I/N$ there. Independent unitary basis changes on the labels therefore give $Q=(J_N/N)\otimes I$ on the remaining space. This form, together with any allowed local summands, suffices by direct sum additivity of (4).

## 3. Reduction used for Theorem 2

This section records the compression step from [R, “From random lists to a deterministic interpolation”] and the trace identities from [R, “A weighted trace identity”]. We include the argument to specify precisely what enters the improvements. All subsequent products of matrices are in the displayed order.

Put $D=\Delta G$, $K=G-D$, $H=\sqrt D$, $F=\sqrt G$, $t=(k-2)/(N-2)$ and $G_t=D+tK$. On the label spaces chosen in Section 1, $H>0$ by construction. Define the self-adjoint map $\Omega_H(X)=(HX+XH)/2$ on matrices. Its inverse preserves positivity and block diagonality by the formula

$$
\Omega_H^{-1}(X)=2\int_0^\infty e^{-vH}X e^{-vH}\,dv.
$$

This follows by differentiation. Set $Z=(\sqrt{G_t}-H)/t$ for $t>0$ and $Z=\Omega_H^{-1}(K)/2$ for $t=0$. The latter is the continuous limit by differentiating the square map at $H>0$. In particular $\Delta Z=0$ at $t=0$.

**Compression [R].** With $a=\|\mathcal O Z\|_2^2$ one has $a\le B_k$.

Here are details. For $A\succeq0$, $0<s<1$ and label projection $P_i$ let

$$
J_i(A)=[A,P_i],\qquad
m_s(A,X)=s\operatorname{Tr}X^*AX+(1-s)\operatorname{Tr}X^*XA,
$$

$$
Q_s(A,J)=\sup_X\big(2\operatorname{Re}\operatorname{Tr}J^*X-m_s(A,X)\big).
$$

In an eigenbasis of $A$ the supremum sums $|J_{ab}|^2/(s\lambda_a+(1-s)\lambda_b)$, with a simultaneous zero contributing zero for the commutators used here. For $x,y\ge0$ with $x+y>0$,

$$
\int_0^1\frac{2\sqrt{s(1-s)}}{\pi(sx+(1-s)y)}\,ds
=\frac1{(\sqrt x+\sqrt y)^2}.
$$

For example, with $s=(1+\cos v)/2$, $\alpha=(x+y)/2$, $\beta=(x-y)/2$ the integral becomes $(2\pi)^{-1}\int_0^\pi\sin^2 v/(\alpha+\beta\cos v)\,dv$. For $\alpha>|\beta|>0$ division and $\int_0^\pi dv/(\alpha+\beta\cos v)=\pi/\sqrt{\alpha^2-\beta^2}$ (half-angle substitution) give $(\alpha-\sqrt{\alpha^2-\beta^2})/(2\beta^2)$. The constant case is direct and a zero endpoint follows by monotone convergence. Consequently

$$
\|\mathcal O\sqrt A\|_2^2
=\tfrac12\sum_i\int_0^1\frac{2\sqrt{s(1-s)}}{\pi}Q_s(A,J_i(A))\,ds.
$$

Indeed the eigenvalue differences in $J_i$ turn into differences of roots, and each off-block entry occurs in two commutators.

Test the list supremum with $(\mathcal O X+t\Delta X)_S$, also when $i$ is absent (its list projection is then zero). Divide the expected objective by $p_2=k(k-1)/(N(N-1))$. The linear term becomes the full one with $J_i(G)$. The quadratic cost becomes

$$
m_s(G_t,X)-(1-t^2/p)m_s(D,\Delta X),\qquad p=(k-1)/(N-1).
$$

In the first trace the labels of $G_{ab}X_{bc}X_{ac}^*$ contribute a factor $t$ if all three differ and $1$ if $a=b\ne c$. With $a\ne b$ and $c$ equal to one of them the attenuation of one diagonal block gives $t$. Three equal labels give $t^2/p$. The adjoint trial gives the second trace. Since $t^2\le p$, taking the supremum lower bounds the normalized expected list value by $Q_s(G_t,J_i(G))$. For $t>0$ this equals $Q_s(G_t,J_i(G_t))/t^2$. At $t=0$ the integrated half-sum in a block eigenbasis of $H$ is $\sum_{a,b}|K_{ab}|^2/(h_a+h_b)^2$ with $h_a$ the eigenvalues of $H$. Both cases give $a\le B_k$.

### Remainder and pinching

Set $Y=H+Z-F$, $M=\Delta Y$, $U=\mathcal O Y$, $d=\|M\|_2^2$ and $r=\|U\|_2^2$. For $t>0$ one has
$G_t-((1-t)H+tF)^2=t(1-t)(F-H)^2\succeq0$.
Monotonicity of the positive square root yields $Y\succeq0$, including the limit at zero. For any $Y\succeq0$, $Y\preceq N\Delta Y$ by Cauchy–Schwarz applied to the sum of the $N$ vectors $\sqrt Y P_i v$. Testing against $Y$ gives $r\le(N-1)d$. The identity
$HZ+ZH+tZ^2=K$ gives

$$
(F+Y)^2=F^2+(1-t)Z^2,\qquad
r+d+2\operatorname{Tr}FY=(1-t)\|Z\|_2^2 .
\tag{7}
$$

If $a=0$, $G$ is block diagonal by squaring for $t>0$, or from the Sylvester equation at zero. We henceforth take $a>0$.

## 4. Strict improvement for $3\le k<N$

Here $0<u=\sqrt{1-t}<1$. Use $L=-\Delta Z$, $\ell=\|L\|_2^2$, $T=\Omega_H^{-1}(L)$, $W=Y+uZ$ and $w=\|\mathcal O W\|_2^2$. As $uH\preceq\sqrt{G_t}$ and $(\Delta\sqrt{G_t})^2\preceq\Delta G_t=H^2$, we have
$0\preceq L\preceq H/(1+u)$, so $0\preceq T\preceq I/(1+u)$. The pinched square inequality follows by pinching the square of the off-block part.

We use the following balance from [R],

$$
d+w=(1+u)\operatorname{Tr}TY^2+\operatorname{Tr}(I-T)W^2
+\frac{u^2(1+u)}{1-u}\ell .
\tag{8}
$$

Indeed $t\Delta Z^2=2\Omega_H(L)$ and $\Delta((Z-Y)^2)=2\Omega_H(L+M)$ by $\Delta F^2=H^2$. Testing against $T$ gives $t\operatorname{Tr}TZ^2=2\ell$ and $\operatorname{Tr}T(Z-Y)^2=2\ell+2\operatorname{Tr}LM$. Expand
$W^2=(1+u)Y^2+u(1+u)Z^2-u(Z-Y)^2$
and use $\Delta W=M-uL$ to obtain (8).

**Improvement.** Because $T$ is block diagonal, the first two terms on the right of (8) together are at least

$$
\operatorname{Tr}T M^2+\operatorname{Tr}(I-T)(M-uL)^2
+\frac{u}{1+u}w
\ \ge\ ud-\frac{u^3}{1-u}\ell+\frac{u}{1+u}w .
\tag{9}
$$

For the second inequality apply
$\|A-B\|_2^2\ge u\|A\|_2^2-u\|B\|_2^2/(1-u)$
to $A=M\sqrt{I-T}$ and $B=uL\sqrt{I-T}$. This retains both diagonal costs even when the blocks fail to commute. Substitution into (8) gives

$$
u^2\ell\le (1-u)^2 d+\frac{1-u}{1+u}w.
$$

Use (7), $\operatorname{Tr}FY\ge0$, and $\mathcal O F=\mathcal O Z-U$ to get

$$
r+u(2-u)d\le u^2a+\frac{1-u}{1+u}w,\qquad
w=(1+u)r+u(1+u)a-ue.
$$

Eliminating $w$ gives

$$
(1-u)e+(1+u)r+(1+u)(2-u)d\le(1+u)a.
\tag{10}
$$

If $e>a$ write $x=\sqrt{e/a}-1$. Then $r\ge x^2 a$ by the triangle inequality, and $d\ge r/(N-1)$. Inserting these into (10) gives the inequality in (3) with $x$ on the left and $\le$ in place of equality. The left side increases for $x\ge0$, so $x\le z$. For $e\le a$ the conclusion is immediate. Compression finishes this case.

## 5. A uniform gap at the pair endpoint

Here $t=0$. Rescale to $a=\|Z\|_2^2=1$ and retain $Y,M,U,d,r$ from Section 3. Define

$$
A=H-F=Y-Z,\qquad T=\Omega_H^{-1}(M),\qquad R=\Omega_H^{-1}(F).
$$

These weights are specific to this section. Since $M=H-\Delta F\succeq0$, we have $0\preceq T\preceq I$. Also $R\succeq0$, $\Delta R=I-T$, and pinching gives $R\preceq NI$. Expanding $A^2$ and using $HZ+ZH=K$ gives $A^2=2\Omega_H(Y)$. By self-adjointness,

$$
\operatorname{Tr}T A^2=2d,\qquad b:=\operatorname{Tr}R A^2=2\operatorname{Tr}FY=1-\|Y\|_2^2\ge0 .
\tag{11}
$$

Put $h=\sqrt{1-1/N}$, $s=1/h$, $c=1+s$ and define two more nonnegative quantities

$$
g=Nd-\|Y\|_2^2,\qquad v=\|Z+sU\|_2^2 .
$$

Since $e=\|Z-U\|_2^2$ and $r=h^2(1-b)-g/N$, expansion gives the exact deficit

$$
(1+h)^2-e=(1+h)h b+\frac{1+h}{Nh}g+h v.
\tag{12}
$$

The earlier pair estimate follows by dropping all three terms. We show that they cannot all be small. Suppose the left side is at most $\delta=1/(64N^2)$. Then $b\le\delta$, $g\le N\delta/2$, $v\le2\delta$ and $d=(1-b+g)/N\ge1/(2N)$. In particular,

$$
b\le d/(32N),\qquad g\le d/64,\qquad v\le d/(16N).
\tag{13}
$$

Define $C=cY-sM$, so $C-A=Z+sU$. For a positive weight $J$, $\sqrt{\operatorname{Tr}J C^2}=\|C\sqrt J\|_2$. By the triangle inequality, (11) and (13),

$$
q:=\operatorname{Tr}R C^2\le(\sqrt b+\sqrt{Nv})^2<d/6,\qquad
\operatorname{Tr}T C^2\le(\sqrt{2d}+\sqrt v)^2<5d/2 .
\tag{14}
$$

The scalar comparisons use $(1/\sqrt{96}+1/4)^2<1/6$ and $(\sqrt2+1/\sqrt{48})^2<5/2$.

### Controlling the pinching defect

Factor $Y=BB^*$ and denote the label projections by $P_i$. Let $D_i=B^*P_i B$, $P=B^*B=\sum D_i$. This $P$ need not be a projection. We have $\sum_i\operatorname{Tr}D_i^2=d$ and $\operatorname{Tr}P^2=\|Y\|_2^2$, so

$$
\sum_i\|D_i-P/N\|_2^2=g/N .
\tag{15}
$$

First, with $T$ block diagonal and $0\preceq T\preceq I$,

$$
\left|\operatorname{Tr}T(Y^2-NM^2)\right|
=\left|\sum_i\operatorname{Tr}(B^*P_i T P_i B)(P-ND_i)\right|
\le \sqrt{N d g}.
\tag{16}
$$

Indeed $0\preceq B^*P_i T P_i B\preceq D_i$, and the Hilbert–Schmidt norm is monotone on positive matrices. Let $\kappa=c^2(N-1)+1$. Expanding $C^2$ under this block-diagonal weight gives
$\operatorname{Tr}T C^2=\kappa\operatorname{Tr}T M^2+c^2\operatorname{Tr}T(Y^2-NM^2)$.
Since $1\le s\le5/4$, $2\le c\le9/4$, (13)–(16) give

$$
\kappa\operatorname{Tr}T M^2
\le (5/2+2\sqrt N/3)d
< (3N/2)d\le \kappa d/2 .
$$

Here $81/128<2/3$, $5/2+2\sqrt N/3<3N/2$ for $N\ge3$, and $\kappa\ge4N-3$. Thus

$$
m:=\operatorname{Tr}R M^2=d-\operatorname{Tr}T M^2\ge d/2 .
\tag{17}
$$

Second, use the possibly non-block-diagonal weight $R$. Put $p=\operatorname{Tr}R Y^2$, $K_0=\sqrt R B$ and $Q_i=\sqrt R P_i B$. The key estimate is

$$
\left|\operatorname{Tr}R Y M-p/N\right|
=\left|\sum_i\operatorname{Tr}(Q_i^*K_0)(D_i-P/N)\right|
\le\sqrt g\,(pm)^{1/4}.
\tag{18}
$$

For the equality, expand $M=\sum P_iBB^*P_i$ and $\sum Q_i=K_0$. For the bound, the squared norms of the first factors sum to

$$
\sum_i\|Q_i^*K_0\|_2^2
=\operatorname{Tr}(\sqrt R Y\sqrt R)(\sqrt R M\sqrt R)
\le N\sqrt{pm}.
$$

In fact $\|\sqrt R Y\sqrt R\|_2^2\le N\|Y\sqrt R\|_2^2=Np$ by $R\preceq NI$, and likewise for $M$. Use Cauchy–Schwarz and (15) to get (18). This argument accommodates complex off-diagonal blocks without assigning a sign to the mixed trace.

### Contradiction

Expansion with the real part of (18) gives

$$
q\ge s^2m+c(c-2s/N)p-2cs\sqrt g\,(pm)^{1/4}.
$$

We have $c(c-2s/N)\ge(1+s)(1+s/3)\ge s^2$, $2c/s\le4$ and $g/m\le1/32$. Put $x=(p/m)^{1/4}$. Then

$$
\frac{q}{s^2m}\ge 1+x^4-\frac34 x\ge\frac7{16}
$$

by $4x\le3+x^4$. This forces $q\ge7d/32>d/6$, contradicting (14). Thus the deficit in (12) exceeds $\delta$ under the normalization $a=1$. Restoring $a$ and applying compression gives (2), including the zero case.

## References and limits

- [LL] K.-Y. Lee and L. Lami, [Sharp pairwise reduction for quantum hypothesis testing](https://arxiv.org/pdf/2609.28440), v1, Appendix D, in particular (D2)–(D6), Proposition 7 and Remark 8. The pair inequality follows from (D2).
- [R] R. B. Rødgaard, [Strict monotonicity of universal candidate-list constants for quantum state discrimination](https://raw.githubusercontent.com/FSD-roedgaard/fsd-research/eae163b3d3db884fabc7e0426cba7885360cd984/papers/candidate-list-discrimination/main.tex), source pinned at eae163b3d3db884fabc7e0426cba7885360cd984. We use its compression, positive remainder and balance, and compare to its final strengthened inequality.
- [C25](https://openquantumproblems.com/p/C25) distinguishes the remaining finite question from the hierarchy.
- M. Kolli, [The sharp constant for reducing quantum state discrimination to pairs](https://hexagonmath.org/pdf/2612.08558v1), v1, Section 6. Its small-error construction compares the full PGM to **optimal** pair tests. It does not give the same denominator as (2).

The exact universal constants outside Theorem 1 remain undetermined here. The proof only claims finite dimension. All estimates are analytical.
