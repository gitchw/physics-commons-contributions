# How often could two angular orders of a clamped disk coincide?

## Result

Write $W_n=I_n'J_n-I_nJ_n'$ and let $w_{n,p}$ denote its $p$-th **positive** real zero, indexed from one. Throughout, $m\ge0$ and $d\ge1$ are integers, $k=m+d$, and $b=\lfloor(d-1)/2\rfloor$. We count each angular order once, without counting both sine and cosine.

**Theorem 1 (all gaps).** For each $1\le l\le b$ there is a unique candidate $X_l(m,d)$ given by a tridiagonal eigenvalue crossing below. A coincidence $w_{m,p}=w_{k,q}=x$ requires $l=p-q$ in that range and

$$
x=X_l(m,d),\qquad
(m+1)\sec(l\pi/d)<x<k\sec(l\pi/d).
$$

In particular, a fixed pair shares at most $b$ positive zeros over its **entire** radial spectra. The candidate test becomes sufficient upon checking the single additional equation $W_m(X_l)=0$.

**Theorem 2 (sparsity).** Fix any $d\ge3$. As $M$ grows, the number of pairs $(m,x)$ with $0\le m\le M$, $x>0$ and $W_m(x)=W_{m+d}(x)=0$ is

$$
O_d\big(\log\log(3+M)\big).
$$

More precisely, for some $\epsilon_d>0$ and every sufficiently large $T$, there are at most four coincidences **per radial index drop** $l$ with $T\le m+d/2\le T^{1+\epsilon_d}$. Constants need not be uniform in $d$.

**Theorem 3 (finite exclusions).** No two different orders share a root in $0<x\le512$. Also, the spectra for orders $0,\ldots,39$ are pairwise disjoint for every $x>0$. This part uses the integer certificate in [check.py](check.py).

None of these statements asserts that the exceptional set of Theorem 2 is empty or finite. The gap restrictions $d=1,2$ are known from Lvovsky and Mangoubi, Theorem 4.1. Mangoubi and Rosenblatt exclude triples of orders. We use their second-order recurrence in a symmetric normalization. The new counting argument uses a proved estimate for polynomials at $\pi$ and needs no conjecture about Bessel values. See the [source list](README.md).

## 1. The spectral parameter and the signs

With $\omega=x^2>0$, the plate equation factors into the Helmholtz and modified Helmholtz equations. Indeed the projections $(1\mp\Delta/x^2)u/2$ give the two regular components. In angular order $n$ the regular radial factors are $J_n(xr)$ and $I_n(xr)$. The two boundary rows at $r=1$ give determinant $xW_n(x)$. The frequency is $x^2$, the plate eigenvalue is $x^4$, and the map is injective on this positive ray. At zero the clamped energy identity gives $\int |\Delta u|^2=0$, hence only the zero function by the Dirichlet condition.

Use the ordinary and modified Bessel recurrences, with all functions evaluated at $x$. They give

$$
W_n=I_{n+1}J_n+I_nJ_{n+1},\qquad
W_{n+1}=I_nJ_{n+1}-I_{n+1}J_n,\qquad
(xW_n)'=2xI_nJ_n.
$$

The last identity follows from the two differential equations. The $I_n$ are positive by their series. At a zero of $W_n$, $J_n$ cannot vanish, by uniqueness for its differential equation. Thus the root is simple and $W_{n+1}=-2I_{n+1}J_n$ has sign opposite to $W_n'$. In particular adjacent orders cannot vanish together.

For completeness, $W_n$ is positive near zero. Between consecutive positive zeros of $J_n$ the function $xW_n$ is strictly monotone and at these endpoints $W_n=-I_nJ_n'$ has opposite signs. There is exactly one $W_n$ root there and none before the first $J_n$ root. Infinitely many $J_n$ zeros follow also by Sturm comparison for $\sqrt{x}J_n(x)$, whose equation has coefficient $1-(n^2-1/4)/x^2$ bounded below by $1/2$ eventually.

Put $r_j=I_{j+1}/I_j$ and $U_j=W_j/I_j$. For $j\ge1$ one obtains

$$
U_{j-1}+U_{j+1}=Q_j U_j,\qquad
Q_j=\frac{1}{r_j}-r_{j-1}=\frac{2j}{x}\frac{r_{j-1}}{r_j}.
\tag{1}
$$

Indeed $U_{j-1}=J_j+J_{j-1}r_{j-1}$ and $U_{j+1}=J_{j+1}/r_j-J_j$. Substitute $J_{j-1}=2jJ_j/x-J_{j+1}$ and $1/r_{j-1}=2j/x+r_j$. This is also the normalization of Mangoubi and Rosenblatt's Theorem 3.1.

Each $r_j$ is strictly increasing in $x$ and lies in $(0,1)$. Its Riccati equation is $r_j'=1-(2j+1)r_j/x-r_j^2$. It starts as $x/(2j+2)$, below the positive nullcline, which is strictly increasing from zero to one with initial slope $1/(2j+1)$. First contact from below is impossible. Also $r_j>r_{j+1}$ by their initial slopes and the strictly larger derivative for $r_j$ at any putative contact. Since $r_j=x/(2(j+1)+xr_{j+1})$, this implies $(j+1)r_j>jr_{j-1}$. Thus $Q_j$ is strictly decreasing by the difference in (1), with

$$
\frac{2j}{x}<Q_j(x)<\frac{2(j+1)}x .
\tag{2}
$$

For each bounded range of $x>0$, all high enough orders have positive $W_n$. In fact $J_n>0$ for $0<x\le n$, $n\ge1$, by $(xJ_n')'=(n^2/x-x)J_n$ and its initial sign. Let $V_n(x)$ count sign changes of $W_n,W_{n+1},\ldots$ at a point where none is zero. At an internal zero the neighboring signs are opposite by (1), so the variation across its two incident edges stays one. At a zero of the first term the first edge gains one variation as $x$ increases, by the derivative sign above. Simultaneous zeros have disjoint incident edge sets. Consequently $V_n$ counts the roots of $W_n$ below $x$, starting from zero. In particular $V_n-V_{n+1}$ is zero or one. Together with absence of adjacent common zeros this gives

$$
w_{n,p}<w_{n+1,p}<w_{n,p+1}.
$$

The ground state therefore comes only from $w_{0,1}$ and is simple. A first root in a higher sector is not assumed to be the ground state.

## 2. From two boundary zeros to one finite matrix

For $d=1$ there is nothing left to check. For $d\ge2$, use the $(d-1)$-square real symmetric tridiagonal matrix $H(x)$ with diagonal $Q_{m+1},\ldots,Q_{k-1}$ and off-diagonals $-1$. At a common root the interior vector of $U$ is a nonzero null vector. Conversely, if $W_m=0$ and $H$ is singular, its null vector has nonzero first component and scales to match $U_{m+1}$. Equation (1) then forces $W_k=0$.

The eigenvalues in increasing order are simple by the same initial-value argument. Each decreases strictly by (1) and the min-max principle. All start positive as $x$ tends to zero. At infinity they tend to $-2\cos(l\pi/d)$ for $l=1,\ldots,d-1$, by the discrete sine basis. Hence exactly the first $b$ cross zero, once each. Denote the crossings by $X_l$. Comparing the diagonal with the two scalar bounds $2(m+1)/x$ and $2k/x$ in (2) proves the strict bounds in Theorem 1.

At $X_l$ the interior null vector has $l-1$ sign changes, omitting zero entries. To see this, normalize its first component to one. Its entries are successive leading determinants starting with the empty determinant and ending with the leading block of size $d-2$. That block strictly interlaces $H$ by ordinary interlacing and the determinant recurrence, which forbids shared roots of consecutive characteristic polynomials. So it has $l-1$ negative eigenvalues. Elimination counts these by sign changes of the leading determinants, since the pivots are consecutive ratios. Any zero intermediate determinant has opposite neighbors and can be handled by an arbitrarily small diagonal shift.

When the endpoints vanish, evaluate $V_m-V_k$ just to the right. The first edge contributes one, the last contributes zero since $W_{k-1}$ has the sign of $W_k'$, and internal variations contribute $l-1$. Therefore $p-q=l$. This proves Theorem 1.

## 3. A phase condition for a collision

Fix $d$ and $l$ as in Theorem 1, and write

$$
a=d/2,\quad t=m+a,\quad \beta=l\pi/d,\quad c=\cos\beta,\quad
s=\sqrt{1-c^2},\quad h=\sqrt{1+c^2}.
$$

We will show that each sufficiently large collision on this branch supplies an **integer** $N$ satisfying

$$
N=\alpha t+\rho+\frac{\gamma}{t}+\frac{\gamma_2}{t^2}
 +\frac{\gamma_3}{t^3}+O(t^{-4}),
\tag{3}
$$

where the constants depend only on the branch and

$$
\alpha=\frac{\tan\beta-\beta}{\pi},\qquad
\rho=\frac{B(c)+s/h}{\pi}+\frac{l}{2},\qquad
\gamma=\frac{c(d^2s^2-4-c^2)}{6\pi s^3}.
\tag{4}
$$

Here $B(u)=\tfrac12\arcsin(u^2)$. In particular $\gamma>0$ since $d\sin(\pi/d)\ge3\sin(\pi/3)$ by monotonicity of $\sin v/v$ on $(0,\pi/2)$. The number $\pi\gamma$ is nonzero algebraic. Both properties will matter.

### 3.1. Local phase with controlled remainders

For a single order $n$ put $u=n/x$, $S=\sqrt{1-u^2}$, $H=\sqrt{1+u^2}$ and $f(u)=S-u\arccos u$. Uniformly for $u$ in any compact subinterval of $(0,1)$, a zero of $W_n$ satisfies, for some integer $N_n$,

$$
\pi N_n = x f(u)+B(u)+A(u)/x+\sum_{j=2}^5 A_j(u)x^{-j}
 +O(x^{-6}),
\quad
A(u)=-\frac{3+2u^2}{24S^3}+\frac{u^2}{2S H^2}.
\tag{5}
$$

The higher coefficients are smooth. We give details because the first correction and uniformity affect the counting bound.

Use the Debye expansions for $I_n$ and $I_n'$ (DLMF 10.41.3, 10.41.5, 10.41.10–11) at $z=x/n$. Their quotient is

$$
I_n'/I_n=H-\frac{1}{2xH^2}+O(x^{-2})
$$

with an expansion to every fixed order in $1/x$. In fact the first relative correction is $(V_1-U_1)(u/H)/n$ with $(V_1-U_1)(p)=(p^3-p)/2$.

For $J_n$ we detail the uniform version of the oscillatory expansion (compare DLMF 10.19.6–7). Write $\xi=xf(u)-\pi/4$ and $D=(3+2u^2)/(24S^3)$. Then $J_n$ and $J_n'$ are $\sqrt{2/(\pi xS)}$ times the real parts of the following two expressions, respectively, to arbitrary fixed order with further smooth coefficients.

$$
e^{i\xi}\left(1-iD/x+O(x^{-2})\right),\qquad
e^{i\xi}\left(iS(1-iD/x)-\frac{1}{2xS^2}+O(x^{-2})\right).
$$

Indeed, integrate $\exp(ix(\sin v-uv))$ on the circle with measure $dv/(2\pi)$, inserting amplitude $i\sin v$ for the derivative at fixed $n$ (DLMF 10.9.2). The two stationary points are uniformly separated and nondegenerate. Their contributions are conjugate. Outside fixed small moving neighborhoods, repeated integration by parts gives arbitrary power savings, with boundary terms canceling by integrality of $n$. Near $v_0=\arccos u$ take the increasing variable $w$ defined by $\sin v-uv=f(u)-w^2/2$. Taylor inversion gives

$$
v-v_0=w/\sqrt S-u w^2/(6S^2)+O(w^3),\qquad
\sqrt S\,dv/dw=1-\frac{u w}{3S^{3/2}}+D w^2+O(w^3).
$$

After extracting the Gaussian factor the quadratic moment is $-i/x$. The extra quadratic term from $i\sin v$ times the normalized Jacobian, beyond $iS$ times that Jacobian, is $-i w^2/(2S^2)$. These give the displayed coefficients. For the remainder, use smooth cutoffs equal to one near the critical points. Fourier inversion of the compactly supported amplitude against the quadratic exponential multiplies its Fourier transform by $\exp(i\zeta^2/(2x))$ after the common Gaussian factor is removed. This identity follows by Gaussian regularization. Taylor expansion through degree five in $1/x$ has integrated error bounded by a constant times $x^{-6}$ times the absolute twelfth Fourier moment. This moment is uniformly bounded by repeated integration by parts, since the cutoffs and changes of variable have uniformly bounded derivatives on the chosen neighborhoods.

Thus $W_n/I_n$ after division by the positive leading scale has the form $\operatorname{Re}(e^{i\xi}Z)$ to the stated accuracy, with complex amplitude

$$
Z=(H-iS)(1-iD/x)+\frac{1}{2x}(S^{-2}-H^{-2})+O(x^{-2}).
$$

Keep all terms through $x^{-5}$. The leading modulus is $\sqrt2$, so taking the argument of the truncated amplitude is smooth for large $x$. Adding $\pi/2$ to the resulting cosine phase gives the sine phase in (5), since $\pi/4-\arctan(S/H)=B(u)$ and the extra argument correction is $S(S^{-2}-H^{-2})/(4x)$. At a zero the sine is $O(x^{-6})$, proving (5) without dividing by $J_n$.

### 3.2. Matching the two orders

At a shared root $x=X_l$ write $v=t/x$. Theorem 1 gives $v=c+O(1/x)$, so (5) applies to $v\mp a/x$. Subtract the higher-order phase from the lower one. The leading difference tends to $d\arccos c=l\pi$, so $N_m-N_k=l$ exactly for large $m$. Dividing the difference by $d$ gives

$$
\beta=\arccos v-\frac{B'(v)}x
 -\frac{A'(v)+a^2 f'''(v)/6}{x^2}+O(x^{-3}).
\tag{6}
$$

Here $f'=-\arccos v$, $f''=1/\sqrt{1-v^2}$ and $f'''=v/(1-v^2)^{3/2}$. The smooth truncated phase difference in (5) divided by $d$ extends smoothly to $1/x=0$ by cancellation. Its derivative in $v$ there is $-1/s$. The implicit function theorem and the mean value theorem therefore give a smooth branch in $1/x$ approximating $v$ with error $O(x^{-6})$. Equivalently substitute $1/x=v/t$ before applying these theorems. No derivative of an unknown asymptotic remainder is needed.

With primes now evaluated at $c$, write $v=c+\delta/x+\eta/x^2+O(x^{-3})$. Equation (6) yields

$$
\delta=-sB'=-c/h,\qquad
\eta=-s\left(\frac{c\delta^2}{2s^3}+B''\delta+A'+\frac{a^2 c}{6s^3}\right).
$$

The average phase is

$$
\pi(N_m-l/2)=xf(v)+B(v)+\frac{A(v)+a^2 f''(v)/2}{x}
 +O(x^{-2}).
$$

Subtract $tf(c)/c$ before expanding. The constant left over is $B(c)-s\delta/c=B(c)+s/h$. The coefficient of $1/x$ is

$$
-\frac{s}{c}\eta+\frac{\delta^2}{2s}+B'\delta+A(c)+\frac{a^2}{2s}
=A(c)+\frac{s^2}{c}(B''\delta+A')+\frac{2a^2}{3s}
=\frac{d^2s^2-4-c^2}{6s^3}.
$$

For the final simplification use $B'=c/(sh)$, $B''=(1+c^4)/(s^3h^3)$ and (5). Substituting $1/x=v/t$ and adding back $\pi l/2$ gives (3)–(4) for the integer $N=N_m$. The smooth branch above supplies the expansion through $t^{-3}$ with error $O(t^{-4})$, since even the leading phase loses only one power when inserting the approximation to $v$.

## 4. Five lattice points and an invariant of a conic

We prove the following counting lemma directly. It is the step that turns a phase asymptotic into a restriction on **exact** coincidences.

**Lemma.** Suppose $t$ runs through a translate of the integers and there is at most one point per $t$. Suppose the ordinates $N$ are integers and (3) holds with fixed real coefficients, $\gamma>0$ and $\pi\gamma$ algebraic. For some $\epsilon>0$ there are at most four such points in $[T,T^{1+\epsilon}]$ for all sufficiently large $T$.

**Proof.** Write $L=T^\epsilon$ with $\epsilon$ small, to be specified by inequalities below. In estimates, constants can depend on the fixed expansion. Subtract the affine part and scale by an area-preserving map,

$$
u=t/T,\qquad v=T(N-\alpha t-\rho).
$$

Each point $P_i=(u_i,v_i)$ lies within $O(1/T)$ vertically of $P_i^*=(u_i,\gamma/u_i)$, with $1\le u_i\le L$. The comparison curve is a hyperbola. We need to control how well five points determine it, even when some of the $u_i$ are close.

**Triangles.** In the original coordinates the smooth part of (3) has second derivative $2\gamma/t^3+O(t^{-4})$, hence at least $\gamma/(TL)^3$ throughout this interval for large $T$. For three distinct abscissas the second divided difference is at least half this bound. The error from the remainder in (3) contributes $O(T^{-4})$ to that divided difference since distinct $t$ differ by at least one. Take $3\epsilon<1$. No three points are collinear. The signed doubled area of each triangle is an integer, because differences of the original coordinates are integral and the change of variables has determinant one. Its absolute value is at least one. Replacing the points by $P_i^*$ changes it by $O(L/T)$. Thus every comparison triangle has absolute doubled area at least $1/2$.

**Conic coefficients.** Suppose there are five points. For any five positions form the five rows

$$
(1,u_i,v_i,u_i^2,u_i v_i,v_i^2).
$$

Take the six signed maximal minors as the coefficient vector of a quadratic $F$ in that basis. Write $F=(1,u,v)C(1,u,v)^{\mathsf T}$ with $C$ symmetric, and let $D$ be its lower right $2$ by $2$ block. Define

$$
P=64(\det C)^2,\qquad Q=-64(\det D)^3 .
$$

Both numbers are integers for the transformed points. Indeed in the original integer coordinates $(m,N)$ both $2C$ and $2D$ have integer entries. Translation by the shift in $t$, the shear, and the reciprocal scalings preserve the two determinants. To check the normalization, under an affine substitution with linear part $A$ of determinant one, the row basis transforms by a six-by-six matrix $R$ of determinant one. Its diagonal blocks in increasing degree have determinants $1,\det A,(\det A)^3$. The last identity follows by expanding the three quadratic monomials. The signed minor column transforms by $R^{-1}$, as seen by appending an arbitrary sixth row and expanding its determinant. Thus the polynomial transforms by inverse substitution exactly, with no scale factor. Congruence by the inverse affine matrix on homogeneous coordinates and by $A^{-1}$ on the quadratic part preserves the determinants as claimed.

For the comparison points the coefficient of $uv$ has absolute value

$$
|\lambda|=\gamma^3
 \frac{\prod_{i<j}|u_j-u_i|}{\prod_i u_i^2}.
$$

Indeed delete the $uv$ column, multiply row $i$ by $u_i^2$ and use the ordinary Vandermonde determinant. In particular the polynomial is $\lambda(uv-\gamma)$ by rank five. The doubled area of a comparison triangle on indices $i,j,k$ has magnitude

$$
\gamma\frac{|(u_j-u_i)(u_k-u_i)(u_k-u_j)|}{u_i u_j u_k}.
$$

The product over all ten triangles equals $\gamma|\lambda|^3$, so $|\lambda|$ is bounded below by a positive constant independent of $T,L$. For this polynomial $\det C=\lambda^3\gamma/4$ and $\det D=-\lambda^2/4$. Hence $Q^*=\lambda^6$ is bounded away from zero and $P^*/Q^*=4\gamma^2$.

**Arithmetic obstruction.** Both $P$ and $Q$ are fixed polynomials of degree at most $60$ in the ten coordinates, by the bounds $10$ for each minor and six for the products of minors. The coordinates are $O(L)$, so

$$
|P|+|Q|=O(L^{60}),\qquad
|P-P^*|+|Q-Q^*|=O(L^{60}/T).
$$

If $60\epsilon<1$, we have $Q\ne0$ and $|P-4\gamma^2 Q|=O(L^{60}/T)$.

We use Waldschmidt's **Corollary 3.2** in [Transcendence measures for exponentials and logarithms](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C5635244FCFA72CC15E5DFA69FFB568E/S1446788700021431a.pdf/div-class-title-transcendence-measures-for-exponentials-and-logarithms-div.pdf#page=8). For each fixed degree bound $r$, a nonzero integer polynomial of degree at most $r$ and height at most $H\ge16$ has absolute value at $\pi$ at least $C_r H^{-K_r}$ for positive constants depending only on $r$. This is the fixed-degree consequence of the stated measure linear in $\log H$.

Put $z=4(\pi\gamma)^2$, a positive algebraic number. For its integer minimal polynomial $g$ of degree $r$ consider

$$
Q^r g(P X^2/Q).
$$

This is a nonzero integer polynomial, even when $P=0$ since $g(0)\ne0$. Its degree is at most $2r$, its height $O(L^{60r})$. At $X=\pi$ one has $|P\pi^2/Q-z|=O(L^{60}/(T|Q|))$. Since $g(z)=0$ and $g'$ is bounded near $z$, the polynomial value is $O(L^{60r}/T)$. Waldschmidt's bound gives a lower bound of a positive constant times $L^{-60rK_{2r}}$. Now choose

$$
0<\epsilon<\frac{1}{60r(1+K_{2r})}.
$$

This meets all preceding restrictions and yields a contradiction as $T$ grows. This proves the lemma.

For fixed $d$, Theorem 1 gives at most one point per $m$ on each of the finitely many branches. Apply the lemma with the minimum of their positive exponents. Starting at a sufficiently large $T_0>1$, iterate $T_{i+1}=T_i^{1+\epsilon_d}$. Their logarithms form a geometric progression, so $O_d(\log\log(3+M))$ intervals suffice to reach $M+d/2$. The finitely many smaller $m$ contribute a bounded number by Theorem 1. This proves Theorem 2.

## 5. Integer verification over a bounded range and an infinite tail

Here the proof is completed by running [check.py](check.py), whose full [output](check_output.txt) is included. Only integer operations affect the certificate.

**Endpoint counts.** For $x=p/q>0$, start at $n=\lceil x\rceil+48$. Both $r_n$ and $z_n=J_{n+1}/J_n$ belong to $(0,1)$. For the latter, the power series gives $z_j\sim x/(2(j+1))$ as $j\to\infty$ at fixed $x$ by factoring out the leading term. Then $z_{j-1}=1/(2j/x-z_j)$ propagates $(0,1)$ down to $n$ because $j>x$. The signs of both $J_n$ and $W_n$ are positive by Section 1. Propagate the two enclosures down to order zero using

$$
z_{j-1}=(2j/x-z_j)^{-1},\qquad
r_{j-1}=(2j/x+r_j)^{-1}.
$$

The code stores bounds as integers in units $1/B$, $B=2^{88}$. For an interval $[l,h]/B$ of $z_j$, the next scaled endpoints before outward rounding are $pB^2/(2jqB-pl)$ and $pB^2/(2jqB-ph)$. A denominator interval meeting zero causes failure. For $r_j$ the plus sign reverses the endpoint roles. Integer floor and negated floor of the negative give outward rounding for either sign. The denominator sign determines the successive $J$ signs. The sign of $W_{j-1}$ follows from that of $J_{j-1}$ and $z_{j-1}+r_{j-1}$, again requiring strict separation from zero.

By Section 1 the sum of the $V_n$ counts all roots over all orders below $x$, with a common root counted once per order. This sum equals the sum of $j$ over sign-changing edges $(j-1,j)$, since each edge enters exactly $j$ variations. Start the count at zero at the left endpoint $0$, excluding it. Bisect any interval with count difference at least two. Every positive endpoint is certified free of roots. The run isolates 32,625 roots up to $512$ using 47,255 positive endpoints, with maximum bisection depth 32. A shared root could never be isolated in a leaf of count one.

**Separate endpoint audit.** At the even integer cutoff $R=512$, expand $J_m,I_m$ directly, stripping the common positive factor $(R/2)^m/m!$. The unsigned summands are $(R^2/4)^n/(n!(m+1)_n)$ with rising factorial, alternating for $J_m$. Through $n=2R$ accumulate each pair over its common denominator. Every later absolute term ratio is below $1/2$, so adding and subtracting the last included term bounds both sums. In the two products giving $W_m$ the stripped factors and denominators coincide. Interval multiplication recovers all necessary signs independently at $R$, confirming the same total.

**Infinite tail.** For $x\ge R$, (2) puts $RH(x)$ strictly below the tridiagonal matrix with diagonal $2(j+1)$ and off-diagonals $-R$. For each $0\le m<k\le39$, its negative eigenvalue count is $b$. The code checks this by counting sign changes from the empty determinant $1$ through the leading determinants, each new one being $2(j+1)$ times the preceding one minus $R^2$ times the one before that (initialize the missing determinant by zero). No pivot vanishes. Thus all $b$ crossing eigenvalues are already strictly negative and the others always stay positive. This excludes every higher root for these 780 pairs and proves Theorem 3.

**Negative tests.** The program requires rejection of an unresolved $W$ sign, a denominator interval meeting zero, an insufficient cutoff, and the attempted extension of the same comparison to order 40. The last failure concerns the comparison only and gives no evidence for a collision.
