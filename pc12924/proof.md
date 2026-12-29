# Strict decrease of filled relativistic Coulomb densities on expanding intervals

## 1. Statements and scope

Write $t=\gamma>0$, $y=tr$, and
$$
 f_{\#,t}(y)=\pi t^{-3}\rho_\#(y/t).
$$
The normalization includes both spins. We use the spatial diagonal of the **full bound projection**, traced in the original spin space. In particular the Brown–Ravenhall diagonal is taken after embedding into four components. The overall factor $\pi$ simplifies the formulas. Write $f_0$ for the same $\pi$ times the two-spin density of $S=p^2/2-1/|x|$ below zero.

**Theorem A (Furry, arbitrary coupling).** For $0<t<1$ put $u=\sqrt{1-t^2}$. Then
$$
 -f'_{F,t}(y)\ \ge\ \tfrac14[-g_u'(y)]>0\quad(0<y\le1),
 \qquad
 g_u(y)=\frac{4^u}{\Gamma(2u+1)}y^{2u-2}e^{-2y}.
 \tag{1}
$$
Here $g_u$ is the filled ground level. In addition $y^{2-2u}f_{F,t}(y)=A_t-B_t y+O_t(y^2)$ with $A_t,B_t>0$ and a differentiable remainder of derivative $O_t(y)$. Section 4 gives the coefficients and the exact leading truncation error of the full series on compact radial intervals, including its derivative.

**Theorem B (all three models).** For every $0<a<1/2$ and $0<b<1$, there is a $t_0(a,b)>0$ such that simultaneously for Chandrasekhar, Brown–Ravenhall and Furry,
$$
 \lim_{t\downarrow0}\ \sup_{t^a\le y\le t^{-b}}
 \left|\frac{f'_{\#,t}(y)}{f_0'(y)}-1\right|=0,\qquad
 f'_{\#,t}(y)<0\quad(t<t_0,\ t^a\le y\le t^{-b}).
 \tag{2}
$$
In particular for Furry the two intervals join, giving strict decrease on $0<r\le t^{-1-b}$ at sufficiently small $t$. We make no assertion of global monotonicity or of a counterexample. In (2) approaching zero refers to the scaled variable. The lower physical radius $t^{a-1}$ still grows.

The two proofs use different estimates. Theorem B uses the known Dirac spectrum but needs none of the bounds from Theorem A. Sections 2–4 use exact Coulomb levels. Sections 5–9 work directly with spectral projections across the accumulation threshold. See [sources](sources.md) for the spectral inputs. Throughout, $C$ denotes a finite constant that can change between estimates.

## 2. An exact pair and its spatial derivative

Use the sign convention of Frank, Merz and Siedentop [FMS, (4.28)–(4.37)]. Let $k=|\kappa|\ge1$,
$$
 s=\sqrt{k^2-t^2},\quad h=(n^2+2ns+k^2)^{1/2},\quad
 E=(n+s)/h,\quad q=t/h,\quad z=2qr=2y/h.
$$
For each $n\ge1$ include both $\kappa=\pm k$. For $n=0$ include **only** $\kappa=k$. Each has multiplicity $2k$. A normalized radial column $(G,F)$ in measure $dr$ contributes $2k(G^2+F^2)/(4\pi r^2)$ after the magnetic sum. Indeed each of the two spinor spherical-harmonic sums is rotation invariant and integrates to $2k$. The radial equations are
$$
 rG'=\kappa G+[(1+E)r+t]F,\qquad
 rF'=-\kappa F+[(1-E)r-t]G.                               \tag{3}
$$
Here primes in (3) refer to $r$. Define
$$
 D_j=\Gamma(j+2s+1)/j!,\qquad
 \phi_j(z)=e^{-z/2}z^s L_j^{2s}(z)/\sqrt{D_j},\qquad \phi_{-1}=0.
$$
Put $c^2=(h+\kappa)/(2h)$ and $d^2=(h-\kappa)/(2h)$, taking nonnegative roots. The column is
$$
 G=\sqrt{q(1+E)}(c\phi_n-d\phi_{n-1}),\qquad
 F=-\sqrt{q(1-E)}(c\phi_n+d\phi_{n-1}).                     \tag{4}
$$
For verification set $A=c\phi_n,\ B=d\phi_{n-1}$. Equation (3) becomes
$$
 zA'=(n+s-z/2)A-(h+\kappa)B,\qquad
 zB'=(h-\kappa)A+(z/2-n-s)B.
$$
These identities follow by comparing coefficients in
$L_j^\alpha(z)=\sum_{i=0}^j(-z)^i\binom{j+\alpha}{j-i}/i!$
and using $h^2-k^2=n(n+2s)$. For $n=0$ the second equation holds because $h=\kappa$. Laguerre orthogonality gives $\int_0^\infty\phi_i\phi_j\,dz=\delta_{ij}$ for nonnegative indices, directly by integrating Rodrigues' formula $L_j^\alpha=z^{-\alpha}e^z(d/dz)^j(e^{-z}z^{j+\alpha})/j!$ by parts. Thus (4) has unit norm. The $r^s$ branch has finite Coulomb energy at zero. By the distinguished-domain property in [FMS, §4.1.2] each radial eigenstate has finite Coulomb energy. Two independent solutions of (3) have a constant nonzero determinant because its coefficient matrix has trace zero. They cannot both have finite Coulomb energy, by Cauchy–Schwarz in $dr/r$. This identifies (4) with the distinguished eigenstates in the spectrum of [FMS, (4.35)] and [MS, Lemma 1].

Write $f_{kn}$ for the sum of these contributions in scaled units and $D=(y/2)\partial_y$. In the following two identities $X=\phi_n$, $Y=\phi_{n-1}$,
$$
 m=E\sqrt{n(n+2s)}/h,\qquad T=(k^2E-y)/h .
$$
The common positive factor is $k/(hy^2)$. One obtains
$$
 \frac{hy^2}{k}f_{kn}=X^2+Y^2-2mXY,\quad
 \frac{hy^2}{k}Df_{kn}=T(X^2-Y^2)-(X^2+Y^2-2mXY).           \tag{5}
$$
In fact before summing, the half logarithmic derivative of the spatial expression is proportional to $\kappa(G^2-F^2)+2rGF-(G^2+F^2)$ by (3). In the signed sum the first term gives $k^2 E(X^2-Y^2)/h$ after division by $2q$, and the second gives $-y(X^2-Y^2)/h$. The last subtraction comes from the volume factor. The single $n=0$ level obeys the same formula with $Y=0$.

For $k=1$, $0<y\le1$, one has $|E-y|\le1$ and $1-m^2\ge 1/h^2$ because $n(n+2s)=h^2-1$. Hence $T^2+m^2\le1$. The matrix in the second expression of (5) has largest eigenvalue $-1+\sqrt{T^2+m^2}\le0$. All the $k=1$ pairs decrease weakly there, and $f_{10}=g_u$.

## 3. Controlling all higher angular momenta

For $n\ge1$ write $M_j^\alpha(z)=L_j^\alpha(z)/L_j^\alpha(0)$, and put
$$
 M=M_{n-1}^{2s}(z),\quad V=M_{n-1}^{2s+1}(z),\quad
 W=zV/(2s+1),\quad l=n/(n+2s),\quad C_0=n(n+s)/h^2 .
$$
The series gives $M_n^{2s}=M-W$, and $(X,Y)$ equals $(M-W,\sqrt l\,M)$ times $e^{-z/2}z^s\sqrt{D_n}/\Gamma(2s+1)$. The crucial cancellation is
$$
 J=1+l-2C_0=\frac{2(n+s)k^2}{(n+2s)h^2}.
$$
Define, also for $n=0$,
$$
 B_{kn}=\frac{2k^3\,4^s}{\Gamma(2s+1)^2 h^3}\,
 \frac{(n+s)\Gamma(n+2s)}{\Gamma(n+1)h^{2s}} .             \tag{6}
$$
In particular $B_{k0}=4^s/[k^{2s}\Gamma(2s+1)]$. For $n\ge1$, division of the second form in (5) by its constant normalization $J$ gives
$$
 \frac{Df_{kn}}{B_{kn} y^{2s-2}e^{-z}}=
 \left(s-1-\frac{s y}{k^2 E}\right)M^2
 +\frac{-2(T-1+C_0)MW+(T-1)W^2}{J}.                       \tag{7}
$$
For $n=0$ the right side is simply $s-1-y/k$.

Suppose $k\ge2$, $y\le1$. The alternating series for each normalized polynomial above has successive absolute ratios $(j-i)z/[(i+1)(2s+1+i)]$ or smaller, bounded by $2/(2s+1)<1$. Thus $0\le W\le M\le1$. Moreover
$$
 h^2(T-1+C_0)=(k^2-s)n+(s-1)k^2-hy\ge0
$$
since $h\le n+k,\ k^2-s\ge1,\ (s-1)k\ge1$. If $T\le1$ both terms in the numerator in (7) are nonpositive. If $T>1$, use $W^2\le MW$. In either case
$$
 Df_{kn}\le B_{kn} y^{2s-2}e^{-2y/h}(k-1-y/k).              \tag{8}
$$

Here are explicit estimates for the sum. For $s\ge1$, $x=n+s$,
$$
 \Gamma(x+s)/\Gamma(x+1-s)\le x^{2s-1}.
$$
Indeed at fixed $x$ the logarithm of the quotient minus $(2s-1)\log x$ is concave for $s\ge1/2$ while the arguments are positive. Its second derivative is $\psi'(x+s)-\psi'(x+1-s)\le0$ by the decreasing function $\psi'(w)=\sum_{j\ge0}(w+j)^{-2}$ (Euler's limit formula for $\Gamma$). It vanishes at $1/2$ and $1$. Therefore the last fraction in (6) is at most one. Also
$$
 \sum_{n\ge1}\frac{2k^3}{h^3}\le
 2k^3\int_0^\infty\frac{dx}{(x^2+2sx+k^2)^{3/2}}
 =\frac{2k^2}{k+s}.
$$

Divide (8) by $-Dg_u=B_{10}y^{2u-2}e^{-2y}(1-u+y)$. Since $s-u\ge k-1$, $1-u+y\ge(2-u)y$ and $\Gamma(2u+1)\le2^u$ by log convexity, we can use
$$
 \frac{\Gamma(2u+1)}{4^u(2-u)}\le\frac12
$$
(the chord bound $2^{-u}\le1-u/2$). For $k\ge2$, $y^{2k-3}(k-1-y/k)$ is increasing up to $1$, as is $\exp(2y-2y/h)$. Consequently the combined upper bound for the ratio at a given $k$ is
$$
 \frac{e^2}{2}\frac{4^s}{\Gamma(2s+1)^2}
 (k-1-1/k)\left(2e^{-2/k}+\frac{2k^2}{k+s}\right).          \tag{9}
$$
For $k=2$ set $w=2s\ge 2\sqrt3>3+9/20$. Log convexity extrapolated from $\Gamma(3),\Gamma(4)$ gives $\Gamma(1+w)\ge6\cdot3^{w-3}$, so $4^s/\Gamma(2s+1)^2\le(2/9)^{29/20}<23/200$. The parenthesis in (9) is below $3$ since $2/e<3/4$ and $8/(2+\sqrt3)<9/4$.
For $k\ge3$, $2s\ge2k-1/2$. The same argument from $2k-1,2k$ bounds the gamma quotient in (9) by $4^k/[(2k-1)!^2(2k-1)]$. The parenthesis is at most $k+3$ since $s\ge k-1$. With
$$
 H_k=\frac{(k+3)(k-1)4^k}{[(2k-1)!]^2(2k-1)}
$$
one has $H_{k+1}/H_k<1/100$ for $k\ge3$ by cancellation. Thus (9) summed over $k\ge2$ is less than
$$
 \frac{15}{4}\left(\frac32\frac{23}{200}+\frac{100}{99}H_3\right)
 <\frac34 .
$$
Here $8/3<e<2.72$ suffices, immediately from its series. Combining with the lowest channel proves (1) once termwise differentiation is justified.

## 4. Summability, the cusp and the full-shell tail

For $n\ge1$ the first form of (5) becomes
$$
 f_{kn}=B_{kn}y^{2s-2} H_{kn}(y),\qquad
 H_{kn}=e^{-2y/h}\big(M^2-2b_{kn}yMV+c_{kn}y^2V^2\big),        \tag{10}
$$
where
$$
 b_{kn}=\frac{(ns+k^2)(n+2s)}{(n+s) k^2 h(2s+1)},\qquad
 c_{kn}=\frac{2(n+2s)}{(n+s) k^2(2s+1)^2}.
$$
Use $H_{k0}=e^{-2y/k}$. Both coefficients in (10) are bounded uniformly since $h\ge k,n$ and $s\le k$. For complex $|y|\le R$, each normalized polynomial is bounded by $\sum_{i\ge0}(2R)^i/(i!)^2$ by the finite series. All derivatives of $H_{kn}$ are uniformly bounded on a fixed disk by using a slightly larger disk.

For $k=1,n\ge1$ the last fraction in (6) is bounded by $6$ by log convexity,
$\Gamma(n+2s+1)/\Gamma(n+1)\le[(n+1)(n+2)]^s$, and $h\ge n$. For $k\ge2$ use the bound one above. Since $h\ge(n+k)/\sqrt2$, the bounds give
$$
 B_{kn}\le \frac{C k^3 4^s}{\Gamma(2s+1)^2(n+k)^3}.           \tag{11}
$$
The $k=1,n=0$ case is immediate. The factorial bound in Section 3 absorbs every fixed exponential and power of $k$. Thus the series and all derivatives converge normally on compact subintervals of $(0,\infty)$, which validates (5)–(9) for the full projector. In fact a local branch of the powers gives real analyticity.

An explicit, deliberately coarse bound is available at **every** cutoff $N\ge1$. For $0<\eta\le1\le R$ and $\eta\le y\le R$, put $Z_R=e^{6(R+1)}(1+2(R+1))^2$. Then
$$
 |f_{F,t}-f^{\le N}|+|(f_{F,t}-f^{\le N})'|
 \le\frac{17 Z_R}{\eta^2 N^2}
 \sum_{k\ge1}\frac{k^3(2R)^{2k}}{\Gamma(2s+1)^2}
                  (2+2k/\eta).                            \tag{11a}
$$
Indeed (11) holds with $C=34$ since $12\cdot2^{3/2}<34$ and the remaining $k=1,n=0$ fraction in (6) is $\Gamma(2u+1)/2\le1$. Use $b_{kn}\le2$, $c_{kn}\le4$ and the polynomial bound $e^{2(R+1)}$ on the larger disk, then Cauchy's estimate with radius one to bound $|H_{kn}|,|H'_{kn}|$ separately by $Z_R$. Finally $y^{2s-2}\le R^{2k}/\eta^2$ and $\sum_{j>N}j^{-3}\le1/(2N^2)$. For a finite evaluation, replace $\Gamma(2s+1)$ by $(2k-1)!$ for $k\ge2$ by monotonicity of $\Gamma$ above two. The ratio of successive enlarged summands is at most $16(2R)^2/[(2k)(2k+1)]^2$, so a geometric remainder applies as soon as this falls below one.

After multiplication by $y^{2-2u}$ the $k\ge2$ sum is $O(y^{2(s_2-u)})$ with derivative $O(y^{2(s_2-u)-1})$, where $s_2=\sqrt{4-t^2}$ and $s_2-u>1$. The remaining series is entire with
$$
 A_t=\sum_{n\ge0}B_{1n},\qquad
 B_t=2B_{10}+\sum_{n\ge1}B_{1n}
 \left[\frac{2}{h}+\frac{4(n-1)}{h(2u+1)}+2b_{1n}\right].
$$
Both are strictly positive. In the original units the limit of $r^{2-2u}\rho_F(r)$ at zero is $t^{1+2u} A_t/\pi$. This gives the Furry case of the adjoining power-law question [FMS, §5(5a)].

For completeness let $f^{\le N}$ include all principal labels $n+k\le N$ and define
$$
 U_\alpha(y)=\sum_{j\ge0}\frac{(-2y)^j}{j!(\alpha+1)_j},
$$
with the rising factorial convention. Define $H_{k,\infty}$ by (10) with the exponential replaced by one, $(M,V)=(U_{2s},U_{2s+1})$, $b=s/[k^2(2s+1)]$ and $c=2/[k^2(2s+1)^2]$. Then, locally in every $C^m$ norm on $(0,\infty)$,
$$
 N^2(f_{F,t}-f^{\le N})\ \longrightarrow\
 \sum_{k\ge1}\frac{k^3 4^s y^{2s-2}}{\Gamma(2s+1)^2} H_{k,\infty}(y).
 \tag{12}
$$
Indeed for fixed $k$, the normalized polynomial series converge term by term with the disk majorant above. The gamma quotient in (6) tends to one by Stirling's formula. Thus $(n+k)^3 f_{kn}$ converges to twice the indicated summand. Use $N^2\sum_{j>N}j^{-3}\to1/2$ and (11) to dominate the $k$ sum, including $k>N$. This also gives an $O(N^{-2})$ derivative error. The limit density in (12) is strictly positive. One has $c-b^2>0$ and $U_{2s},U_{2s+1}$ cannot vanish together since $U_\alpha'=-2U_{\alpha+1}/(\alpha+1)$ and $yU_\alpha''+(\alpha+1)U_\alpha'+2U_\alpha=0$ with $U_\alpha(0)=1$.

## 5. A quantitative slope for the reference density

We now start the proof of Theorem B. We need more than qualitative monotonicity. In the normalization of Section 1,
$$
 -f_0'(y)\ge c(1+y)^{-5/2}\qquad(y>0)                         \tag{13}
$$
for an absolute $c>0$. Here is a derivation including a lower bound away from the shell nodes.

Use parabolic coordinates $\xi=|x|+x_3,\ \eta=|x|-x_3,\ \varphi=\arg(x_1+i x_2)$. For each principal number $N\ge1$ the axisymmetric scalar eigenfunctions at $-1/(2N^2)$ are spanned by
$$
 \frac{e^{-(\xi+\eta)/(2N)}}{\sqrt{\pi N^4}}\,
 L_j(\xi/N)L_{N-1-j}(\eta/N),\qquad 0\le j<N .
$$
Indeed the Laplacian on these functions is $4(\partial_\xi\xi\partial_\xi+\partial_\eta\eta\partial_\eta)/(\xi+\eta)$, so this follows by the Laguerre equation. The volume element is $(\xi+\eta)d\xi\,d\eta\,d\varphi/4$ and $\int_0^\infty x e^{-x}L_j(x)^2dx=2j+1$ by the three-term recurrence. These give orthonormality, since the Laguerre inner product with weight $e^{-x}$ in the other variable kills every cross term. The scalar axisymmetric subspace has dimension $N$ at this energy. To recall the usual count, separation in spherical harmonics gives, after extracting $r^\ell e^{-\lambda r}$ at energy $-\lambda^2/2$, the Laguerre equation with parameter $2\ell+1$ and degree $1/\lambda-\ell-1$ in $2\lambda r$. Regularity at zero and square integrability force a nonnegative integer degree. For instance the regular series, unless it terminates, has eventually one sign and absolute coefficient ratios asymptotic to $1/j$, hence grows faster than $e^{3\lambda r/2}$ before extraction of the exponential. Thus $\ell=0,\ldots,N-1$ with one magnetic index zero each. Other magnetic indices vanish on the axis by rotation covariance.

Evaluating on the positive axis gives the two-spin shell density $2N^{-4}e^{-x}\sum_{j<N} L_j(x)^2$ with $x=2y/N$. Since $L_j'=-\sum_{i<j}L_i$, differentiation gives
$$
 -f_0'(y)=4\sum_{N\ge1}N^{-5}e^{-2y/N}[L_{N-1}^1(2y/N)]^2
 =\frac4{y^2}\sum_{N\ge1}N^{-3}w_{N^{-2}}(y)^2,             \tag{14}
$$
where $w_\lambda''+(2/y-\lambda)w_\lambda=0$, $w_\lambda(0)=0,\ w_\lambda'(0)=1$. Indeed $w_{N^{-2}}=y e^{-y/N}L_{N-1}^1(2y/N)/N$. The same compact-disk series estimate as in Section 4 justifies differentiation. On bounded intervals the first shell suffices for (13).

For large $y$ put $T=\sqrt{8y}$ and $v_\lambda(z)=z^{-1/2}w_\lambda(z^2/8)$. Then
$$
 v_\lambda''+Q_\lambda v_\lambda=0,\qquad
 Q_\lambda(z)=1-\frac{3}{4z^2}-\frac{\lambda z^2}{16},
 \qquad v_\lambda(z)\sim z^{3/2}/8 .
$$
For $0\le\lambda\le T^{-2}$, $2\le z\le T$, the frequency squared is between $1/2$ and $1$ with uniformly bounded total variation. The energy $v'^2+Qv^2$ has derivative $Q'v^2$, so it is bounded above and below by absolute positive constants, and the two-point evolution matrices are bounded. At $z=2$ this uses compactness, uniqueness and Lipschitz dependence on $\lambda$ for the regular solution. These follow also by expanding $w=\sum a_j y^j$, $a_0=0,a_1=1$, $(j+2)(j+1)a_{j+2}=\lambda a_j-2a_{j+1}$, a normally convergent series on bounded parameter and spatial disks. The estimates imply
$$
 \int_0^T z^2 v_\lambda(z)^2\,dz\ge c_1 T^3 .
$$
In detail, integrate the energy on $[T/2,T]$ and replace $\int v'^2$ by $\int Qv^2+[vv']$ with a bounded boundary term. Moreover variation of constants gives $\sup_{[0,T]}|v_\lambda-v_\mu|\le C|\lambda-\mu|T^3$, using the regular series up to $2$ and the bounded propagator thereafter.

Choose a sufficiently large fixed $K$. For $KT\le N\le2KT$, $\lambda=N^{-2}$ and $\mu=(N+1)^{-2}$, the number $|\lambda-\mu|T^3$ lies between two positive absolute multiples of $K^{-3}$. Thus the same integral with $v_\lambda v_\mu$ instead of $v_\lambda^2$ is at least $c_1 T^3/2$ by the difference bound. The Wronskian at $0$ vanishes, so
$$
 |v_\lambda v_\mu'-v_\lambda'v_\mu|(T)
 =\frac{|\lambda-\mu|}{16}\left|\int_0^T z^2 v_\lambda v_\mu\,dz\right|
 \ge c_K>0 .
$$
Since the derivatives are bounded, $w_\lambda(y)^2+w_\mu(y)^2\ge c_K' T$. Use a fixed positive multiple of $T$ disjoint adjacent pairs in (14). This gives $c T^{-5}$ and proves (13).

## 6. Scaled operators and comparison away from the spectral cut

Use $x$ for the scaled spatial coordinate, $y=|x|$, and $V=1/y$. After subtracting the rest energy where necessary and dividing the energy by $t^2$, the free kinetic symbol on the upper space is
$$
 T_t(p)=\frac{|p|^2}{\sqrt{1+t^2|p|^2}+1}.
$$
Write $e=\sqrt{1+t^2|p|^2}$ in this section and let
$$
 A=\sqrt{\frac{e+1}{2e}},\qquad B=\frac{t\,\sigma\cdot p}{\sqrt{2e(e+1)}},
 \qquad U_t=\begin{pmatrix}A&-B\\ B&A\end{pmatrix}.
$$
The Pauli identity $(\sigma\cdot p)^2=|p|^2$ shows that $U_t$ is unitary and diagonalizes the free Dirac symbol. We use the following working spaces, kinetic multipliers $L_t$ and isometries $J_t$ into physical spin space.

| Model | Working components | $L_t$ | $J_t$ |
| --- | --- | --- | --- |
| Chandrasekhar | 2 | $T_t$ | $I_2$ |
| Brown–Ravenhall | 2 | $T_t$ | first two columns of $U_t$ |
| Furry | 4 | $\operatorname{diag}(T_t,-T_t-2/t^2)$ | $U_t$ |

Set $W_t=J_t^*V J_t,\ H_t=L_t-W_t$. For Furry the table represents the **whole** Dirac operator before selecting the bound interval. In these coordinates $J_0$ denotes the constant identity or upper inclusion obtained by setting $t=0$. On a four-component working space the reference bound projector will be zero on the lower two components. All operators in the comparison below are in the working space unless physical coordinates are specified.

Choose a fixed large shift $d_0>1$ and then take $t>0$ sufficiently small. We detail uniform bounds to make this choice precise. By the three-dimensional Hardy inequality,
$\|W_t v\|\le2\||p|v\|$ (the inequality follows by expanding $\|(\nabla+x/(2|x|^2))v\|^2$). The identity $|p|^2=2T_t+t^2T_t^2$ gives
$$
 |p|\le\sqrt{2 T_t}+tT_t,\qquad
 \|W_t G_t\|\le 2\big((2d_0)^{-1/2}+t\big)<1/2,
 \qquad G_t=(L_t+d_0)^{-1},
$$
provided $2/t^2-d_0\ge d_0$. Thus $H_t$ is self-adjoint on the free domain by the Kato–Rellich theorem. Indeed the operator bound $2\||p|v\|\le (2t+\epsilon)\|L_tv\|+C_\epsilon\|v\|$ follows from the same scalar inequality. For the Dirac operator this is the distinguished realization at these small couplings. For the semibounded models the free Schwartz core remains an operator core by equivalence of the graph norms. The resulting semibounded closure therefore agrees with the Friedrichs realization. We have
$$
 R_t=(H_t+d_0)^{-1}=G_t(1-W_tG_t)^{-1},\qquad
 \|R_t\|+\||p|R_t\|+\|T_tR_t\|+\|W_t R_t\|\le C .           \tag{15}
$$
For Furry the lower row of $R_t$ has norm $O(t^2)$. The same contraction holds at every shift $d\ge d_0$ in the first two models, which therefore have no spectrum below $-d_0$. For Furry the exact formula of Section 2 places all gap bound levels above $-d_0$ and the negative continuum below it. In all three cases
$$
 P_t=\mathbf1_{(1/d_0,\infty)}(R_t)=\mathbf1_{(-d_0,0)}(H_t)
$$
is the full bound projection. Here we use the one-particle spectrum described in [FMS, §4.1], including absence of embedded and threshold eigenvalues. In the two semibounded cases discreteness away from zero can also be seen directly. An orthonormal sequence in a spectral interval $[-d_0,-\epsilon]$ would be bounded in $H^1$ by (15), as would its images under $J_t$. The latter go to zero locally in $L^2$ by compactness, forcing their Coulomb expectations to tend to zero by Hardy on a ball and $V\le1/R$ outside. This contradicts the negative upper bound on the energies.

Let $G_0=(p^2/2+d_0)^{-1}$, $R_0=(S+d_0)^{-1}$ on the upper space, both extended by zero on any lower space. Set $W_0=V I$ in working coordinates. Then
$$
 \|R_t-R_0\|\le C t^2.                                      \tag{16}
$$
Indeed $\|G_t-G_0\|\le Ct^2$ since $p^2/2-T_t=t^2 T_t^2/2$, and the negative free block has norm $O(t^2)$. The exact comparison is
$$
 R_t-R_0=(1+R_t W_t)(G_t-G_0)(1+W_0R_0)
             +R_t(W_t-W_0)R_0.                             \tag{17}
$$
This follows by expansion using $R=G+RWG=G+GWR$, which also holds for the extended reference because $W_0$ preserves the two blocks. Products with the potential on the right are understood as adjoints of the bounded products in (15).

For the last term, let $v=R_t f$, $w=R_0g$ with unit inputs. A lower component of $v$ costs $O(t^2)$ in $L^2$ and can be paired against $W_t w$ using (15) and Hardy. On upper components the nontrivial difference is $AVA+BVB-V$. We have
$$
 0\le 1-A\le Ct^2 T_t,\qquad |B|\le Ct|p|.
$$
Hence the two terms from $AVA-V$ are $O(t^2)$ in this pairing by (15), its reference counterpart and Hardy. For $BVB$ use $\|Bv_+\|\le Ct$ and $\|VBw_+\|\le 2\||p|Bw_+\|\le Ct\|p^2 w_+\|\le Ct$. This proves (16).

We will compare the **spin-diagonal blocks** of the physical projections. For every two-component block (upper or lower), replacing $J_tP_tJ_t^*$ by the upper block of $P_t$ embedded with zeros elsewhere incurs an $O(t^2)$ operator norm error on that diagonal block. Indeed (15) applies to $P_t$ in place of $R_t$ after multiplication by $(H_t+d_0)P_t$, of norm at most $d_0$. Consequently $\|(A-1)(P_t)_+\|=O(t^2)$, $\|B(P_t)_+\|=O(t)$ and the Furry lower row of $P_t$ is $O(t^2)$. Take the products of each physical row of $J_tP_t$ with its adjoint. In particular the lower diagonal block is quadratic even though a mixed block need not be.

## 7. The threshold estimate and the discontinuous projection

For $R\ge1$ let $X_R$ multiply by the indicator of the radius-$R$ ball. We first prove the following estimate on both sides of the Schrödinger threshold,
$$
 \|X_R\,\mathbf1_{[-\delta,\delta]}(S)\|^2\le C R^{3/2}\delta .
 \tag{18}
$$
Only $0<\delta\le1$ and $R\le L=\delta^{-1}$ require proof. Take $v$ of norm one in this spectral range, so $\|Sv\|\le\delta$. Define
$$
 \chi(r)=(1+r/R)^{-1/2}\theta(r/L),\qquad
 a(x)=x\chi(|x|),\quad b(r)=\chi+r\chi',\quad
 \mathcal A=(a\cdot p+p\cdot a)/2,
$$
where $\theta$ is smooth nonincreasing, one through $1$ and zero from $2$ on. In Sections 7–8, $r$ inside radial test functions is a scaled distance. For a real weight $w$,
$$
 \int w|\nabla v|^2=2\operatorname{Re}\langle wv,Sv\rangle+
             2\int w V|v|^2+\tfrac12\int(\Delta w)|v|^2 .    \tag{19}
$$
Take $w=|a|^2$. The bounds $w\le 2RL,\ wV\le R,\ |\Delta w|\le C$ give $\|\mathcal A v\|\le C\sqrt R$ since $\operatorname{div}a$ is bounded.

The form commutator obtained by integration by parts is
$$
 \langle i[S,\mathcal A]\rangle_v
 = \int \nabla v^*(\nabla a)\nabla v
   -\tfrac14\int(\Delta\operatorname{div}a)|v|^2
   -\int\chi V|v|^2.
$$
Its absolute value is at most $2\delta\|\mathcal A v\|$. As $\nabla a\ge b I$, apply (19) with $w=b$ to get a lower bound
$$
 -C\delta+\int \left[\frac{\chi+2r\chi'}{r}
                  +\frac14\Delta(r\chi'-\chi)\right]|v|^2 . \tag{20}
$$
All integrations are valid first for smooth compactly supported $v$ by excising a vanishing ball. The radial coefficients have bounded first derivatives there and the Laplacians are at worst $O(1/r)$, without a point mass. Approximation in $H^2=\operatorname{dom}S$ and Hardy then justify the formulas.

For $r<L$ the first numerator is $(1+r/R)^{-3/2}$, and
$\Delta(r\chi'-\chi)=3\chi''+r\chi'''\ge0$ by differentiation. For $L\le r\le2L$ the entire bracket is bounded below by $-C\sqrt R L^{-3/2}$, since $|\chi^{(j)}|\le C_j\sqrt{R/L}L^{-j}$ there for $0\le j\le3$. In the radius-$R$ ball the bracket is bounded below by $2^{-3/2}/R$. Explicitly, inside the cutoff the Laplacian equals $(18+3r/R)(1+r/R)^{-7/2}/(8R^2)$. Comparing with the commutator upper bound proves (18).

Let $P_0=\mathbf1_{(1/d_0,\infty)}(R_0)$ and $\tau=1/d_0$. We claim
$$
 \|X_R(P_t-P_0)X_R\|\le C R^{3/2} t^2(1+|\log t|).           \tag{21}
$$
Split the spectrum of $R_0$ into a central interval $|\lambda-\tau|\le t^2$ and dyadic rings $2^{j-1}t^2<|\lambda-\tau|\le 2^jt^2$, $j\ge1$, up to a fixed bound for the spectra. Let $Q_j$ denote the projections, with $j=0$ for the center, and $d_j=2^jt^2$. By (18), $\|Q_j X_R\|\le C R^{3/4}\sqrt{d_j}$, since inversion maps the small intervals to $|S|\le C d_j$, and for $d_j\ge\tau/2$ the estimate is trivial. A possible zero block of $R_0$ lies a fixed distance from $\tau$.

For $j>0$ one has $\|(P_t-P_0)Q_j\|\le Ct^2/d_j$. Indeed for either half-ring, project onto the opposite side of the cut for $R_t$. The two restricted operators have ordered spectra separated by $d_j/2$. The overlap $Y$ of the two subspaces solves a Sylvester equation $A Y-Y B=F$ with $F$ the compression of $R_t-R_0$ up to sign. For $A\ge c+g,\ B\le c$, integration of $e^{-s(A-c)}F e^{s(B-c)}$ from zero to infinity gives $\|Y\|\le\|F\|/g$. This proves the claim by (16). For $j=0$ use the trivial bound. By self-adjointness each $(i,j)$ block of the difference has norm at most $Ct^2/\max(d_i,d_j)$. Sandwiching by $X_R$ costs at most $CR^{3/2}\sqrt{d_i d_j}$. The sum is geometric in $|i-j|$ and there are $O(1+|\log t|)$ rings, which proves (21). By Section 6 the same bound holds for the difference of the physical diagonal blocks from their respective reference blocks.

## 8. Uniform local smoothing on the appropriate length scale

We give the details because a norm estimate for an operator does not by itself control diagonal derivatives. Fix a center $x_0$ with $|x_0|=y$, and set
$$
 d=\min(y,\sqrt y),\qquad D=y/d\ge1,\qquad
 z=(x-x_0)/d,\qquad \sigma=t/d .
$$
Here $\sigma$ is a scalar parameter. Assume $\sigma\le1$ and sufficiently small $t$. Transfer spatial $L^2$ unitarily to $z$ coordinates by including the factor $d^{3/2}$. We prove that the physical bound projection in these coordinates has a smooth kernel on $|z|,|z'|<1/4$, bounded there with all derivatives by constants independent of $y,t$. This also holds for the reference.

In the new coordinates the scaled operator $d^2H_t$ has upper free part $T_\sigma$, lower free part $-T_\sigma-2/\sigma^2$ when present, and interaction
$$
 W=J_\sigma^* V_d J_\sigma,\qquad V_d(z)=d^2/|x_0+dz|.
$$
Denote by $Y$ the isometric inclusion of its bound subspace into the working $L^2$ and by $K$ the restriction of $d^2H_t$ to that subspace. Thus $-d_0d^2\le K\le0$ and $\|V_d J_\sigma Y\|\le C d^2$ by Hardy and (15). Note $d^2\le D^2$. On $|z|<3D/4$, derivatives of order $j$ of $V_d$ are bounded by $C_j(d^2/y)D^{-j}\le C_j$. For the reference use $T_0=p^2/2$, the upper components only and $J_0$.

We record the elementary multiplier estimates used below. A cutoff is a fixed smooth compactly supported function of $z/D$. Larger cutoffs equal one on an enlarged support, with a fixed positive gap in $z/D$ coordinates. The matrices $J_\sigma,J_\sigma^*$ and $T_\sigma$ have respective symbol bounds
$$
 |\partial_p^\alpha m(p)|\le C_\alpha(1+|p|)^{j-|\alpha|},
 \qquad j=0,0,2 ,
$$
uniformly for $0\le\sigma\le1$. For $|p|\le1$ this follows from the smooth formulas. On a dyadic annulus $|p|\asymp M\ge1$ rescale $p=M\xi$. The formulas then have bounded $\xi$ derivatives after division by $M^j$, either by compactness for $\sigma M\le1$ or by factoring $\sigma M$ out of the square root for $\sigma M\ge1$. It follows that between separated cutoffs $\chi$ and $1-\chi_1$,
$$
 \|\chi m(p)(1-\chi_1)\|_{L^2\to H^s}\le C_{s,N}D^{-N}
 \quad(s,N\ge0).                                            \tag{22}
$$
Indeed off zero the convolution kernel and any fixed derivatives decay faster than every power for distances bounded away from zero, by integrating enough times in momentum that the differentiated symbol is integrable. This can first be done with a smooth frequency cutoff and then by passage to the limit. The $L^1$ tails for distances at least a fixed multiple of $D$ give (22), including derivatives of the outer cutoff. All cutoffs act uniformly on $H^s$ by their Fourier $L^1$ moments.

We also need
$$
 \|(1+T_\sigma)^{-1/2}[T_\sigma,\chi]v\|_{H^s}\le C_s\|v\|_{H^s}.
 \tag{23}
$$
In fact $\sqrt{1+T_\sigma}$ is uniformly Lipschitz since $\nabla_p T_\sigma=p/\sqrt{1+\sigma^2|p|^2}$ and $|\nabla T_\sigma|^2\le 2T_\sigma$. Thus the divided symbol difference from momentum $\eta$ to $p$ is bounded by $C|p-\eta|(1+|p-\eta|)$. Moving the Sobolev weights across the difference costs at most $C_s(1+|p-\eta|)^s$. Convolution with the scaled Fourier transform of $\chi$ gives (23).

We claim that $\chi Y$ maps the bound subspace uniformly to $H^s$ for every cutoff supported in $|z|<3D/4$ and every $s\ge0$. Start with $s=0$. If true for $s$, then $\chi W Y$ has the same bound. Indeed insert larger cutoffs first between $J_\sigma^*$ and $V_d$, then to the right of $J_\sigma$. The far terms are controlled by (22) with the global $C d^2$ bound for $V_d J_\sigma Y$ and the unit bound for $Y$, respectively. The near part uses the bounded local derivatives of $V_d$ and the induction hypothesis. Likewise $(1+T_\sigma)^{-1/2}[T_\sigma,\chi]Y$ is bounded into $H^s$ by (23) on a larger cutoff and (22) on its complement, since $\chi(1-\chi_1)=0$.

For the upper row $Z=\chi Y_+$ the eigenoperator equation gives
$$
 LZ-ZM=F,\quad L=T_\sigma+1,\quad M=K,\quad
 F=\chi(WY)_+ +[T_\sigma,\chi]Y_++Z .
$$
For the lower row $Z=\chi Y_-$ reverse signs and split the rest gap,
$$
 L=T_\sigma+\sigma^{-2},\quad M=-K-\sigma^{-2},\quad
 F=-\chi(WY)_-+[T_\sigma,\chi]Y_- .
$$
Here $M\le0$ also in the second case since $d_0t^2\le1$. In both cases $L\ge1+T_\sigma$ and $(1+T_\sigma)^{-1/2}F$ is bounded into $H^s$. For fixed parameters $Y$ is in the free domain as a bounded map in the graph norm by (15), so the equation gives
$$
 Z=\int_0^\infty e^{-qL} F e^{qM}\,dq .
$$
As $1+T_\sigma\ge c(1+|p|)$, the integrand into $H^{s+1/4}$ is bounded by $C_s e^{-q/2}(1+q^{-3/4})$ using the multiplier $(1+T_\sigma)^{3/4}e^{-qL}$. This proves the induction step. Each finite number of steps uses finitely many nested cutoffs. The argument includes the reference upper equation with $\sigma=0$.

Finally $\chi J_\sigma Y$ has these bounds by (22). Taking $\chi=1$ on $|z|\le D/3$, Sobolev embedding bounds every point evaluation and derivative of $J_\sigma Y$ there as a functional on the bound subspace. The kernel of $(J_\sigma Y)(J_\sigma Y)^*$ is the matrix of inner products of their Riesz representatives. The representatives are smooth in norm by the next two derivative bounds and Taylor's formula. This proves the claimed uniform kernel estimates and identifies the pointwise trace with the sum over a full orthonormal basis.

## 9. From local norms to the expanding monotonicity interval

On $|z|,|z'|\le1/4$ the operator norm of each physical diagonal-block difference, restricted on both sides to the ball, is at most
$$
 E_y=C(1+y)^{3/2}t^2(1+|\log t|)
$$
by (21) with $R=2(1+y)$ and the unitary scaling. The difference kernel has all derivatives uniformly bounded by Section 8. For $0<E_y<1$ its first derivatives at $(0,0)$ are bounded by $C_\epsilon E_y^{1-\epsilon}$ for any $0<\epsilon<1$. Indeed take a smooth compactly supported mollifier of mass one with moments of orders $1$ through $m-1$ zero (a linear combination of $m$ distinct dilations of a bump, by the Vandermonde system). Test the kernel against the mollifier and one differentiated mollifier at scale $h$ in the two variables. Their $L^2$ norms give $C_m E_y h^{-4}$, while the Taylor error for the differentiated kernel is $C_m h^m$. Take $h=c_m E_y^{1/(m+4)}$ small enough for the support and $m$ large. The derivative of a diagonal uses the sum of the two partial derivatives. Undoing the scale gives
$$
 |f'_{\#,t}(y)-f_0'(y)|\le C_\epsilon d^{-4}
 \big[(1+y)^{3/2}t^2(1+|\log t|)\big]^{1-\epsilon}.           \tag{24}
$$
Rotation covariance makes the spin trace radial in every case.

On $t^a\le y\le t^{-b}$ the hypotheses $t/d\le1$ and $E_y<1$ hold for small $t$. Divide by (13). For $y\le1$ the resulting ratio is bounded by a constant times $t^{2(1-\epsilon)-4a}(1+|\log t|)^{1-\epsilon}$. For $y\ge1$ use $d^{-4}=y^{-2}$, giving at most a constant times
$$
 t^{2(1-\epsilon)-b(2-3\epsilon/2)}(1+|\log t|)^{1-\epsilon}.
$$
Both exponents are positive for sufficiently small fixed $\epsilon$ depending on $a,b$. This proves (2).

The estimates leave the more distant tail at each fixed coupling uncontrolled. For Chandrasekhar and Brown–Ravenhall they also leave the innermost radii uncontrolled. Neither extrapolating (24) past its range nor taking a finite number of levels in (5) would settle those regions.
