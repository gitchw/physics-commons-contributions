# Explicit instability bands for concave Newtonian kites

## 1. Result

Use the notation of [PC-91620](https://openrsi.foundation/openrsi-physics/commons/p/PC-091620/). Put $m=m_0/m_2$ and $n=m_1/m_2$, so the two wing masses are one. Write $M_e$ for the eight-dimensional essential planar return.

**Theorem.** For every strictly concave kite in the question, on every branch, and $7/8<e<1$, the full planar return has a multiplier of modulus greater than one if **any one** of the following holds.

$$
\frac1{24}\le m\le\frac19,\qquad
0<n\le\frac{27}{100},\qquad
\frac{23}{64}\le n\le\frac7{10},\qquad
\frac98\le n\le\frac43 .
$$

Each condition leaves the other axial mass unrestricted. Together with [Hu and Wu, Theorem C(1)](https://arxiv.org/pdf/2612.05960v2#page=4), this gives instability for all $0\le e<1$ on these bands.

**Quantitative result.** In the chart below, independently of the mass tests, for $7/8<e<1$ we obtain

$$
\operatorname{tr}M_e < 8-\frac{4\pi^2}{\sqrt{1-e^2}},
\qquad
\rho(M_e)>\frac{\pi^2}{2\sqrt{1-e^2}}-1
$$

throughout both rectangles

$$
\left[\frac5{16},\frac38\right]\times\left(0,\frac{49}{256}\right],
\qquad
\left[\frac{13}{16},\frac{59}{64}\right]\times\left(0,\frac9{64}\right]
\quad\text{in }(x,t).
$$

The second one crosses a static degeneracy. At $x=59/64$ the two reflection determinants are both positive at $t=1/16$ and have opposite signs at $t=9/64$. The verifier checks these signs. Thus the trace conclusion includes a zero of the determinant and extends into a region where the odd-index test does not apply.

These are sufficient conditions. The remaining mass and shape ranges of the conjecture are left open by this argument. In particular the gap between $7/10$ and $9/8$ in the outer ratio is not filled for arbitrary inner mass.

## 2. Shape coordinates and the full perturbation space

We use the chart and reduction of [Hu and Wu, §7 and Appendix A](https://arxiv.org/pdf/2612.05960v2#page=26), abbreviated HW. After a similarity the wings are at $(0,\pm1)$, the inside body at $(x,0)$ and the other axial body at $(b,0)$. Put

$$
k=\sqrt3,\quad r=\sqrt{1+x^2},\quad b=k+t(x+r-k),
\quad H_b=\sqrt{1+b^2},\quad s=b-x,\quad t=w^2.
$$

HW (7.1) gives $0<x<k$ and $0<t<1$, with the equilateral join parametrized by $t$ as well. For short formulas in this section write $l=H_b$, $R_r=r^{-3}$, $R_b=l^{-3}$. The masses and inverse central multiplier are

$$
M_*=\frac{2bs^2(l^2+2l+4)(b+k)r^3}
{8l^3(l+2)(r^2+rs+s^2)},\quad
m=\frac{t M_*}{1-t},\quad
n=\frac{2xs^2(R_r-1/8)}{1-s^3R_b},\quad
\alpha=\frac{1-t}{(1-t)(1/4+nR_b)+t M_* R_r}.
$$

For $m$, cancel $x+r-k$ using $r-s=(1-t)(x+r-k)$ and $l^2-4=(b-k)(b+k)$. At $x=1/\sqrt3$ these formulas give $n=1$ and $m=t/(2\sqrt3(1-t))$, ranging over all positive inner masses. Fixing the wing height changes the central multiplier to $\alpha^{-1}$, which is divided out in the stiffness.

In rotating, dilating coordinates with true anomaly $\theta$, the essential position equation is

$$
y''+2Jy'=\frac{R y}{1+e\cos\theta},\qquad
R=\operatorname{diag}(A,B),\qquad
J=\begin{pmatrix}0&-I_2\\I_2&0\end{pmatrix}.
$$

Indeed substitution of a perturbation equal to the Kepler scale times the rotating vector $y$ cancels the first radial derivative by angular momentum conservation. If the radius is $r_K$ and the angular momentum is $L_K$, the coefficient after division by the squared anomaly speed is $r_K/L_K^2=(1+e\cos\theta)^{-1}$. The normalized stiffness is the identity plus the mass Hessian of the positive Newtonian potential divided by the central multiplier. The mass-orthogonal complement of translations, the configuration and its quarter turn is invariant under both the Hessian and $J$ by translation invariance, homogeneity and rotation covariance. These coordinate changes are periodic on states. Reversing the direction of travel just inverts the return up to conjugacy. The essential return is symplectic in momentum coordinates $(y,y'+Jy)$, so off-circle spectrum implies an expanding multiplier.

Both even and odd reflection coordinates are retained throughout. The term $J$ couples them. Thus an essential expanding multiplier is also a multiplier of the full planar system. No test of diagonalizability is used.

### Two determinant tests in the chart

By HW Proposition 7.1 it suffices to handle $1/4\le x\le1$. We give the formulas used for the determinant signs there. In quotient coordinates fixing the wings the even stiffness is $A_0+\alpha A_1$ and the odd stiffness is $B_0+\alpha B_1$, similar to the orthonormal blocks. Put

$$
V=nR_b+1/4,\quad N=n/s^3,\quad J_0=2b(1/8-R_b)/s,\quad
K=-3(1+bx)/r^2,\quad X=(2b^2-1)/l^5,\quad Z_b=-3b/l^5 .
$$

Then

$$
A_0=\begin{pmatrix}0&0\\K&3\end{pmatrix},\quad B_0=3I_2-A_0,
$$

$$
A_1=\begin{pmatrix}
2(2x^2-1)/r^5+2N+V & -2N+n(X+xZ_b)\\
-2J_0-VK & 2X-2V+2J_0-nR_b
\end{pmatrix},
\quad
B_1=\frac2s\binom{R_r-1/8}{R_b-1/8}(b,-x)-A_1.
$$

The first block comes from differentiating the two axial accelerations relative to the moving wings at fixed masses, as in HW Proposition 7.1. The formula for the sum is the rank-one identity in HW Appendix A, Step 2. Thus for $D=A,B$ the sign is that of

$$
\det(D)/\alpha=\operatorname{tr}(\operatorname{adj}(D_0)D_1)+\alpha\det D_1.
$$

This expression stays regular at $w=1$. Opposite strict signs imply an expanding positive real multiplier, including at periodic resonances, by [Hu and Wu, periodic parity, Theorem A](https://arxiv.org/pdf/2611.40162#page=2). The determinant test makes no assertion at a zero.

### A common orthonormal frame

Write the blocks in a common orthonormal basis as

$$
A=D+C,\quad B=D-C,\quad D=\operatorname{diag}(a,3/2),\quad
a=(3+g)/2,\qquad C=\begin{pmatrix}d&c\\c&f\end{pmatrix}.
$$

Here $g=\alpha((2bR_r-2xR_b)/s-1/4)$. To see the other formulas, set

$$
G=\begin{pmatrix}1/m+r^2/2&(1+bx)/2\\
(1+bx)/2&1/n+l^2/2\end{pmatrix},\qquad v=(b,-x)^T .
$$

In HW Appendix A, Step 1, the unit stress direction is $p=G^{1/2}v/\sqrt{v^TGv}$, $A+B=3I+gpp^T$, and $B+gpp^T=6\alpha G^{1/2}\operatorname{diag}(m/r^5,n/l^5)G^{1/2}$. In the basis starting with $p$, let

$$
L=mv^TGv=b^2+m(x^2/n+s^2/2),\quad
B_* =m\det G=1/n+l^2/2+m(r^2/(2n)+s^2/4),
\quad y_1=b+ms/2,\quad y_2=x-ns/2.
$$

Projecting the last identity along $p$ and its unit perpendicular gives

$$
\begin{aligned}
d&=3(1+g)/2-6\alpha(y_1^2/r^5+m y_2^2/(nl^5))/L,\\
f&=3/2-6\alpha B_*(m x^2/r^5+n b^2/l^5)/L,\\
c&=6\alpha w\sqrt{M_* B_* /(1-t)}
          (x y_1/r^5-b y_2/l^5)/L.
\end{aligned}
$$

For instance $Gv=(y_1/m,-y_2/n)^T$, and applying $G^{1/2}$ to the perpendicular of $G^{1/2}v$ gives $\sqrt{\det G}$ times the perpendicular of $v$. The free sign of the perpendicular fixes the sign convention for $c$. Interchanging the parity blocks via a quarter turn and reversing the perpendicular changes $(d,f)$ to $(-d,-f)$ at fixed $c$. The code can make that single choice on a whole box without a pointwise sign assumption.

### Form comparison

For a real symmetric $F=\left(\begin{smallmatrix}z&y\\y&-z\end{smallmatrix}\right)$ with $z^2+y^2<4/7$, suppose

$$
D+C\succ(8/7)I+F,\qquad D-C\succ(8/7)I-F .
$$

Simultaneously diagonalize the reference blocks by the same orthogonal rotation. Each resulting gyroscopic pair has sum $16/7$ and absolute difference $2\sqrt{z^2+y^2}<\sqrt{16/7}$. By [Wang and Zhou, Theorem 1.3](https://arxiv.org/pdf/2611.21172v1#page=4) the two reference forms are positive at every unit twist. Their inertial form becomes $-\partial_\theta^2-2J\partial_\theta+R/(1+e\cos\theta)$ by the periodic rotation. Strict domination makes the physical form positive as well. Hence no unit multiplier exists. This uses HW's comparison idea with a separate rational choice on each accepted box.

## 3. The two poles in a four-position equation

We extend the trace construction of [HW Appendix C](https://arxiv.org/pdf/2612.05960v2#page=53) from one complex two-position mode to the coupled kite. The following calculation is for the full essential trace. Introduce

$$
h=(1-\sqrt{1-e^2})/2,\quad r_0=1-h,\quad u=h r_0=e^2/4,\quad
z=-2\exp(i\theta)/e,\qquad \mathcal D=z\,d/dz .
$$

The variable $z$ here is a complex independent variable unrelated to the Kepler position. The angular denominator is $-(1-z+u z^2)/z$. In the coordinates given by the even components minus and plus $i$ times the odd components, write

$$
Z=\operatorname{diag}(2,2,-2,-2),\quad
F=\begin{pmatrix}0&I_2\\I_2&0\end{pmatrix},\quad
H=\begin{pmatrix}D&C\\C&D\end{pmatrix}.
$$

The state is $(Y,\mathcal D Y)$, where $Y$ collects both sets of components. Since $\partial_\theta=i\mathcal D$, its generator for $\mathcal D$ is

$$
A_*+k(z)S,\qquad
A_*=\begin{pmatrix}0&I_4\\0&Z\end{pmatrix},\quad
S=\begin{pmatrix}0&0\\H&0\end{pmatrix},\quad
k(z)=\frac{z}{(1-r_0z)(1-hz)} .
$$

The physical return encircles $0$ and $z_*=1/r_0$ in the positive sense, excluding $1/h$, since $1/r_0<1/\sqrt{u}<1/h$. We can base the two corresponding positive loops in the real gap $(0,z_*)$. The product is conjugate to the physical return, up to cyclic permutation of the factors.

Let $L(z)$ be the logarithm of the monodromy around zero divided by $2\pi i$, transported to the real base point, using the finite logarithm of a unipotent matrix. It is real there and $L^3=0$, as shown below. With

$$
G=\begin{pmatrix}-FZ&F\\-F&0\end{pmatrix},
\qquad G^{-1}=\begin{pmatrix}0&-F\\F&-ZF\end{pmatrix},
\qquad U=L G^{-1},
$$

both $GA_*$ and $GS$ are symmetric, because $FZ=-ZF$ and $FH=HF$. The monodromy preserves $G$ and its nilpotent logarithm is Hamiltonian for $G$ (differentiate the polynomial identity for integer powers extended to a scalar variable). Hence $U$ is symmetric and satisfies

$$
\mathcal D U=A_*U+UA_*^T+k(z)(SU+US^T).
$$

At $z_*$ the residue for $d/dz$ is $-S/(1-2h)$ and has square zero. A real analytic gauge equal to the identity at the pole reduces the local equation to this residue divided by $z-z_*$. Indeed the positive-order gauge equations invert $jI$ minus a nilpotent commutator, with inverse $O(1/j)$, giving convergence by power series majorization. In that gauge the local positive monodromy is $I-2\pi iS/(1-2h)$. Conjugation of $L$ by the logarithmic factor $I-S\log(z_*-z)/(1-2h)$ leaves its upper-right block unchanged. The analytic gauge changes that block by at most $O((z_*-z)(1+|\log(z_*-z)|^2))$. Thus this block has a finite limit, equal to the block in the residue gauge at the limit.

Take the real trace of the product with $I+2\pi i L-2\pi^2 L^2$ in the same gauge. The pure nilpotent traces vanish and the cubic term is imaginary. Using $L_{12}=U_{11}F$ for the four-by-four state blocks gives

$$
\operatorname{tr} M_e
=8+\frac{4\pi^2}{1-2h}\lim_{z\uparrow z_*}\operatorname{tr}(FH U_{11}(z)).
\tag{1}
$$

The real part on the left equals the full trace because the physical equation is real. We will bound the contraction strictly below $-1$. This implies the quantitative conclusion by $|\operatorname{tr}M_e|\le8\rho(M_e)$.

### Initialization with both resonances

For precision we give a recurrence deriving all the initial data used by the code. Use

$$
V_*=\begin{pmatrix}I&I\\0&Z\end{pmatrix},\quad
\Lambda=V_*^{-1}A_*V_*=\operatorname{diag}(0,0,0,0,2,2,-2,-2),
\quad R_*=V_*^{-1}SV_* .
$$

In that basis a fundamental solution at zero is $P(z)z^\Lambda z^{N}$, with $P_0=I$, $N=N_2+N_4$ and $[\Lambda,N_j]=jN_j$. Write $k(z)=\sum_{j\ge1} k_j z^j$, with first coefficients $1,1,1-u,1-2u$. For $j\ge1$ compute

$$
W_j=\sum_{i=1}^j k_i R_*P_{j-i}-\sum_{i=1}^{j-1}P_{j-i}N_i .
$$

At entry $(p,q)$ let $\delta=j-\Lambda_{pp}+\Lambda_{qq}$. When $\delta=0$, take $(N_j)_{pq}=(W_j)_{pq}$ and $(P_j)_{pq}=0$. Else take $(N_j)_{pq}=0$ and $(P_j)_{pq}=(W_j)_{pq}/\delta$. This solves the gauge equation by substitution. Only rises of two and four are possible, so $N^3=0$. The series for $P$ converges near zero: for any fixed sufficiently small radius, the coefficient norm multiplied by the radius to power $j$ is bounded by a constant times the maximum of the earlier weighted norms divided by $j-4$ for $j>4$. Here the geometric majorant for $k$ is summable. Since the exponents of $\Lambda$ are integers,

$$
U=V_*P(z)(N_2z^2+N_4z^4)P(z)^{-1}V_*^{-1}G^{-1}.
$$

In particular $U$ is analytic at zero, real on the gap, and its Taylor series converges on $|z|<z_*$ by the linear transport equation, whose only other singularities are the two poles. The zero constant and linear terms are essential.

Write $U=\sum_{j\ge2}U_j z^j$, using subscripts $j$ for orders from now on. The function **start** in [check.cpp](check.cpp) gives $U_2$ and the top-left two-by-two submatrix of the velocity block of $U_4$. These are exactly the entries needed before ordinary division can proceed. [audit.py](audit.py) independently applies the preceding gauge equations in rational arithmetic. It compares these 68 entries, scaled by 144, at all 126 nonnegative integer nodes of total weight at most four in $(a,d,f,c,u)$. The formulas on both sides have total degree at most four by the recurrence through order four. These nodes are unisolvent by the triangular basis of products of binomial polynomials. At these small integer nodes the displayed integer-scaled values are recovered by rounding the constant terms in **start**. The check is also reproducible by formal substitution. The main enclosure code uses the polynomial formulas with error bounds on every operation.

## 4. Two rigorous ways to stop the series

Put $C_2=E_2=0$ for two auxiliary eight-by-eight matrices (distinct from the shape matrix $C$). For $j\ge3$ use

$$
C_j=r_0 C_{j-1}+SU_{j-1}+U_{j-1}S^T,\qquad
E_j=h E_{j-1}+C_j .
$$

These two convolutions give the coefficient of $k(SU+US^T)$. Write
$U_j=\left(\begin{smallmatrix}X_j&Y_j\\Y_j^T&V_j\end{smallmatrix}\right)$.
The position blocks of $C_j,E_j$ vanish. With $z_i=Z_{ii}$,

$$
\begin{aligned}
(V_j)_{il}&=(E_j^{vv})_{il}/(j-z_i-z_l),\\
(Y_j)_{il}&=(E_j^{xv}+V_j)_{il}/(j-z_l),\\
X_j&=(Y_j+Y_j^T)/j .
\end{aligned}
$$

Use the initialized entries at the zero divisors of the first line for $j=4$. All divisors are positive for $j\ge5$. The code maintains $T_N=\sum_{j=2}^N r_0^{N-j}\operatorname{tr}(FH X_j)$ and tests $T_N+r_0^{N-1}$ plus an upper bound for the tail in the same scale. A strictly negative result places the limit in (1) below $-1/r_0$, hence below $-1$.

### A. Rotated signs

Use $S_0=\left(\begin{smallmatrix}1&-1/8\\1/8&1\end{smallmatrix}\right)$ on each consecutive pair, a positive scalar times an orthogonal rotation. It commutes in repeated copies with $Z$ and $F$. Test that the congruences of $D,C$ by $S_0$ are entrywise nonnegative. The diagonal $D$ needs only $a>3/2$. The other three tests are the entries of $S_0 C S_0^T$. Consequently both the transformed interaction and the trace weight are entrywise nonnegative, since similarity and dual congruence differ here from congruence only by positive scalar factors.

If at $N\ge 8$ the repeated congruences of $U_N,C_N,E_N$ are entrywise nonpositive, these signs persist by the recurrences. Each later trace contribution is nonpositive. The finite limit in (1) and passage from below along the real interval suffice, with no assertion of uniform convergence as $e$ tends to one.

### B. Positive-part bound

This alternative works in the original basis when $H$ is entrywise nonnegative. Let $R_0$ bound its row sums and let $p=h/r_0<1$, $k_0=R_0/(1-2h)$. Write $[W]_+$ for the largest positive entry or zero. For $j\ge N$ use a hat to multiply the coefficient at $j$ by $r_0^{N-j}$. Define

$$
\begin{aligned}
A'&=\max([E_N^{xv}]_+,[C_N^{xv}]_+/(1-p))+k_0[X_N]_+,\\
B'&=\max([E_N^{vv}]_+,[C_N^{vv}]_+/(1-p))+2k_0[Y_N]_+,\\
K'&=\frac{A'+B'/(N-3)}{1-4k_0/(N-1)}.
\end{aligned}
$$

Use this test only when $5k_0<N-1$. The homogeneous contribution to $\widehat E_j$ after $l=j-N$ steps is $p^l E_N+(1-p^l) C_N/(1-p)$. Each subsequent forcing contributes with a scalar at most $1/(r_0(1-p))$. Hence for $j>N$,

$$
[\widehat E_j^{xv}]_+\le A'+k_0\sum_{i=N+1}^{j-1}[\widehat X_i]_+,\qquad
[\widehat E_j^{vv}]_+\le B'+2k_0\sum_{i=N+1}^{j-1}[\widehat Y_i]_+.
$$

Inductively $[\widehat Y_j]_+\le K'/(j-2)$ and $[\widehat X_j]_+\le2K'/(j(j-2))$. Indeed $\sum_{i>N}1/(i(i-2))\le1/(N-1)$ by telescoping, and $\sum_{i=N+1}^{j-1}1/(i-2)\le(j-4)/(N-1)$ for $N\ge3$. Thus after division of the velocity bound by $j-4$, the mixed numerator is bounded by $A'+B'/(N-3)+4k_0 K'/(N-1)=K'$. The last recurrence gives the position bound. Since the entries of $FH$ sum to at most $4R_0$, a valid scaled upper bound for the entire positive trace tail is $8R_0 K'/(N-1)$. This also bounds contributions on approach to the pole in the limit, since positive coefficients admit that summable majorant.

## 5. Finite cover and arithmetic

[check.cpp](check.cpp) starts with twelve equal $x$ intervals on $[1/4,1]$, each crossed with $0\le w\le1$ and $33/128\le h\le1/2$. This includes all required eccentricities since $4(33/128)(95/128)<49/64$. Boxes touching $h=1/2$ use the sign criterion or an eccentricity-independent test. Only $h<1/2$ is asserted in (1).

A box may be discarded only when all four mass alternatives are excluded strictly. For $m$ we clear the factor $1-t$ and for $n$ we clear the integer denominators. The endpoints $w=0,1$ are included in the enclosure for convenience. A box meeting $w=1$ can use the regular determinant formulas without evaluating $m$. After the domain filter, a leaf must pass opposite signs, reference comparison or one of the two trace tests. Reference parameters $z=i/128$, $y=j/128$ are accepted only with $i^2+j^2\le9362$ and both positive definiteness tests. The code tries selected candidates, which need not exhaust all possible references. A failed test leads to bisection, with both closed halves visited. The depth and node guards cause failure, never acceptance. A second run over the two rectangles uses only the trace tests and disables the mass filter. The bounds on $w$ in that run are $7/16$ and $3/8$ respectively.

### Rounding details for reproduction

The type **T** stores an ordinary quadratic polynomial in three independent variables in $[-1,1]$ and a nonnegative uniform remainder. Initial centers and half widths are exact dyadics, including all bisections up to the depth guard. For an enclosure $X$, denote by $L_X,Q_X$ the sums of absolute linear and quadratic coefficients, by $r_X$ the remainder and by $b_X$ the sum of absolute coefficients plus $r_X$. Addition adds the errors. Multiplication retains degrees through two and bounds discarded terms by

$$
r_X b_Y+b_X r_Y+Q_X(L_Y+Q_Y)+L_X Q_Y.
$$

This counts the two-error product twice, safely. The interval endpoints use the constant coefficient plus or minus $L_X+Q_X+r_X$. For a positive input the inverse and square root routines first produce candidate polynomials $P$. They discard the candidate error and certify afresh using, respectively, $b_{1-XP}/\inf X$ and $b_{X-P^2}/\inf P$ with strictly positive lower denominators. These follow by factoring the residuals. Candidate accuracy affects subdivision only.

Use IEEE 754 binary64, round to nearest, gradual underflow, no reassociation and no contraction. The code rejects fast math, the wrong rounding mode and flagged invalid operations, overflow or division by zero. Here are details on the slack used in the implementation.

* The unit roundoff is $2^{-53}$. For a sum of products along a path of at most 100 elementary operations the usual repeated relative-error estimate is $100\cdot 2^{-53}/(1-100\cdot 2^{-53})<1.2\cdot10^{-14}$ times the corresponding absolute sum of products. Each primitive Taylor operation is bounded separately. The longest retained coefficient has four products and three additions. Summing the absolute errors over the retained coefficients uses at most the product $b_X b_Y$ as the absolute sum, or $b_X+b_Y$ for addition. The norm and omitted-term expressions use fewer than 100 operations per path as well.
* The code adds $10^{-13}$ times the respective scale for coefficient errors and inflates the nonnegative remainder by a further factor $1+10^{-13}$ via **pad**. Endpoints include $10^{-13} b_X$. Integer division adds a separate allowance for the rounded reciprocal, using $|n|\ge1$. All scalar multipliers defining the identities are integers or exact dyadics except this enclosed division. Candidate polynomials and heuristics such as a reference search can use rounded values freely.
* The extra $10^{-270}$ covers tiny absolute rounding errors. In a primitive sum or product even 100 subnormal rounding errors below $2^{-1074}$ are smaller than this allowance. For the nonnegative norm sums, a subnormal summand is exactly representable in units of the smallest subnormal. A product contributing to the remainder is either added directly or scaled down by $10^{-13}$ after multiplication. The final **pad** covers subnormal losses. The absolute floor is not relied on for cancellation of macroscopic quantities, which is covered by the absolute coefficient scales above.
* For the positive-part test use upper endpoints for $h$ and the row sums. The subtraction $1-2h$ is exact for the accepted binary inputs by $1/4\le h<1/2$. Both $1/(1-2h)$ and $(1-h)/(1-2h)$ are increasing. The code inflates the two ratios after including the row factor where applicable, then inflates $A',B'$, the quotient for $K'$ and the final tail. The guard $5k_0<N-1$ leaves the quotient denominator above $0.19$ even allowing for rounding. Forming it therefore amplifies the two relative errors of the division and subtraction by less than a factor of six. The same slack covers this short scalar calculation.

### Counts

The recorded run in [check_output.txt](check_output.txt) has 16,066 nodes and 8,039 leaves in the mass cover. Of these, 892 are disjoint, 561 have opposite signs, 1,411 use comparison, 3,056 use rotated signs and 2,119 use the positive-part bound. The largest stopping order is 160. The trace-only cover has 838 leaves, all by rotated signs through at most order 36. Both runs close with zero unresolved boxes. The identity between node and leaf counts checks bookkeeping. Coverage follows from the initial domains and actual recursion on both halves.

This is a computer-assisted proof for expert review. The local checks are supplied by the author. No project checker or formal proof assistant is involved.
