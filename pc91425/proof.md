# Edge moments and the first total degree for invisible Michell perturbations

## 1. Results and attribution

Use the [PC-91425 statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/14106). Let $D=\deg_x h$, $E=\deg_y h$ and $N=\deg h$ (ordinary total degree, counting $x^{2i}$ as degree $2i$). Rank means the real separation rank of the change $h$. Write $H_{d,b}=[x^d y^b]h$, with $d$ even.

**Theorem A (no degree cutoff).** Every nonzero invisible change obeys
$$
 \boxed{D,E\ge16,\qquad N\ge\max(D,E)+8.}
$$
The following additional moments vanish, with missing coefficients interpreted as zero.

| Polynomial | Monomials against which its integral vanishes |
|---|---|
| $[y^E]h,\ [y^{E-1}]h$ | $1,x^2,x^4$ |
| $[y^{E-2}]h,\ [y^{E-3}]h$ | $1,x^2$ |
| $[x^D]h$ | $1,y,y^2,y^3,y^4$ |
| $[x^{D-2}]h$ | $1,y,y^2$ |

The respective intervals are $[-1,1]$ and $[0,1]$. Sections 2–4 give an analytic proof.

**Theorem B (exact computation and proof).** The first total degree of a nonzero invisible change is **46**. The vector space of invisible changes through this degree, including zero, has dimension **five**. In that space the minimum rank of a nonzero member is **14**, attained at $(D,E)=(30,34)$. In particular every solution of rank at most 13 must have $N\ge47$. This applies to any minimizer of the original problem, since the known upper bound is nine.

Sections 5–7 prove Theorem B with exact integer certificates. They are independent of Theorem A. Neither theorem narrows the unrestricted rank interval **5 to 9**.

### Prior work

* Zhang and Cui (ZC), [fixed note](https://github.com/DelicateNorman/wigley-wave-twins/blob/31bc86e72b9dac8131354ee0677c97ce49fde086/proof.md), Sections 3–6, separated the nine phases, gave a lower bound of four and a rank-nine example, and proved uniqueness up to scale in the rectangle $(20,79)$. We use their phase lemma, differential test and sufficient primitive method.
* [Titov, #15502](https://github.com/OpenRSI-Foundation/physics-commons/issues/15502) proved a prescribed-mode result and excluded $D\le10$ at arbitrary depth. [Ma, #15525](https://github.com/OpenRSI-Foundation/physics-commons/issues/15525) studied single-parity pivots at rank four. [Xie, #15608](https://github.com/OpenRSI-Foundation/physics-commons/issues/15608) states $D\ge14$ with no depth cutoff. Theorem A excludes $D=14$ as well. Its proof needs none of the rank-four pivot classifications.
* The [review by u9lyfish on #15502](https://github.com/OpenRSI-Foundation/physics-commons/issues/15502#issuecomment-8232941147) already gives all four highest-degree moment equations with shifts $0,3,6,9$, the sign-change argument, at least five terms, sharpness of that count on ZC's examples, and unrestricted rank at least five. These are prior results throughout. The new analytic step is to **complete both transforms in one coordinate** and examine high-degree coefficient polynomials in the other. This produces two different pairs of moment equations below.

## 2. Model and transforms

Write $p=1-x^2$, $q=1-y^2$. The two half-breadths, up to common beam scaling, are $pq\pm\epsilon h$ on $[-1,1]\times[0,1]$. The depth unit is one quarter of the horizontal unit. The real polynomial $h$ is even in $x$, vanishes on the four edges, satisfies $h_y(x,0)=0$ and has both marginals identically zero. Thus the waterline and both families of section areas are fixed. A nonzero such $h$ must change sign. The amplitude and the two opposite choices of sign are fixed for all speeds.

The polynomial factorization $h=(1-x^2)y^2(1-y)r(x^2,y)$ makes $h_x/[x(1-y)]$ and $h_y/[y(1-x^2)]$ polynomial after cancellation. Let $B_0$ be the maximum of 1 and their two absolute suprema. Taking $\epsilon=1/(2B_0)$ ensures strict taper in $0<x,y<1$ by comparison with $-2x(1-y^2)$ and $-2y(1-x^2)$. Reflection and the edge values give nonnegativity. Both profiles are smooth on the rectangle. A common beam factor can make the slopes small.

Take $\nu=gL_0/U^2>0$, $z=i\nu\lambda$, $t=\nu\lambda^2/4$. Write $X$ and $Y$ for integration against $e^{zx}$ and $e^{-ty}$ respectively, $F_f=(X\otimes Y)f$. In the linear, inviscid, infinite-depth model without surface tension, integration by parts in $x$ gives the longitudinal multiplier of modulus $\nu\lambda$, as in [Dambrine, Pierre and Rousseaux, (2.1)–(2.6)](https://arxiv.org/pdf/1410.2800v1). The baseline is the scaled [Wigley profile, Buttle et al. (2.14)](https://arxiv.org/pdf/2205.01870v3). At each fixed $\nu$, two integrations by parts in $x$ and one in $y$ give $F_f=O(\lambda^{-4})$ at infinity. Symmetry makes the transforms real. Up to the common positive speed factor the resistance difference is exactly
$$
 4\epsilon\int_1^\infty F_{pq} F_h\,d\omega,\qquad
 d\omega=\frac{\lambda^4\,d\lambda}{\sqrt{\lambda^2-1}}.
$$
We call a change invisible when this integral vanishes for every $\nu>0$. This condition is linear in $h$ and concerns the integrated observable.

For even $d\ge4$ and integer $b\ge4$ set
$$
 A_d=x^d-\frac{3d}{2(d+1)}x^2+\frac{d-2}{2(d+1)},\qquad
 C_b=y^b+\frac{3(b-3)}{b+1}y^2-\frac{4(b-2)}{b+1}y^3 .
$$
These monic factors satisfy the respective geometric conditions directly. The remaining admissible polynomials of degree below four are zero in either variable. Expanding in each basis successively therefore gives
$$
 h=\sum_{d,b\ge4} H_{d,b} A_d C_b
   =\sum_{b\ge4}P_b(x)C_b(y)=\sum_{d\ge4}A_d(x)Q_d(y).
$$
Here $P_b=[y^b]h$, $Q_d=[x^d]h$. Every correction in the product lowers total degree, so the nonzero entries of degree $N$ have $d,b\ge4$ and $N\ge\max(D,E)+4$.

For univariate polynomials let
$$
 S a=e^z\sum_{j\ge0}(-1)^j a^{(j)}(1)z^{-j-1},
 \qquad T c=\sum_{j\ge0}c^{(j)}(0)t^{-j-1}.
$$
These are the $x=1$ and $y=0$ endpoint parts of $X,Y$. For formal $u,v$ put $L=(S+uX)\otimes(T+vY)$. We use
$$
 I_{\alpha\beta}=[u^\alpha v^\beta]\int_1^\infty L(pq)L(h)\,d\omega=0
 \quad(0\le\alpha,\beta\le2). \tag{1}
$$
Indeed, the multipliers at the longitudinal ends are $1+u,u$, and at the depth ends $1+v,v$. The product multiplier depends only on the sum $\ell$ of the two longitudinal signs and the number $s$ of keel ends. For an invisible change each of these nine groups vanishes separately for all positive $\nu$ by the exact separation lemma of ZC Section 3. This is where the all-speed hypothesis is essential. We apply the lemma with the original untruncated measure and with the polynomial factors above, whose endpoint products are individually integrable.

We also use the highest-degree result of u9lyfish cited above. If
$$
 M(a)=\int_1^\infty\lambda^{-a}\frac{d\lambda}{\sqrt{\lambda^2-1}}
     =\int_0^1\frac{w^{a-1}}{\sqrt{1-w^2}}\,dw\quad(a>0),
$$
then the review gives
$$
 \sum_{d+b=N}(-1)^{d/2} d!\,b!\,4^b H_{d,b}
 M(2N-d+8-j)=0\qquad(j=0,3,6,9). \tag{2}
$$
For clarity, these are the four limits in (1) with $\alpha,\beta$ each zero or one, scaled by $\nu^{N+8-3\alpha-3\beta}$ and with $j=3\alpha+6\beta$. On the first interval of Section 3 below, $S A_d\sim d!z^{-d-1}$, $T C_b\sim b!t^{-b-1}$ at fixed $\lambda$. The baseline factors have leading terms $-2z^{-3},-2t^{-3}$, whereas $X p\to4/3$ and $Y q\to2/3$. Selecting a complete factor removes three inverse powers on the baseline and at least five on the change. Thus only degree $N$ with all complete factors on the baseline survives. The scaled integrands are dominated by a constant times $\lambda^{-9}$ against $d\omega$, since one pole bound of order at least three remains in each coordinate and $t$ scales as $\lambda^2$. The tail estimate (3) below suffices even for the smallest scaling power $N+2$.

As in the review, the four equations integrate one polynomial in $\lambda^2$ against all cubics in $\lambda^3$ with a positive weight. At most three sign changes on $(1,\infty)$ would give a contradicting test polynomial by multiplying the corresponding factors $\lambda^3-\lambda_i^3$. Descartes' rule implies at least five terms. In particular the extreme $d$ on this line differ by at least eight, and so do the extreme $b$. Hence $D,E\ge12$ already.

## 3. Two horizontal tests with complete longitudinal transforms

Use $0<\nu\le1/4$. On $1<\lambda\le\nu^{-1/2}$ we have $|z|,t\le1$, so the one-end bounds for degrees $d,b$ are $O(|z|^{-d-1})$ and $O(t^{-b-1})$. The complete transforms are bounded. On the tail set $r=\sqrt{\nu}\lambda\ge1$. Then $t=r^2/4$ and $d\omega\le C\nu^{-2} r^3\,dr$. Every depth factor is $O(r^{-2})$, and each longitudinal factor of degree $d$ is $O(\nu^{-(d+1)/2}r^{-2})$ by the endpoint formulas, whose inverse powers start at two. Thus the tail of every coefficient in (1) is
$$
 O(\nu^{-D/2-4}). \tag{3}
$$
With $\alpha=2$, both longitudinal factors are bounded. The depth factor of the change is $O(r^{-6})$ for either $T$ or $Y$ by the double zero at the waterline (for $Y$ integrate a bound by a constant times $y^2 e^{-ty}$). So the tail in this case is $O(\nu^{-2})$.

For each nonzero $P_b$ let $k_b$ be the least order with $m_b=\int_{-1}^1x^{k_b}P_b(x)\,dx\ne0$. It exists by testing against $P_b$ itself and is even and at least two. Put
$$
 K_x=\max_{P_b\ne0}(b-k_b).
$$
We show $K_x\le E-6$, including a restriction at equality. Suppose $K=K_x\ge E-6\ge6$. Take $I_{2,\beta}$ for $\beta=0,1$, scaled by $\nu^{K+1+3(1-\beta)}$. The tail tends to zero by the improved estimate.

On the first interval $X P_b=O(|z|^{r_b})$ with $r_b=\max(0,b-K)\le k_b$, by Taylor expansion. For terms with $T C_b$ the scaled bound is a constant times
$$
 \nu^{K-b+r_b}\lambda^{-2(b+1)+r_b}.
$$
Here the power of $\nu$ is nonnegative, and $r_b\le b$ gives an integrable majorant against $d\omega$. The discarded extra factor $\lambda^{-6}$ when $\beta=0$ only improves the bound. For $\beta=1$ the other term uses $T q$ and $Y C_b$ and is bounded by a constant times $\nu^{K-2}\lambda^{-6}$ using bounded longitudinal transforms. Extend by zero off this interval for dominated convergence.

Only $b-k_b=K$ survives because the first Taylor term of $X P_b$ is $z^{k_b}m_b/k_b!$. The two identities after cancelling common nonzero constants are
$$
 \sum_{b-k_b=K}\frac{i^{k_b}m_b}{k_b!}\,b!\,4^{b+1}
 M(b+K-2+6(1-\beta))=0,\qquad\beta=0,1 . \tag{4}
$$
For any $c>0$, $M(a+c)/M(a)$ is strictly increasing for $a>0$. Indeed under the normalized positive weight $w^{a-1}/\sqrt{1-w^2}$ the covariance of $w^c$ and $w^\delta$ is strictly positive for $\delta>0$, by averaging the product of their differences on two independent copies. This proves the claim by comparing $a$ and $a+\delta$. Hence any two columns in (4) are independent, since $b+K-2$ are distinct positive arguments.

There must therefore be at least three active $b$. But $k_b=b-K$ on this set is even and between two and six. This forces $K=E-6$ with exactly the three active pairs
$$
 (b,k_b)=(E,6),\ (E-2,4),\ (E-4,2).
$$
In particular $k_b\ge b-E+6$ for every nonzero $P_b$, giving the first two rows of the table in Section 1.

Since $P_E$ is orthogonal to $1,x^2,x^4$, its degree is at least eight. Otherwise $P_E=(1-x^2)R(x^2)$ for $\deg R\le2$, and testing against $R(x^2)$ contradicts positivity of the weighted square integral. Hence $N\ge E+8$, so all top entries have $d\ge8$ and their spread gives $D\ge16$ at arbitrary depth degree.

## 4. Two depth tests with complete depth transforms

For nonzero $Q_d$ write $k_d$ for its first nonzero moment order on $[0,1]$, and $m_d=\int_0^1y^{k_d}Q_d(y)\,dy$. Here $k_d\ge1$. Put $K_y=\max_{Q_d\ne0}(d-k_d)$. Suppose $K=K_y\ge D-5\ge11$. Take $I_{\alpha,2}$ for $\alpha=0,1$ and scale by $\nu^{K+1+3(1-\alpha)}$.

For $\alpha=0$ the tail vanishes by (3) since $K+4\ge D-1>D/2+4$. For $\alpha=1$ one longitudinal factor is bounded, the other is $O(\nu^{-(D+1)/2}r^{-2})$, and the two depth factors together are $O(r^{-8})$. The unscaled tail is $O(\nu^{-D/2-5/2})$ and $K+1\ge D-4>D/2+5/2$.

On the first interval $Y Q_d=O(t^{r_d})$ for $r_d=\max(0,d-K)\le k_d$. With $S A_d$ the scaled bound is a constant times
$$
 \nu^{K-d+r_d}\lambda^{-d-1+2r_d}.
$$
The power of $\nu$ is nonnegative. The inverse exponent of $\lambda$ is at least five since it is $d+1$ for $d\le K$ and $2K-d+1\ge D-9$ otherwise. For $\alpha=1$ the other term with $X A_d$ and $S p$ is bounded by a constant times $\nu^{K-2}\lambda^{-3}$. Its integral to $\nu^{-1/2}$ is $O(\nu^{K-5/2})$, which vanishes.

Now $Y Q_d$ starts with $(-t)^{k_d}m_d/k_d!$. As in (4), only $d-k_d=K$ survives. With $Y q\to2/3$ this gives
$$
 \sum_{d-k_d=K} d!\,i^{-d-1}\frac{(-1)^{k_d}m_d}{4^{k_d}k_d!}
 M(2K-d-3+3(1-\alpha))=0,\qquad\alpha=0,1. \tag{5}
$$
The starting arguments $2K-d-3\ge D-13$ are positive and distinct. The same strictly increasing ratio with $c=3$ requires at least three active indices. Since $1\le k_d\le5$ there and $K+k_d$ must be even, this is possible only for $K=D-5$ with
$$
 (d,k_d)=(D,5),\ (D-2,3),\ (D-4,1).
$$
Thus $K_y\le D-5$ and the last two rows of the table follow.

Orthogonality of $Q_D$ to all polynomials of degree at most four and the factorization $Q_D=y^2(1-y)R(y)$ force $\deg Q_D\ge8$, again by testing against $R$ if its degree were at most four. Hence $N\ge D+8$, all top entries have $b\ge8$ and $E\ge16$. This proves Theorem A.

**Boundary cases.** If $D=16$, the top spread forces $N=E+8$, so $P_E$ has degree exactly eight. Its sixth moment is nonzero by testing against the degree-six quotient $P_E/(1-x^2)$. Thus (4) has precisely the three active pairs above. If $E=16$, similarly $N=D+8$ and $\deg Q_D=8$. Its fifth moment is nonzero by the degree-five quotient test, so (5) has the three stated pairs. Neither case asserts existence.

**Comparison with the old box.** Theorem A gives $N\ge24$ analytically. If $N\le29$, then $D,E\le21$ and evenness forces $D\le20$. By the ZC uniqueness theorem in $(20,79)$ every nonzero solution there has $E=79$, a contradiction. This gives $N\ge30$ using that earlier certificate. The next result goes further without relying on that box computation.

## 5. An exact upper bound on the dimension through total degree 46

Use the integer basis
$$
 [2(d+1)A_d][(b+1)C_b],\qquad d,b\ge4,\quad d\text{ even},\quad d+b\le46 .
$$
Order first by $d+b$, then by $d$. Section 2 proves this is a basis respecting every total-degree cutoff. There are 400 columns, the first 380 spanning degrees through 45.

We specify the integer matrix in [degree46.py](degree46.py). For this calculation only, write $\xi=\lambda/i$, $U=1/\xi$ (a formal substitution, with no contour change). For endpoint sign $\sigma=\pm1$ and depth end $a=0,1$, integrating by parts gives the following term in the transform of $f$ for derivative orders $j,b$:
$$
 e^{-\nu(\sigma\xi-a\xi^2/4)}
 \sigma^{j+1}(-1)^a4(-4)^b
 \partial_x^j\partial_y^b f(1,a)\,
 \nu^{-j-b-2}U^{j+2b+3}.
$$
Use this for the basis column and $pq$, multiply and include $\lambda^4$. In a group $(\ell,s)$ let $J,K$ be the sums of the two longitudinal and two depth derivative orders respectively. Then
$$
 \phi=\ell\xi-s\xi^2/4,\qquad m=J+K+4,\qquad r=J+2K+2 .
$$
The contribution is its integer coefficient times $e^{-\nu\phi}\nu^{-m}\xi^{-r}$. In the program, the coefficient factors into the two sums over derivative splits in **xrow** and **yrow**. For $\ell=0$ the horizontal multiplier is the sum of the signs for the two ways of assigning opposite ends. We have $J\ge2$ and $m\le M_*=54$. Write $A_m$ for the sum of the coefficients times $\xi^{-r}$ within this group.

Take $(\ell,s)=(2,0),(2,2),(2,1),(0,1),(0,2)$. With $B=1+\xi^2$, $c=2\ell-s\xi$, $\mathcal D=(2/c)\partial_\xi$, the necessary ZC Section 3 test (7) is
$$
 \sum_m \mathcal D^{M_*-m}\frac{A_m}{c\sqrt B}=0. \tag{6}
$$
Using only these five groups suffices for the dimension upper bound. For a monomial write
$$
 \mathcal D^k\frac{\xi^{-r}}{c\sqrt B}
 =\frac{P_{r,k}}{\xi^{r+k}B^{k+1/2}c^{2k+1}} .
$$
Differentiation gives $P_{r,0}=1$ and
$$
 P_{r,k+1}=2\left[\xi Bc P'_{r,k}
 -\big((r+k)Bc+(2k+1)(\xi^2c-s\xi B)\big)P_{r,k}\right].
$$
After multiplication of (6) by $\xi^{2M_*} B^{M_*+1/2}c^{2M_*+1}$ the column contribution for each integer coefficient is that coefficient times
$$
 \xi^{M_*+2-K}(Bc^2)^m P_{r,M_*-m}. \tag{7}
$$
Indeed $2M_*-r-(M_*-m)=M_*+2-K$. This exponent is nonnegative and the degree is at most $5M_*+2$ since $\deg P_{r,k}\le3k$.

Stack the polynomial coefficients from the five groups and reduce modulo the prime 10007. Zero rows may be discarded after reduction. The [replay](check_output.txt) gives 813 remaining rows, rank 380 on the first 380 columns and rank 395 overall. These are lower bounds over the reals because nonzero modular minors lift to nonzero integer minors. Accordingly there is no nonzero solution through total degree 45, and the real solution space through 46 has dimension at most five.

## 6. Five exact solutions

The five integer matrices in [basis](basis/) are in ordinary power coordinates, row $i$ and column $b$ multiplying $x^{2i}y^b$ from index zero. Call them $H^{(1)},\ldots,H^{(5)}$. Each has total degree 46, depth degree 34, and longitudinal degree 32 for the first four or 34 for the last. Their degree-46 parts have rank five **as a list of vectors** modulo 10007. To use Section 5 coordinates, divide each entry with $d,b\ge4$ by $2(d+1)(b+1)$, invertible modulo this prime. Thus the five arrays are independent over the reals.

Here are the exact checks that they solve the problem. [verify_moments.py](verify_moments.py) checks the edge conditions by row and column sums and by the first two depth columns. The zero marginals use the weights $1/(2i+1)$ and $1/(b+1)$. The all-speed verification is over the integers and rationals, separate from the modular dimension bound. For $(0,0)$ integrate $U^r$ as $i^r M(r)$ with $r$ even. The recurrence $M(r+2)=r M(r)/(r+1)$ follows by integrating a cosine power, with $M(2)=1$. Each resulting sum is zero.

For the five other groups in Section 5 the checker constructs a primitive as in ZC Section 5, here in the normalization
$$
 e^{-\nu\phi}\sqrt{1+\xi^2}\,U\sum_m \nu^{-m}q_m(U).
$$
The integrand including the differential is, up to one constant, $e^{-\nu\phi}\sum_m\nu^{-m}A_m(U)\,d\xi/\sqrt{1+\xi^2}$, writing $A_m$ in $U$. Differentiating the primitive gives the required recurrence
$$
 (2\ell U-s)(1+U^2)q_{m+1}
 =-2U^2\left[A_m+U^2q_m+U(1+U^2)q'_m\right]. \tag{8}
$$
Start with $q_m=0$ at the least index. Each polynomial division is exact, each $q_m(0)=0$, and the last division returns zero. The code represents $q_m$ with a common integer denominator and multiplies that denominator by the leading coefficient of the divisor at each step, checking the divisions and remainders. Equation (8) is therefore an exact telescoping identity. The primitive vanishes at $\lambda=1$ by the square root, and at infinity by $q_m(0)=0$ since $U\sqrt{1+\xi^2}$ stays bounded and $|e^{-\nu\phi}|\le1$ on the ray. The three groups with $\ell=-2$ follow by conjugation. This proves invisibility at every positive speed.

The arrays attain the dimension upper bound in Section 5, so they span the full real space through degree 46. Theorem A and (2) are also tested on these arrays as diagnostics. They are unnecessary for this dimension argument.

## 7. Rank on the entire five-dimensional space

Bounds on five basis elements alone would say little about the minimum. Instead put $H(z)=\sum_{t=1}^5 z_t H^{(t)}$, padding missing rows by zero. Consider the 14 rows $i=2,\ldots,15$ and 31 columns $b=4,\ldots,34$. A dependence of these restricted rows would give $v\ne0$ with
$$
 F_b(v,z)=\sum_{i=2}^{15}\sum_{t=1}^5 v_i z_t H^{(t)}_{i,b}=0
 \qquad(4\le b\le34).
$$
For every cubic monomial $z^\gamma$ form the coefficient column of $z^\gamma F_b$ in the monomials $v_i z^\alpha$ with $|\alpha|=4$. There are $31\binom73=1085$ columns and $14\binom84=980$ rows. The entry at $((i,\alpha),(b,\gamma))$ is $H^{(t)}_{i,b}$ if $\alpha-\gamma$ is the $t$th unit vector, zero otherwise. No multinomial factors occur.

The function **quartics** and modular elimination give **rank 980** modulo 10007, hence full row rank over the reals. Thus the products span every $v_i z^\alpha$ in question. At a common zero all $v_i z_t^4$ would vanish, impossible for both $v$ and $z$ nonzero. This proves rank at least 14 for every nonzero real combination. It also forces $D\ge30$ for these combinations.

For attainment, take the cross product of the two triples
$$
 (H^{(t)}_{16,4})_{t=1}^3,\qquad (H^{(t)}_{16,5})_{t=1}^3
$$
as weights on the first three arrays. The function **short_member** verifies by integer arithmetic that the weights are nonzero as a vector and the entire row 16 vanishes. The combination has degrees $(30,34)$ and total degree 46. It remains invisible by linearity. The longitudinal space of even polynomials through degree 30 with zero end and zero integral has dimension $16-2=14$ by Section 2. So the lower bound is attained. The script also checks the rank directly after division by the common integer factor.

This proves Theorem B. In particular the first possible total degree for any invisible change and the first possible degree for a rank-minimizing change are different. The latter is at least 47 and is not determined here.
