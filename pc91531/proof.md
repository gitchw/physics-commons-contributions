# A connection in the prescribed rotating frame for five, seven and nine bodies

**Theorem.** For each $n\in\{5,7,9\}$ the answer to [PC-91531](https://openrsi.foundation/openrsi-physics/commons/p/PC-091531/) is yes. In the units of the question all pair distances on the constructed path are greater than $0.33$. This is a computer-assisted partial result. The proof gives no conclusion for odd $n\ge 11$.

The construction follows the numerical route of Calleja et al. [1]. The two regularizations are motivated by the three-body proofs [2,3]. We use a ratio of horizontal Fourier coefficients to cross the secondary branch and an involution to identify its endpoint. All enclosures below are recomputed by [check.cpp](check.cpp) and [constants.py](constants.py). See the [reproduction instructions and references](README.md) and [recorded output](check_output.txt).

## 1. Exact equations for one body

Write $\zeta=2\pi/n$, $m=(n-1)/2$, $d_j=2\sin(\pi j/n)$, $S=s_1=\sum_{j=1}^m 1/d_j$, $\Omega=\sqrt S$, $f=\nu/\Omega$. The horizontal plane is complex. Seek

$$
W(s)=\sum_{k\in I} a_k e^{iks},\qquad
z(s)=\sum_{k\in K} b_k\sin(ks),\qquad u=(\Re W,\Im W,z),
$$

where $a_k,b_k$ are real, $I=\{k\in\mathbb Z:n\nmid(1+2k)\}$ and $K=\{k\ge1:n\nmid k\}$. For every parameter use exactly $u_j(s)=R(j\zeta)u(s+2j\zeta)$. The omitted modes enforce zero center of mass by summing roots of unity. Oddness of $n$ is used for $K$.

For $1\le j\le m$ define, suppressing $j$ on the right,

$$
D_k=2\sin((1+2k)\pi j/n),\quad E_k=2\sin(2k\pi j/n),
\quad A=\sum D_k a_k e^{iks},\quad B=\sum E_k b_k\cos(ks).
$$

Write $A^*(s)=\overline{A(s)}$ (index reversal), $d=AA^*+B^2$, $r=d^{-1/2}$. For $\delta=j\zeta$, the horizontal and vertical parts of $u_j-u_0$ are $i e^{i\delta/2} A(s+\delta)$ and $B(s+\delta)$. For $-j$ they are $-i e^{-i\delta/2} A(s-\delta)$ and $-B(s-\delta)$. Thus $d$ gives the squared distance after a translation. Every pair reduces to one of these by symmetry. Adding the forces of $j,-j$ gives the equations

$$
\begin{aligned}
 F^a_k&=-S(1+kf)^2 a_k+\sum_j D_k [Ar^3]_k=0,\\
 F^b_k&=-S(kf)^2 b_k+\sum_j 2 E_k [Br^3]_k=0.
\end{aligned} \tag{1}
$$

Here $[\,]_k$ always extracts a complex exponential coefficient. The factor 2 in the second line converts to a sine amplitude. The vertical force is odd, so its mean vanishes. All forbidden output multipliers vanish. The horizontal coefficients are real because $r$ is real and even. Consequently solving (1) gives the full equation for body zero and hence for every body.

## 2. Two parameterizations

In the following table $a,b$ now denote the **stored** coefficients. Multiply a coefficient of grade $g$ by $t^g$ to obtain the physical coefficient in (1), with $q=t^2$ and $t\ge0$.

| Chart | Modes retained | Horizontal grade | Vertical grade | Extra equation |
|---|---|---|---|---|
| P | even $k$ in $I$, odd $k$ in $K$ | 0 | 1 | $b_1=1$ |
| S | all $I,K$ | $k\bmod 2$ | $(k+1)\bmod 2$ | $a_{-1}=a_0$ |

On P the omitted equations vanish since $A$ has even frequencies and $B$ has odd frequencies. The physical vertical amplitude is $t$. On S the physical horizontal ratio $a_{-1}^{\rm phys}/a_0^{\rm phys}$ is $t$. The unknown $f$ has grade zero. Divide each row of (1) by the same power of $t$ as its unknown. The next rule implements this division also at $t=0$.

For intermediate series write the grade as $(k+o)\bmod 2$ at frequency $k$. The offset $o$ is zero for $A,d,r$, and for $B$ it is zero on P and one on S. Multiply by convolution, adding offsets modulo 2 and inserting one factor $q$ precisely when **both** inputs have grade 1. This associative rule follows by collecting powers of $t$. Reversal preserves grades. The sum of absolute coefficients defines a submultiplicative norm for $0\le q\le1$, denoted by $\|\cdot\|_1$. At zero the rule retains first-order terms and kills products of two grade-one terms. In particular it gives the divided equations at the singular ends by continuity.

For clarity, the positive inverse square root in this algebra is unambiguous wherever certified below. For $t>0$ evaluate with physical multipliers and use the positive root. At $t=0$ its grade-zero part is fixed by positivity. In $dr^2=1$ the grade-one part then satisfies a linear equation with invertible multiplier $2d_0 r_0$ (subscript here denotes grade). The power series construction below gives this root continuously on each cell, with identical choices on overlaps.

We work in the real Banach space $X$ of the stored coefficients and frequency with norm

$$
 \|x\|_X=|f|+\sum_{k\in I}w_k|a_k|+\sum_{k\in K}w_k|b_k|,\qquad w_k=1+k^2/4096,
$$

restricted to the chart in question. This controls the $C^2$ norm, including for the physical coefficients. The range of $F$, consisting of (1) after division and the extra equation with right side subtracted, has unweighted sum norm. The kinetic multiplier is bounded between these spaces.

## 3. What is certified on a closed cell

Each cell has $q=q_0+h\xi$, $-1\le\xi\le1$. Its center curve $c(\xi)$ has degree 6 in $\xi$ and finite Fourier support $|k|\le N$. The prediction uses floating-point Newton iterations at seven nodes and interpolation. The proof treats every stored binary coefficient as an exact dyadic proposal. It needs no error estimate for the interpolation, quadrature, trigonometric library, Newton iteration or matrix inversion used to make proposals.

Let $T$ map the range to $X$. On the modes $|k|\le M$ and the scalar row use a fixed numerical inverse $L$ described in Section 5. On each other row use the exact diagonal multiplier $-1/(S(k f_0+e)^2)$ where $f_0=c_f(0)$, and $e=1$ horizontally and 0 vertically. The verifier bounds

$$
 Y\ge\sup_\xi\|TF(c(\xi),q)\|_X,\qquad
 Z\ge\sup_{\xi,\ \|x-c(\xi)\|_X\le\rho}\|1-TF_x(x,q)\|_{X\to X}.
$$

The two radii are $\rho_P=5\cdot10^{-7}$ and $\rho_S=4\cdot10^{-8}$. It checks $Z<0.8$ and $R=Y/(1-Z)<5\cdot10^{-9}$. Thus $x\mapsto x-TF(x,q)$ is a strict contraction from each closed ball into itself. Also $TF_x$ is onto by the Neumann series, so $T$ is onto. Its finite square block must be invertible, and every tail entry is nonzero. Hence $T$ is injective. The fixed point is a zero of $F$, unique in the ball, at distance at most $R$ from the center. Iteration in coordinates translated by $c(\xi)$ converges uniformly, proving continuity up to both ends.

| $n$ | $N$ | $M$ | harmonic cutoff $H$ in products | P cells | S cells |
|---|---|---|---|---|---|
| 5 | 40 | 18 | 52 | 17 | 64 |
| 7 | 52 | 22 | 64 | 14 | 128 |
| 9 | 64 | 25 | 78 | 13 | 160 |

P cells start at 0 and have length $1/64$. S covers $[0,1]$, uniformly for 5 and 7. For 9 the successive widths are $1/128$ up to $7/8$, $1/256$ up to $15/16$, and $1/512$ to 1. Boundaries are exact dyadics. At each internal joint the two centers differ in $X$ by less than $10^{-9}$. The left zero therefore lies in the right uniqueness ball. These are actual closed-interval paths on the two charts.

## 4. Enclosing the forces and their derivatives

A `Series` represents a polynomial with frequencies $-H,\ldots,H$, degrees $0,\ldots,6$, an offset and an error in $\|\cdot\|_1$ uniform in $\xi$. Use the sum of absolute values of all polynomial coefficients as a norm bound. Multiplication collects all terms before truncation, including the affine factor $q$ in graded products. The norm of the discarded coefficients is added to the error. If the polynomial bounds are $a,b$ and errors $\epsilon,\eta$, add $\epsilon(b+\eta)+a\eta$ for uncertain inputs, as well as the arithmetic allowance in Section 7. Thus this computation controls all Fourier modes.

For each link let $p$ be a finite even real proposal for $r$. One approximate correction $p\gets p+p(1-dp^2)/2$ with truncation and restoration of evenness is used only to improve this proposal. Recheck its mean as $>0.1$ throughout and its polynomial norm as $<3$. Compute

$$
 \delta\ \ge\ \|1-(Ap)(Ap)^*-(Bp)^2\|_1,\qquad \delta<0.01.
$$

Under physical evaluation the norm bounds the supremum, so $p$ never vanishes and its positive mean fixes the sign. The binomial series gives $r=p(1+(dp^2-1))^{-1/2}$ with $\|r-p\|_1\le\|p\|_1\delta$. For the forces multiply $(Ap)p^2,(Bp)p^2$ and add $1.6\delta$ times each upper norm as error. Indeed for $\alpha=1/2,3/2,5/2$ the absolute series of $(1+E)^{-\alpha}-1$ is bounded by $(1-\|E\|_1)^{-\alpha}-1$, at most respectively $1,1.6,3$ times $\|E\|_1$ below $0.01$.

For a displacement in the ball, $\|\Delta A\|_1+\|\Delta B\|_1\le v=2\rho$. Write $a,b$ here for norm bounds on the center $A,B$. The verifier bounds the change of squared distance relative to its center by

$$
 \|\Delta d\,r^2\|_1\le\gamma=2v\|r\|_1^2(\max(a,b)+v)<0.01.
$$

Consequently all physical pair distances exceed $\sqrt{(1-0.01)^2}/3=0.33$ throughout the balls. The same binomial series provides differentiability in $x$ and continuity in $q$ there. For continuity one can first truncate the absolutely convergent series uniformly. Each finite product depends continuously on $q$ by the graded product rule.

Define

$$
 U=\tfrac32 B^2r^5-\tfrac12 r^3,\qquad V=-\tfrac32 A^2r^5,\qquad W_1=-3ABr^5 .
$$

Differentiation gives the rows of the derivative of $(Ar^3,Br^3)$ on $(\Delta A,\Delta A^*,\Delta B)$ as
$(U,V,W_1)$ and $(W_1^*/2,W_1/2,-2U)$, using $dr^2=1$. For the derivative at any point in the ball, the program enlarges the center kernel errors as follows. Put $s=3\gamma$, $w=3v(1+s)\|r^5\|_1$. Add respectively

$$
\begin{aligned}
 &s(\|\tfrac32 B^2r^5\|_1+\tfrac12\|r^3\|_1)+w(b+v),\\
 &s\|V\|_1+w(a+v),\\
 &s\|W_1\|_1+w(\max(a,b)+v).
\end{aligned}
$$

These follow by expanding the changed numerators, e.g. $\|\Delta(AB)\|_1\le v(\max(a,b)+v)$, and applying the binomial bounds to the denominator factors. All norms in these formulas may be replaced by certified upper bounds.

## 5. The finite and infinite estimates in `Cert`

The following details specify the matrix and all tail estimates. For one link, before multiplying by the link multipliers at input and output, the matrix entries for output $k$ and input $l$ are

$$
\begin{array}{c|cc}
 & a_l & b_l\\ \hline
a_k & U_{k-l}+V_{k+l} & ((W_1)_{k-l}+(W_1)_{k+l})/2\\
b_k & (W_1)_{l-k}+(W_1)_{k+l} & -2(U_{k-l}+U_{k+l}).
\end{array}
$$

Subscripts on kernels mean Fourier coefficients. These entries follow by inserting an exponential or a cosine into the two derivative rows. In particular, the two terms of a cosine have coefficients $1/2$. Use an extra factor $q$ for grade-one input and grade-zero output, since only then do two factors of grade one meet. Sum over links and include the kinetic and normalization rows.

For low outputs form the matrix $D$ of constant coefficients in $\xi$ and a nonnegative matrix $E$ bounding the variation, initially ignoring the errors of the three kernel polynomials. The code sums absolute nonconstant coefficients after multiplying by the affine grade factor. For each kinetic row put $g=k f_0+e$, $\Delta=\rho+\sum_{p=1}^6 |c_{f,p}|$. The constant entries are $-Sg^2$ on the diagonal and $-2Skg c_{i,0}$ in the frequency column. Allow variations

$$
 S|k|\Delta(2|g|+|k|\Delta),\qquad
 2S|k|\left(|g|\left(\rho+\sum_{p>0}|c_{i,p}|\right)
 +|k|\Delta\left(\rho+\sum_{p\ge0}|c_{i,p}|\right)\right).
$$

The normalization row is exact. The proposed $L$ is the numerical inverse of the low square block of $D$, with frequency and normalization included. Denote its weighted absolute column sums by $C_i$ and their maximum by $C$. Use weight 1 for the scalar variable. The low part of the defect before kernel errors is bounded by the maximum, over input columns $j$, of

$$
 \frac{\sum_i w_i|\mathbf{1}_{i=j}-(LD)_{ij}|+\sum_i C_i E_{ij}+0.001}{w_j}.
$$

Only $|l|\le M+H$ and the frequency column are needed because the retained kernels have support at most $H$. The code names this maximum `lowZ`.

For the exact force derivative between unweighted sums use

$$
 K_0=4\sum_{\rm links}\big(\|W_1\|_1+
 \max(\|U\|_1+\|V\|_1,2\|U\|_1)\big).
$$

Indeed the horizontal input column uses $U,V$ and a symmetrization of $W_1$, the vertical input uses $W_1,-2U$. The output vertical series is even, so twice its positive-frequency mass is at most the total mass. Each link multiplier costs at most 2. For the kernel approximation error $K_e$ use the same expression with the three norm bounds replaced by their errors and $2\|U\|_1$ replaced by four times its error. This allows for loss of exact evenness in the floating approximation of $U$. In the mixed row the combination of $W_1$ and its explicit reversal is even for every approximation. Add $C K_e$ to the low estimate, which also covers input columns beyond $M+H$.

Write $\ell=1/(M+1)$, $a=f_0-\ell>0$. The tail multiplier from unweighted to weighted sums has bound

$$
 C_t=\frac{\ell^2+1/4096}{S a^2}.
$$

The code uses a lower bound for $S$ here. For the high output part of the defect take

$$
 C_t K_0+
 \frac{\Delta(2(f_0+\ell)+\Delta)}{a^2}
 +\frac{2(f_0+\Delta+\ell)}{a^2}
 \left(\rho+\sum_{|k_i|>M}w_i\sum_p|c_{i,p}|\right).
$$

The last two terms come from the changed diagonal and the frequency column, dividing by $S(k f_0+e)^2$ and using $|e/k|\le\ell$. Adding the high and low bounds is valid for the sum norm. This gives $Z$ including the numerical allowances.

For $Y$, `residual` constructs the coefficients of the kinetic terms through degree 18, adds the projected force polynomials and sums absolute coefficients of the result in each row. Weight the low rows by $C_i$ and all others by $C_t$. Multiply the remaining unweighted uncertainty by $\max(C,C_t)$. It includes $2\epsilon_{Ar^3}+4\epsilon_{Br^3}$ per link, to allow for the positive-frequency extraction even when the stored polynomial has lost symmetry. No unknown tail is set to zero. It is the proposed center alone that has finite support.

## 6. Joining at the singular points and identifying the trace

**Start.** At $q=0$ on P take only $a_0=b_1=1$ and $f=\sqrt{s_2/S}$. In the divided equations the horizontal row reduces to the unit polygon and the vertical row to its linearization with coefficient $\sum_j E_1^2/d_j^3=s_2$. In physical variables the vertical component vanishes. The exact start is within $2\cdot10^{-9}$ of the first center by `start` and the constant bounds below. Uniqueness identifies it.

**Switch.** At $q=0$ on S keep only grade zero. Write $\beta$ for this solution's $b_1$. Its surviving equations are exactly the physical equations on P at $q_P=\beta^2$ after dividing the surviving vertical coefficients by $\beta$ for storage. This observation uses only the grade-zero rows of S. The grade-one rows have been needed to continue away from the switch.

Here and at the endpoint we spell out generous bounds for the identification tests. Let $\varepsilon=5\cdot10^{-9}$. In `connect`, the evaluated S center has $0.4<b<0.52$ in the $b_1$ slot and weighted retained vertical mass below $0.6$. Its projection and division by $b$ are within $10^{-9}$ of the last P center at $b^2$. The latter parameter has normalized coordinate of magnitude below $0.98$ in that cell, and the derivative of this center in $q_P$ has norm below 3 by the polynomial coefficient sum. Allow $10^{-10}$ slack on these scalar tests. Then $|\beta-b|\le\varepsilon+10^{-11}$ and $|\beta^2-b^2|<2\varepsilon$, so the exact parameter remains in the same cell. Projection and division change the center comparison by less than $9\varepsilon$, using $1/0.39+0.61/0.39^2+1<8$. Moving the P center costs at most $7\varepsilon$. The combined error is below $\rho_P$. Hence the S start is the same physical solution as P at $\beta^2$.

**Endpoint.** At $q=1$ on S, let $P_*$ permute the horizontal coefficients by $k\mapsto-1-k$ and leave the vertical ones fixed. For $f>1$ the physical equations admit the involution

$$
 (a,b,f)\longmapsto\big((f-1)^{2/3}P_*(a,b),\ f/(f-1)\big).
$$

Indeed the horizontal operation before scaling is $W\mapsto e^{-is}\overline W$. It applies the same orthogonal map at every body since the spatial phase cancels the extra time-shift phase. The forces transform accordingly. The kinetic squares at corresponding modes acquire the common factor $(f-1)^{-2}$, and the length scaling restores the inverse-square force law. The forbidden modes are invariant and $a_{-1}=a_0$ is preserved.

The last S center at 1 has weighted position norm below 2, horizontal permutation defect below $10^{-9}$ and frequency within $10^{-10}$ of 2. The test includes the reflected indices just outside the finite support. The permutation has norm below $1.02$ since $(2|k|+1)/(4096+k^2)<0.02$. For the exact zero $|f-2|<5.2\cdot10^{-9}$, so the change of scale from 1 is below $5.2\cdot10^{-9}$ and $|f/(f-1)-2|<5.3\cdot10^{-9}$. The transformed position is within

$$
 1.02(1+6\cdot10^{-9})\varepsilon+
 2.01\cdot 1.02\cdot 5.2\cdot10^{-9}+1.1\cdot10^{-9}
$$

of the center, by the triangle inequality. Including frequency leaves the transformed zero inside $\rho_S$. By uniqueness $f=2$ exactly and $a_k=a_{-1-k}$.

**Geometry.** With $\theta=\Omega t_{\rm physical}$ the inertial trace now lies in the $xz$ plane and has coordinates

$$
 X(\theta)=\sum_k a_k\cos((2k+1)\theta),\qquad
 Z(\theta)=\sum_{k>0} b_k\sin(2k\theta).
$$

For $0<\theta<\pi$ bound $-X'(\theta)/\sin\theta$ from below. With $h=|2k+1|$, use $a_k$ for $h=1$, $-3a_k$ for $h=3$ and $a_k>0$, and $-h^2|a_k|$ otherwise. This uses $\sin(3\theta)/\sin\theta=4\cos^2\theta-1$ and $|\sin(h\theta)|\le h\sin\theta$. Also use $b_1-\sum_{k>1}k|b_k|$ for the vertical margin. The center margins exceed $0.08$ and $0.30$ with $b_1>0.4$. The first functional is Lipschitz with constant at most $16385$ since $(2k+1)^2\le16385w_k$. The second has constant at most 32. Even allowing $10^{-8}$ for scalar evaluations, both remain strictly positive at the zero.

Thus $X$ strictly decreases on $(0,\pi)$, and the only other possible time with the same abscissa is $2\pi-\theta$. The ordinates are opposite. The vertical margin implies $Z$ has the sign of $\sin 2\theta$ wherever nonzero sine occurs, and $Z'$ is nonzero at every zero of that sine. This proves regularity also at $0,\pi$. The only distinct matching times are $\pi/2,3\pi/2$, both giving the origin. Their horizontal velocities are opposite and nonzero, and the vertical velocities equal and nonzero, giving transversality.

Finally take $q_P=2\lambda\beta^2$ on $0\le\lambda\le1/2$ and $q_S=2\lambda-1$ on $1/2\le\lambda\le1$. The physical $b_1$ is positive after the start since it is $\sqrt{q_P}$ on P and the S center bound is $>0.35$ before the radius allowance. The solution therefore stays nonconstant. Multiplication by the grade factors is continuous, and $\nu=\Omega f>0$. This gives the requested path in $(0,\infty)\times C^2$. At the endpoint $x_j(t)=x_0(t+j\zeta/\Omega)$ directly from the prescribed symmetry. The assertion is about existence, with no global uniqueness or frequency monotonicity assumption.

## 7. Arithmetic audit

The verifier uses forward error bounds. The following details give the arithmetic model and margins so that the numerical inequalities can be checked independently.

* Use IEEE binary64 with round to nearest, gradual underflow, normal evaluation order, no fast math or fused contraction. The convolution accumulator has at least 64 significand bits. All center data and entries of $L$ are regarded as exact stored numbers after proposal. Power-of-two grid operations and weights are exact. Binary64 unit roundoff is $u=2^{-53}$, and accumulator unit roundoff is at most $2^{-64}$. For a sum of products use the sum of absolute contributions times $\gamma_j=ju/(1-ju)$ if each term encounters at most $j$ rounded operations, by multiplying the individual $1+\delta$ factors. For cancellation use absolute errors with the unreduced terms.
* `constants.py` checks the literals for $d_j,S,f_{\rm start}$ against intervals of absolute error $10^{-15}$ using exact fractions, Machin's identity for $\pi$ and alternating series. The initial frequency uses $s_2/S=4-\sum_j d_j/S$. The sine table extends by exact sign and index changes. Its nonzero entries have magnitude above $0.68$. The rational check also verifies a relative error below $4\cdot10^{-16}$ for each nonzero link after binary conversion. Thus the $1.5\cdot10^{-15}$ allowance on link input mass covers conversion, multiplication and halving. The residue calculation also budgets $4\cdot10^{-15}$ times the output polynomial masses with the vertical factor 2. The tail denominator uses the stored $S$ decreased by $10^{-12}$.
* Each call to `up` adds relative slack $10^{-11}$ and absolute slack $10^{-280}$. Between inflations, sums of nonnegative majorants have fewer than 5000 terms (at most $14\cdot313$ for a full discarded product, at most $19\cdot235$ residual coefficients). Their relative accumulation error is below $6\cdot10^{-13}$. The few further products and divisions fit in the remaining slack. In the denominators $f_0-\ell>0.94$ and $1-Z>0.19$ on the accepted cells, so subtraction does not amplify rounding appreciably. Signed differences used for small residuals have separate allowances below. Subnormal rounding contributes at most $2^{-1074}$ per binary64 operation in addition to the relative model. Even $10^9$ such contributions with amplification $10^{20}$ between inflations would be below the absolute slack. The validated products here have factors bounded by the input guards (position mass below 5, inverse distance proposal norm below 3, $|k|\le103$, $C<30$), with no such large amplification required. The untrusted proposal stage has no role in these estimates.
* `mul` has at most $2(6+1)(2H+1)\le2198$ additions to any one extended accumulator. Each summand uses at most two binary64 products, then the accumulated value is scaled and stored. Even using $2198$ extended roundings, four binary64 roundings and their product corrections costs less than $7\cdot10^{-16}$ times the absolute contributions. Splitting a product into $q_0$ and $h$ terms costs no increase of the absolute mass since $q_0+h\le1$. The code allows $1.5\cdot10^{-15}$ times the polynomial norm product including scale, and $10^{-15}$ times the absolute input sum for `add`. Uncertainty propagation and truncation losses are additional. The correction of the inverse distance is a proposal only. Its final residual is recomputed from scratch.
* In `residual`, a coefficient has at most 49 kinetic summands (two freely chosen degrees) and four force summands. Each kinetic summand uses fewer than 12 operations before addition. The majorant `mass` replaces $|k c_{f,p}+e\mathbf{1}_{p=0}|$ by $|k c_{f,p}|+e\mathbf{1}_{p=0}$, so the estimate also covers cancellation. The allowance $5\cdot10^{-14}$ times this mass exceeds $\gamma_{70}$ plus the relative error of $S$. There is another $10^{-14}$ for the normalization. Weighting the resulting uncertainties by the largest column bound is safe.
* Here are coarse bounds for the $0.001$ allowance on the low derivative columns. There are at most 77 low rows including the scalar, with weights below 1.16. In one entry the absolute mass before cancellation in the link polynomial is at most $4\cdot4\cdot4\cdot32=2048$ by the checked kernel norms. Even the absolute kinetic mass of a frequency column is below $2\cdot 3.33\cdot25\cdot56\cdot5<47000$. For a diagonal it is below $3.33\cdot56^2$. Counting the constant term and the variation estimates together, $2\cdot10^5$ bounds the absolute input mass per entry, including overlap in the variation terms. In computing $D,E$ each contribution passes fewer than 100 binary64 operations (four links, seven degrees, and at most two kernel terms per link per degree). The error from those operations and the constants is below $3\cdot10^{-14}$ times this mass per entry. After multiplication by $L$ its weighted column effect is at most $77\cdot30\cdot 2\cdot10^5\cdot 3\cdot10^{-14}<1.4\cdot10^{-5}$. The residual dot products of length at most 77, absolute values and final sum require fewer than 400 roundings along any contribution, giving less than $3\cdot10^{-5}$ further error by the same mass bound. These estimates leave slack within $0.001$ even after dividing by the column weight. The kernel error term and high-output bound use nonnegative sums with `up` and the high-output bound includes an extra $10^{-10}$.
* For the junction tests Horner evaluation over $[-1,1]$ costs at most $\gamma_{12}$ times the absolute coefficient sum. The position mass is below 5, the frequency mass below 2.2, and the center weights below 2.1. The switch evaluation divides by $b>0.4$ and uses $h=1/128$, with the argument error controlled by the checked slope bound. Even $10^{-11}$ covers these effects and the weighted distance sums, and is added in `distance`. The other scalar comparisons in Section 6 allow more than $10^{-10}$ total slack where needed. For the geometry sums the largest multiplier is $129^2$ and fewer than 200 terms are summed, so $10^{-8}$ suffices.

The three injected failures in the reproduction instructions test the sign check, the inclusion test and the matching test. The routine `direct` samples the original physical forces as an independent implementation check. Only the norm inequalities, including their infinite tails, certify the paths.
