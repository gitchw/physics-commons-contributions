# Quantitative regular volume at the Hénon–Heiles energy 1/8

## 1. Result and scope

Use the Hamiltonian

$$
 H=\tfrac12(p_x^2+p_y^2+x^2+y^2)+x^2y-y^3/3
$$

on the bounded component $M$ of $H=1/8$. Write $\mu$ for normalized microcanonical volume and $\lambda^+$ for the largest Lyapunov exponent per unit flow time. All area estimates below use the canonical area of a section.

**Theorem.** There are three pairwise disjoint invariant solid tori about the straight-line periodic orbits, with union $W$, such that

$$
 \mu(W\cap\{\lambda^+=0\})>1.5\cdot10^{-9},
 \qquad
 \limsup_{t\to\infty}t^{-1}\log\|D\varphi_t|_{T_zM}\|
 \le 10^{-119}\quad(z\in W).
$$

In particular $\mu\{\lambda^+>0\}<1-1.5\cdot10^{-9}$. Any positive-exponent part in $W$ contributes at most $10^{-119}\mu(W)$ to the Lyapunov integral for the time-one entropy. These conservative bounds leave the sign of that entropy open.

More locally, use $y=0,\ p_y>0$ about the vertical orbit, with $(x,p_x)=S(Q,P)$ as specified in §2 and $z=Q+iP$. For **every** $0<r\le10^{-5}$, put $q=(r/10^{-5})^2$. In

$$
 r^2\le |z|^2\le 2r^2
$$

a union of analytic invariant circles with zero flow exponents occupies at least $1-10^{-3}q$ of the area. The same holds in the rotated sections. The inner and outer boundaries of these round annuli need not themselves be invariant. The uniform exponent estimate also covers the gaps between certified circles.

Hénon and Heiles [1, p. 76] discussed islands numerically. The straight-line orbit and its transverse Hill equation are classical [2, Eqs. (27)–(29) and following discussion]. Wilczak and Barrio [3, Thm. 7.1] already proved stable periodic orbits with surrounding invariant tori on a branch whose energy range includes $1/8$. We make no priority claim for qualitative stability, a nonzero twist or the existence of tori. The contribution here is an explicit area and normalized flow-volume certificate at this energy, together with uniform control of exponential growth in the enclosed regions. The construction is independent of the numerical data of [3]. The triangular frame in §6 is a two-dimensional version of the parameterization method in [4, Eqs. (12)–(13)]. All estimates needed for the iteration are given here.

## 2. A single real orbit and a cubic jet

The section condition gives $p_y=(1/4-x^2-p_x^2)^{1/2}$. The axial solution $Y$ starts at $(Y,Y')=(0,1/2)$ and satisfies $Y''=Y^2-Y$. Define fundamental matrices $A(t),B(t)$, initially the identity, for the scalar equations

$$
 X''=-(1+2Y)X,\qquad L''=(2Y-1)L,
$$

respectively, in position-velocity order. Let $T$ be the next upward zero of $Y$. The return map on $(x,p_x)$ has linear part $A(T)=(\begin{smallmatrix}a&b\\ c&d\end{smallmatrix})$, with determinant one. Put

$$
 C=(a+d)/2,\quad D=(1-C^2)^{1/2},\quad
 u=(b/D)^{1/2},\quad v=(C-a)u/b,\quad w=1/u,\qquad
 S=\begin{pmatrix}u&0\\v&w\end{pmatrix}.
$$

Then $S^{-1}A(T)S=(\begin{smallmatrix}C&D\\-D&C\end{smallmatrix})$. Use complex coordinates $(z,\zeta)=(Q+iP,Q-iP)$, independent in complex estimates and conjugate on the real plane. The linear action is $(\lambda z,\bar\lambda\zeta)$, where $\lambda=C-iD=e^{i\alpha}$. Reflection of $x,p_x$ makes the return map $F$ odd. The map preserves area because the Hamiltonian flow preserves the symplectic form, the time-correction terms pair with $dH$ on the energy surface, and the restricted form is $dx\wedge dp_x$. Thus $F$ also preserves $dz\wedge d\zeta$.

For initial data $(x,p_x)=\epsilon(f,g)$ write $x=\epsilon X+\epsilon^3 R+\cdots$, $y=Y+\epsilon^2 L+\cdots$. Here $X$ has initial pair $(f,g)$, and the inhomogeneous variations satisfy

$$
 L''=(2Y-1)L-X^2,\quad (L,L')(0)=(0,-f^2-g^2),
 \qquad R''=-(1+2Y)R-2XL,\quad(R,R')(0)=0.
$$

The hitting time is $T-2\epsilon^2 L(T)+O(\epsilon^4)$. Hence the cubic is the pair

$$
 (R-2LX',\,R'+2LX)(T).
$$

Its values on $(1,0),(0,1),(1,1),(1,-1)$ determine it by polarization. Transform inputs by $S$, outputs by $S^{-1}$ and take the first complex component. Denote the resulting cubic by $\sum_{j=0}^3 c_j z^j\zeta^{3-j}$. Put $\beta=\operatorname{Im}(\bar\lambda c_2)$.

The integer interval verification in `verify.py` yields

$$
\begin{gathered}
 7.543259<T<7.543260,\quad -1.087<2C<-1.086,\\
 1.36<u<1.37,\quad .04<v<.06,\quad .73<w<.74,\\
 75<\beta<76,\qquad \sum |c_j|<180,\qquad
 |\lambda^k-1|>.009\quad(k=2,4,\ldots,302).
\end{gathered}
$$

The cubic radial cancellation follows analytically from area preservation in §4. Inclusion of zero in the numerical enclosure alone would not prove equality.

### Interval algorithm and error bounds

In the default replay, all interval endpoints are integers in units of $10^{-42}$, with outward division, integer square roots and four-corner products. Complex arithmetic uses pairs of real intervals. Use time cells of length $1/16$ numbered $0,\ldots,120$. On each one compute ordinary Taylor coefficients to degree 35 at the left end by convolution on the right sides of the second-order equations and division by $(k+1)(k+2)$ for coefficient $k+2$. The ordering is $Y$, the two columns each of $A,B$, then the four triples $X,L,R$.

In a given cell divide those positions and velocities by weights $1$, $100$ for all fundamental columns and $(100,10^4,10^6)$ for each triple. At the left endpoint each rescaled datum is bounded by 2, checked anew. The absolute values of the rescaled position coefficients of degree $n$ are at most $2\cdot2^n$. Indeed, with this induction hypothesis the right side at degree $k$ is bounded by $(2+12(k+1))2^k$, since the sum of the quadratic coefficient magnitudes after rescaling is at most 3. This suffices after division and proves convergence by majorization. For both position and velocity, the omitted tails on the cell are bounded by

$$
 64(N+2)8^{-(N+1)}\quad(N=35)
$$

in rescaled units, by summing $32\sum_{n>N}n8^{-n}$. The program adds these tails with the respective weights after Horner evaluation, including when the argument is an interval. The optional refinement uses 50 decimal places and $N=39$ with the same tail formula.

The cell boxes give $Y'>.49$ in cells 0, 1, 119, 120 and $Y'<-.49$ in 76 through 79. In cells 2 through 75, $Y>.05$, and in 80 through 118, $Y<-.05$. Bisection in cell 120 verifies opposite signs at the bracket ends, then interval evaluation over the entire final bracket encloses the jet at $T$. No rounded event time is substituted. These checks also distinguish a first return from a later iterate.

## 3. Explicit holomorphic domain and first return

Let $G_A(t,s)=A_{12}(t)A_{11}(s)-A_{11}(t)A_{12}(s)$, the position response to unit acceleration at $s$, and define $G_B$ similarly. For $0\le t\le T$ the verified upper bounds are

| derivative in $t$ | row norm of $A(t)S$ | absolute entry of last column of $B(t)$ | $\int_0^t \lvert G_A\rvert\,ds$ | $\int_0^t \lvert G_B\rvert\,ds$ |
|---|---:|---:|---:|---:|
| 0 | 1.40 | 6.10 | 8.70 | 16.10 |
| 1 | 1.80 | 7.50 | 4.00 | 19.30 |

In the last row the integrands are absolute values of the differentiated kernels and the matrix entries are from the velocity row. For fixed target cell $i$, interval-evaluate the kernel on its product with each source cell $j\le i$, add the suprema times $1/16$, then maximize over $i$. The diagonal cell is included in full. The Euclidean row norms work for complex data since $|Q|^2+|P|^2=(|z|^2+|\zeta|^2)/2$.

Set $\rho=.01$ and take $|z|,|\zeta|\le\rho$. The squared Frobenius norm of $S$ is below 2.44, so the positive square-root branch gives $|p_y(0)-1/2|\le2.5\rho^2$ by rationalizing. For $l=y-Y$, the nonlinear forcing terms in the transverse and longitudinal equations are $-2xl$ and $l^2-x^2$. Bootstrap $|x|\le2\rho,\ |l|\le110\rho^2$ through $T$. With $m=4+110^2\rho^2$, variation of constants gives

$$
\begin{aligned}
 |x|/\rho&\le1.4+8.7\cdot440\rho^2<2,&
 |l|/\rho^2&\le6.1\cdot2.5+16.1m<110,\\
 |x'|/\rho&\le1.8+4\cdot440\rho^2<2,&
 |l'|/\rho^2&\le7.5\cdot2.5+19.3m<120 .
\end{aligned}
$$

Strict improvement and continuation justify the bootstrap. These estimates hold with any smaller positive radius as well.

Continue to complex times $T+h$ with $|h|\le.03$. On this disk $|y|<.03$, $|y'-1/2|<.014$, $|x|,|x'|<2.1\rho$. Indeed, integration along each radius improves these bounds using $|y''|\le.03+.03^2+(2.1\rho)^2$ and $|x''|\le1.06\cdot2.1\rho$, starting from the preceding estimates. On the boundary $|y(T+h)-h/2|\le.011+.03\cdot.014<.015$. Rouché's theorem and transversality give one simple holomorphic root. For real inputs the cell signs above persist away from the crossing cells, the velocity signs persist inside them, and the root is the first upward return. In particular its time lies in $(7.5,7.6)$. Transforming back by $S^{-1}$ gives

$$
 \|F\|_\rho\le5\rho
$$

in componentwise supremum on the complex bidisk, since $2.1(w+|v|+u)<5$. This is the only analytic tail information about the physical map needed beyond its cubic.

## 4. Finite normalization without computing a high-order jet

Use $t_*=.00015$ and $F_*(Z)=F(t_*Z)/t_*$, with $Z=(z,\zeta)$ now dimensionless in this section. Let $\Lambda$ be the diagonal linear part. Use the sum of absolute Taylor coefficients per component and the maximum over components. Products obey the scalar convolution bound. We construct an odd polynomial $B_*=\mathrm{Id}+H_*$ (identity plus terms starting in degree 3) and a polynomial $g$ without constant term so that, with $J=z\zeta$,

$$
 R_*(Z)=(\lambda z(1+g(J)),\bar\lambda\zeta(1+\bar g(J))),
 \qquad F_* B_*=B_* R_*+O_{\ge303}.
$$

Juxtaposition of maps denotes composition, bars on polynomials conjugate their coefficients, and the remainder starts at the specified total degree. Take degrees at most 301 for $B_*$ and 150 for $g$. The first component of $H_*$ contains no terms with exponent difference $j-k=1$ and the second has the conjugate restriction.

Here are details of the induction and the numerical margins. In each odd degree through 301, the resonant projection of $(F_*-\Lambda)B_*$ in component one gives $\lambda z g$ at that degree, since substitution of $R_*$ preserves exponent differences. Off resonance the equation divides by $\lambda^{j-k}-\lambda$ up to sign. Its modulus exceeds .009 by §2, as $j-k-1$ is nonzero even and has magnitude at most 302. The other component is conjugate. Both the nonlinear composition and $H_* R_*-H_*\Lambda$ at this degree use only previously determined nonlinear terms.

Uniform bounds for the partial coefficient sums are

$$
 \|H_*\|_1\le b_*=.001,\qquad \|g\|_1\le g_*=.000006 .
$$

Indeed, Cauchy's coefficient estimates from §3 and the cubic bound give

$$
 \|(F_*-\Lambda)B_*\|_1
 \le180t_*^2(1+b_*)^3+
 5(1+b_*)\sum_{\substack{n\ge5\\n\ {\rm odd}}}(n+1)
 \left(\frac{t_*(1+b_*)}{\rho}\right)^{n-1}<g_* .
$$

For the nonresonant sum the numerator is bounded by $g_*+b_*((1+g_*)^{301}-1)<.009b_*$. Apply these two estimates to the **entire** truncation up to the new degree using the previous partial polynomials on the right. This closes the induction.

Although $B_*$ was not required to be symplectic, the radial change under $R_*$ vanishes through the required order. In fact put $J_1=J(1+g)(1+\bar g)$, so $\det DR_*=J_1'(J)$. Taking determinants in the differentiated conjugacy gives

$$
 \det DB_*=(\det DB_*)\circ R_*\ J_1'(J)+O_{\ge302}.
$$

Project onto equal powers of $z,\zeta$, writing $d_0(J)$ for this projection of $\det DB_*$. Then $d_0(J)=d_0(J_1)J_1'+O(J^{151})$. Integrate formally from zero and invert the primitive, whose linear coefficient is one. Thus $J_1=J+O(J^{152})$. It follows that $\Omega=-i[\log(1+g)]_{\le150}$ is real-coefficient, with

$$
 \Omega'(0)=\beta t_*^2,\qquad \|\Omega\|_1\le .0000061 .
$$

Replace $1+g$ by $\exp(i\Omega)$ and its conjugate by $\exp(-i\Omega)$ in $R_*$, calling the resulting map $R_0$. This preserves the conjugacy through degree 301. On the unit bidisk the difference $F_* B_*-B_* R_0$ is bounded by 400, using $5\rho/t_*$ and $(1+b_*)\exp(301\|\Omega\|_1)$. By the one-variable Schwarz bound on each complex radial line,

$$
 \|F_* B_*-B_*R_0\|_{\infty,\,s}\le400 s^{303}\qquad(0<s\le1).
$$

The degree 301 here represents a finite existence and norm argument. No assumption of convergence of the full Birkhoff series enters.

## 5. Polar coordinates, frequency and defect

Fix $r,q$ as in §1. In the physical section use
$z=r\sqrt I\,e^{i\theta},\ \zeta=r\sqrt I\,e^{-i\theta}$, with angle period $2\pi$. Write $f$ for the lift of $F$ in these coordinates. The area element is $(r^2/2)\,dI\,d\theta$ in absolute value. For a real parameter $a\in[1,2]$ put

$$
 \omega(a)=\alpha+\Omega((r/t_*)^2a).
$$

Define $K_0(\theta,a)$ by applying $t_*B_*(\,\cdot\,/t_*)$ to the physical polar input $(\theta,a)$ and converting back to polar coordinates. In complex domains choose square roots with positive real part and take the angle correction as the difference of the two log ratios divided by $2i$, using logs near one.

For $|\operatorname{Im}\theta|\le1/4$ and complex distance of $a$ from $[1,2]$ at most $1/4$, both input moduli are between $.67r$ and $1.93r$. Each complex coordinate increment has modulus at most $b_*t_*(2r/t_*)^3<.000036\,r q$. Consequently

$$
 \|K_0-(\theta,a)\|_\infty\le.00015q,\qquad
 \|E_0\|_\infty\le10^{-255}q^{151},\qquad
 E_0=f(K_0)-K_0(\theta+\omega(a),a).
$$

For the second inequality, the physical complex-coordinate defect is bounded by $400t_*(2r/t_*)^{303}<10^{-260} r q^{151}$. The model output before $B_*$ is rotated by $\omega$, with $|\omega-\alpha|<10^{-6}$ in the stated domain, so after $B_*$ the two moduli remain between $.66r$ and $2r$. The product divided by $r^2$ and the log ratios cost less than $10/r$ on these comparisons. Lifts agree by continuity from the linear limit. Also

$$
 6\cdot10^{-9}q\le\omega'(a)\le10^{-8}q .
$$

Indeed the leading derivative is $\beta r^2$, and the remaining terms are bounded by $.0000061\cdot2(r/t_*)^4\cdot2.25<10^{-9}q^2$, since $n x^{n-1}$ decreases for $n\ge2$ at $x\le2.25/225$.

We give two useful derivative controls for $f$. On the domain with both widths $1/3$ in $(\theta,I)$,

$$
 \|f-(\theta+\alpha,I)\|_\infty\le 2\cdot10^{-6}q.
$$

Indeed the input moduli are between $.58r$ and $2.2r$. With $L(v)=v^4(6-4v^2)/(1-v^2)^2$ the odd sum in §4, the nonlinear complex output in either coordinate is bounded by $2.2r[180(2.2r)^2+5L(2.2r/\rho)]<2.2r\cdot10^{-7}q$. Products and logs give the estimate. By Cauchy on widths $1/6$, each partial derivative of orders 1 through 3 of this perturbation is bounded by $.01q$ (in fact the second derivatives are below $.001q$).

On the real domain $.99<I<2.01$ the angular component satisfies the sharper estimate

$$
 \partial_I f_1=r^2 A_0(\theta)+e,\quad
 A_0(\theta)=\operatorname{Im}\sum_{j=0}^3\bar\lambda c_j e^{i(2j-4)\theta},
 \quad |e|\le10^{-9}q^2 .
$$

To see this, divide the first complex output by $\lambda z$. Beyond 1 and the cubic ratio the tail has size at most $5L(\sqrt{2.01}\,r/\rho)<1.4\cdot10^{-10}q^2$. Its $I$ derivative is bounded by the termwise majorant $\sum_{m\ge2}5(2m+2)m(2.01)^{m-1}(r/\rho)^{2m}<2\cdot10^{-10}q^2$. The cubic ratio is bounded by $180r^2 I$ and its derivative by $180r^2$. Differentiating the logarithm now gives the stated error. In particular $\langle A_0\rangle=\beta$, $\|A_0\|_\infty\le180$, $\|A_0'\|_\infty\le720$, where brackets denote angle average.

## 6. A quantitative invariant-curve argument

We include details to make the very small scales and the parameter dependence checkable. Set $\gamma=10^{-14}q^2$. Keep the compact subset $\mathcal A$ of $[1,2]$ on which
$|e^{ik\omega}-1|\ge\gamma/k^2$ for every integer $k\ge1$. For each $k$, the forbidden frequencies are covered by intervals of length $\pi\gamma/k^3$ about multiples of $2\pi/k$, by the chord bound on the unit circle. At most $1+k$ meet the frequency interval by §5. Thus the deleted length in $a$ is at most

$$
 \frac{\pi\gamma}{6\cdot10^{-9}q}\sum_{k\ge1}(1+k)k^{-3}<.00003q .
$$

### Norms and the linear equation

For a periodic scalar on an angle strip of width $s$ use the supremum plus its Lipschitz constant in $a\in\mathcal A$, in the same supremum norm. This is a product norm. For vectors and matrices use the largest entry norm, counting factors of two in matrix multiplication. For lifts apply norms to periodic differences or derivatives. A subscript $+$ denotes the shift by $\omega(a)$. Shifting a periodic function adds at most $10^{-8}q$ times the supremum of its angle derivative to the norm. Cauchy's estimate for one derivative on a strip narrowed by $\delta$ costs $\delta^{-1}$, also for differences in $a$.

For zero-average $b$ the zero-average solution of $u_+-u=b$ satisfies

$$
 \|u\|_{s-\delta}\le 10^{24}q^{-3}\delta^{-6}\|b\|_s,\qquad 0<\delta<1.
$$

Indeed the Fourier multipliers for $k\ne0$ have magnitude at most $k^2/\gamma$ and Lipschitz constant at most $10^{-8}q|k|^5/\gamma^2$ by differencing their two denominators. Use the strip bound on Fourier coefficients, including differences, and $\sum_{k\ge1} k^5 e^{-k\delta}\le e\,5!\,\delta^{-6}$ by comparison with the integral over $[k,k+1]$ for each term.

### Newton step

Allow a temporary scalar translation $\eta(a)$ and write
$K=(U,V)$, $E=f(K)+(0,\eta)-K_+$ and $e_s=\|E\|_s$. Initially take $s=1/8$, $\eta=0$ and the $K_0$ of §5. Primes on functions of angle denote angle derivatives. In the step assume

* $\|K-(\theta,a)\|_s\le .001q$, the first angle derivative of this difference has norm at most $.01q$, and the second at most $.11q$.
* $\delta^{-1}e_s\le10^{-5}$, with $0<\delta\le.01$.

The first three initial bounds follow from $.00015q$ by Cauchy with factors $1,8,128$ and an additional factor 5 for supremum plus parameter Lipschitz norm. Strict room is left in each. The result for $E_0$ similarly gives initial norm below $10^{-250}q^{151}$.

Use the determinant-one frame and torsion function

$$
 P=\begin{pmatrix}U'&0\\ V'&1/U'\end{pmatrix},\qquad
 A=P_+^{-1} Df(K) P,\qquad
 B=\frac{\partial_I f_1(K)}{U'U'_+}.
$$

The norms of $P,P^{-1}$ and their shifts are below 3 by the derivative hypotheses. We have $\|B\|_s\le q$. For example the numerator has supremum at most $.01q$ and Lipschitz constant at most $.001q(1+.002)$ by §5 and the straight segment between the two arguments. Each inverse factor has norm below 2. Moreover,

$$
 \langle B\rangle\ge5\cdot10^{-9}q,\qquad
 \|1/\langle B\rangle\|\le10^{17}/q.
$$

For the first inequality compare the real average to $\beta r^2$. The error from changing angle in $A_0$ is at most $720r^2\cdot.001q$ and the remainder at most $10^{-9}q^2$. The reciprocal product differs from one by less than .021, multiplying a numerator bounded by $1.9\cdot10^{-8}q$. This leaves the claimed margin. The second inequality follows by differencing reciprocals.

The first column of $A$ is $(1,0)^t+P_+^{-1}E'$, and the upper right entry is $B$. As $\det A=1$ the error in replacing $A$ by $A_0^*=(\begin{smallmatrix}1&B\\0&1\end{smallmatrix})$ is bounded on $s-\delta$ by $50\delta^{-1}e_s$. In fact if the first column is $(1+d_1,d_2)^t$, the lower right entry is $(1+Bd_2)/(1+d_1)$ and each $\|d_i\|\le6\delta^{-1}e_s$.

Put $R=P_+^{-1}E$. For the corrections $K\gets K+P(\xi,\nu)^t$, $\eta\gets\eta+\Delta$, solve

$$
 \Delta=-\langle R_2\rangle,\quad
 \nu_+-\nu=R_2+U'_+\Delta,\qquad
 \xi_+-\xi=R_1+B\nu.
$$

The first right hand side has zero average since $\langle U'_+\rangle=1$. Choose its zero-mean solution $\nu_0$, then add the constant $-\langle R_1+B\nu_0\rangle/\langle B\rangle$ to obtain $\nu$. Take $\xi$ of zero mean. This exactly cancels the linearized error with $A_0^*$ in place of $A$.

For clarity the following upper bounds are multiples of $e_s$.

| Quantity | Width | Multiplier |
|---|---|---:|
| $R,\Delta$ | $s$ | $6$ |
| $\nu_0$ | $s-\delta$ | $2\cdot10^{25}q^{-3}\delta^{-6}$ |
| $\nu$ | $s-\delta$ | $4\cdot10^{42}q^{-3}\delta^{-6}$ |
| $\xi$ | $s-2\delta$ | $10^{67}q^{-5}\delta^{-12}$ |
| correction of $K$ | $s-2\delta$ | $10^{68}q^{-5}\delta^{-12}$ |
| same, through two derivatives | $s-3\delta$ | $10^{70}q^{-5}\delta^{-14}$ |

These follow successively from the two Fourier solves, the reciprocal bound and Cauchy. In the first solve $\|U'_+\|<2$, so the right side costs at most $18e_s$. The constant correction uses $6e_s+q\|\nu_0\|$. The second solve uses $6e_s+q\|\nu\|$.

Provided the correction has norm below .001, the new defect obeys

$$
 e_{s-3\delta}^{\rm new}\le10^{142}q^{-10}\delta^{-24}e_s^2 .
$$

Indeed the uncancelled linear term is $P_+(A-A_0^*)(\xi,\nu)^t$. The nonlinear Taylor remainder costs at most 10 times the square of the norm of the correction on $s-2\delta$. To check the latter in the parameter norm, integrate the second derivative on the correction segment. Its entries are bounded by $.01q$ and their Lipschitz constants by $.01q$ times the sum of the two component Lipschitz constants of the segment, below 2 in sum. All evaluations remain inside the widths $1/6$ of §5. The shift in the linearized equation acts on the correction exactly, with no differentiated parameter shift left over.

### Convergence and area

Take $\delta_n=.01\cdot2^{-n}$ and lose $3\delta_n$ at each step. The widths remain above .06. The recurrence gives by induction

$$
 e_n\le10^{-240}q^{151}2^{-40n}.
$$

Indeed the next bound is at most $10^{-290}q^{292}2^{-56n}$. The correction bounds through second derivatives sum to less than $10^{-130}q$, verifying all the induction hypotheses and the segment condition. Thus a limiting analytic-in-angle, Lipschitz-in-parameter embedding $K_\infty$ solves the translated equation.

Each real curve is a graph winding once, and its image under $F$ would be the same graph translated vertically by $-\eta$ in $I$. The enclosed area of a graph is $(r^2/2)\int_0^{2\pi} I(\theta)\,d\theta$. The return map is an area-preserving injection on the disk in question, fixes its center and takes the interior onto the interior of the image curve. Injectivity follows from uniqueness of a previous intersection for a first-return map. Therefore $\eta=0$. This uses the physical return map, without requiring $B_*$ to be canonical.

On real arguments each component deviation of $K_\infty$ from $(\theta,a)$ is below $.00016q$ in supremum and below $.00061q$ in both parameter Lipschitz constant and angle derivative, by §5, Cauchy with radius $1/4$ and the correction sum. Restrict $a$ to $\mathcal A\cap[1+.00016q,2-.00016q]$. At fixed physical angle solve $U(\theta,a)$ for $\theta$ using its increasing lift. The Lipschitz constant of this inverse in $a$ is at most $d/(1-d)$, $d=.00061q$. Hence the resulting graph height differs from $a$ by a function with parameter Lipschitz constant at most $d/(1-d)$. Its image has length at least

$$
 (1-d/(1-d))(1-.00032q-.00003q)>1-.001q
$$

by the Lipschitz bound on the inverse of the height map. The graph family is compact. Integrating over angle proves the section area estimate. For an invariant circle the exact frame $P$ gives upper triangular unipotent derivative matrices with bounded entries, so products grow at most linearly on it. Section derivatives have zero exponential rate there.

## 7. A bound including the gaps

In the original polar coordinates at scale $r$, choose one invariant graph entirely within $1.01\le I\le1.02$ and another entirely within $1.98\le I\le1.99$. For example choose parameters in $[1.012,1.018]$ and $[1.982,1.988]$ using the deleted-length bound. Let $\mathcal D_r$ be the closed disk inside one such outer graph. The first return maps it bijectively onto itself. We claim on this whole disk that the upper exponential rate per return is at most $10^{-119}q^{76}$.

Every noncentral orbit in the disk stays in a closed annular band $1.01\le I\le1.99$ at some fixed scale $r'\le r$. If its initial squared radius is at least $1.5r^2$, use the preceding two graphs and $r'=r$. Otherwise use $r'=|z|/\sqrt{1.5}$ at the starting point and the two graphs at that scale. Both boundaries are invariant. In the following estimates let $q'=(r'/10^{-5})^2$.

At this smaller scale use $K_0$ as a coordinate chart, including parameters deleted in §6. On real arguments every entry of $DK_0-\mathrm{Id}$ is bounded by .0006, by §5 and Cauchy, so the chart covers the band and its inverse is 2-Lipschitz in the maximum norm. For coverage, solve for a lifted preimage by subtracting the periodic deviation from the target in a ball of radius .001 about that target. This is an invariant contraction. The derivative bound also gives global injectivity on lifts. Second partial derivatives are below .01 in absolute value by Cauchy.

Let $L(\theta,a)=(\theta+\omega(a),a)$. In these coordinates the map $G=K_0^{-1}fK_0$ along the band satisfies

$$
 \|DG-DL\|_{\max}\le10^{-240}(q')^{151}.
$$

Indeed in consistent lifts $\|G-L\|_\infty\le2\|E_0\|_\infty$ by inverse Lipschitz continuity. Differentiating $K_0 G=K_0 L+E_0$ gives
$DK_0(G)(DG-DL)=(DK_0(L)-DK_0(G))DL+DE_0$. Use §5, Cauchy at radius $1/4$ on real inputs and the preceding second derivative bounds. The chart is valid on neighborhoods of the band. This argument is uniform across resonances.

In the constant norm
$\max(|\delta\theta|,10^{120}(q')^{-75}|\delta a|)$
the row sums after diagonal scaling are at most $1+10^{-119}(q')^{76}$, using $|\omega'|\le10^{-8}q'$. Along the whole orbit the fixed-scale chart and its inverse have bounded derivatives in physical coordinates. Equivalence constants may depend on the orbit through $r'$ and disappear on taking the exponential rate. At the center the linear map is conjugate to a rotation. This proves the claim.

## 8. Transfer to the three-dimensional energy surface

For the flow tube obtained by following a disk $\mathcal D_r$ from each starting point to its first return, the return times are bounded between 7.5 and 7.6 and their derivatives are bounded on the compact disk. This is a solid torus by the disk suspension. Indeed an orientation-preserving disk homeomorphism is isotopic to the identity by first isotoping its boundary action to the identity using increasing circle lifts and extending radially, then shrinking the boundary-fixed homeomorphism to the center. Its boundary torus is invariant. In a tangent basis consisting of section directions and the flow vector, the derivative at the fixed elapsed time of $n$ crossings from $s$ has diagonal blocks $DF^n(s),1$ and bottom-left block $-D\tau_n(s)$, where
$\tau_n=\sum_{j=0}^{n-1}\tau\circ F^j$ is the sum of the first-return times. This follows by differentiating the return identity with variable time. The bottom-left block is bounded by $\sup\|D\tau\|\sum_{j<n}\|DF^j(s)\|$. Thus an upper exponential rate $b\ge0$ per return gives rate at most $b/7.5$ per unit time, by first using bounds with exponent $b+\epsilon$. Initial and terminal partial flights have uniformly bounded derivatives and inverses. On the circles of §6 the rate is zero, since the nonvanishing flow vector also guarantees a lower rate of zero. Volume preservation gives zero for all exponents there. This argument uses only the local suspension and handles the time-one map directly.

Take $r=10^{-5}$ for the three tubes forming $W$. The rotations of both position and momentum by $2\pi/3$ preserve the Hamiltonian, as seen from the cubic in polar form. The tubes are disjoint. For the vertical tube $|x|,|p_x|<.021$ by §3, including the final partial interval if the return is later than $T$. For a point also in a rotated tube, each of the two vectors $(x,y),(p_x,p_y)$ would have both transverse projections below .021 on axes making angle $120^\circ$. The smaller eigenvalue of the sum of the two unit projection matrices is $1/2$. Both vector norms would therefore be at most .042, incompatible with $H=1/8$ even allowing the magnitude of the cubic to reach $.042^3/3$.

The configuration component $D_{\rm conf}$ lies inside the circle of radius .68. In fact at this radius $\sigma$ the potential is at least $\sigma^2/2-\sigma^3/3>1/8$, so the component cannot cross it. Momentum polar coordinates in the energy disintegration give total unnormalized volume $2\pi\,\mathrm{area}(D_{\rm conf})$ (the zero-momentum edge has measure zero). The flux on $y=0,\ p_y>0$ is $dx\,dp_x$, since the factor $1/p_y$ from energy disintegration cancels the crossing speed. Flow invariance then gives volume $dx\,dp_x\,dt$ up to the first return. No two interior flights in this parametrization overlap.

For each disk the dyadic squared-radius annuli at scales $r, r/\sqrt2,r/2,\ldots$ fill $0<|z|^2\le2r^2$. The area missed by the regular sets of §6 in their union is at most $.002\pi r^2$, using the uniform loss .001 in each. The disk contains the round subdisk of squared radius $1.98r^2$. Consequently at least $1.978\pi r^2$ of its area has zero flow exponents. Suspending and adding the three contributions gives

$$
 \mu(W\cap\{\lambda^+=0\})
 \ \ge\ \frac{3\cdot7.5\cdot1.978\,\pi\,10^{-10}}{2\pi^2(.68)^2}
 \ >\ 1.5\cdot10^{-9}.
$$

Finally $M$ is compact and regular, the flow is analytic and nonvanishing there and the invariant microcanonical volume is smooth and positive. The time-one map is a smooth diffeomorphism, with integrable log derivative norms for it and its inverse by compactness. Its flow exponent is zero and the remaining exponents are opposite by volume preservation. Thus the entropy formula as stated in PC-90707 applies, also as an integral split over $W$ and its complement. We obtain no lower bound on the positive part of that integral and no proof that it vanishes.

## References

1. M. Hénon and C. Heiles, [The applicability of the third integral of motion: Some numerical experiments](https://physics-legacy.pbsci.ucsc.edu/~sriram/Courses_All/Physics210-Fall2018/Handouts-Interesting-Papers/Henon-Heiles-Model.pdf), Astronomical Journal 69 (1964), 73–79, especially Fig. 5 and p. 76.
2. M. Brack, M. Mehta and K. Tanaka, [Occurrence of periodic Lamé functions at bifurcations in chaotic Hamiltonian systems](https://arxiv.org/pdf/nlin/0105048), arXiv:nlin/0105048v3.
3. D. Wilczak and R. Barrio, [Systematic computer-assisted proof of branches of stable elliptic periodic orbits and surrounding invariant tori](https://ww2.ii.uj.edu.pl/~wilczak/papers/invtori/bw_siads_2017.pdf), §7, Thm. 7.1, [published article](https://epubs.siam.org/doi/abs/10.1137/17M1113254).
4. J.-L. Figueras, A. Haro and A. Luque, [Rigorous computer assisted application of KAM theory: a modern approach](https://arxiv.org/pdf/1601.00084), arXiv:1601.00084, especially Eqs. (12)–(13).
5. Physics Commons, [PC-90707](https://openrsi.foundation/openrsi-physics/commons/p/PC-090707/) and [proposal #5710](https://github.com/OpenRSI-Foundation/physics-commons/issues/5710), for the problem, measure convention and entropy formula.
