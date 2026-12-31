# Endpoint forces and phase slopes of a long magnetic brake

## 1. Result

Use the unrestricted nonnegative ring measures of [PC-91471](https://openrsi.foundation/openrsi-physics/commons/p/PC-091471/), including rings outside the stroke. Thus

$$
 K(x)=\frac{128 x^2}{5\pi(1+x^2)^5},\qquad
 C(L)=\min\{\mu(\mathbb R):\mu\ge0,\ K*\mu\ge1\ \text{on }[0,L]\}.
$$

Let $k$ be the positive zero of $p(u)=u^4+2u^3-3u^2-15u-15$,
$P=2\pi/k$, $c=e^{-k}p'(k)/30$ and $u_s=e^{-iks/2}$.
Set $B(L)=C(L)-L$ and $F(s)=\lim_{n\to\infty} B(nP+s)$.
Write $f=F/2$, $m=\min f$ and $M=\max f$.

**Theorem.** The following statements hold for this kernel.

1. At every phase there are nonempty compact intervals $R_s,T_s\subset[-1,1]$ of signed primal and dual amplitudes on the diameter $u_s\mathbb R$, defined in §4 with an explicit allowance for response error escaping to infinity. **At least one interval is a singleton.** Both one-sided derivatives of $F$ exist and
   $$
   \{F'_-(s),F'_+(s)\}=
   \left\{\min_{R_s\times T_s}(-kc\,rt),\ \max_{R_s\times T_s}(-kc\,rt)\right\}. \tag{1}
   $$
   On the open arcs between the extrema both derivatives have the strict sign of monotonicity. Both amplitudes there are unique outside a countable set of phases. This uniqueness concerns the scalar amplitudes alone.
2. The cluster set of
   $$
   \frac{B(L+h)-B(L)}h,\qquad L\longrightarrow\infty,\quad L\bmod P\longrightarrow s,\quad 0\ne h\longrightarrow0
   $$
   is the closed interval with the two endpoints in (1). In particular there is convergence to $F'(s)$ at every differentiability point **with no scale restriction on the increment**. On any compact subinterval of an intervening arc all secants of $B$ on sufficiently late translates by $nP$ have the correct strict sign, uniformly bounded away from zero.
3. The following explicit lower bounds on absolute slopes apply to both $F$ and $B$ on every sufficiently late translate of the indicated closed intervals. Each bound holds for **all secants** in that interval. The last column is strict. Intervals are unwrapped across the period if necessary.

| Decreasing | Increasing | Lower bound |
|---|---|---:|
| $[0.596,1.749]$ | $[1.852,3.010]$ | $0.0001$ |
| $[0.60,1.74]$ | $[1.86,3.00]$ | $0.005$ |
| $[0.65,1.71]$ | $[1.90,2.96]$ | $0.035$ |
| $[0.75,1.61]$ | $[2.00,2.86]$ | $0.084$ |
| $[0.85,1.51]$ | $[2.10,2.76]$ | $0.119$ |
| $[1.00,1.36]$ | $[2.25,2.61]$ | $0.168$ |

4. A positive-length minimum plateau is equivalent to the existence of two primal half-line ends with noncollinear limiting waves complementary to **one and the same zero-wave dual end**. For the maximum interchange primal and dual. These are actual ends, with no allowance for escape. On the interior of such a plateau the opposite wave vanishes throughout the bulk of long symmetric optimal pairs, in the precise sense of §7. The finite excess slopes there tend locally uniformly to zero.

5. Even imposing all three upper amplitude tests and all three affine dual tests from #15374, the geometric bound on the sum of plateau lengths is **optimal** among convex $c$-Lipschitz disk costs. A four-plane example attains it with both plateaus nontrivial (§9).

This is a partial result. It does not decide whether either configuration in part 4 exists. Part 3 gives no effective onset length.

### Relation to previous work

[Zhang and Cui, §§1–6 and 9](https://github.com/DelicateNorman/magnetic-brake-period/blob/855cf9a3ee7daa9272dcc0d1ffd4bca5fd50c1d8/proof.md) introduced the one-end cost, proved the diameter formula, classified whole-line patterns, and obtained the extremal arcs with strict monotonicity between them. We use their Fourier transform, local compactness and cut method, including their equation (10), and their arc theorem. We give the details of the cut formulas used here. Their convex criterion does not by itself impose the rank restriction below.

[Xie, #15374, proof and six certificates](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91471/submission/proof.md) supplies the strict separation, locations and six one-sided values used for part 3. We use the actual cutoffs 20 and 12. Neither those certified values nor their phase exclusions are new here. The new steps are the paired end formulation, the endpoint force and rank identities, the local slope limits, the quantitative derivative estimates, the simultaneous complementarity test for plateaus and the sharpness example. These results build on the cited public notes. In particular the numerical table is conditional on the six end bounds.

## 2. Finite and infinite ends

Use a primal measure $\mu$ and a dual measure $\beta$, with responses $U=K*\mu$, $V=K*\beta$. A finite optimal pair for length $L>0$ consists of a minimizing brake and a positive measure on $[0,L]$ of maximal mass with $V\le1$ on the whole line. Both masses equal $C(L)$. Indeed one may restrict rings to $[-1/2,L+1/2]$ by moving more distant rings inward, since $K$ decreases beyond $1/2$. The same monotonicity extends the dual inequality from that interval. The continuous game with kernel $K(x-y)$ on these two compact intervals and probability measures on both has equal max-min and min-max values by the finite minimax theorem and uniform grid approximation. Probability measures are weakly compact and responses converge uniformly there. The value is positive by using a uniform ring density on the enlarged interval. Rescaling by the reciprocal value gives the asserted optimizers. We may take both symmetric by averaging. For **any** optimal pair, integration gives

$$
 U=1\ \text{on }\operatorname{supp}\beta,\qquad
 V=1\ \text{on }\operatorname{supp}\mu. \tag{2}
$$

Write $H=\mathbf1_{[0,\infty)}$. For the half-line take locally finite positive measures with

* primal support in $[-1/2,\infty)$, $U\ge H$, $E=\int_{\mathbb R}(U-H)<\infty$,
* dual support in $[0,\infty)$, $V\le1$, $D=\int_{\mathbb R}(V-H)$ with $V-H\in L^1$.

Both excesses are signed as response minus target. In particular the dual has nonpositive integrand on the positive axis. We call two such ends complementary if (2) holds.

Here and below local mass is bounded uniformly on unit intervals for primal ends of bounded $E$ and for all dual ends. Integration of a response on $[a-1,a+2]$ dominates the mass of $[a,a+1]$ times $\int_{-1}^1 K>0$. The corresponding upper bounds are $3+E$ and $3$. The bounds also hold for finite optimizers with $E$ replaced by $B(L)=O(1)$ by the cited limit theorem. In particular exterior response integrals on $x<0$ have uniformly small tails, by summing the eighth-power decay over unit intervals. For dual ends $D$ is bounded above uniformly and a lower bound on $D$ bounds $\int_0^\infty(1-V)$. On these bounded families vague subsequential limits exist and responses and their first derivatives converge locally uniformly by tail truncation. The same applies to translations with the corresponding local mass bound.

### A unique tail wave for each end

Put $W_z(y)=1+\operatorname{Re}(ze^{iky})$. The Fourier transform with negative exponential is $\widehat K(\xi)=-e^{-|\xi|}p(|\xi|)/15$, so $\widehat K(0)=1$, $\widehat K(k)=0$, $\widehat K'(k)=-2c$. Every vague limit of a half-line end viewed from cuts tending to $+\infty$ gives response one, since its response error has integrable tail. By the whole-line lemma of Zhang and Cui §4 this limit has density $W_\zeta$ with $|\zeta|\le1$. In brief, subtract Lebesgue measure, divide Fourier tests away from $\pm k$ by $\widehat K$ and use the local bound to justify convolution. The quotient has four continuous derivatives even at zero, sufficient for integrable decay of its inverse transform. The residual spectrum is supported on the two zeros. The polynomial factors in the inverse transform of a point-supported distribution must be constant by the local bound, and positivity bounds the amplitude.

For any such measure supported on a right half-line $\lambda$ with response $A$ use the cut

$$
 J_h=\int \lambda(dy)\int e^{-ikx}K(x-y)
  (\mathbf1_{x<h}-\mathbf1_{y<h})\,dx.
$$

This is $\int_{-\infty}^h e^{-ikx}A(x)\,dx$ since the second term vanishes. The inner integral after translation has a continuous kernel times $e^{-ikh}$ with summable seventh-power tails. For a full pattern $W_z$ the subtracted expression equals
$i e^{-ikh}/k+ic z$, by equation (10) of Zhang and Cui. Indeed the inner oriented integral after setting $v=x-y$ is $\int_h^{h-v}e^{-iky}W_z(y)\,dy$ against $e^{-ikv}K(v)$, giving the stated constant and first harmonic terms. Thus every translated subsequential limit, after undoing its translation phase, has the same amplitude $z$ given by

$$
 \int_{\mathbb R} e^{-ikx}(A-H)(x)\,dx=i/k+ic z. \tag{3}
$$

Here one takes a further subsequence on which $e^{ikh}$ converges. Consequently the translated measure differs vaguely from $W_z(h+\cdot)\,dx$ by $o(1)$ as $h\to\infty$, without choosing a special sequence. Call $z$ the primal wave and use $w$ for the dual wave. Wave zero means asymptotic unit density.

### Escape inequality

If primal ends with waves $z_j\to z_*$ converge vaguely to a primal end of wave $z$, then
$\liminf E_j\ge E+c|z_*-z|$. For dual ends
$\limsup D_j\le D-c|w_*-w|$.
Indeed, first integrate up to a fixed positive cut and pass to the limit including the uniformly controlled negative tail. Beyond the cut the integrand has a fixed sign, so its absolute integral dominates the modulus of its Fourier integral. Apply (3) and then send the cut to infinity. The boundedness requirements above ensure that the limiting end has integrable error by Fatou's lemma.

## 3. Two cross-cut identities

For any primal and dual ends, define their gap by

$$
 \mathcal I=\int (U-H)\,d\beta+\int(1-V)\,d\mu .
$$

Both terms are nonnegative. We claim

$$
 \mathcal I=E-D+c\operatorname{Im}(\bar z w). \tag{4}
$$

For a complementary pair we also have the endpoint identity

$$
 \beta(\{0\})\, U'(0)=1-kc\operatorname{Re}(\bar z w). \tag{5}
$$

In particular this product is positive since $kc<1$. The dual atom at the endpoint and the primal response derivative are both positive. This is the force used here, in units of marginal conductance per unit stroke.

**Derivation.** Let $\chi_h=\mathbf1_{(-\infty,h)}$ and use $h>0$. For $J=K$ or $K'$ put

$$
 A_J(h)=\iint(\chi_h(x)-\chi_h(y))J(x-y)\,d\beta(x)d\mu(y).
$$

All crossing integrals converge absolutely. A pair of unit cells crossing the cut at separation about $n$ gives $O((1+n)^{-8})$ and there are $O(n+1)$ such pairs. By the tail wave property, $A_J(h)$ equals its full-pattern expression plus $o(1)$ as $h\to\infty$. Indeed restrict to bounded distances first, take a subsequence with a limiting translation phase, and use product convergence and the absence of limiting mass on either cut line. Then remove the truncation by the summable bound. The same argument with Lebesgue measure in place of $\beta$ gives

$$
 \int\chi_h(U-H)\,dx=\int\chi_h\,d\mu-h+A_K(h;dx,\mu)
$$

where the last argument list indicates the two measures in crossing order. The corresponding formula holds for $V$ using $dx,\beta$.

Average over $[a,a+P]$ and let $a\to\infty$. In the full-pattern integral put $v=x-y$ and translate the cut to zero. The product of the waves averages to $1+\tfrac12\operatorname{Re}(\bar z w e^{ikv})$. The integral of the difference of indicators in $y$ is $-v$. Thus the averaged crossing limit is

$$
 -\int vJ(v)\left(1+\tfrac12\operatorname{Re}(\bar z w e^{ikv})\right)dv .
$$

For $K$ this is $c\operatorname{Im}(\bar z w)$ since $\int vK(v)e^{ikv}dv=2ic$. It vanishes when one measure is Lebesgue. For $K'$ it is $1-kc\operatorname{Re}(\bar z w)$ by integration by parts. The gap truncated with $\chi_h$ on each outer variable equals
$\int\chi_h\,d(\mu-\beta)+A_K(h)$.
Averaging and using monotone convergence for the two nonnegative terms gives (4), including finiteness. Its vanishing is equivalent to (2) by continuity on the respective supports.

For a complementary pair,
$A_{K'}(h)=\int\chi_h U'\,d\beta+\int\chi_h V'\,d\mu$.
The second term vanishes at all global contact maxima. The first vanishes at all contacts except possibly the endpoint $0$, since $U\ge1$ on the positive axis. This proves (5).

## 4. Amplitude intervals and the rank obstruction

For $r,t\in[-1,1]$ define

$$
\begin{aligned}
 r\in R_s &\iff \text{some primal end satisfies } E+c|z-r u_s|\le f(s),\\
 t\in T_s &\iff \text{some dual end satisfies } D-c|w-t u_s|\ge f(s).
\end{aligned} \tag{6}
$$

The coordinate convention reverses sign on shifting $s$ by $P$. Products are independent of that choice. Convex mixing of ends mixes their waves by (3), so these sets are intervals if nonempty. Their graphs are closed by the local bounds, the escape inequality and the triangle inequality. In particular the intervals are compact and upper semicontinuous.

**Nonemptiness from finite optimizers.** Take any $L_j\to\infty$ tending to the specified phase and symmetric optimal pairs. Extract local limits at the left endpoint. The integrals of the two finite responses minus $H$ over $x<L_j/2$ both equal $B(L_j)/2$ by symmetry. The negative tails are uniformly controlled, so the limit ends satisfy the integrability conditions. For either finite response $A_j$ define the complex number $Z_j$ by

$$
 \int_{-\infty}^{L_j/2} e^{-ikx}(A_j-H)(x)\,dx=i/k+ic Z_j. \tag{7}
$$

The integral of $e^{-ikx}A_j$ over the full line vanishes. By reflection its left half divided by $u_{L_j}$ is purely imaginary. Subtracting the target integral gives $Z_j\in u_{L_j}\mathbb R$. Absolute integrals of the errors over the left half are uniformly bounded, hence these numbers have subsequential limits on the required diameter line. By the uniform limit theorem, $B(L_j)/2$ tends to $f(s)$. The proof of the escape inequality, now using (7) and stopping at the midpoint, gives (6) with these limiting coordinates initially allowed on the whole real line. Projection to $[-1,1]$ only reduces the distances, strictly if a coordinate was outside. Below we see that no strict reduction is possible.

**Cross comparison.** For arbitrary disk targets $Z,W$, (4) gives

$$
 E+c|z-Z| -D+c|w-W|+c\operatorname{Im}(\bar Z W)\ \ge\ \mathcal I\ \ge\ 0. \tag{8}
$$

Indeed $\bar z w-\bar Z W=(\bar z-\bar Z)w+\bar Z(w-W)$ and one may also use the other order. At a common phase take $Z=r u_s,W=t u_s$ from (6). The left hand side is at most zero. Thus both inequalities in (6) are equalities, the ends are complementary, and the strict projection just discussed is impossible.

Write $z/u_s=r+a$, $w/u_s=t+b$. If $a\ne0$, equality in the expansion using $(\bar z-\bar Z)W$ forces $|t|=1$ and $a$ purely imaginary. If $b\ne0$, the other expansion forces $|r|=1$ and $b$ purely imaginary. The two defects cannot coexist because $|z|,|w|\le1$. Thus

$$
 \operatorname{Re}(\bar z w)=rt,\qquad
 |t|<1\ \Rightarrow z=r u_s,\qquad |r|<1\ \Rightarrow w=t u_s. \tag{9}
$$

For each $r,t$ choose witnesses separately in (6). Every pairing works. Equation (5) gives

$$
 U_r'(0)\,\beta_t(\{0\})=1-kc\,rt. \tag{10}
$$

The left side is a product of a row factor and a column factor. A two-by-two minor on the right is $-kc(r_1-r_2)(t_1-t_2)$. This proves the singleton assertion.

This step uses the brake. For instance on the unit disk the convex 1-Lipschitz function
$$
 g(x,y)=\max(0,1/3-x,x-2/3)/2 + \max(y/4,y/2)
$$
has minimizing coordinates $[1/3,2/3]$ on the horizontal diameter and vertical supporting slopes throughout $[1/4,1/2]$ at every such coordinate. Mere convexity and Lipschitz control allow both intervals to be nontrivial.

## 5. Slope formula

Apply (8) across two phases. For any choices from the respective intervals,

$$
 -c\, r_{s+h}t_s\sin(kh/2)
 \le f(s+h)-f(s)
 \le -c\,r_s t_{s+h}\sin(kh/2). \tag{11}
$$

In particular $|f(s+h)-f(s)|\le c|\sin(kh/2)|$. If $R_s=\{r\}$, upper semicontinuity forces $r_{s+h}\to r$. For $h\downarrow0$ choose $t_s$ maximizing $-r t_s$ in the lower bound. Every limit of $t_{s+h}$ in the upper bound belongs to $T_s$. The right derivative of $F=2f$ is therefore the maximum in (1). For $h\uparrow0$ it is the left derivative that equals the minimum, by reversing the inequalities on division. If $T_s$ is a singleton instead, the same squeeze gives the minimum on the right and the maximum on the left. This proves (1).

If $0\in T_s$, (11) shows $f(s)=m$. If $0\in R_s$, it gives $f(s)=M$. Thus at an intermediate value both intervals avoid zero and the product has a strict sign. The known monotonicity fixes it. Either interval being nonsingleton there forces distinct left and right derivatives. Such points are at most countable. For a rational number strictly between the derivatives the function minus that linear slope has a strict local extremum, uniquely extremizing on some rational-endpoint neighborhood. Take the countable union over these choices.

## 6. Transfer to arbitrarily small finite increments

For a fixed $L>0$, write the game in §2 in coordinates scaled by length. For nearby lengths $\ell$ the stroke is $[0,1]$ and one fixed compact ring interval containing $[-1/(2\ell),1+1/(2\ell)]$ suffices. The payoff is $K(\ell(x-y))$. Its derivative is continuous uniformly on this compact set. The game value $1/C(\ell)$, hence $C(\ell)$, is locally Lipschitz by the uniform payoff bound.

At a differentiability point of $C$, its derivative is between the minimum and maximum over symmetric optimal pairs of

$$
 -\frac1L\iint (x-y)K'(x-y)\,d\beta(x)d\mu(y)
 =-\frac1L\left(\int xU'(x)\,d\beta(x)+\int yV'(y)\,d\mu(y)\right)
 =\beta(\{0\})U'(0). \tag{12}
$$

Here the integrals use physical coordinates again. To see the bounds, compare the probability game at $L$ and $L+h$, $h>0$. Pair the old maximizing ring distribution with the new minimizing stroke distribution for the lower bound on the value change, and the new maximizer with the old minimizer for the upper bound. In each case subtract the two payoffs at that fixed mixed pair. Weak limits of the new strategies are old optimizers by uniform continuity, and strategies can be chosen symmetric throughout. Divide by $h$ and pass to limits. Differentiating the reciprocal contributes $-C(L)^2$, restoring the two masses. For (12) use (2), $V'=0$ on the ring support, and $U'=0$ at interior stroke contacts. The term at $L$ equals the last expression by reflection.

For any sequence of such pairs with $L\to\infty$ at phase $s$, the compactness argument of §4 gives subsequential limits obeying (10). The atom at zero converges as well. In fact (5) gives $U'(0)>0$ for the limiting pair, so on a fixed small interval the finite primal derivatives are eventually positive. Feasibility excludes any dual mass in its open interior by (2). A continuous cutoff around zero therefore detects exactly the endpoint mass. Thus **every** subsequential limit of the last product in (12) belongs to $1-kc R_s T_s$.

Consequently all finite differentiability-point slopes of $B$ near phase $s$ at large lengths lie arbitrarily close to the interval in (1). Otherwise take a contradicting sequence and the bounding optimal pairs. Local absolute continuity and integration extend these bounds to all shrinking secants. This also proves uniform strict bounds on compact subintervals when the product has a strict bound throughout. Indeed a violating sequence of differentiability points would have a phase-convergent subsequence, and one can use a slightly smaller strict margin by compactness of the graphs. Integrating the bounds on a translated interval gives the assertion about all its secants.

Conversely take increments $h_j\downarrow0$. For each $j$ take $n_j$ sufficiently large that on both adjacent intervals with endpoints $n_jP+s$ and $n_jP+s\pm h_j$ the errors in approximating the endpoint values by $F$ are less than $h_j^2$. The two forward secants starting at $n_jP+s-h_j$ and $n_jP+s$ approach the left and right derivatives. Continuity as the start point slides between them realizes all intermediate limits. This proves the cluster-set assertion.

## 7. Exact plateau test and interior behavior

First $0\in T_s$ at every minimum. There $R_s$ avoids zero by $m<M$. If $T_s$ also avoided zero, (1) would force derivatives of the same strict sign, impossible at a minimum. Similarly $0\in R_s$ at every maximum. A zero target in (6) is independent of phase at a fixed height.

Suppose there are two different minimizing phases. Choose any nonzero projected primal vectors on these two lines. By (9) against a zero dual coordinate they are realized by actual ends of cost $m$. Their strict convex mixtures have waves of norm less than one and still cost $m$. They determine minimizing phases too, since pairing the mixture with a dual witness on its line in (8) gives $f\le m$. A single witness for the dual target zero works at all these phases since its defining inequality is $D-c|w|\ge m$. By (9) against the mixture it has actual wave zero and $D=m$. It is complementary to both original primal ends by (4). Their endpoint derivatives are identical by (5). For two maximizing phases the same reasoning gives a common primal end of wave zero and two complementary dual ends with noncollinear waves and the same atom at zero.

Conversely, take two primal ends with noncollinear waves complementary to one dual end of wave zero. Then (4) gives $E_1=E_2=D$. Inequality (8) with this dual end shows $f\ge D$ everywhere, and on each primal wave line it gives $f\le D$ using the dual witness on that line. The two minimizing phases imply a nontrivial plateau by the arc theorem. Interchanging the roles gives the converse for maxima. In either test all the measures are locally discrete. Their responses are analytic on $|\operatorname{Im}x|<1$ by local mass control and decay, tend to zero at the far left, and therefore have isolated contacts with one. Equation (2) confines the opposite supports to these contacts.

Now let $s$ be interior to a minimum plateau. On a neighborhood choose the lift of $u_s$ so that $R_s$ is positive, which persists by upper semicontinuity. The scalar in $T_s$ must be zero for every choice, by using (11) at both signs of $h$ with equal heights. Strictly mixing primal waves on two sufficiently close flanking diameters gives a wave on this diameter of norm $<1$, so (9) removes **both** escape allowances for all choices at $s$. The same statement holds with the roles interchanged on a maximum plateau. All product slopes are then zero. By §6 the finite secant slopes of $B$ tend uniformly to zero on late translates of compact subintervals of the plateau interior.

For precision about the bulk, take symmetric optimal pairs along any sequence tending to an interior plateau phase. Pass to a subsequence as in (7). Both limiting end costs are exactly $f(s)$. Thus in the left halves no absolute response error escapes to $+\infty$. This follows by convergence of the signed integrals, local convergence, control of the negative tails and the fixed signs on the positive axis. At any cuts $h_j\le L_j/2$ tending to infinity both responses therefore tend locally to one (use reflection near the midpoint). The cut calculation for (3) now applies at $h_j$ since the Fourier integrals up to the cuts converge to the end integrals. Every translated limit has the corresponding end wave after undoing the translation. By (9) the waves lie on the limiting diameter, so reflection gives the same conclusion on the right. In particular on a minimum plateau the dual measures about **any** points with distances to both endpoints tending to infinity converge vaguely to Lebesgue measure, and on a maximum plateau the primal measures do. Since this last conclusion is common to every subsequence, it holds along the original sequence.

## 8. Quantitative estimates

Put $S_a(s)=|\sin(k(s-a)/2)|$. Use the following rounded one-sided test bounds $f(a)\le U_a$, $f(b)\ge V_b$. The phases shown have radius $10^{-8}$, and the half-costs are rounded outwards from [Xie's fixed output](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91471/check_output.txt). They include the repair allowance. The six original inequalities are inputs, not outputs of our verifier.

| $a$ | $U_a$ | $b$ | $V_b$ |
|---:|---:|---:|---:|
|1.80561956|0.59125572|0.55727698|0.78326395|
|1.84540608|0.59179556|0.59707123|0.78237182|
|1.76582842|0.59165674|0.51749356|0.78274537|

Equation (11) first gives
$$
 l(s)=\max_b(V_b-c S_b(s))\le f(s)\le
 h(s)=\min_a(U_a+c S_a(s)).
$$
Keeping one factor in each of two applications of (11) gives
$$
 f(s)-U_a\le c|t_s|S_a(s),\qquad
 V_b-f(s)\le c|r_s|S_b(s).
$$
Hence if $U_a<l\le f\le h<V_b$, where $[l,h]$ encloses the possible half-costs on a cell,
$$
 kc\,|r_s t_s|\ \ge\
 \frac{k}{c}\,
 \frac{\min\{(l-U_a)(V_b-l),(h-U_a)(V_b-h)\}}{S_a(s)S_b(s)}. \tag{13}
$$
Both denominators are then nonzero. The endpoint minimum uses concavity in the **same** half-cost. In particular these phases are intermediate. Xie's phase bounds place the maximizing arc inside $(0.5102,0.5955)$ and the minimizing arc inside $(1.7491,1.8519)$, with $P>2.5$. This fixes the signs for the table, including the unwrapped portion. Apply §§5–6 and integrate using local absolute continuity.

### Checking the table

Run `python -B check.py`. Integer endpoints are in units of $1/N$, $N=10^{10}$. The script checks the quartic signs for $k$ and uses odd and even Taylor bounds of orders 27 and 28 for $e^{-k}$ in $c$. The remaining alternating terms decrease. For a cell with integer endpoints $L,H$ and rounded phase integer $p$, set $m_2=L+H-2p$ and write $k\in[K_0,K_1]/N$. The sine argument is replaced by $n/N$ with $n=\lfloor K_0m_2/(4N)\rfloor$. Its error in grid units is at most
$$
 1+\frac{K_1(H-L+200)+(K_1-K_0)|m_2|}{4N}.
$$
Here the 200 includes the phase radius in both directions. The code bounds sine at this center using the degree-22 Taylor polynomial (last term of degree 21), with remainder at most $(16/5)^{23}/23!<1/N$ on the checked range. Lipschitz constant one and upward rounding give a cell upper bound on each absolute sine. The code lowers $l$, raises $h$ and checks the cross-multiplied strict version of (13) with these bounds. It subdivides a cell if no test pair suffices and fails closed at grid resolution. Thus every point including the interval endpoints is covered.

The final direct quadrature is an independent floating sign test of §3, outside the proof of the inequalities. Additional controls exercise the rank condition and reject two unsupported rate certificates. None of these finite checks verifies the analytical compactness, minimax or limiting arguments.

## 9. A sharp obstruction to proving uniqueness from the six tests

Here is a separate statement about exactly what the existing data can force. Use the **unrounded** published bounds $U_i,V_i$ in [Xie's output](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91471/check_output.txt), with $i=0$ for the main designs and $i=1,2$ for each sign's probes. Put $U=U_0,V=V_0$. Let $z_i,w_i$ be the corresponding plus and minus complex amplitudes in [data.json](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91471/data.json) and [probe.json](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91471/probe.json). Write $d_i=-\mathrm{i} w_i$ in complex notation, so $d_i\cdot z=\operatorname{Im}(\bar z w_i)$ with the Euclidean dot product.

Consider all convex $c$-Lipschitz functions $g$ on the unit disk satisfying
$$
 g(z_i)\le U_i,\qquad g(z)\ge V_i-c\,d_i\cdot z
 \quad (|z|\le1,\ i=0,1,2). \tag{14}
$$
These include the original one-end cost of Zhang and Cui. Indeed the corrected plus ends in Xie's proof have cost at most $U_i$, and the corrected minus ends have $D\ge V_i$. Their waves are unchanged by the finite signed repairs. To check the cost formula for either sign, the response of the pattern restricted to $[0,\infty)$ has integrated excess $-\operatorname{Im}z/k$ by equation (4) of Zhang and Cui. Finite signed modifications change this by their mass since $\int K=1$. This gives exactly the uncorrected end term in Xie's equation (E), with the repair bounded using (D). For the minorants use (4) above with the corrected dual ends and arbitrary admissible ends from the definition of the original interior cost. Moving any mass left of $-1/2$ to $-1/2$ preserves cost and wave and maintains coverage. Then take the infimum and the continuous extension. The plane inequalities retain more information than the six phase values alone.

**Sharpness theorem.** For the diameter profile $2\min_{-1\le r\le1}g(ru_s)$ the largest possible sum of plateau lengths under (14) is exactly
$$
 \frac{4}{k}\arccos\frac{V-U}{c}\ \in (0.12170,0.12171). \tag{15}
$$
Both plateaus can simultaneously have positive length at equality.

For the upper bound the half-profile has minimum at most $U$ and maximum at least $V$ (take respectively the line of $z_0$ and the line perpendicular to $d_0$). Orthogonal projection between diameters gives Xie's comparison (A). Therefore any minimizing phase differs from any maximizing phase shifted by $P/2$ by at most $2\arccos((V-U)/c)/k$ in circular distance. This is less than $P/4$. The arc property follows from convexity as in Zhang and Cui §6. Fixing one point in each arc places the other arc in a short closed interval about its shifted point. On consistent lifts of the two shifted arcs every pairwise difference stays within the radius by connectedness. Adding the two extreme differences gives (15) as an upper bound.

For equality put
$$
 n(t)=\frac{(1-t^2,-2t)}{1+t^2},\qquad
 a=n(2.0222),\qquad b=n(2.2868),\qquad d=d_0,
$$
and use the piecewise affine function
$$
 g(z)=\max\{U,\ V-c\,a\cdot z,\ V-c\,b\cdot z,\ V-c\,d\cdot z\}. \tag{16}
$$
All normals have length at most one. The following strict tests are rational after enclosing the constants, as checked in `sharpness()` in the verifier.

* $0<a\cdot b<1$, and $d=\alpha a+\beta b$ with $\alpha,\beta>0$ and $\alpha+\beta>1$.
* $V-c\min_{h\in\{a,b,d\}} h\cdot z_i<U_i$ for all three $i$, and $U<U_1,U_2$.
* For $i=1,2$ there is an $h\in\{a,b\}$ with $c|d_i-h|<V-V_i$. Its plane dominates the required lower plane throughout the disk. The main lower plane is present explicitly.

This proves (14). For these strict tests the code uses the full precision rational coordinates but needs only the inward intervals of width $10^{-8}$ at the table's cost bounds. It uses the same symbolic $U,V$ for the equalities in (16).

Let $\delta$ be half the angle between $a,b$ and $\theta\in[0,\pi/2]$ the acute angle between a diameter and the bisector line. For its unit direction pointing toward the bisector the lesser of the two dot products is $\cos(\theta+\delta)$. When this is positive the $d$ constraint cannot decrease it, by the positive combination above. The opposite direction cannot give a positive lesser product. When neither direction gives a positive lesser product one takes zero. Thus the half-profile is
$$
 \max\{U,\ V-c\max(0,\cos(\theta+\delta))\}.
$$
Writing $\gamma=\arccos((V-U)/c)$, the code verifies $0<\delta<\gamma<\pi/2$ via $\cos^2\delta=(1+a\cdot b)/2$. The minimum spans angular width $2(\gamma-\delta)$ and the maximum spans $2\delta$. Multiply by $2/k$ to obtain (15). The two decimal endpoints in (15) are checked with alternating bounds on cosine.

This establishes sharpness within the stated information class. It does **not** construct a conducting-ring design realizing (16) or contradict phase uniqueness for the physical kernel.
