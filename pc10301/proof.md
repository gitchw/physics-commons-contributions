# Asymmetric analytic billiards identified using seven nonmaximal lengths

## 1. Statement

Use the full set in [PC-10301](https://openrsi.foundation/openrsi-physics/commons/p/PC-010301/). A mark is a rational number. Thus, for example, a trajectory of winding two with $2n$ impacts and one of winding one with $n$ impacts have **the same mark** $1/n$. There are no impact counts, multiplicities or collision locations attached to the lengths. The arguments work both with least periods and with all traversals, using a common convention for both tables.

**Theorem.** There are families of asymmetric real analytic billiards of positive curvature with 13 real parameters at fixed perimeter $2\pi$, modulo isometries. Each member is determined up to isometry by its full marked set among **all smooth strictly convex planar tables**. Asymmetric means that only the identity is a Euclidean symmetry. Here smooth means $C^\infty$. Curvature zeros are allowed on the comparison table. The references can approach the disk in every fixed smooth norm.

More precisely, use support coordinates, with modes $\pm1$ removed by translation. On a nonempty open set of vectors $v=(v_2,\ldots,v_8)\in\mathbb C^7$ specified in Sections 5–6, locally uniformly for small $\epsilon>0$, the references have support

$$
 h(\theta)=1+\epsilon\sum_{n=2}^8(v_n e^{in\theta}+\overline{v_n} e^{-in\theta})
                 +\epsilon^2 w(\theta),\qquad
 \widehat w_n=0\quad (|n|\le8).
$$

The tail is selected by stationarity and is bounded in $H^{16}$. No cutoff, proximity, symmetry or deformation hypothesis is imposed on the other table.

Two refinements describe the use of the marking.

1. For a positively curved comparison it suffices to match the perimeter and **14 fixed linear combinations** of the first 15 even grazing coefficients in (3), and to contain at mark $1/2$ the seven shortest distinct lengths of the reference at that mark. They are all strictly below another two-bounce length. For arbitrary smooth strictly convex comparisons it suffices to match the sets at $1/n$ for all sufficiently large $n$ and have the same seven inclusions at $1/2$.
2. For arbitrarily small perturbations, one of these determined references has a noncongruent analytic positively curved partner matching the perimeter and all 14 combinations exactly, missing at least one of the seven lengths. The pair need not match other grazing coefficients or maximal lengths in general.

This is a partial result. It does not address every smooth reference or decide the general conjecture. Section 2 identifies the relevant data within the full set. Sections 3–4 construct a positive quadratic form on the infinite tail. Sections 5–6 treat the unordered short lengths and the low phases. Sections 7–9 construct the tables, rule out distant partners and prove the second refinement.

## 2. Which periods can be read?

Let $P$ be the perimeter. One turn means that the forward boundary increments sum to $P$. The greatest one-turn length $M_n$ equals the largest ordered inscribed $n$-gon perimeter. Indeed a maximizing polygon exists by compactness and has no repeated neighbors, since splitting a nontrivial side strictly increases length. Tangential stationarity at every vertex gives specular reflection. One turn implies primitivity.

**The small rotation marks.** On a fixed positively curved table every sequence of bounded-length trajectories at marks $1/n$, $n\to\infty$, has bounded winding $p$ in the chosen orientation, with $pn$ impacts. For fixed $p$ the lengths have the uniform expansion

$$
 pP-\frac{pY^3}{24n^2}+\frac{pD}{n^4}+O_p(n^{-5}),
 \qquad Y=\int \kappa^{2/3}\,ds ,                                      \tag{1}
$$

where $D$ is a table constant. We recall the argument of [#14361, Sections 5–6](https://github.com/gitchw/physics-commons-contributions/blob/60b222fc7ac611f52c9aa594d72db8919d327e61/pc13455/proof.md).

A shortest link tends to zero. From a short chord of length $l$, the next has length $l'=l+O(l^2)$ and the same direction of boundary travel. Indeed, small incidence at their common vertex forces the outgoing endpoint nearby by strict convexity. The two unsigned angles are each the local curvature times the respective chord length divided by two, up to quadratic errors. Positivity gives comparability and then the estimate. Since $|\log(l'/l)|\le C l$, a bounded total length keeps every chord uniformly small by iteration up to any first exit. All small arcs then go the same way. The orientation with rotation at most $1/2$ makes them forward. Arc and chord are asymptotically equal, so $p$ is bounded. These arguments are uniform in a small $C^3$ neighborhood of the disk.

For (1) take $dy=\kappa^{2/3}ds$ and write the arc minus chord at step $u$ as $F(y,u)$. The signed smooth extension gives
$F=u^3/24+b(y)u^5+O(u^6)$.
The cubic term follows by Taylor expansion of the unit-speed curve. The fourth vanishes by $F(y,u)=-F(y+u,-u)$. The log estimate makes all steps comparable to $1/n$. Stationarity gives
$F_u(y_i,u_i)-F_u(y_{i-1},u_{i-1})=F_y(y_i,u_i)=O(n^{-5})$.
Thus the $F_u$ differ by $O_p(n^{-4})$ and all $u_i=Y/n+O_p(n^{-3})$. The linear error in the sum of cubes cancels. The fifth powers give $(Y/n)^4 p\int_0^Y b\,dy+O_p(n^{-5})$, proving (1).

To handle a possible flat point we use a specific prior result, [#14361, Sections 2–4, (6), (8), (11)](https://github.com/gitchw/physics-commons-contributions/blob/60b222fc7ac611f52c9aa594d72db8919d327e61/pc13455/proof.md). For any smooth strictly convex table with a zero of curvature, along unbounded $n$ there is a genuine two-turn $2n$-impact trajectory of length $U_n$ such that

$$
 0<c n^{-4}\le 2M_n-U_n\le C n^{-4}.
$$

Here $M_n\to P$ by inscribed approximation. The quoted construction redistributes two vertices between the laps of a doubled maximizer and maximizes with the unequal lap counts at a cut through a flat point. Its flat-point exclusion makes this a free critical polygon. The lower gap on a subsequence comes from the second differences of $M_n$. Unequal lap counts exclude a double traversal, the only possible repetition. This is the only flat-point input we invoke from that work.

Both $M_n$ and $U_n$ must now occur on the reference at $1/n$. On a subsequence their reference windings are fixed, say $p$ and $p'$. The limits in (1) imply $p'=2p$. The two correction terms in (1) are linear in winding, giving $2M_n-U_n=O(n^{-5})$, a contradiction. This argument never needs a doubled length to be separately recorded.

With positivity on both sides, the infimum at $1/n$ tends to the perimeter by (1) and the presence of $M_n$. In the window $(P/2,3P/2)$ only one-turn lengths occur for all large $n$, again by (1). The largest there recovers $M_n$. This proves perimeter and grazing recovery from the stated sets.

**The mark $1/2$.** For tables sufficiently close to the unit disk in $C^3$, every length below 5 with this mark comes from two bounces. Otherwise take a sequence tending to the disk. Unbounded counts would force uniformly small chords and a rotation tending to zero by the preceding log estimate. With counts bounded, a collapsing chord is excluded by the same estimate. Take a limit. On the disk each orbit with this mark alternates antipodes, so four or more impacts would give length at least 8. For two bounces the chord has to be normal at both ends, hence join opposite support points. With $N=(\cos\theta,\sin\theta)$, $X=hN+h'N'$ parametrizes these points. Their difference shows that the exact two-bounce lengths are the critical values of

$$
 2\big(h(\theta)+h(\theta+\pi)\big),\quad \theta\bmod\pi.                \tag{2}
$$

They are all below 5 near the disk. The reduction to (2) for the comparison will only be used after proving its closeness.

## 3. A finite grazing jet in a Sobolev space

Write $h=1+f$, $R=h+h''=1+r>0$, with modes $0,\pm1$ of $f$ zero, so $P=2\pi$. Angular brackets are averages over $2\pi$. Define the coefficients by the asymptotic expansion

$$
 \frac{M_q}{2q\sin t}\sim 1+\sum_{j\ge1} W_j t^{2j},\qquad t=\pi/q .
 \tag{3}
$$

We give the needed details because stationarity in an infinite-dimensional space needs more than formal shape variations. The support action and the comparison below follow [#14693, Section 2](https://github.com/gitchw/physics-commons-contributions/blob/8d7f4751fb9dab7bb87389299364eb74ff720503/pc10303/proof.md). For the support generating function see also [Baranzini, Bialy and Sorrentino, Section 3.1.1](https://arxiv.org/pdf/2509.06915).

For ordered edge directions $N'(a_i)$ turning once put

$$
 S(a,b)=2\sin((b-a)/2)h((a+b)/2),\qquad
 L(a,b)=\int_a^b h-S(a,b).
$$

The maximum sum of $S$ is $M_q$. Indeed choosing the support points at the mid-angles and summing by parts expresses the sum as the sum of projections of ordered sides onto the given directions. Conversely project a longest polygon onto its own edge directions and maximize each vertex contribution. Hence the minimum sum of $L$ is $2\pi-M_q$.

### 3.1 Density form of the stationary lift

Put $\delta=2t$ and average
$\mathcal E_\delta(u)=\langle L(u(x-\delta/2),u(x+\delta/2))\rangle_x$
over increasing degree-one lifts. Their inverse density $b=(u^{-1})'$ has mean one and determines the average up to the irrelevant origin of $x$. For midpoint $a$ and gap $l$ one has

$$
 L=R(a)l^3/24+(R''(a)-R(a))l^5/1920+O(l^7).
$$

At $l^{2k+3}$ the coefficient is a linear combination of derivatives of $R$ of order at most $2k$. Indeed the Taylor polynomial multiplier in $\partial_a$ is proportional to
$\partial_a^{2k+2}-(-1)^{k+1}$, divisible by $1+\partial_a^2$.

Change variables to $\theta=u(x)$, $dx=b\,d\theta$. The expansion of $\delta^{-3}\mathcal E_\delta$ starts with $\langle R b^{-2}\rangle/24$. At order $\delta^{2k}$ each term is an average of a product of derivatives of $R,b$ of total derivative order at most $2k$, with analytic factors in the undifferentiated positive functions. To see the count, the $s$-th lift derivative in $\theta$ coordinates is $(b^{-1}\partial_\theta)^{s-1} b^{-1}$. A gap factor beyond its first order therefore spends at most one derivative per additional power of $\delta$. A midpoint shift of order $s$ spends $s-1$ on the lift and one on the shifted coefficient. Symmetry leaves only even powers.

The Euler equation in $b$ sets the variational derivative equal to a scalar under $\langle b\rangle=1$. Its leading solution and linearization are

$$
 b_0=R^{1/3}/A,\qquad A=\langle R^{1/3}\rangle,\qquad
 m=R b_0^{-4}/4>0 .
$$

At order $2k>0$ solve $m b_k=F_k+\lambda_k$, with mean zero for $b_k$ and $F_k$ known from earlier orders. Thus $\lambda_k=-\langle F_k/m\rangle/\langle 1/m\rangle$. Taking a variational derivative preserves the derivative bound, by moving the derivatives on a variation to the other factors. Consequently the coefficients of the formal density and of the stationary value are finite sums of products with the same total bound, counting derivatives also inside all averages. Denominators introduced by this recursion depend only on order-zero expressions. This follows inductively since inserting $b_i$ costs at most $2i$ derivatives. No convergence of the full series is used.

Here is the connection to actual polygons. Truncate the density high enough and integrate and invert to obtain $u$. Its unscaled first variation in the lift has uniform error $O(\delta^B)$ for any prescribed $B$, by smooth Taylor expansion to sufficiently high order. Indeed a lift variation $\eta$ gives $\Delta b=-(b\,\eta\circ u^{-1})'$, so a constant variational derivative drops out and the smooth expansion may also be differentiated in angle. Write $F(u(x))=u(x+\delta)$ and choose a primitive $J$ of $L_2(F^{-1}(a),a)$, subscripts here denoting argument derivatives. Then

$$
 L_2(F^{-1}(a),a)+L_1(a,F(a))=O(\delta^B).
$$

For fixed $a$, the minimum of $L(a,b)-J(b)+J(a)$ on $[a,a+2\pi]$ occurs at $F(a)$. Indeed $L_{12}=-R((a+b)/2)\sin((b-a)/2)/2<0$ in the interior, so the derivative in $b$ changes sign there from negative to positive. The minimum has derivative in $a$ given by the last displayed error, hence oscillation $O(\delta^B)$. The $J$ increments telescope to a common constant. The lift lists close and attain the individual minima. Averaging them proves $(2\pi-M_q)/q=\mathcal E_\delta(u)+O(\delta^B)$. Expanding $(2t-\mathcal E_{2t})/(2\sin t)$ proves (3).

In particular $W_j$ has total derivative order at most $2j-2$ in $R$. For later use, the first two terms of the stationary value are

$$
 \mathcal E_\delta=\frac{A^3\delta^3}{24}
 -\frac{A^4\delta^5}{1920}
 \left\langle R^{-1/3}+\frac89(R')^2 R^{-7/3}\right\rangle+O(\delta^7).
 \tag{4}
$$

The leading term is stationary under density variations of mean zero. Thus the coefficient of $\delta^5$ uses just the leading lift. Put $\theta=u(x)$ and $v=u'(x)=A R(\theta)^{-1/3}$. In this calculation primes on $R$ denote $\theta$ derivatives and primes on $v$ denote $x$ derivatives. The midpoint is $u+\delta^2 v'/8+O(\delta^4)$ and the gap is $\delta v+\delta^3 v''/24+O(\delta^5)$. Substitution gives the fifth coefficient

$$
 \frac{1}{192}\left\langle R' v' v^3+R v^2 v''\right\rangle_x
 +\frac{1}{1920}\left\langle (R''-R)v^5\right\rangle_x .
$$

Since $\partial_x(R(u)v^2)=R'(u)v^3+2R(u)vv'$, periodic integration by parts cancels the term with $R'$ in the first average. Using $v'=-(A^2/3)R'R^{-5/3}$ and $dx=d\theta/v$ gives

$$
 \left\langle R' v' v^3+R v^2 v''\right\rangle_x
 =-2\left\langle R v(v')^2\right\rangle_x
 =-\frac{2A^4}{9}\left\langle (R')^2R^{-7/3}\right\rangle_\theta .
$$

In the second average one power of $v$ also cancels against the measure. Integrating the $R''$ term by parts in $\theta$ yields

$$
 \left\langle (R''-R)v^5\right\rangle_x
 =A^4\left\langle (R''-R)R^{-4/3}\right\rangle_\theta
 =A^4\left\langle \frac43(R')^2 R^{-7/3}-R^{-1/3}\right\rangle_\theta .
$$

In units of $A^4/1920$ the derivative-square coefficient is therefore $-20/9+4/3=-8/9$, proving (4).

### 3.2 Estimates

Use $m=14$. Each $W_j$, $1\le j\le15$, is real analytic near zero in the real Hilbert space of $f\in H^{16}$ with the three omitted modes. In fact $\|f\|_{H^{16}}\asymp\|r\|_{H^m}$. Integrate by parts in each average until no derivative exceeds $m$. If one exceeds $m$, the total on all other factors is at most $m-1$, so this procedure terminates. Products of the resulting factors are integrable by one-dimensional Sobolev embedding, with at most two derivatives of order $m$. The undifferentiated functions and order-zero denominators have convergent analytic expansions near the disk. This also proves the assertion for products of averages.

We will need a bound valid before the high norm is known to be small. Write $Q_j$ for the quadratic part at zero. The constant vanishes and rotation invariance excludes a linear term. Uniformly for $\|r\|_{H^1}$ sufficiently small,

$$
 |W_j-Q_j|\le C\|r\|_{H^1}\|r\|_{H^m}^2 .                              \tag{5}
$$

To check this, expand the order-zero factors in $r$ after integration by parts. In a term of degree $k\ge3$ put the two largest derivative orders in $L^2$ and the rest in $L^\infty$, also valid for normalized separate averages. Bound a derivative of order $d$ by $H^d$ in the first two slots and by $H^{d+1}$ elsewhere. Interpolation from $H^1$ to $H^m$ uses total high exponent at most two. Indeed with two positive orders it is at most $(2m-2)/(m-1)$, and with fewer it is at most one. The other slots never have order $m$. Thus the product is bounded by $C^k\|r\|_{H^m}^2\|r\|_{H^1}^{k-2}$, summable with the analytic coefficients for small low norm. This proves (5).

## 4. Fourteen measurements

We use $W=(W_1,\ldots,W_{15})$. The following calculation of its quadratic and cubic rows specializes [#14693, Section 3](https://github.com/gitchw/physics-commons-contributions/blob/8d7f4751fb9dab7bb87389299364eb74ff720503/pc10303/proof.md). The multiplier $d_n$ also appears in [Koudjinan and Ramírez-Ros, (2)](https://arxiv.org/pdf/2503.07488).

Let $C=\cot t$, $Y_n=\cot(nt)$, $d_n=C-nY_n$. For an even series write $[\,\cdot\,]$ for the row of coefficients of $t^2,\ldots,t^{30}$ in even steps. Set

$$
 q_n=[d_n^2],\qquad
 T(a,b,c)=\left[\sum_{\mathrm{perm}}
 \left(-\frac C6 d_a d_b d_c-\frac12d_a d_b+
 C c\,d_aY_b d_b+\frac{c^2}{2}Y_a d_aY_b d_b\right)\right].
 \tag{6}
$$

The sum uses all six permutations, even for repeated entries. To derive these rows, write $u=x+w$, $U=(w(x+t)-w(x-t))/2$, $V=(w(x+t)+w(x-t))/2$. With perturbation $\lambda f$, (3) is the stationary expansion of
$\langle(\cos U+C\sin U)(1+\lambda f(x+V))\rangle$.
Indeed the integral part of the deficit averages to $2t$ by a primitive with periodic remainder. Its quadratic and cubic integrands in $(w,\lambda)$ are

$$
 -U^2/2+\lambda(CUf+V f'),\qquad
 -CU^3/6+\lambda(-U^2 f/2+CUV f'+V^2 f''/2).
$$

On a nonzero mode the quadratic Hessian in $w$ is $-\sin^2(nt)$ and the forcing is $-i\sin(nt)d_n f_n$, where $f_n=\widehat f_n$. Thus the linear solution has $U_n=d_n f_n$, $V_n=-iY_n d_n f_n$ at order one in $\lambda$, choosing the lift origin for zero mean. The second-order correction cancels from the cubic value by stationarity. This calculation on trigonometric polynomials is coefficientwise in $t$ since each nonzero sine has an invertible Laurent series. It gives the actual shape variations by the stationary construction of Section 3. Quadratic rows extend to the Hilbert space by density.

The quadratic vector is $\sum_{n\ge2}q_n|f_n|^2$. For $v$ supported on modes 2 through 8 and their conjugates the cubic vector is $\sum_{j=1}^9 T_j X_j$, with the following triples written as $(a,b,a+b)$ and $T_j=T(a,b,-a-b)$.

$$
 (224,\ 235,\ 246,\ 257,\ 268,\ 336,\ 347,\ 358,\ 448),\qquad
 X_j=\frac{2}{1+\mathbf{1}_{a=b}}\operatorname{Re}(v_a v_b\overline{v_{a+b}}).
 \tag{7}
$$

Indeed negative triples give conjugates and a repeated index halves the permutation count.

**Finite algebra.** Put $Q=(q_2,\ldots,q_8)$ as a list of seven rows. The following are the two relations among the sixteen rows, with the vector before the dot acting on that list.

$$
 \begin{aligned}
 &(39,16,0,0,-7,0,0)\cdot Q-3T_1+3T_3=0,\\
 &(-1344,224,24,-120,-80,0,120)\cdot Q+
     48T_1+21T_2-48T_5+9T_8=0.
 \end{aligned}                                                        \tag{8}
$$

The fourteen rows retaining $Q$ and $T_j$ for $j=1,2,4,5,6,7,9$ have invertible first fourteen columns. The first seven columns on $Q$ alone are also invertible. We use the following measurements.

* $A_*=(W_1,\ldots,W_7)$.
* For $j=2,4,5,6,7,9$, let $B_j$ be the coefficient of row $T_j$ when the first fourteen entries of $W$ are expressed in that fourteen-row basis truncated at column 14. Write $B_*$ for these six measurements. Their pure low quadratic terms vanish. Their pure low cubic vector is

$$
 \mathcal B(v)=(X_2-7X_8/3,\ X_4,\ X_5+16X_8/3,\ X_6,\ X_7,\ X_9).        \tag{9}
$$

* Let $E=W\cdot w_*$, where $w_*$ annihilates those fourteen full rows and has last coordinate 1. By (8) the pure low cubic of $E$ is zero. Its quadratic part is

$$
 \mathcal P(f)=\sum_{n\ge9}p(n^2)|f_n|^2,\qquad
 p(n^2)=q_n\cdot w_* .                                                 \tag{10}
$$

Crucially, $\mathcal P$ is equivalent to the squared $H^{16}$ norm on modes $|n|\ge9$. Here are reproducible details for all the finite arithmetic, including a certificate for the sign at infinitely many integers. Let $t\cot t=\sum b_j t^{2j}$. Divide $\cos t$ by $\sin t/t$, starting with $b_0=1$. Column $j$ of $q_n$ is the polynomial

$$
 \sum_{k=1}^j b_k b_{j+1-k}(1-x^k)(1-x^{j+1-k}),\quad x=n^2.
$$

Use $tY_n=\sum b_i n^{2i-1}t^{2i}$ and $td_n=tC-ntY_n$ through $i=18$ in (6). Multiply out, retaining (6) through $t^{30}$. Substitution gives (8). Rational elimination gives first-seven determinant $11256058217869567066112/45$ and negative first-fourteen determinant in the stated order. Solve the latter system with right-hand side minus column 15 for the first fourteen entries of $w_*$. The degree-16 polynomial $p$ has positive leading coefficient and factors as

$$
 (x-1)^2\prod_{n=2}^8(x-n^2)\,D(x-81).
$$

After dividing $D$ by its leading coefficient, the floors of the coefficients in ascending order are

$$
 9289989910348,\ 913938177585,\ 38521372719,\ 901742963,\
 12661701,\ 106644,\ 498,\ 1 .
$$

Thus all coefficients are positive. [verify.py](verify.py) performs these steps by exact series multiplication, elimination and synthetic division. This proves (10)'s norm comparison by positivity for $x\ge81$ and the leading degree.

## 5. Seven unordered critical values

For the low block write

$$
 g_v(s)=2\operatorname{Re}\sum_{j=1}^4 v_{2j}e^{ijs}.
$$

In (2) use $s=2\theta$, subtract 4 and divide by $4\epsilon$. The resulting function tends to $g_v$ in $C^2$ for bounded rescaled tails.

**Lemma.** There is a nonempty open set of even coefficients for which $g_v$ has eight simple critical points with distinct values. If another such trigonometric polynomial with the same four coefficient magnitudes contains any seven of those values among its critical values, it agrees up to shift and reversal. The competitor only needs the same degree bound, zero mean and magnitudes.

Normalize by shift and positive scaling to

$$
 g(s)=2\cos(4s)+\delta u(s),
$$

where $u$ is a real polynomial in harmonics 1 through 3. Write $s_j=j\pi/4$ for $0\le j<8$ and let $y=(u(s_j))$. Evaluation identifies this six-dimensional coefficient space with

$$
 V=\{y\in\mathbb R^8:\ \sum_j y_j=\sum_j(-1)^j y_j=0\}
$$

by discrete Fourier inversion. Every permutation preserving parity preserves $V$. Restrict $u$ by requiring distinct samples within each parity and, for every parity-preserving permutation $\pi$ outside the symmetries $j\mapsto \pm j+2k$, require

$$
 \|\operatorname{proj}_1(\pi y)\|\ne\|\operatorname{proj}_1 y\| ,
$$

where the projection is to the span of the sampled first cosine and sine. These exclude only finitely many proper algebraic sets. Indeed a permutation preserving this norm identically on $V$ preserves the first harmonic subspace, hence its projector on $\mathbb R^8$. The entries are $\cos(s_i-s_j)/4$, so it preserves adjacency on the cycle and is a shift or reversal. Parity forces even shift. Equalities between different samples are also proper linear conditions.

Take $u$ in a small compact neighborhood avoiding the exclusions, and $\delta>0$ sufficiently small. The normalized competitor has the same form with a bounded $\tilde u$. For either polynomial there is exactly one critical point near each $s_j$ and no others, by uniform $C^2$ proximity to the top harmonic. The ordered-by-location critical values are

$$
 2(-1)^j+\delta y_j+O(\delta^2).
$$

The expansion holds in $C^1$ with respect to the coefficients on bounded balls by the implicit function theorem. In particular the reference values are distinct.

If a matching of seven values could use a nonsymmetry for arbitrarily small $\delta$, take a convergent subsequence of both coefficient lists and a fixed matching. The matched signs force parity, so the missing pair completes a parity-preserving permutation. At first order the seven limiting samples match, and the two zero sums determine the eighth. The equal first magnitudes force equal projection norms, contrary to the exclusions. Hence only symmetries are possible, uniformly on the chosen neighborhood. Apply that symmetry to align the locations. Evaluation at any seven of the grid points is injective on $V$. After subtracting the base values and dividing by $\delta$, the seven-value map has derivative uniformly close to this injective linear map on a ball containing both coefficients. Integration along the segment, with the linear map separated off, gives injectivity. This proves the lemma. Taking the interior of the neighborhood and allowing scale and shift gives open sets.

## 6. The remaining angles

Write $\phi_n=\arg v_n$ and suppose all magnitudes are positive. Denote the nine arguments $\phi_a+\phi_b-\phi_{a+b}$ in (7) by
$\alpha,\beta,\gamma,d,e,f_0,g,h_0,i$ respectively, modulo $2\pi$. Here $g$ without a subscript is an angle. Then

$$
 g=\beta+d-\alpha,\qquad h_0=e+f_0-\beta,\qquad i=\gamma+e-\alpha.
 \tag{11}
$$

The first six angles are coordinates modulo rotation. In fact the corresponding integer matrix has deletion minors $2,-3,4,-5,6,-7,8$ in order (also checked by the script). The alternating cofactor vector is the primitive frequency vector. Equivalently adding the row $\phi_3-\phi_2$ gives a unimodular matrix, and rotation changes this last angle by the rotation parameter. Reflection negates all six.

The following open conditions specify the remaining choices of $v$.

* Require the even block from Section 5. Require $\sin\alpha\ne0$ and $\sin d,\sin f_0,\sin g,\sin i,\sin\beta,\sin e$ all nonzero.
* For signs $\sigma_1,\sigma_2,\sigma_3$ not all positive, exclude
$\sigma_1\beta+\sigma_2 d-\sigma_3 g=\alpha$ modulo $2\pi$. Require $\sin(e-\beta)\ne0$.
* Require invertibility in $(\beta,e)$ of the two-by-two derivative of
$(X_2-7X_8/3,\ X_5+16X_8/3)$ with magnitudes and $f_0$ fixed.

All conditions after the even-block condition are open dense on the nonzero modes. The sign exclusions are proper by (11) and the angle coordinates. For the derivative, both $X_2$ and $X_5$ have a factor $|v_2|$, while $X_8$ is independent of it. The coefficient of $|v_2|^2$ in the determinant is nonzero when $\sin\beta\sin e\ne0$. This is an analytic nonvanishing test, so it also holds on an open dense subset of any of the even-block neighborhoods.

Two consequences will be used.

**Local coordinates.** On a local rotation slice the thirteen real functions

$$
 \mathcal Y(v)=\left(\left(\sum_{n=2}^8 q_n |v_n|^2\right)_{1:7},
                   \mathcal B(v)\right)
 \tag{12}
$$

have invertible derivative. Here $1:7$ means entries one through seven inclusive. The first seven recover magnitudes by Section 4. At fixed magnitudes use $(\beta,e,d,f_0,g,i)$ as coordinates by (11). The four individual cosines in (9) control the last four coordinates and the imposed determinant controls the first two.

**Global comparison at leading order.** If another low block has the same (12) and contains seven of the critical values in Section 5, it is congruent to $v$ under rotation and reflection. Indeed first align its even harmonics by the lemma. This fixes $\alpha,\gamma,e,i$. From the third entry of (9) recover $X_8$, then $X_2$ from the first. Thus the cosines of $\beta,d,g$ are known. The sign exclusions fix these angles by (11). The cosine of $f_0$ and that of $e+f_0-\beta$ determine $f_0$ since $\sin(e-\beta)\ne0$. This gives the six angle coordinates. The remaining rotation ambiguity acts on the original harmonics as a common rotation. Nonzero modes 2 and 3 exclude any nontrivial rotational symmetry, and $\sin\alpha\ne0$ excludes a reflection.

**Explicit directions.** For all sufficiently small fixed $\delta>0$ one may take $(v_2,\ldots,v_8)$ equal to

$$
 \big(\delta(1+2\mathrm i),1+3\mathrm i,\delta(3+5\mathrm i),
 2+5\mathrm i,\delta(7+11\mathrm i),3+7\mathrm i,1\big),
 \quad \mathrm i^2=-1 .
$$

For clarity, $\delta$ selects the low profile before taking $\epsilon$ small. For the sample and angle tests remove the positive factors $\delta$ and use the first three even harmonics for $u$ in Section 5. In [the check](verify.py), take $\omega=\exp(\mathrm i\pi/4)$, and evaluate in the quotient given by $\omega\mapsto827747651$ modulo $1000000009$. This is a ring map since its fourth power modulo this integer is $-1$ and the cyclotomic polynomial is $x^4+1$. Conjugation is performed before evaluation by negating the exponent. The eight samples have distinct images. For all 568 excluded permutations the value of $(\sum y_j\omega^j)(\sum y_j\omega^{-j})$ changes. The required nonzero sines follow by comparing products of the triples in (7) with their conjugates. A nonzero image suffices for each inequality. For the last determinant let $S_j$ denote (7)'s expression with imaginary part in place of real part, now including the factors $\delta$. The determinant is
$S_2 S_5+(16S_2+7S_5)S_8/3$.
Its order-$\delta$ term is nonzero since $S_2,S_5,S_8$ have orders $1,2,0$ respectively with the three nonzero sines also checked by the script.

## 7. Analytic references by constrained stationarity

Work on a local slice fixing $\phi_3-\phi_2$ and write $z$ for the low block on that slice, also denoting its real trigonometric polynomial by $z$. Let $\mathcal H$ be the closed real subspace of $H^{16}$ on modes $|n|\ge9$. At $f=\epsilon z+\epsilon^2 w$, $w\in\mathcal H$, set

$$
 Y_\epsilon(z,w)=(A_*(f)/\epsilon^2,\ B_*(f)/\epsilon^3),\qquad
 H_\epsilon(z,w)=E(f)/\epsilon^4.
$$

These functions extend analytically across zero on every bounded neighborhood of $(z,w)$ for sufficiently small $\epsilon$. There are no quadratic low-high cross terms by rotation invariance. The cancellations in Section 4 give

$$
 Y_0(z,w)=\mathcal Y(z),\qquad
 H_0(z,w)=\mathcal P(w)+L_z(w)+D_z,                                   \tag{13}
$$

with $L_z$ continuous linear in $w$ from the mixed cubic, and $D_z$ the pure low quartic. These expansions and their first two derivatives converge uniformly on bounded balls in a fixed slice chart with compact low closure, by the analytic power series near zero in Section 3.

Fix a good $v$ and put $y_0=\mathcal Y(v)$. For $y$ near $y_0$ solve $Y_\epsilon(z,w)=y$ for $z=Z_\epsilon(y,w)$ near $v$ by (12). On **any fixed bounded ball** of $w$ the same local inverse works when $\epsilon$ is sufficiently small. Indeed one can precondition with the inverse derivative at $v$ and use a uniform contraction on a small closed low-coordinate ball, by (13). Its derivatives in $w$ through order two tend uniformly to zero by implicit differentiation. The inverse at zero is independent of $w$.

On this constraint set consider

$$
 K_\epsilon(y,w)=H_\epsilon(Z_\epsilon(y,w),w).
$$

At $(0,y_0)$ the Hessian in $w$ is twice the form in (10), a bounded positive isomorphism to the dual by norm equivalence. The affine gradient has a unique zero $w_0$. The analytic implicit function theorem gives a nearby stationary point $w_\epsilon(y)$, and on every fixed ball containing it the Hessian has a uniform strictly positive lower bound for small enough $\epsilon$. In particular, throughout that ball

$$
 K_\epsilon(y,w)-K_\epsilon(y,w_\epsilon(y))
      \ge c\|w-w_\epsilon(y)\|_{H^{16}}^2 .                               \tag{14}
$$

All balls here can be chosen after bounding comparison tails, as the same local stationary branch works for every larger fixed ball. Finally $y\mapsto Z_\epsilon(y,w_\epsilon(y))$ has invertible derivative near $y_0$ by (12) at zero. Thus the actual low block can be prescribed as $v$, or varied in a neighborhood. This gives thirteen parameters up to rotations, and a smaller neighborhood separates reflections by $\sin\alpha\ne0$. The constructed support has $R>0$ for small $\epsilon$ and defines a strictly convex table by $X=hN+h'N'$ and $X'=R N'$.

**Analyticity of the boundary.** We justify the gain from $H^{16}$ without assuming regularity of a formal lift on a nonsmooth domain. At the stationary point the differential of $H_\epsilon$ is a linear combination of those of $Y_\epsilon$ on the slice, with bounded multipliers. Indeed determine the multipliers by the uniformly invertible low derivative, then use stationarity for every tangent tail variation. In unscaled coordinates the high projection of the differential of

$$
 E-\epsilon^2\lambda\cdot A_*-\epsilon\mu\cdot B_*
 \tag{15}
$$

vanishes. For independent small coefficients of $A_*,B_*$ this high equation is analytic into $\mathcal H^*$ as a function of the **unrestricted** low block and high tail of $f$. At zero its derivative in the high variable is the same invertible Hessian of $\mathcal P$. There is a unique small analytic high solution as a function of the finite parameters. It includes our table. All functionals are invariant under angular shifts, so translating the low Fourier phases by $n s$ translates the high solution by $s$ with multipliers fixed. Uniqueness applies since the norm is translation invariant. The translated high function is therefore analytic in $s$ with values in $H^{16}$. Evaluation at any angle is continuous, proving real analyticity. Also every fixed derivative in $s$ tends to zero in $H^{16}$ as the finite parameters tend to zero, by the same analytic map. This proves the asserted smooth convergence.

## 8. Global exclusion of other partners

Take any smooth positive-curvature table with the same perimeter and fourteen measurements. Remove translations and use the same notation $f,r$ for its perturbation. All estimates below are uniform for the references in a sufficiently small closed parameter neighborhood. No smallness of this competitor is assumed.

First $W_1,W_2=O(\epsilon^2)$. Put $U=\langle R^{-1/3}+(8/9)(R')^2R^{-7/3}\rangle_\theta$. Substituting $\delta=2t$ in (4) and dividing $2t-\mathcal E_{2t}$ by $2\sin t$ gives

$$
 W_1=\frac{1-A^3}{6},\qquad
 W_2=\frac7{360}-\frac{A^3}{36}+\frac{A^4 U}{120}.
$$

Hence $A=1+O(\epsilon^2)$ and $U=1+O(\epsilon^2)$. The first summand averages at least one by convexity and $\langle R\rangle=1$. Thus $(R^{-1/6})'$ has $L^2$ norm $O(\epsilon)$. Somewhere $R=1$, so $R=1+O(\epsilon)$ uniformly and $\|r\|_{H^1}=O(\epsilon)$.

Split $f=l+u$ into low and high parts. We have $\|l\|_{H^{16}}=O(\epsilon)$ since it lies in the fixed low space. The reference value of $E$ is $O(\epsilon^4)$ by (13). By (5) and (10),

$$
 c\|u\|_{H^{16}}^2\le C\epsilon^4+C\epsilon(\epsilon^2+\|u\|_{H^{16}}^2).
$$

Absorption puts $f$ in an $O(\epsilon)$ ball in $H^{16}$. Now expand through degree three. The pure low cubic of $E$ vanishes, so the cubic error is bounded by $C\epsilon^2\|u\|_{H^{16}}$, and the remainder is $O(\epsilon^4)$. Absorbing again gives

$$
 \|u\|_{H^{16}}\le C\epsilon^2 .                                         \tag{16}
$$

In particular the two-bounce identification in Section 2 applies.

Suppose contrary to the claim that there are noncongruent partners also containing the seven specified lengths for a sequence $\epsilon\downarrow0$. Write $l=\epsilon z$, $u=\epsilon^2 w$. The scaled low blocks on both sides have convergent subsequences and the tails stay bounded. By (13) the two low limits have the same (12), so in particular equal magnitudes. By (2) and $C^2$ convergence of the rescaled width functions the seven distinct limiting reference values are critical values on the other side. Indeed the eight simple reference critical points persist and exhaust the circle, and one can extract converging critical positions for each matching value. Section 6 now identifies the limiting low blocks up to isometry. Align the tables and place them on the same local rotation slice, using the local inverse at that common limit. The reference construction on overlapping charts agrees locally by the uniqueness in Section 7, or one can work throughout in a single small reference chart. The common measured $y$ is near the limiting $y_0$. Both tails lie in a fixed ball by (16). Equality of $E$ forces equality of the tails by (14), then equality of the low blocks by $Z_\epsilon$. This contradicts noncongruence.

Together with Section 2 this proves determination from the full marked set.

## 9. Why keep the short lengths?

Here we show actual ambiguity for the fourteen grazing measurements used in the proof. Use the coordinates $(\beta,e,d,f_0,g,i)$ of Section 6 and flip $d$ to $-d$ alone. By (11) this changes $\alpha$ and $\gamma$ by $-2d$. It preserves (12) exactly since $d$ occurs there only via $\cos d$.

We can choose good blocks on both sides of this flip with the same magnitudes. Start with an even block in an open set of Section 5. Choose the odd phases to make $d$ zero initially, possible by varying $\phi_7$. The flip then fixes the point, so a neighborhood has both even blocks admissible. In this neighborhood impose the open dense conditions of Section 6 on both sides. This works because the flip is a diffeomorphism on the phase torus. These two blocks cannot agree up to isometry, since $d$ changes sign with $\sin d\ne0$ and $f_0$ stays fixed with $\sin f_0\ne0$.

For their common $y_0$ solve the constraints separately in the two charts with $y=y_0$ and take their stationary tails. These are both determined references by Sections 7–8, with equal thirteen scaled measurements. Choose the one of larger $K_\epsilon$ as reference, breaking ties either way. In the other chart add $s$ times a fixed real unit high harmonic in $\mathcal H$ to the stationary tail, recomputing its low block by $Z_\epsilon$. The two stationary values stay bounded. By (13) at zero the cost of this change is exactly $s^2$ times a strictly positive constant. Choose a fixed sufficiently large $s_0$ and then take $\epsilon$ small, so at $s_0$ the value exceeds both stationary values. Continuity supplies $s\in[0,s_0]$ giving exact equality also of $E$. This comparison is analytic since only a trigonometric polynomial has been added to the analytic stationary support. Its limiting low block is unchanged, uniformly on this segment, so it is noncongruent for all sufficiently small $\epsilon$. It must miss at least one of the seven short marked lengths by Section 8. This proves the second refinement.

## 10. Scope and prior work

* The [Kaloshin–Sorrentino survey](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0143385721000377) places the question in inverse billiard dynamics. [Vig, v3](https://arxiv.org/pdf/2310.05426v3) proves smooth compactness for positive curvature using the hierarchy of grazing invariants. Our proof of the finite Sobolev estimates is direct. [Koval, Theorem 3](https://link.springer.com/article/10.1007/s00222-025-01397-y) treats local determination for ellipses with exceptions. [Fierobe, Kaloshin and Sorrentino](https://link.springer.com/article/10.1007/s00039-026-00760-2) treat deformations with dihedral symmetry near ellipses.
* The extremal use of curvature integrals has substantial precedents. [Hezari and Zelditch, Section 1.4](https://par.nsf.gov/servlets/purl/10558107#page=5) describe the two-parameter spectral determination result of Marvizi and Melrose under noncoincidence. [Murai, Theorem A](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1358-2.pdf) recounts Watanabe's curvature minimization and symmetric ovals. These comparisons use the cited accounts.
* A [2021 Kaloshin announcement](https://www.imj-prg.fr/gestion/evenement/affEvenement/46) states a generic analytic determination claim with period marking. A [2025 talk by Ke Zhang](https://jingzhou2333.github.io/WorkshopDSMP2025/talk/) describes conjugacy near a hyperbolic set and isometry in a symmetric case. [De Simoi's 2025 abstract](https://dynamist.pages.ist.ac.at/2025/04/14/local-marked-spectral-determination-for-%E2%84%A4%E2%82%82-symmetric-planar-billiards-close-to-the-disk/) describes determination within a reflection-symmetric class. These are announcements. Even an open dense assertion alone need not include a prescribed finite-dimensional family or yield the comparison by fourteen coefficients and seven nonmaximal lengths.
* [PC-13455, #14361](https://github.com/OpenRSI-Foundation/physics-commons/issues/14361) supplies the flat-point input, and [PC-10303, #14693](https://github.com/OpenRSI-Foundation/physics-commons/issues/14693) supplies the action and shape expansion precedent. The former's profile theorem fixes the curvature profile. The latter's near-disk theorem assumes a common finite degree bound. Neither restriction appears on our competitors.
* [PC-8848, #14771](https://github.com/gitchw/physics-commons-contributions/tree/2c25511229df8eddb17b8e62f49e9e3f0319c01f/pc8848) already gives asymmetric references for unmarked data at finite regularity $C^{4,1}$. [PC-8849, #14798](https://github.com/gitchw/physics-commons-contributions/tree/cf09d3da28a66ad98c51603cda12a1009f54fcc0/pc8849) gives analytic branches with rotational and reflection symmetries. [PC-10299, #14692](https://github.com/gitchw/physics-commons-contributions/tree/1085bef61ee7073b59787fbb6c01437d72c81bcb/pc10299) uses a related choice of stationary tail for Dirichlet eigenvalues. Here all selection functionals are smooth billiard invariants, and the unordered two-bounce lengths resolve the different low blocks left by that selection. No Laplace eigenvalue data are used.

The threshold is qualitative. No uniform statement over all low directions, genericity in the full space of shapes, or equality of the entire maximal marked functions of the pair in Section 9 is claimed.
