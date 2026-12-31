# Global determination of asymmetric billiards from one-turn maxima

## 1. Results

Write $M_q$ for the maximum at the reduced mark $1/q$ of [PC-6613](https://openrsi.foundation/openrsi-physics/commons/p/PC-006613/). All tables below have smooth boundary of positive curvature. Smooth means $C^\infty$. Recover the perimeter as $\lim M_q$, then rescale to perimeter $2\pi$. Define $W_j$ successively by

$$
 \frac{M_q}{2q\sin t}\sim 1+\sum_{j\ge1}W_j t^{2j},\qquad t=\pi/q. \tag{1}
$$

We count scalar linear combinations of these asymptotic coefficients **after** fixing perimeter. Their evaluation uses an unbounded sequence of rational marks. In normal angle $\theta$, center the support function by deleting modes $\pm1$ (translation). Write $h=1+f$, $R=h+h''=1+r>0$. The mean of $f$ is zero. A vector $z=(z_2,\ldots,z_N)$ also denotes the real function with these Fourier coefficients, conjugates at negative indices and no others. Rotations act by $z_n\mapsto e^{ins}z_n$, and a reflection acts by conjugation.

**Theorem A.** Fix any $N\ge12$, and put $d=2N-3$. There are a finite $J=J(N)$, a fixed list of $d+2$ real linear combinations of $W_1,\ldots,W_J$, and an open dense full-measure set of low directions, with the following property. For any such direction $z$ and small $\epsilon>0$ there is a real analytic asymmetric billiard (its symmetry group is trivial) with

$$
 h=1+\epsilon z+\epsilon^2 w_\epsilon(z),\qquad
 \widehat w_\epsilon(n)=0\ \ (|n|\le N),\qquad
 \|w_\epsilon(z)\|_{H^{J+1}}=O(1). \tag{2}
$$

It is determined by the list up to Euclidean isometry among **all** smooth positively curved tables of the normalized perimeter. On small parameter neighborhoods one can prescribe the low coefficients exactly as in (2), with analytic dependence of the tail, giving $d$ parameters up to isometry. Directions may be taken on the unit sphere or its positive cone, with amplitude included for the parameter count. The construction and the estimates below are local in the good directions and uniform on compact subsets by finite covering. The tables approach the disk in every fixed smooth norm.

**Theorem B.** On a nonempty open set of directions there is a second construction with the same conclusions using just $d+1=2N-2$ fixed linear combinations. For example, $N=12$ gives 21 parameters and 22 readings at fixed perimeter. For a $d$-parameter smooth family as here this count is optimal among smooth scalar measurements that determine every member against unrestricted competitors. The lower bound concerns a common measurement map on a family. It leaves tests designed for a single known table unrestricted.

**Stability for both constructions.** Let $\Delta$ be the largest absolute error in the indicated list for a normalized competitor. There exist $c,C>0$ such that

$$
 \Delta\le c\epsilon^4
 \quad\Longrightarrow\quad
 \inf_{g\in O(2)}\|h_{\rm comp}-g h_{\rm ref}\|_{H^{J+1}}
 \le C\sqrt{\Delta}. \tag{3}
$$

The exponent cannot be increased even at a fixed reference for these finite lists.

In particular, agreement of the original $M_q$ to $o(q^{-2J})$ on any unbounded integer subsequence gives isometry, by taking the limit and comparing successive coefficients. No path, nonmaximal lengths, other windings, or regularity beyond smoothness and positive curvature on the competitor are needed. The results concern **selected tails**. They leave open both the general problem and determination at an arbitrary nearby analytic table.

The key issue is that a high harmonic of size $\epsilon^2$ interferes with the fourth-order phase test for a finite Fourier model. We compute this interference, choose one primitive angle per denominator at which to complete a square, and recover phases using **differences** of the remaining weights. A high Taylor coefficient controls all frequencies beyond these squares. A final perturbation separates the finitely many low branches for Theorem B.

## 2. Finite grazing coefficients as smooth functionals

We give details of the ingredients from [#14693, §§2–3](https://github.com/gitchw/physics-commons-contributions/blob/8d7f4751fb9dab7bb87389299364eb74ff720503/pc10303/proof.md) and [#16060, §§3, 7–8](https://github.com/gitchw/physics-commons-contributions/blob/01d48d4db630ee183b3297f5376b69ccfca5d7e5/pc10301/proof.md) used at arbitrary finite order. Brackets denote angular average.

### 2.1 Actual maxima

For $q\ge3$, $M_q$ is the largest perimeter of a cyclically ordered inscribed $q$-gon. A maximizer exists by compactness, cannot have a repeated neighbor since one can split a nontrivial side, and satisfies the reflection law by tangential stationarity. Conversely a one-turn ray has ordered vertices. Inscribed approximation gives the perimeter limit.

For nondecreasing edge angles making one turn let

$$
 S(a,b)=2\sin((b-a)/2)h((a+b)/2),\qquad L(a,b)=\int_a^b h-S(a,b).
$$

The maximum of the sum of $S$ is also $M_q$. With $T(a)=(-\sin a,\cos a)$, the difference $T(a)-T(b)$ points along the midpoint normal with coefficient $2\sin((b-a)/2)$. Summing its product with the corresponding support points gives the sum of projections of their ordered sides on the prescribed directions. This is bounded by $M_q$. Conversely use the edge directions of a longest polygon and maximize each vertex contribution separately. Thus the minimum total $L$ is $2\pi-M_q$.

Put $\delta=2t$ and take the stationary formal expansion of

$$
 \mathcal E_\delta(u)=\langle L(u(x-\delta/2),u(x+\delta/2))\rangle_x
$$

on increasing degree-one lifts. Use $\theta=u(x)$ and density $b=(u^{-1})'$ of mean one. The origin of $x$ is immaterial. In midpoint $a$ and gap $l$ the expansion is

$$
 L=R(a)l^3/24+(R''(a)-R(a))l^5/1920+O(l^7).
$$

At degree $2i+3$ the coefficient involves derivatives of $R$ through order $2i$, since the multiplier in $h$ is proportional to $\partial^{2i+2}-(-1)^{i+1}$. After dividing the average by $\delta^3$ the series is even. At order $2i$ its products of derivatives of $R,b$ have total derivative order at most $2i$, with analytic undifferentiated factors on the positive range. Indeed the $s$th lift derivative is $(b^{-1}\partial_\theta)^{s-1}b^{-1}$. An extra power in the gap costs at most one derivative. A midpoint shift of order $s$ costs $s-1$ derivatives and one more on the shifted coefficient.

The leading functional is $\langle R b^{-2}\rangle/24$. Equating the variational derivative to a constant gives $b_0=R^{1/3}/A$, $A=\langle R^{1/3}\rangle$. At each higher order solve $m b_i=F_i+\lambda_i$ with $m=R b_0^{-4}/4>0$, known forcing $F_i$, and $\lambda_i=-\langle F_i/m\rangle/\langle1/m\rangle$ imposing mean zero. Integration by parts in a variation redistributes derivatives without increasing their total. Induction gives the same order bound $2i$ for $b_i$ and the stationary coefficient, counting across products of averages. New denominators have order zero.

For a smooth table truncate the density to sufficiently high order, integrate and invert to get $u$. The lift equation with $F(u(x))=u(x+\delta)$ is

$$
 L_2(F^{-1}(a),a)+L_1(a,F(a))=O(\delta^B)
$$

uniformly for any prescribed $B$ with sufficient truncation. Indeed the variation of the density under a lift variation $\eta$ is $-(b\,\eta\circ u^{-1})'$. The constant variational derivative contributes zero. The coefficientwise identity for arbitrary smooth $\eta$ gives the pointwise equation by Taylor expansion of the two shifted smooth terms, with uniform remainders. Take a primitive $P$ of $L_2(F^{-1}(a),a)$. The minimum of $L(a,b)-P(b)+P(a)$ over $a\le b\le a+2\pi$ occurs at $b=F(a)$, since

$$
 L_{12}(a,b)=-R((a+b)/2)\sin((b-a)/2)/2<0
$$

in the interior, so the derivative in $b$ changes from negative to positive there. The minimum varies by $O(\delta^B)$ over a turn by the lift equation. The increments of $P$ telescope to the same constant on all lists, and the lift lists close and attain all individual minima. Averaging them shows $(2\pi-M_q)/q=\mathcal E_\delta(u)+O(\delta^B)$. This proves (1) by expanding $(2t-\mathcal E_{2t})/(2\sin t)$, without requiring convergence of the full series.

### 2.2 Two bounds for the comparison

We use

$$
 W_1=(1-A^3)/6,\qquad
 W_2=7/360-A^3/36+A^4 U/120,\qquad
 U=\langle R^{-1/3}+(8/9)(R')^2R^{-7/3}\rangle. \tag{4}
$$

Indeed the cubic and fifth coefficients of the average deficit are $A^3/24$ and $-A^4 U/1920$. For the latter only the leading lift is needed by stationarity. Set $v=u'=A R(u)^{-1/3}$. In units of $1/1920$ the fifth coefficient is

$$
 10\langle R'(u)v'v^3+R(u)v^2v''\rangle_x+
 \langle (R''(u)-R(u))v^5\rangle_x.
$$

The first average without its factor ten is $-2\langle R(u)v(v')^2\rangle_x$ by parts. Substituting $dx=d\theta/v$ and integrating $R'' R^{-4/3}$ by parts gives the derivative coefficient $-20/9+4/3=-8/9$ after factoring out $A^4$. Thus if $W_1,W_2=O(\epsilon^2)$ then $A,U=1+O(\epsilon^2)$. Jensen gives $\langle R^{-1/3}\rangle\ge1$. Therefore $\|(R^{-1/6})'\|_2=O(\epsilon)$ and, since $R=1$ somewhere, $\|r\|_{H^1}=O(\epsilon)$.

Fix $J\ge3$, $m=J-1$, $s=J+1$. On centered mean-zero functions $\|r\|_{H^m}\asymp\|f\|_{H^s}$. The first $J$ coefficients are analytic near zero in this Hilbert space. Indeed $W_j$ uses at most $2j-2$ derivatives in $R$ in total. Integrate by parts in each average until none exceeds $m$. When one exceeds $m$, the other factors have total at most $m-1$. At most two order-$m$ factors remain, placed in $L^2$, and all others are bounded by Sobolev embedding. Undifferentiated analytic factors expand near $R=1$.

There are no constant or linear terms by disk normalization and rotation invariance. For the quadratic part $Q_j$,

$$
 |W_j-Q_j|\le C_J\|r\|_{H^1}\|r\|_{H^m}^2\qquad
 (\|r\|_{H^1}\text{ sufficiently small}). \tag{5}
$$

In a term of degree $l\ge3$ place the two largest derivative orders in $L^2$ and the rest in $L^\infty$, also valid for products of normalized averages. For order $a$ use $H^a$ in the first two slots and $H^{a+1}$ elsewhere. Interpolation from $H^1$ to $H^m$ costs at most two high powers, since with at least two positive orders the numerator is at most $2m-2$ over $m-1$, and with fewer the cost is at most one. The bounds $C^l\|r\|_{H^1}^{l-2}\|r\|_{H^m}^2$ sum for small low norm. This argument applies before any high norm bound is known.

## 3. Shape variations and the effect of a tail

Only in this section and the next do we take poles. They are poles of **finite-order shape variations at the disk**, never an analytic continuation of (1) for the unknown table.

Put $C=\cot t$, $Y_n=\cot(nt)$, $d_n=C-nY_n$. Write $u=x+\xi$, $D\xi=(\xi(x+t)-\xi(x-t))/2$, $B\xi=(\xi(x+t)+\xi(x-t))/2$, $U_0=D\xi$, $V=B\xi$. By taking a primitive of $h$ the integral part of the averaged deficit is $2t$. Thus (1) is the stationary expansion of

$$
 \langle (\cos U_0+C\sin U_0)(1+f(x+V))\rangle.
$$

Its quadratic and cubic integrands, with $U_0$ denoted by $u_*$, are

$$
 L_2^*=-u_*^2/2+C u_* f+V f',\qquad
 L_3^*=-C u_*^3/6-u_*^2 f/2+C u_* V f'+V^2 f''/2.
$$

The lift origin can be chosen to make $\xi$ mean zero. The quadratic Hessian in $\xi$ on mode $n\ne0$ is $-\sin^2(nt)$ and the forcing is $F_n(f)=-i\sin(nt)d_n f_n$. The linear response to $z$ has

$$
 (D\xi_1)_n=d_n z_n,\qquad (B\xi_1)_n=-i Y_n d_n z_n.
$$

These identities follow by Fourier multiplication and are valid formally by inversion in Laurent series. The solution from Section 2 gives the same variations by uniqueness at every nonzero mode. For trigonometric polynomial inputs only finitely many modes occur at each shape order. The constant gradient equation follows from invariance under shifting the lift argument. The resulting quadratic and cubic series in the shape are

$$
 Q(z)=\sum_{n\ge2} q_n |z_n|^2,\qquad q_n=d_n^2,\qquad
 T(z)=\langle L_3^*(D\xi_1,B\xi_1,z)\rangle. \tag{6}
$$

The quadratic formula for each finite jet extends by density. At $t=\pi/m$, $m=2,3$, the pole coefficient of order four in $T$ equals $3\operatorname{Re}S_m$, where

$$
 S_m=\sum_{\substack{a,b\ge2,\ a+b\le N\\m\mid a,\ m\mid b}}
 z_a z_b\overline{z_{a+b}} . \tag{7}
$$

Pairs are ordered. Only $V^2 z''/2$ contributes, with leading $V_a=i z_a/a$ at pole order two for $m\mid a$. The coefficient for an ordered triple summing to zero is $c^2/(2ab)$. Its cyclic average is $1/2$ by $a^3+b^3+c^3=3abc$. Grouping by signs gives (7).

### 3.1 Translated squares

Consider $f=\epsilon z+\epsilon^2 w$, initially with $w$ supported on $N<|n|\le 2N$. Write $G=-D\partial_{u_*}L_3^*+B\partial_V L_3^*$ at the linear response and $f=z$. The order-$\epsilon^4$ stationary coefficient is

$$
 \langle L_4^*(D\xi_1,B\xi_1,z)
       - (D\xi_1)^2 w/2 + C(D\xi_1)(B\xi_1) w'
       +(B\xi_1)^2 w''/2\rangle
 +\frac12\sum_{0<|l|\le2N}
       \frac{|G_l+F_l(w)|^2}{\sin^2(lt)}, \tag{8}
$$

where $L_4^*=u_*^4/24-Cu_*^3 z/6-u_*^2 V z'/2+C u_* V^2 z''/2+V^3 z'''/6$. Modulus notation means the product of opposite modes for real $t$, continued algebraically. In fact the second lift correction enters with linear forcing $G+F(w)$ and the quadratic Hessian above. Substituting its stationary value gives the sum. The third lift correction cancels by first-order stationarity. The term of order three is still $T(z)$ because the quadratic cross term vanishes.

For $N<k\le 2N$, take $t_r=\pi r/k$, $(r,k)=1$, $1\le r<k/2$. Write $\Lambda_{k,r}$ for the order-two pole coefficient there. Set

$$
 P_r(a)=d_a(t_r)d_{k-a}(t_r),\qquad
 B_{k,r}(z)=\tfrac12\sum_{a+b=k,\ 2\le a,b\le N}P_r(a)z_a z_b.
$$

The first average in (8) is regular there and only $l=\pm k$ in the sum contributes. At $t_r$,

$$
 F_k(w)=i(-1)^r k w_k,\qquad
 G_k=(-1)^r(C(D\xi_1)z'+(B\xi_1)z'')_k
     =i(-1)^r k B_{k,r}(z).
$$

Indeed an ordered pair contributes $i(-1)^r b d_a(C+bY_a)z_a z_b$, and $Y_b=-Y_a$. Symmetrizing replaces $b$ by $k/2$. Thus

$$
 \Lambda_{k,r}\big(\text{order four in (8)}\big)
     =|w_k+B_{k,r}(z)|^2. \tag{9}
$$

In particular, for a block ending at $k-1$, the order-two pole of the **cubic** term involving a newly added mode $z_k$ is $2\operatorname{Re}(\overline{z_k}B_{k,r}(z_{<k}))$. This follows by taking the part linear in $w_k$ in (9) with cutoff $k-1$. No cubic contains two copies of the top absolute frequency for a block ending there.

### 3.2 Finite implementation

Take $\mathcal V$ to be the real space of even polynomials in the functions $\cot(nt)$, $1\le n\le 2N$, of total degree at most 12, regular and zero at the origin. Here even refers to $t$. It contains (6) for low inputs, the coefficients of (8), and all $q_n$ for $2\le n\le2N$. In the sum use $G_l/\sin(lt)=-i(\partial_{u_*} L_3^*)_l+Y_l(\partial_V L_3^*)_l$ and $F_l/\sin(lt)=-i d_l w_l$, with the appropriate opposite-mode sign in a product. There are at most six cotangent factors before squaring. Regularity and the zero constant of the combined coefficients follow from Section 2.

Put $b=12N(2N+1)$ and let $\Pi$ be a linear reconstruction into $\mathcal V$ from the first $b$ even Taylor coefficients, exact on $\mathcal V$. Such a map exists. Multiplication by $\prod_{n=1}^{2N}\sin^{12}(nt)$ gives a trigonometric polynomial of degree at most $b$. Its vanishing order cannot exceed $2b$ unless zero, by passing to an ordinary polynomial in $e^{it}$. Thus the indicated jet is injective and a left inverse extends linearly. Fix one such extension throughout. All pole readings below on arbitrary data mean the corresponding linear maps applied **after** $\Pi$. We write $W$ for the coefficient list starting at $W_1$.

## 4. A positive measurement for all high modes

Define one scalar measurement, for an integer $J>b$ to be fixed, by

$$
 E(W)= W_J-[t^{2J}]\Pi W+
       \sum_{k=N+1}^{2N}\Lambda_{k,1}(\Pi W). \tag{10}
$$

On $\mathcal V$ the first difference vanishes. On the quadratic weights the values are zero for $2\le n\le N$ and one for $N<n\le2N$ by the residue $-1$ of $d_n$ at the indicated primitive poles. No other denominator in this band divides that index. The pure low cubic also vanishes under $E$.

For all sufficiently large $J$ we have

$$
 p_n=E(q_n)\asymp_J n^{2J+2}>0\qquad(n>2N). \tag{11}
$$

Here $E(q_n)$ uses the Taylor coefficients of $q_n$ even when $q_n\notin\mathcal V$. To prove the uniform sign choose $\pi/(2N+1)<\rho<\pi/(2N)$. The fixed map $\Pi$ and Cauchy's bound on $|t|=\rho$ bound the last two terms in (10) by $C(1+\rho^{-2J}) n^{2b+2}$. Indeed, writing $t\cot t=\sum b_i t^{2i}$, the $j$th coefficient of $q_n$ is

$$
 Q_j(n)=\sum_{i=1}^j b_i b_{j+1-i}(1-n^{2i})(1-n^{2(j+1-i)}). \tag{12}
$$

For $i>0$, $b_i<0$ by $(2i+1)b_i=-{\mathbf{1}}_{i=1}-\sum_{l=1}^{i-1} b_l b_{i-l}$. Also $|b_i|\asymp \pi^{-2i}$ by subtracting $2t^2/(t^2-\pi^2)$ to remove the nearest poles. The $i=1$ term alone gives $Q_J(n)\ge c\pi^{-2J} n^{2J+2}$ for $n\ge2$. The ratio of the error bound to this lower bound tends uniformly to zero since $(2N+1)\rho>\pi$ and $2N+1>\pi$. The upper bound follows from (12). Fix such a $J$ and $s=J+1$. There is no optimization of the required jet order here. The choice $J>b$ may be extremely large. The count in the theorems applies to scalar combinations regardless of the number of coefficients needed to evaluate them.

On the real high space $\mathcal H\subset H^s$ with modes $|n|>N$ use the equivalent squared norm
$\|w\|_*^2=\sum_{n>N}p_n|w_n|^2$. Define $B_1(z)$ by positive coefficients $B_{k,1}(z)$ for $N<k\le2N$, zero elsewhere, and conjugates. We obtain the analytic extension

$$
 H_\epsilon(z,w)=\epsilon^{-4} E(W(\epsilon z+\epsilon^2w)),
 \qquad H_0(z,w)=\|w+B_1(z)\|_*^2. \tag{13}
$$

Indeed (9) gives (13) on the finite band. The other high modes enter at this order only through (11), since rotation invariance requires a mixed cubic with two low factors to have third frequency at most $2N$. This is where retaining the translated term is essential. For any individual $\Lambda_{k,r}\Pi W$ divided by $\epsilon^4$ there is also an analytic extension, with leading value (9) plus a continuous quadratic form in the modes beyond $2N$ given by the same functional on their $q_n$. In particular at $w=-B_1(z)$ it gives

$$
 D_{k,r}(z)=|B_{k,r}(z)-B_{k,1}(z)|^2. \tag{14}
$$

All these extensions and their first two derivatives converge uniformly to their limits on bounded sets of $(z,w)$ as $\epsilon\to0$, by the convergent power series on a ball in Section 2. Only this finite collection of continuous functionals is applied to an infinite tail.

## 5. Which low blocks can the measurements distinguish?

### 5.1 A square map with generically finite fibers

Use $W_1,\ldots,W_{N-1}$ divided by $\epsilon^2$ and $N-2$ fixed linear readings annihilating $q_2,\ldots,q_N$ divided by $\epsilon^3$. Denote the resulting $d$-vector by $Y_\epsilon(z,w)$ with the same substitution as in (13). Its analytic limit $Y_0(z)$ is independent of $w$. The first $N-1$ entries determine the magnitudes, since (12) as a polynomial in $x=n^2$ is divisible by $(x-1)^2$ and the quotients have successive degrees $0,\ldots,N-2$ with positive leading coefficients. We choose the other entries so that two give $\operatorname{Re}S_2,\operatorname{Re}S_3$ in the limit and the map has full differential rank modulo rotations off a proper algebraic set.

Here and below $r$ as a subscript on a pole or pair weight indexes primitive angles. Write $\Delta_r P(a)=P_r(a)-P_1(a)$. On a block ending at $k$ consider the difference of order-two readings at $r$ and 1 with denominator $k$. It kills all quadratic weights through $k$. Its cubic is a weighted sum of $\operatorname{Re}(z_a z_{k-a}\overline{z_k})$ with weights $\Delta_r P(a)$ over ordered pairs by (9). To keep this reading unchanged on the block while killing all later quadratic weights, extend it linearly from the span of the quadratic and cubic functions for the block, prescribing zero on $q_{k+1},\ldots,q_N$. This is consistent by inspecting the largest later index with a nonzero coefficient at its primitive pole, then descending. Compose with $\Pi$. Use the two fourth-order pole coefficients in (7), each divided by three, on the whole space.

Start at $N=7$ for this rank argument. In addition to (7), take both differences at 7 and the difference at 5, the latter **on the entire block through 7**. At 5 the difference kills $q_6,q_7$ since they are regular there. The two differences at 7 separate the pair products for $(2,5)$ and $(3,4)$ by the determinant in Section 5.2. After subtracting the known contribution of $(2,5,-7)$ and its permutations and conjugates from the reading at 5, only $(2,3,-5)$ and its copies contribute. Its weight difference is nonzero by the odd central formula below. Indeed the only positive triples with one entry 5 (writing the sum as positive) are $235,257$.

For phases $\phi_n$ write $\phi_a+\phi_b-\phi_{a+b}$ for a triple angle. The recovered cosines are those for $257,347,235$ and, from $S_3$, $336$. They recover these angles locally wherever the sines are nonzero. The angle for $224$ is the angle for $235$ plus that for $257$ minus that for $347$. Thus $S_2$, involving just $224$ and $246$ with known positive factors, recovers the cosine for $246$. These five independent angles give local coordinates modulo rotations. Indeed given $\phi_2,\phi_3$, the angles for $224,235,246,257$ give $\phi_4,\ldots,\phi_7$ successively, and $336$ gives $2\phi_3-3\phi_2$ up to the now known constants. The excluded zero sines and magnitudes are proper algebraic restrictions.

Append one difference at each $k=8,\ldots,N$. At least two primitive representatives exist and the central weight varies strictly by the formulas below. The new cubic is a nonconstant sinusoid of $\phi_k$ for generic lower modes, since the central monomial has nonzero coefficient and the unordered monomials are distinct. To check rank, set $|z_k|=\eta$ and divide the last angular row by $\eta$. As $\eta\to0$ the upper old angular block tends to the old differential, its new phase column tends to zero, and the last diagonal entry can be made nonzero by choosing $\phi_k$. The central weight used here can be read directly from Section 5.2, including for $k=8,9,10$. This proves the induction, including for the two rows (7) evaluated on each larger block. The extensions of the other rows can be made successively, preserving their restrictions. Thus full rank holds generically by polynomiality.

### 5.2 Rank of the differences

Take $m=\lfloor k/2\rfloor$, and number the central pairs by $a=m-l$, writing $P_l^*=P_r(m-l)$ and $A_l=\Delta_r P(m-l)$. In the following rank assertions the rows run over all primitive $1<r<k/2$. We need

1. $A_0 A_1$ nonzero in some row for $k=2N-2,2N-3$.
2. The three columns $A_0A_1,A_0A_2,A_1A_2$ independent for $k=2N-4$.
3. $\Delta_r P(N) A_0,\Delta_r P(N) A_1$ independent for $k=2N-j$, $5\le j\le N-2$.

Here are details covering all integers in these ranges. By $Y_{k-a}=-Y_a$,

$$
 P_r(a)=C^2+(k-2a)C Y_a-a(k-a)Y_a^2.
$$

For even $k=2m$ let $y=\tan^2 t_r$. Then

$$
 P_0^*=1/y,\quad P_1^*=1/y+2-(m^2-1)y,\quad
 P_2^*=1/y+8/(1-y)-4(m^2-4)y/(1-y)^2.
$$

For odd $k$ use the odd member of $r,k-r$ (the weights are unchanged) and $u=\tan^2(t/2)$ at that representative. Then

$$
 4uP_0^*=1-k^2u^2,\qquad
 4uP_1^*=(1-u)^2+\frac{6u(1-u)(3-u)}{1-3u}
            -\frac{(k^2-9)u^2(3-u)^2}{(1-3u)^2}.
$$

These follow from $Y_{m-l}=\tan(lt_r)$ in the even case and $\tan((l+1/2)t)$ in the odd case. For the indicated columns and denominator ranges the arguments are distinct, avoid the displayed poles, and number $\varphi(k)/2$ including the anchor $r=1$. In both cases $P_0^*$ strictly decreases in the stated variable.

For even $k$, $A_1/A_0=X=1+(m^2-1)y y_1$ where $y_1$ is the anchor. The ratio $Z=A_2/A_0$ has numerator of degree at most two over $(1-y)^2$ with an actual double pole at 1, by subtracting the anchor first. The columns in item 2 reduce to $X,Z,XZ$. In $aX+(b+cX)Z$ the pole forces $b=c=0$ for identical vanishing. Clearing denominators gives degree at most three, so four rows suffice. For odd $k$, a nontrivial combination of $A_0,A_1$ gives a nonzero rational function by the double pole of $P_1^*$ at $1/3$. Clearing $u(1-3u)^2$ gives degree at most four, already vanishing at the anchor. Hence four other rows give independence. These arguments also give item 1, since $A_0$ is always nonzero and in the odd case $2N-3\ge21$ has at least four other rows.

For item 3, at least half of the $\varphi(k)/2$ rows including the anchor have $\Delta_r P(N)\ne0$. To see this, first $P_1(a)>0$ for $2\le a\le k-2$ by strict decrease of $x\cot x$ on $(0,\pi)$. It is not constant across primitive angles for $k\ge14$. We may take $a\le k/2$. If $a=k/2$ use the even central formula. Otherwise choose the following primitive $r$ near $k/2$.

* For odd $k$, $r=(k-1)/2$ gives $|Y_a|\ge\tan(\pi/(2k))=C$.
* For $4\mid k$, $r=k/2-1$ gives $|Y_a|\ge\tan(\pi/k)=C$.
* For $k\equiv2\bmod 4$, $r=k/2-2$ gives $|Y_a|\ge\tan(\pi/k)$ and $C=\tan(2\pi/k)<3\tan(\pi/k)$. For $a=2$ specifically $Y_a=-\cot(4\pi/k)<0$.

The lower bounds follow from the nonzero distance of $at_r$ to $\pi/2$ modulo $\pi$. In all cases one of $C-aY_a,C+(k-a)Y_a$ is negative and the other positive. The values are conjugates in the real cyclotomic field since $\cot(nt)=i(e^{2int}+1)/(e^{2int}-1)$ and the products contain $i^2$. The units modulo $k$ modulo sign act transitively, so each distinct value has the same multiplicity. This proves the half bound. Thus two usable rows suffice in the even case by $X$, and four suffice in the odd case as above.

**Small counts.** For even $k\ge14$, $\varphi(k)\ge6$. For odd $k\ge14$, the only cases with $\varphi(k)<14$ are 15 and 21. For even $k\ge20$ the only cases with $\varphi(k)<10$ are 20, 24, 30. These lists follow by $\varphi(k)^2\ge k/2$ (factor by prime powers) and enumeration up to twice the squares of the respective largest excluded integer, as in [verify.py](verify.py). For the odd exceptions the possible outer indices are $12,13$ at 15 and $13,\ldots,19$ at 21. Here and for the base rank the following table gives exact minors. Use the indicated column order, central meaning $A_0,A_1$, outer meaning item 3 and products meaning item 2.

| $k$ | columns | prime $p$ | root $z$ | rows | determinants modulo $p$ |
|---:|---|---:|---:|---|---|
| 7 | central | 29 | 7 | 2,3 | 21 |
| 15 | outer | 31 | 7 | 2,4 | 10,24 |
| 21 | outer | 43 | 9 | 2,4 | 25,8,26,1,23,18,19 |
| 20 | products | 41 | 2 | 3,7,9 | 40 |
| 24 | products | 73 | 7 | 5,7,11 | 63 |
| 30 | products | 31 | 3 | 7,11,13 | 19 |

Replace $\cot(nt_r)/i$ by $(z^{rn}+1)/(z^{rn}-1)$, keeping the minus sign in each product of two cotangent-linear factors. Each $z$ has exact order $k$ in the finite field. Vanishing in characteristic zero would give a numerator divisible by the monic cyclotomic polynomial after clearing denominators. Its reduction vanishes at $z$ by factorization of $X^k-1$, while the denominators are units. This certifies all ranks.

As an additional rank check independent of the induction, [verify.py](verify.py) samples the quadratic columns and the angular derivatives of the unsimplified cubic (6) at $N=12$ modulo 1009. It uses $e^{2it}=2,\ldots,49$ where denominators are invertible and $z_n=1+n^2+i(n^3+n)$, with signed indices for conjugation. A square root of $-1$ is used for $i$. The rank is 21 including the eleven quadratic columns, with rotation in the kernel of the phase block. The induction stands independently of this example.

### 5.3 Global separation with one more reading

We first use all (14). Temporarily factor out $z_n\mapsto e^{i(ns+\gamma)} z_n$ for positive $n$, which preserves the magnitudes and (14). Make $z_N,z_{N-1}$ positive, possible uniquely modulo full periods since the indices are consecutive. Denote the resulting coefficients by $b_n$. Put $\theta=\arg b_{N-2}$, $\psi=\arg b_{N-3}-\theta$.

For $k=2N-j$ the first two cases $j=2,3$ each have two unordered pairs. Subtracting the diagonal squared moduli in (14) recovers $\cos\theta,\cos\psi$ by item 1. For $j=4$ there are three pair products
$b_N b_{N-4}, b_{N-1}b_{N-3}, b_{N-2}^2$.
After subtracting the diagonals, item 2 gives their three real inner products (the multiplicity factors are known). Thus $\cos(\psi-\theta)$ is known. Require $\sin\theta\sin\psi\sin(\psi-\theta)\ne0$. This fixes the two angles up to simultaneous conjugation, and the inner products with the last two independent products determine the first.

Induct on $5\le j\le N-2$. The unknown term in the difference inside (14) is $\Delta_r P(N)b_N b_{N-j}$. Write the rest as $D_r'$, already known. Subtracting squared moduli gives the real inner products of $b_{N-j}$ with $\Delta_r P(N) D_r'$ up to a known positive factor. Require the latter vectors to span the real plane. This is generic by item 3, since the two central unordered pairs are internal, with disjoint index sets, and one may set their products to 1 and $i$ with all other internal coefficients zero. The argument tests a polynomial minor, so using zeros for this test causes no restriction on the eventual nonzero coefficients.

Finally $S_2,S_3$ both transform by the common phase $e^{i\gamma}$. Require $\operatorname{Im}(S_2\overline{S_3})\ne0$. The two real parts therefore restore the common phase uniquely for either choice of conjugation. This condition is proper since the monomial $z_2^2\overline{z_4}\overline{z_3}^2 z_6$ occurs in $S_2\overline{S_3}$ but its conjugate cannot occur. The failures of these conditions are contained in proper real algebraic sets by clearing nonzero moduli or using the original pair products. Modes 2 and 3 rule out nontrivial rotations, and the last condition rules out any reflection. We have proved uniqueness of a good block against **any** block sharing $Y_0$ and (14).

We record why one fixed linear combination of (14) suffices generically. On the open set of nonzero modes use the rotation slice $z_N/z_{N-1}>0$ real. Equal $Y_0$ fixes magnitudes, so the remaining phase space on this slice is compact for each fiber. The map is proper over the output region with all recovered magnitudes positive, by the same fact on compact subsets. Its critical locus is null by the rank proof, and the phase exclusions above are also null. Their union is relatively closed and invariant under reflection. Its image is relatively closed by properness and null in dimension $d$ by local Lipschitz continuity. Here the null-set argument on the slice is legitimate because all the excluded conditions are rotation invariant, and taking the product with a rotation coordinate gives local ambient charts. Its inverse image is null by local inversion on the regular set plus the null critical locus. Off this inverse image each fiber consists of finitely many regular good points. Near each such value they are finitely many analytic branches by properness and the inverse function theorem.

For any two noncongruent branches at a value the vectors (14) differ. Almost every real weight vector separates that finite fiber. Cover the regular values under consideration by countably many branch neighborhoods and apply Fubini to the zero sets of these linear tests, omitting congruent pairs. Thus a single fixed linear combination $D$ separates the whole fiber up to reflection at almost every such value. This property is open by the local branches (reflection pairs persist), and pulling back again gives an open dense full-measure set. All exclusions are invariant under positive scaling, by degrees two, three and four of the respective rows. Thus the same holds on the direction sphere. Let $L$ denote the same linear combination of $\Lambda_{k,r}\Pi W$, and $L_\epsilon$ its rescaling by $\epsilon^{-4}$. Then $L_0(z,-B_1(z))=D(z)$.

## 6. Selection, distant competitors and stability

Let $Y$ be the unscaled $d$ readings of Section 5.1, including $W_1,W_2$. For Theorem A use $(Y,L,E)$. For Theorem B use $(Y,E+\tau L)$ with a fixed sufficiently small $\tau>0$. The construction in A takes $\tau=0$.

### 6.1 Local constrained minimum

Near a regular low block on the slice solve $Y_\epsilon(z,w)=y$ for $z=Z_\epsilon(y,w)$. On every fixed bounded ball of $w$ this works in the same small low chart for sufficiently small $\epsilon$. Indeed $Y_0$ is independent of $w$ with invertible low derivative. A contraction preconditioned with its inverse at the center works on a small closed coordinate ball, uniformly by the power series estimates. The first two derivatives in the chart converge uniformly, and
$\|\partial_w Z_\epsilon\|=O(\epsilon)$ by analytic expansion and implicit differentiation.

Set

$$
 K_{\epsilon,\tau}(y,w)=(H_\epsilon+\tau L_\epsilon)(Z_\epsilon(y,w),w).
$$

At $\epsilon=\tau=0$ this is $\|w+B_1(Z_0(y))\|_*^2$. Its Hessian in $w$ is a positive isomorphism to the dual. For small $\tau$, the limiting Hessian stays uniformly positive since the additional term is at most quadratic in $w$ with bounded constant Hessian. Its leading minimum is attained at a unique tail, analytic in $(y,\tau)$. The implicit function theorem for the gradient gives the nearby analytic stationary tail $w_{\epsilon,\tau}(y)$, with $w_{0,0}(y)=-B_1(Z_0(y))$. On any fixed ball containing the stationary tail in its interior the Hessian stays uniformly positive for sufficiently small $\epsilon$. Consequently

$$
 K_{\epsilon,\tau}(y,w)-m_{\epsilon,\tau}(y)
 \ \ge\ c_0\|w-w_{\epsilon,\tau}(y)\|_{H^s}^2,\qquad
 m_{\epsilon,\tau}(y)=K_{\epsilon,\tau}(y,w_{\epsilon,\tau}(y)). \tag{15}
$$

The stationary branch does not change when enlarging the fixed ball. The map $y\mapsto Z_\epsilon(y,w_{\epsilon,\tau}(y))$ is locally invertible by its limit at zero. Thus (2) can prescribe the low block in a neighborhood, with nonzero modes and no symmetry by Section 5.3. Restrict the slice neighborhood to separate its reflected copy. This gives dimension $d$.

**Analytic boundary.** At stationarity the derivative of $H_\epsilon+\tau L_\epsilon$ on the chart is a linear combination of derivatives of $Y_\epsilon$. The multipliers are bounded by the low inverse and bounded derivatives, and the constraint gradient identity in tail directions follows from stationarity. Returning to $f$, the high projection of the differential of

$$
 E+\tau L-\epsilon^2\lambda\cdot Y^{(2)}
                  -\epsilon\mu\cdot Y^{(3)}
$$

vanishes, where the two blocks of $Y$ are separated by their scaling powers. Treat the unscaled multiplier coefficients as independent small parameters. At zero shape and zero multipliers the high equation has invertible tail derivative by (11) and smallness of $\tau$. It is analytic into $\mathcal H^*$. Hence it determines the small tail analytically in the actual unrestricted finite low block and the multiplier coefficients, without imposing a rotation slice in this equation. Rotation invariance of the functionals and uniqueness rotate that solution when the low phases are shifted by $n\alpha$. This gives analytic dependence of the translated support in the Hilbert norm on the rotation angle $\alpha$. Point evaluation proves real analyticity. Every fixed angular derivative tends to zero for the perturbation by the same analytic map at parameters tending to zero. Positive $R$ gives the desired strictly convex curve by $X=h(\cos\theta,\sin\theta)+h'(-\sin\theta,\cos\theta)$ with derivative $R(-\sin\theta,\cos\theta)$.

### 6.2 No initial proximity restriction

For either list assume $\Delta\le\epsilon^4$. The reference has $W_1,W_2=O(\epsilon^2)$ and $(E+\tau L)(W)=O(\epsilon^4)$. Therefore the competitor has the same bounds. By (4) it satisfies $\|r\|_{H^1}=O(\epsilon)$. Split $f=l+u$ at $N$ into low and high modes. The low part is $O(\epsilon)$ in $H^s$ by finite dimensionality. The quadratic part of $E+\tau L$ vanishes on the low space and is coercive on $\mathcal H$, uniformly for small $\tau$, by (11) and continuity of the quadratic part of $L$. By (5),

$$
 c_1\|u\|_{H^s}^2\le C\epsilon^4+
 C\epsilon(\epsilon^2+\|u\|_{H^s}^2).
$$

Absorb to get $\|f\|_{H^s}=O(\epsilon)$. Now use the analytic expansion to third order. The pure low cubic of both measurements vanishes, so the cubic costs at most $C\epsilon^2\|u\|_{H^s}$ and the remainder at most $C\epsilon^4$. Absorbing again gives

$$
 l=\epsilon z,\qquad u=\epsilon^2 w,\qquad
 |z|+\|w\|_{H^s}\le C. \tag{16}
$$

These bounds allow the choice of a fixed ball in (15). In making that choice one may first construct the stationary tails locally, bound them on smaller closed parameter neighborhoods and apply (16), then shrink the amplitude threshold for the resulting ball. The constants may be made uniform on sufficiently small closed reference neighborhoods.

### 6.3 Global branch selection

First consider Theorem A. For any sequence $\epsilon\downarrow0$ with $\Delta/\epsilon^4\to0$, take convergent subsequences of both low blocks using (16) and a compact good reference neighborhood. The two limits have the same $Y_0$. The reference has $H_\epsilon\to0$ by construction. By (13) the comparison then satisfies $\|w+B_1(z)\|_{H^s}\to0$. Its $L_\epsilon$ therefore tends to $D$ of its low limit, which equals $D$ of the reference limit. Section 5.3 gives congruence of the low limits. After alignment both are in the same chart, with the same local choice of stationary branch for the reference. In particular, for all sufficiently small $\epsilon$ and some fixed $c>0$, $\Delta\le c\epsilon^4$ forces entry into this chart up to isometry. Otherwise a sequence with both thresholds tending to zero would contradict the argument. The chart may be chosen with a smaller closed neighborhood of references inside it.

For Theorem B take one of the regular values in Section 5.3 with distinct $D$ on its noncongruent branches. Near it label the finitely many branches modulo reflection by $i$, and write $m^i$ for the corresponding minima. At $\epsilon=0$,

$$
 m_{0,\tau}^i(y)=\tau D(Z_0^i(y))+O(\tau^2) \tag{17}
$$

by differentiating the stationary value, since at $\tau=0$ the minimum is zero. If several branches occur, the unique smallest $D$ wins strictly throughout a smaller closed neighborhood for a fixed sufficiently small positive $\tau$. With only one branch no gap is needed. Use this winning chart for the references. The list now has just $d+1$ entries. For a sequence as above the limiting low blocks have common $Y_0$. The competitor must approach one of the finitely many charts after alignment. By (15) its scaled cost is at least the minimum in that chart at its own $y$. These two measured $y$ vectors differ by $O(\Delta/\epsilon^3)=o(1)$, and the scaled costs differ by $o(1)$. Continuity and the strict gap in (17) exclude every losing chart. The same sequence argument as in A gives entry for $\Delta\le c\epsilon^4$ on the chosen neighborhood. This selection need not realize every good low direction in Theorem B.

### 6.4 Estimate and sharpness

In the common chart the $y$ vectors differ by at most $C\Delta/\epsilon^3$. The cost difference is at most $\Delta/\epsilon^4$ after scaling. The minima and stationary tails are uniformly Lipschitz in $y$ on a smaller neighborhood. Applying (15) at the competitor's $y$ shows that the two tails differ in $H^s$ by at most

$$
 C\big(\sqrt{\Delta}/\epsilon^2+\Delta/\epsilon^3\big).
$$

The low blocks differ by at most $C\Delta/\epsilon^3$ plus $C\epsilon$ times this bound, by Section 6.1. Multiplying the low and high errors by $\epsilon$ and $\epsilon^2$ respectively gives (3), since $\Delta/\epsilon^2\le\sqrt{c\Delta}$. Exact uniqueness follows in particular.

At a fixed reference take a nonzero real trigonometric perturbation supported above $N$ in the joint kernel of the differentials of the finitely many readings. Such a choice exists by dimension. At amplitude $t$ it preserves perimeter and positivity for small $t$ and has error $O(t^2)$. Its distance modulo isometry is bounded below by a positive multiple of $|t|$. Indeed an improving sequence with distance $o(|t|)$ must use transformations tending to the identity by compactness and asymmetry. Its small rotation angle is $o(|t|)$ by the unchanged nonzero low coefficients. The smooth reference then moves by $o(|t|)$ in $H^s$, impossible for this perturbation. This proves exponent sharpness.

For the lower bound on the number of readings, consider a $C^1$ map of at most $d$ scalars, smooth in the family parameters and jointly $C^1$ on their extensions by smooth high-mode perturbations. If it distinguishes a whole open $d$-parameter patch, its maximum rank on the patch must be $d$. Otherwise the finite-dimensional constant rank theorem on a maximal-rank neighborhood gives a nontrivial fiber. Thus there are exactly $d$ readings and an invertible parameter derivative somewhere. Add one fixed nonzero smooth high harmonic, and vary the $d$ parameters by the implicit function theorem to hold all readings fixed. A congruence would force the original parameters by the unchanged low-coordinate convention on the slice and separation from reflections. The added harmonic would then have to vanish. This contradicts determination against unrestricted competitors and proves the lower bound.

## 7. Relation to existing results

* [Kaloshin and Sorrentino](https://arxiv.org/abs/1203.1274) discuss the isometry question and conjugacy. Their [Annals paper](https://annals.math.princeton.edu/wp-content/uploads/annals-v188-n1-p06-p.pdf) treats the local Birkhoff conjecture. [Fierobe, Kaloshin and Sorrentino, §1.3](https://link.springer.com/article/10.1007/s00039-026-00760-2) distinguish the marked problem from deformation rigidity. Their main theorem concerns length-preserving deformations in a symmetric class near ellipses. [Baranzini, Bialy and Sorrentino](https://arxiv.org/abs/2509.06915) obtain disk tests, including single-value rigidity with normalization. [Vig](https://arxiv.org/abs/2310.05426) proves smooth compactness for fixed maximal marked data. [Fierobe, Kaloshin and Trujillo](https://arxiv.org/abs/2608.15401) study propagation from KAM sets. None of these implications is used to turn formal equality into equality of the whole length function.
* Curvature extremization and spectral isolation have precedents in Marvizi–Melrose and Watanabe. See the accounts in [Hezari–Zelditch, §1.4](https://arxiv.org/pdf/1907.03882#page=4) and [Murai, Theorem A](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/1358-2.pdf). [Buhovsky and Kaloshin](https://arxiv.org/abs/1801.00952) give noncongruent smooth domains with the same entire sequence of Marvizi–Melrose invariants and certain common periodic lengths. Our finite tests apply to specially selected references. Their examples make clear why a general inference from these asymptotics would be invalid.
* [Kaloshin's 2021 announcement](https://www.imj-prg.fr/gestion/evenement/affEvenement/46) discusses lengths marked by period. [Ke Zhang's 2025 abstract](https://jingzhou2333.github.io/WorkshopDSMP2025/talk/) reports analytic conjugacy near a hyperbolic set and isometry with two symmetries. [De Simoi's abstract](https://dynamist.pages.ist.ac.at/2025/04/14/local-marked-spectral-determination-for-%E2%84%A4%E2%82%82-symmetric-planar-billiards-close-to-the-disk/) concerns a reflection-symmetric class. We use no announced theorem.
* [Koudjinan and Ramírez-Ros, (2) and Theorem 1(b)](https://arxiv.org/pdf/2503.07488) already give the multiplier $d_n$ and the resonant sum of the second support correction and the pair convolution, in their second-order caustic persistence condition. Our (9) reads the **squared modulus** of that sum from shape coefficients of the grazing series. No caustic persistence is required. [#14693](https://github.com/OpenRSI-Foundation/physics-commons/issues/14693) obtains the unshifted fourth-order pole and finite Fourier phase reconstruction with a **common degree bound**. [#16060](https://github.com/OpenRSI-Foundation/physics-commons/issues/16060) uses a stationary analytic tail and seven **nonmaximal** lengths at $1/2$ from the full marked set of PC-10301. [#14798](https://github.com/gitchw/physics-commons-contributions/tree/cf09d3da28a66ad98c51603cda12a1009f54fcc0/pc8849) for PC-8849 already gives some pairwise comparisons as well as path rigidity, including symmetric analytic references tested using short marks. [#14771](https://github.com/gitchw/physics-commons-contributions/tree/2c25511229df8eddb17b8e62f49e9e3f0319c01f/pc8848) gives asymmetric families at finite regularity for unmarked lengths. [#14692](https://github.com/gitchw/physics-commons-contributions/tree/1085bef61ee7073b59787fbb6c01437d72c81bcb/pc10299) selects tails using Dirichlet data.
* The proposed advances are the translated pole test for a free comparison tail, the positive extension (10) at every cutoff, the ranks for **differences** of resonant weights, and separation and selection of the remaining branches. Together they give arbitrarily large analytic asymmetric families, unrestricted smooth positive-curvature comparison, a sharp family measurement count in Theorem B and uniform square-root stability on the stated error scale. There is no claim of a full-dimensional open set in the space of smooth boundaries, an explicit smallness threshold, or a finite count of actual polygon periods.
