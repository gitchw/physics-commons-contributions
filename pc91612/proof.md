# Exterior zeros at prescribed lengths for the two-terminal square grid

## 1. Results and scope

Let $S_{m,n}$ have $m$ columns, $n$ rows and free grid boundaries. Each of two nonadjacent terminals sees every site of its own extreme column, left or right. Write $P_{m,n}$ for the chromatic polynomial and assume $m,n\ge2$. Throughout, logarithms of positive reals are natural.

**Theorem 1 (prescribed lengths).** On $U=\{q:|q|>512\}$ there is a nonzero analytic function $\Phi$, constructed below from finite connected sets, with

$$
\Phi(q)=q+1+O(q^{-1}),\qquad
\left|\frac{\Phi(q)}q-1\right|<0.14,\qquad
\left|\frac{q\Phi'(q)}{\Phi(q)}-1\right|<0.7.
\tag{1}
$$

Take *any* sequence of rectangles $(m_j,n_j)$ with $m_j\to\infty$, $n_j\ge2$. Let $d_j(q)$ denote distance to the nearest zero of $P_{m_j,n_j}$. For every $q\in U$,

$$
\begin{aligned}
\liminf_j d_j(q)=0
&\quad\Longleftrightarrow\quad
|\Phi(q)|\le\limsup_j n_j^{1/m_j},\\
d_j(q)\to0
&\quad\Longleftrightarrow\quad
|\Phi(q)|\le\liminf_j n_j^{1/m_j}.
\end{aligned}
\tag{2}
$$

Both include equality. In particular, any one sequence with $n_j^{1/m_j}\to\infty$ approximates **every** exterior target along the full sequence. Subexponential lengths have no accumulation point in $U$.

**Theorem 2 (finite rectangles).** Fix $q_0\in U$ and put

$$
b=\min\left\{\frac1{10},\frac12\log\frac{|q_0|}{512}\right\}.
$$

For every pair of integers satisfying

$$
m\ge\max\{2000,160/b\},\qquad
n\ge |\Phi(q_0)|^m\log|1-q_0|,
\tag{3}
$$

there is a **simple** zero $q$ with $|q-q_0|<100|q_0|/m$. In (3) one may replace $|\Phi(q_0)|$ by $1.14|q_0|$. Thus PC-91612 has an affirmative answer with $Q=512$. Given $\varepsilon,L>0$, it suffices to add $m>\max\{L,100|q_0|/\varepsilon\}$ and $n\ge L$ to (3). The bound on $Q$ is sufficient, with no optimality claim.

Section 6 gives the local zero law, including the angular parameter. Section 7 also obtains an asymptotic for the largest modulus $M_{m,n}$. If $R>1$ is defined by $R^m\log R=n$, then, uniformly as $R\to\infty$ for $m\ge2$,

$$
M_{m,n}=R+1-\frac{\pi^2 R}{2m^3\log^2 R}
+O\left(\frac1m+\frac1R+\frac{R}{m^4\log^3 R}\right).
\tag{4}
$$

In particular $M_{m,n}\sim R$. For fixed $m$ this gives $(mn/\log n)^{1/m}$ to leading order. We make no assertion from (4) when $R$ stays bounded.

### Relation to earlier work

[Salas and Sokal, arXiv:1002.3761v2](https://arxiv.org/pdf/1002.3761v2) obtained the fixed-width picture and posed the common-exterior question in Section 7.2. See also (5.29) for the first relative coefficient and Section 7.4 for the extremal question. Their Section 8 suggests polymers.

The [three OpenAIRE abstracts by Zixuan He](https://api.openaire.eu/search/publications?title=chromatic%20roots%20square%20strips&format=json) already announce common-exterior density and describe marking a spanning polymer and using cuts and a width pole. The records indexed under 10.5281/zenodo.24775689 and 10.5281/zenodo.24803604 include a relative asymptotic. The record 10.5281/zenodo.24872017 discusses sharper coefficient cutoffs. We credit those ideas and claims. Only the abstracts were available for comparison. We do not claim priority for qualitative density or the pole method and use no theorem from the unavailable texts.

Here the joins are **vertices in columns untouched by every other polymer**. This gives one scalar renewal with overlapping endpoints. We estimate its constants, retain an additive finite-height correction independent of $n$, and solve a finite-graph logarithmic equation even if $n$ is superexponential in $m$. The prescribed-sequence criterion, explicit dimensions, local statistics and extremal estimate go beyond the statements in the abstracts.

## 2. Pinning, marking and the row ends

Put $z=1/q$. With the terminal colors fixed to a specified equal or ordered distinct pair, divide the count on the grid by $q^{mn}$ and call the resulting polynomials $Z_1(z),Z_0(z)$, respectively. Polynomial continuation of the integer-color identity gives

$$
P_{m,n}(q)=q^{mn+1}\big[Z_1(z)+(q-1)Z_0(z)\big].
\tag{5}
$$

For a connected site set $A$ write $c(A)$ for the sum of $(-1)^{|F|}$ over connected spanning edge subsets of its induced grid graph, with $c=1$ for a singleton. Let $b(A)$ count the physical terminal columns it meets and $I(A)$ indicate that it meets both. For $0\le t\le1$ use a gas of mutually disjoint site sets with weights

$$
v_t(A)=
\begin{cases}
c(A)z^{|A|-1}(1-b(A)z+t I(A)z),& |A|\ge2,\\
-z,& |A|=1,\ b(A)=1.
\end{cases}
\tag{6}
$$

No other singletons occur. Write $Z_t$ for its sum over collections, including the empty collection. Indeed, inclusion-exclusion over **grid** edges forces a common color on each component. For $t=0,1$ the number of available colors is $q-b(A)+tI(A)$. Isolated sites at a boundary give $1-z$, expanded as an empty site or the singleton in (6). This proves the representation without imposing a grid edge between the two terminals.

Use logs vanishing at $z=0$ and set $D_{m,n}=\log Z_1-\log Z_0$. For a list of polymers let $u$ be the connected alternating edge sum on its overlap graph, with distinct indices for repeated sets. In particular $u$ vanishes on disconnected lists. Expanding the product of pairwise disjointness indicators as the sum over graphs on a labelled list and grouping by connected components gives the exponential of the connected sum with factor $1/k!$ for $k$ labels. Thus the connected sum is $\log Z_t$. Differentiating with respect to $t$ and integrating gives

$$
D_{m,n}=\int_0^1\sum_{S:I(S)=1} c(S)z^{|S|}
\sum_{j\ge0}\frac1{j!}\sum_{A_1,\ldots,A_j}
u(S,A_1,\ldots,A_j)\prod_i v_t(A_i)\,dt.
\tag{7}
$$

Here $S$ is the marked set. All sums are initially formal. Section 3 proves absolute convergence, validates the log branches and in particular proves $Z_0 Z_1\ne0$ in the region used below. Equation (5) then gives the exact finite zero test

$$
\exp D_{m,n}=1-q.
\tag{8}
$$

Pass to rows indexed by all integers and take one representative per vertical translation, placing the lowest site of $S$ in its first column at height zero. Normalize every summand of (7) by $(-1)^{m-1}z^{-m}$ and denote the resulting weight, including integration and the factorial, by $a$. Write $H_m=\sum a$. Its constant term is 1 from the single horizontal row. If $h$ is the difference of largest and smallest row of the union, this translate class fits in exactly $(n-h)_+$ ways. Consequently

$$
D_{m,n}=(-1)^{m-1}nz^m H_m(z)+\Delta_{m,n}(z),\qquad
\Delta_{m,n}=(-1)^m z^m\sum \min\{h,n\}\,a.
\tag{9}
$$

The least possible degree of the normalized term is

$$
k=|S|-m+\sum_i p(A_i),\qquad
p(A)=\max\{1,|A|-1\}.
\tag{10}
$$

In a nonzero term the union is connected. A tree on $S$ uses at least $m-1$ horizontal edges, so its vertical span is at most $|S|-m$. Adding the other sets in overlap order increases the span by at most $\sum_i p(A_i)$. Thus $h\le k$. The use of the span, including placements that do not fit at all, is important when $n$ is prescribed.

## 3. Absolute bounds with one marked set

All decimals in inequalities are exact rationals. Use

$$
r=1/64,\quad E=1.12,\quad B=1.08,\quad K=1.26,\quad y=rEB.
$$

We take absolute values coefficient by coefficient at $r$, so a nontrivial polymer has majorant $|c(A)|r^{|A|-1}(1+2r)$ and a singleton has majorant $r$. Denote these by $v^+(A)$. The inequalities used here are

$$
(1+y)^4<B,\quad
E\big[r+(1+2r)(B-1)\big]<2(E-1)/(E+1)\le\log E,\quad
4y<1,\quad \frac{EB}{\sqrt{1-4y}}<K.
\tag{11}
$$

**Rooted sums.** On any finite graph the absolute connected alternating sum is at most the number of spanning trees. To see this, order the edges and partition the connected subgraphs by the tree selected by the increasing greedy spanning-tree algorithm. For a given tree the optional edges are exactly those larger than every tree edge on their path. Summing over their subsets gives zero or a single sign. This works for both $c$ and $u$.

For grid trees through a fixed site, rooting there and allowing an independent branch in each of four directions overcounts the trees. With edge weight $rE$, truncation by depth yields the recursion $b_{l+1}=(1+rE b_l)^4$, starting at 1. Hence the total is bounded by $B$, including the trivial tree. In particular, for every site $v$,

$$
\sum_{A\ni v}v^+(A)E^{|A|}\le E[r+(1+2r)(B-1)]<\log E.
$$

The sum of all lists attached to a fixed root set $S$ in (7), with $|u|$, $v^+$ and $1/j!$, is at most $E^{|S|}$. Indeed, bound $|u|$ by overlap trees rooted at index zero. If all subtrees below a child $A$ have summed weight at most $E^{|A|}$, the next bound is

$$
\exp\left(\sum_{A:A\cap S\ne\varnothing}v^+(A)E^{|A|}\right)\le E^{|S|}.
$$

The exponential counts unordered children by distributing the labels and dividing by $j!$. Induct on depth from 0 and take the increasing limit. Rooting an ordinary connected sum at any of its members also proves convergence of the finite-volume log expansion, since the unrooted absolute sum is bounded by the rooted one. Its exponential agrees with $Z_t$ by the formal identity. This proves the assertions following (7) for $|z|<r$.

**Marked crossings.** In a strip of $l\ge1$ columns, the total absolute normalized weight of marked crossings modulo translation is at most $K^l$ at $r$. The same bound holds if an entrance site in the first column and an exit site in the last column are distinguished on the mark, with the entrance anchored at row zero. For $l=1$ these two sites may coincide. These choices can only increase the unrestricted sum. Boundary factors on other polymers may be omitted or inherited as in (6).

For the proof, put $d=l-1$. Each spanning tree of the mark has a unique path between the entrance and exit. Allow any walk of net horizontal displacement $d$, with no vertical restriction. A path with $d+j$ steps has $l+j$ sites before allowing repetitions. Forests off the path are overcounted by an independent factor $B$ at every path vertex, including both ends, using $rE$ for each new edge. With the list bound, the total for a prescribed path is at most $(EB)^l y^j$, since the mark has the factor $r^{|S|-l}$. The generating sum of these walks, with weight 1 for an east step, $y^2$ for west and $y$ for each vertical step, is

$$
[X^d]\frac1{1-X-2y-y^2/X}
=\frac1{\sqrt{1-4y}}
\left(\frac{2}{1+\sqrt{1-4y}}\right)^{2d}.
\tag{12}
$$

Here the coefficient is in the walk expansion, convergent on $|X|=y$ by $4y<1$. Factoring the quadratic denominator gives the formula. With $a=\sqrt{1-4y}$, $4/(1+a)^2\le1/a$. Thus (11) gives the asserted $K^l$. All bounds hold for the sums of absolute Taylor coefficients before cancellation between lists.

For $|z|\le1/512$ put $x_z=|z|/r\le1/8$. By (10), $h x_z^k\le x_z$ for $k\ge h\ge1$. We have obtained, for all $m,n$,

$$
|\Delta_{m,n}(z)|\le x_z(K|z|)^m.
\tag{13}
$$

## 4. A scalar renewal in the width

Call an internal column clean if it has exactly one site of $S$ and **no** $A_i$ meets the column. Cut there by duplicating that one marked vertex as an endpoint in each adjacent piece. Measure the length of a piece by its number $d\ge1$ of horizontal steps, so it has $d+1$ columns. A block has no internal clean column. Its endpoints are either physical boundaries or required clean joins. A physical endpoint has no cleanliness restriction.

For blocks, use the normalized weights in (7) with $m$ replaced by $d+1$, taking a spanning mark even when endpoints are joins. Only physical endpoints contribute to $b(A)$ and $I(A)$ in the **unmarked** weights, with $I=1$ requiring both original physical endpoints. Integrate over $t$ for the whole block with two physical ends. The other blocks have no dependence on $t$. Denote the sums, including $w^d$ and taking translation classes, by

| Series | Left end | Right end |
|---|---|---|
| $J$ | join | join |
| $L$ | physical | join |
| $T$ | join | physical |
| $V$ | physical | physical |

The following identity is exact.

$$
\sum_{m\ge2}H_m(z)w^{m-1}
= V(w,z)+\frac{L(w,z)T(w,z)}{1-J(w,z)}.
\tag{14}
$$

Indeed, the induced marked graphs on the two sides meet only in the duplicated vertex and have no edge across it. Connected spanning edge sets correspond to independent connected spanning edge sets on each side. The factors $c$ multiply, and so do the normalized signs and powers because both $|S|$ and the number of columns lose one on gluing. No unmarked set can cross a join. The overlap graph is also a union at a single vertex, the marked index. Its connected alternating sum therefore factors. Interleavings of labels cancel the change in factorials, and after the first block is placed there is exactly one relative vertical shift at each join. Gluing changes no internal cleanliness test. Cutting at all clean columns and gluing back are inverse operations, giving (14).

### Explicit coefficient estimates

Write $x=1/8$ and $W=1.15$. In an irreducible block of $d$ steps each of the $d-1$ internal columns contains an extra marked site or meets an unmarked set. A set $A$ meets at most $2p(A)$ columns. Thus the degree in (10) is at least $\lfloor d/2\rfloor$. For bounds at $r$, a clean endpoint can be stripped off along with its unique forced edge. It has no attached decoration. Its neighbor is then the distinguished entrance or exit of Section 3. With two clean ends and $d\ge2$ this leaves $d-1$ columns, including the one-column case where both attachments are distinguished. With one clean end it leaves $d$ columns, and with none $d+1$. The signs and powers for a removed leaf cancel in the normalization.

The straight undecorated row contributes exactly 1 to the unrestricted coefficient at each $d$ and has degree zero. Hence for positive degrees the three absolute budgets at $r$ are $K^{d-1}-1$, $K^d-1$, $K^{d+1}-1$ respectively, by removing that row **before** restricting to blocks. For $d=1$ with two joins there is only the row.

We use the signed linear terms for $J$. In a two-step block one extra marked site gives a vertical pair in the middle column, with two choices of attachment at each end. Each contributes $-z$. The straight mark with one unmarked vertical edge in the middle has two choices contributing $+z$ each. In a three-step block both internal columns must be touched. At order one only the unmarked horizontal edge on the row between those columns works, contributing $+z$. Thus

$$
J(w,z)=w+z(-2w^2+w^3)+O(z^2).
\tag{15}
$$

Define the positive majorant

$$
A(W,x)=(x/64)(2W^2+W^3)
+\sum_{d\ge2} W^d x^{\max(2,\lfloor d/2\rfloor)}(K^{d-1}-1)
$$

and for $j=0,1$ put

$$
F_j(W,x)=Wx(K^{2-j}-1)+
\sum_{d\ge2} W^d x^{\lfloor d/2\rfloor}(K^{d+1-j}-1).
$$

At $W=23/20$, $x=1/8$, the following inequalities hold on $|w|\le W$, $|z|\le1/512$.

| Quantity | Upper bound | Strict ceiling |
|---|---|---|
| $\lvert J-w\rvert$ | $A$ | $0.14$ |
| $\lvert J_w-1\rvert$ | $\partial_W A$ | $0.60$ |
| $\lvert zJ_z/w\rvert$ | $x\partial_x A/W$ | $0.28$ |
| $\max(\lvert L-w\rvert,\lvert T-w\rvert)$ | $F_1$ | $0.49$ |
| $\lvert V-w\rvert$ | $F_0$ | $0.76$ |

For the $z$ derivative, $k x^k$ decreases for $k\ge1$ at this value of $x$, so the minimum powers still suffice. Division by $w$ uses the removable value at zero. To verify the arithmetic split $d=2i+b$, $b\in\{0,1\}$, $i\ge1$. For either $c=K$ or $c=1$ the geometric ratio is $t=x(Wc)^2<1$. Use $\sum_{i\ge1}t^i=t/(1-t)$ and $\sum_{i\ge1} i t^i=t/(1-t)^2$, changing the $i=1$ power of $x$ to 2 for the nonlinear part of $A$. [check.py](check.py) evaluates these rational inequalities. The strict geometric bounds also give normal convergence on a neighborhood of the closed bidisk.

### The pole and the relative error

On $|w|=W$, $|1-w|\ge0.15$. By Rouché's theorem $1-J$ has precisely one simple zero $w_0(z)$ inside. It is analytic by uniqueness and the implicit function theorem, with $w_0(0)=1$, $|w_0-1|<0.14$. By (15), $w_0=1+z+O(z^2)$. Moreover

$$
\left|\frac{z w_0'}{w_0}\right|
=\left|\frac{zJ_z}{w_0 J_w}\right|<0.28/0.40=0.7.
$$

This proves (1) for $\Phi(q)=q w_0(1/q)$. Put

$$
C(z)=\frac{L(w_0,z)T(w_0,z)}{J_w(w_0,z)}.
$$

The side bounds divided by $W$ give $|L/w-1|,|T/w-1|<0.43$ throughout the disk by the coefficient bounds. Hence $C(0)=1$ and $0.14<|C|<7$ by $0.86<|w_0|<1.14$ and $0.4<|J_w|<1.6$. Subtract $C/(w_0-w)$ from (14). The difference is analytic through the pole and bounded on $|w|=W$ by

$$
W+0.76+\frac{(W+0.49)^2+7}{0.01}<1000.
$$

Taking the coefficient of $w^{m-1}$ proves

$$
H_m=C w_0^{-m}(1+e_m),\qquad
|e_m|\le 10^4(114/115)^m,\qquad e_m(0)=0.
\tag{16}
$$

In fact the pole coefficient is $[w^{m-1}]C/(w_0-w)=Cw_0^{-m}$, and the remaining absolute error is bounded by $1000W^{1-m}$. In particular $|e_m|<0.001$ for $m\ge2000$. Combining (9), (13) and (16) gives our finite-strip formula

$$
D_{m,n}=(-1)^{m-1}n\,G_m(1/q)\Phi(q)^{-m}+\Delta_{m,n},
\qquad G_m=C(1+e_m).
\tag{17}
$$

We will keep the relative error inside $G_m$ when solving (8). Dropping it inside the exponential could give unbounded errors for very long strips.

## 5. Finite zeros and the threshold, including equality

**Proof of Theorem 2.** Use $q=q_0 e^s$ for $|s|\le b$. These points lie in $U$. Take the analytic logarithms

$$
g(s)=\log\frac{\Phi(q)}{\Phi(q_0)},\quad g(0)=0,\qquad
\ell(s)=\log(1-q),\quad |\operatorname{Im}\ell(0)|\le\pi.
$$

By (1), $|g'(s)-1|<0.7$, so $|g(s)|\ge0.3|s|$ by integration on a segment. Also $|\ell'|=|q/(q-1)|<2$. Set $N=n|\Phi(q_0)|^{-m}$, $a=\log|1-q_0|$. Then $N\ge a>\log 511>6$. Choose the integer $k$ nearest to $(N-\operatorname{Im}\ell(0))/(2\pi)$. Thus the imaginary part of $\ell(0)+2\pi i k$ lies in $[N-\pi,N+\pi]$. With (13) and $2b\le0.2$ this yields

$$
N/4 < |Y(s)| < 3N,\qquad
Y(s)=\ell(s)+2\pi i k-\Delta_{m,n}(1/q).
$$

Indeed the displacement from $\ell(0)+2\pi i k$ is less than $0.21$, and the real part at the center before subtracting the error is $a\le N$.

The right side of

$$
e^{m g(s)}=\frac{(-1)^{m-1} n\,\Phi(q_0)^{-m}G_m(1/q)}{Y(s)}
\tag{18}
$$

is analytic and nonvanishing on this disk. By $0.14<|C|<7$ and (16), its modulus lies between $e^{-4}$ and $e^4$. Choose its analytic log $f$ with $|\operatorname{Im}f(0)|\le\pi$. Then $|f|<22$ on $|s|\le b/2$. For completeness, $v=f-f(0)$ satisfies $\operatorname{Re}v<8$, so $v/(16-v)$ maps the disk into the unit disk and vanishes at zero. Schwarz's lemma gives $|v|\le16$ on the half disk, and $|f(0)|<6$.

On $|s|=80/m\le b/2$ we have $|mg(s)|\ge24$. Since $g$ has exactly one zero, simple and at 0, in that disk, Rouché gives exactly one zero with multiplicity of $mg-f$ inside. Exponentiation gives (18), equivalently $D_{m,n}=\ell+2\pi i k$ by (17). All factors divided out are nonzero. Each exponential used to test equality has nonzero derivative at the equality, and $s\mapsto q$ is locally invertible. Thus (5) has a simple zero there. Finally $|e^s-1|\le |s|e^{|s|}<100/m$, proving the claim.

**Proof of Theorem 1.** If $\limsup n_j^{1/m_j}<|\Phi(q)|$, this strict gap persists uniformly in a small closed disk around $q$. Equations (13), (16), (17) give $D_{m_j,n_j}\to0$ uniformly there, impossible at roots since $\operatorname{Re}D=\log|1-q|>6$ at a root in $U$. This also proves the necessary liminf condition for convergence along the full sequence by taking a subsequence below the threshold.

If $\limsup n_j^{1/m_j}\ge|\Phi(q)|$, every neighborhood of $q$ contains $q'$ with $|\Phi(q')|<|\Phi(q)|$, for instance by moving slightly inward on the same ray by (1). At that fixed $q'$, along infinitely many indices the length base exceeds $|\Phi(q')|$ by a fixed positive amount. Those indices eventually meet (3), including its logarithmic factor. Hence every neighborhood of $q$ contains roots for infinitely many indices. With $\liminf n_j^{1/m_j}\ge|\Phi(q)|$, the argument works for all sufficiently large indices in each neighborhood. This proves both equivalences. The inward move avoids any extra hypothesis about polynomial factors at equality.

## 6. Angles and local statistics

The angle controlling the power in (17) is $\arg\Phi$. With $q=r_1 e^{i\theta}$ on any exterior circle, choose the continuous lift

$$
\psi(\theta)=\theta+\operatorname{Im}\log w_0(e^{-i\theta}/r_1).
$$

The log is single valued near 1. We have $\psi(\theta+2\pi)=\psi(\theta)+2\pi$ and
$\psi'=\operatorname{Re}(q\Phi'/\Phi)\in(0.3,1.7)$. For large $m$, the real part of the infinite-length splitting $D_{m,n}/n$ in the limit $n\to\infty$ vanishes exactly when

$$
m\psi(\theta)-\arg G_m(1/q)=\pi/2\pmod{\pi}.
\tag{19}
$$

Here $G_m$ is analytic and nonvanishing on the reciprocal disk by (16), so its argument has zero net change. Its angular derivative is bounded uniformly in large $m$ on a fixed circle by (16) and Cauchy's estimate on a larger reciprocal circle. The left side therefore increases strictly for large $m$ with net change $2\pi m$, giving $2m$ solutions and gaps $O(1/m)$. This is only the limiting angle statement. The finite test above includes the parity sign and the complex value of $\log(1-q)+2\pi i k$.

There is also a local description of the **actual** zeros at and above the threshold. Fix $q_0\in U$, let $m\to\infty$, and write $n=n(m)$ along the sequence under consideration. Use the local coordinate

$$
u=m\log(\Phi(q)/\Phi(q_0)),\qquad
\eta_m=(-1)^{m-1}n C(1/q_0)\Phi(q_0)^{-m}.
$$

The inverse $q_m(u)$ tending to $q_0$ exists on each fixed compact $u$-set for large $m$ by (1). There $q_m-q_0=O(1/m)$. Equations (13), (16), (17) imply locally uniformly

$$
D_{m,n}(1/q_m(u))=\eta_m e^{-u}(1+o(1))+o(1).
\tag{20}
$$

In this display $D_{m,n}$ is evaluated in the reciprocal variable.

* If $\eta_m\to\eta\in\mathbb C$, the zero sets in this coordinate converge locally with multiplicities to the solutions of
  $\eta e^{-u}=\log(1-q_0)+2\pi i k$, $k\in\mathbb Z$.
  Indeed the analytic functions $\exp D_{m,n}-(1-q_m)$ converge uniformly on compact sets, and the limit has only simple zeros for $\eta\ne0$ and no zeros for $\eta=0$. Apply Rouché on small circles and on zero-free compact complements.
* If $|\eta_m|\to\infty$ and $\eta_m/|\eta_m|\to e^{i\alpha}$, count zeros with multiplicity in the $u$ coordinate and divide their counting measure by $|\eta_m|$. Against compactly supported continuous test functions, the limit is supported on the horizontal lines
  $\operatorname{Im}u=\alpha+\pi/2+j\pi$, $j\in\mathbb Z$.
  On each line its density in $v=\operatorname{Re}u$ is $e^{-v}/(2\pi)$.

To prove the second assertion, fix any local log of $1-q$ at $q_0$. The analytic functions

$$
f_m(u)=\frac{D_{m,n}(1/q_m(u))-\log(1-q_m(u))}{|\eta_m|}
\longrightarrow f(u)=e^{i\alpha-u}
$$

converge with their first derivatives on compact sets. Zeros in question are preimages of the mesh $2\pi i\mathbb Z/|\eta_m|$. In a small disk about any point, $f'$ and eventually $f_m'$ differ from the nonzero center derivative of $f$ by less than half its magnitude. Segment integration gives injectivity. For test functions supported in a smaller disk, the inverse branches converge uniformly on compact subsets of the limiting image by Rouché. More explicitly, choose a compact neighborhood of the image of the support inside the image of the larger disk, containing all the images of the support for large $m$. The inverse test functions there, extended by zero outside, converge uniformly. The mesh sum is thus a Riemann sum for the pullback of $dt/(2\pi)$ on the imaginary axis $it$. A finite partition of unity on the test support gives the general case. Solving $\operatorname{Re}f=0$ and using $|dt/dv|=e^{-v}$ gives precisely the lines and densities stated. This argument divides by $|\eta_m|$ before taking the limit and does not assume $|\eta_m e_m|\to0$.

## 7. Largest modulus and the parity constraint

We prove (4). This part allows fixed or varying width. The constants in all $O$ terms below are absolute for $R$ sufficiently large. Write $p=\Phi(q)$ and $\lambda=\log R$. Near infinity the change of coordinate has an analytic inverse

$$
q=p-1+O(1/p).
$$

Since $e_m(0)=0$ and the bound (16) is uniform for all $m\ge2$, Schwarz's lemma on the reciprocal disk yields $G_m(1/q)=1+O(1/|q|)$ uniformly. The error in (13) is even smaller. Define the increasing comparison function, for $\tau\ge-\log 2$,

$$
F(\tau)=m\tau+\frac12\log\frac{(\lambda+\tau)^2+(\pi/m)^2}{\lambda^2}.
$$

Its derivative is between $m$ and $m+2/\lambda$ for large $R$. It has a unique zero there, since $F(-\log 2)<0<F(0)$. Using $F(0)$ and the mean value theorem gives

$$
\tau_*=-\frac{\pi^2}{2m^3\lambda^2}+O(1/(m^4\lambda^3)).
\tag{21}
$$

**Upper bound.** It suffices to consider roots in the inverse neighborhood with $|p|\ge R/2$, since all others have $|q|\le R/2+O(1)$. Put $\tau=\log(|p|/R)$ and $Y=D_{m,n}-\Delta_{m,n}$. By (8),

$$
Y=\lambda+\tau+O(1/R)+i\beta,\qquad
\beta=\arg(-p)+O(1/R)\pmod{2\pi},
$$

where the error in the real part is real and $\beta$ is the actual imaginary part, with no reduction. The congruence follows from $1-q=-p+O(1)$. By (17) the phase of $Y$ is $\pi-m\arg(-p)+O(1/R)$ modulo $2\pi$, because $(-1)^{m-1}p^{-m}=-(-p)^{-m}$. Since $|\arg Y|\le 2|\beta|/\lambda$ on the principal branch, distance to the odd multiples of $\pi$ gives

$$
\pi\le (m+2/\lambda)|\beta|+O(m/R),\qquad
|\beta|\ge \pi/m-O(1/(m^2\lambda)+1/R).
\tag{22}
$$

Taking moduli in (17) gives

$$
m\tau+\log(|Y|/\lambda)=\log|G_m|=O(1/R).
\tag{23}
$$

To bound $F(\tau)$ from above, replacing the real part of $Y$ by $\lambda+\tau$ costs $O(1/R)$ in its log modulus. Increasing $|\beta|$ to $\pi/m$ when smaller costs at most $O(1/(m^3\lambda^3)+1/R)$ by (22), since the derivative of log modulus in that range is at most $4\pi/(m\lambda^2)$. Decreasing it only helps. Thus $F(\tau)\le O(1/R+1/(m^3\lambda^3))$, which by the derivative bound yields

$$
\tau\le\tau_*+O(1/(mR)+1/(m^4\lambda^3)).
\tag{24}
$$

**Matching zero.** Put $p=R\exp(i(\pi-\pi/m)+u/m)$ for $|u|\le1/2$ and use the inverse $q=q(p)$. This choice gives $(-1)^{m-1}np^{-m}=\lambda e^{-u}$. Choose the continuous log

$$
\ell=\log(1-q)=\lambda-i\pi/m+u/m+O(1/R),
$$

using the log near 1 for $(1-q)/(-p)$. By (17) the equation $D_{m,n}=\ell$ becomes

$$
G_m e^{-u}-(\ell-\Delta_{m,n})/\lambda=0.
$$

Its left side is $e^{-u}-1+O(1/(m\lambda)+1/R)$ on the disk. Rouché gives one simple zero there for large $R$, and since $(e^{-u}-1)/u$ is bounded away from zero there, $u=O(1/(m\lambda)+1/R)$. This is a finite chromatic root by (8). For it $|\beta|=\pi/m+O(1/(m^2\lambda)+1/R)$ by the chosen log, so (23) gives $|F(\tau)|=O(1/R+1/(m^3\lambda^3))$ by the same log-modulus estimate, in both directions. Hence (24) holds with equality up to the stated error.

Now $|q|\le |p|+1+O(1/R)$ for the upper bound. At the constructed zero $\arg p=\pi+O(1/m)$, hence $|q|=|p|+1+O(1/m^2+1/R)$. Substituting (21) into $|p|=R e^\tau$ proves (4), since $R\tau_*^2=O(R/(m^4\lambda^3))$. The $\pi/m$ in this calculation comes from the *negative* leading splitting at negative $p$. An angle chosen from the equal-modulus condition alone would not give the extremal correction.

## 8. Finite checks and limits

The accompanying [Python check](check.py) uses exact rational comparisons and two independent finite counting procedures. To clarify the row-end test, the coefficient of $z$ after removing $(-1)^{m-1}z^m$ from $D_{m,n}$ is

$$
2n+n(m-1)+2m(n-1)-4(m-1)(n-1)
=n(5-m)+2m-4.
$$

The positive terms count boundary singletons, horizontal edges and incident vertical edges on a straight mark. A mark with one extra site has a single doubled column with adjacent sites. There are two choices at a doubled boundary and four at a doubled interior column for each vertical pair, giving the negative term. In a spanning tree there is room for only one vertical edge at this order, forcing adjacency. The constant coefficient is $n$. Taking a difference in $n$ for $n\ge2$ also recovers the infinite-height coefficient through relative order two by $h\le k$ in (10). The check compares that coefficient on a few widths to the formulas reported in [Salas and Sokal, (4.36) and Table 12](https://arxiv.org/pdf/1002.3761v2) and the [He cutoff abstract](https://api.openaire.eu/search/publications?title=chromatic-root%20density%20square%20strips&format=json), including the width-two deviation. These are consistency checks. The proof of the exterior theorems uses none of the empirical higher-order coefficients.

### Separate check of the joins

The check also reconstructs the interior series from an ordinary **unpinned** grid. Let $U_d$ count crossings of $d$ steps with two required clean endpoints, allowing arbitrary internal columns, and put $U_1=1$. Here the series $U_*=\sum_{d\ge1}U_dw^d$ obeys $U_*=J+JU_*$ by the first internal clean column. For $d\ge2$, remove the two clean leaves and set $l=d-1$. In the remaining $l$-column, $n$-row rectangle, form the ratio

$$
\frac{\sum_F (-1)^{|F|}z^{ln-c(F)}
   \sum_{A\in\mathcal C(F)} |A\cap B_L|\,|A\cap B_R|}
{\sum_F (-1)^{|F|}z^{ln-c(F)}}.
$$

Here $\mathcal C(F)$ lists all components, $c(F)$ is their number, and $B_L,B_R$ are the first and last columns. This expression marks one component and chooses the two attachment sites. For $l=1$ a singleton is allowed and the two sites can coincide. To see the connected expansion, multiply each component's weight by $1+t|A\cap B_L||A\cap B_R|$ and take the log derivative at zero. For singletons this inserts an extra singleton polymer with coefficient $t|A\cap B_L||A\cap B_R|$. This gives exactly the marked sum with unmarked bulk weights. Normalize the ratio by dividing by $(-z)^{l-1}$, then take its value at height 3 minus its value at height 2 as a formal series. The span bound makes this equal to $U_d$ through order two.

Enumeration for $2\le d\le5$ followed by the recursion recovers (15) and gives $[z^2 w^d]J=0,-3,-3,1$ in that order. Larger $d$ have minimum degree three. This yields $w_0=1+z+6z^2+O(z^3)$ as a check on the pole and its sign. Only the hand-derived linear terms are used in the main proof. The phase test additionally checks $\theta=\pi-\pi/m$ and the negative axis exactly in units of $\pi$ for widths 2 through 101.

All arguments concern the specified free grid. No extension to the bounded complementary region, or density at bounded aspect ratio, is asserted.
