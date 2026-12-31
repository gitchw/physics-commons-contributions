# A fixed collar suffices for local relaxation of triangular-lattice dimers

## Result and priority

Consider perfect matchings on the triangular torus of even area with periods $L_1,L_2$ in the coordinate directions and edges in directions $\pm(1,0),\pm(0,1),\pm(1,-1)$. Let $L=\min(L_1,L_2)$. For a vertex set $X$ let $H_X$ be the sum of the unit-rate lozenge-flip Laplacians supported in $X$, and let $H$ be the full sum. Write $Q^{+r}$ for the coordinate rectangle obtained by adjoining $r$ layers on each of the four sides of $Q$.

**Local theorem.** Take $r=65536$ and $L\ge 2^{23}$. Let $Q$ be a coordinate rectangle with both sides at least 32 vertices and longest side less than $L/4$.

1. In each fixed exterior of $Q$, all fillings other than exact frozen templates are connected to each other using lozenge flips in $Q^{+r}$. The path may borrow dimers from the collar and restores them at the end. This part has no shape condition.
2. If the longest side of $Q$ is at most three times its shortest side, then for an absolute finite $C$,

$$
I-P_Q^\star\ \le\ C H_{Q^{+r}} .
$$

Here $P_Q^\star$ averages together all non-template fillings at each exterior of $Q$ and leaves each exact template filling alone. The inequality holds **separately on every realizable exterior fiber of the padded rectangle**. It controls even non-template fillings having no internal flippable lozenge. The width of the collar and the constant do not depend on the size of $Q$ or of the torus.

**Consequence for [PC-91631](https://openrsi.foundation/openrsi-physics/commons/p/PC-091631/).** For all sufficiently large $L$, we obtain $H^2\ge (8C)^{-1}H$ without any restriction on the longer side. The entire zero space is retained. Section 5 specifies a sufficient short side in terms of $C$.

[Denis Titov, #16104](https://github.com/OpenRSI-Foundation/physics-commons/issues/16104) already states the arbitrary-aspect-ratio torus conclusion. The [fixed proof, §§2–4](https://github.com/DTitovAI/physics-commons-research/blob/649854423fc94fc7eefcefc51fa896d1958f079f/pc-91631/proof.md) uses a two-block estimate for active fillings, the defect-writing comparison and a terminal absorption for a sum over translates. We credit that earlier public solution. Our claim of additional content is the fixed-collar theorem and the resulting different proof. In particular the local theorem gives a translated bound of order $n^2$ with an absolute constant, for the larger non-template variance, by direct summation. The distinction between a sum and a single padded exterior fiber matters for applications with pinned dimers.

[X] denotes Yuanda Xu, [arXiv:2612.02204v4](https://arxiv.org/abs/2612.02204v4). We use the planar mixing theorem, local rigidity and combinatorial facts of that preprint as inputs. The proof combines a propagation argument with a version of Xu's averaged bisection that counts **padded** overlaps. It does not require the gap at bounded aspect ratio, branching defect transport, or the local variance recurrence of [X, §12]. All transitions in the final paths and all energy terms are four-edge flips.

## 1. Windows and the exact frozen event

Use the uniform measure on all perfect matchings, or equivalently counting measure in every quadratic-form inequality. A window is a coordinate rectangle in an injective planar lift. The unpadded rectangles have sides less than $L/4$, so even the padded ones embed with a margin under the stated size hypotheses. Fixing the exterior of $X$ fixes all dimers incident to vertices outside $X$, including those crossing its boundary. The remaining law is uniform on all compatible fillings. The vertices matched out of the rectangle form an admissible deletion set in [X, §3.1]. One can equally work within a fixed winding-parity sector, since two fillings differ by cycles contained in the contractible window. We never condition on a particular lozenge component.

Write $P_X$ for ordinary conditional averaging on these fibers. Let $D_X$ denote both the event and its diagonal indicator that the partner direction at **every** vertex of $X$, including boundary vertices, agrees with a single planar frozen template. These are the twelve patterns of [X, §11.1], periodic under $4\mathbb Z^2$. A template need not descend to the entire torus. Translations permute the family, so the event is independent of the lift.

On each fiber define $P_X^\star$ as the orthogonal projection onto the span of the constant vector and the coordinate vectors for the individual fillings in $D_X$. Write

$$
P_X^\star=D_X+C_X,\qquad R_X=I-P_X^\star .
$$

Here $C_X$ averages over the complement of $D_X$ on the fiber, extended by zero on $D_X$ (zero operator if the complement is empty). Thus $P_X\le P_X^\star$, and $P_Y^\star\le P_X^\star$ for $X\subset Y$. Indeed, on an $X$-fiber a constant on a $Y$-fiber stays constant, and a template atom for $Y$ restricts either to zero or to a template atom for $X$.

Let $h_p$ be the Laplacian for one lozenge $p$. On each active pair it has diagonal entries $1$ and off-diagonal entries $-1$, and it vanishes on inactive states. We have $H=\sum_p h_p$ since at the sizes in use the four changed edges identify a unique lozenge. We also have $h_p^2=2h_p$ and

$$
h_p P_X^\star=0\qquad(p\subset X).
$$

In fact, no lozenge in $X$ can flip on a template atom, and each flip preserves its exterior. We do not assume connectivity by flips within the unpadded window.

## 2. Propagation with a fixed collar

We use three facts from [X]. A reference move is a lozenge, a side-two triangle, or an eight-edge butterfly as in [X, §2.1]. We write $\sigma^b$ for the result of toggling an alternating cycle $b$ in $\sigma$.

* The reference graph on the fillings of a rectangle with fixed exterior is connected [X, Theorem 3.2]. The removed vertices are matched out across the boundary. A triangle toggle can be realized by lozenge flips within distance ten [X, Proposition 11.2].
* We use [X, Proposition 11.3, local version, and Appendix D.2, pp. 126–127] at just **one** budget $M=16384$. Its parameters are $R_B=1024$, $c_B=1/256$ and $C_B=2$. Suppose a butterfly $b$ is active and its two endpoints in configuration space cannot be joined by lozenge flips inside $Y=Q^{+r}$. In particular there is no such repair with at most $M$ touched vertices and their incident stars strictly inside $Y$. Provided $B_{2M}(b)\subset Y$, the endpoints on the stars of $B_{64}(b)$ are a template $F$ and its toggle $F^b$, in either order. This is the only rigidity implication needed.
* Each $5\times5$ square of a template contains an active butterfly [X, Table 4 in Appendix D.1, translated to its center]. This fact is also checked in the accompanying enumeration.

Here $B_s(b)$ is the Euclidean neighborhood of the cycle in the unit triangular embedding. A coordinate step has length one, the two axes meet at $60^\circ$, and a displacement of length $d$ has each coordinate at most $2d/\sqrt3$ in absolute value. A vertex of a butterfly is within four edge steps of every other vertex of that butterfly. Thus if one marked vertex $x$ of $b$ is in $Q$, the radius-$2M$ neighborhood and its incident stars fit strictly inside $Y$, since $4+4M/\sqrt3+2<r$. In particular this holds even for butterflies that protrude slightly from $Q$. All numerics used here satisfy the short-side hypotheses of [X].

### 2.1. A failed repair forces a template on the whole rectangle

Say two coverings are equivalent if joined by lozenge flips inside $Y$. Suppose $\sigma,\sigma^b$ are inequivalent for a butterfly inside $Q$. By rigidity choose the endpoint $\beta$ that agrees with $F$ on $B_{64}(b)$. Fix a marked vertex $x$ of $b$. We propagate the following two properties to translates of the marked cycle by vectors in $8\mathbb Z^2$ with marked vertex in $Q$.

* $\beta$ agrees with the **same** $F$ throughout the radius-64 neighborhood of the current cycle $a$.
* $\beta^a$ is inequivalent to $\beta$.

Suppose these hold at $a$ with mark $u$. Move the mark by $v\in\{(\pm8,0),(0,\pm8)\}$ to $u+v\in Q$ and write $a'=a+v$. The cycles are disjoint since their diameter is at most four and the translation has length eight. Both are active at $\beta$ by periodicity and the first property, since $a'$ lies within distance twelve of $u$. The three coverings

$$
\beta^a,\qquad \beta^{a,a'},\qquad \beta^{a'}
$$

are equivalent. Indeed, consecutive coverings differ by just one of the two butterfly toggles. If either pair were inequivalent, rigidity would force one endpoint to be a template on the radius-64 neighborhood of the toggled cycle. But all three coverings agree with $F$ on the full stars of the untouched square $u+\{16,17,18,19\}^2$, within distance at most $38+8$ of both marks. This square determines the template. Both cycles lie in both neighborhoods, and every one of the three coverings differs from $F$ on at least one of them. This excludes a template endpoint and proves equivalence.

Consequently $\beta^{a'}$ is inequivalent to $\beta$. Applying rigidity at $a'$ and using the same untouched square forces the template there to be $F$. Since $\beta$ already agrees with $F$ on $a'$, the template endpoint is $\beta$. This proves both properties at $a'$. The argument uses a fresh fixed-budget implication at each step. No bound on the total number of vertices touched by a long concatenation is assumed.

The marks in $(x+8\mathbb Z^2)\cap Q$ form a connected rectangular grid under the stated steps. Every vertex of $Q$ is within seven units in each coordinate of some mark, hence within fourteen edge steps. Thus $\beta$ agrees with $F$ on the full stars of all of $Q$. In particular, **every reference edge in the fiber of $Q$ whose endpoints are both non-template has a lozenge realization in $Y$**.

### 2.2. Bypassing template fillings

No two distinct template fillings are adjacent by a reference edge. Indeed a move touches at most eight vertices and an untouched period cell determines the template. More generally, $Q$ contains at least 36 disjoint $5\times5$ squares. After changing any nonempty set of at most sixteen stars of a template, agreement with another template is impossible by the same argument.

Take a reference path in the fiber of $Q$ between two non-template fillings. At any internal template $\tau$ the path has the form $\tau^a,\tau,\tau^b$ locally. Choose a third active butterfly $d$ of $\tau$ wholly inside a $5\times5$ square disjoint from the vertices of $a,b$. Such a square exists since together $a,b$ touch at most sixteen vertices. Replace this segment by

$$
\tau^a,\quad \tau^{a,d},\quad \tau^d,\quad \tau^{b,d},\quad \tau^b .
$$

The toggles involving $d$ commute with either of the other toggles, and no simultaneous toggle of $a,b$ is needed. Each displayed filling differs from $\tau$ on at most sixteen and at least one star. All are non-template. This eliminates every intervening template. Replace each remaining reference edge by its lozenge realization from §2.1 or the triangle repair. Every realization returns to the prescribed endpoint, including restoration of the collar. This proves part 1.

### 2.3. A finite initial comparison

Let $N$ be an integer to be fixed in §4. If the sides of $Q$ are between 32 and $N$, there are at most $S=6^{(N+2r)^2}$ fillings of $Y$ at each fixed exterior of $Y$, by recording partner directions. Let $J_Y$ average on each lozenge component in this fiber. Part 1 says that any function fixed by $J_Y$ is fixed by $P_Q^\star$. Therefore

$$
R_Q\le I-J_Y\le S^2 H_Y .
$$

For the second inequality, on a component of size $s$ write the sum of squared deviations as $1/(2s)$ times the sum of squared differences over ordered pairs. Bound each squared difference by $s$ times the total lozenge energy in that component along a simple path of length at most $s-1$. This costs at most $s^2$ times its energy. Singleton contributions vanish. The finite comparison is crude but independent of the surrounding volume.

## 3. A two-block estimate with frozen atoms

Let $Q=A\cup B$ be a rectangle split along a coordinate axis into two rectangles with an overlapping strip $S=A\cap B$. All four rectangles use the same lift. Assume $S$ contains a $4\times4$ square. Two frozen templates agreeing on it agree on every residue class modulo four. Consequently

$$
D_A D_B=D_Q. \tag{1}
$$

This identity uses full partner directions. Titov [#16104, §2](https://github.com/DTitovAI/physics-commons-research/blob/649854423fc94fc7eefcefc51fa896d1958f079f/pc-91631/proof.md) uses a related intersection identity for inactive fillings. We need the smaller exceptional set of exact template fillings.

Work on any fixed fillable exterior fiber of $Q$. Suppose the deviation of the ratio of joint to product probabilities of positive-probability atoms of the two exterior fields inside $Q$ is at most $\psi$. The fields in question record all dimers incident to $Q\setminus A$ and $Q\setminus B$, respectively. Then

$$
\|P_A P_B-P_Q\|\le\psi. \tag{2}
$$

Indeed, the integral kernel for conditional averaging from one field to the other, after subtracting the mean and using the two marginal probability measures, is that ratio minus one. Its Hilbert-Schmidt norm is at most $\psi$. These are precisely the fields in [X, Eq. (6)]. For example, if the two atom labels have laws $p_i,q_j$ and joint masses $r_{ij}$, the centered matrix in normalized indicator bases has entries $\sqrt{p_iq_j}(r_{ij}/(p_iq_j)-1)$.

Suppose $S$ contains $k$ disjoint $17\times17$ squares. Put $\delta=12\cdot 2^{-k}$, taking $k$ large enough that $\delta<1$. Uniformly conditional on the exterior of $S$, one has

$$
\Pr(D_S\mid S\text{ exterior})\le\delta .
$$

To see this, start with any compatible filling and keep fixed all dimers except those whose two endpoints belong to the same chosen square. In particular all dimers between squares are fixed. Each square has at least two completions by [X, Proposition 11.4]. Their choices combine freely, giving at least $2^k$ fillings of $S$, of which at most twelve are template fillings. Since $D_A,D_B,D_Q$ are each contained in $D_S$, the same bound holds for any of these three events given the exterior of any of $A,B,Q$, by conditioning first on the exterior of $S$.

Two operator estimates follow. First, on an $X$-fiber with template probability $p$, the unit constant vector has inner product $\sqrt{1-p}$ with the normalized indicator of the complement. The difference of the corresponding rank-one projections has norm $\sqrt p$. Second, the square of the norm of $D_A P_B g$ is the integral of $|P_B g|^2$ times the conditional probability of $D_A$ given the exterior of $B$. Hence

$$
\|C_X-P_X\|\le\sqrt\delta\quad(X=A,B,Q),
\qquad
\|D_A P_B\|,\ \|D_B P_A\|\le\sqrt\delta . \tag{3}
$$

In particular, it is only the averaging part $C_X$ that is approximated by $P_X$. Discarding $D_X$ in operator norm would lose control of functions concentrated on rare configurations.

Expand the product of the two augmented projections. The term $D_A D_B$ cancels the diagonal part of $P_Q^\star$ exactly by (1). Each mixed term has norm at most $2\sqrt\delta$ by (3) and taking adjoints. Replacing $C_A C_B$ by $P_A P_B$ costs at most $2\sqrt\delta$. Using (2) and (3) once more gives

$$
\|P_A^\star P_B^\star-P_Q^\star\|\le\psi+7\sqrt\delta=:\epsilon. \tag{4}
$$

By nesting, on the orthogonal complement of the range of $P_Q^\star$ the product has norm at most $\epsilon$. There, for $U=P_A^\star$ and $T=P_B^\star$,

$$
2|\langle Ug,Tg\rangle|\le 2\epsilon\|Ug\|\|Tg\|
\le\epsilon\langle g,(U+T)g\rangle .
$$

Therefore $(U+T)^2\le(1+\epsilon)(U+T)$ on this complement. Both $R_A$ and $R_B$ kill the range of $P_Q^\star$. This proves, on each fiber and hence globally,

$$
(1-\epsilon)R_Q\le R_A+R_B . \tag{5}
$$

## 4. Averaging splits with padded children

We now prove part 2. The following adapts the disjoint-overlap idea in [X, §7.2] to the enlarged supports. Let $m$ be the longer side, $b$ the other side, so $m/3\le b\le m$. Split along the longer side at every integer

$$
\lceil 2m/5\rceil\le j\le\lfloor 3m/5\rfloor,\qquad
w=\lceil\sqrt m\rceil .
$$

With columns numbered from zero take $A_j$ to have columns $0,\ldots,j+w-1$ and $B_j$ to have columns $j,\ldots,m-1$. Coordinate interchange is a lattice symmetry. For large $m$, both exclusive ends have length at least $m/3$, and each child's length on this axis is between $m/3$ and $2m/3$. Each child has aspect ratio at most three. The parent is 6-fat, the split is central in the sense of [X, §6.4], and $10\le w\le b$. Fixing the actual exterior gives an admissible boundary word even at later splits.

To make the constants precise, denote the constants in the ratio mixing conclusion of [X, Theorem 6.15] by $C_{\rm mix},p,\ell_0$, so the bound is $C_{\rm mix}m^p e^{-w/32}$ when this quantity is at most $1/3$. Choose an integer $N\ge\max\{(2r+4)^2,3\ell_0\}$ so large that for every integer $m\ge N$,

$$
C_{\rm mix}m^p e^{-\sqrt m/32}+
7\sqrt{12}\,2^{-\lfloor\sqrt m/17\rfloor\lfloor m/51\rfloor/2}
\le m^{-1/2}. \tag{6}
$$

Such an $N$ exists by exponential decay. Since the strip contains at least $\lfloor w/17\rfloor\lfloor b/17\rfloor$ disjoint planting squares, (4)–(6) give $(1-m^{-1/2})R_Q\le R_{A_j}+R_{B_j}$ at each split for $m>N$. All sides in the recursion stay at least 32. The finite comparison of §2.3 stops the recursion at $m\le N$.

The induction is for operators on the same torus. A child inequality proved on each of its padded exterior fibers can be summed there and restricted to any parent padded exterior fiber, since the padded child lies in the padded parent. In particular no filling outside that parent is changed.

Suppose $K$ bounds the two child comparison constants for all the split positions at one node. On averaging we obtain

$$
(1-m^{-1/2})R_Q\le K\,\operatorname{avg}_j
\big(H_{A_j^{+r}}+H_{B_j^{+r}}\big)
\le K(1+12m^{-1/2}) H_{Q^{+r}} . \tag{7}
$$

Indeed every counted lozenge is inside $Q^{+r}$. Fix one vertex of a lozenge at column $x$. If the lozenge is counted in both children then $j-r\le x\le j+w-1+r$. At most $w+2r\le2\sqrt m$ integers $j$ satisfy this, out of at least $m/6$ choices. This accounts also for lozenges in the borrowed boundary layers.

The cost at one node is at most $1+26/\sqrt m$ times the largest child constant. On any descent the longest side drops by a factor of at least $3/2$ within two splits. In fact if an unsplit side is still longer than $2m/3$ it is the next one split. Thus along a path the sum of $m^{-1/2}$ over internal nodes, counting backward in the two parity classes of depth, is at most

$$
\frac{2}{1-\sqrt{2/3}}N^{-1/2}<11 N^{-1/2}.
$$

Bounding the product by $\exp(286/\sqrt N)\le2$ proves the local inequality with

$$
C=2S^2=2\cdot6^{2(N+2r)^2}. \tag{8}
$$

The scale $N$ depends only on the planar mixing input. The formula is intentionally conservative and gives no numerical value for the mixing constants.

## 5. From the local theorem to the whole positive spectrum

Write $W_{z,n}=z+\{0,\ldots,n-1\}^2$ and $E=\langle f,Hf\rangle$. For $32\le n<L/4$, summing the local theorem and counting translates containing any one fixed lozenge gives

$$
V_n:=\sum_z\|R_{W_{z,n}}f\|^2\le F(n)E,\qquad F(n)=C(n+2r)^2 .
$$

This improves on a bound with a growing subpolynomial factor. Also, the variance projection $D_W$ in [#16104, Eq. (10)](https://github.com/DTitovAI/physics-commons-research/blob/649854423fc94fc7eefcefc51fa896d1958f079f/pc-91631/proof.md) (different notation there) is dominated by our $R_W$, since every template filling is inactive. On a fixed fiber the sum of squared deviations on just the active set is bounded by that on all non-template fillings, by minimizing over the centering constant.

Here a sharp localization error is unnecessary. We give a discrete argument so that no assumption on the number of components enters.

Choose as anchor $a(p)$ one endpoint of the edge shared by the two elementary triangles of $p$. Each vertex of $p$ differs from its anchor by at most one in each coordinate in the local lift. Put $q=n-2$ and

$$
H_z=\sum_{p\,\mid\,a(p)\in z+\{1,\ldots,q\}^2}h_p .
$$

Each included lozenge lies in $W_{z,n}$, and each anchor is counted $q^2$ times. Hence $\sum_zH_z=q^2H$ and $H_zP_{W_{z,n}}^\star=0$.

We claim

$$
\sum_z H_z^2\le q^2 H^2+384 q H. \tag{9}
$$

For an unordered pair of distinct lozenges $p,s$, write $b_{ps}$ for the number of anchor windows containing both. In $\sum_zH_z^2-q^2H^2$ the diagonal terms cancel and the pair contributes

$$
-(q^2-b_{ps})(h_ph_s+h_sh_p).
$$

Disjoint lozenges give a nonpositive contribution, since their positive operators commute. For intersecting lozenges the anchor coordinate differences in a common lift are at most two, so $b_{ps}\ge(q-2)^2$ and $q^2-b_{ps}\le4q$. The square of $h_p+h_s$ is positive, whence the anticommutator is bounded below by $-2(h_p+h_s)$. A vertex belongs to at most twelve lozenges (choose two of the three side axes and a sign on each). Thus any lozenge meets at most $48$ others, a deliberately loose bound. This gives (9) with $4\cdot2\cdot48=384$.

By Cauchy-Schwarz, the translated bound above and (9),

$$
q^4 E^2
=\left|\sum_z\langle R_{W_{z,n}} f,H_z f\rangle\right|^2
\le V_n\sum_z\|H_z f\|^2
\le F(n) E \big(q^2\|Hf\|^2+384q E\big).
$$

If $E>0$, divide to get

$$
\|Hf\|^2\ge\left(\frac{q^2}{F(n)}-\frac{384}{q}\right)E .
$$

For $E=0$ the inequality is automatic. Choose the integer $q=\lceil\max\{2r+2,3072C\}\rceil$, $n=q+2$ and $L_0=\max\{2^{23},4n+1\}$. Then $F(n)\le4Cq^2$ and $384/q\le1/(8C)$. We conclude

$$
H^2\ge \frac{1}{8C}\,H \qquad(L\ge L_0).
$$

By the spectral theorem every strictly positive eigenvalue is at least $1/(8C)$, independently of the number of components and of both periods. This is the normalization of the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15881), counting each unordered pair once. The additional result over the prior torus solution is the local inequality with fixed boundary padding. We make no comparison of numerical gap constants and no claim about detuning from the RK point.
