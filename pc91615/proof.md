# Five spin settings at the compatibility threshold

## 1. Results and priority

For a $3\times5$ matrix $U$ of unit columns let $\tau(U)$ be the greatest $t$ in PC-91615. Let $\gamma=\min_U\tau(U)$. We use two counts at a feasible $t$.

* $d(U,t)$ counts the fewest nonzero effects $G_s$ in the question, with a definite five-sign label on each.
* $b(U,t)$ counts the fewest nonzero effects of a physical parent POVM, allowing each outcome to have a probability distribution on the sign labels. Thus $b\le d$. Given five separate binary response distributions one can take their product conditionally on the parent outcome. Conversely splitting an effect in the prescribed proportions produces exactly the $G_s$ in the question.

The minimum is taken separately for each tuple. There is no requirement that one apparatus work for all tuples. For background on the distinction see [Skrzypczyk et al.](https://arxiv.org/abs/1908.10085).

**Prior result.** [Maley, Theorem 1.1 and Section 5](https://doi.org/10.5281/zenodo.25576216) already determines $\gamma$ and all minimizing lines, and gives a 16-effect parent. We use that theorem. The equivalent signed-sum problem is from [Nechita and Laurent, Proposition 2.3 and Section 6](https://arxiv.org/abs/2612.36545). The exact value and orbit below are credited to Maley throughout.

**Theorem A (parent size at the universal threshold).**
$$
\max_U b(U,\gamma)=13,\qquad
b(U_*,\gamma)=d(U_*,\gamma)=12
$$
for each minimizing tuple $U_*$. In fact the upper bound 13 holds up to each tuple's own threshold. For every $0<h\le 10^{-6}$, a specified perturbation $U(h)$ satisfies
$$
b(U(h),\gamma-h^2/100)\ge13 .
$$
In particular the bound 13 holds sharply on a nonempty interval of visibilities ending at $\gamma$. The same perturbed tuples satisfy $d(U(h),\gamma)=13$ for all sufficiently small positive $h$.

**Theorem B (sign labels).** At the individual critical visibilities,
$$
\max_U d(U,\tau(U))=15 .
$$
At the common visibility this gives $13\le\max_U d(U,\gamma)\le15$. We do not identify that last maximum. Splitting outcomes matters to these counts.

**Theorem C (stability and all nearby optimal parents).** In a neighborhood of the minimizing orbit, $\tau$ is real analytic. At each point of the minimizing orbit, the kernel of its Hessian on the product of unit spheres consists exactly of the three infinitesimal common rotations. Section 6 gives seven certified eigenvalue intervals and the sharp asymptotic constants for distance to the orbit. In a labeled neighborhood of each minimizing tuple, eight antipodal masses at the individual threshold give local analytic coordinates modulo rotations, subject to their sum being one. Section 4 describes the entire family of critical parents there. Within this neighborhood the minimum count is 12 on the union of three explicitly specified hypersurfaces and 13 elsewhere, even allowing randomization.

**Theorem D (unequal-length vector stability).** For the original signed-sum problem the sharp asymptotic lower coefficient of the objective deficit divided by squared Frobenius distance to the maximizing orbit is between $0.241555$ and $0.2415555$. Section 6.1 identifies it as a restricted eigenvalue divided by two.

No restriction on the lengths of the five optimization vectors or on the measurement directions is used in the global bounds. The construction for the lower bound selects directions within this unrestricted problem.

## 2. Duality and universal upper bounds

Write $\langle U,X\rangle=\operatorname{tr}(U^\top X)$ and $M(X)=\max_s\|Xs\|$ over all 32 signs. Write an effect as $\alpha I+w\cdot\sigma$, so $\|w\|\le\alpha$. Then
$$
1/\tau(U)=\max_{M(X)\le1}\langle U,X\rangle .
$$
Indeed the attainable matrices of signed Bloch moments are the image of $\sum_s\|w_s\|\le1$ under $w\mapsto\sum_s w_s s^\top$. Antisymmetrization preserves the image and makes the vector sum zero. Set $\alpha_s=\|w_s\|$ after antisymmetrization and spread any remaining mass uniformly. The image is a full-dimensional symmetric convex body with support function $M$, which proves the formula. The maximum exists since sign averaging bounds $\|X\|_F$ by $M(X)$. Testing a single column shows that the reciprocal is at least one.

At the critical visibility, for any maximizing $X$,
$$
1=\sum_s (Xs)\cdot w_s\le\sum_s\alpha_s=1 .
$$
Every positive effect therefore has $\|Xs\|=1$ and $w_s=\alpha_s Xs$. Call an antipodal pair with this norm a contact. On the $m$ nonzero columns of $X$, flipping sign $i$ gives
$$
s_i x_i\cdot Xs\ge\|x_i\|^2>0 .
$$
Consequently distinct oriented contact labels restricted to these columns have distinct Bloch vectors. A randomized parent must refine into the same rank-one rays, since a positive summand of a rank-one effect has range in its range. It can combine only labels agreeing on the $m$ columns. In particular $b=d$ at the individual threshold whenever $m=5$.

### A contact bound for arbitrary full-support duals

If $m=5$, there are at most eight contact pairs. We give details because the dual here maximizes a linear functional for a **given** $U$. It need not maximize the sum of column lengths.

Use the triangle and pentagon description of the five-point cut polytope from Nechita and Laurent, Section 6. Equivalently, the nonnegative deficit $1-\|Xs\|^2$ is a nonnegative combination of
$$
Q_n(s)=(n^\top s)^2-1,\qquad n_i\in\{0,\pm1\},\quad |\operatorname{supp} n|\in\{3,5\}.
$$
An independent finite check of precisely this fact is in Section 7. The following argument adapts the coherence test of Maley, Section 5.2, without any optimality or tangent assumption.

Suppose at least nine pairs are contacts. The union of the positive sets of the terms with nonzero coefficients has size at most seven among the 16 pairs. A pentagon excludes the six pairs within one flip of its label. Distinct such balls meet in two pairs, by considering distances one and two modulo negation. A triangle excludes the four pairs agreeing with its three entries up to common reversal. If it disagrees with the pentagon on those entries up to reversal, their positive sets meet in only one pair. Thus if a pentagon occurs, all terms can be oriented to agree wherever they overlap.

For triangles alone, any two must agree up to reversal on their overlap, since otherwise their four-element sets are disjoint. Every two supports intersect. If simultaneous agreement fails, some triple has inconsistent relative signs (orient all terms against the first). Such a triple has empty triple intersection of supports, since a common position would orient all three consistently. Its pairwise overlap sizes sum to at least four by inclusion-exclusion and at most four since no position is counted three times and the total size is nine. They are $2,1,1$. The corresponding pairwise intersections of positive sets have sizes $2,1,1$, so their union contains at least eight pairs. This is impossible.

After coordinate flips and whole-normal reversals the normals can therefore all be made nonnegative. Comparing off-diagonal coefficients gives
$$
X^\top X=D_0-B_0B_0^\top,\qquad
(B_0)_{\cdot j}=\sqrt{\alpha_j}\,n_j ,
$$
where $\alpha_j>0$ are the coefficients and $D_0$ is positive diagonal because every column of $X$ is nonzero. An empty combination is impossible by rank. Otherwise $B_0^\top D_0^{-1}B_0$ has strictly positive entries by pairwise intersection. Its largest eigenvalue is simple by Perron–Frobenius. Yet positivity and nullity at least two of the Gram matrix force all its eigenvalues to be at most one and at least two to equal one, by taking singular values of $D_0^{-1/2}B_0$. This proves the bound.

### Sparsifying the parent

Let $k$ count contact pairs on the retained $m$ columns. For $m=4$, $k\le6$. Indeed the sum of the deficits times the product of the four signs is zero by orthogonality of sign characters. A single positive deficit pair is impossible and no positive deficit would force four orthogonal nonzero vectors. For $m\le3$, $k\le2^{m-1}$.

For $m<5$ merge all positive effects having a common oriented retained label and use their conditional label proportions for post-processing. This gives at most $2k\le12$ physical outcomes. For $m=5$, fix the total scalar mass of each pair and vary the two parts subject to zero scalar signed moments. This preserves all Bloch moments, since both signs in a pair contribute the same matrix per unit mass. The total Bloch vector vanishes automatically by multiplication of the scalar moment equation by $X$. There are at most $k+5\le13$ equations. A feasible nonnegative solution with at most that many positive variables exists by taking a vertex, or eliminating a linear dependence on the positive support. This proves the physical upper bound. Lowering visibility preserves the counts by multiplying each Bloch vector by a common factor in $[0,1]$.

For the sign count, keep all labels and fix the retained pair masses. Impose the five scalar moment equations and the $3(5-m)$ vector coordinates for the discarded settings. Again all other equations follow. For $m=5,4,3$ this costs at most $13,14,15$ positive labels respectively. A spanning tuple $U$ must have $m\ge3$ since its columns are in the range of $X$ by equality above. Arbitrary tuples follow by approximating by spanning ones. Continuity of $\tau$ follows from the support formula, and the set of parents with at most 15 positive labels is compact, being a finite union of closed subsets of the compact POVM set.

## 3. Why fifteen sign labels can be necessary

Take four representatives $s_j=(1,\pm1,\pm1)^\top$ for three settings. Choose positive masses $p_j$ near $(5,1,1,1)/8$ in this order, starting with $(1,1,1)^\top$, with sum one and linearly independent over the rationals. Such choices are dense since no nontrivial homogeneous rational relation holds on the simplex.

Put $C=\sum_j p_j s_js_j^\top$. For $\{i,k,l\}=\{1,2,3\}$ put $q_i=1-C_{kl}^2$ and choose
$$
a_i\ \text{proportional to}\ q_i(q_k+q_l-q_i),\qquad \sum_i a_i=1 .
$$
These numbers are positive near the indicated point. Set $T=\operatorname{diag}(\sqrt{a_i})$. The three columns of $TC$ have a common norm $t$, since their squared deficits from one are $a_k q_l+a_l q_k$, independent of $i$ by substitution. Use these columns divided by $t$ as the first three axes. They are independent. The parent with masses $p_j/2$ on each of the rays $\pm Ts_j$ realizes these three at $t$, and the dual $X=(T,0,0)$ certifies optimality whenever the other two are realized there, since $\langle T,TC\rangle=1$.

An open patch of unit vectors $u$ satisfies
$$
tu\in\left\{\sum_j p_j r_j Ts_j\mid |r_j|<1\right\}.
$$
At the indicated center $t=1/\sqrt2$, $T=I/\sqrt3$, and taking $r=(1,1,1,-1)$ gives $(3/4)(1,1,1)^\top/\sqrt3$ if the last representative is $(1,-1,-1)^\top$. Scaling down to $t$ makes all inequalities strict. Surjectivity of the three-row map gives openness and persistence for nearby $p$. Pick axes four and five independently in this patch. For each use response means $\pm r_j$ on the two rays. This proves feasibility at $t$.

Here is a dimension argument requiring all 15 labels for some choices in the patch. Every critical parent uses the rays above, by equality. The four pair totals must be $p_j$ since $T$ is invertible and the four functions $1,s_1s_2,s_1s_3,s_2s_3$ on the representatives are independent. On any given support with at most 14 labels, the linear equations for its masses have 15 rows:

1. four pair totals,
2. five zero scalar signed moments,
3. six coordinates of the last two signed Bloch moments.

If this support works on an open subset of the product of patches, differences of the right sides span the full last six coordinates (no open patch of a sphere lies in an affine plane). A nonzero left relation must exist and hence has zero coefficients there. The first nine rows are integer, so a nonzero relation on those rows can be taken rational. Its first four coefficients vanish by rational independence of $p$. The remaining relation says $\sum_i b_i s_i=0$ on every supported five-sign label, for fixed $b\ne0$. Multiplying by the effects and summing forces $\sum_i b_i u_i=0$ throughout the open set. Varying the last two axes and using independence of the first three contradicts this. The feasible set of each support is relatively closed by compactness. Finitely many closed sets of empty interior cannot cover the patch. This proves Theorem B.

## 4. The minimizing tuple and the complete parent family

We restate the data from Maley, Theorem 1.1 and Sections 5.1–5.5, to specify the point and our normalization. Take the unique root $z\in(0,1/2)$ of
$$
P(z)=4(1-2z)(1+2z^2)^3(1-z^2)^2-(1-2z^2).
$$
For instance $32(1+h)^{11}P(h/(2+2h))$ has ascending coefficients
$$
96,928,4144,11248,20488,26032,23172,14064,5406,1084,35,-16 .
$$
There is one sign change and $0.459<z<0.460$. Put
$$
u=\sqrt{1-z^2},\quad v=\frac1{2u(1+2z^2)},\quad
c=zu,\quad d=z^2,\quad e=1-2z^2,\quad f=\frac{c}{1-2v^2},
\qquad a=f-c,\quad b=\sqrt{f^2-c^2}.
$$
Define
$$
X_0=\begin{pmatrix}a&a&c&c&0\\ b&-b&0&0&0\\0&0&d&-d&e\end{pmatrix},
\quad M=\sqrt{4f^2+e^2},\quad L=4vf+2z+e,\quad X=X_0/M .
$$
The column lengths of $X$ are $\ell=(2vf,2vf,z,z,e)/M$. Let $V$ be its column normalization. Then Maley gives $\gamma=M/L$, $R=1/\gamma=L/M$, and precisely the orbit of $V$ under orthogonal maps, signs and permutations as the minimizing tuples. In particular
$$
0.54216597086942458092<\gamma<0.54216597086942458093 .
$$
For all signs one has by expansion
$$
M^2-\|X_0s\|^2=ac(Q_{(-1,-1,0,1,0)}+Q_{(-1,-1,1,0,0)})(s)
+deQ_{(0,0,1,-1,-1)}(s).
$$
Write $S$ for the $5\times8$ matrix with contact representatives in this order:

~~~text
j    1      2      3      4      5      6      7      8
s_j  +++++  ++++-  +-+++  +-++-  +-+-+  +--+-  +---+  +----
~~~

Let $y=M^2/L$ and set
$$
l=\frac{yv}{4f},\qquad m=\frac{y(u-v)}{8c},\qquad n=\frac{yz}{2},
\quad p=(l,l,m,m,n,n,m,m)^\top,\quad C=S\operatorname{diag}(p)S^\top .
$$
Here $l,m,n$ are scalar masses, unrelated to the earlier support count. The parent identity of Maley is $XC=\gamma V$. To check it, put $(P_1,P_2,P_3)=(2l,4m,2n)$. The entries of $X_0 C=yV$ reduce to
$$
2fP_1=yv,\quad 2b(P_2+P_3)=yb/(2vf),\quad
2fP_1+2cP_2=yu,\quad P_3=yz,\quad e(P_1+P_2)+P_3=y .
$$
The second follows from $2vu(1+2z^2)=1$ and $c/f=1-2v^2$. The last reduces to $1-2z=2ev^3/u$ by substitution, equivalent to $P(z)=0$. Pairing with $X$ gives $\sum_j p_j=1$.

Use row-major vectorization, writing matrices and their vectors interchangeably in inner products. Define the eight-row matrix $A$ by
$$
(AY)_j=(Xs_j)\cdot(Ys_j).
$$
The exact enclosures in Section 7 give
$$
AA^\top>I/4,\quad SS^\top>I,\quad
.119<l<.120,\quad .108<m<.109,\quad .164<n<.165 .
$$
The other signed sums have norm less than $.81$, and distinct oriented contacts have inner product less than $.76$.

At $V$ all parents in the problem have exactly the form
$$
G_{\pm s_j}=\frac{p_j\pm r_j}{2}(I\pm Xs_j\cdot\sigma),\qquad Sr=0,\qquad |r_j|\le p_j ,
$$
with the remaining effects zero. Indeed equality in Section 2 forces the rays. The vector moments fix the totals uniquely since $A^\top p=\gamma V$ and $A$ has full row rank. The scalar moments impose precisely $Sr=0$. The converse follows by summation. This argument also applies whenever the same contact list, strict slack on the rest, positive pair totals and full row rank persist, with $X,p$ replaced by their continued values in Section 6.

### Counting effects in this family

The sign kernel has the following equations, obtained by adding and subtracting its rows:
$$
r_2=-r_1,\quad r_6=r_5,\quad
r_1=r_4-r_7=r_8-r_3,\quad
r_5=-r_3-r_4=-r_7-r_8 .
$$
Call $j$ single when $|r_j|=p_j$. The number of positive labels is 16 minus the number of singles. Near the displayed $p$ there are at most four singles. Four can occur exactly when at least one equation holds:
$$
k_1p=p_1-p_2=0,\qquad
k_2p=p_5-p_6=0,\qquad
k_3p=p_3-p_4+p_7-p_8=0 .
$$
Here $k_i$ denote row vectors. We give the details also needed for the quantitative argument.

Call indices $1,2$ the first pair, $5,6$ the second pair, and $3,4,7,8$ the middle indices. A single in both outer pairs is impossible because
$|r_1|+|r_5|\le 2\max_{\rm middle}|r_j|$
by the formulas for $r_1\pm r_5$. Three middle singles force both outer pairs to be nonsingle. Indeed among any three middle indices there is a difference giving $r_1$ and a sum giving $-r_5$. With both inputs single, the absolute result is near zero or $2m$, separated from $l,n$. Thus four singles either include both members of one outer pair, giving the first or second equation, or include all middle indices. In the last case $r_3,r_4$ have opposite signs, as do $r_7,r_8$, while $r_4,r_7$ have the same sign, by the bounds on the outer entries. The third equation follows from $r_3+r_4=r_7+r_8$.

Conversely the following assignments extend by the kernel equations under the indicated ties. All unassigned bounds are strict at the base point, hence persist locally.

| Tie | Assigned entries |
|---|---|
| $k_1p=0$ | $r_1=p_1,\ r_3=-p_3,\ r_4=p_4$ |
| $k_2p=0$ | $r_5=-p_5,\ r_3=p_3,\ r_7=p_7$ |
| $k_3p=0$ | $(r_3,r_4,r_7,r_8)=(p_3,-p_4,-p_7,p_8)$ |

All three ties hold at $V$, giving minimum 12. Without a tie, Section 2 supplies 13 and the count rules out fewer.

## 5. A finite obstruction even with random post-processing

It is important to test at the common visibility. An obstruction only at a perturbed tuple's own boundary would not suffice. Let $D$ have columns $e_3,0,0,0,-e_2$ with standard coordinate vectors $e_i$, and let $U(h)$ be the column normalization of $V+hD$. We prove infeasibility for 12 physical outcomes at
$$
0<h\le10^{-6},\qquad t_h=\gamma-h^2/100 .
$$

### The three test matrices

Define the positive definite operator $B$ on $3\times5$ matrices and two matrices $Z,W$ by
$$
BY=R YC,\quad Z=B^{-1}A^\top(AB^{-1}A^\top)^{-1},\quad
W=B^{-1}-ZAB^{-1}.
$$
Positivity follows from $p>0$ and row rank of $S$. We have $AZ=I$, $AW=0$, $W=W^\top$. For each of the three columns
$$
w=k_1^\top,\quad k_2^\top,\quad -2k_3^\top/3
$$
take $Y=WD+Zw$, so $AY=w$. Set
$$
g_j=\big(\|Ys_j\|^2-w_j^2\big)/2,\qquad
\Delta=\langle D,Y\rangle-(\ell_1+\ell_5)/2-R\sum_j p_j g_j .
$$
For each test $\|Y\|_F<2$ and $0\le g_j\le10$. Section 7 certifies, in order,
$$
.388<\Delta_1<.389,\qquad .116<\Delta_2<.117,\qquad .187<\Delta_3<.188 .
$$
Also $\langle V,Y\rangle=R p^\top w=0$ and $\langle D,X\rangle=0$.

### A parent with twelve outcomes would force a near tie

Suppose such a parent exists. Write its effects as $\beta_a(I+v_a\cdot\sigma)$ with $\sum_a\beta_a=1$, $\|v_a\|\le1$, and distribute each weight over labels by its response probabilities, obtaining weights $\mu_{as}$. The nonnegative deficit is
$$
\delta=\sum_{a,s}\mu_{as}(1-v_a\cdot Xs)
=1-t_h\langle U(h),X\rangle\le h^2 .
$$
Indeed $\langle U(h),X\rangle=R-(\ell_1+\ell_5)(1-1/\sqrt{1+h^2})$ and $1-1/\sqrt{1+h^2}\le h^2/2$. The total weight outside contacts is at most $6h^2$. For each $a$ at most one sign satisfies $v_a\cdot Xs>.95$, since two oriented contacts have average of norm at most $\sqrt{.88}<.95$. Consequently all but $20h^2$ of the weight falls on a set of at most 12 oriented contacts.

Let $q_j$ and $r_j$ be the sum and difference of the actual weights at $\pm s_j$, aggregating all $a$. The scalar equations give $\|Sr\|\le6\sqrt5\,h^2$. Projecting onto the kernel gives $r'$ with $\|r'-r\|\le14h^2$ since $SS^\top>I$. The vector equations give
$$
\|A^\top q-t_h U(h)\|_F\le \sqrt5(\sqrt{2\delta}+6h^2).
$$
For this inequality use $\|v_a-Xs\|^2\le2(1-v_a\cdot Xs)$ on contacts, Cauchy–Schwarz with weights $\mu_{as}$ and the triangle inequality on the remainder. Since $\|t_h U(h)-\gamma V\|_F\le2h$ and $AA^\top>I/4$, we get
$$
\|q-p\|\le12h.
$$
Thus all eight pairs occur in the selected set of at most 12 labels. At least four indices have only one selected orientation, hence $||r'_j|-q_j|\le54h^2$ on them. On all indices $|r'_j|\le q_j+14h^2$.

For clarity, the counting argument of Section 4 applies with ample slack. Selected single magnitudes in the three groups lie respectively in $(.118,.121)$, $(.163,.166)$ and $(.107,.110)$ for first, second and middle, with the upper bounds valid for all entries. Both outer groups cannot be single since $.118+.163>2(.110)$. Three middle singles preclude outer singles since each relevant sum or difference has absolute value below $.003$ or above $.214$. With four middle singles the same signs as in Section 4 are forced. Substituting the four approximate equalities in the exact kernel identities for $r'$ proves that for at least one of the three tests,
$$
|w^\top q|\le 4(54h^2)\le 300h^2 .
$$

### Contradiction for that test

Put $F=X+hY$. All inactive norms remain below one since $\|Ys\|\le2\sqrt5$. For a contact we have
$$
\|Fs_j\|=\sqrt{(1+hw_j)^2+2h^2g_j}
\le 1+hw_j+h^2g_j+20h^3 .
$$
This follows from the tangent bound for the square root at $(1+hw_j)^2$ and $|w_j|\le1$. Summing the parent inequality gives
$$
t_h\langle U(h),F\rangle\le
1+h^2\sum_j p_j g_j+1000h^3 ,
$$
since $300+12\sqrt8\cdot10+20<1000$.

On the other hand, $U(h)=V+hD-h^2 V_{15}/2+E$ where $V_{15}$ retains only columns 1 and 5 of $V$, and $\|E\|_F\le2h^3$ by the scalar Taylor formula for $(1+h^2)^{-1/2}$. Using $\|X\|_F\le1$, $\|Y\|_F<2$ and the vanishing linear terms gives
$$
t_h\langle U(h),F\rangle\ge
1+h^2\left(\sum_j p_jg_j+\Delta/R-R/100\right)-10h^3 .
$$
Indeed the inner-product remainder is bounded by $(\sqrt2+2(1+2h))h^3$, and the second-order coefficient before multiplication by $t_h$ has absolute value at most $2\sqrt2+1$. As $1.84<R<1.85$, the extra coefficient $\Delta/R-R/100$ exceeds $.04$, contradicting the upper bound. This proves the obstruction for the entire stated interval. A parent at a higher visibility could be depolarized to $t_h$ without adding outcomes, so the obstruction persists at $\gamma$ and at $\tau(U(h))$.

## 6. The threshold as a function of all five directions

Work near $V$ with the same labels. In this section let $X(U)$ and $\lambda(U)$ solve the following equations, with variables $T$ and $\lambda$:
$$
U=\sum_j \lambda_j(Ts_j)s_j^\top,\qquad
(\|Ts_j\|^2-1)/2=0\quad(1\le j\le8).
$$
At $V$ the solution is $(X,Rp)$. The derivative in the variables is the symmetric block matrix
$$
\begin{pmatrix}B&A^\top\\ A&0\end{pmatrix}.
$$
It is invertible by the ranks and positivity in Section 5. The analytic implicit function theorem gives a branch with positive coefficients, all inactive signs strictly slack and all columns nonzero. It actually maximizes the dual for each nearby $U$. For any feasible $T'$ the inner product with $U$ is at most $\sum_j\lambda_j$ by Cauchy–Schwarz, with equality requiring $T's_j=X(U)s_j$ for all $j$. These signs span, so the maximum is unique. Hence
$$
\rho(U)=1/\tau(U)=\langle U,X(U)\rangle=\sum_j\lambda_j(U),
\qquad p(U)=\lambda(U)/\rho(U).
$$
The eight pair totals are again unique by row rank of the continued $A$. The description in Section 4 applies to every critical parent. This also gives $d(U(h),\gamma)\le13$ for sufficiently small $h$ by depolarization, completing Theorem A.

**Mass coordinates.** Differentiation at $V$ gives, for a variation $H$,
$$
X'[H]=WH,\qquad \lambda'[H]=Z^\top H,\qquad \rho'[H]=\langle H,X\rangle .
$$
The last identity follows by differentiating the active equations and using stationarity. The same envelope identity holds along the branch. On the tangent space of the five unit spheres $\rho'[H]=0$, so $p'[H]=Z^\top H/R$. Let $E$ be the $15\times10$ matrix of tangent basis columns, each supported on its own setting. For the first two axes $(a',b',0)$ take $(-b',a',0),(0,0,1)$ and for the last three $(a',0,c')$ take $(-c',0,a'),(0,1,0)$. These bases are orthonormal.

The first seven rows $J$ of $Z^\top E$ satisfy $JJ^\top>10^{-4}I$ by the verifier. Thus the differential has rank seven. The kernel consists of common rotations because these preserve the masses and have dimension three. Fixing a local orthonormal frame by the first two nonparallel axes gives a slice transverse to rotations. The inverse function theorem now shows that the masses give coordinates on this slice. In the labeled slice the three independent ties of Section 4 are genuine transverse hypersurfaces. This proves the generic count and describes its exceptions without assuming equal lengths or planar directions.

**Sharp quadratic behavior.** The ambient derivative of the maximizing matrix is $W$. The acceleration of a spherical geodesic with initial velocity $H_i$ is $-\|H_i\|^2 V_i$ at zero. Thus the Hessian of $\tau$ at $V$ in the basis above is
$$
\mathcal H=\frac1{R^2}E^\top\left(\operatorname{diag}(\ell,\ell,\ell)-W\right)E .
$$
The sign comes from the reciprocal and the linear derivative vanishes on the tangent space. All points on the minimizing orbit are critical. Differentiating the vanishing gradient along that orbit gives the three infinitesimal rotation directions in the kernel. This argument makes no kernel claim at other nearby points. The remaining seven eigenvalues in increasing order lie respectively in $(n,n+1)10^{-6}$ for
$$
n=67178,\ 71965,\ 78107,\ 94166,\ 102691,\ 110606,\ 119484 .
$$
The endpoints are certified by inertia in Section 7.

Let $\mathcal O$ be the minimizing orbit and $d_F(U,\mathcal O)$ the minimum Frobenius distance. Denote the first and last positive eigenvalues by $\nu_-,\nu_+$. For unrestricted unit-column tuples approaching $\mathcal O$ from outside,
$$
\liminf\frac{\tau(U)-\gamma}{d_F(U,\mathcal O)^2}=\nu_-/2,\qquad
\limsup\frac{\tau(U)-\gamma}{d_F(U,\mathcal O)^2}=\nu_+/2 .
$$
Indeed the orbit is a finite union of compact rotation orbits, with coincident components counted once. Near it take a nearest point and align it to $V$. The displacement is perpendicular to common infinitesimal rotations. Projection to the tangent spaces of the spheres removes only an $O(d_F^2)$ radial term and preserves that orthogonality. Taylor expansion gives the bounds uniformly by symmetry. Geodesics along either unit extreme eigenvector attain the constants since their distance to the orbit is $|h|+O(h^2)$ by smoothness of the orbit and normality of their velocity. Equivalently this last estimate follows by expanding the nearest rotation at the identity, whose infinitesimal action on the spanning tuple is injective.

In particular for some positive global constants $c_0,C_0$,
$$
c_0 d_F(U,\mathcal O)^2\le\tau(U)-\gamma\le C_0 d_F(U,\mathcal O)^2 .
$$
Away from the orbit use compactness, continuity and Maley's equality classification. The eigenvalue intervals describe the sharp **asymptotic** constants. We do not give a numerical radius for the analytic chart.

### 6.1. Sharp stability in the original vector problem

**Theorem D.** Write $\mathcal X$ for the orbit of $X$ under the same symmetries and $F(T)=\sum_i\|T_i\|$ for the sum of column lengths. Over all feasible $T$ outside $\mathcal X$,
$$
\liminf_{d_F(T,\mathcal X)\to0}
\frac{R-F(T)}{d_F(T,\mathcal X)^2}=\frac{\kappa}{2},
\qquad .483110<\kappa<.483111 .
$$
There exists a positive global lower bound on this quotient. The exact definition of $\kappa$ follows below. In particular the quadratic order cannot be improved even when all eight active pairs stay tight. No fixed-length constraint is imposed.

Define the symmetric operator $Q$ by
$$
\langle H,QH\rangle=
R\sum_j p_j\|Hs_j\|^2-
\sum_{i=1}^5\frac{\|H_i\|^2-(V_i\cdot H_i)^2}{\ell_i}.
$$
This is the Hessian of $\frac R2\sum_jp_j(\|Ts_j\|^2-1)-F(T)$ at $X$. The gradient vanishes there since $R XC=V$. The restriction of the quadratic form to the seven-dimensional space $\ker A$ has three zero eigenvalues from rotations. Indeed the gradient vanishes along the entire common rotation orbit by invariance, and its tangents belong to $\ker A$. The other four eigenvalues lie in $(n,n+1)10^{-6}$ for
$$
n=483110,\ 612877,\ 681318,\ 1591288 .
$$
Let $\kappa$ be the smallest of these four eigenvalues. To verify the intervals, count negative eigenvalues of
$$
\begin{pmatrix} Q-qI & A^\top\\ A&0\end{pmatrix}
$$
at both endpoints $q$. The count is eight plus the number of restricted eigenvalues below $q$. To see this use orthonormal bases for $\ker A$ and its orthogonal complement. The cross block pairing the complement with the multipliers is invertible. By a linear change of the multiplier variables one absorbs all quadratic terms involving the complement, leaving the restricted form and eight positive-negative pairs. The interval tests exclude zero pivots at all endpoints.

For a feasible sequence align a nearest orbit point to $X$, write $T=X+H$, and put $r=\|H\|_F$. Then $H$ is perpendicular to all infinitesimal rotations of $X$. Each active constraint gives $(AH)_j\le-\|Hs_j\|^2/2$. Taylor expansion yields
$$
R-F(T)=-R p^\top AH+O(r^2)
\ \ge\ \tfrac12\langle H,QH\rangle+O(r^3),
$$
where the inequality uses the second-order expansion of $F$. Along any subsequence with bounded quotient, positivity of each $p_j$ therefore forces $AH=O(r^2)$ componentwise. Every limit of $H/r$ then lies in $\ker A$, is of norm one and is perpendicular to rotations. This bounds the lower limit from below.

Conversely the eight active equations define a smooth manifold near $X$ by full row rank of $A$. All other signed inequalities are strict there. Take a smooth curve on this manifold with initial velocity a unit restricted eigenvector for $\kappa$. The inequality in the second-order expansion is then an equality through order two. Distance to the orbit is the absolute curve parameter to first order by normality. This attains the lower limit. Compactness of the feasible set and Maley's classification extend positivity of the quotient away from the orbit. A finite global upper bound on this quotient would fail already under uniform shrinking of $X$.

## 7. Reproducing the finite parts

[verify.py](verify.py) requires only the Python standard library. Run it with Python 3.10 or newer using the command in [README.md](README.md). The proof uses the following finite checks.

1. **Cone.** On the 16 representatives $s$ with $\prod_i s_i=1$, a quadratic sign deficit $d_s$ satisfies $\sum_s d_s s=0$ by character orthogonality. Equivalently average on all signs after multiplying the coordinate by $\prod_i s_i$. A nonnegative dependency splits into minimal positive ones by subtracting a maximal multiple on a minimal support and repeating. Minimality forces nullity one by perturbing a positive kernel vector to a zero coordinate if the nullity were higher. Thus at most six columns are needed. The function **cone** enumerates every subset of sizes 1 through 6 using integer elimination, testing for a one-dimensional kernel with a strictly positive generator. Its set of 56 supports equals the supports of the stated nonnegative slacks $Q_n$, which it also tests for zero signed moment. Nullity one gives proportionality. This is an independent finite verification of the input used in Section 2.
2. **Algebraic data.** Bisection by exact fractions isolates $z$. All subsequent real quantities are enclosed using intervals with integer endpoints in units of $2^{-320}$. Products, reciprocals and square roots round outwards using floor division and integer square root. A reciprocal containing zero fails. All 32 labels are evaluated. The equalities at active labels and the exact parent identity are proved in Section 4, independently of rounded enclosures.
3. **Matrices.** Gauss–Jordan elimination encloses inverses. Symmetric Schur elimination counts negative pivots, each separated from zero. Congruence preserves inertia. This checks the rank margins, the three test inequalities and the inertia on both sides of every claimed eigenvalue interval. There are ten eigenvalues in total, three already forced to vanish. No numerical optimizer enters the certificate.
4. **Negative tests.** A doubled tuple, a false lower bound on $SS^\top$ and the witnesses with their shifts erased must each be rejected for the designated reason. The recorded run is [check_output.txt](check_output.txt).

These checks supplement the proof. They do not reprove the prior exact global optimization theorem or constitute a Physics Commons checker.
