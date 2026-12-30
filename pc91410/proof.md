# Which torus sizes attain the stable rank?

## 1. Statements

Use the hypotheses of [PC-91410](https://openrsi.foundation/openrsi-physics/commons/p/PC-091410/), including the quantifier over **all** sufficiently large compatible squares. Assume ordinary translation periods as in the pinned formulation, with a full-rank period lattice. Choose the least positive $p$ for which both $p e_1,p e_2$ are periods of the data, including the sites. The possible side lengths in this convention are precisely $pn$. We work in the given lattice units before any change of registration. Let $D$ bound the single-site dimension, and take an integer $r\ge1$ bounding check diameter in the original sup metric. Put

$$
 B=D^{8r^2},\qquad R=2\lceil r/p\rceil,\qquad
 M_j=\operatorname{lcm}(1,\ldots,j),\qquad M_0=1 .
$$

Group $p$ by $p$ sites into a cell. Use Euclidean lengths in cell coordinates below. A descended check has diameter at most $R$ in a lifted chart, since each coordinate span in cells is at most $\lceil r/p\rceil$. A period lattice $H\le\mathbb Z^2$ of finite index in cell coordinates gives the physical quotient by $pH$. Call it thick if its shortest nonzero vector has length at least $8R$. Write $f(H)$ for the common passing dimension, initially allowing zero. For a basis $(w,u)$ also write $f(w,u)$. The large injectivity radius ensures that all checks descend as commuting projections. Indeed two overlapping lifts determine the relative translate uniquely, since two distinct choices would give a period of length at most $2R$.

**Theorem 1 (rank law).** There is a symmetric integer function $F(x,y)$ on two cell translation vectors, defined even for dependent vectors, with these properties.

1. For every thick lattice of **any** shape, $f(H)=F(w,u)$ for every basis. $F$ is invariant under integral unimodular basis changes. For each $x$ there is a finite set $X_x$ with a permutation action $\rho_x$ of $\mathbb Z^2$, trivial on $x$, such that
   $$
   F(x,y)=|\operatorname{Fix}_{X_x}\rho_x(y)| .
   $$
   The action can depend on $x$.
2. Put $a=F(e_1,e_2)$, $N=F(0,0)$ and $\Delta=N-a$. Then
   $$
   1\le a\le F(x,y)\le N\le B .
   $$
   Passing to any finite cover of a thick torus cannot decrease rank. Each vector argument reduces modulo $M_\Delta$ in both coordinates. In particular **all** thick quotients are frustration free, although this was assumed only on large squares.
3. For $n\ge8R$, write $s(n)=\operatorname{rank}P_{pn}$. It depends only on $\gcd(n,M_\Delta)$. There is a unique $d\mid M_\Delta$ with
   $$
   s(n)=N\quad\Longleftrightarrow\quad d\mid n .
   $$
   Thus $pd$ is the least compatible scalar period whose sufficiently large multiples all have constant rank. This is a criterion for saturation. It need not be used as a period of the whole function.
4. The ranks on a finite rectangular grid of side pairs determine all square and rectangular ranks above the threshold, including $N,d$. One may use $2B$ consecutive widths and $2B$ consecutive heights beginning at $8R$. Section 6 gives a smaller test with any better certified bound and a version for oblique tori.

The stable value $N$ is an invariant under the equivalence in the question. The original-size function records finer information about a presentation. An exact test for which period enlargements remove the rank obstruction to comparison with a constant-rank target follows in Section 6. This gives no general sufficiency claim for the existence of circuits.

**Theorem 2 (area dependence).** In Section 7 we construct period-one models satisfying all the hypotheses. Their rank on a torus of area $A$ in cells is the fixed-point count of a single permutation raised to $A$. For any prescribed integer $m\ge2$ one can arrange saturation exactly when $m\mid A$. On precisely those sizes there is a depth-one comparison to the corresponding flat finite-group model. The flat model has an on-site identification of its passing spaces with an ordinary Levin–Wen model. A single periodic comparison works on the plane and all square sizes divisible by $\prod_{\ell\mid m,\ \ell\ {\rm prime}}\ell^{\lceil v_\ell(m)/2\rceil}$. The example rules out replacing the row-dependent actions of Theorem 1 by the simultaneous fixed points of two fixed permutations on all rectangles.

Neither theorem assumes the classification claim of D. Lin. Theorem 2 respects the period enlargement allowed by the question.

## 2. From squares to a uniform bound

First derive a local form of the square hypotheses. This is the buffered erasure argument in D. Lin, Section 2, using the support implication of Bravyi, Hastings and Michalakis, Corollary 2.1. We give details to keep track of the size threshold.

For a finite coordinate square $K$ and an operator $O$ in it, let $S$ be the product of the checks meeting $K$. In a much larger compatible square torus where the two tests apply to $K$ and $J=K^{+r}$, the operator $SOS$ takes the passing space to itself. Checks missing $K$ commute through, and checks meeting it are imposed on output. Thus $(SOS-zI)P_L=0$ by scalar compression. This operator is supported in $J$. The second test on $J$ implies

$$
 (SOS-zI)P_{J^{+b_0}}=0.
$$

Indeed a local operator annihilating a projection annihilates the support of its partial trace, as seen by tracing the positive square. Equal kernels give the same support. Consequently, with $b=r+\lceil b_0\rceil$ in the square neighborhood convention (or any larger fixed thickness containing the buffer),

$$
 P_{K^{+b}}O P_{K^{+b}}=z P_{K^{+b}} .
$$

The patch has nonzero passing space by restriction from a large torus, so $z$ is determined locally. It equals $\omega(O)$ by the plane limit. This identity transfers to any quotient in which the buffered patch is embedded with its indicated checks, by imposing further checks. In particular half-side squares are correctable on every sufficiently large even compatible square, however small the original $c>0$ was. Here correctable means scalar compression for all supported matrices.

Use the two-color entropy argument of Bravyi, Poulin and Terhal. Divide such a square into four equal quadrants, colored alternately black and white with periodic adjacency. At each of the four grid crossings remove the two $r$ by $r$ corner blocks **immediately above** the horizontal cut, one on each side of the vertical cut, to a set $C$. Use sides large enough for all eight blocks to be disjoint. The remaining black quadrants form $U$ and the remaining white quadrants form $V$. Two diagonally adjacent quadrants of the same color cannot both meet one check. Sites in them within sup distance $r$ must be within the first $r$ rows and columns of the same crossing on their respective sides. The upper one was removed. This also handles periodic seams.

Each color union is correctable. For separated supports, if no check meets both, then $P O_1 O_2 P=P O_1 P O_2 P$ for the total passing projection $P$. Insert the checks meeting the second support by commuting them past the first operator, and the others by commuting past the second. Expand in products of matrices. Purify the normalized passing projector by a reference $T$. Scalar compression gives $\rho_{TU}=\rho_T\otimes\rho_U$ and likewise for $V$, as is seen in an orthonormal code basis. Purity and subadditivity give

$$
 S(T)+S(U)=S(VC)\le S(V)+S(C),\qquad
 S(T)+S(V)\le S(U)+S(C).
$$

Hence $\log\operatorname{rank} P=S(T)\le S(C)\le8r^2\log D$. This bound holds on every sufficiently large even compatible square. No bound on the threshold for the initial square tests enters $B$.

## 3. Gluing at an arbitrary cylinder cut

Fix $w\in\mathbb Z^2$ with $|w|\ge8R$. Work on the infinite cylinder of cells modulo $\mathbb Z w$. Let $h$ be a signed Euclidean coordinate perpendicular to $w$, zero at the origin. For a translation $u$ with $h(u)\ge4R$ use the strip $0\le h<h(u)$. Its top boundary is parametrized by translating the reference boundary by **the full vector** $u$. This retains any tangential shift. All sets of cells in bounded height intervals are finite on this cylinder.

We construct on the same finite index set nonnegative integer matrices satisfying

$$
 A_w(u+v)=A_w(u)A_w(v),\qquad
 A_w(u+w)=A_w(u),\qquad
 f(w,u)=\operatorname{tr} A_w(u). \tag{1}
$$

The last expression also defines the rank notation for this cut when the shortest period is between $4R$ and $8R$. Its local lifts are still unambiguous. The first equation applies when both heights are at least $4R$.

**Boundary algebras.** At the reference cut take the product $Q$ of the checks crossing from $h<0$ to $h\ge0$. It is supported on the two bands $[-R,0)$ and $[0,R)$ in the height coordinate. Use the unital star algebras generated on each band by all matrix coefficients of $Q$ against the other band. The matrix algebra decomposition used here is Bravyi and Vyalyi's finite-dimensional interaction-algebra method. On the negative band write the space as $\bigoplus_j E^-_j\otimes T^-_j$, with algebra $\bigoplus_j \mathcal B(E^-_j)\otimes I$. On the positive band write $\bigoplus_i E^+_i\otimes T^+_i$ in the same way. Then $Q$ belongs to the tensor product of these algebras by expanding in independent coefficients on each side. In block $(j,i)$ let $C_{ji}$ be the rank of its projection on $E^-_j\otimes E^+_i$, omitting the identity factors. Empty crossing families have product identity.

**Strip interiors.** Let $P(u)$ be the product of all checks contained in the strip. Its two end bands are disjoint. It commutes with every coefficient on the positive band at the bottom, since it commutes with $Q$ and is disjoint from the opposite band. The same holds on the negative band at the top using the translate of $Q$. Therefore it is block diagonal, acting as identity on $E_i^+\otimes E_j^-$ tensored with a projection on the two multiplicity factors and the intervening cells. Denote the latter rank by $D(u)_{ij}$. No dimension of an exposed $E$ is counted in $D(u)$.

At a join, the missing checks have product exactly the translated $Q$. No check can cross two cuts. In each fixed block all the factors just counted act on separate tensor factors. Multiplying ranks there and summing over the two internal indices gives

$$
 D(u+v)=D(u)C D(v).
$$

Closing a strip by $u$ gives the same join between its own two disjoint ends, hence rank $\sum_{ij} D(u)_{ij} C_{ji}$. In particular no assumption about a chain of three or more identical strips is necessary. With $A_w(u)=D(u)C$ this proves (1), including periodicity by $w$ since it is the identity translation on the cylinder. These formulas use passing dimensions of whole spaces, with no normalization or thermodynamic approximation.

**Cover bound.** For any such cut and positive integer $k$,

$$
 f(w,u)\le f(w,ku).
$$

Indeed $\operatorname{tr} A^k\ge\sum_i A_{ii}^k\ge\operatorname{tr} A$ for nonnegative integer entries. To bound the rank by $B$, choose one signed coordinate axis $e$ making sine of absolute angle at least $1/\sqrt2$ with $w$ and with $h(e)>0$. Write $e'$ for the other axis, choosing its sign so $w\cdot e'>0$. Take an arbitrarily large even $t$ with $t e=k u+j w$ for integers $k>0,j$. This is possible since $(w,u)$ spans a finite-index lattice. For the second cut take circumference $te$. The transverse height of $w$ is $b'=w\cdot e'\ge |w|/\sqrt2>4R$. Repeat $w$ exactly $t$ times. The new vector is congruent to $tb'e'$ modulo $te$, giving the rectangle with sides $t,tb'$. Keeping $tb'e'$ and repeating $te$ a further $b'$ times gives the even square of side $tb'$. Thus the precise chain used is

$$
 f(w,u)\le f(w,te)\le f(te,tb'e')\le f(tb'e,tb'e')\le B . \tag{2}
$$

All transverse cuts here have the required clearances.

## 4. From bounded traces to permutations

For clarity we prove the needed extension of the cycle observation for commuting chains (compare Beigi, equations (6)–(10)). A fixed blocking could skip original sizes. We need one action for *all* large heights and all offsets.

Suppress $w$ in (1). For each $u$ view $A(u)$ as a directed multigraph, with one edge per unit of multiplicity. A vertex is recurrent if some positive-length path returns to it. In each strongly connected component with a cycle, the internal edges form a single directed cycle of unit multiplicities. Otherwise some vertex has two different outgoing internal edges. Complete them to returns, repeat the two returns to equal lengths and concatenate arbitrarily. This contradicts $\operatorname{tr} A(u)^k\le B$ from (2). The total number of recurrent vertices is at most $B$ by using a common multiple of cycle lengths. There may still be directed edges between different components.

Any two admissible $u,v$ have positive integer multiples equal modulo $\mathbb Z w$. Indeed their signed determinants with $w$ have the same sign and give proportional heights. Equalizing these heights leaves an integral vector parallel to $w$, and a further integer multiple removes any torsion. Thus $A(u)^i=A(v)^j$ for some $i,j>0$. Taking a positive power preserves the set of recurrent vertices, so there is one such set $X_w$.

Consider the union of the directed graphs over **all** admissible translations. If an edge of $A(u)$ returns by a nonempty path in the union, the return from its endpoint to its start is an entry of $A(v)$ for the sum $v$ of the path labels. Repeat the closed walk $k$ times, with $kv$ equal modulo $w$ to $m u$ for some $k,m>0$. After the first edge the remaining path is counted by $A(u)^{k-1+m}$, by (1). Hence the edge is a returning edge already in $A(u)$. A self-loop satisfies the same conclusion immediately.

It follows that within the cyclic strongly connected components of the union, each $A(u)$ acts by a permutation of $X_w$. Each recurrent vertex has its cycle edge there, and every internal edge returns. Paths leaving such a component cannot contribute to a product entry within it. Consequently the internal permutations multiply by (1). Their traces are the entire traces of the original matrices. They extend to a group action $\rho_w$ of $\mathbb Z^2$, trivial on $w$. For an arbitrary $z$ choose $v$ so high that $v,v+z$ are admissible and take the permutation for $v+z$ times the inverse of that for $v$. The semigroup law gives independence by adding any two choices crosswise, and gives the group law. Thus

$$
 f(w,u)=|\operatorname{Fix}_{X_w}\rho_w(u)|
 \quad\text{if } |w|\ge8R,\quad
 \frac{|\det(w,u)|}{|w|}\ge4R . \tag{3}
$$

Negative heights follow by inversion. In particular a fixed $w$ permits reduction of $u$ modulo $M_B$ whenever both cuts have the required height.

## 5. Comparing different cuts and finding the least enlargement

For any two vector residues modulo $M_B$, choose lifts $w,u$ with $|w|\ge8R$ and transverse height as in (3). Such lifts exist by adding large multiples of the two respective coordinate vectors. The answer is independent of the lifts. Indeed, for two choices $(w,u)$ and $(w',u')$, choose $z$ in the common residue class of $u,u'$ far out along a direction whose absolute sine with both $w,w'$ is strictly greater than $1/2$. Such a direction exists by taking a perpendicular to a bisector of the two unoriented lines at angle between zero and a right angle. The residue class approximates that ray to bounded distance. Then

$$
 f(w,u)=f(w,z)=f(w',z)=f(w',u').
$$

The middle equality cuts along $z$, using $|w|,|w'|\ge8R$. This defines $F$ on all pairs. For a fixed first argument $x$ choose one long lift $w$ of its residue. Equation (3) gives the permutation representation for the entire row, including the zero residue, and $\rho_w$ kills the chosen residue since it kills both $w$ and $M_B\mathbb Z^2$. We denote one such choice by $X_x,\rho_x$.

A fixed unimodular change of basis leaves $F$ unchanged. Choose lifts asymptotic to $T e_1,T e_2$ with $T$ arbitrarily large and bounded residue adjustments. Both bases have lengths and transverse heights tending to infinity and describe the same torus. This includes interchange of generators, which merely redescribes the period subgroup and does not reflect the physical spins. Every thick lattice has an admissible basis. Take a shortest vector $w$, necessarily primitive **in that lattice**, extend it to a basis, and subtract multiples of $w$ from the second vector so its parallel component has length at most $|w|/2$. Its perpendicular component then has length at least $\sqrt3 |w|/2$. Basis invariance proves the claim for every basis.

Multiplying either argument by any integer can only increase $F$, by fixed-point inclusion and symmetry. Any integer two-by-two matrix is a product of unimodular changes and diagonal scalings by Smith reduction, with zero scalings allowed. This proves cover monotonicity, the lower bound by $F(e_1,e_2)$ and the upper bound by $F(0,0)$. The lower bound is positive because arbitrarily large $n\equiv1\bmod M_B$ have positive square rank by hypothesis. Every permutation in every row therefore moves at most $\Delta=N-a$ points. All nontrivial cycles have length at most $\Delta$. Both arguments can now be reduced modulo $M=M_\Delta$ by (3) and symmetry. On the diagonal, two integers with the same gcd with $M$ are unit multiples of each other modulo $M$, by prime-power reduction. Unit multiples have the same fixed points in either argument. This proves the gcd assertion.

**Why a single divisor describes saturation.** Work in $G=(\mathbb Z/M)^2$. Say $x\perp y$ if $F(x,y)=N$. This relation is symmetric. Its domain is
$K=\{x:F(x,0)=N\}=\ker\rho_0$.
For each $x\in K$ the set of $y$ related to $x$ is the subgroup $\ker\rho_x\subseteq K$, containing $x$. The containment follows by symmetry and the bound by the row size. These facts suffice without a bilinear pairing.

Elements $x,y\in K$ of coprime orders are always related. Indeed $x+y\in K$ is related to itself, and both $x$ and $y$ are multiples of $x+y$. Applying the subgroup property, then symmetry and the subgroup property again, gives $x\perp y$. Decompose vectors into their prime-primary components in $G$. Each component is a multiple of the original vector by the Chinese remainder theorem. Therefore

$$
 x\perp y\quad\Longleftrightarrow\quad x_\ell\perp y_\ell
 \text{ for every prime }\ell\mid M .
$$

For the reverse implication all components belong to $K$, cross-prime pairs are related, and one adds in each argument. For $M=1$ the relation is universal. For $x=ne_1,y=ne_2$ the test at $\ell$ depends only on the valuation capped at $v_\ell(M)$, is upward closed, and passes at the cap. Let $j_\ell$ be its least passing valuation. Then $d=\prod_{\ell\mid M}\ell^{j_\ell}$ has exactly the asserted property. Uniqueness follows by taking arbitrarily large multiples of either candidate coprime in their extra factor to the other. Every constant tail along multiples of a compatible side must have value $N$, since it contains common multiples with $pM$.

## 6. Finite determination and the original question

Let $b_*$ be any certified upper bound for $N$, for instance $B$. In one vector argument along any affine integer line, with the other vector fixed, $F$ has the form

$$
 k\longmapsto\operatorname{tr}\big(\rho_x(y)\rho_x(v)^k\big)
$$

using permutation matrices, with at most $b_*$ distinct nonzero exponential bases. This follows by diagonalizing the unitary $\rho_x(v)$. Two such sequences agreeing at $2b_*$ consecutive integers agree everywhere, by the Vandermonde determinant on the union of their bases. There is a finite reconstruction if desired, by enumerating pairs of commuting permutations on at most $b_*$ letters, including identity permutations. No assertion about efficiency is needed.

Apply this argument one coordinate at a time to $F(me_1,ne_2)$. The rectangular window in Theorem 1 determines this entire function, in particular its formal values at $m=n=0$ and $m=n=1$. It then suffices to test the divisors of $M_\Delta$ to find $d$. Equivalently, at each prime use multiples of the other primary factors and increase just the chosen valuation. For oblique values take a four-coordinate box of $2b_*$ consecutive integers in each scalar coordinate of $(w,u)$, translated so all cuts satisfy (3). For example start at $w=(T,0),u=(0,T)$ and increase each coordinate independently by less than $2b_*$, with $T=16(R+b_*)$. Then $|w|\le T+4b_*$ and $\det(w,u)\ge T^2-4b_*^2$, enough for (3). The same successive extrapolation works. These are finite dimension tests under the promised hypotheses. They do not certify those hypotheses from finitely many tori.

Product pins have rank one. An identification of the full stabilized projectors preserves rank by unitarity. Along any fixed compatible scalar enlargement each system attains $N$ on a common further arithmetic progression, also after a fixed conversion of lattice units to registered cells. Hence equivalent systems have equal stable values. In the given units, comparison on every sufficiently large multiple of $pq$ to a target of eventual constant rank $s$ passes the rank test **if and only if** $N=s$ and $d\mid q$. Indeed if $d\nmid q$ there are arbitrarily large multiples $qn$ with $d\nmid qn$. This is necessary for circuit comparison. In the family below one can attain it.

In particular, if a separate argument identifies a proposed simple-sector count $s$, the equality of that count with eventual rank after *some* enlargement is reduced to the finite test $N=s$. If one imports the rank conclusion of D. Lin's Theorem 1.2, the invariant $N$ here must be that count, and the original-size law specifies exactly where it occurs. The proof of Theorem 1 uses no such import. It leaves the universal identification with cone sectors and the general circuit construction open in this argument.

## 7. A background flux that depends on area

We now prove Theorem 2. The starting point is Kitaev's finite-group double. We give the full local argument because a model frustrated at even one infinite subsequence of square sizes would fail the question.

### 7.1. Checks and global count

Let $G$ now denote a finite group. Choose a central element $z=[s,t]=sts^{-1}t^{-1}$ of order $m$. Triangulate every square by its southwest-to-northeast diagonal. Put three group registers at each vertex for its outgoing east, north and northeast edges. A reversed edge carries the inverse. The star is the average over $g\in G$ of the gauge action at that vertex. A simultaneous gauge transformation sends $U_{vw}$ to $g_v U_{vw}g_w^{-1}$. For each square anchored at $v$, denote its outgoing labels by $H_v,V_v,T_v$ in that order. Impose the two diagonal triangle tests

$$
 H_v V_{v+e_1}=z T_v,\qquad V_v H_{v+e_2}=T_v . \tag{4a}
$$

Thus the counterclockwise holonomy on the lower-right triangle is $z$ and on the upper-left triangle it is identity. Reversing the second orientation does not change its identity test.

The averages are orthogonal projections, distinct vertex actions commute by left and right multiplication, and the faces are invariant because holonomy changes by conjugation and $z$ is central. Every check has sup diameter at most one in the anchor convention. Each site meets at most four stars and four triangle checks. The site dimension is $|G|^3$ and both unit translations are periods.

On any thick square-grid quotient of $A$ original squares, multiply edge labels by central powers of $z$. Each edge can transfer a unit of exponent from one neighboring face to the other, without changing any star. Specifically the two oriented boundary occurrences of the edge have opposite signs. Removing leaves of a dual spanning tree concentrates all curvature at one face with holonomy $z^A$. The total exponent here is the sum modulo $m$ of the prescribed triangle exponents. No multiplication of unbased nonabelian plaquette words is being used.

Delete the interior of this face. Flat edge assignments on the remaining punctured torus modulo vertex gauge are homomorphisms of its fundamental group to $G$ modulo conjugation. To see this, fix the edges of a vertex spanning tree to identity. The remaining directed edges give generators with precisely the remaining face words imposed, and simultaneous conjugation at the root is the residual freedom. Cutting the punctured torus along the two generators gives the boundary commutator. Choose the ordering so the missing face word has holonomy $[a,b]$ up to conjugation (interchanging generators inverts the commutator). Thus

$$
 f_z(A)=\left|\{(a,b)\in G^2:[a,b]=z^A\}/\!\sim_G\right| , \tag{4}
$$

where the count is of simultaneous conjugacy **orbits**. Indeed invariant vectors on a permutation set have the normalized orbit sums as a basis. Every such size passes since $[s^A,t]=z^A$ by centrality.

Here is a useful second count. On the set
$\mathcal Y=\{(k,a):ka=ak\}/\!\sim_G$
let $\beta[k,a]=[k,za]$, where brackets in this expression denote the orbit. Then

$$
 f_z(A)=|\operatorname{Fix}_{\mathcal Y}(\beta^A)| . \tag{5}
$$

Average the number of pairs in (4) fixed by conjugation by $k$ over $G$. This counts orbits since an orbit contributes its size times its stabilizer size divided by $|G|$. Put $J=C_G(k)$. For a fixed $a\in J$, $b\in J$ must conjugate $a$ to $z^{-A}a$. There are either zero or $|C_J(a)|$ choices. Summing over the $J$-class of $a$ thus contributes zero or $|J|$ according as this class moves or is fixed by multiplication by $z^A$. Each $G$-class of $k$ contributes the factor $|G|/|J|$ cancelling the normalization and $|J|$. The remaining labels are exactly the fixed orbits in (5).

The orbit of $[1,1]$ under $\beta$ has length $m$, since distinct central elements are never conjugate. Thus $f_z(A)=|\mathcal Y|$ exactly for $m\mid A$. This also equals the full rank of the flat model on every such thick torus, with the flat model having rank $|\mathcal Y|$ at all other thick sizes as well.

### 7.2. Local tests, including open supports

Take $c=1/4$ and $b_0=3$ in the sup metric, with $L\ge16$. A side of $K$ counts sites. Use a plane chart for $K^{+3}$ even if it crosses a coordinate seam. First consider the grid disk with vertices $W=K^{+2}$, all edges between those vertices including the diagonals, all its elementary triangles and only stars at strict interior vertices. The edges read by an operator on the spins in $K$ have **both** endpoints strictly inside $W$. All the indicated checks occur in the open product on $K^{+3}$.

On this disk the background is removed by an on-site change of basis. Starting from flat labels, multiply each north and northeast edge anchored at column $x$ by $z^x$. The first relation of (4a) gains the ratio $z^{x+1}/z^x=z$ and the second gains ratio one. Stars are unchanged. Use the inverse to analyze the disk, conjugating the observable as well.

For flat labels on the disk write $U_{vw}=g_v g_w^{-1}$, by path independence. Fix $g$ at one boundary vertex to identity to eliminate the common right action. Interior stars impose a uniform sum over all interior vertex variables. A basis of the passing space is therefore indexed by boundary assignments, with the chosen root fixed. In each basis vector all $|G|^{|\operatorname{int}W|}$ interior assignments have equal normalized amplitudes.

Let $E$ be the edges read by the observable, taking all outgoing edges at sites in $K$. Different boundary assignments give zero off-diagonal matrix elements, since the untouched perimeter labels determine all boundary variables. For a diagonal element with boundary data fixed, sum over two assignments $g,g'$ to the interior. Matching on untouched edges is precisely constancy of $g_v^{-1}g'_v$ on each component of the graph with $E$ deleted. This ratio is identity on components meeting the boundary. These conditions are independent of the chosen boundary data. Matrix entries on $E$ involve only interior variables, and the normalization is independent of the boundary too. This proves scalar compression on the entire disk passing space, also with arbitrary spectator spins.

Both the open projector on $K^{+3}$ and the global projector are subprojections of this disk condition extended by identity. The same scalar applies to both, since compression to a subprojection preserves scalar compression. They are nonzero by (4). Taking normalized traces against arbitrary operators on $K$ now gives equality of the **normalized reduced matrices**, hence the required equality of kernels of the unnormalized reductions. This argument applies to all placements and all indicated sizes. It uses no flatness assumption outside the chart.

For any fixed finite region all sufficiently large torus ground states have identical marginals there by the same calculation on an enclosing disk. This defines the frustration-free plane limit. Any frustration-free plane state obeys those disk conditions and has the same marginals. Uniqueness implies purity, since in a convex decomposition of a passing state every constituent must pass every projection.

### 7.3. Exact comparison and its obstruction

The plane change on north and northeast edges is on-site. It identifies the unique plane vacua. More generally one can make the change periodic on any desired square cell of side $q$ with $m\mid q^2$. On the quotient cell solve for central edge exponents with oriented sum $1$ on each lower-right triangle and $0$ on each upper-left triangle by the same dual-tree transfers. The total demand vanishes modulo $m$, which also satisfies the last triangle. Lift the edge assignment periodically. For $m>1$ every admissible $q$ is at least two. Multiplication by these central elements preserves stars and changes each face from the flat condition to the desired one. This maps entire projectors, with depth one, on the plane in the sense of local checks and on every sufficiently large square of side divisible by $q$.

The plane automorphism preserves every regional algebra onto itself. Transport a representation by precomposition with its inverse, using the induced identification of the two vacuum GNS representations. Restriction to each cone complement, transportability and bounded intertwiners are preserved in both directions. Localized maps and transporters are conjugated by the same identification. Composition for fusion, products of transporters for exchange and the conjugate equations are carried over unchanged. No cone moves or reverses orientation. This comparison requires no claim about the classification of sectors of an arbitrary model.

Conversely a mismatch in (5) prevents any unitary comparison of the full projectors at that size, even with product pins. At a fixed thick size with $m\mid A$ the same dual-tree construction gives an on-site comparison. Thus in the fixed lattice units the least square enlargement for comparison with the flat model is exactly the positive integer with prime valuations $\lceil v_\ell(m)/2\rceil$. For example an element of order four needs only a doubling of both periods. The cause is total area.

There cannot be fixed permutations $\sigma,\tau$ of a common finite label set giving
$f_z(M_1 M_2)=|\operatorname{Fix}(\sigma^{M_1})\cap\operatorname{Fix}(\tau^{M_2})|$
for every sufficiently large rectangle when $m>1$. Take both sides common multiples of the two orders and $m$ to see that the set has size $|\mathcal Y|$. Hold the second such side fixed and vary the first through consecutive large values. Full rank forces $\sigma$ to be identity, and interchanging the roles forces $\tau$ to be identity. Large sides both congruent to one modulo $m$ contradict (5). This disproves that stronger counting rule. It does not contradict PC-91410.

### 7.4. Examples of any order

For any $m\ge2$ take triples modulo $m$ with multiplication

$$
 (a,b,c)(a',b',c')=(a+a',b+b',c+c'+ab').
$$

These are upper unitriangular three-by-three matrices with off-diagonal entries $a,b,c$ in positions $12,23,13$. The first two coordinate generators have commutator $z=(0,0,1)$ of order $m$. No field assumption is needed. For $m=2$ the group has order eight, two central singleton classes and three noncentral classes of size two. Each noncentral centralizer is abelian of order four, as its first two coordinates lie on one line. Hence $|\mathcal Y|=2\cdot5+3\cdot4=22$. In each central $k$ class precisely the three noncentral classes of $a$ are fixed under multiplication by $z$ (conjugation can shift the last coordinate of any noncentral element by one). In each noncentral $k$ class no singleton of the abelian centralizer is fixed. The odd-area rank is therefore six. The two possible rectangular ranks are 6 and 22 even though a single periodic depth-one circuit suffices on all enlarged square sizes.

### 7.5. Ordinary string-net representative in the same on-site dimension

We spell out the flat comparison rather than assume a general classification. The gauge/string-net correspondence is familiar. The useful choice here is a diagonal edge that makes the change of variables on-site.

Use the four-leg square convention of Bols and Kjær II, Section 2.1, also specified in D. Lin, Section 11. For the strict pointed input $\mathrm{Vec}_G$ the spin at the dual vertex has an orthonormal basis of tuples $(a,b,c,d)$ with $ab=cd$. Its left and bottom labels are incoming, its top and right labels outgoing. Each allowed morphism space is one-dimensional. Place the dual vertex at the center of the square anchored at $v$. The following basis permutation from the original site is unitary:

$$
 (H,V,T)\ \longmapsto\ (a,b,c,d)=(V^{-1},H,V^{-1}T,T^{-1}H).
 \tag{6}
$$

Indeed $V=a^{-1}$, $H=b$, $T=a^{-1}c$, and the last entry is forced. Edge matches $d_v=a_{v+e_1}$ and $c_v=b_{v+e_2}$ are exactly the two flat triangle tests. The dual registration is a translation by half a cell in both coordinates.

On the matched subspace the four successive directed labels going counterclockwise around the primal square starting at its northwest corner are $a,b,d^{-1},c^{-1}$. At a corner, write the two consecutive labels (ending and starting at that corner) as $U,W$. The gauge action there replaces them by $Ug^{-1},gW$. This is the pointed loop insertion about that primal vertex. In detail, resolving a loop of label $g$ between two such consecutive legs inserts the ordered pair $g^{-1},g$ into their product. Fusing the adjacent factors gives $Ug^{-1},gW$, with coefficient one since the associator, evaluation on inverse labels and the unit coupon entries are one. On the shared edge the neighboring word reads the inverse in the opposite direction and gives exactly the inverse updated label. Choosing the other loop orientation replaces $g$ throughout by $g^{-1}$. Equivalently the four updates of $(a,b,c,d)$ at the southwest, southeast, northeast and northwest corners respectively are

$$
 (ag^{-1},gb,c,d),\quad(a,bg^{-1},c,dg^{-1}),\quad
 (a,b,cg^{-1},gd),\quad(ga,b,gc,d).
$$

These also follow by substituting the gauge action in (6). All simple dimensions are one, so the regular loop average has the star normalization $1/|G|$. The ordinary face projection vanishes on a mismatch on its boundary. Matching is required anyway in the whole passing space, so the comparison works in both directions, without implying equality of the Hamiltonians off that space. On every matched neighborhood the same identities turn the star condition into the ordinary face condition. Thus on the plane each passing state goes to a passing state, in both directions. In particular the specified vacua correspond. Equation (6) composed with the inverse central edge shifts is a single on-site layer. Section 7.3 thus applies to this ordinary representative with no extra ancillary spins.

**Sector input and scope.** For the sector count in this example we use known ordinary-model results linked in the [source guide](README.md#sources-and-scope). Bols and Kjær I, Definition 2.2 and Theorem 2.3, give the irreducible classes indexed by simples of $Z(\mathrm{Vec}_G)$. Testing on every cone or on every cone complement gives the same selection here by using the complementary opening and slightly shifted cones to handle boundary rays. A smaller region inherits the unitary identification from a larger one. With all bounded arrows simplicity is irreducibility. For conjugates we use the explicit family in Bols and Kjær II, Remark 2.10 and Sections 4–7. That remark states the center equivalence for the subcategory generated by their explicit representatives without a duality hypothesis. It supplies conjugate maps for those representatives, and Part I exhausts the irreducible classes. We do not apply Part II's Theorem 1.1 without its bounded-spread Haag-duality assumption. The present use of the explicit-family result is an external input. The enumerations (4)–(5), local tests and unitary changes of variables do not depend on it.

For clarity, a central object of $\mathrm{Vec}_G$ is a $G$-graded space with an action carrying each fiber to the conjugated fiber. Indeed moving a homogeneous label through a simple group label forces that conjugation by degree matching, and the half-braiding identity gives the action law (use inverses to convert a right action to a left one). A simple system is supported on one conjugacy orbit, with an irreducible action of the stabilizer on one fiber. Conversely transporting that fiber over cosets recovers the system, with subobjects determined by stabilizer-invariant subspaces. Each stabilizer has as many complex irreducibles as conjugacy classes, by the two bases of its group algebra center. This gives exactly $|\mathcal Y|$ simples. Thus the area-divisibility rule in this family also tests equality to the simple-sector count. A choice of exchange convention does not affect this count, and our on-site map preserves counterclockwise exchange itself.
