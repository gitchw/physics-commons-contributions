# Seven excess measurements cannot suffice

## Result

**Theorem.** If a subset of the nonzero labels in the four-qubit Pauli space spans every maximal commuting subspace by its intersection with that subspace, it contains at least **76 nonzero labels**. Consequently, with the identity included,

$$
  \boxed{77\le m(4)\le88}.
$$

The new exclusion is 75 nonidentity labels, or 76 measurements in the convention of [PC-91375](https://openrsi.foundation/openrsi-physics/commons/p/PC-091375/). Smaller sets can be enlarged. The upper bound and the previous lower bound 76 are Huai-Ming Yu's [PCR-13710](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13710/). This is partial progress. In particular, the question about 87 measurements remains open.

The argument uses Yu's three-qubit reduction and his exclusion of 36 commuting measurements at an omitted point. The new ingredients are the distribution of the excess over the 15 hyperplanes of a basis, more detailed incidence information at a minimum three-qubit set, and an obstruction to extending a particular 25-point restriction. Section 3 is a finite computation. The rest of the new exclusion is analytic.

## 1. Why a spanning obstruction suffices

As in Yu's [proposal, §§1–2](https://github.com/hmyuuu/OP/blob/e3c79cdba44c3735e6a37274daded9e65d5fefb2/proposals/op-0084-four-qubit-pauli-pure-state-tomography/sources.md) and [proof, §1](https://github.com/hmyuuu/OP/blob/dab4bc1ee33d34ffa984d5e5d7ebe18cc5ec0852/problems/op-0084-four-qubit-pauli-pure-state-tomography/proof.md), labels are vectors in $V=\mathbb F_2^8$ with alternating form
$[(x,z),(x',z')]=x\cdot z'+z\cdot x'$. We take Hermitian Pauli representatives. Commutation means vanishing bracket and multiplication adds labels up to a scalar phase. Write $S$ for the measured **nonzero** labels.

A normalized state determines a rank-one projector, unchanged precisely by global phase. Equal measured averages for two different projectors put their nonzero traceless Hermitian difference in the real span of the omitted Paulis, by trace orthogonality. Its rank is two since the rank is at most two and the trace vanishes. Conversely a rank-two Hermitian element of that span has eigenvalues $\lambda,-\lambda$ off its kernel, so its eigenprojectors give an indistinguishable pair.

Call a maximal totally isotropic subspace a *group* and its nonzero vectors *points*. If $S\cap L$ does not span a group $L$, choose a nonzero binary linear functional on $L$ vanishing on $S\cap L$. For a basis of $L$ choose four commuting Pauli generators. For each joint sign choice take the product of the four signed spectral factors $(I\pm P)/2$. The product is a projector of trace one since only the empty product has nonzero trace. Flip the generator signs according to the functional. The joint projectors are orthogonal, Pauli product signs cancel in comparing their averages, and every label outside $L=L^\perp$ anticommutes with a generator, giving zero expectation in both. This supplies an actual rank-two kernel witness. No exceptional pure states can be discarded. We use only necessity of spanning. The resource counted is individual Pauli averages, as also emphasized in [Qian's review #16466](https://github.com/OpenRSI-Foundation/physics-commons/issues/16466).

Suppose henceforth that $|S|=75$ and every group is spanned.

## 2. Counts at points, lines and bases

A group has dimension four. A *line* is a two-dimensional isotropic space with three points. For a point $a$ write $f(a)=[a\in S]$, $M(a)=|S\cap a^\perp|$ (including $a$ if selected), and put

$$
 e_L=|S\cap L|-4,\qquad u(a)=M(a)+8f(a)-36 .
$$

Every $e_L$ is nonnegative. Groups through an isotropic space of dimension $k$ correspond to maximal isotropic spaces of its symplectic quotient of dimension $2(4-k)$. Their numbers for $k=0,1,2,3$ are $2295,135,15,3$. Indeed in dimension $2n$ counting incidences with points gives the recurrence $g_n=(2^n+1)g_{n-1}$ from $g_0=1$.

Counting selected points in these groups gives

$$
 \sum_{L\ni a}e_L=15u(a),\qquad
 h(K)=\frac13\sum_{L\supset K} e_L
       = |S\cap K^\perp|+4|S\cap K|-20
       =\frac{\sum_{a\in K\setminus\{0\}}u(a)-7}{2}. \tag{1}
$$

For the last equality each selected vector is orthogonal to one or three points of $K$, so the sum of their $M$ values is $75+2|S\cap K^\perp|$. We write $h(a,b)$ for $h(\langle a,b\rangle)$.

Use the quotient $W=a^\perp/\langle a\rangle$. On each nonzero $q\in W$ let $x_q$ be the number of selected lifts, from 0 to 2, and $R$ their support. Only **commuting** pairs of lifts are counted here. The image of each spanning intersection spans the corresponding three-dimensional group (plane) in $W$, so $R$ spans every plane by intersection. This is the reduction in [Yu, §3](https://github.com/hmyuuu/OP/blob/dab4bc1ee33d34ffa984d5e5d7ebe18cc5ec0852/problems/op-0084-four-qubit-pauli-pure-state-tomography/proof.md). For the line represented by $q$, (1) gives

$$
 h_a(q)=\sum_{r\ne0,\ [r,q]=0}x_r+4x_q+5f(a)-20 . \tag{2}
$$

By Yu's Lemma 5, $u(a)\ge1$ when $a$ is omitted. Its hypotheses hold because all the four-dimensional intersections span and $M(a)$ is precisely Yu's $N(a)$ for omitted $a$. That lemma rules out the equality case using binary lifting equations for 36 selected points. For selected $a$, $u(a)=\sum x_q-27\ge3$ by the three-qubit bound below.

Call $L$ *tight* if $e_L=0$. Such a group exists since the average intersection size is $75/17<5$. Write its four selected basis points as coordinates $1,2,4,8$ in binary notation, with addition by exclusive OR. For each nonzero functional $\alpha$ on $L$ define $v_\alpha$ to be the sum of the two excesses for the other groups through $\ker\alpha$. Then

$$
 \sum_{\alpha\ne0}v_\alpha=7,\quad
 u(a)=\sum_{\alpha(a)=0}v_\alpha,\quad
 h(K)=\sum_{\alpha|_K=0}v_\alpha
 \quad (0\ne a\in L,\ K\subset L). \tag{3}
$$

Indeed every selected vector outside $L$ belongs to exactly one of these 30 neighboring groups, determined by its bracket on $L$ and its span with the kernel. For $w$ nonzero coordinates of $\alpha$ the two groups contain $2(4-w)$ selected points of $L$ in total, hence contain $2w+v_\alpha$ outside. Each coordinate occurs in eight functionals, so the sum of weights is 32, leaving $75-4-64=7$. Restricting to the seven kernels through $a$, the weight sum is $16-4f(a)$: each coordinate contributes four unless the functional is forced to have zero there. The selected count outside $L$ in $a^\perp$ is $M(a)-4$, giving the second identity. For $K$, the three nonzero functionals vanishing on it have total weight $8-2|S\cap K|$, so the third follows by counting the $|S\cap K^\perp|-4$ outside points and applying (1). We regard $v$ as a multiset of seven nonzero functionals, counting repetitions.

## 3. The finite three-qubit input

We use the following refinement of [Yu, Lemma 4](https://github.com/hmyuuu/OP/blob/dab4bc1ee33d34ffa984d5e5d7ebe18cc5ec0852/problems/op-0084-four-qubit-pauli-pure-state-tomography/proof.md). For a spanning $R$ in the six-dimensional label space put
$d(q)=|\{r\in R\setminus\{q\}:[r,q]=0\}|$ for $q\in R$, and call $q$ low if $d(q)=10$.

* Yu's bounds used here are $|R|\ge30$ and the existence of a low point at size 31 (degree cannot be smaller by the 15 planes through a point, each needing two further points counted three times each).
* At size 30 there are six low points. They pairwise anticommute, and every point of $R$ anticommutes with at least one low point.
* At size 30 each plane with exactly three selected points contains exactly one low point. There is a plane whose three degrees are $(10,11,11)$, and none with degrees $(10,13,13)$. In the $(10,11,11)$ case, if $c,d$ are the two degree-11 points, exactly 18 points of $R$ commute with $c+d$.

The last two bullets are the extra local data needed here. For clarity, the complete degree-triple census for **each** size-30 set is

| Sorted triple | Number of planes |
|---|---:|
| 10, 11, 11 | 6 |
| 10, 11, 13 | 24 |
| 10, 12, 12 | 12 |
| 10, 12, 13 | 48 |

**Exhaustion procedure.** The accompanying `check.py` verifies these statements independently. A set of at most 31 points meets some plane in exactly three points since the mean is at most $31/9$. These three form a basis, extendible to a symplectic basis (choose dual vectors, then add original basis vectors to cancel mutual pairings). Thus fix that plane as $x=0$ with selected $z=1,2,4$ in the three-bit encoding $(x,z)$.

For each $i=x\ne0$ choose an eight-bit mask of the $z$ values. The two other groups through the kernel of $i$ in the fixed plane have outer halves $i\cdot z=0,1$. Both must span with the selected kernel points. This costs at least $2\,\mathrm{wt}(i)$ entries in the mask, so the total budget above these minima is $31-3-24=4$. Sort the sizes of masks $1,2,4$ in nonincreasing order by simultaneous coordinate permutations. Under a symmetric binary matrix $B$, the shear $(x,z)\mapsto(x,z+Bx)$ preserves the bracket and fixes the plane pointwise. Choose its columns in order, minimizing each corresponding unit mask as an integer over translations still available. For columns $1,2,4$ the remaining shifts are respectively all multiples of $1,2,4$ below eight, since earlier entries of a symmetric column are fixed. Thus the individual minimality tests keep a representative of every orbit.

Spanning a binary three-dimensional plane is equivalent to hitting the four-point complement of every hyperplane. These blocks are exactly the sets $\{a,b,c,a+b+c\}$ from independent commuting triples. Discard already hit blocks. A block using just one nonzero $x$ class is handled by the two-group test above. Two or three distinct nonzero classes lie on a line $\{i,j,i+j\}$ because the four labels sum to zero. The program filters the final mask on each such line directly. For four distinct classes it maintains the bitset of unhit blocks. The recursion exhausts all masks within budget and accepts at a leaf only with that bitset empty. There are 11 surviving normalized sets of size 30, 317 of size 31, none smaller. These counts allow repeated orbits. Expanding the permutations and shears gives 720 and 24,600 sets, matching Yu. The program also tests the intersections directly.

## 4. Selected points must have excess at least five

If a selected $a$ has $u(a)=4$, there are 31 selected lifts. Either $|R|=31$ with no double or $|R|=30$ with one double. In the first case take a low point, and in the second take a low point anticommuting with the doubled point. It is singly lifted in both cases. For its selected lift $b$, (2) gives $h(a,b)=0$ since the commuting sum is 11. But $u(a)+u(b)+u(a+b)\ge4+3+1>7$, contrary to (1).

Now suppose a selected $a$ has $u(a)=3$. There are 30 distinct projections and (2) on $R$ reads $h_a(q)=d(q)-10$. Use a plane of type $(10,11,11)$ from §3. Its preimage is a tight group $L$ with basis $a,b,c,d$, in which $b$ lifts the low point. We have

$$
 h(a,b)=0,\quad h(a,c)=h(a,d)=1,\quad h(a,c+d)=3 .
$$

The last equality follows from the count 18 and the fact that the projected sum is outside $R$. By (1), $u(b)=3$ and $u(a+b)=1$. In (3) the three forms vanishing on $a$ all take value one on $b$. Since $h(a,c+d)=3$, each of the three forms has equal values on $c$ and $d$. Exactly one of the three vanishes on both, so $h(c,d)>0$.

For any selected point of excess three in this basis, exactly one of the other three has line value $h=0$ with it, by the unique low point in the corresponding three-point plane. Both $a$ and $b$ already have each other. Since $h(c,d)>0$, neither $c$ nor $d$ can have excess three. Excess four has been excluded. Therefore $u(c),u(d)\ge5$. Among the seven forms, two of the three vanishing on $a$ already take value one on both $c,d$. Thus all four remaining forms vanish on $c,d$. In particular all three vanishing on $b$ do so. We get $h(b,c)=h(b,d)=3$. The quotient at $b$ now has a plane of degrees $(10,13,13)$, impossible by §3. This proves $u\ge5$ on $S$.

## 5. An omitted point forced by a tight basis

In any tight basis, (3) now allows at most two ones in each of the four columns when the seven forms are written as rows. Their total weight is at most eight. It cannot be seven since then every row has weight one and the sum of all basis vectors has $u=0$. Hence one row has weight two and six have weight one. All column sums are two. Up to ordering of the basis the rows are

$$
 1,\ 2,\ 4,\ 4,\ 8,\ 8,\ 3
$$

in binary, where 3 is the sum of 1 and 2. Exactly the points $13,14,15$ have $u=1$, all omitted. In particular none is a sum of two basis points. For $a=13,14,15$ respectively, the number of selected $b$ in this basis with $h(a,b)=1$ is $3,3,2$. Indeed the unique row vanishing on $a$ is respectively $2,1,3$, and $h(a,b)=1$ exactly when that row also vanishes on $b$.

Fix $a=13$ in one tight group. From now on use its three-qubit quotient $W$, with the multiplicities $x$ of §2. They total 37. For each plane $P$ of $W$ put $e_P=\sum_{q\in P\setminus\{0\}}x_q-4$, the excess of its preimage. These nonnegative integers sum to 15. In fact each is at most one: each plane belongs to a spread, a partition of the 63 points into nine planes, on which the total excess is $37-9\cdot4=1$. To see this, on $\mathbb F_8^2$ use the bracket $\mathrm{Tr}_{8/2}(xy'+x'y)$. It is alternating and nondegenerate (the trace of one is one), and the nine field lines give a spread. Symplectic bases carry any one of these planes to a prescribed plane.

Write $h(q)=h_a(q)=\frac13\sum_{P\ni q}e_P$ on the 63 points. It is integral by (2). Then

$$
 \sum_q h(q)=35,\qquad
 \sum_{q\in P\setminus\{0\}} h(q)=3+8e_P,\qquad
 3\sum_q h(q)^2=15\cdot11 .
$$

The first formula counts the seven points per plane. In (2), a nonzero $r$ commutes with seven plane points if inside and three otherwise. This gives the middle formula $3\cdot37+8(4+e_P)-7\cdot20$. Sum that formula over the 15 positive planes for the last one. Any point on a tight plane has $h\le1$ by (3) at $u(a)=1$. A point on no tight plane has $h=5$ since it lies on 15 planes. As $\sum h(h-1)=20$, exactly one point $z$ has $h=5$. The positive planes are precisely those through $z$. Two distinct commuting points of $W$ share three planes, so $h(q)$ for $q\ne z$ is one when $[q,z]=0$ and zero otherwise. Every $q\ne z$ has $x_q\le1$: a double in a tight plane would express $a$ as a sum of two basis points there.

We claim $x_z=0$. Indeed $3\sum_q x_q h(q)=15\cdot5$, summing the selected counts over positive planes. The points of $h=1$ lie on exactly 12 tight planes each. Hence the number of incidences of their selected lifts with tight planes is $12(25-5x_z)$. Each of the 120 tight planes contributes at least two, and the plane used to choose $a$ contributes three. Thus $12(25-5x_z)>240$, proving the claim.

## 6. Why the 25-point restriction has no extension

Now $x$ is binary, with 25 points selected in $z^\perp$ and 12 outside. Here “selected” refers to $x$ in $W$. Split $W=\langle z,t\rangle\perp D$ with $[z,t]=1$ and $\dim D=4$. The 15 pairs $p,p+z$ for $p\in D\setminus\{0\}$ have multiplicities $y_p=x_p+x_{p+z}$. On each isotropic line of $D$ these sum to five because adjoining $z$ to that line gives a positive plane. Thus the values are $1,2,2$ on each such line. There are five singletons $p_1,\dots,p_5$, pairwise nonorthogonal. Their binary bracket matrix has zero diagonal and ones elsewhere, of rank four with kernel generated by the all-ones vector. They span $D$, sum to zero, and the ten pair sums are distinct and exhaust the other points.

Write the singleton lifts as $p_i+\delta_i z$. For $r\in D$ define

$$
 X_\lambda(r)=x_{t+r+\lambda z},\quad
 k(r)=X_0(r)+X_1(r),\quad c(r)=X_0(r)-X_1(r),\quad
 \beta(r)=\#\{i:[r,p_i]=\delta_i\}.
$$

Let $H_{rs}=(-1)^{[r,s]}$ on $D$. For $q=t+r+\lambda z$, we have $h(q)=0$. Among the 25 inside points, exactly $10+\beta(r)$ commute with $q$, one from each double and the indicated singletons. Among the 12 outside points the count is $6+(-1)^\lambda(Hc)(r)/2$ since $[t+r+\lambda z,t+s+\mu z]=[r,s]+\lambda+\mu$. Equation (2) becomes

$$
 16+\beta(r)+(-1)^\lambda(Hc)(r)/2+4X_\lambda(r)=20 .
$$

Adding and subtracting the two equations gives

$$
 \beta(r)+2k(r)=4,\qquad Hc=-4c. \tag{4}
$$

In particular $\beta(0)$ is even, so the vector $(1+\delta_i)_i$ has even weight over the binary field. The map $r\mapsto([r,p_i])_i$ has image the even-weight space by the rank and sum above. Choose $r_0$ with these prescribed bits. Replacing $t$ by $t+r_0$ and each $p\in D$ by $p+[r_0,p]z$ preserves the symplectic splitting, makes every $\delta_i=1$, and preserves (4) in the new coordinates by the same derivation.

Now $\beta$ equals $0,4,2$ respectively at zero, a singleton label, and a pair sum. Thus $c$ vanishes at zero and the five singleton labels, and equals $\pm1$ at every pair sum. Write $c_{ij}=c(p_i+p_j)$. The zero and singleton rows of (4) give $\sum_{i<j}c_{ij}=0$ and $\sum_{j\ne i} c_{ij}=0$ for each $i$ (extend symmetrically). Indeed the negative signs in singleton row $i$ occur precisely on pairs containing $i$. In row $p_i+p_j$ the negatives occur on pairs sharing exactly one index with $\{i,j\}$. Their coefficients sum to $-2c_{ij}$. Hence $(Hc)(p_i+p_j)=4c_{ij}$, contradicting (4).

This excludes 75 measured nonzero labels. By §1, every family of at most 76 Pauli averages including the identity has a pair of orthogonal pure states with identical data. Yu's 88-string integer certificate is used only for the other endpoint.
