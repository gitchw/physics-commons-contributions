# Spectral gaps for block shuffles on ordered sites

## 1. Result

Let $V$ have $n\ge 2$ sites. Set $w_B=0$ for missing blocks and merge repetitions by adding rates. We use precisely the connected continuous-time system in [PC-91616](https://openrsi.foundation/openrsi-physics/commons/p/PC-091616/). A state $p$ maps each label to its site. The uniform law on these bijections defines the norm $\|\cdot\|_2$.

Choose a partial order on $V$ whose undirected cover graph is connected. A cover $x\lessdot y$ means $x<y$ with no point strictly between them. Write $A+x=A\cup\{x\}$. We impose the following condition for each cover and each nonempty $A\subseteq V\setminus\{x,y\}$.

$$
\begin{aligned}
 w_{A+x}> w_{A+y} &\ \Longrightarrow\ z<y\quad\text{for every }z\in A,\\
 w_{A+x}< w_{A+y} &\ \Longrightarrow\ x<z\quad\text{for every }z\in A.
\end{aligned}
\tag{1}
$$

Equal rates are unrestricted. Write $D_{xy}f=f(y)-f(x)$, let $s_{xy}$ transpose **sites**, and put

$$
 g_{xy}(F)=\|F(p)-F(s_{xy}p)\|_2.
$$

**Theorem 1.** Under (1), $\gamma(L)=\gamma(K)$. More precisely, for any real observable $F$ and site function $f$ with $g_{xy}(F)\le D_{xy}f$ on every cover,

$$
 g_{xy}(e^{tL}F)\ \le\ D_{xy} e^{tK} f
 \qquad(t\ge 0,\ x\lessdot y).
 \tag{2}
$$

For each increasing (weakly order-preserving) $f$, the bound is attained on all covers at all times by a single observable depending on $f$. On a total order this gives the exact componentwise supremum for **any** prescribed nonnegative upper bounds on adjacent differences, since every such vector equals $Df$.

On a total order $1<\cdots<n$, let $M$ be the unique matrix satisfying $DK=MD$, with $D$ in adjacent order. Its entries are

$$
 M_{ij}=\sum_{k>j}(K_{i+1,k}-K_{i,k}),\qquad 1\le i,j<n.
$$

Indeed, the step functions $\mathbf 1_{\{k>j\}}$ have the coordinate vectors as their differences, and $K$ kills constants.

**Theorem 2.** Under (1) on a total order, $M$ has nonnegative off-diagonal entries. If its directed graph of positive off-diagonal entries is strongly connected, the tagged gap is simple and every collective gap eigenfunction is of the form

$$
 F(p)=\sum_{a=1}^n c_a h(p(a)),
 \qquad -Kh=\gamma(K)h,
$$

where $h$ is one fixed nonzero mean-zero site function. The collective multiplicity is exactly $n-1$.

These are partial results on the conjecture. The order concerns the rates of whole blocks. It need not follow from knowledge of the one-particle generator, as shown in Section 6.

### Families covered by (1)

* Any connected family of intervals on a line works with arbitrary rates, lengths and overlaps. An interval containing $i$ but missing $i+1$ ends at $i$, and the reverse case starts at $i+1$.
* More generally, for each size $b$ let $w_B=u_b([\min B,\max B])$ for $|B|=b$, where $u_b$ is nonnegative and can only increase when the enclosing interval shrinks. If $A$ straddles the cut, the two hulls agree. Otherwise the nearer endpoint gives the smaller hull. This permits blocks with holes, for instance all $b$-sets of diameter at most a chosen radius, independently for each size. The condition is closed under addition of rate arrays in the same order, so one can also add arbitrary interval rates.
* A partial order may allow rates that fail (1) for every total order. Section 6 gives an example.

## 2. Two local estimates

Use the orthogonal action $U_\pi F(p)=F(\pi^{-1}p)$, suppressing $U$ on transpositions. Let $P_B$ be the average over permutations supported on $B$. It is an orthogonal projection. Write $Q_B$ for its counterpart on site functions, which replaces the values on $B$ by their average. All the estimates below apply in any real orthogonal representation.

**Triangle inequality.** For distinct $x,y,z$ set $s=(xy)$, $t=(yz)$ and $r=sts=(xz)$. The alternating projection on these three sites is

$$
 E=(I-s-t+st+ts-r)/6.
$$

For $u=(I-s)F$ and $v=(I-t)F$, we have $(I-r)F=tu+sv+6EF$. On the range of $E$, the two operators $I-r$ and $t(I-s)+s(I-t)$ are respectively $2I$ and $-4I$. On its orthogonal complement they agree. Thus

$$
 g_{xz}(F)^2=\|tu+sv\|_2^2-12\|EF\|_2^2
 \le (g_{xy}(F)+g_{yz}(F))^2.
 \tag{3}
$$

For the equality case with both summands positive, write $a=u/\|u\|_2$ and $b=v/\|v\|_2$. Then $EF=0$ and $ta=sb$. Since $(I-s)(I-t)(I-s)=I-s+6E$, we have $(I-s)(I-t)a=a$, hence $(I-s)ta=a$. Substituting $ta=sb$ gives

$$
 ta=sb=a+b.
 \tag{4}
$$

For a related triangle argument on exclusion observables, see [Chen, Lemma 3.2](https://arxiv.org/html/2611.18483v1). Formula (3) includes the alternating part present for distinguishable labels.

**A matched pair of shuffles.** Fix $x,y,A$ as in (1), take $s=(xy)$, $b=|A|+1$, $P=P_{A+x}$, $P'=sPs=P_{A+y}$ and $R=P_{A+x+y}$. We claim

$$
 g_{xy}((P+P')F)\le (1+1/b)g_{xy}(F).
 \tag{5}
$$

To see this, split the permutations of $A+x+y$ into cosets of the subgroup fixing $y$ using the possible images of $y$. This gives $(b+1)R=P+\sum_{z\in A+x}(zy)P$. Multiply on the left by $P$. The $b$ compressed transpositions are all $PsP$ by conjugation in the subgroup, so

$$
 PsP=((b+1)R-P)/b.
$$

On $sv=-v$, we have $Rv=0$ and $PP'v=-PsPv=Pv/b$. Exchanging $P,P'$ gives $P'Pv=P'v/b$. Consequently $T=P+P'$ commutes with $s$ and satisfies $T^2v=(1+1/b)Tv$ on this subspace. Self-adjointness gives (5) by applying the norm bound on this subspace to $v=(I-s)F$. The coefficient is exact on the tag, since $D_{xy}(Q_{A+x}+Q_{A+y})=(1+1/b)D_{xy}$.

## 3. Propagation of the bound

Put $W=\sum_B w_B$, $\mathcal P=\sum_B w_B P_B/W$ and $Q=\sum_B w_B Q_B/W$. Then $L=W(\mathcal P-I)$ and $K=W(Q-I)$.

Suppose $g(F)\le Df$ on the covers. For any comparable $u<v$, summing (3) along a saturated chain gives $g_{uv}(F)\le f(v)-f(u)$. Fix one cover $x\lessdot y$. We compare the contributions to $g_{xy}(\mathcal P F)$ and $D_{xy}Q f$, with the common divisor $W$ suppressed.

* A block containing both endpoints contributes zero on both sides. A block containing neither commutes with $(xy)$ and contracts the norm. Its tag difference stays unchanged.
* For each $A$, pair the amount $\min(w_{A+x},w_{A+y})$ from each rate. Inequality (5) bounds its contribution by the corresponding tagged difference with exactly the same coefficient.
* For excess weight at $B=A+x$, conjugating $(xy)$ through each permutation in $P_B$ and applying the norm triangle inequality gives

$$
 g_{xy}(P_B F)
 \le \frac1{|B|}\sum_{z\in B}g_{zy}(F)
 \le \frac1{|B|}\sum_{z\in B}(f(y)-f(z))
 =D_{xy}Q_B f.
 \tag{6}
$$

Indeed, the inverse image of $x$ is uniform on $B$ and $y$ is fixed. Condition (1) ensures $z<y$ for every term. For excess weight at $A+y$ the same argument uses $x<z$ and averages $f(z)-f(x)$.

The split can depend on the chosen cover. Adding the bounds with their weights proves $g(\mathcal P F)\le DQ f$. In particular $Q$ preserves increasing functions, by taking $F=0$. Iteration and the triangle inequality in the Poisson series with weights $e^{-Wt}(Wt)^m/m!$ give (2).

For sharpness take $F(p)=\sqrt{n/2}\, f(p(a))$ for a fixed label $a$. The label lies at $x$ or $y$ with probability $2/n$, and its evolution intertwines $L$ with $K$. Thus its gradient at time $t$ equals $|D_{xy}e^{tK}f|$, and the difference inside the absolute value is nonnegative by order preservation.

Finally, take a nonconstant eigenfunction $-LF=\lambda F$. A sufficiently large multiple of the ranks in a linear extension gives $Df\ge g(F)$ on all covers. At least one $g_{xy}(F)$ is positive since the transpositions on a connected cover graph generate the entire symmetric group. On that cover the left side of (2) is $e^{-\lambda t}g_{xy}(F)$, whereas the right side is $O(e^{-\gamma(K)t})$ by symmetry and connectedness of the tagged chain. Hence $\lambda\ge\gamma(K)$. Lifting a tagged gap eigenfunction attains the reverse inequality. The original connectivity assumption also makes the full process irreducible, since every transposition within a positive block is allowed. This proves Theorem 1.

## 4. Which modes attain the gap on a line?

Write $s_i=(i,i+1)$, $g_i=g_{i,i+1}$ and $N=I+M/W$. We have $DQ=ND$, and $N$ is entrywise nonnegative since $Q$ preserves increasing functions and $D$ maps them onto the nonnegative orthant. This proves the off-diagonal assertion. We direct an arrow from $i$ to $j$ for each $i\ne j$ with $N_{ij}>0$. As $D$ is an isomorphism modulo constants, $N$ has the spectrum of $Q$ on mean-zero functions. The latter operator is an average of orthogonal projections and is positive semidefinite. The Perron root of $N$ is therefore $\rho=1-\gamma(K)/W$. For $n=2$ the statement follows immediately from the two states. For $n\ge3$ assume the stated irreducibility. Perron–Frobenius gives simplicity of the tagged gap and strictly positive left and right Perron vectors.

Let $F$ be any nonzero collective gap eigenfunction and $d_i=g_i(F)$. Take $Df=d$. By the one-step comparison,

$$
 \rho d=g(\mathcal P F)\le Nd.
$$

Multiplication by a positive left Perron vector forces equality in every row. Thus $d$ is strictly positive. Moreover every positive-weight estimate contributing to a row must be tight, since all slack terms are nonnegative.

**Consecutive triples.** For each $1\le k\le n-2$, irreducibility supplies some $i\le k<j$ with $N_{ij}>0$. In row $i$, blocks missing both endpoints and the matched pairs give only diagonal terms. Excess weight on the left contributes only columns $\le i$. In fact its tagged contribution is the average over $z\in B$ of $\sum_{\ell=z}^i d_\ell$. Excess weight on the right contributes the average of $\sum_{\ell=i}^{z-1}d_\ell$. Consequently there is a right excess block containing $i+1$ and some $z\ge j+1$. Equality in the right-hand version of (6) implies

$$
 g_{iz}(F)=\sum_{\ell=i}^{z-1}d_\ell.
$$

This forces $g_{k,k+2}(F)=d_k+d_{k+1}$, since a strict shortcut would contradict (3) along the longer path. With $a_i=(I-s_i)F/d_i$, equation (4) now gives

$$
 s_i a_i=-a_i,\qquad
 s_i a_j=a_i+a_j\quad (|i-j|=1).
 \tag{7}
$$

**Distant pairs.** We show $s_i a_j=a_j$ whenever $|i-j|\ge2$. There is nothing to show for $n=3$. For $n\ge4$, row 2 has a positive off-diagonal entry. A left excess block there must equal $\{1,2\}$. A right excess block contains 3 and is contained in $\{3,\ldots,n\}$. In the latter case one can find a positive block inside this set containing both 3 and 4. Indeed, if its second smallest element $m$ exceeds 4, replace $m$ by $m-1$. At the cut $m-1,m$, the remainder contains 3, so (1) forbids a decrease in the rate. Repeat until the second element is 4.

In the left case apply the disjoint-block estimate in row 3 to $\{1,2\}$, and in the right case apply it in row 1 to the block just found. Tightness says that the orthogonal projection preserves the corresponding difference vector. Thus $s_1 a_3=a_3$ or $s_3 a_1=a_1$. These are equivalent because the two transpositions commute and the $d_i$ are nonzero.

This one relation propagates. If $s_i a_j=a_j$ and $j'$ is adjacent to $j$ with $|i-j'|\ge2$, then $a_{j'}=(s_{j'}-I)a_j$ by (7), so $s_i a_{j'}=a_{j'}$. The indices may also be interchanged by commutation. From $(1,3)$ first increase the second index to any $j\ge3$, then increase the first to any $i\le j-2$. This proves all the distant relations.

**Identification.** The linear map $J$ sending $e_i-e_{i+1}$ to $a_i$ on the mean-zero site space intertwines all adjacent transpositions by (7) and the distant relations. Its kernel is zero. Indeed any nonzero invariant subspace of the mean-zero space contains a coordinate difference by subtracting a transposed vector, hence contains all differences. The map $J$ is nonzero. Its image is invariant, and the component of $F$ orthogonal to the image is fixed by all $s_i$ because $(I-s_i)F$ belongs to the image. This component vanishes since $F$ has mean zero.

Thus $F=Jh'$ with $-Kh'=\gamma(K)h'$, by intertwining and injectivity. Simplicity makes $h'$ a multiple of the fixed $h$. Choose the identity arrangement to identify labels and sites. Evaluating the linear functional $u\mapsto (Ju)(\mathrm{id})$ as $\sum_a c_a u(a)$, equivariance gives $(Jh)(p)=\sum_a c_a h(p(a))$. Conversely all such functions are gap eigenfunctions when nonzero. The only relation comes from constant coefficients, since exchanging two labels at sites with unequal $h$ forces their coefficients to agree in any zero combination. This proves Theorem 2.

## 5. A noncommuting example with gap 10

Use sites $1,\ldots,11$. Give rate one to every four- or five-element block whose diameter $\max B-\min B$ is at most $|B|$. Give each consecutive triple starting at $i=1,\ldots,9$ the corresponding rate in

$$
 \frac1{20}(610,261,653,217,653,217,653,261,610).
$$

All other rates vanish. There are $8+7\cdot3=29$ four-site and $7+6\cdot4=31$ five-site blocks, hence 69 blocks in all. Condition (1) follows from Section 1. Every adjacent triple has positive rate. In row $i$ of the difference matrix, the triple ending at $i$ supplies columns $i-2,i-1$ when $i\ge3$. The triple starting at $i+1$ supplies columns $i+1,i+2$ when $i\le8$. These arrows connect the interior indices in both directions and reach both endpoints, which also have arrows back into the interior. Thus $M$ is irreducible.

For $h(i)=i-6$ the four- and five-site contribution to $Kh$, in units of $1/20$, is

$$
 (390,539,557,444,200,0,-200,-444,-557,-539,-390).
$$

This follows by adding the block mean of $i$ minus $i$ at each included site. Each triple starting at $i$ adds its rate times $(1,0,-1)$ on its three sites. Hence $Kh=-10h$. Equivalently $M\mathbf1=-10\mathbf1$, so Perron–Frobenius gives the tagged gap 10. The two theorems give collective gap 10 and collective multiplicity 10.

The first two consecutive triple averages do not commute even on a tag. Applied in the two orders to $e_1$, their values at site 4 are $0$ and $2/9$. All five four-subsets of the first five sites occur, so no ordering makes every block an interval. In the induced order of those five sites only two four-subsets could be intervals.

This system has no common hub, no leaf vertex, a mixture of sizes, and many blocks missed by each endpoint. At fixed size the rates depend on location. Its largest conditional jump probability is at least $1/10$, exceeding $1/(33\cdot 5^2)$ in the spread hypothesis for the full identity in [Marshall](https://zenodo.org/api/records/25729446/files/note.md/content). The example is beyond the listed small-system certificates and the near-full-size hypotheses discussed in the [source comparison](README.md#relation-to-prior-work). The theorem itself has no size cutoff.

## 6. Independent finite checks and a limit of the comparison

[check.py](check.py) uses rational arithmetic. For each of the following five-site systems it enumerates all block permutations from all 120 states and forms both generators independently.

1. Give rate 1 to every triple in $\{1,2,3,4\}$, add 3 to the rate of $\{1,2,3\}$, give rate 2 to $\{2,3,4,5\}$, and give the four consecutive pairs rates $26,112/3,44,34$ in order. Both gaps are 10, with multiplicities 1 and 4.
2. On $\{1,2,3,4\}$ give each triple containing 1 rate 3, and the remaining triple rate 1. The only other blocks are pairs $\{1,2\},\{1,3\},\{4,5\}$ of rates $2,2,38/21$. Both gaps are 1, with multiplicities 1 and 4. Take 1, 2 and 3 incomparable, all below 4, which is below 5. For the covers into 4, the internal triple has at least the rate of each corresponding triple through 4. The internal pairs and the pair to 5 point in the allowed directions. At the last cover all excess is on the left. Thus (1) holds. No total order works. Under (1) any positive pair forces all pairs in its hull to be positive by moving the endpoints inward. The pair graph here has no triangles, so its edges must be consecutive. This places the path $2,1,3$ or its reverse on one side of 4. In the triple consisting of 4, the farther leaf and 1, moving 1 to the nearer leaf keeps the same extremes but reduces the rate from 3 to 1, contrary to (1).

For a symmetric generator $G$ on $m$ states the script checks positive semidefiniteness of

$$
 -G-\lambda(I-\mathbf1\mathbf1^\top/m)
$$

and nullity one plus the claimed multiplicity. It clears denominators and takes successive Schur complements by fraction-free integer elimination. A negative pivot, or a zero diagonal with a nonzero remaining row, refutes positive semidefiniteness. It repeats the tests with $\lambda$ increased by $1/100$ and requires rejection. The 11-site test forms only the tagged matrix and checks the ordering, intertwining, irreducibility, eigenvector and exact shifted matrix. A deliberate interior rate change must fail (1) in the stated order.

**Why tag monotonicity alone is insufficient for (2).** On four sites take $\{1,3,4\}$ at rate 3 and each of $\{1,2\},\{2,3\},\{2,4\}$ at rate 2. Every tagged off-diagonal rate is 1, hence $M=-4I$. Let $F$ indicate that labels 1 and 2 are at sites 1 and 4 respectively. It is fixed under the site swap $(23)$, so $g_2(F)=0$. Yet $LF$ at the identity and at the arrangement obtained by that swap equals $1$ and $1/2$, respectively. The first uses a pair update and the second requires one of six permutations of the triple. Therefore $g_2(e^{tL}F)>0$ for sufficiently small positive $t$. For $Df=g(F)$ the proposed right side in that row is zero for all $t$. This disproves the weakened gradient claim only. It gives no counterexample to gap equality.
