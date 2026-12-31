# Two-sided symmetries of small exact qutrit unitary 2-designs

## 1. Result and comparison

Let $X$ consist of $N$ distinct points of $PU(3)$, each of mass $1/N$. Choose unitary representatives. Assume the average of conjugation by $U\otimes U$ agrees with the Haar average for **every** complex $9\times9$ matrix. Let

$$
G=\{([V],[W])\in PU(3)^2: [U]\mapsto[VUW^\dagger]\text{ permutes }X\}.
$$

**Theorem.** For $65\le N\le71$ the following are necessary conditions.

1. At $N=65,66,67$ the group $G$ is cyclic of order in $\{1,3,5\},\{1,2,3\},\{1,2\}$, respectively.
2. Every symmetry of prime order $p\ge5$ acts freely. Only $(N,p)=(65,5),(70,5),(70,7)$ can occur. In particular there is no order 13. Both factors must have simple spectrum. Up to the normalizations in Section 3 their exponent triples must be $(012,013)$ for $p=5$ and $(012,014)$ for $p=7$.
3. For prime order and **both factors nonidentity**, the number $f$ of projectively fixed gates must be among the entries below. A dash excludes the prime. An entry 0 allows a free action.

| $N$ | 2 | 3 | 5 | 7 |
|---|---|---|---|---|
| 65 | — | 2 | 0 | — |
| 66 | 0 | 0, 3 | — | — |
| 67 | 1 | — | — | — |
| 68 | 0, 2 | 2 | — | — |
| 69 | 1, 3 | 0, 3 | — | — |
| 70 | 0, 2, 4 | 1, 4, 7 | 0 | 0 |
| 71 | 1, 3, 5 | 2 | — | — |

At $N=68$ a nonidentity left translation and a nonidentity right translation cannot coexist.

This is a **partial result** for [PC-91331](https://openrsi.foundation/openrsi-physics/commons/p/PC-091331/). No entry asserts existence. All seven cardinalities remain undecided by this argument.

**Prior work.** Huai-Ming Yu's [proposal #12181](https://github.com/OpenRSI-Foundation/physics-commons/issues/12181) gives the translation count and a 72-gate example. Yu's [#13485](https://github.com/OpenRSI-Foundation/physics-commons/issues/13485) gives the overlap projection (T3 and Proposition 1), the one-sided theorem, and a two-sided multiplicity table (Theorem 5). We use those ideas and the one-sided conclusion that translations can only be involutions at 68 or 70. The hypotheses there are exactly the equal-weight, projectively distinct qutrit hypotheses above. In particular the exclusion of a **pure** translation at 66 in part 1 uses Yu's Theorem 4. The table here for two nonidentity factors has an independent derivation.

For comparison, Yu's two-sided count allowed order 13 at 65, order 7 at every size, and orders 2, 3, 5 and 7 at 67. The new steps are the fixed-point and orbit constraints, the certificates in Sections 4–6, and the group arguments in Section 7. The one-sided theorem is not claimed again. Fixed versions and reproduction instructions are in [README](README.md).

## 2. The projection and its compression to one orbit

Let $R(U)$ represent conjugation by $U$ on the real eight-dimensional space of traceless Hermitian matrices, using an orthonormal basis for the trace inner product. Its complexification is irreducible (an invariant subspace is an ideal of the simple complex Lie algebra of traceless matrices, by differentiation). By Schur orthogonality, $1$ and the $64$ functions $\sqrt8 R_{ij}$ are orthonormal under Haar measure. They are real. Their pair products are covered by the twirl, since its matrix entries give all monomials of bidegree $(2,2)$, and lower balanced degrees follow by inserting a unit column norm. Hence the same orthogonality holds on $X$. Under ordinary Euclidean coordinates on the gates, the corresponding projector and complement are

$$
P_{UW}=\frac{8|\operatorname{tr}(U^\dagger W)|^2-7}{N},\qquad Q=I-P.
$$

Indeed $\operatorname{tr}R(g)=|\operatorname{tr}g|^2-1$. Thus $r=N-65\ge0$ and $Q_{UU}=r/N$. By Cauchy–Schwarz $|Q_{UW}|\le r/N$, so for distinct gates the squared trace lies in $[(7-r)/8,(7+r)/8]$. In particular no two are orthogonal in the range considered. The entries of the squared-modulus matrix $M_{ij}=|U_{ij}|^2$ belong to the range of $P$ as functions of $U$.

The group acts faithfully. If a pair fixes every gate, then $R(V)R(U)=R(U)R(W)$ for all $U\in X$. The $R(U)$ span the full real matrix space by orthogonality. So $R(V)=R(W)$ is scalar. A conjugation fixes some nonzero traceless diagonal matrix in an eigenbasis, hence the scalar is 1. The kernel of conjugation consists of scalar unitaries. Thus $G$ is finite.

For a generator of prime order $p$ choose bases on the left and right independently, and scalar lifts with spectra $\zeta^{a_i},\zeta^{b_j}$, where $\zeta=\exp(2\pi i/p)$. The changes preserve the full twirl by Haar invariance. Let $m=(N-f)/p$. With indices modulo $p$, set

$$
d_k(a)=\#\{(i,j):a_i-a_j=k\}-[k=0],\qquad
A_k=[k=0]+\sum_j d_j(a)d_{j-k}(b).
$$

These are the multiplicities on the adjoint space and on the 65 functions, respectively. The latter follows from the two matrix indices, one contragredient. Permutation multiplicities are $m+f$ at zero and $m$ elsewhere. Thus $A_0\le m+f$ and $A_k\le m$ otherwise, as in Yu's Theorem 5. If $f>0$, the spectra agree up to shift, by intertwining at a fixed gate. If also $r>0$, then **$A_0<m+f$**. Indeed $Q$ commutes with the permutation, and the projection of a fixed coordinate vector has squared norm $r/N$ and is invariant.

For any free orbit take its gate $U$ and define

$$
h_j=\sum_{a_i-b_l=j}M_{il},\quad
z_k=\operatorname{tr}(U^\dagger V^k U W^{-k})=\sum_j h_j\zeta^{kj},
\quad c_s=\sum_j h_j h_{j-s}.
$$

Then $|z_k|^2$ is the discrete Fourier transform of $c$. On the unit Fourier vector of this orbit, extended by zeros, the quadratic form of $P$ equals $p(8c_s-7[s=0])/N$ by the circulant block formula. It is at most 1, with equality whenever the character is filled ($A_s$ equals its permutation multiplicity). In particular

$$
 c_s\le N/(8p) \quad (s\ne0). \tag{1}
$$

If all nontrivial characters are filled, $Q$ has invariant range. Its entries within each orbit then equal $r/N$, so

$$
 |z_k|^2=(72-N)/8\quad(1\le k<p). \tag{2}
$$

All averages of $M$ below use

$$
\mathbb E M_{ij}=1/3,\qquad
\mathbb E M_{ij}M_{kl}=
\begin{cases}
1/6 &(i,j)=(k,l),\\
1/12 &\text{just one index agrees},\\
1/8 &\text{neither agrees}.
\end{cases} \tag{3}
$$

A Haar column is uniform on the complex unit sphere, so its squared entries are uniform on the probability simplex (normalize three independent exponential variables). This gives the first two second-moment cases. Row and column sums give the last one. The design transfers all these averages.

## 3. Reducing the spectrum list

When $f>0$, translate a fixed gate to $I$ and diagonalize the common factor. Every other fixed gate commutes with it exactly. Indeed projective conjugation can only multiply it by a scalar, which is 1 since its trace is nonzero. For simple spectrum all fixed gates are diagonal. The variable $D=\sum_i M_{ii}$ has mean 1 and variance $1/4$ by (3), and equals 3 there. For multiplicity pattern $(2,1)$ put the simple eigenspace last. Then $B=M_{33}$ has mean $1/3$, variance $1/18$ and equals 1 there. Consequently

$$
 17f\le N\quad\text{(simple)},\qquad 9f\le N\quad\text{(repeated)}. \tag{4}
$$

Indeed the variance of a variable of mean $\mu$ taking value $v$ at $f$ points is at least $f(v-\mu)^2/(N-f)$ by Cauchy–Schwarz on the remainder. Faithfulness rules out $f=N$.

For $p\ge17$, $f=0$ would give $m\le4<A_0$. For $f>0$ the spectra match and $A_0\ge11$ (if $d_0=2$ the remaining six counts contribute at least six squares, otherwise $A_0\ge17$). Simple spectra give $m+f\le4+4$, repeated spectra give $m+f\le4+7<17$. This excludes those primes.

For the remaining enumeration take $p\le13$ with both factors nonidentity. Enumerate sorted triples modulo $p$ containing 0, excluding the all-zero triple. Independently shift and reorder each triple, multiply both by the same nonzero residue (change generator), and allow interchange by passing to $X^\dagger$. Inversion preserves the design since it takes the adjoint of the twirling operator. Keep the lexicographically least pair. Test $f=N\bmod p,N\bmod p+p,\ldots,N$, the multiplicities, the strict inequality at zero when applicable, the spectral match and (4). For $p\ge5$ the exhaustive intermediate list is as follows. Digits denote individual exponents.

| $p$ | triples | $(N,f)$ | $(A_0,\ldots,A_{(p-1)/2})$ |
|---|---|---|---|
| 5 | 012,012 | (68,3), (69,4) | 15,13,12 |
| 5 | 001,013 | (70,0) | 13,12,14 |
| 5 | 012,013 | (65,0), (70,0) | 13,13,13 |
| 7 | 013,013 | (65,2), (66,3) | 11,9,9,9 |
| 7 | 001,024 | (70,0) | 9,8,10,10 |
| 7 | 012,014 | (70,0) | 9,9,10,9 |
| 13 | 014,027 | (65,0) | 5,5,5,5,5,5,5 |

There is no row for 11. The enumeration uses only integer counts, implemented in `spectra` in [check.py](check.py). The additional filters for 2 and 3 are detailed below.

## 4. Orders two and three

For two involutions write both spectra as $(1,1,-1)$. Direct expansion gives $z_1=4B-1$. Here $(A_0,A_1)=(33,32)$.

* If $m=32$, then $f=N-64$. On the 64 free gates, (2) gives $4B-1=\pm\sqrt{(72-N)/8}$. With $k$ plus signs, the required first moment gives
$$
 (2k-64)\sqrt{(72-N)/8}=4(N/3-f)-64.
$$
The right side is nonzero. The root is irrational except at $N=70$, where the right side is nonintegral and the left side integral.
* If $N=66,f=0$, the trivial character is filled. The rank-one complement is $yy^T/66$ with signs $y$ reversing under the involution. Thus the paired overlap is 1, so $B$ is 0 or $1/2$. Its sum of 22 forces 44 entries of $1/2$ and 22 zeros, which is compatible with pairing. We retain this case and use the 22 zeros in Section 7.

For $p=3$ the repeated/repeated, repeated/simple and simple/simple multiplicities $(A_0,A_1,A_2)$ are $(25,20,20),(21,22,22),(23,21,21)$. Only the first type needs another test. Write both factors as $\operatorname{diag}(1,1,\zeta)$ after normalization. They match because the count requires $f>0$. The trace $z_1$ is $3B$, by expanding the two rank-one perturbations of the identity. For a free orbit, the overlap window and the nonnegativity of the invariant component of $Q$ give

$$
 (72-N)/72\le B^2\le (N-51)/144.
$$

In fact $r+2(7-8|z_1|^2)\ge0$ from the quadratic form on the constant vector of the three-cycle. The free gates have first two $B$ moments $\mu=(N/3-f)/(N-f)$ and $\nu=(N/6-f)/(N-f)$. With $l,u$ enclosing the possible values of $B$ we need

$$
 \nu-(l+u)\mu+lu\le0
$$

by averaging $(B-l)(B-u)$. Take $l$ rounded down to thousandths from the square root of the lower endpoint, and $u$ the next thousandth strictly above the square root of the upper one. Of the candidate pairs $(65,5),(66,6),(67,7),(68,5),(69,6),(70,4),(70,7),(71,5)$, only $(70,7)$ passes. Exact residuals appear in [check_output.txt](check_output.txt).

## 5. Large primes with free orbits

**Mixed spectra at 70.** Write $(x,y,z)$ for the last row of $M$. For $001,013$ modulo five, $h=(1-x+y,x,1-z,z,1-y)$. For $001,024$ modulo seven, $h=(1-x,x,0,1-z,z,1-y,y)$. The filled characters in the table give respectively

$$
 7/4=c_2=2-z^2-xy,\qquad
 5/4=c_3=1+xz+y^2 .
$$

Thus $z\le1/2$ in the first case and $y\le1/2$ in the second. In either case the variable $v$ in question has $\mathbb E[v(1/2-v)]=0$ by (3), hence takes only values 0 and $1/2$. It is constant along each orbit and has mean $1/3$, requiring $2m/3$ whole orbits with value $1/2$. Neither 14 nor 10 is divisible by 3.

**Order 13 at 65.** The six nonzero frequencies up to sign all give $8c_s=5$. Put

$$
 M=\begin{pmatrix}
 x&y&1-x-y\\
 z&w&1-z-w\\
 1-x-z&1-y-w&x+y+z+w-1
 \end{pmatrix}.
$$

For $a=014,b=027$, compute $c_s$ by the definition in Section 2. With $v=(1,x,y,z,w)^T$ there is an integer polynomial identity

$$
 \sum_{s=1}^6 (8c_s-5)(L v)_s=1548(y-z),
$$

$$
 L=\begin{pmatrix}
 -437&526&-941&115&786\\
 -430&-964&630&213&895\\
 -1589&1822&475&2179&1146\\
 -1016&694&-41&1255&1110\\
 206&995&-450&-24&-1397\\
 458&-265&-141&-462&268
 \end{pmatrix}.
$$

This can be checked by expansion or evaluation on $\{0,1,2,3\}^4$, since the degree in each variable is at most three. It forces $M_{12}=M_{21}$ throughout $X$, contradicting $\mathbb E(M_{12}-M_{21})^2=1/12$ from (3).

## 6. Large primes with fixed points

### Order seven

For the fixed-point case the remaining spectra are $013,013$, with nine free orbits and $f=N-63$. For each residue $i=1,2,3$ the two classes $\pm i$ correspond to an unordered pair of distinct coordinates. Put $b_i=(h_i+h_{-i})/2$ and $D=h_0$. Write $a_i$ for the diagonal entry of $M$ opposite that unordered pair. By adding a row and the corresponding column,

$$
 a_i=b_i+(D-1)/2 .
$$

The row and column sums also say that the three cyclic antisymmetric differences $M_{ij}-M_{ji}$ around the triangle are equal. For exponents $013$ the cyclic exponent differences can be taken as $1,2,4$. Thus $h_j-h_{-j}$ has one common value for $j=1,2,4$. Multiplication by 2 permutes these three residues and negation interchanges them with the other three. Hence $(\operatorname{Im}z_k)^2$ is constant for $k\ne0$. By (2) the three real parts $R_k=\operatorname{Re}z_k$ for $k=1,2,3$ also have equal squares.

On each free orbit the real parts are therefore all equal, or are $(y,y,y)$ with the sign at a single position $j$ reversed, $y\ne0$. Call the latter type $j$. In this case inverse Fourier transformation gives

$$
 D=(3+2y)/7,\qquad b_i=(3-y-4y\cos(2\pi ij/7))/7,\qquad
 a_i=(1-4y\cos(2\pi ij/7))/7.
$$

As $i$ varies, the cosines include one above $1/2$ and one below $-1/2$. Nonnegative $a_i$ force $|y|<1/2$.

For distinct $k,l$ in $\{1,2,3\}$,

$$
 \mathbb E(R_k-R_l)^2=7/12.
$$

Indeed $R_k-R_l=2\sum_i d_i a_i$ where $d_i=\cos(2\pi ik/7)-\cos(2\pi il/7)$. The geometric sum over seventh roots gives $\sum_i d_i=0$ and $\sum_i d_i^2=7/2$ (cosine columns on these three rows have squared norm $5/4$ and pairwise product $-1/2$). Apply (3), with diagonal-entry second moments $1/6$ and cross moments $1/8$.

Let $E_j$ sum $y^2$ over the free orbits of type $j$, once per orbit. The fixed gates and the orbits outside the three types contribute zero to every squared difference. Therefore $28(E_k+E_l)=7N/12$ for each pair, so $E_j=N/96>1/2$. Each type requires at least three orbits. All nine must then be mixed types with $D<4/7$. But the free mean of $D$ is $(N-3f)/63\ge57/63$, impossible.

### Order five

Now $N=68$ or $69$, with 13 free orbits and exponents $012,012$. Set

$$
 T=1-M_{22},\qquad C=(M_{13}+M_{31})/2,\qquad
 \rho=(M_{13}-M_{31})/2.
$$

The row and column sums give $h=(3-2T-2C,T+2\rho,C-\rho,C+\rho,T-2\rho)$, with the signs of $\rho$ reversed if the opposite orientation is used. In particular $0\le T,C\le1$, $T+2C\le2$ by $M_{11}+M_{33}\ge0$, and $\rho^2\le\min(C^2,T^2/4)$. Character 1 is full. Thus with $u=N/40$, (1) and its equality condition give

$$
 c_1=6T-4T^2-2TC+C^2-5\rho^2=u,\qquad
 c_2=6C-4C^2-2TC+T^2\le u . \tag{5}
$$

Consider $F=-20T+64C+9T^2-120C^2-5TC$. From (3) the means of $T,C,T^2,C^2,TC$ are $2/3,1/3,1/2,7/48,5/24$. The fixed gates contribute zero. Hence on the 65 free gates

$$
 \mathbb E_{\rm free}F=-\frac{145N}{24\cdot65}=:g_N .
$$

**Exact inequality.** On the closed region specified above, $F>g_N$. Here is a finite integer proof, with two implementations in [check.py](check.py). On each box $[t,T']\times[c,C']$, use the following tests in order. Discard it if any test holds.

1. $t+2c>2$.
2. $6c-4(C')^2-2T'C'+t^2>u$.
3. The following lower bound on $5\rho^2$ exceeds the upper bound,
$$
 \max(0,6t-4(T')^2-2T'C'+c^2-u)
 >
 \min(5(C')^2,5(T')^2/4,6T'-4t^2-2tc+(C')^2-u).
$$
4. $-20T'+64c+9t^2-120(C')^2-5T'C'>g_N$.

Each bound uses only monotonicity of nonnegative monomials. Begin with the unit square and quarter each remaining box at both midpoints. Coordinates on the grid with denominator 4096 suffice. At unit grid width any unresolved box is a failure. The numbers of terminal boxes by test are

| $N$ | $g_N$ | 1 | 2 | 3 | 4 | max depth |
|---|---|---|---|---|---|---|
| 68 | $-493/78$ | 224 | 2440 | 230 | 506 | 10 |
| 69 | $-667/104$ | 348 | 6850 | 314 | 1369 | 12 |

No box remains. This proves the strict inequality, contradicting the free mean. The second implementation eliminates $\rho^2$ and tests the signs of the six inequalities including $g_N-F\ge0$ using rational tensor Bernstein coefficients of bidegree $(2,2)$. Strict negativity of all nine coefficients of one polynomial excludes that box by nonnegativity and partition of unity of the basis. Midpoint subdivision terminates with 157 and 301 leaves. For negative controls, $(T,C)=(1/2,3/4)$ violates the conclusion if the $c_2$ cap is dropped, and $(1/2,2/5)$ refutes a strengthened $F>0$ on the relaxed region. In each case (5) specifies $\rho^2$. These controls concern the inequalities only.

## 7. From prime orders to the whole group

The table and Yu's one-sided result give the possible prime divisors by Cauchy's theorem. We use the elementary facts that a finite $p$-group of order at least $p^2$ has a subgroup of order $p^2$, and a group of that order is cyclic or elementary abelian.

**65 gates.** Every element of order 5 acts freely. Each Sylow 5-subgroup acts freely too, since a nontrivial stabilizer would contain an element of order 5. Its order thus divides 65 and is at most 5. An order-nine subgroup would have a central element of order three fixing two gates. The subgroup preserves this pair and fixes both individually since its order is odd. Every order-three subgroup fixes exactly these two gates. Consequently all other orbits have size nine.

Translate the first fixed gate to $I$. The subgroup acts by conjugation and commutes exactly with the second fixed matrix $T$, as in Section 3. If cyclic of order nine it has nine orbits including the two singletons. But the invariant part of the 65 functions has dimension $1+\sum_j d_j^2\ge11$ for the generator modulo nine, by the same multiplicity formula. If elementary abelian, the nonscalar $T$ has a simple eigenline. The lifts of the subgroup preserve this line, so their projective commutators are actually 1 by restriction to the line. They diagonalize together. Every nonidentity member has simple spectrum by the order-three test. The ratio of the first two diagonal entries would therefore inject the group into the three cube roots, impossible.

The order thus divides 15. A group of order 15 is cyclic by the Sylow counts. Its order-five subgroup would preserve the two gates fixed by the order-three subgroup and fix them individually, impossible.

**67 gates.** The only possible prime is two and each involution fixes just one gate. In an order-four subgroup a central involution fixes one point, necessarily fixed by the entire subgroup. All involutions would have that same unique fixed point. The other 66 gates would have to form free orbits of size four.

**66 gates.** The rank-one complement gives $Q=yy^T/66$ with equally many signs since $Q$ kills constants. Squared traces for distinct gates equal $3/4$ within either half and 1 between halves. Each symmetry preserves the rank-one projection, so it sends $y$ to $y$ or $-y$. This defines an action on the two halves. Every involution is fixed-point free and swaps the halves by Section 4 and Yu's exclusion of translations at 66. Thus the kernel is a 3-group. Each order-three element preserves both halves and fixes zero or three gates. If three, these must all be in one half by reduction of the two orbit counts modulo three.

There is no cyclic subgroup of order nine. Its subgroup of order three would act freely on at least one half, forcing all orbits there to have size nine, whereas $9$ does not divide $33$.

**The four fixed triples.** Suppose $H=C_3\times C_3$. The following argument uses the overlaps both within each triple and between different triples.

On one half, let $t$ count the order-three subgroups with three fixed points there. The number of orbits is $(33+6t)/9$ by Burnside's lemma. Thus $t=2$ among the four subgroups. The two halves use disjoint pairs since each nonidentity element fixes at most three gates in total. Every nonidentity element of $H$ therefore fixes three gates and has simple spectra on both sides by Section 4.

Lift two generators to unitary operators $S,T$ on the nine-dimensional matrix space by $U\mapsto VUW^\dagger$, with the Hilbert–Schmidt inner product. Scale them so $S^3=T^3=I$. They commute up to a scalar, say $ST=\lambda TS$. For an eigenvector $U$ of $S$ representing a fixed gate, $TU$ is another such representative with eigenvalue multiplied by $\lambda$. Their inner product is nonzero by Section 2, so $\lambda=1$. This gives a linear unitary representation of $H$. Its character vanishes off the identity since the trace of a left-right action is $\operatorname{tr}(V)\overline{\operatorname{tr}(W)}$, and any simple projective order-three spectrum is a scalar times the three cube roots. Thus each of the nine characters occurs once.

Write $\omega=\exp(2\pi i/3)$. Label the joint orthonormal eigenbasis by $\alpha\in\mathbb F_3^2$, so $h\in H$ acts in coordinate $\alpha$ by $\omega^{\alpha\cdot h}$. For a subgroup $K=\langle k\rangle$ of order three, its three fixed gates are eigenvectors of $k$ with the same eigenvalue by their nonzero pairwise inner products. Their supports lie on one line $L_K=\{\alpha:\alpha\cdot k=b_K\}$, with a different direction for each subgroup. These triples are disjoint. Indeed any gate fixed by two subgroups would be fixed by $H$ and hence belong to all four triples, which lie in two disjoint halves. The stabilizer of each gate in the triple is therefore exactly $K$, and the triple is one orbit since $H$ is abelian.

**Weights and overlaps.** Divide each gate by $\sqrt3$ to obtain a unit vector. For a fixed triple let $p_{L,\alpha}$ be the squared coordinate modulus at $\alpha$ on its line $L$. These three nonnegative numbers sum to 1 and are shared by the triple because $H$ acts diagonally by phases. They are coordinate weights, distinct from the common sampling probability $1/66$.

Two different lines meet in a single point $\alpha$. Their normalized squared overlap is therefore $p_{L,\alpha}p_{L',\alpha}$, equal to $1/12$ for triples in the same half and $1/9$ for opposite halves by the squared traces divided by 9. This product condition applies only at their intersection.

For $h\notin K$, evaluation at $h$ takes the three characters on $L_K$ to the three distinct cube roots. Indeed $k,h$ are a basis, so the two evaluations determine the character. Such an $h$ sends a gate to a different gate of its own triple. Ordering the three weights by this evaluation, we obtain the missing within-triple constraint

$$
 \frac1{12}=|p_0+\omega p_1+\omega^2p_2|^2
 =\frac{3\sum_i p_i^2-1}{2},\qquad \sum_i p_i^2=\frac7{18}. \tag{6}
$$

In particular each weight $p$ satisfies $p^2+(1-p)^2/2\le7/18$ by Cauchy–Schwarz on its two companions. Hence

$$
 p\le\frac13+\frac{\sqrt3}{9}<\frac59. \tag{7}
$$

**The intersection argument.** Some three lines concur. Take two as coordinate axes and the others as $y=x+a,y=-x+b$. A zero intercept gives a triple at the origin. Otherwise $a=b$ or $a=-b$ in $\mathbb F_3$, giving a triple on one axis. Denote three concurrent lines by $A,B,C$ with $A,B$ in one half and $C$ in the other. The fourth line $D$ belongs to the half of $C$. At the common point $P$, comparison with $C$ makes the weights on $A,B$ equal. Their product fixes them at $u=1/\sqrt{12}$, with weight $v=1/(9u)$ on $C$. If $D$ also passes through $P$, its weight there is $v$ by comparison with $A$, contradicting $v^2\ne1/12$ for the pair $C,D$.

Now $D$ misses $P$. On either $A$ or $B$, write $x,y$ for the two weights away from $P$. By (6), $x+y=1-u$ and $x^2+y^2=7/18-u^2$. Since $u^2=1/12$, the product is $xy=7/18-u$. They are the two roots of

$$
 F(t)=t^2-(1-u)t+7/18-u.
$$

We have $F(1/5)=103/450-4u/5<0$ and $F(1/2)=5/36-u/2<0$ since $u>103/360>5/18$. Thus one weight is below $1/5$ and the other exceeds $1/2$.

At $A\cap D$ the weight on $A$ cannot be the smaller one. The product $1/9$ would force the weight on $D$ above $5/9$, contrary to (7). Therefore the weight on $A$ is above $1/2$, and the weight on $D$ is below $2/9$. Apply the same argument independently at $B\cap D$. These are distinct points of $D$ because $P$ is off $D$. Its third weight must exceed $1-2(2/9)=5/9$, again contrary to (7). This excludes $H$.

**Why (6) matters.** The [revision request](https://github.com/OpenRSI-Foundation/physics-commons/issues/16379#issuecomment-8260321611) identified an invalid transfer of the weights at $P$ to other points in the original proof. For example, assign $1/3$ at each point of $D$. On $A,B,C$, respectively, assign the following weights in the order $P$, intersection with $D$, remaining point.

$$
 (u,1/3,2/3-u),\qquad (u,1/3,2/3-u),\qquad (v,1/4,3/4-v).
$$

All weights are positive, all four sums are 1, and all six pair products hold. But on $D$ the squared overlap within its triple would be 0, violating (6). This counterexample concerns the earlier inference alone. It supplies no gate design.

**Finishing the 66-gate case.** We have excluded both groups of order nine, so the kernel of the action on the halves has order at most three. If $|G|=6$, an involution normalizes the order-three subgroup. It swaps halves, so a three-element fixed set in just one half is impossible. For a free order-three action at 66 the spectra must be mixed (the simple/simple case requires $A_0=23>22$). An involution cannot invert this generator, since a repeated spectrum $001$ modulo three is not projectively conjugate to its inverse. Hence the group is cyclic, acting freely since both prime-order subgroups act freely. The order-three element commutes projectively on both sides with the involution. Conjugating a lift of the involution with eigenvalues $(1,1,-1)$ can only preserve its repeated eigenvalue, so this commutation is exact. In the involution eigenbases the order-three element thus preserves $B=M_{33}$. The 22 zeros from Section 4 cannot be a union of six-element orbits. This proves part 1.

**68 gates with both translations.** Suppose there is a left and a right involution. They generate a Klein four-group. The product is a two-sided involution with $f=0$ or 2. Its fixed gates occur in pairs under the left involution and every other group orbit has size four. Since $68-f$ must be divisible by four, $f=0$. There are 17 free group orbits. The invariant part of the 65 functions has dimension $1+4\cdot4=17$, using the two adjoint fixed dimensions. Thus on each group orbit the row sum of $Q$ within that orbit vanishes. After multiplication by 68, the diagonal is 3 and the left and right entries are both $-1$ (trace modulus 1). The product entry must be $-1$ as well. It follows that $(4B-1)^2=1$ at every gate. Summing $B\in\{0,1/2\}$ cannot give $68/3$.

## 8. Verification scope

The finite enumeration, rational inequalities, polynomial identities, two checks of the order-five certificate and the affine-line tests are reproducible using `python -I -B check.py`. For 66 gates the script checks the character evaluations and the within-triple identity on all 12 affine lines, verifies the counterexample to the earlier argument and checks the strict bounds using exact arithmetic. As a second check of root separation, $0.288<u<0.289$ and $(x-y)^2=2(7/18-u^2)-(1-u)^2>(8/25)^2$ imply the same cuts at $1/5$ and $1/2$. The script also builds the benchmark described in proposal #12181 and independently checks all $3^8$ matrix-entry moments. For output row pairs $(i,j),(k,l)$ let $s,t$ indicate direct and swapped equality, and let $u,v$ be the analogous input indicators. The Haar coefficient is $(3su+3tv-sv-tu)/24$, obtained by projecting onto the span of identity and swap with Gram matrix having diagonal 9 and off-diagonal 3. Gate scale factors are divided out before averaging. The group and representation arguments are written proofs. The script is an auxiliary check, not a formal proof assistant or an official checker.
