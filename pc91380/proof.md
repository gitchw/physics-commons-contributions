# Two obstructions to odd-order rank two

Let $A$ be the adjacency matrix of a connected, simple, undirected graph. Let $M$ be the time average in PC-91380. Write $s$ for the number of **distinct rows** of $M$. The degree of an eigenvalue always means its field degree over $\mathbb Q$.

**Theorem.** Suppose $n$ is odd, $n\ge 11$, and $\operatorname{rank}_{\mathbb R}M=2$. Then

1. $s\ge 5$.
2. If $n\le 71$, some adjacency eigenvalue has degree at least three.

Part 2 will use no upper bound on $s$. For an irregular graph, the degree vector of the vertices is a nonconstant coordinate on the line of average states, so Part 1 forces at least five distinct vertex degrees. Regular graphs are included in the theorem.

This is partial progress. The hypotheses leave open graphs with many distinct rows and high-degree eigenvalues, even at order 15. The proof includes a finite check of integer inequalities in §8. It does not use a graph census.

## 1. Spectral and arithmetic preliminaries

We recall the Gram argument of Coutinho, Godsil, Guo and Zhan [1, Theorem 3.1] and the rank-two structure used by Kuprel [2]. Write $E_\lambda$ for the full real orthogonal spectral projection. In the squared modulus of the propagator, each cross term has an average with absolute value bounded by $2/(T|\lambda-\mu|)$ for $\lambda\ne\mu$. Thus

$$
M_{uv}=\sum_\lambda E_\lambda(u,v)^2.
$$

In particular the sign convention for time makes no difference. The row sums are one by idempotence and completeness. Define $D_u$ as the direct sum over eigenspaces of $(E_\lambda e_u)(E_\lambda e_u)^t$, restricted to the corresponding spaces. Then $\sum_u D_u=I$, $\operatorname{tr}D_u=1$, and $M$ is the Gram matrix of the $D_u$ for the trace inner product. Equality of Gram rows is equivalent to equality of the vectors, by taking the squared norm of their difference. At rank two the $D_u$ therefore lie on a nonconstant affine line in their two-dimensional span.

There can be no multiple eigenvalue at odd order. Indeed in a block of dimension at least two, all the rank-at-most-one matrices come from the segment joining the two extreme $D_u$. The sum in this block is the identity. Thus the dimension is two, the two endpoint ranges are independent, and an interior point would have rank two in this block. Only two classes occur. The two endpoint matrices, weighted by class sizes, sum to the identity and so are projections on perpendicular lines (form the square matrix with their weighted vector factors as columns). Each line gives an eigenvector supported on one class with constant absolute value there. The positive Perron vector is constant on each class by its own block. Orthogonality to it makes both class sizes even, a contradiction.

With the spectrum now simple, choose a real orthonormal eigenbasis. The squared entries of each column give a profile $p$ constant on each row class $T$, where $m_T$ is its size. For distinct real coordinates $t_T$ on the line, every profile satisfies

$$
p(T)=a+b t_T,\qquad \sum_T m_T p(T)=1. \tag{1}
$$

Two different profiles are linearly independent and span the affine functions of $t$. This also proves the vertex-degree assertion since $(A^2)_{uu}$ is a linear combination of the profiles.

For a simple eigenvalue $\theta$ scale an eigenvector to have a coordinate one. Its entries belong to $K=\mathbb Q(\theta)$ by linear algebra. Their rational span contains 1 and is stable under multiplication by $\theta$, hence is $K$. On each class all entries are a representative value times a fixed sign pattern. These signs persist under every embedding, since they are rational. The conjugate eigenvectors give $d=[K : \mathbb Q]$ independent columns. Their representative values form an $s\times d$ matrix of rank $d$, even after separately normalizing each column to unit length. Denote its column space in $\mathbb R^s$ by $W_i$, indexing irreducible factors by $i$. In particular $d\le s$.

For two different factors, write $h_{ij}(T)$ for the dot product of their sign patterns on $T$, choosing arbitrary signs if a factor vanishes there. Then

$$
h_{ij}(T)\equiv m_T\pmod 2,\qquad W_i\perp \operatorname{diag}(h_{ij})W_j. \tag{2}
$$

The second assertion is ordinary Euclidean orthogonality in the representative coordinates, with the multiplicities already included in $h_{ij}$.

If every conjugate has the same normalized profile, it is rational. Indeed each normalized square is a squared coordinate of the scaled eigenvector divided by the sum of its squared coordinates, an element of $K$ with identical values under all embeddings. After scaling at a nonzero coordinate the entries are square roots of rationals. They generate $K$, so $d$ is a power of two. Conversely rational profiles persist under conjugation. A zero representative or a pair of proportional nonzero rows of the representative matrix forces identical profiles. In the first case every profile vanishes at a fixed parameter. In the second, the values at two distinct parameters have a fixed ratio. Each condition cuts the two-dimensional space of affine functions down to a line, and normalization fixes the scale. Thus for a factor with different profiles the representative rows are nonzero and any two are independent.

## 2. An upper bound and the case of degree four

We use Kuprel's spectral estimate [2, p. 26]. Put $C(x)=(2x+1)^2$ and let $\rho$ be the largest eigenvalue. From $\operatorname{tr}A=0$, $\operatorname{tr}A^2=2|E|$ and $2|E|\le n\rho$ we get

$$
\sum_{\theta\ne\rho} C(\theta)
=8|E|+n-(2\rho+1)^2
\le n(n-1)-(2\rho-n+1)^2\le n(n-1). \tag{3}
$$

For Part 1 assume $s\le4$. We give the short specialization of the degree obstruction [2, Theorem E] that we need. If $d=4$, then $s=4$ and the four columns span the space generated by the four separate signed class indicators. Choose an odd class $U$. Every remaining column is orthogonal to its signed indicator, hence vanishes there by parity. The remaining $n-4$ columns all have the same profile by (1). It is rational because the remaining set is closed under conjugation and a conjugate shares that profile. The field obtained by taking the ratios of column entries to one nonzero entry is the same multiquadratic field for each remaining column, since these ratios agree up to signs. Its degree divides $n-4$ by grouping the columns into conjugate sets. This number is odd, so the field is rational.

The common congruence recalled in §5 without restrictions on $s$, applied to the whole spectrum, leaves at least $n-6$ distinct integer eigenvalues of one parity after omitting $\rho$ and at most one exception. On integers of one parity the values $|2\theta+1|$ are distinct positive odd numbers. Their squared sum is at least $(n-6)(4(n-6)^2-1)/3$, which exceeds $n(n-1)$ for $n\ge11$. In fact, putting $h=n-11$, the difference is $55+(236/3)h+19h^2+(4/3)h^3$. This contradicts (3). Thus only linear, quadratic and cubic factors occur under $s\le4$.

## 3. Quadratics with different profiles

Continue to assume $s\le4$. Call a quadratic pair **unequal** if its two normalized square profiles differ, and **equal** otherwise. The following is the key restriction.

**Lemma.** There are at most three unequal pairs. There is at most one cubic. If there is a cubic there are no unequal pairs.

A cubic has different profiles by the power-of-two observation in §1. For any two factors with different profiles let $J$ be the support of $h_{ij}$. It contains every odd class by (2) and is nonempty. Project the two spaces onto $J$. Their dimensions must add to at most $|J|$, as the diagonal pairing there is invertible. Each projected dimension is at least $\min(2,|J|)$. Thus $|J|=4=s$, and both factors must be quadratic. This proves the cubic assertions and shows that between unequal pairs every $h_{ij}(T)$ is nonzero.

Suppose there are at least three unequal pairs. Fix an odd class $U$ and put $H_{ij}(T)=h_{ij}(T)/h_{ij}(U)$. For distinct unequal pairs $i,j,k$ define, coordinatewise,

$$
R_i=\frac{H_{ij}H_{ik}}{H_{jk}}.
$$

In four dimensions (2) gives $\operatorname{diag}(H_{ij})W_i=W_j^\perp=\operatorname{diag}(H_{jk})W_k$. Substituting into $W_i\perp\operatorname{diag}(H_{ik})W_k$ gives $W_i\perp\operatorname{diag}(R_i)W_i$.

This last condition determines $R_i$ uniquely with $R_i(U)=1$. In fact the symmetric outer products of any three representative rows are independent. Use the first two as a basis, then the third has both coordinates nonzero and contributes a nonzero off-diagonal entry. The linear system on the four coefficients therefore has nullity one. Consequently the choice of $j,k$ is immaterial and

$$
R_i(T)R_j(T)=H_{ij}(T)^2,\qquad \sum_T R_i(T)=0. \tag{4}
$$

For the second equality, $R_i$ annihilates both profiles of pair $i$ and hence their span, which includes the constant function by (1).

At every odd class the rational number $R_i(T)$ is a 2-adic unit, a quotient of odd integers. There are an odd number of such classes. Therefore some even class must have $v_2(R_i(T))\le0$, since otherwise the sum in (4) reduces to 1 modulo two. No two indices can use the same even class, by the product in (4) and $v_2(H_{ij}(T))\ge1$ there. There are at most three even classes. This proves the lemma.

## 4. Equal pairs and the number of possible profiles

For an equal pair, scale the two eigenvectors to unit length and write them as $u+v,u-v$ with $u,v$ supported on disjoint nonempty sets of classes. Indeed the two columns agree or are opposite on each nonzero class. Their orthogonality gives each side total profile mass $1/2$. Either side, specified as a set of classes, determines the entire profile. The constant normalized profile has mass different from $1/2$ on every set by oddness of $n$, so (1) and the half-mass condition determine a unique affine function whenever a solution exists.

There are at most **four** profiles of equal pairs. Those vanishing on the fixed odd class $U$ contribute at most one by (1). For each remaining pair record the set of other classes sharing the side of $U$. For distinct pairs these sets must intersect. Otherwise their vectors supported on the respective sides containing $U$ would have nonzero inner product, since the contribution on $U$ is a nonzero constant times an odd sign sum and the other contributions vanish. A recorded set has size at most two, since the other side is nonempty. On at most three other classes there are at most three distinct such sets in a pairwise intersecting family. If there is an empty set it stands alone, if there is a singleton all sets must contain its point, and otherwise there are at most three two-element sets. Each recorded set fixes a profile.

For each fixed profile the quadratic field is the same, by taking entry ratios as in §2. The partition into the two sides is fixed as well, up to interchange, since the ratios are fixed up to rational signs and their conjugation signs determine the sides. Let $x$ be the midpoint of the two roots and $r_0>0$ their half-difference. Then

$$
Au=xu+r_0v,\qquad Av=r_0u+xv.
$$

The midpoint is rational and is an eigenvalue of the adjacency submatrix on the first side, so it is an integer. On each side all ratios of nonzero coordinates are rational, being fixed by conjugation. Rescale $u$ to a primitive integer vector on its side. Its absolute coordinates are fixed by the profile. Reducing the submatrix eigenvalue equation modulo two shows that $x$ has fixed parity for this profile, since signs disappear and at least one coordinate is odd.

Here $r_0^2$ is a positive integer by the integral midpoint and the monic quadratic. Write $r_0=t\sqrt D$ with $D\ge2$ squarefree and $t\ge1$ integral. The field fixes $D$. For pairs in a common congruence class, §5 will also fix the parity of $t$, including the case of even $D$.

## 5. A common congruence and the quadratic costs

The following part applies to any $s$. We use the clustering step of Kuprel's Theorem L [2, pp. 117–119]. Here is a proof to specify the exact modulus. Work with algebraic eigenvectors in an algebraic closure of $\mathbb Q$, embedded into an algebraic closure of $\mathbb Q_2$ with $v_2(2)=1$ [4]. Write $R$ for the valuation ring and use a bar for reduction modulo its maximal ideal. Congruence modulo $2R$ means valuation at least one, a stronger condition than equality of reductions.

Scale each column to have entries in $R$ and one coordinate 1. Two columns are linked if proportional modulo $2R$ by a unit. For any pair $x,y$, interchanging them if necessary, (1) gives $x_u^2=g y_u^2+B$ at all vertices, with $g\in R$. This follows by comparing slopes, taking the zero slope first if present. Choose $q$ with $q^2=g$. If $x-qy\in(2R)^n$, then $q$ is a unit and the columns are linked. Otherwise divide $x-qy$ by an entry $a$ of minimum valuation, obtaining $z$ integral with one entry 1. Then $v_2(a)<1$ and

$$
z_u^2+(2/a)q y_u z_u=B/a^2
$$

is constant. Reduction gives $\bar z_u^2=1$, hence $\bar z_u=1$ everywhere. Two disjoint unlinked pairs would give orthogonal vectors both reducing to the all-ones vector, impossible since $n$ is odd. All but at most one column are linked. Indeed after removing any unlinked pair the rest form one equivalence class, and if neither removed column belongs to it one can make two disjoint unlinked pairs using two members of that class.

Linked columns have congruent eigenvalues modulo $2R$, by applying $A-\lambda_y I$ to $x-qy$ (with a linking unit $q$) and evaluating where $x$ equals 1. Call the common class $z_0$. There is at most one eigenvalue outside it, called the exception when present. Its class is zero by the trace and the even number $n-1$ of other eigenvalues.

A quadratic with both roots in the common class has the form

$$
x\pm\sqrt d,\qquad x\in\mathbb Z,\quad d\ge2\ \text{a nonsquare integer}.
$$

Indeed the difference of the two roots is in $2R$, so the integer discriminant is divisible by four. This forces even trace. Its cost, the sum of $C$ on the pair, is

$$
2(2a+1)^2+8d,\qquad a=(|2x+1|-1)/2\in\mathbb Z_{\ge0}. \tag{5}
$$

For each $d$ the parity of $x$ is fixed by $z_0$, so $a$ fixes $x$ (the alternatives $x,-1-x$ have opposite parity). Simplicity permits each $(a,d)$ at most once. For the equal pairs of §4, fixed parity of $x$ and fixed $D$ imply fixed parity of $t$ directly from $x+t\sqrt D\equiv z_0\bmod 2R$, because $v_2(\sqrt D)\le1/2$. Thus **at most four** choices of $(D,t\bmod 2)$ suffice for those pairs.

The class of $\sqrt d$ modulo $2R$ depends only on $d\bmod4$, represented by $0,1,\sqrt2,\sqrt3$. Indeed if integral elements have squares congruent modulo $4R$ and their difference has valuation less than one, the sum has the same valuation as the difference and the product cannot be in $4R$. The converse follows by factoring the difference of squares. Consequently there are two cases.

* **Integer class.** If $z_0$ is represented by an ordinary integer, then $d\equiv0,1\pmod4$. The retained integer eigenvalues are all of one parity. For $\ell$ of them the cost is at least $H(\ell)=\ell(4\ell^2-1)/3$, the sum of the first $\ell$ odd squares.
* **Noninteger class.** There are no retained integer eigenvalues. All the $d$ are $2\bmod4$ or all are $3\bmod4$. Indeed $\sqrt2,\sqrt3$ cannot differ by an integer modulo $2R$. An even difference is excluded by reduction, and $3-(1+\sqrt2)^2=-2\sqrt2$ has valuation less than two. To lower-bound costs one may replace the progression $3+4j$ by $2+4j$.

Here and below “retained” means after the deletions specified next.

## 6. What can be deleted

For Part 1 remove the entire factors containing $\rho$ and the exception, if present, and remove any cubic. Count each column only once, writing $r$ for the number removed, $\ell$ for the retained linear roots and $k$ for the retained quadratic pairs. Thus $n=r+\ell+2k$.

Without a cubic, $1\le r\le4$. With a cubic there are no unequal pairs by §3, and an equal pair cannot contain the exception since its midpoint is integral and the two roots are congruent. Thus $r\le6$. For $r\ge5$ a cubic must be present and cannot contain $\rho$ (otherwise at most one further linear exception would be removed). Its cost still counts on the left of (3).

For three roots of a totally real irreducible monic integral cubic let $V$ denote the sum of squared deviations from their mean. Then $V\ge8/3$. In fact $V=2(T^2-3B)/3$ for the sum $T$ and second elementary symmetric function $B$. If $0<T^2-3B<4$, the square residues modulo three leave only 1 and 3 in that interval. The value 1 contradicts the positive integral discriminant, which is at most $V^3$ by the arithmetic-geometric mean inequality on the three squared pairwise differences. At 3 one can translate by the integral mean, obtaining $X^3-X+c$ with $c$ integral. Its discriminant $4-27c^2$ cannot be positive unless the polynomial is reducible.

The cubic cost is therefore at least $4V\ge10$. For $r=6$ the exception is a separate linear root, and all three cubic roots are in the common class. This class must be an integer class by summing those roots (since $3z_0=z_0$ in $R/2R$). If $z$ is an integer representative, subtracting $z$ and dividing by two gives another monic integral irreducible cubic with real roots. The new coefficients are rational with only powers of two in the denominators, and lie in $R$ by the congruence, hence are integers. The original $V$ is at least $4\cdot8/3$, so the cost is at least 40. We may add the following lower bound for the removed non-Perron roots,

$$
B_1(r)=
\begin{cases}
0 & r\le4,\\
10 & r=5,\\
40 & r=6.
\end{cases} \tag{6}
$$

For Part 2 assume instead that all degrees are at most two, with arbitrary $s$. Remove the factors of the Perron root and the exception only, giving $1\le r\le4$. At $r=4$ the exception belongs to a quadratic separate from the Perron pair. The exceptional root is zero modulo $2R$, and its partner has a different class. Their integral trace is odd and their integral product even. Hence the discriminant is $1\bmod8$ and is a positive nonsquare, at least 17. For trace $T$ and discriminant $\Delta$ this pair contributes $2\Delta+2(T+1)^2\ge34$. Use $B_2(4)=34$ and $B_2(r)=0$ otherwise.

## 7. Counting the allowed pairs

Let $F(k)$ be the sum of the $k$ cheapest entries of (5) using all $a\ge0$ and all allowed nonsquares $d\ge2$ in §5, using $2+4j$ for the noninteger case. Each $(a,d)$ contributes one entry, even if several entries have the same cost. Then $F(k)$ bounds the retained pair cost from below.

For Part 1 we have an additional bound on the sum. Fix one of the at most four choices of $(D,t\bmod 2)$ from §5 and use $b\ge0$ to enumerate its possible positive $t$ in increasing order. Write $o=(2b+1)^2$ and $e=(2b+2)^2$. At fixed $a,b$ the ordered lower bounds for $d=Dt^2$ are given by the following lists, reading only as many initial entries as necessary.

* In the integer case use the four smallest of $2e,3e,5o,5e,13o$. With even $t$ the smallest possible squarefree $D$ are $2,3,5$, and with odd $t$ one needs $D\equiv1\bmod4$, starting at $5,13$. Subsequent even choices have $D>5$ and cannot precede all of $2e,3e,5e,5o$.
* In the noninteger case $t$ is odd and the squarefree $D$ have a common residue 2 or 3 modulo four. Use $2o,6o,10o,14o$.

Let $G(K)$ sum the $K$ cheapest entries from (5) over $a,b\ge0$ and these four list positions. This lower-bounds the cost of any $K$ retained equal pairs. Sorting at fixed $a,b$ can only lower the costs, and allowing unused positions can only lower the minimum. At most three retained pairs are unequal. With $j=\min(3,k)$ set

$$
P_1(k)=\max\{F(k),G(k-j)+jF(1)\},\qquad P_2(k)=F(k). \tag{7}
$$

Indeed one can always select $k-j$ equal pairs and charge at least $F(1)$ for each remaining pair. In either part a necessary condition is

$$
H(\ell)+P_i(k)+B_i(r)\le n(n-1). \tag{8}
$$

## 8. Finite inequalities

The file `verify.py` checks (8) by integer arithmetic. Here are the loop limits and minima so the calculation can also be implemented independently.

1. Form inclusive prefix sums starting with zero for the sorted cost lists in §7. Take $0\le a,b<312$, and for $F$ take just the first 312 admissible values of $d$. No index 312 or higher can be needed in a cheapest prefix of length at most 312, since already 312 cheaper entries occur by varying that index alone. For the sorted four positions in $G$, each position increases strictly with $b$.
2. For Part 1 use odd $11\le n\le623$, and $1\le r\le6$ in the integer class or $1\le r\le5$ otherwise. For Part 2 use odd $11\le n\le71$, $1\le r\le4$.
3. For each $k=0,\ldots,\lfloor(n-r)/2\rfloor$ take $\ell=n-r-2k$. Skip $\ell>0$ in the noninteger case. Evaluate the left side of (8) minus the right side.

Minimum differences by $r$ are as follows. Dashes indicate that no tuple is needed.

| Part | Class | Tuples | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | integer | 290115 | 140 | 91 | 66 | 25 | 10 | 7 |
| 1 | noninteger | 921 | 124 | — | 58 | — | 2 | — |
| 2 | integer | 2480 | 140 | 91 | 66 | 11 | — | — |
| 2 | noninteger | 62 | 124 | — | 58 | — | — | — |

All differences are positive, contradicting (8). This completes Part 2 and the finite range of Part 1.

## 9. All larger orders

For Part 1 take $n\ge625$. Use $K=k-\min(3,k)$ equal pairs from (7). A weaker list of lower bounds valid in both cases of §7 is $D(2b+1)^2$ for $D=2,3,5,5$ in this order. Here $D$ is only a numerical lower bound for the cost list. In the integer case this follows by decreasing $e$ to $o$ before sorting. Each of the four resulting arrays has costs

$$
8(a+1/2)^2+32D(b+1/2)^2.
$$

Suppose $K_D$ cells are used in one such array (keep the two copies of 5 separate). Integrate $8x^2+32Dy^2$ over their unit squares $[a,a+1]\times[b,b+1]$. This adds $(8+32D)/12\le14$ per cell to the sum of costs. Among sets of area $K_D$ in the first quadrant the integral is minimized by the sublevel set of that area, since replacing outside points by inside points cannot increase the integral. The area below level $w$ is $\pi w/(64\sqrt D)$, so the minimum integral is $32\sqrt D\,K_D^2/\pi$.

Summing and applying Cauchy–Schwarz gives a lower bound

$$
\frac{32K^2}{\pi(1/\sqrt2+1/\sqrt3+2/\sqrt5)}-14K
\ \ge\ \frac92 K^2-14K .
$$

The last estimate follows, for instance, from $\pi<22/7$ and $\sqrt2>7/5,\sqrt3>5/3,\sqrt5>11/5$. Now $2K=n-\ell-r-2\min(3,k)$ with $r+2\min(3,k)\le12$. Using $K\le n/2$ and $H(\ell)\ge\ell^3$ for nonnegative integers, the total cost excluding $\rho$ is at least

$$
\frac98 n^2-34n+\ell^3-\frac94 n\ell
\ \ge\ \frac98 n^2-34n-\frac32 n^{3/2}.
$$

For the second inequality the cubic in $\ell$ has minimum $-(3\sqrt3/4)n^{3/2}$ on the nonnegative half-line. The bound exceeds $n(n-1)$ since $n/8-(3/2)\sqrt n-33$ is positive at 625 and increasing thereafter. This contradicts (3), proving Part 1. $\square$

## Sources and scope of the advance

1. G. Coutinho, C. Godsil, K. Guo and H. Zhan, [A New Perspective on the Average Mixing Matrix](https://arxiv.org/pdf/1709.03591), Theorem 3.1. This supplies the Gram formulation.
2. B. Kuprel, [Four questions about rank-two average mixing](https://github.com/Kuprel/oqm-a57/blob/5a651362b16982fcfa99a38a7aa306a22123187f/output/pdf/Questions.pdf), pinned manuscript, with its [remaining questions](https://github.com/Kuprel/oqm-a57/blob/5a651362b16982fcfa99a38a7aa306a22123187f/output/remaining.md). In particular pp. 26–27 give the cost bound and two-class restrictions, pp. 87–90 treat equality in the degree bound, pp. 91–95 develop the argument for three states, and pp. 117–121 give the odd-order lift. Theorem T already forces at least four states, and Theorem E gives degree at most $s-1$ for odd orders with $s\ge3$. The argument here uses the congruence inside the proof of Theorem L. The new steps are the four-class sign-product obstruction (4), the bound on half-mass partitions and their arithmetic progressions, and the resulting cost estimates. They exclude four states even with mixed degrees and force a high-degree root through order 71 irrespective of the number of states.
3. G. Coutinho and K. Guo, [Selected open problems in continuous-time quantum walks](https://doi.org/10.1515/spma-2024-0025), published §4, Open Problem 4.1. That question concerns finiteness. The odd-order target here is the separate [PC-91380 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13552).
4. MIT 18.785, [Extensions of complete DVRs](https://math.mit.edu/classes/18.785/2021fa/LectureNotes10.pdf), Theorem 10.4, for extension of the valuation. Only a finite extension is needed for the algebraic numbers in §5.

The proof does not depend on the reported census, the constructions of even order or the correctness of an external software build.
