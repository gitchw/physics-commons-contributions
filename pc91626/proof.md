# Lower certificates for the joint-measurability limit

## 1. Quantitative result

For [PC-91626](https://openrsi.foundation/openrsi-physics/commons/p/PC-091626/) label the settings by $0,1,2$. In each even dimension sample three independent complex Haar unitaries and set

$$
 A_i=U_i\operatorname{diag}(I_{d/2},-I_{d/2})U_i^* .
$$

Let $\tau_d$ be the largest $t\in[0,1]$ such that the effects $(I\pm t A_i)/2$ admit a common parent. Thus eight positive semidefinite $G_s$, for $s\in\{-1,1\}^3$, must satisfy $\sum_s G_s=I$ and $\sum_s s_iG_s=t A_i$. Since $0\preceq G_s\preceq I$, compactness gives attainment and closed upper level sets for the optimum.

**Theorem.** The almost sure limit $L$ along even dimensions satisfies

$$
 \boxed{0.612151094934 \le L\le\sqrt{3/8}<0.612372436.}
$$

The lower bound comes from three permutation-equivalent positive matrices of order 94. More generally, the semidefinite programs $V_r$ defined below give increasing lower bounds (allowing equality) with

$$
 \boxed{0\le L-V_r\le \frac{2h}{r}+\frac{2}{r^2}
 \quad (r=2^h,\ h\ge3).}
\tag{1}
$$

Thus $L=\sup_{r\ge1}V_r$ with a one-sided error of order $(\log r)/r$. Section 4 applies the integer-grid method of submission 16075 to these lower programs. Section 6 also accelerates that submission's upper programs using Chebyshev polynomials. The estimate concerns the approximation radius, without a rate in the random dimension. We do not decide whether $L=\sqrt{3/8}$.

**Relation to prior work.** [Xiaotian Li's proposal and its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711) give the Pauli upper bound and a lower bound near $0.584852$. [Denis Titov, submission 16075](https://github.com/OpenRSI-Foundation/physics-commons/issues/16075), [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/81ac484e65387040d45b3954b29558f7016a1644/pc-91626/proof.md), already gives convergence, a computable specification and a lower bound just above $0.58516499770$. We credit that work for these claims. Its equation (2) uses positive **compressions** on a ball of radius $2\cdot4^j$, with stated error $O(j2^{-j})$, or $O((\log r)/\sqrt r)$ in its radius.

Here each feasible point certifies a **globally positive polynomial** by cancellation on overlapping balls. The converse to this certificate makes the lower hierarchy complete at every fixed degree. We use the sign and trace method and radial damping also present in submission 16075, giving the details so the new bound is independently checkable. The comparison of error estimates is by ball radius only. It does not compare solver run times.

## 2. Local matrices that certify a global convolution

Let $\Gamma$ be the free product of three groups of order two. Words use the three colours. Delete adjacent equal pairs to reduce products. Let $e$ be the empty word, $i$ also the word of one letter, $w^{-1}$ the reversal, $|w|$ the reduced length and $p(w)$ the set of letters of odd multiplicity. Write $B_r=\{w:|w|\le r\}$. The graph joining $v$ to $vi$ by an edge of colour $i$ is a tree, with distance $|x^{-1}y|$.

Take real $g(w)=g(w^{-1})$ supported on $B_{2r}$, where $r\ge1$ is an integer. Impose the following linear conditions at visibility $t\in[0,1]$.

$$
 g(e)=1,\qquad
 g(w)=0\quad(p(w)=\varnothing,\ w\ne e),\qquad
 g(w)=t\,\mathbf1_{\{w=i\}}\quad(p(w)=\{i\}).
\tag{2}
$$

All coefficients of parity size two or three within the support are free. We want positivity of $K_g=[g(x^{-1}y)]_{x,y\in\Gamma}$ on finitely supported vectors. Under inversion of the basis indices this is the operator $\sum_w g(w)\lambda(w)$, with $\lambda$ the left regular representation.

### The finite program

Let $B=B_r$ and $b=|B|=3\cdot2^r-2$. In the ball about $v$, write a vertex as $vx$ in coordinates $x\in B$. Define a symmetric matrix $M$ on $B$ by distributing each entry of $K_g$ to the centres closest to the midpoint of its path, except for the diagonal, which is distributed uniformly.

* Put $M(x,x)=1/b$.
* For distinct $x,y$ put $w=x^{-1}y$. The entry is zero unless $|x|+|y|=|w|$ and $\big||x|-|y|\big|\le1$. When these hold, use $M(x,y)=g(w)$ for even $|w|$ and $M(x,y)=g(w)/2$ for odd $|w|$.

For each $i$ introduce a real symmetric matrix $T_i$ on the overlap $O_i=\{x\in B:ix\in B\}$. Define

$$
 Q_i(x,y)=M(x,y)
 +\mathbf1_{\{x,y\in O_i\}}T_i(x,y)
 -\sum_{j\ne i}\mathbf1_{\{x,y\in O_j\}}T_j(jx,jy).
\tag{3}
$$

Terms outside an overlap are omitted. The map $x\mapsto jx$ exchanges the two coordinate systems on the overlap $O_j$. Define $V_r$ by maximizing $t$ subject to (2) and $Q_i\succeq0$ for all three $i$. The entries of $M$ and $Q_i$ are affine in the variables. No colour symmetry is required in this definition.

**Local criterion.** There exist such $T_i$ if and only if $K_g$ is positive. When it is positive the $T_i$ can be chosen with entries bounded in absolute value by $b^2$.

### Sufficiency

Embed the same $M$ at each centre. Summing over all centres gives $K_g$ on finitely supported test vectors. Each diagonal belongs to $b$ balls. A pair at distance at most $2r$ has either one middle vertex or two, each within distance $r$ of both endpoints. For a more distant pair the coefficient vanishes and no ball contains both.

Orient the tree toward any one end, for instance an infinite ray alternating colours 0 and 1. At centre $v$ let $i$ be the colour of its unique edge toward this end, called the parent edge. Embed $Q_i$ there. The positive-sign term on the edge from $v$ to $vi$ cancels the negative-sign term at $vi$ on the very same physical indices, since $vx=(vi)(ix)$. Each edge is accounted for once. Only finitely many centres meet any finite support. Thus the sum of the positive forms equals the form of $K_g$.

### Necessity

Assume $K_g$ is positive. Cut the edge from $v$ to $vi$ and let $C$ be the component of **centres** containing $v$. Let $D_C$ be the union of their radius-$r$ balls. The two sides of the cut share precisely the vertices in $vO_i$. Indeed the centres whose balls contain any particular vertex form a connected subtree, so if they meet both sides they include both ends of the cut edge.

On $D_C$ let $H_C$ be the sum of the embedded forms $M$ over $C$. For real data $z$ on the shared vertices, take

$$
 S_C[z]=\inf\{H_C[\xi]:\ \xi\text{ has finite support in }D_C,\quad
                     \xi|_{vO_i}=z\}.
\tag{4}
$$

This is finite. Extend $z$ by zero on the other side. Positivity of $K_g$ then gives $H_C[\xi]\ge-H_{C^c}[z]$, where $z$ on the right denotes the zero extension. Conversely $S_C[z]\le H_C[z]$ by testing zero interior. Since $g(e)=1$, two-point minors imply $|g(w)|\le1$. Each embedded $M$ has norm at most $b$ by row sums. Every coordinate belongs to at most $b$ balls in either sum, so $|S_C[z]|\le b^2\|z\|^2$.

The infimum defines a quadratic form even if it is unattained. Exhaust the interior by finite sets, allowing nonzero entries there and on the overlap only. For each finite set the quadratic in the interior variables has positive semidefinite quadratic part and its linear term lies in the range of that part, by boundedness below for every $z$. Minimizing by inversion on the range gives a quadratic form in $z$. These forms decrease pointwise to (4), so polarization on the finite overlap gives a limiting symmetric matrix. By left translation its matrix in $v$ coordinates depends only on $i$. Denote it by $S_i$.

Now fix the values $a$ on the whole ball about $v$. The remaining centres of $C$ split into the two components beyond edges of colours $j\ne i$. Their unions of balls meet the central ball precisely on the respective overlaps, and any vertex shared by the two unions belongs to the central ball, by the same connectedness argument. The two minimizations outside the central ball are therefore independent. Arbitrarily close finite-support competitors can be combined. Since fixing $a$ restricts the competitors in (4), we obtain

$$
 M[a]+\sum_{j\ne i} S_j[(a_{jx})_{x\in O_j}]
 \ \ge\ S_i[(a_x)_{x\in O_i}].
$$

Taking $T_i=-S_i$ proves (3) is positive semidefinite, with the claimed bound. Real symmetric forms give the same conclusion over complex scalars.

This proves the criterion. We can now bound $|g|\le1$ and $|T_i(x,y)|\le b^2$ without changing the maximum, so $V_r$ is attained. The identity polynomial is feasible. Extending a polynomial by zero and using the criterion again gives $V_{r+1}\ge V_r$.

## 3. Why these programs approximate the random threshold

Let $\lambda$ be the left regular representation of $\Gamma$ on $\ell^2(\Gamma)$. On an event of probability one, for each fixed polynomial in the reflections both its normalized trace and its norm tend to the corresponding regular trace and norm at $\lambda(i)$. Here is the application of [Collins and Male, Theorem 1.4](https://arxiv.org/pdf/1105.4345).

The common diagonal $D_d=\operatorname{diag}(I_{d/2},-I_{d/2})$ has a strong limit, a symmetric two-point involution $D$. Its spectrum consists of both signs and their normalized multiplicities tend to $1/2$. One can fill in odd sizes with multiplicities differing by one before restricting to even sizes. Apply the theorem with three independent Haar unitaries and this single deterministic matrix. In the limiting free family the conjugates $u_i D u_i^*$ are involutions. A nonempty reduced product of them has trace zero by freeness, since the intervening words $u_i^*u_j$ for $i\ne j$ are centred, as are the outside unitaries and $D$. This gives the regular moments. Faithfulness identifies norms via the limits of $2r$-th roots of the traces of $(P^*P)^r$. Countably many words and polynomials with rational complex coefficients suffice for a common event, by norm approximation using unitarity.

We first take the samples in different dimensions independent. All subsequent arguments up to the coupling observation below are pathwise on this event.

### Every certificate gives a lower bound

Use $\chi_s(w)=\prod_{i\in p(w)}s_i$ and let $A(w)$ be the ordered product of the reflections in $w$.

Suppose a real inversion-symmetric, finitely supported $g$ satisfies (2) on all of $\Gamma$ at visibility $v$ and

$$
 P=\sum_w g(w)\lambda(w)\succeq0.
$$

The matrix with entries $g(x^{-1}y)$ is unitarily equivalent to $P$ by inversion of the basis indices. Twisting $g$ by $\chi_s$ preserves positivity by diagonal unitary conjugation. Call the twisted polynomials $P_s$. By sign orthogonality, for **every** triple of involutions $A$,

$$
 \tfrac18\sum_s P_s(A)=I,\qquad
 \tfrac18\sum_s s_iP_s(A)=v A_i .
\tag{5}
$$

For fixed $\epsilon>0$, eventually $P_s(A)\succeq-\epsilon I$ for all eight signs. Indeed for a fixed $c\ge\|P\|$, use norm convergence of $cI-P_s(A)$ to a norm at most $c$. Then

$$
 G_s=\frac{P_s(A)+\epsilon I}{8(1+\epsilon)}
$$

is a parent at $v/(1+\epsilon)$. Consequently $\liminf_d\tau_d\ge v$. Only finitely many fixed polynomials are transferred in each application.

In particular, by Section 2, $V_r\le\liminf_d\tau_d$ at every radius.

### From optimal parents to one infinite kernel

For any optimal parent define, using normalized trace,

$$
 f_d(w)=\operatorname{Re}\sum_s \chi_s(w)
   \operatorname{tr}_d(G_s A(w)).
$$

It is inversion symmetric. The kernel at $x^{-1}y$ before taking real parts is a sum of Gram matrices of $\chi_s(x)A(x)G_s^{1/2}$ for the normalized Hilbert–Schmidt inner product. Taking real parts preserves positivity. The diagonal is one. For empty parity the parent equations give $\operatorname{Re}\operatorname{tr}_d A(w)$. For parity $\{i\}$ they give $\tau_d\operatorname{Re}\operatorname{tr}_d(A_i A(w))$. The regular trace of a word is the indicator that it reduces to $e$.

Along a subsequence realizing $\limsup_d\tau_d=u$, take a diagonal subsequence on which every $f_d(w)$ converges. This is possible by the bound one from two-point minors. The limit $f$ satisfies (2) at $u$ by the trace identities, now without a support restriction. All its finite kernel matrices are positive.

Moreover $K_f$ defines a bounded operator with $0\preceq K_f\preceq8I$. Indeed, each of the eight sets of indices of fixed parity gives an identity principal block by (2). In a finite Gram representation the vectors within each set are orthonormal. Cauchy–Schwarz across the eight sets then bounds the squared norm of any linear combination by eight times the squared coefficient norm. Taking the column at $e$ gives

$$
 \sum_w |f(w)|^2=\|K_f\delta_e\|^2
 \le8\langle\delta_e,K_f\delta_e\rangle=8 .
$$

### Damping the infinite kernel

For coefficients $c$ supported at length $j$, the elementary Haagerup estimate is

$$
 \left\|\sum_w c(w)\lambda(w)\right\|\le (j+1)\|c\|_2 .
\tag{6}
$$

To see this, split multiplication by the number $l=0,\ldots,j$ of cancelled pairs. For a fixed $l$, write the multiplying word as $xy^{-1}$ with $|x|=j-l$, $|y|=l$ and no cancellation in $xy^{-1}$. Input $yz$ gives output $xz$ when both concatenations are reduced. Splitting off the length-$l$ input prefix is a partial isometry, omitting shorter inputs. On the prefix index use the matrix $[c(xy^{-1})]_{x,y}$ with nonreduced products set to zero, tensored with the identity on $z$. Its Hilbert–Schmidt norm on prefixes is $\|c\|_2$ by unique splitting. Joining output prefixes, discarding nonreduced concatenations, is another contraction. This counts precisely the products with $l$ cancellations, proving (6).

For $0<q<1$ the kernel $[q^{|x^{-1}y|} f(x^{-1}y)]$ is positive. On any finite subtree assign independent signs of mean $q$ to the edges and multiply them along paths from a common root. Averaging conjugation by the resulting diagonal signs gives exactly this kernel since shared edges cancel. By (6) and the square-sum bound its convolution series converges in norm. In inversion coordinates its entries are the indicated kernel.

Cutting the series at length $2r$ therefore gives a finite convolution bounded below by $-E I$, where

$$
 E=\sqrt8\sum_{j>2r}(j+1)q^j
 =\sqrt8\,q^{2r+1}\left(\frac{2r+2}{1-q}+\frac{q}{(1-q)^2}\right).
\tag{7}
$$

Here every length layer of $f$ has Euclidean norm at most $\sqrt8$. Add $E$ to the constant coefficient of the cut series and divide by $1+E$. The new polynomial is positive, satisfies every prescribed zero, and has visibility $qu/(1+E)$. The **necessity** direction in Section 2 makes this a feasible point of the finite program. Consequently

$$
 \frac{q}{1+E}\limsup_d\tau_d\le V_r\le\liminf_d\tau_d .
\tag{8}
$$

At $r=2^h$ take $q=1-2h/r$ for $h\ge3$. Then $0<q<1$, $q^{2r}\le\exp(-4h)\le r^{-4}$, $1/(1-q)\le r/6$ and $2r+2\le9r/4$. Equation (7) gives $E\le 2/r^2$. Since $\tau_d\le1$, (8) proves convergence, identifies the common value $L=\sup_r V_r$ and proves (1). For general $r$ use the preceding dyadic radius and monotonicity.

The proof gives almost sure convergence on the product coupling, hence convergence in probability for the prescribed marginal laws. In fact for each positive rational tolerance the deviation events on the product coupling are independent across dimensions and occur only finitely often almost surely. By the second Borel–Cantelli lemma their probabilities are summable. They depend only on the individual dimension laws, so the first Borel–Cantelli lemma gives almost sure convergence under any coupling across dimensions. Independence within each triple is essential to the stated random matrix input.

## 4. An integer rule for evaluating the limit

At radius $r=2^h$ as above, let $a_h$ be the maximum with $g$ restricted to $[-1,1]$ and all $T_i$ entries to $[-b^2,b^2]$, all on a common grid with denominator $8b^2r^2$. These are finite sets. Test the equalities and all principal minors of the three matrices after clearing denominators. The value is specified by integer arithmetic alone.

Mix a maximizing point from Section 2 with the identity polynomial and zero overlap matrices, giving the latter weight $1/r^2$. The identity point has local matrices $I/b$, so the mixture has spectral margin at least $1/(br^2)$. Round each distinct variable consistently to the nearest grid point, respecting inversion, symmetry, the shared one-letter coefficient and every fixed entry. Each entry of (3) involves at most four rounded terms with weights of modulus at most one. The norm error is at most $2b/(8b^2r^2)$ by row sums, smaller than the margin. The loss in visibility including mixing is at most $2/r^2$. Thus

$$
 a_h\le L\le a_h+\frac{2h}{2^h}+\frac{4}{4^h}.
$$

This gives a stopping rule at every absolute tolerance. The sizes grow rapidly. The next section uses just one feasible point, without exhaustive enumeration.

## 5. A radius-five certificate

At $r=5$ we have $b=94$. The rational data in [certificate.txt](certificate.txt) give a feasible point with $t=0.612151094934$. Each integer in a value field is the numerator with common denominator $D_{\ast}=10^{12}$. A dash in a word field means $e$.

* A line of the form `f w integer` specifies $g(w)$ by dividing the integer by $D_{\ast}$. Extend by all permutations of the three colours and by inversion. Put $g(e)=1$ and put zero at all other unspecified words. The list has 162 orbits, precisely the allowed nonconstant orbits through length ten in (2). In particular $g(i)=612151094934/D_{\ast}$ for each colour.
* A line of the form `T x y integer` specifies an entry of a symmetric matrix $T_0$ on the overlap $O_0=\{x\in B:0x\in B\}$, using group multiplication. Use unordered pairs of indices, modulo interchange of colours 1 and 2. The 993 entries represent these orbits. Obtain $T_i$ on $O_i=\{x\in B:ix\in B\}$ by sending colour 0 to $i$. In both tables the file uses the lexicographically least representative with the empty string ordered first.

For these data the matrices (3) are permutation-equivalent and positive definite. Therefore $L\ge V_5\ge612151094934/10^{12}$. The numerical search for a feasible point is dispensable once the data are given.

**Reproducing the finite arithmetic.** In the materials directory run `python -B verify.py`. The script uses integers throughout. It checks the orbit domains, constructs $bD_{\ast} Q_i$ for all three directions and checks their permutation equivalence. Symmetric fraction-free elimination tests the 94 leading principal minors for direction zero in length-then-lexicographic order. More explicitly, at index $k$ replace the remaining upper triangle by

$$
 A'_{ij}=(A_{kk}A_{ij}-A_{ki}A_{kj})/p,\quad k<i\le j,
$$

where $p$ is the previous pivot, initially one. By the Schur complement determinant identity these new entries are bordered minors and each diagonal pivot is the next leading principal minor. All divisions are checked for exactness. Strict positivity of every pivot suffices by Sylvester's criterion.

As a separate check of (3), for each pair $(e,w)$ with $|w|\le10$ the script forms the intersection of the two radius-five balls of possible centres. It is a finite connected subtree. Every orientation toward an end restricts to a choice of one exit edge from this intersection. The script sums local entries for every such exit, comparing with $bD_{\ast} g(w)$. It also tests three intentionally invalid inputs. See [check_output.txt](check_output.txt).

### Upper bound

We retain the Pauli bound of [the proposal and its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711#issuecomment-8247172867). For completeness, choose the three Hermitian Pauli involutions $\sigma_i$. Their anticommutation gives $-\sqrt3 I\preceq\sum_i s_i\sigma_i\preceq\sqrt3 I$. Tensoring with $G_s$ and summing yields

$$
 \tau_d\left\|\sum_i \sigma_i\otimes A_i\right\|\le\sqrt3 .
$$

For each fixed even power the normalized trace converges by Section 3. Every closed walk on the regular tree has identity Pauli product, since adjacent inverse steps cancel. Hence the limiting trace of the $2l$-th power counts the closed walks of length $2l$ at the root. Each Dyck path of that length gives at least $2^l$ walks, since there are at least two choices for each outward step. There are $\binom{2l}{l}/(l+1)$ such paths by the reflection principle. The $2l$-th root of this lower bound tends to $\sqrt8$. Taking first $d$ and then $l$ to infinity proves $L\le\sqrt{3/8}$. No claim of optimality for this witness is needed.

## 6. A Chebyshev bound for the earlier upper programs

This section improves the error estimate for the different hierarchy of [Titov, equation (1)](https://github.com/DTitovAI/physics-commons-research/blob/81ac484e65387040d45b3954b29558f7016a1644/pc-91626/proof.md). Denote his optimum at radius $n$ by $u_n$. In our notation one maximizes $t$ subject to the real symmetries and equalities in (2) on $B_{2n}$ and the single compression $[f(x^{-1}y)]_{x,y\in B_n}\succeq0$. The infinite kernel in Section 3 restricts to these constraints, giving $L\le u_n$. The upper program, the Gram bound, the ordinary-power argument for passing from a compression to a convolution, and the integer-grid technique are all in the earlier work. Here we use a centred Chebyshev polynomial in place of the ordinary power.

For $h\ge7$ define

$$
 N=2^h,\qquad q=1-1/N,\qquad k=4hN,\qquad
 m=8h\lceil\sqrt N\rceil,\qquad R=km,\qquad n=2R .
$$

We claim a direct link between the two finite programs,

$$
 \frac{1-1/N}{1+6/N}\,u_n\le V_{k/2}\le L\le u_n .
\tag{9}
$$

In particular $u_n-L\le7/N$. Since $n$ is of order $h^2 2^{3h/2}$ and consecutive such radii have bounded ratio, monotonicity by restriction gives

$$
 u_n-L=O\left(\frac{(\log n)^{4/3}}{n^{2/3}}\right)
$$

for all large radii.

Take any feasible $f$ for the upper program. Its matrix is between zero and $8I$, by the parity block argument. Its root column therefore gives $\sum_{|w|\le n}|f(w)|^2\le8$. Damping by $q$ preserves both matrix inequalities by the diagonal sign average. Form

$$
 F=\sum_{|w|\le k} q^{|w|}f(w)\lambda(w).
$$

Up to inversion of indices the compression of $F$ to $B_R$ differs from the damped matrix there only at lengths $k+1,\ldots,2R$. The factor two in $n=2R$ guarantees that all these layers are controlled by the column bound. By (6), the norm of the difference is at most

$$
 \sqrt8\,q^{k+1}\left((k+2)N+qN^2\right)\le 1/N ,
$$

since $q^k\le\exp(-4h)\le N^{-4}$ and $3(4h+2)\le N$ for $h\ge7$. Thus the compression has spectrum in $[-1/N,8+1/N]$.

Let $H=(F-4I)/(4+1/N)$ and $J$ its compression to $B_R$. Then $\|J\|\le1$. For the Chebyshev polynomial $C_m$ defined by $C_m(\cos\theta)=\cos(m\theta)$ we have

$$
 C_m(H)\delta_e=C_m(J)\delta_e,\qquad \|C_m(J)\delta_e\|_2\le1 .
$$

Indeed each multiplication increases support radius by at most $k$, so every intermediate vector through step $m$ stays in the ball. The column at $e$ is the coefficient vector of $C_m(H)$. Summing (6) over the lengths up to $R$ bounds its operator norm by $(R+1)^2$. For any spectral value $z$ of $H$ with $|z|>1$, the identity $|C_m(z)|=\cosh(m\operatorname{arcosh}|z|)$ implies

$$
 |z|\le\cosh\left(\frac{\log(2(R+1)^2)}{m}\right)\le1+1/N .
$$

Indeed $R=32h^2N\lceil\sqrt N\rceil$ gives $R+1\le N^4$ using $h^2\le N$ and $N\ge128$. Consequently $\log(2(R+1)^2)\le(8h+1)\log 2\le8h$ for natural logs. The argument of $\cosh$ is at most $1/\sqrt N$, and $\cosh x\le1+x^2$ for $0\le x\le1$ by its series. Hence

$$
 F\succeq[4-(4+1/N)(1+1/N)]I\succeq-(6/N)I .
$$

The polynomial $(F+(6/N)I)/(1+6/N)$ satisfies (2) at visibility $qt/(1+6/N)$ and is positive on the entire tree. Its support radius is at most $k$. Applying the necessity direction of Section 2 proves (9).
