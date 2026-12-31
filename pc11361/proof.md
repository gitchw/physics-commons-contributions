# Reciprocal periods and nondegeneracy of finite Reeb flows

## 1. Results and scope

Consider the smooth boundary of a strictly star-shaped domain in $\mathbb R^{2n}$, with its standard Liouville contact form, $n\ge 2$. Equivalently, take a supporting form on the standard contact sphere. Indeed, the radial graph $u\mapsto\sqrt{f(u)}u$ pulls the Liouville form back to $f\alpha_{\rm std}$ for $f>0$. The sphere is a prequantization via the Hopf action.

Assume **finitely many prime orbits and dynamical convexity**. We use the capping grading and require $\mu_-(x)\ge n+1$ for every closed orbit, including all iterates. Write $m=n-1$, $A_z$ for prime period, $\Delta_z$ for mean index, and $P_z$ for the transverse return map. Call a prime strongly nondegenerate if every power of $P_z$ avoids the eigenvalue $1$.

Use rational coefficients. A closed orbit is visible when its local symplectic homology is nonzero. Write $E$ for the primes with at least one visible iterate. Let $N_z$ be twice the least common multiple of the orders of the roots of unity in the spectrum of $P_z$, taking the empty least common multiple to be $1$. Write $V$ for the virtually visible primes, those with $z^{N_z}$ visible. Thus $V\subseteq E$. No equality between these sets or with the set of all primes is assumed.

For $z\in E$ put $X_z=1/\Delta_z$. These are positive and proportional, with one common factor, to $1/A_z$. In the rational span of the $X_i$ for $i\in V$, take a rational basis, regard its coordinate columns as real vectors $v_i$, and form the polytope

$$
K=\operatorname{conv}\{v_i/X_i:i\in V\}.
$$

Here division uses the actual positive real value of the number represented by the column. Changing basis acts by an invertible linear transformation. Replacing all $X_i$ by reciprocal periods gives an equivalent construction using the correspondingly rescaled basis.

**Theorem 1 (no nondegeneracy assumption).** The following conclusions hold.

1. Every vertex of $K$ labels a strongly nondegenerate, irrationally elliptic prime. Its iterates all have index parity $m$.
2. The rational spans of the reciprocal periods on $V$ and on $E$ coincide. If their common dimension is $r$, then $2\le r\le n$ and at least $r$ primes are strongly nondegenerate and irrationally elliptic.
3. If $r=n$ and $n\ge3$, then $E=V$ and $|E|=n$. Thus every other prime, if present, must be degenerate already on its first traversal and invisible on **every** iterate. In particular, if each prime has a visible iterate, full rank gives both conclusions of PC-11361. The same follows if just the first return of each prime is nondegenerate and the reciprocal prime periods have rank $n$. No nondegeneracy of covers is needed in this last criterion.

For example, if there are exactly $n$ primes and their reciprocal periods are rationally independent, both conclusions follow even without any visibility hypothesis, for all $n\ge2$. More generally for exactly $n$ primes it suffices that all normalized columns be vertices. See §6 for finite quotients and noncontractible primes.

**Theorem 2 (parity in the nondegenerate case).** Now assume strong nondegeneracy for all primes. Let $r$ be the rational rank of all reciprocal prime periods. Let $q$ count the alternating primes, those whose index parity changes on even iteration. Then

$$
q=1\ \Longrightarrow\ n\ge 2r,\qquad
q\ge2\ \Longrightarrow\ n\ge \max\{q+3,3r-5\}.
$$

In particular, if $2r>n+1$ then $q=0$, there are exactly $n$ primes and **every** closed orbit has parity $m$. The $q=1$ inequality is sharp for the numerical matching conditions used below.

These are partial results on [PC-11361](https://openrsi.foundation/openrsi-physics/commons/p/PC-011361/), corresponding to the second part of [Abreu–Macarini, §9, Question 3](https://arxiv.org/html/2607.01219v2). They leave open general orbifold prequantizations and the removal of the stated hypotheses. No genericity of the given form or of its periods is assumed.

## 2. Inputs and the vertex argument

We use three preprints. Their cited results are mathematical inputs throughout.

- [CGG1, Çineli–Ginzburg–Gürel, 2410.13093v4](https://arxiv.org/html/2410.13093v4), Corollary D, Theorem E, Theorem 4.1, Remark 4.2 and (4.1). There are exactly $n$ elements of $V$, with pairwise irrational period ratios. All positive multiples of $N_i$ give visible iterates for $i\in V$. The visible closed orbits have distinct actions and one-dimensional rational local equivariant homology $\mathrm{CH}$, in a degree $h$ which increases strictly with action and runs bijectively through $m+2,m+4,\ldots$. They have a common action to mean index ratio. Homogeneity gives the same ratio for their underlying primes in $E$. Positivity follows from dynamical convexity and the index bound below.
- [LLW, Li–Liu–Wang, 2510.06597v1](https://arxiv.org/html/2510.06597v1), Theorem 1.8 and (3.4)–(3.5). In particular, if $x=z^a$ is an admissible iterate, $|d-\Delta_x|<1/2$ for an integer $d$, and $h(x)=\mu_+(x)=d+m$, then the rational $\mathrm{CH}$ of any other admissible iterate of $z$ is supported only at its own upper index. Admissibility means that the algebraic multiplicity of $1$ is unchanged. The base $z$ here may itself be an iterate. Finiteness ensures isolation throughout.
- [CGG2, Çineli–Ginzburg–Gürel, 2611.17542v1](https://arxiv.org/html/2611.17542v1), §2.1, proof of Theorem D, Corollary 4.3 and §§3–5. We specify where its different inputs apply. Its Theorem D gives two irrationally elliptic primes under our initial hypotheses. Its Theorem A assumes nondegeneracy and gives $n$ non-alternating primes and $q\le\max(0,n-3)$.

In particular, CGG1 (2.9) and LLW (3.4)–(3.5) give, at a visible orbit $x$,

$$
\Delta_x-m\le\mu_-(x)\le h(x)\le\mu_+(x)\le\Delta_x+m,
\qquad \mu_+(x)-\mu_-(x)=\dim\ker(P_x-I).
\tag{1}
$$

We first prescribe the order of the iterates close to a common even mean index. The normalized columns lie in the affine hyperplane where evaluation in the chosen basis equals $1$. They are distinct by irrationality. Let $i$ label a vertex. On the rational span choose a $\mathbb Q$-linear map $f$ to $\mathbb R$ for which $f(X_i)/X_i$ is strictly largest among the $n$ ratios. This is strict separation of that vertex from the convex hull of the other points. Extend to the span with $1$ adjoined, and subtract $f(1)$ times the inclusion into $\mathbb R$. This translates every ratio equally and gives $f(1)=0$.

Let $D$ be a common multiple of all $N_j$ for $j\in V$. There exist arbitrarily large even integers $d$ and positive multiples $k_j$ of $D$ with

$$
d X_j-k_j=\epsilon f(X_j)+o(\epsilon)\qquad(j\in V)
\tag{2}
$$

as $\epsilon\downarrow0$. To see this, write $X_j=(a_{j0}+\sum_l a_{jl}b_l)/H$ with integer coefficients and $H>0$, using a rational basis $1,b_1,\ldots,b_s$. Take $d=2DHt$. By simultaneous irrational rotation, choose arbitrarily large positive integers $t$ with

$$
t b_l-u_l=\epsilon f(b_l)/(2DH)+O(\epsilon^2)
$$

for integers $u_l$. Indeed every nonzero integer Fourier mode of the sequence $t(b_1,\ldots,b_s)$ has average zero by a geometric sum, so trigonometric polynomial approximation gives visits to every open box in the torus, also on every tail. Now set $k_j=2D(a_{j0}t+\sum_l a_{jl}u_l)$. This proves (2), with $k_j>0$ for large $t$.

The resulting visible iterates have mean indices $k_j/X_j=d-\epsilon f(X_j)/X_j+o(\epsilon)$. All lie within $1/2$ of $d$ for small $\epsilon$. By integrality and (1), their $n$ different degrees lie in $[d-m,d+m]$ and have parity $m$. There are exactly $n$ such slots. The action order is the mean-index order, so $i$ gets the bottom slot. Reversing $f$ gives the top slot for the same prime, in a possibly different block.

Call the two iterates $x_-$ and $x_+$, with centers $d_-$ and $d_+$. Equation (1) forces $\mu_+(x_+)=h(x_+)=d_{+}+m$ and $\mu_-(x_-)=h(x_-)=d_{-}-m$. Both are admissible iterates of $i^{N_i}$, since all root-of-unity eigenvalues have already become $1$. Apply LLW Theorem 1.8 from $x_+$ to $x_-$. Visibility at $x_-$ now forces $h(x_-)=\mu_+(x_-)$. Thus $P_{x_-}$ has zero nullity. Its exponent was divisible by every root order, proving strong nondegeneracy of $i$.

Finally $|\mu(x_+)-\Delta_{x_+}|>m-1/2$. The estimate after CGG2 (2.3) bounds this by half the unit-circle spectral dimension, so all eigenvalues lie on the circle. The nonsemisimple estimate in the last paragraph of the proof of CGG2 Theorem D would bound it by $m-2$ if there were a nontrivial Jordan block. There are no roots of unity, in particular no $-1$. Hence the iterate and the prime are semisimple and irrationally elliptic. Each rotation plane contributes odd index at every iteration, and loops change the index by even integers. This proves part 1. Since the columns span a space of dimension $\dim_{\mathbb Q}\operatorname{span}_{\mathbb Q}\{X_i:i\in V\}$, at least that many vertices are necessary.

## 3. A projection identity for possibly degenerate primes

Here and in §4 the flow can still be degenerate. We treat the visibility of each iterate separately.

Let $w_z(a)$ indicate visibility of $z^a$ for $z\in E$. Then

$$
w_z(a)=w_z(\gcd(a,N_z))
      =\sum_{\substack{d\mid N_z\\d\mid a}} c_{z,d},\qquad
\rho_z=\sum_{d\mid N_z}c_{z,d}/d>0 .
\tag{3}
$$

For the first equality put $g=\gcd(a,N_z)$. The iterate $z^a$ is admissible over $z^g$, because every root order dividing $a$ divides $g$. If $a/g$ is even then $g$ is even. In that case the negative real eigenvalues in $(-1,0)$ of $P_z^g$ have even total multiplicity, since only nonreal conjugate pairs can contribute. Thus CGG1 Lemma 2.8 applies in both the odd and even cases. It gives equality of equivariant Euler characteristics, which detect visibility here by CGG1 Corollary D and (2.10). The second equality follows by divisor inversion on $N_z$, giving integer coefficients. Their sum is $w_z(N_z)=\mathbf 1_{z\in V}$. Their weighted sum $\rho_z$ is the average of $w_z$ over a full period, strictly positive by definition of $E$.

Fix a vertex $i$. All $i^k$ are good, nondegenerate and visible. Write $U=\operatorname{span}_{\mathbb Q}\{X_z:z\in E\}$ and $\pi_i:U\to U/\mathbb Q X_i$ for projection. For $z$ with $\pi_i X_z\ne0$, assign it the one-dimensional rational subspace $\mathbb Q\pi_i X_z$. Call such a subspace occupied if it contains $\pi_i X_j$ for some other $j\in V$.

**Projection identity.** For any unoccupied subspace $L$ of dimension one,

$$
\sum_{\substack{z\in E,\ \pi_i X_z\ne0\\\mathbb Q\pi_i X_z=L}}
 \rho_z\,\pi_i X_z=0.
\tag{4}
$$

Here and below $\pi_i X_z$ means $\pi_i(X_z)$. The coefficients in (4) are positive rationals. The sign changes in (3) must be retained to prove this identity.

Indeed, counting all visible actions up to and including $kA_i$ using CGG1 Theorem E gives

$$
\mu(i^k)=m+2\sum_{z\in E}\sum_{d\mid N_z}c_{z,d}
  \left\lfloor\frac{kX_z}{dX_i}\right\rfloor.
\tag{5}
$$

There is no tie between visible actions. A rational ratio with an invisible iterate at the threshold causes no difficulty. By CGG2 (2.4), the left side is

$$
m+bk+2\sum_{a=1}^{m}\lfloor k\theta_a\rfloor
$$

for some integer $b$ and irrational rotation numbers $0<\theta_a<1$. Take $k=B l$ where $B$ is a common denominator of the **rational** frequencies $X_z/(dX_i)$ in (5), or $1$ if there are none. Those terms are linear in $l$. All remaining frequencies and the $B\theta_a$ are irrational.

Apply CGG2 Corollary 4.3 to the resulting difference of floor sums, affine in every positive integer $l$. Put positive coefficients on the left, negative ones on the right with reversed sign, and all rotations on the right. Use multiplicities. Entries on opposite sides may be paired if they agree modulo $\mathbb Z$, and entries on the same side if they sum to an integer. The corollary gives a partition into such pairs.

Multiply frequencies by $X_i/B$ and project modulo $\mathbb Q X_i$, extending the ambient rational space to include the rotations $X_i\theta_a$. Every projected entry is nonzero. In each pair the two projected vectors, signed by side, sum to zero. In particular each pair lies on a single rational line. An orbit entry has projected vector $\pi_i X_z/d$ before taking its side into account.

To count the rotation entries on each line, choose a rational-linear functional to $\mathbb R$ on the quotient which is positive on the projected $X_j$ for all $j\in V$ other than $i$. Such a functional exists by strict exposure, subtracting the value of the exposing ratio at $i$ times evaluation and choosing the sign. On the enlarged quotient, perturb this functional slightly to avoid the finitely many hyperplanes on which a projected entry evaluates to zero. Strict positivity on the indicated virtual entries is preserved. On each line, sum the signs of the functional on the entries, weighted by side ($+1$ left, $-1$ right). Each pair contributes zero. By (3) the orbit entries contribute exactly the number of other virtual primes on that line. The sum over lines is $n-1=m$, so **all** $m$ rotation entries must have positive functional value. Consequently each line contains exactly as many rotation entries as other virtual primes on it.

There is therefore no rotation on an unoccupied line. Summing the signed projected vectors on that line, instead of just their signs, gives (4) by (3).

## 4. Span, full rank, and commensurable periods

Put $U_0=\operatorname{span}_{\mathbb Q}\{X_i:i\in V\}$. At any vertex $i$, every prime outside $U_0$ (meaning $X_z\notin U_0$) projects to an unoccupied line, and every prime projecting to that same line also lies outside $U_0$. Summing (4) on these lines gives

$$
\sum_{X_z\notin U_0}\rho_z X_z\in\mathbb Q X_i.
$$

There are at least two vertices by pairwise irrationality on $V$. Their rational lines have zero intersection. All terms of this sum are positive as real numbers, so the sum is empty. This proves $U=U_0$ and part 2.

Suppose $r=n\ge3$. All virtual primes are vertices. Expand $X_z=\sum_j a_{zj}X_j$ in the virtual basis, and put $s_z=\#\{j:a_{zj}\ne0\}$. For any ordered pair $j\ne k$, take a vertex $i$ different from both. The primes with $a_{zj}a_{zk}\ne0$ project at $i$ to a union of whole unoccupied lines among the entries. In fact neither coordinate is lost under this projection, and an occupied line is a coordinate axis. Taking the $j$ coordinate of (4) and summing gives

$$
\sum_{z:\,a_{zj}a_{zk}\ne0}\rho_z a_{zj}=0.
$$

Multiply by $X_j$ and sum over ordered pairs. This yields

$$
0=\sum_{z\in E}\rho_z(s_z-1)X_z.
$$

Thus $s_z=1$ for every $z$. This calculation uses positivity of the original numbers, even though basis coordinates can be negative.

### 4.1. One arithmetic progression per ray

Fix $j\in V$. The primes on its ray have $X_z=t_zX_j$ for positive rationals $t_z$. Apply the pairing in §3 at another vertex $i$. On the line through $\pi_i X_j$ there is just one rotation, with positive functional value. All orbit entries before taking sides have positive functional value there. Consequently orbit entries can pair with one another only across sides, and then their projected vectors must be equal. This requires **equal rational multipliers** $t_z/d$. The single rotation pairs with one positive orbit entry. Accordingly the signed multiplicity of each multiplier is zero except at one positive rational $T$, with multiplicity one. For every $u>0$ the count on this ray through action $u A_j$ is

$$
\sum_{z:\,X_z\in\mathbb Q X_j}\sum_{d\mid N_z}
 c_{z,d}\lfloor u t_z/d\rfloor=\lfloor uT\rfloor.
\tag{6}
$$

The equality now holds for real arguments because the multipliers themselves have been matched. The count jumps at $u=1$ since $j$ is visible, so $T$ is a positive integer. If $T>1$, for a prime number $p\mid T$ there is a rationally visible closed orbit at $A_j/p$. Its underlying prime differs from $j$. This possible subdivision requires a separate argument.

### 4.2. Excluding a subdivision by a prime

We prove the following observation for the original flow. If $j$ is a strongly nondegenerate elliptic prime, no rationally visible closed orbit can have action $A_j/p$ for a prime number $p$.

Suppose otherwise. In a narrow window isolating $A_j/p$, the original rational window rank is positive by CGG1 (2.19). Hence the $\mathbb F_p$ window rank is positive too, by the universal coefficient theorem for the finite free integral filtered quotient in CGG1 §2.3. At $A_j$ the prime $j$ is itself $\mathbb F_p$-visible, since it is a nondegenerate simple orbit (equivalently use coefficient comparison on its local Floer complex, CGG1 §2.4.1). By CGG1 Corollary D **for this field**, every other orbit with that action has zero local symplectic homology over $\mathbb F_p$.

To separate the coincident actions, multiply the contact form by $1+\eta\chi$ with $\chi$ smooth, equal to one near the image of $j$ and supported away from all other prime images. This is possible by finiteness and disjointness. The new form for small $\eta>0$ is again realized by a star-shaped domain. Close to $j$ the flow is just rescaled in time, and near all other prime images it is unchanged. No new bounded-period orbit occurs near the two actions for sufficiently small $\eta$. Otherwise a sequence with $\eta\to0$ and periods in fixed compact positive intervals would have a subsequence converging to a periodic trajectory of the old flow by compactness and smooth dependence of flows. The whole trajectory would then lie in a neighborhood where $\chi$ is constant, giving an old trajectory up to time rescaling.

Thus the only change near the two levels is that $j$ moves to $(1+\eta)A_j$. Fix such a small $\eta$, and then choose a sufficiently narrow interval $I$ around $A_j/p$ with regular endpoints so that $pI$ misses the moved action. By discreteness the two windows contain only the unmoved levels in question, allowing an empty upper window. Local groups of unmoved orbits are unchanged since their germs are unchanged (CGG1 §2.4.1). By (2.19) the lower window has positive rank over $\mathbb F_p$ while the upper has rank zero. This contradicts CGG1 Theorem 2.5, $\dim\mathrm{SH}^{pI}\ge\dim\mathrm{SH}^{I}$ over $\mathbb F_p$ for the perturbed domain. We used Corollary D only on the original flow.

For precision about isolation, CGG1 uses a background assumption (BA) of isolation at all periods. The change near $j$ guarantees isolation up to a chosen fixed cutoff above the two windows, by taking $\eta$ sufficiently small. One can apply Smith on a further arbitrarily close bumpy approximation of the changed form, available by [Cristofaro-Gardiner–Mazzucchelli, Appendix A, Proposition A.1](https://arxiv.org/pdf/1901.10617) (take any small flow box). Both fixed windows on that approximation compute exactly the sums of local groups just used. Indeed the endpoints stay regular, and by compactness all orbits in each window lie in the isolating neighborhoods of its single old level. In the small-perturbation construction of the window quotient and local complexes (CGG1 §§2.3–2.4, (2.19)), action differences within that window tend to zero. Floer cylinders joining different isolating neighborhoods would require energy bounded away from zero by the local compactness estimate of §2.4.1. Thus the quotient splits into the local complexes, including the zero complex for an empty window. This uses only the finite cutoff, and both windows can use the same sufficiently close approximation. No conclusion about nondegeneracy passes from that approximation to the given form.

It follows that $T=1$. The iterates of $j$ already give every jump in (6). This leaves no other eventually visible prime on its ray. Applying this to every ray proves $E=V$. A nondegenerate simple orbit is good and visible by CGG1 §2.4.1, even if a later iterate degenerates. This finishes Theorem 1.

## 5. Alternating primes and rank

We now assume full nondegeneracy. By CGG2 Theorems 2.1 and 5.2 and the passage to Definition 3.1 in the proof of Theorem A, we have the following data from Definition 5.1. Let $X$ denote the $n$ reciprocal mean indices of non-alternating primes and $Y$ the $q$ reciprocal mean indices of alternating primes. All elements of $S=X\cup Y$ are positive with pairwise irrational ratios. For each $z\in S$, there are at least $q$ disjoint pairs summing to integer multiples of $z$ in

$$
(S\setminus\{z\})\ \sqcup\ \{-y/2:y\in Y,\ y\ne z\}.
\tag{7}
$$

These results are used only after the nondegeneracy assumption. Good iterates have parity $m$, so absence of $Y$ proves lacunarity. We may suppose $q>0$.

Form the normalized polytope of **all** of $S$ by the construction in §1. Its vertices span the full rational space of dimension $r$ before normalization. Indeed the normalized vertices span over the reals, rescaling each column preserves rank, and the original columns are rational. For any vertex $e$, choose a rational-linear functional vanishing on $e$ and strictly positive on $S\setminus\{e\}$ as in §3. Every pair at $e$ uses a negative entry of (7), so $e\in X$ and every negative entry must be used. This is the separation argument of CGG2 Lemma 6.2.

For each $y\in Y$ we therefore have $u=y/2+k e$ with $u\in S\setminus\{e\}$ and $k$ a nonzero integer. If $u\in Y$, repeat at the **same** vertex with $u$ replacing $y$. The functional strictly halves at every step, so the chain terminates in $X$. In particular, for some $x\in X\setminus\{e\}$,

$$
x=2^{-h} y+c e,\qquad h\ge1,\quad c\in\mathbb Q\setminus\{0\}.
\tag{8}
$$

The coefficient $c$ cannot vanish by irrationality.

### 5.1. A single alternating prime

Suppose $Y=\{y\}$. Group the elements of $X$ by the rational lines of their projections modulo $\mathbb Q y$. None projects to zero. At least $r-1$ groups contain vertices, since the projected vertices span. Each such group contains at least two elements by (8), now with $h=1$.

The pair required at $y$ in (7) must be in one group. A two-element group containing a vertex $e$ cannot supply it. Its other element is $x=y/2+ke$, and $x+e$ could be proportional to $y$ only for $k=-1$, giving $y/2$ rather than an integer multiple.

If $n\le2(r-1)+1$, this forces exactly $r-1$ groups, all containing vertices, one of size three and all others of size two. Their projected directions are independent. Write $G$ for the size-three group. For each $z\in G$, a pair at $z$ cannot use an element from outside $G\cup\{y,-y/2\}$. Indeed a nonzero projected component on another direction would have to cancel with the other member, leaving zero projection, while a nonzero multiple of $z$ has nonzero projection. A zero sum is impossible by the irrational-ratio property. The pair at $y$ also lies in $G$. Thus $G$ and $\{y\}$ alone satisfy (7) and the irrational-ratio condition for $m'=2$, $q'=1$. This contradicts CGG2 Theorem 5.4 for numerical data. Hence $n\ge2r$.

**Sharpness for (7).** Start with the $m=3$ instance of CGG2 §6.3.1. Choose $0<a<b$ and $0<u_l<b$ for $1\le l\le r-2$, with $a,b,u_1,\ldots,u_{r-2}$ rationally independent. Set

$$
Y=\{2b\},\qquad X=\{a,a+b,a+2b,b-a\}\cup
\bigcup_{l=1}^{r-2}\{u_l,b-u_l\}.
$$

The coefficient vectors are pairwise nonproportional and have rank $r$. For the first four targets in order, use the sums $(a+b)-b$, $(a+2b)-b$, $a+2b$ (the entries $a$ and $2b$), and $a-b$. At $2b$ use $(a+b)+(b-a)$. At either member of an added pair use its partner and $-b$. This realizes $n=2r$ in the matching model only. No realization by a flow is claimed.

### 5.2. At least two alternating primes

Take two distinct $y_1,y_2\in Y$ and let $L$ be their rational span of dimension two. For $r=2$ the desired $3r-5$ bound is immediate. Otherwise consider the nonzero projections of $X$ modulo $L$, grouped by rational line. At least $r-2$ groups contain vertices. Each such group has at least three members. In fact a vertex $e$ in the group has partners $x_1,x_2$ furnished by (8) for $y_1,y_2$. They are distinct since $e,y_1,y_2$ are independent.

A group of exactly three contains at most one vertex. If $x_1$ were also a vertex, (8) at $x_1$ for $y_2$ would need an element in this group, different from $x_1$, lying in the plane spanned by $x_1,y_2$. Neither $e$ nor $x_2$ is in that plane, as seen by taking coordinates in $e,y_1,y_2$. The same argument works for $x_2$.

Consequently $n\ge3(r-2)$, and equality would leave just $r-2$ triples with at most $r-2$ vertices altogether, too few to span rank $r$. Hence $n\ge3r-5$. The additional $n\ge q+3$ is CGG2 Theorem A. In particular $n\ge2r-1$ when $r\ge4$, and for $r\le3$ it follows from $n\ge q+3$. This proves Theorem 2.

## 6. A finite-cover consequence for all free homotopy classes

Let a prequantization as in PC-11361 have the standard contact sphere as a finite contact cover, with the lifted form supporting the standard coorientation. This includes the standard contact lens spaces obtained from free cyclic unitary actions commuting with the Hopf circle. Assume dynamical convexity **on contractible closed orbits downstairs**, using the lower capping index bound $n+1$, and finitely many primes downstairs. Every closed orbit upstairs is contractible and its disk projects to a capping with the same index. Conversely a downstairs prime has finitely many lifted components, each a prime upstairs of period an integer multiple of its period. All components have the same covering degree over this orbit, since the sphere cover is universal and regular. Thus the hypotheses of Theorem 1 apply upstairs.

Two different virtually visible primes upstairs cannot project onto the same simple trajectory, by distinctness of their periods. Hence there are at least $n$ downstairs primes. Each of the vertex primes upstairs gives a distinct downstairs prime with strongly nondegenerate irrationally elliptic return. Indeed the upstairs return is conjugate to a positive power of the downstairs return. A root of unity, an eigenvalue off the unit circle, or a nontrivial Jordan block at a nonzero eigenvalue would persist as an obstruction in that power. In particular the lower bound $r$ from the lift counts distinct downstairs primes too.

If there are exactly $n$ downstairs primes and the normalized reciprocal-period columns of those primes are all vertices, the $n$ virtual lifts represent them all. The vertex property is unchanged by the individual positive integer covering factors and the common scaling from $1/A$ to $1/\Delta$. This proves both conclusions for **all** closed orbits downstairs, even without any initial nondegeneracy condition. The same descent works when the lift has $r=n\ge3$ and every lifted prime has a visible iterate, by Theorem 1. In each case the parity $n-1\bmod 2$ follows from irrational ellipticity in the transverse dimension $2n-2$, independently of trivialization. No parity inference from an even covering index alone is used.

## 7. Relation to prior bounds

[LLW, Theorem 1.7](https://arxiv.org/html/2510.06597v1) gives two irrationally elliptic primes at exactly $n$ primes. [CGG2, Theorems A and D](https://arxiv.org/html/2611.17542v1) give the stated alternating upper bound with nondegeneracy and the two-prime ellipticity guarantee without it. [Gürel, Theorem 1.7 and Remark 1.12](https://arxiv.org/pdf/1401.2665) bound the size of an independent reciprocal-mean-index family for perfect nondegenerate forms. Here the new steps are selection of individual vertices by opposite returns, the projection identity with actual visibility weights, the exclusion of hidden subdivisions of a visible arithmetic progression, and the rank restrictions on alternation. We make no assertion that the rank is generically maximal. The distinction between all closed orbits and a contractible class matters in comparing these statements with [Abreu–Macarini, Theorem 1.6 and Remark 1.7](https://arxiv.org/html/2406.08462v3).
