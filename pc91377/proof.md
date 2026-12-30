# Critical mass and coefficient bounds for fixed planar site animals

## 1. Statement and scope

An animal is a finite nonempty connected vertex set in the nearest-neighbor square lattice. We take translation classes only, with arbitrary holes and no marked vertex. Write

$$
a_n=\#\{A: |A|=n\},\qquad \rho=1/\lambda,\qquad
b_n=a_n\rho^n,\qquad p_n=n b_n .
$$

Normalize each representative by setting its two coordinate minima to zero. All sums over animals use one representative per class. A finite set has trivial translation stabilizer, so $p_n$ is also the weight at $\rho$ of the size-$n$ sets containing the origin. We use natural logarithms. Ordinary concatenation gives $a_{i+j}\ge a_i a_j$ (Klarner, as proved in [B, Lemma 1]). One can place two sets in consecutive disjoint column ranges with their extreme sites adjacent and recover the cut by the first size. Thus $0<b_n\le 1$ by supermultiplicativity and the growth limit. The growth rate is finite by encoding with a traversal of a spanning tree.

**Theorem 1.** For each fixed $0<\alpha<1/2$ there is $c_\alpha>0$ such that for all large $N$,

$$
\sum_{N^\alpha\le n\le N} p_n \ \ge\ c_\alpha(\log N)^{5/4}. \tag{1}
$$

In particular,

$$
\limsup_{n\to\infty}\frac{n^2 b_n}{(\log n)^{1/4}}>0 . \tag{2}
$$

This excludes $a_n=O(\lambda^n/n^2)$ and, more generally, $b_n=o(n^{-2}(\log n)^{1/4})$. For a pure power $a_n\sim C\lambda^n n^{-\theta}$ with $0<C<\infty$, the range left by this result and the Madras upper bound for site animals [B, Remark 4] is $1/2\le\theta<2$.

**Theorem 2.** Uniformly as $n\to\infty$,

$$
-\log b_n\le \frac{15}{16\log 2}(\log n)^2+O(\log n),
\qquad
\frac{a_{n+1}}{\lambda a_n}=1+O\left(\frac{\log n}{\sqrt n}\right). \tag{3}
$$

**Theorem 3.** For $h>0$ and sufficiently large $n$ let $W_h(n)$ be the arithmetic mean of $p_m$ over $n\le m<n+\lfloor h\sqrt n\rfloor$. For any fixed $0<C<\infty$,

$$
p_n\to C
\quad\Longleftrightarrow\quad
W_1(n)\to C\ \text{ and }\ W_{\sqrt 2}(n)\to C . \tag{4}
$$

Theorems 1 and 2 are unconditional. Theorem 3 does not establish either window limit. PC-91377 asks for convergence of $p_n$ to a strictly positive finite constant. The bounds here still allow other powers, oscillations and slowly varying factors.

## 2. A planar estimate for disjoint placements

For fixed representatives $B,C$ of sizes $i,j$, let $T(B,C)$ count integer vectors $t$ for which $B$ and $C+t$ are disjoint with at least one nearest-neighbor contact. This counts relative translations, even if different translations give equivalent unions. The elementary bound is $4ij$ [A, Observation 3 and §4]. We prove

$$
T(B,C)\le K\,\frac{ij}{\sqrt{\log(2+\min(i,j))}} \tag{5}
$$

with an absolute constant $K$. We give the details because the logarithmic saving rules out the endpoint $\theta=2$.

### 2.1. Chord errors across scales

Traverse every edge of a spanning tree of $B$ in both directions by a depth-first tour. Interpolate linearly at unit speed, then wait at the endpoint so the total duration $L$ is the least power of two at least $2i$. This gives a 1-Lipschitz curve $f:[0,L]\to\mathbb R^2$ with $2i\le L<4i$, including the one-site case. Define $g$ for $C$ with duration $M$ in the same way.

For any dyadic interval $I$ in the bisection of $[0,L]$ down to unit intervals, let $f_I$ be the linearly parametrized chord and set

$$
\delta_I=|I|^{-1}\sup_I |f-f_I|,\qquad
e_I=|I|^{-1}|f(\operatorname{mid} I)-f_I(\operatorname{mid} I)|.
$$

Use $e_I=0$ on unit intervals. If $v_I$ is the chord velocity, the difference between each child velocity and $v_I$ has norm $2e_I$. Expanding squares and telescoping gives

$$
4\sum_I |I|e_I^2=\sum_{|I|=1}|v_I|^2-L|v_{[0,L]}|^2\le L .
$$

At each refinement the interpolant changes by a tent on each subinterval. For the depth-$r$ descendants $\mathcal D_r(I)$, this gives

$$
\delta_I\le\sum_{r\ge0}2^{-r}\max_{J\in\mathcal D_r(I)} e_J .
$$

Empty maxima are zero. Squaring by Cauchy–Schwarz with weights $2^{-r/2}$ gives $\delta_I^2\le K_1\sum_r 2^{-3r/2}\sum_{J\in\mathcal D_r(I)}e_J^2$. Multiply by $|I|$, sum over ancestors and use $\sum_r 2^{-r/2}<\infty$. Hence

$$
\sum_I |I|\delta_I^2\le K_2 L . \tag{6}
$$

The same inequality holds for the second tour, with errors denoted by $\eta_J$.

### 2.2. A boundary strip

At a common dyadic length $\ell$, take one interval $I$ from the first tour and one $J$ from the second. On the rectangle $I\times J$ the map $F(s,u)=f(s)-g(u)$ differs from the affine map $H(s,u)=f_I(s)-g_J(u)$ by at most $E=\ell(\delta_I+\eta_J)$. Write $P=H(I\times J)$. All curve norms and distances in this section are Euclidean.

A valid integer translation $t$ cannot belong to the image of $F$. Indeed, an intersection of the two translated lattice tours would give a shared lattice vertex. Perpendicular unit lattice edges meet only at endpoints, and collinear intersecting unit edges with integer endpoints share an endpoint. Constant portions are at lattice vertices as well.

If a contact is witnessed by tour times in $I,J$, then $\operatorname{dist}(t,P)\le 1+E$. Moreover, if $P$ is nondegenerate, every point $t$ inside $P$ at distance greater than $E$ from its boundary belongs to the image of $F$. To see this, the continuous map

$$
x\longmapsto H^{-1}(t+H(x)-F(x))
$$

takes the closed rectangle into itself. Brouwer's fixed point theorem yields $F(x)=t$. Thus all valid vectors witnessed here lie within $1+E$ of the boundary. In the degenerate case use the entire segment or point as the boundary.

Each of the four sides has length at most $\ell$. Placing unit squares with disjoint interiors about the lattice points and enlarging the strip by one bounds their number by $O(\ell(1+E)+(1+E)^2)$. Since both normalized errors are bounded by 2, this is

$$
O\big(\ell^2(\delta_I+\eta_J+\ell^{-1})\big).
$$

Sum over all interval pairs. Every contact has witness times, so for every common scale

$$
\frac{T(B,C)}{LM}
\le K_3\left(
\frac{\ell}{L}\sum_{|I|=\ell}\delta_I+
\frac{\ell}{M}\sum_{|J|=\ell}\eta_J+\ell^{-1}\right).
$$

The squares of the first averages sum to at most $K_2$ over scales by (6) and Cauchy–Schwarz. The same holds for the second averages, and $\sum_\ell\ell^{-2}$ over dyadic lengths is bounded. Squaring and summing over $1+\log_2\min(L,M)$ scales proves (5). This argument uses planarity at the intersection step. It is compatible with the near-quadratic examples in [A, Theorem 4].

## 3. A critical lower bound in four consecutive span bands

Define $d(A)$ as the larger of the numbers of occupied rows and columns. Since the projections are intervals, $d(A)\le |A|\le d(A)^2$. For $k\ge0$, band $k$ consists of the animals with $2^k\le d(A)<2^{k+1}$. Set

$$
Q_k(m,z)=\sum_{A\text{ in band }k,\ |A|\le m}d(A) z^{|A|},
\qquad Q_k(z)=Q_k(\infty,z),\qquad
P_k=\sum_{A\text{ in band }k}|A|\rho^{|A|}.
$$

Each band is finite. For $k\ge3$, $m\ge1$ and $z>0$ we claim

$$
Q_k(m,z)\le 2304\left(\sum_{h=k-2}^k Q_h(m-1,z)\right)^2 . \tag{7}
$$

Fix one spanning tree per animal by a deterministic rule on its normalized representative. Break all ties deterministically. Choose an axis attaining $d=d(A)$ and a tree path between the two extreme levels $0,d-1$ of this coordinate, starting at level 0. For each integer $\lceil d/4\rceil\le s\le\lfloor 3d/4\rfloor$, cut the first edge crossing from $s-1$ to $s$. There are at least $d/4$ distinct such cuts. The two tree components yield connected site sets $B,C$ with spans between $d/4$ and $d$, since the first component reaches levels $0,s-1$ and the second reaches $s,d-1$. Extra contacts in the induced lattice graph do not matter.

Order the pieces from the starting end. Given both normalized shapes and their relative translation, the original set is their union up to translation. Its chosen tree is then fixed, and exactly one edge of that tree crosses the specified partition. Thus different marked cuts cannot give the same data. In particular, this counts no multiplicity of spanning trees.

For shapes in bands $k-2$ through $k$, each coordinate of the relative displacement of the bounding-box minima has at most $d(B)+d(C)+1$ choices if there is contact. Consequently

$$
T(B,C)\le(d(B)+d(C)+1)^2\le 576\,d(B)d(C).
$$

Here both spans are at least $2^{k-2}$ and less than $2^{k+1}$. Sum the cuts with weight $z^{|B|+|C|}$ and multiply by four to get (7). Applying (5) instead gives another absolute constant $K_4$ with

$$
Q_k(\rho)\le\frac{K_4}{\sqrt{k}}\left(\sum_{h=k-2}^k P_h\right)^2 . \tag{8}
$$

Indeed each child has at least $2^{k-2}$ sites. No hypothesis on the distribution of sizes at a given span enters either inequality.

**Propagation at the radius.** Let $\varepsilon=1/22000$, so $2304(3\varepsilon)^2<\varepsilon$. For any $r\ge3$ at least one of $Q_{r-2}(\rho),Q_{r-1}(\rho)$ is at least $\varepsilon$. Otherwise, by finiteness of these two bands we could increase $z$ slightly above $\rho$ while keeping both below $\varepsilon$. At this $z$ induct on the cutoff $m$, starting at zero, simultaneously in all $k\ge r$. Inequality (7) would give $Q_k(m,z)\le\varepsilon$ throughout, since every child has strictly fewer sites. This induction handles the term with the same band index on the right. Letting $m$ increase gives $Q_k(z)\le\varepsilon$ for all $k\ge r$.

For fixed large $n$, its animals can only meet bands with $2^k\le n$ and $2^{k+1}>\sqrt n$. Therefore $a_n z^n\le \varepsilon(1+\log_2 n)$ for all sufficiently large $n$, contradicting $(a_n z^n)^{1/n}\to\lambda z>1$.

For each $r\ge5$ apply (8) to the band just found. We obtain

$$
\sum_{h=r-4}^{r-1} P_h\ge c\,r^{1/4} . \tag{9}
$$

Take multiples of four with $4+\alpha\log_2 N\le r\le(\log_2 N)/2$. The bands are disjoint, and every contributing animal has between $N^\alpha$ and $N$ sites. There are $\Omega_\alpha(\log N)$ such indices for large $N$. This proves (1). Dividing (1) by $\sum_{N^\alpha\le n\le N}(\log n)^{1/4}/n=O((\log N)^{5/4})$ gives (2), even with a witness in each such window. This is a statement about high coefficients somewhere in a window.

## 4. A bound at every size

We use an independent size partition and then use the pattern theorem to control a short remainder.

### 4.1. A high coefficient in each dyadic interval

For every integer $K\ge1$,

$$
\sum_{s=K+1}^{2K} b_s \ \ge\ \frac{\rho}{16K^2}. \tag{10}
$$

Root a spanning tree at any site and partition its edges into connected blocks with $K$ through $2K-1$ edges and a final connected remainder with fewer than $K$ edges, possibly a single vertex. Process vertices from the leaves upwards. Each child passes up a remainder with at most $K-1$ edges. Include its edge to the current vertex, so the incoming contribution has between 1 and $K$ edges. Accumulate contributions at the current vertex until their total first reaches $K$, emit that block, and start again. Pass the leftover edges with the current vertex up the tree. At the root this leftover is the final remainder.

Each emitted block shares its top vertex with a later block or the final remainder. More explicitly, for a non-root top vertex take the block or remainder containing the edge to its parent, and for a root top vertex take the final remainder. This gives a tree of pieces rooted at the remainder. A non-remainder piece of size $s$ contributes $s-1$ to the number of tree edges, and hence $s-1$ to the total site count beyond the remainder size. Several pieces may use the same attachment vertex.

Order the children in any fixed way. A rooted ordered tree with $q$ edges has at most $4^q$ possible shapes by its traversal word. Every link is specified by a site in each of two pieces, at most $(2K)^2$ choices, and aligning those sites determines the translation. Using the unmarked site sets of the pieces suffices to recover the union. Overcounting invalid assemblies only enlarges the bound. For $z>0$, summing over encodings gives

$$
\sum_{n\ge1}a_n z^n
\le
\left(\sum_{s=1}^{K}a_s z^s\right)
\sum_{q\ge0}\left(16K^2\sum_{s=K+1}^{2K} a_s z^{s-1}\right)^q .
$$

If (10) failed, the geometric ratio would be strictly below 1 at $\rho$, hence also at some $z>\rho$, a contradiction. In particular some $j\in[K+1,2K]$ satisfies $b_j\ge \rho/(16K^3)$.

As a conditional corollary, if $a_{n+1}/a_n$ is eventually nondecreasing, its limit must be $\lambda$ by the growth limit. Then $b_n$ is eventually nonincreasing and (10) gives $b_K\ge\rho/(16K^3)$ for all sufficiently large $K$. This improves the exponent 9 in [B, Theorem 2] under the corresponding ratio assumption. We do not use this assumption below.

### 4.2. Pattern input and the ratio rate

Let $f_n=\log b_n$ and $u_n=f_{n+1}-f_n$. We use the almost-monotonicity estimate of Madras [M99, Proposition 4.1, (23), with Theorem 2.1, §3.2(c) and §3.5]. For translation classes of square-lattice site animals counted by sites with unit weight it gives, for all large $n$,

$$
\frac{a_{n+2}}{a_n}\ge \left(\frac{a_{n+1}}{a_n}\right)^2-\frac{K_5}{n}.
$$

The square lattice with its full translation group is used here. The undirected site model has the pattern theorem and the size-changing pattern pair of §3.5. Since $a_{n+1}/a_n\ge 1$, division by the squared ratio followed by a logarithm gives

$$
u_{n+1}-u_n\ge -K_6/n. \tag{11}
$$

This one-sided estimate suffices. From [B, Theorem 1] we already have $-O((\log n)^2)\le f_n\le0$. Alternatively, (10) and supermultiplicativity give this coarse bound directly by repeatedly taking $K=\lfloor n/2\rfloor$, removing a high coefficient of size $j>n/2$, and iterating on the remainder down to size 0 or 1 with $b_0=1$. Each step costs $O(\log(2+n))$ in the negative logarithm and there are $O(\log n)$ steps.

Sum (11) forwards and backwards over $h=\lceil\sqrt n\log n\rceil$ steps. It gives

$$
\frac{f_n-f_{n-h}}{h}-O(h/n)\le u_n
\le \frac{f_{n+h}-f_n}{h}+O(h/n).
$$

This proves the ratio estimate in (3), by exponentiation. It also gives $|f_m-f_n|=O(\log n)$ whenever $|m-n|\le\sqrt n$.

### 4.3. Joining unequal sizes

We adapt the sliding construction for bond animals in [M06, §3] to induced site graphs. For integers $i,j\ge1$,

$$
b_{i+j+2}\ \ge\
\frac{\rho^2}{2}\sqrt i\,\frac{\min(i+1,j+1)}{i+j+2}\ b_i b_j . \tag{12}
$$

Keep at least half of the $i$-site animals by requiring height at least width. This is valid by transposition, and these shapes have at least $\sqrt i$ rows. For each such shape $B$ and any $j$-site shape $C$, place the bottom row of $C$ at any occupied level of $B$. Slide $C$ horizontally from far to the right until the minimum Manhattan distance is 3. A horizontal displacement giving overlap exists at that level, and a unit step changes the minimum distance by at most one. Use the first position at distance 3 and a deterministic shortest path between a realizing pair. Insert the two internal sites $x,y$ in order from $B$ to $C$.

The edge $xy$ is a bridge in the induced site graph. A contact from $x$ to $C$, or from $y$ to $B$, would give initial distance at most 2. Deleting the bridge separates $i+1$ and $j+1$ sites. With its orientation specified, removing the two endpoints recovers both input sets and their relative row offset.

In a connected graph of $s$ vertices the number of such oriented bridges with specified side sizes $h,s-h$ is at most $s/\min(h,s-h)$. All bridges belong to any spanning tree with the same split. Root this tree at a centroid, obtained by moving into any branch larger than half until none exists. For unequal side sizes the smaller sides are disjoint descendant subtrees of equal size. In the equal case there is at most one edge splitting the tree in half, with two orientations. This proves the multiplicity bound and (12), including the factor $\rho^2$ for the inserted sites.

### 4.4. Accumulating the cost

Use effective size $s+2$ for an animal of size $s$, so (12) adds effective sizes. Start with $R_0=n+2$. While $R_l>\sqrt n$, take $K=\lfloor(R_l-2)/2\rfloor$, choose $j_l$ as in (10), and put $R_{l+1}=R_l-(j_l+2)$. Then

$$
j_l+2>R_l/2,\quad
0\le R_{l+1}\le R_l/2,\quad
b_{j_l}\ge c R_l^{-3}.
$$

Stop at $R_q\le\sqrt n$. Join the chosen pieces from last to first. The final actual size is $m=n-R_q$. At step $l<q-1$, the suffix being attached to $j_l$ has effective size $S=R_{l+1}-R_q\ge R_{l+1}/2$. Since $S\le R_l/2<j_l+2$, the fraction in (12) is at least $R_{l+1}/(4R_l)$. Indeed $S-1\ge S/2$ and the denominator is $R_l-R_q\le R_l$. Also $\sqrt{j_l}\ge c'\sqrt{R_l}$ for large $n$. The lower bounds on the fractions have product $4^{1-q} R_{q-1}/R_0$. They cost only $O(\log n)$ in total negative logarithm, since $q=O(\log n)$. The last piece $j_{q-1}$ has no joining gain, costing at most another $O(\log n)$. Thus

$$
-f_m\le \frac52\sum_{l<q}\log R_l + O(\log n).
$$

Here $\log R_l\le\log(n+2)-l\log 2$ and every term used exceeds $(\log n)/2$. Summing this upper arithmetic progression down to that cutoff gives at most $3(\log n)^2/(8\log 2)+O(\log n)$. The short-remainder estimate after (11) transfers the bound to $n$, proving (3). In natural logarithms the leading coefficient in [B, Theorem 1] is $9/\log(16/5)$. The new bound improves that coefficient and still has a squared logarithm.

## 5. Two averaging windows

Only the reverse direction of (4) needs proof. Assume the two window limits. Put $v_n=\log p_n$. By (11) and the second difference of $\log n$,

$$
v_{n+2}-2v_{n+1}+v_n\ge -K_7/n
$$

for all large $n$. If $v_{n+1}-v_n\ge0$, summing forward shows $v_{n+j}\ge v_n-O(1)$ for $0\le j\le\sqrt n$. If it is negative, summing backwards gives $v_{n-j}\ge v_n-O(1)$ over that range. In the latter case use $W_1(n-\lfloor\sqrt n\rfloor)$, whose indices lie in the backward range. Boundedness of these means implies $p_n=O(1)$.

By the arithmetic-geometric mean inequality,

$$
p_{n+2}+p_n\ge 2p_{n+1}\exp(-K_7/(2n)).
$$

Hence the second difference of $p_n$ is at least $-K_8/n$. The same two secant bounds as in §4.2, now with $h=\lfloor\sqrt n\rfloor$ and bounded $p_n$, give $|p_{n+1}-p_n|\le K_9/\sqrt n$.

For each fixed positive integer $a$ and $h=1,\sqrt 2$, the mean over length $\lfloor ah\sqrt n\rfloor$ also tends to $C$. Concatenate $a$ successive windows of the given type. Their starting points differ from $n$ by $O_a(\sqrt n)$, changing each length by $O_a(1)$, which is harmless by boundedness. Given positive integers $a,b$ with $\delta=a-b\sqrt 2>0$, subtract the sum of length $\lfloor b\sqrt{2m}\rfloor$ starting at $m=n+\lfloor\delta\sqrt n\rfloor$ from the sum of length $\lfloor a\sqrt n\rfloor$ starting at $n$. The discrepancy in endpoints is $O_{a,b}(1)$. Dividing by $\lfloor\delta\sqrt n\rfloor$ shows $W_\delta(n)\to C$. Such fixed positive differences can be arbitrarily small, for example by taking $a+b\sqrt 2=(3+2\sqrt 2)^t$ for positive integers $t$. Finally $\limsup_n |p_n-C|\le K_9\delta$ by the first-difference estimate. Let $\delta$ tend to zero. This proves (4).

The criterion uses averages at the fluctuation scale supplied by (11). No assertion about an ordinary generating function on the real axis alone is needed. A relative ratio error of order $(\log n)/\sqrt n$ does not identify a term of order $1/n$.

**Why retain the second window?** As a test of the analytic implication, consider the auxiliary real sequence

$$
\widetilde b_n=\frac{1+\tfrac12\cos(4\pi\sqrt n)}{10n},\qquad
\widetilde p_n=n\widetilde b_n .
$$

It is supermultiplicative in $\widetilde b$ because $ij/(i+j)\ge1/2$ and $(3/20)^2\le(1/20)/2$. Its logarithm has second differences $O(1/n)$ by differentiating the smooth extension twice. Uniformly for $0\le j\le\sqrt n$, the phase at $n+j$ equals $4\pi\sqrt n+2\pi j/\sqrt n+O(n^{-1/2})$. One window of length $\lfloor\sqrt n\rfloor$ therefore averages a full period, giving limit $1/10$. But along $n=k^2$ and $n=k^2+\lfloor k/2\rfloor$ the normalized terms have different limits. This only tests what follows from the sequence inequalities. These are auxiliary real weights, with no claim that they count animals.

## 6. Relation to previous results

- [B] proves a uniform lower bound with a squared logarithm and gives a polynomial one under an increasing-ratio assumption. Its Remark 4 derives $\theta\le3$ from a balanced split if a pure power law exists. The arguments above use no monotonicity assumption.
- For bond animals counted by sites, [M06, §3] distinguishes a generating-function bound corresponding to $\theta\le5/2$ from the pointwise Madras upper bound corresponding to $\theta\ge1/2$. The survey mentions the site analogue after (3.4). For square-lattice site animals we use the attribution in [B, Remark 4]. The lower estimate (1) uses neither bound and deals directly with site sets in two dimensions.
- [A] supplies the comparison for (5). We count valid vectors in the sense of [A, Observation 12]. Forgetting the two pieces can only decrease the count. The logarithmic saving in (5) is uniform in the shapes.
- [M99, Corollary 3.6] gives qualitative ratio convergence. Its Proposition 4.1 gives the input for (11). [MP, Theorem 6 and Lemma 7] removes the separate ratio lower-bound hypothesis from the general ratio theorem. The quantitative rate in (3) follows by combining the curvature estimate with a uniform bound on $-\log b_n$. Neither qualitative convergence nor that rate gives the two window limits.
- [S, p. 178] describes the predicted exponent for ordinary counts. No sandpile weights, spanning-tree multiplicities or fitted constants enter the theorems.

See [README.md](README.md) for the references and finite checks.
