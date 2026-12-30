# A cube-root bound for the logarithmic MPO bond dimension

## 1. The statement and the plan

**Theorem (PC-91398).** Put $n=2N$. On the open qubit chain in its given order let

$$
 H=\sum_i h_i+\sum_{i<j}h_{ij},\qquad
 \|h_i\|\le1,\qquad \|h_{ij}\|\le |i-j|^{-3/2}.
$$

The indicated terms are Hermitian, with one total term per pair. For all sufficiently large $n$ there exists a single open-boundary MPO $X$ with

$$
 \left\| X-\frac{e^{-60H}}{\operatorname{Tr}e^{-60H}}\right\|_1\le 1/10,
 \qquad \log D_X\le C n^{1/3}.
$$

Here $\|\cdot\|$ is operator norm, $\|\cdot\|_p$ is the unnormalized Schatten norm, and logs are natural unless a base is marked. The constant is uniform in $H,n$. No commutation between terms, translation invariance, clustering, or restriction on the dependence of the terms on $n$ is assumed. In fact the output can be positive with trace one.

We prove a cutwise **relative** operator estimate for a short step $S=e^{-\tau H}$, where $m=30/\tau$ is a fixed positive integer. At each prefix cut we will find an operator $\widetilde S$ of operator Schmidt rank at most $\exp(O(n^{1/3}))$ satisfying

$$
 \|\widetilde S S^{-1}-I\|\le n^{-3}. \tag{1}
$$

Operator Schmidt rank means the least number of products of left and right operators whose sum is the given operator. The approximants may differ between cuts. Taking powers gives small Schmidt tails for the *same* normalized vectorization of $e^{-30H}$ at every cut. A single sweep then suffices.

The scale comes from grouping the crossing Pauli coefficient matrices by distance $R$ and singular-value index $k$. A group has at most $k$ commuting product modes and size $O(\sqrt{R/k})$ in operator norm. Noncommutativity between groups and with the two halves requires extra work. We replace an integrated generator by a product of exponentials of individual conjugated groups. A moment rule with summable fractional powers of its weights keeps the rank cost small. The exact correction has a controlled expansion in the *number* of sites in a support, irrespective of its diameter.

Throughout put $L=1+\log n$. Constants implicit in $O(\cdot)$ are independent of the cut as well as $H,n$. The proof is finite-dimensional and gives an existence result.

## 2. Local estimates for conjugation

Use decompositions $A=\sum_S A_S$ into operators supported on subsets of sites, allowing overestimates of support. Define costs of the chosen decomposition by

$$
 T_a(A)=\sum_S e^{a|S|}\|A_S\|,\qquad
 p_a(A)=\max_x\sum_{S\ni x}e^{a|S|}\|A_S\|,\qquad a\ge0 .
$$

These are bookkeeping bounds. A bound means that the stated decomposition is available. The letter $S$ in a support subscript denotes a site set, independently of the short step in (1). Terms with the same label may be added, and all costs for a given decomposition can be used together. In sums and integrals use the sum or integral of components. For products use unions of supports, giving $T_a(AB)\le T_a(A)T_a(B)$. Also $\|A\|\le T_a(A)$. We use $\mathrm{Ad}(U)X=UXU^{-1}$ and $\mathrm{ad}_A X=[A,X]$.

For $a>b\ge0$ one has

$$
\begin{aligned}
 T_b([A,X])&\le \frac{2}{a-b}\min\{p_a(A)T_a(X),T_a(A)p_a(X)\},\\
 p_b([A,X])&\le \frac{4}{a-b}p_a(A)p_a(X).
\end{aligned}\tag{2}
$$

Indeed a term supported on $S$ can meet terms of the other decomposition of total $b$-weighted cost at most $|S|$ times the other local cost. Disjoint supports commute. Use $\|[U,V]\|\le2\|U\|\|V\|$ and $s e^{-(a-b)s}\le1/(a-b)$. For a specified site in the union, charge it to either of the two supports containing it, summing both possibilities. This proves both estimates with the same commutator expansion.

For $U=\prod_i e^{B_i}$ in any specified order, if

$$
 \sum_i p_a(B_i)\le (a-b)/(8e),
$$

then simultaneously

$$
 T_b(\mathrm{Ad}(U)X)\le 2T_a(X),\qquad
 p_b(\mathrm{Ad}(U)X)\le 2p_a(X). \tag{3}
$$

Expand the product of $e^{\mathrm{ad}_{B_i}}$. For total degree $q\ge1$ divide the available decrease $a-b$ into $q$ equal parts and apply (2) successively. The factor multiplying the input cost is bounded by

$$
 \left(\frac{4q}{a-b}\right)^q
 \frac{(\sum_i p_a(B_i))^q}{q!}
 \le \left(\frac{4e\sum_i p_a(B_i)}{a-b}\right)^q .
$$

The factorial comes from the multinomial identity, without permuting operators. The geometric majorant also bounds the tail of the expansion. This works for complex $B_i$ without normality. All infinite series of components used here converge absolutely under the bounds given.

## 3. Splitting the crossing interaction

Fix a prefix cut. Set $H_0=H_{\rm left}+H_{\rm right}$ by keeping the original terms internal to the halves, and $V=H-H_0$. Write $K_\lambda=H_0+\lambda V$ for $0\le\lambda\le1$. Using the original terms,

$$
 p_5(K_\lambda)\le g:=7e^{10}
$$

since $\sum_{r\ge1}r^{-3/2}\le3$. The same bound holds for $H_0$.

For each dyadic $R=1,2,4,\ldots\le n$ take the crossing pairs at distances in $[R,2R)$. On each side only the first $2R$ sites from the cut can occur. For each of the 16 Pauli products (identity allowed), form its rectangular real coefficient matrix $M$, with zeros at unused entries. Every coefficient has absolute value at most $R^{-3/2}$ by the Pauli trace formula. Thus

$$
 \|M\|_F\le 2R^{-1/2},\qquad
 \max\{\text{row and column Euclidean norms of }M\}\le\sqrt{2}/R .
$$

Keep the singular values at indices $k,\ldots,2k-1$ in nonincreasing order, truncated at the available dimension, for dyadic $k\le2R$ starting at one. Call the corresponding matrix $M_k$. Each row norm and each column norm can only decrease, by orthogonal projection on the appropriate singular space. Hence

$$
 \operatorname{rank} M_k\le k,\qquad
 \|M_k\|_{\rm op}\le 2/\sqrt{Rk},\qquad
 \max\{\text{row and column absolute sums of }M_k\}\le2/\sqrt R . \tag{4}
$$

The middle bound uses $k\sigma_k^2\le\|M\|_F^2$. Filling previously zero entries within this rectangle is allowed in a decomposition.

Write $V=\sum_b V_b$ with $b$ labeling the shell, Pauli pair and index band, and $V_b=\sum_{ij}(M_k)_{ij}P_i\otimes Q_j$. Here $P_i$ is the fixed left Pauli type on site $i$, and $Q_j$ is defined on the right in the same way. There are $O(L^2)$ bands. Assign both endpoints as support even for identities. For $R=2^s$ there are at most $s+2$ possible dyadic indices per Pauli pair. Then

$$
 T_5(V_b)\le4e^{10}\sqrt R,\qquad
 p_5(V_b)\le 2e^{10}/\sqrt R,\qquad
 \sum_b p_5(V_b)\le B:=32e^{10}\sum_{s\ge0}(s+2)2^{-s/2}<\infty . \tag{5}
$$

Also $\sum_b T_5(V_b)=O(n)$, for example by summing the site costs.

For a complex $z$ with $|z|g\le1/(8e)$ put

$$
 D_b(z)=\mathrm{Ad}(e^{-zH_0})V_b .
$$

By (3) its $T_4,p_4$ costs are at most twice the corresponding bounds in (5). We will also use

$$
 \|D_b(z)\|\le C_0\sqrt{R/k},\qquad C_0=16e^{10}. \tag{6}
$$

Indeed the similarity acts separately on the halves. The dressed single-site operators $X_i,Y_j$ have norm at most $2e^5$ by (3) applied to a single Pauli. The sum $\sum_{ij}(M_k)_{ij}X_i\otimes Y_j$ factors into the block row of $X_i\otimes I$, the scalar matrix $M_k$ tensored with identity, and the block column of $I\otimes Y_j$. Each outside factor has norm at most $\sqrt{2R}\,2e^5$, proving (6) by (4).

A singular decomposition gives $D_b(z)$ as a sum of at most $k$ products whose left factors commute with one another, and whose right factors commute with one another. On each side they are linear combinations of a commuting family transformed by the **same** similarity. Consequently every polynomial of degree $d$ in this one operator has operator Schmidt rank at most

$$
 {k+d\choose k}. \tag{7}
$$

There is one product per possible multiset of at most $d$ modes. We never assume this commutation between distinct bands or distinct times.

## 4. A moment rule with small weights

For each power of two $M\ge1$ there are fewer than $2M$ complex nodes $u_j$, $|u_j|\le 2$, with complex weights $w_j$ satisfying

$$
 \sum_j w_j u_j^h=\int_0^1 x^h\,dx=\frac1{h+1}\quad(0\le h<M),
 \qquad \sum_j |w_j|\le W,\quad \sum_j |w_j|^{2/3}\le W . \tag{8}
$$

Here $W\ge1$ is absolute. These are holomorphic moments, with no conjugation of the nodes. The fractional power bound avoids a loss from using many comparable time weights.

Start with residual measure $\mu$ equal to uniform Lebesgue measure on $[0,1]$. At stage $s=0,1,\ldots,\log_2 M$ put $q=2^s$, $r_s=2-2^{-s/2}$, $\omega=\exp(2\pi i/q)$. Place weights

$$
 w_{s,l}=\frac1q\sum_{h=0}^{q-1}
 r_s^{-h}\omega^{-lh}\int z^h\,d\mu(z)
 \quad\text{at }r_s\omega^l,\qquad 0\le l<q .
$$

Subtract these atoms from $\mu$. Root-of-unity orthogonality cancels the first $q$ moments exactly. The first stage uses weight one. For $s\ge1$ the incoming measure is supported in $|z|\le r_{s-1}$ and its first $q/2$ moments vanish. With $v$ its total variation, the absolute mass added at this stage is bounded by

$$
 v q (r_{s-1}/r_s)^{q/2}\le v q e^{-c\sqrt q},\qquad c=(\sqrt2-1)/4 .
$$

This uses $r_s-r_{s-1}=(\sqrt2-1)/\sqrt q$. The incoming variations are bounded by $2\prod_{s\ge1}(1+2^s e^{-c2^{s/2}})<\infty$. The sum of the two-thirds powers at any stage is at most $q^{1/3}$ times the absolute mass added to the power $2/3$, by concavity. Both series converge. This proves (8), including the node count.

## 5. An exact short-step factorization

Choose an integer $m$ so large that $\tau=30/m$ satisfies

$$
 2\tau g\le 1/(8e),\qquad 4\tau WB\le1/(8e).
$$

Only absolute constants enter this choice. Let $M$ be the smallest power of two at least $4\log_2 n$, and use (8). Set

$$
 F(\lambda)=e^{-\tau K_\lambda}e^{\tau H_0},\qquad
 G(\lambda)=F'(\lambda)F(\lambda)^{-1}
 =-\int_0^\tau\mathrm{Ad}(e^{-tK_\lambda})V\,dt . \tag{9}
$$

The derivative formula follows by differentiating the exponential with one insertion of $-\!V$ and multiplying on the right by $e^{\tau K_\lambda}$. Define, in an arbitrary fixed order on $i=(b,j)$,

$$
 A_i=-\tau w_j D_b(\tau u_j),\qquad
 P(\lambda)=\prod_{i=1}^{J}e^{\lambda A_i},\qquad P=P(1).
$$

There are $J=O(L^3)$ factors and $\sum_i p_4(A_i)\le 2\tau WB$. We have

$$
 T_4\left(G(0)-\sum_i A_i\right)=O(1). \tag{10}
$$

In fact, expand $\mathrm{Ad}(e^{-\tau u H_0})V$ in iterated commutators in $u$. By (3) and its proof the $T_4$ cost from degrees $h\ge M$, uniformly for $|u|\le2$, is at most $2^{1-M}\sum_b T_5(V_b)$. The lower degrees cancel exactly by (8) after $t=\tau x$ in (9). The bound is $O(\tau(1+W)n2^{-M})$. We keep the discrepancy inside an exact correction.

### Controlling the noncommuting terms

For any two bands, bare or conjugated by $e^{-zK_\lambda}$ with $|z|\le2\tau$ (the two choices may differ), the $T_3$ cost of their commutator is bounded by

$$
 C\min\{\sqrt{R/R'},\sqrt{R'/R}\}\le C . \tag{11}
$$

Indeed (3) from 5 to 4 preserves the bounds (5) up to a factor two. Use both options of (2) from 4 to 3. In particular one can sum (11) over the $O(L^4)$ pairs of bands. This estimate uses only the distribution of interaction strength over sites.

Differentiate the integrand of (9) using the exponential of the commutator map. One gets

$$
 \partial_\lambda\mathrm{Ad}(e^{-tK_\lambda})V
 =-\int_0^t\mathrm{Ad}(e^{-(t-s)K_\lambda})
       [V,\mathrm{Ad}(e^{-sK_\lambda})V]\,ds .
$$

By (11) and (3) from 3 to 2, and integration over $0\le s\le t\le\tau$ and $\lambda$ in a subinterval of $[0,1]$,

$$
 T_2(G(\lambda)-G(0))=O(L^4). \tag{12}
$$

Write $P_{<i}(\lambda)$ for the prefix strictly before $i$. Then

$$
 G_P(\lambda):=P'(\lambda)P(\lambda)^{-1}
 =\sum_i\mathrm{Ad}(P_{<i}(\lambda))A_i .
$$

For later use we have the sum of individual bounds

$$
 \sum_i T_2\big(\mathrm{Ad}(P_{<i}(\lambda))A_i-A_i\big)=O(L^4). \tag{13}
$$

To see this, telescope the successive prefixes acting on $A_i$. The increment at $h<i$ is

$$
 \int_0^\lambda
 \mathrm{Ad}\big(P_{<h}(\lambda)e^{s A_h}\big)[A_h,A_i]\,ds .
$$

Its $T_2$ cost is at most twice the $T_3$ cost of the commutator by (3). Equation (11) supplies a bound $C\tau^2 |w_{j(h)}w_{j(i)}|$ for the latter. Sum using (8) for the two time indices and then sum the band pairs. Equations (10), (12), (13) give $T_2(G-G_P)=O(L^4)$ uniformly.

### Putting the correction on the left

For $0\le\lambda\le1$ set

$$
 Q(\lambda)=P P(\lambda)^{-1},\qquad
 Y(\lambda)=Q(\lambda)F(\lambda)P^{-1}.
$$

The last $P^{-1}$ is fixed. As $Q'=-QG_P$, we have

$$
 Y(0)=I,\qquad Y'(\lambda)=E(\lambda)Y(\lambda),\qquad
 E(\lambda)=\mathrm{Ad}(Q(\lambda))(G(\lambda)-G_P(\lambda)).
$$

The sum of local costs for the exponents in $Q(\lambda)$ is at most $4\tau WB$ at weight 4, including the reversed inverse factors. Apply (3) from 2 to 1. Thus $T_1(E(\lambda))\le C_1 L^4$. Writing $Y=Y(1)$ gives the exact identity and bounds

$$
 S=Y P e^{-\tau H_0},\qquad T_1(Y)\le e^{C_1L^4},\qquad
 \|Y^{-1}\|\le e^{C_1L^4}. \tag{14}
$$

For the first bound expand the integral equation for $Y$ in ordered products, use submultiplicativity of $T_1$ and simplex volume $1/q!$ at order $q$. The inverse satisfies $(Y^{-1})'=-Y^{-1}E$ along the path and obeys the same bound. All costs here refer to the exhibited expansions, including the cancellation in (10). There is no estimate by the condition number of $P$ or of the full thermal operator.

## 6. Truncating with relative error

Let $a=\lceil L^5\rceil$. In the expansion from (14) discard every component of $Y$ labeled by a set of cardinality greater than $a$, obtaining $\widetilde Y$. Then

$$
 \|\widetilde Y-Y\|\le \exp(C_1 L^4-a),\qquad
 \log\operatorname{OSR}(\widetilde Y)=O(L^6) . \tag{15}
$$

Here $\operatorname{OSR}$ denotes operator Schmidt rank across this cut. The first estimate uses the factor $e^{|S|}$ in $T_1$. The retained sum belongs to the span of all Pauli strings of weight at most $a$, of dimension at most $\sum_{h\le\min(a,n)}\binom nh3^h\le(1+3n)^a$. Each string is a product across the cut. This argument also covers disconnected supports.

For $i=(b,j)$ with shell $R$ and band $k$, put

$$
 t_i=C_0\tau |w_j|\sqrt{R/k},\qquad
 d_i=a+\lfloor 4e t_i\rfloor,\qquad
 f_d(z)=\sum_{h=0}^d z^h/h!,\qquad
 \widetilde P=\prod_i f_{d_i}(A_i).
$$

Define $\widehat A_i=\mathrm{Ad}(P_{<i}(1)) A_i$. By (6) and (13), $\|\widehat A_i\|\le t_i+C_2L^4$. Thus $d_i+1\ge4e\|\widehat A_i\|$ for all sufficiently large $n$, simultaneously. For $\|Z\|\le(d+1)/(4e)$,

$$
 \|f_d(Z)e^{-Z}-I\|
 \le e^{\|Z\|}\sum_{h>d}\frac{\|Z\|^h}{h!}
 \le e^{(d+1)/(4e)}\frac43\,4^{-(d+1)}
 \le e^{-d}.
$$

A key ordered identity is

$$
 \widetilde P P^{-1}
 =\prod_{i=1}^J \big(f_{d_i}(\widehat A_i)e^{-\widehat A_i}\big). \tag{16}
$$

Each local relative error factor is conjugated by its **exact** prefix. Multiplying the first $h$ factors on the right leaves the first $h$ polynomial factors followed by the inverse of the first $h$ exact factors, proving (16). Hence

$$
 \|\widetilde P P^{-1}-I\|\le \exp(J e^{-a})-1 .
$$

Set $\widetilde S=\widetilde Y\widetilde P e^{-\tau H_0}$. Since $\widetilde S S^{-1}=\widetilde Y(\widetilde P P^{-1})Y^{-1}$, the left side of (1) is at most

$$
 e^{2C_1 L^4-a}+e^{2C_1 L^4}\big(\exp(J e^{-a})-1\big) .
$$

We used $\|\widetilde Y\|\le e^{C_1 L^4}$ from its retained expansion. This is at most $n^{-3}$ for all sufficiently large $n$ because $J=O(L^3)$. In particular the potentially large sizes of the individual exponential factors did not multiply the errors.

## 7. The band sum without a logarithmic loss

Operator Schmidt ranks are submultiplicative. The last factor of $\widetilde S$ has rank one. By (7) the log rank needed for any one polynomial is at most

$$
 a\log(k+1)+\log {k+\lfloor x/\sqrt k\rfloor\choose k},
 \qquad x=4e C_0\tau |w_j|\sqrt R .
$$

Indeed a multiset of size at most $a+d$ splits into multisets of sizes at most $a$ and $d$, and at most $(k+1)^a$ padded words suffice for the first.

For every real $x\ge0$,

$$
 \sum_{k=1,2,4,\ldots}\log {k+\lfloor x/\sqrt k\rfloor\choose k}
 \le C x^{2/3}. \tag{17}
$$

If $x<1$ all terms vanish. Otherwise set $K=x^{2/3}$, $u=x/\sqrt k$. For $k\le K$, the bound $\binom{v}{h}\le(ev/h)^h$ gives at most

$$
 k[1+\log(1+(K/k)^{3/2})].
$$

For $k>K$ choose the other lower index. The function $s[1+\log(1+k/s)]$ is increasing in $s>0$, so we may replace $\lfloor u\rfloor$ by $u$ and bound by

$$
 K(K/k)^{1/2}[1+\log(1+(k/K)^{3/2})].
$$

Zero lower index contributes zero. At dyadic distance $l$ below or above $K$, these bounds are respectively $O(K(1+l)2^{-l})$ and $O(K(1+l)2^{-l/2})$. Summing proves (17).

The $a\log(k+1)$ terms cost $O(L^9)$ in all. By (17) and (8), summing the rest over the 16 channels, time nodes and shells costs at most

$$
 C\sum_{R\ {\rm dyadic}\le n} R^{1/3}\sum_j |w_j|^{2/3}
 =O(n^{1/3}).
$$

Combining with (15) gives $\log\operatorname{OSR}(\widetilde S)=O(n^{1/3})$, since $L^9=o(n^{1/3})$. This completes the cutwise estimate.

## 8. One MPO in the original site order

Put $\delta=n^{-3}$. Equation (1) gives $\|\widetilde S-S\|_{2m}\le\delta\|S\|_{2m}$. Expand the difference of the two $m$th powers into words in $S$ and $\widetilde S-S$ with at least one error. Schatten Hölder with $m$ exponents $2m$ gives

$$
 \|\widetilde S^m-e^{-30H}\|_2
 \le ((1+\delta)^m-1)\|S\|_{2m}^m
 =((1+\delta)^m-1)\|e^{-30H}\|_2 . \tag{18}
$$

The equality uses positivity of the exact step. Here $m$ is independent of $n$. The rank of the power at the chosen cut is at most $\exp(C_3 n^{1/3})$ after increasing a constant.

Consider the unit vector

$$
 \psi=\frac{\operatorname{vec}(e^{-30H})}{\sqrt{\operatorname{Tr}(e^{-60H})}},
$$

pairing each physical site with its own copy. Operator Schmidt rank equals vector Schmidt rank in this pairing. By (18) the Euclidean norm of the Schmidt tail past $r=\lceil\exp(C_3 n^{1/3})\rceil$ is at most $\eta=(1+n^{-3})^m-1$ at every cut, by best low-rank approximation of the unfolded matrix.

For completeness, sweep left to right starting with the trivial prefix space. At cut $i$ project onto the leading at most $r$ left Schmidt vectors of the current vector inside the previous retained space tensored with site $i$ (a paired site). Extend this projection by the identity on the suffix. The extended ranges are nested, so the current vector before this projection equals the previous projection of $\psi$. Projecting a best rank-$r$ approximation to $\psi$ at cut $i$ by that previous projection acts only on the left and gives a rank-at-most-$r$ competitor with error at most $\eta$. Thus every discarded norm is at most $\eta$, and the discarded vectors are orthogonal by nesting. The final vector has all ranks at most $r$, hence an open-boundary MPS of bond at most $r$ by expanding the nested bases successively. Its distance to $\psi$ is at most $\sqrt{n-1}\,\eta$.

Normalize this nonzero vector to $\phi$ at a cost of at most doubling the distance. Trace the copies out of $|\phi\rangle\langle\phi|$ site by site to get an MPO $X$ of bond at most $r^2$, with scalar end bonds. The same trace on $\psi$ gives the target state. The projector difference has trace norm at most $2\|\phi-\psi\|_2$ by writing it as $|\phi-\psi\rangle\langle\phi|+|\psi\rangle\langle\phi-\psi|$, and partial trace contracts this Hermitian difference. Therefore

$$
 \|X-\rho_H\|_1\le4\sqrt{n-1}\,((1+n^{-3})^m-1)\le1/10
$$

for sufficiently large $n$. This is the unhalved global error. Since $n=2N$, taking the supremum gives $L(N)\le C' N^{1/3}$ as claimed.

## 9. Scope and attribution

The [problem proposed by Liangchen Yan](https://github.com/OpenRSI-Foundation/physics-commons/issues/13864) reports a lower bound at this exponent in [the accompanying note, sections 1–4](https://github.com/alexyan0431/gibbs-mpo-bounds/blob/1c368fa86e1cef198f25e8abbf37184e165f0be7/reference.tex). The upper proof here is independent of that lower bound. Yan's section 5 applies [Feng-Yuan Kuang's cut estimate, section 2](https://github.com/fykuang02/open-problem/blob/b036650a4b4ff4f950a0ca1bb32cecc17d7069c6/problems/PC-5539/README.md) and describes the simultaneous sweep. The absolute crossing-weight bound in that approach can cost order $\sqrt n$ in the logarithm. [Denis Titov's construction, statement and section 1](https://github.com/DTitovAI/physics-commons-research/blob/ab7e6ba292f23278a37730c1fa12d01e739cc6e9/pc-5539/proof.md) uses uniformly bounded cut weight. The short-step powering argument is familiar from [Achutha et al., Lemma 3](https://arxiv.org/pdf/2409.02819), and the faster-decay purification result of [Kim et al., Lemma 17 and Theorem 7](https://arxiv.org/pdf/2509.12014) uses a summable cut estimate for decay exponent above two.

The contribution here is the cut approximation in sections 2–7, including the treatment of the full noncommuting crossing interaction. Section 8 supplies the norm conversion and simultaneous approximation explicitly. No efficient algorithm, practical crossover length, or independent proof of the proposed lower bound is claimed.
