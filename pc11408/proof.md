# Prescribed first returns of singular values in Speiser spaces

## 1. Statement

Write $S(f)$ for **all distinct finite inverse singular values** of a transcendental entire function $f$ in the Speiser class. They are the critical and finite asymptotic values, counting a value of both kinds once. Work in the Eremenko–Lyubich manifold $M_f$ of maps $g$ with $\phi\circ f=g\circ\psi$ for quasiconformal plane homeomorphisms. All markings below are local continuations in this manifold. References and the comparison with prior results are in the [README](README.md#sources).

**Theorem.** Mark a nonempty subset $V=\{s_1,\ldots,s_m\}$ of $S(f)$. Suppose the other singular values are in attracting periodic basins. Choose $B>1$ with $S(f)\cup\{f(0)\}\subset D(0,B)$, and $R>B e^{8\pi}$. Each marked orbit must satisfy at least one of the following.

1. It eventually lands on a repelling cycle.
2. It eventually belongs to a compact forward invariant expanding set $K\subset D(0,R)$. Expansion means $|(f^n)'|\ge C\lambda^n$ on $K$ for $C>0$ and $\lambda>1$.
3. It is unbounded and $\liminf_{n\to\infty}|f^n(s_i)|>R$.

The finite union of the sets in case 2 works as a single $K$. The constants in all estimates may depend on the base map and the markings. In particular, **any mixture of escaping orbits and compact expanding tails** is allowed, by choosing $R$ large enough.

Fix a function $\tau\colon\{1,\ldots,m\}\to\{1,\ldots,m\}$ and for each $i$ choose a critical point $c_i$ of $f$ with $f(c_i)=s_{\tau(i)}$. Repetition of a target is allowed. Thus only vertices receiving an edge need to be critical values.

In every neighborhood $U$ of $f$ in $M_f$ there are $N$ and $\delta>0$ such that, for **every** vector of integers $n_i\ge N$, at least $\exp(\delta\sum_i n_i)$ pairwise affinely nonconjugate maps $g\in U$ satisfy, for every $i$,

$$
\begin{aligned}
g^{n_i-1}(s_i(g))&=c_i(g), & g^{n_i}(s_i(g))&=s_{\tau(i)}(g),\\
g^j(s_i(g))&\notin S(g) &&(1\le j<n_i),\\
g^j(s_i(g))&\notin\operatorname{Crit}(g) &&(0\le j<n_i-1).
\end{aligned} \tag{1}
$$

All these maps are hyperbolic in the sense of PC-11408. They can be taken in one fixed $m$-dimensional local complex slice in $U$, transverse to the $m$ critical landing equations at the solutions. The maps are counted up to affine conjugacy even though the approximation is in the full space.

Indeed, every vertex eventually enters a directed cycle. Its cycle of singular values gives a periodic orbit containing a critical point, with exact period $\sum_{i\text{ on cycle}}n_i$ by first return. Different directed cycles give different periodic orbits. The unmarked singular values stay attracted by openness. If $V=S(f)$, these maps are postsingularly finite. Taking $\tau$ equal to the identity gives independently prescribed exact periods of separate superattractors whenever every marked value is critical.

The hypothesis on targets is essential for the formulation of (1). We do not require the chosen critical points to have backward orbits at the initial parameter. The construction first moves the singular orbits away from every critical point.

## 2. The family and the moving tails

We give details because control in the full deformation space will be used more than once. At a current base map write $q=\# S(f)$. Choose distinct anchors $a,b$ close to zero, off all marked orbits, with $f(a), f(b)$ distinct, inside $D(0,B)$ and outside $S(f)$. Also require $a,b$ disjoint from $S(f)\cup\{f(a),f(b)\}$. These choices exclude only countable sets and proper analytic coincidences.

Use the chart of Eremenko–Lyubich §3, with $t=0$ at $f$. Move the $q+2$ points in

$$
E=S(f)\cup\{f(a),f(b)\}
$$

independently by smooth bump translations $\phi_t$ in disjoint small disks inside $D(0,B)$ avoiding $a,b$. Take $\psi_t$ solving the pulled-back Beltrami equation, fixing $a,b,\infty$. Then

$$
\phi_t\circ f=f_t\circ\psi_t,\qquad
S(f_t)=\phi_t(S(f)),\qquad f_t(a)=\phi_t(f(a)),\quad f_t(b)=\phi_t(f(b)).
$$

The markings depend holomorphically on $t$ at fixed spatial arguments and $f_t(z)$ is jointly holomorphic, by the chart construction and Ahlfors–Bers dependence. Critical points move by $\psi_t$ with the same local degrees. In particular every neighborhood used below is open in the stated deformation topology. A finite succession of smaller charts remains in the original space by composing the equivalences. For finitely many distinguished critical points the markings agree on small overlaps by local uniqueness with multiplicity.

For a marked orbit $z_j=f^j(s)$ we need holomorphic continuations $h_j(t)$ of its tail, with $h_{j+1}(t)=f_t(h_j(t))$. For an eventually repelling orbit continue its cycle by the implicit function theorem. For case 2 use hyperbolic continuation as in Aspenberg–Cui §3.1. Explicitly, take a block length $l$ with minimum derivative greater than four on $K$. By compactness the inverse branches of $f_t^l$ along the orbit exist on disks of one fixed small radius about the block endpoints and send them inside the corresponding starting disks with derivative bounded by $1/2$. This follows from the implicit function theorem on finitely many local neighborhoods, shrinking the parameter ball after the radius is fixed. Pull back from arbitrarily late block endpoints and take the uniform limit by contraction. Fill intermediate times by forward iteration. The block points and intermediate points are uniformly close to the original orbit as $t\to0$. Their closure stays inside $D(0,R)$ and is expanding, since the block derivative remains greater than two there. No critical point occurs on such a tail.

Here is an explicit version for case 3 of the motion at infinity of Rempe, Proposition 3.6. It avoids any implicit dependence of a threshold on the parameter family. We use the logarithmic tract description and Lemma 1 of Eremenko–Lyubich §2. In logarithmic coordinates the inverse branches $L$ from $\Re w>\log B$ into lifted tracts satisfy

$$
 |L'(w)|\le \frac{4\pi}{\Re w-\log B}.
 \tag{2}
$$

Discard a finite prefix so $|z_j|\ge R_1>R$ throughout. Write $u_j=\log z_j$ with arbitrary choices, $x_j=\Re u_j-\log B$. Use the branch $L_j$ with $L_j(u_{j+1})=u_j$. Choose $0<\epsilon<1/2$ so $B(R_1/B)^{1-\epsilon}>R$. On $|w-u_{j+1}|\le\epsilon x_{j+1}$, integration gives

$$
 |L_j(w)-u_j|\le 4\pi\epsilon/(1-\epsilon) \le \kappa\epsilon x_j,\qquad
 \kappa=\frac{4\pi}{(1-\epsilon)\log(R_1/B)}<1.
$$

For any fixed $\eta>0$, after shrinking parameters, the continuous log based at zero parameter satisfies

$$
 |\log(\psi_t(v)/v)|\le\eta\log(|v|/B)\qquad
 (|v|\ge B(R_1/B)^{1-\epsilon}).
$$

In fact $\psi_t$ sends that exterior into $|w|>B$ uniformly by continuity of the normalized maps and inverses on the sphere. Apply Schwarz's lemma on parameter lines to the right half-plane valued logarithm of $\psi_t(v)/B$, using the half-plane automorphism taking its initial value to zero. At a fraction $\rho$ of the parameter radius the bound has factor $2\rho/(1-\rho)$.

Starting at $u_M$ for a finite terminal time $M$, pull back successively by $L_j$, then apply the lift of $\psi_t$ just described. These steps stay in $|w-u_j|\le\epsilon x_j$ by choosing $\eta(1+\epsilon)<(1-\kappa)\epsilon$. In plane coordinates each step is a continuous inverse choice for $f_t$ because $\phi_t$ is the identity beyond $B$. It is holomorphic by the implicit function theorem there. For each fixed $j$ the lifted values are bounded, so a diagonal normal-family limit as $M\to\infty$ gives compatible holomorphic tails. Their moduli are at least $B(|z_j|/B)^{1-\epsilon}$, hence remain unbounded with lower limit greater than $R$.

Throughout use the weight $W(z)=1+|z|\log(2+|z|)$. On an exterior tail (2) gives

$$
 |f'(z_j)|\ge \frac{|z_{j+1}|}{|z_j|}\frac{x_{j+1}}{4\pi}.
$$

Thus the derivative in density $1/(|z|\log(|z|/B))$ grows by a factor at least $x_j/(4\pi)>2$ per step. For any critical-free marked orbit let $D_j=(f^j)'(s)$ with $D_0=1$. In all three cases

$$
 \sum_{j\ge0} W(z_j)/|D_j|<\infty,\qquad
 |\dot h_j|\le C W(z_j)
 \tag{3}
$$

on the continued part for the second bound, in any fixed parameter direction at zero. For the exterior motion use Cauchy's estimate on the lifted disks. For bounded tails use compactness and expansion. A finite critical-free prefix only changes the constants.

## 3. Independent equations, including collisions

For each marked value $s$ impose one equation $X_s=0$.

- If $z_l$ is the first critical point on its orbit (possibly $l=0$), put $X_s(t)=f_t^l(s(t))-\psi_t(z_l)$.
- Otherwise use $X_s(t)=f_t^k(s(t))-h_k(t)$ with $k$ on the continued tail from §2.

In the first case this forces the next point to be the marked continuation of $f(z_l)$. It is marked because an unmarked singular value is attracted, whereas every marked orbit is in the Julia set. For case 3 the latter fact follows from the exterior derivative bound at bounded returns and Marty's criterion, or from Eremenko–Lyubich Theorem 1 in case of escape. For compact expansion it follows from Marty's criterion. Use complete invariance for finite prefixes.

**Rank claim.** The $m$ differentials $dX_s$ are independent in the full chart.

Write $v=\dot\phi,\ u=\dot\psi,\ \mu=\bar\partial v$. Then

$$
 \bar\partial u=f^*\mu,\qquad
 \dot f(z)=v(f(z))-f'(z)u(z),\qquad
 f^*\mu=(\mu\circ f)\overline{f'}/f'.
$$

These follow by differentiating the normalized Beltrami equation and the equivalence. Both fields vanish at $a,b$. Also $u(z)=O(W(z))$ at infinity by the same half-plane estimate as in §2. If $y_j(t)=f_t^j(s(t))$, then

$$
 \frac{\dot y_j-u(z_j)}{D_j}
 =\sum_{\nu=0}^j\frac{v(z_\nu)-u(z_\nu)}{D_\nu}
$$

up to and including the first critical hit, by the chain rule. For the second type of equation, $\dot y_j-\dot h_j=(D_j/D_k)dX_s$ for $j\ge k$. Consequently by (3),

$$
 \frac{dX_s}{D_{j_s}}=\sum_{j\in I_s}\frac{v(z_j)-u(z_j)}{D_j},
 \tag{4}
$$

where $j_s=l$ or $k$ respectively, and $I_s=\{0,\ldots,l\}$ or $\mathbb N_0$ respectively. In particular we never divide by the critical derivative.

### Plane kernels and their pushforwards

We adapt the kernel method in Cui–Wang §§4–6 to the full plane. See also Astorg §§3–5. With $dA$ plane area set

$$
 \gamma_z(w)=\frac{(z-a)(z-b)}{(w-a)(w-b)(w-z)},\qquad
 Q_s=\sum_{j\in I_s}\frac{\gamma_{z_j}}{D_j}.
$$

The $L^1(\mathbb C,dA)$ norm of $\gamma_z$ is $O(W(z))$. On compact $z$-sets use the partial fractions, with residues $1,(z-b)/(b-a),(a-z)/(b-a)$ at $z,a,b$ and cubic decay outside a larger disk. For large $|z|$ integrate on $|w|<|z|/2$ using $C|z|/(|w-a||w-b|)$, on $|z|/2\le |w|\le 2|z|$ using $C/|w-z|$, and on the rest using $C|z|^2/|w|^3$. Thus $Q_s$ converges in $L^1$. For either field $\xi=v,u$,

$$
 \int\gamma_z\,\bar\partial\xi\,dA=-\pi \xi(z).
$$

This is the distributional Cauchy formula using the residues and the two anchor zeros. One may first mollify locally and cut off at radius $T$. Continuity gives the point evaluations, the bounded distributional $\bar\partial$ gives convergence against the integrable kernel by mollification, and the cutoff error is $O_z(\log T/T)$.

Write $P$ for the quadratic differential pushforward

$$
 PQ(x)=\sum_{f(w)=x}Q(w)/f'(w)^2 .
$$

Off the singular values the change of variables on inverse sheets gives absolute convergence almost everywhere, $\|PQ\|_1\le\|Q\|_1$ and $\int(PQ)\mu\,dA=\int Q f^*\mu\,dA$. Thus (4) is $-\pi^{-1}\int (I-P)Q_s\,\mu\,dA$.

The differential $(I-P)Q_s$ belongs to the finite-dimensional space of integrable rational kernels with at most simple finite poles in $E\cup\{a,b\}$. Indeed $P\gamma_z$ is holomorphic off $E\cup\{f(z)\}$ by local inverse branches and normal convergence there. The sum of the $L^1$ norms on a branch disk is bounded by $\|\gamma_z\|_1$, so the mean-value bound gives normal convergence on smaller disks. Integrability gives at most simple poles, also at infinity in the quadratic differential coordinate, hence the coefficient is $O(w^{-3})$ at infinity. For $f(z)\notin E$ the residue there is $1/f'(z)$, from the unique pole at $z$ mapping there. These terms telescope. A stopped row ends with a critical value in $E$. For an infinite row add $\gamma_{z_{M+1}}/D_{M+1}$ to $(I-P)$ of the sum through $M$ to remove the last extra pole. This correction tends to zero in $L^1$ by (3). The finite-dimensional space is closed.

Pairing such a rational kernel with $\bar\partial v$ tests independently its residues at all points of $E$ because all $q+2$ displacements are available. A kernel left with poles at $a,b$ alone is zero by its decay. Therefore a dependence in (4) would give $PQ=Q$ for the corresponding linear combination $Q$ of the $Q_s$.

The $Q_s$ themselves are independent. For each row having a next visit to a marked value $s'$ at time $d>0$ within $I_s$, subtract $Q_{s'}/D_d$ from the original row. The tail cancels exactly, also when $s'=s$. Otherwise keep the row. At marked points the distributional $\bar\partial$ of the resulting rows has the diagonal atoms $\pi\delta_s$ and no other marked atoms. Indeed the residue expansions are absolutely summable measures by (3), including the anchor contributions. The new rows are independent in the span of the original $m$ rows. This treats collisions and repeated visits without any disjointness assumption.

### Excluding a fixed differential

Here are details for unbounded tails, for which the closed postsingular set need not be discrete. Let $Z$ be the closure in the plane of the union of marked forward orbits, starting at time zero. The differential $Q$ is holomorphic off $Z\cup\{a,b\}$ by local $L^1$ convergence. The set $Z$ is forward invariant, is contained in the Julia set and is covered by a finite set, $K$ and the closed exterior set

$$
 T_R=\{w: |f^j(w)|\ge R\text{ for all }j\ge0\}.
$$

If $PQ=Q$, equality in the integral triangle inequality implies

$$
 |Q(x)|=\sum_{f(w)=x}|Q(w)|/|f'(w)|^2
 \quad\text{a.e.}
 \tag{5}
$$

In particular $\nu=|Q|\,dA$ is finite and invariant.

First, there is a round annulus $A$ with radii strictly between $\max(B,\max_K|z|)$ and $R$ missing $Z$ (ignore the empty $K$). Only finitely many prefix and periodic points can obstruct the choice. Both $A$ and $f^{-1}(A)$ avoid the poles and the closed set of possible singularities of $Q$, by forward invariance and the choice of anchors. Each logarithmic tract over $|z|>B$ restricts over $A$ to a connected infinite-sheeted covering, the inverse image of a vertical strip under the tract logarithm. If $Q$ is not identically zero on $A$, the meromorphic ratio

$$
 \frac{Q(w)}{f'(w)^2 Q(f(w))}
$$

on each such covering is nonnegative real almost everywhere by equality in (5), hence constant. A positive constant would give infinitely many identical positive summands relative to $|Q(x)|$ for almost every $x\in A$. All constants must be zero, contradicting (5). Thus $\nu(A)=0$. All iterated preimages of $A$ have zero mass. Their union meets every neighborhood of each Julia point by Montel. Since this union is open and $Q$ vanishes there almost everywhere, continuity off the exceptional closed set gives $Q=0$ at every Julia point outside $Z\cup\{a,b\}$.

Next, $\nu(K\cup T_R)=0$. We include the area argument since escaping sets can have positive area. By finite-measure recurrence it suffices to exclude a Lebesgue density point $w$ of either set returning along a subsequence to $w$. For $K$ the uniform block inverse disks of §2 pull back fixed-radius disks at return times to $w$, univalently with derivative tending to zero. For times not divisible by the block length, first invert the bounded remainder, using compactness and absence of critical points. For $T_R$ take log disks of a fixed small radius, say $1/4$, centered at the orbit logarithms. By (2) the inverse branches map each inside the preceding one with Lipschitz constant less than $2/3$. Exponentiating gives univalent inverse branches on disks of one fixed positive plane radius at the bounded returns, again with derivative tending to zero. Every point of $T_R$ is in the Julia set by the same escape or bounded-return argument used above.

In either case let $r$ be a common inverse radius. Both closed sets have empty interior, since their forward images omit an open set and they lie in the Julia set. A fixed small open disk inside $D(w,r/4)$ disjoint from the set lies inside the half-radius disks at all late returns. Its inverse is disjoint from the set by forward invariance. Koebe distortion on these half-disks gives a missing area at least a fixed multiple of the squared inverse derivative at the center, inside a disk about $w$ of radius at most a fixed multiple of its modulus. This contradicts density. Finite sets are null as well.

Finally, on the Fatou set recurrence and the Speiser Fatou classification (Eremenko–Lyubich, Theorems 3–4) leave only periodic Siegel disks as possible carriers of mass. Attracting or parabolic convergence contributes at most finite cycles, and strictly preperiodic components cannot recur. On a periodic disk the first return is an automorphism. In the pushforward by this return all other inverse sheets contribute zero almost everywhere by recurrence and complete invariance of the Fatou set. Hence in the rotation coordinate the differential is invariant under an irrational rotation. It is meromorphic with at most simple poles there, since $Z$ is in the Julia set. In the Laurent series at the center only the power $-2$ could be invariant as a quadratic differential, and integrability excludes it. Thus $Q=0$ there too. This proves $Q=0$ almost everywhere and completes the rank claim.

## 4. Separating the marked singular orbits

We will obtain a nearby parameter at which the marked values land on **distinct repelling fixed points**, all different from the singular values, with no critical hits. At each step work in an arbitrarily small neighborhood, keeping $B,R$ and the strict margins from §2. The unmarked values remain attracted. We use the classical existence of infinitely many fixed points for class $\mathcal B$ (see Rempe, proof of Theorem 1.3). Here is a short verification.

Take a logarithmic inverse $L$ from (2), choose $X>\log B+8\pi$, and let $\Pi$ be Euclidean projection to $\Re w\ge X$. The map $w\mapsto\Pi L(w+2\pi i k)$ contracts that closed half-plane by a factor less than $1/2$. Its fixed point $w_k$ has $|w_k|=O(\log(2+k))$ for $k\to+\infty$. Indeed the displacement of $X$ has that bound by integrating (2) first horizontally to real part $X+k$, then vertically, then back horizontally. If the projection acted nontrivially for infinitely many $k$, we would have $\Re w_k=X$ and $|\exp L(w_k+2\pi i k)|\le e^X$. A subsequential limit of these plane preimages lies inside the same tract, since its image has modulus $e^X>B$ and components are relatively closed in the tract union. The logarithm on that tract would then give convergence to an interior point of the lifted tract. Applying the continuous inverse of $L$ there contradicts divergence of $w_k+2\pi i k$. Thus eventually $w_k=L(w_k+2\pi i k)$. Exponentiating yields distinct fixed points, since the exponential is injective on the lifted tract and $L$ is univalent. The fixed points are repelling by (2).

Draw an arrow from each marked value with a critical hit to the value immediately after its first critical hit. This graph is acyclic. A directed cycle would give a periodic orbit through a critical point, contradicting Julia membership. Initially no vertices have been processed. Processed vertices will have no outgoing arrows and will land on distinct repelling fixed points outside $\overline{D(0,R)}$ and off $S(f)$. Choose an unprocessed vertex $s$ with no incoming arrow. This exists by acyclicity, since processed vertices emit no arrows.

By the rank claim and the implicit function theorem there is a holomorphic parameter disk through the current base, with coordinate $t$, on which all other equations vanish and $X_s$ has a simple zero at zero. No path from another vertex leads to $s$. In particular even if the orbit of $s$ meets a critical point at time zero, none of the other equations requires following the moving orbit of $s$ after such a forced hit. Thus all other orbits follow their forced critical chains to the continued tails, retaining the hypotheses. For orbits eventually repelling always use the periodic continuation. On a sufficiently small disk these finitely many chains have exactly their old critical hits, since their finite noncritical steps persist and the continued tails avoid critical points.

**Activity on this disk.** We show that $y_j(t)=f_t^j(s(t))$ is a nonnormal family at zero. If the orbit has no critical hit, compare from index $k$ with $b_j(t)=h_j(t)$. Otherwise start the comparison at index $l$ with $b_l(t)=\psi_t(z_l)$, following its forward orbit thereafter. This follows the forced chain of the next vertex, so eventually the comparison is again with a tail from §2. In either case the initial difference has order one. At a noncritical step the order of $y_j-b_j$ is unchanged. At a critical step the comparison point is the exact continued critical point of local degree $e$, and

$$
 f_t(b_j(t)+w)-f_t(b_j(t))=w^e A(t,w),\qquad A(0,0)\ne0 .
$$

Thus the order is multiplied by $e$. After the last critical step, choose $J$ on the continued tail. The order $d$ is now fixed and finite. The leading coefficients $L_j=[t^d]\,(y_j-b_j)$ satisfy

$$
 L_j=L_J(f^{j-J})'(z_J),\qquad
 |L_j|/W(z_j)\longrightarrow\infty .
 \tag{6}
$$

Here $L_J\ne0$ and we used (3) starting at the tail.

If $z_j$ has a bounded subsequence, normality would give a further subsequence uniformly bounded on a disk about zero. The comparison functions are also bounded there along that subsequence by §2, contradicting (6) by Cauchy's estimate. If $z_j\to\infty$, normality gives a subsequence tending locally uniformly to infinity near zero. A spherical limit of holomorphic functions cannot have an isolated pole there, by Hurwitz applied to reciprocals on a smaller disk. On a common smaller disk both $y_j,b_j$ then have modulus greater than one. Choose logarithms agreeing at zero. The coefficient of degree $d$ in their log difference is $L_j/z_j$, since all lower differences vanish. Each logarithm has positive real part, so the half-plane coefficient bound gives $|L_j/z_j|\le C_d\log |z_j|$, again impossible. This use of the first differing coefficient avoids raising the logarithmic weight to the power $d$.

Choose two fresh large repelling fixed points different from all the finitely many fixed points reached by marked orbits and outside $\overline{D(0,R)}\cup S(f)$. Their continuations are distinct. If no $y_j$ hits either continuation on a neighborhood, subtract the first and divide by the difference of the two. The resulting holomorphic family omits zero and one, contradicting nonnormality by Montel. Hence there are arbitrarily close parameters where $s$ lands on one of the chosen fixed points.

At this new parameter the other marked values cannot reach that fixed point. Their final tails are either unbounded, confined inside $D(0,R)$, or on other repelling cycles. Unmarked values remain attracted. The new orbit cannot hit a critical point, since it would then reach a singular value, necessarily itself, making it periodic through a critical point. It cannot meet any singular value at positive time either, since the fresh fixed point is not singular. The earlier processed orbits retain their properties. Recenter and repeat. After $m$ steps all marked orbits have the claimed form. At each step $M_{f_t}=M_f$ with the same local manifold topology. The steps are finite in number and may all be taken inside the initially given neighborhood, keeping the chosen critical point labels. The inequalities fixing $B$ persist by continuity. For unbounded tails the lower bound in §2 leaves a strict margin above $R$ at each of the finitely many steps. The new fixed targets are covered by case 1 regardless of their moduli.

## 5. Independent return times and multiplicity

Denote the prepared map by $F$. Its marked orbits first reach pairwise distinct repelling fixed points $p_i$ at times $k_i\ge1$. Let $P_0$ denote the union of all singular orbits of $F$, including time zero. Its closure adds at most the attracting cycles of unmarked values. No $c_i(F)$ lies in this closure, since its image is a marked singular value and no marked orbit hits a critical point. This is why a critical point that was itself an omitted value at the original map causes no exception.

There are at least two finite singular values. Otherwise the existence of a critical value leaves just one singular value $s$. The connected covering of $\mathbb C\setminus\{s\}$ obtained by deleting $F^{-1}(s)$ from the plane would have a nonzero subgroup of $\mathbb Z$ as image of its fundamental group, by a small loop around a critical preimage. This is finite index, contradicting the infinite degree off the singular set (Great Picard).

Fix the positions of two distinct singular values at their prepared locations. The $m$ landing differentials in §3 still have rank $m$ after this normalization. Indeed the two tangent directions of affine conjugacy annihilate the repelling landing equations and span arbitrary motions of the chosen pair. These conjugacies belong to the chart locally by §2 and the coordinate description. Subtracting an affine tangent therefore puts any tangent into the normalized subspace without changing the differentials. Take a local complex $m$-slice there through $F$ on which

$$
 x_i=F_x^{k_i}(s_i(x))-p_i(x),\qquad i=1,\ldots,m
 \tag{7}
$$

are coordinates, using §3. Here $F_0=F$, and $s_i(x),p_i(x),c_i(x)$ denote the markings of $F_x$. Choose small disjoint round disks $D_i$ about $p_i$, avoiding the singular and critical sets. The inverse $A_{i,x}$ fixing $p_i(x)$ is defined on neighborhoods of their closures, maps them strictly inside themselves and has derivative modulus at most $\theta<1$ there (on the respective disk). All these choices persist on a small parameter polydisk.

We describe the needed inverse choices for one $i$, temporarily dropping the index. The following elementary observation supplies all finite paths. For any $u\notin\overline{P_0}$ the inverse images of $u$ under positive iterates meet every neighborhood of the repelling fixed point $p$. Indeed $u$ is a regular value with infinitely many preimages, by the covering property and the infinite number of sheets of a transcendental entire function off its finite singular set. If a neighborhood misses the backward orbit, all iterates omit two such preimages, contrary to Montel. All paths ending at $u$ avoid singular values, and every step before $u$ is noncritical, by forward invariance of $P_0$ and the definition of a critical value.

**Exit.** Use this observation for $c=c_i(F)$. For some $h\ge1$ there is $e\in D_i$ with $F^h(e)=c$. The implicit function theorem continues $e=e(x)$ with $F_x^h(e(x))=c_i(x)$. On this segment the endpoint alone is critical, and no point including the endpoint is singular. These finite exclusions persist.

**Two inverse returns.** Pick a preimage $u$ of $p$ outside $\overline{P_0}$. This is possible since $p$ is a regular value, each marked orbit is finite and no attracted orbit or its limiting cycle maps to $p$. This $u$ is noncritical and nonsingular. Find a positive preimage $y\in D_i$ of $u$ as above. Then $F^d(y)=p$ for some $d\ge2$, $y\ne p$, and all steps avoid critical points and singular values. Let $H_x$ be the local inverse of $F_x^d$ near $p$ through $y$ at $x=0$. On a sufficiently small disk about $p$ its images and intermediate iterates retain these exclusions. For sufficiently large fixed $l$ use the two inverse branches of length $b_i=d+l$,

$$
 B_{0,x}=A_x^{d+l},\qquad B_{1,x}=H_x\circ A_x^l .
$$

They take $\overline{D_i}$ into disjoint compact subsets of $D_i$ and all intermediate steps avoid the two forbidden sets. Indeed at zero parameter their images converge to $p$ and $y$ as $l$ increases. Fix $l$ and shrink parameters. Superscripts on inverse maps mean iteration.

**Solving simultaneously.** Restore indices. On a fixed parameter polydisk $\|x\|_\infty<r$ all the preceding finite choices work. Shrink first so the initial segments through $k_i$ remain critical-free and avoid all singular values at positive times, and all parameters lie in $U$. Choose a fixed integer $L$ large. For the desired $n_i$ write

$$
 n_i-1-k_i-h_i=L+b_i M_i+r_i,\qquad
 0\le r_i<b_i .
$$

For large enough $n_i$, $M_i\ge0$. For a binary word $\sigma_i$ of length $M_i$ let $B_{\sigma_i,x}$ denote the composition of the indicated $i$-branches, first letter outermost. Put

$$
 w_i(x)=A_{i,x}^{L+r_i}\circ B_{\sigma_i,x}(e_i(x)),
 \qquad G_i(x)=w_i(x)-p_i(x).
$$

These maps are holomorphic on the **same** polydisk for all lengths and words. Uniformly $\|G\|_\infty\le C\theta^L$ there. By Cauchy's estimate the derivative operator norm on the closed half-polydisk is at most $2m C\theta^L/r$. Fix $L$ so $G$ maps the half-polydisk strictly into itself with derivative norm less than $1/2$. The fixed point $x=G(x)$ exists by contraction and solves $F_x^{k_i}(s_i(x))=w_i(x)$ by (7). The prescribed paths now give exactly (1), with no forbidden intermediate hit. These equations are transverse on the slice, since $I-DG$ is invertible and forward iteration from $w_i(x)$ to $c_i(x)$ has nonzero spatial derivative. More explicitly, the derivative of each critical landing difference equals the corresponding row of $I-DG$ multiplied by this spatial derivative.

For a fixed vector of lengths, two distinct word tuples cannot yield the same parameter. In a differing coordinate cancel the common initial inverse iterates by injectivity. The first different letters give disjoint images. Thus there are at least $2^{\sum M_i}$ different maps in the coordinate slice. For a sufficiently large common threshold $N$ each $M_i\ge n_i/(2b_i)$, giving an exponent $(\log 2)/(2\max_i b_i)$ before quotienting. Each affine conjugacy class contributes at most $q!$ maps. From one representative, two conjugacies inducing the same permutation of the singular labels must coincide, since the images of the two labels sent to the fixed pair determine an affine map. Increasing $N$ absorbs this factor with $\delta=(\log 2)/(4\max_i b_i)$. This finishes the proof.

## 6. Examples and scope

For $f(z)=a\cosh z$ with real $a\ge1$, the two singular values $\pm a$ merge after one step and escape. Indeed $a\cosh x>x$ for real $x\ge0$, and the positive orbit cannot have a finite limit. The factorization through $e^z$ and $w\mapsto a(w+1/w)/2$ gives the two critical values and no finite asymptotic value. Choose $0,i\pi$ as respective critical targets. The identity graph yields two separate superattractors of arbitrary sufficiently large periods. The transposition yields one of exact period $n_1+n_2$. These are statements in $M_f$.

For $f(z)=\exp(z^2)$, the only finite singular values are the omitted asymptotic value $0$ and the critical value $1$, by the polynomial and exponential coverings. The orbit $0\mapsto1\mapsto e\mapsto\cdots$ escapes, since $e^{x^2}>x$ for $x\ge1$. Here $0$ is also the critical point, so the initial marked orbit hits a critical point at time zero. Send both edges to $1$ using that critical point. Formula (1) puts the continued critical value on a superattractor and sends the continued omitted value to it in the independently chosen number of steps. No edge is directed to the omitted value.

The theorem requires a marked critical value to receive an edge. It does not cover purely asymptotic families, general recurrent dynamics or a prescribed lower-dimensional family such as a real slice. It gives no parameter-area estimate and does not address the validity of a general density proof.
