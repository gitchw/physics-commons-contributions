# The optimal uniform mixing exponent at small Hölder regularity

## 1. Statement and scope

Take a planar periodic Sinai table as in [PC-11423](https://openrsi.foundation/openrsi-physics/commons/p/PC-011423/), with finitely many disjoint closed strictly dispersing scatterers of class $C^3$ and positive curvature. Every straight ray encounters a scatterer interior. We work in collision time. Write $T$ for the map, $M$ for the collision annuli, $\mu_0$ for the unique measure of maximal entropy (MME), and $h=h_*>0$ for its entropy. Use natural logarithms and the usual arclength and angle metric, with different annuli separated. Set

$$
R_n(a)=\sup_{\|f\|_{C^a},\|g\|_{C^a}\le1}
\left|\operatorname{Cov}_{\mu_0}(f,g\circ T^n)\right|,
\qquad
\gamma(a)=\liminf_{n\to\infty}-\frac1n\log R_n(a).
$$

Use the supremum norm plus the Hölder seminorm, with Lipschitz regularity at $a=1$. Thus $\gamma(a)$ is the supremum of all admissible exponential decay exponents in the question. Constants in the estimates can depend on the table and regularity.

Write $J^u T$ for expansion on the unstable line in the Euclidean metric of the annulus coordinates. For $t>0$ put

$$
P(t)=\sup_\nu\left(h_\nu(T)-t\int\log J^u T\,d\nu\right),\qquad D(t)=h-P(t).
$$

This is the geometric pressure of Baladi and Demers [BD, (1.7)]. The supremum runs over invariant probabilities giving full mass to the two-sided nonsingular set, with infinite integral giving value $-\infty$. Set $P(0)=h$.

**Theorem.** There exists $b=b(Q)>0$ such that for $0<a\le1$,

$$
\min\{b,D(a)\}\le\gamma(a)
\le \limsup_{n\to\infty}-\frac{1}{n}\log R_n(a)\le D(a).
\tag{1}
$$

Moreover $P(0+)=h$. For every $0<a\le1$ with $D(a)\le b$, in particular for every sufficiently small $a>0$, the following limit exists.

$$
\boxed{\displaystyle
\lim_{n\to\infty}-\frac1n\log R_n(a)=h-P(a).}
\tag{2}
$$

The slope at zero is

$$
\lim_{a\downarrow0}\frac{\gamma(a)}a
=\int\log J^uT\,d\mu_0
\quad\text{in }(0,+\infty].
\tag{3}
$$

No sparse recurrence hypothesis is used. In particular the infimum of the $\rho$ in PC-11423 for small $a$ is $\exp(P(a)-h)$. We do not assert that this infimum is attained, that the formula extends to all $a$, or that the slope in (3) must be finite. The lower bounds on $R_n$ allow the observables to depend on $n$, as required to test a uniform inequality.

**Prior work.** Lima and Matheus [LM, Theorem A] already answer the exponential mixing question affirmatively. The lag $n=0$ follows from $R_0(a)\le2$. Their result supersedes the conditional polynomial bound of Demers and Korepanov [DK, Theorem 2.1]. The subject here is the sharp dependence of the *same uniform estimate* on regularity. The main additional steps are an estimate for coupling failures weighted by the expansion on both sides of the gap, and a matching test using cylinders typical of another equilibrium state. Only $\mu_0$ is used to evaluate correlations. The appendix gives a separate proof of the needed cylinder lower bound near zero. We also supply the entropy approximation needed at $t=0$.

## 2. Inputs and notation

Write $M'$ for points whose entire orbits are nonsingular. Use the finite partition of the open continuity domains common to $T$ and $T^{-1}$, with coding $c$, shift $\sigma$, and $\Sigma=\overline{c(M')}$. Intervals of integers are inclusive unless indicated otherwise. Write $[i,j]=\varnothing$ if $i>j$. We list the results used so that the choice of coding and the role of singularities are explicit.

1. [LM, Section 3, Propositions 3.1, 3.2, 3.4] and [CD, Theorem 1.4, Remark 3.12, Propositions 3.13, 3.22]. The inverse coding extends continuously to $\pi:\Sigma\to M$. Equal symbols on $[-k,k]$ imply projected distance at most $C e^{-\lambda k}$ for some $\lambda>0$. The shift has a unique, mixing MME $\mu$ projecting to $\mu_0$. Every positive-entropy ergodic shift measure lives almost surely on codes of regular trajectories with nontrivial local stable and unstable arcs containing the point in their interiors. Coding there preserves entropy. We use only the closure of *nonsingular* codes, called $\check X$ in [CD]. It sits inside their larger space $X$, so the full-measure assertion of their Proposition 3.22 applies.
2. Write $\mathcal L_k$ for its length-$k$ language and $\mathcal F_k$ for minimally forbidden words, meaning absent words with every proper contiguous subword present. For constants independent of $k\ge1$,

$$
e^{hk}\le |\mathcal L_k|\le A e^{hk},\quad
\mu([w])\le A e^{-hk}\quad(w\in\mathcal L_k),\quad
|\mathcal F_k|\le A k e^{hk/2}.
\tag{4}
$$

Here $[w]$ denotes a symbolic cylinder, $\mathcal A$ the finite alphabet and $|\mathcal L_0|=1$. We may enlarge $A$ throughout. The middle estimate is [LM, Lemma 2.2]. The last estimate is the stronger of the two bounds in [LM, (3.4)]. In particular we may use $|\mathcal F_k|\le B e^{(h-\eta)k}$ with $\eta=h/4$.

3. [CD, Sections 3.1 and 3.3, Lemmas 3.1 and 3.26, Proposition 4.4]. At a point of $M'$ the leaf with fixed past through time zero is an unstable arc and the leaf with fixed future from zero is stable. They may degenerate to points or omit endpoints. Their interiors have the prescribed one-sided itineraries. Unstable slopes belong to $[\kappa_{\min},\kappa_{\max}+1/\tau_{\min}]$ and stable slopes to its negative. Uncut arcs in the corresponding cones have bounded length and expand at least $C^{-1}e^{\lambda k}$ in the expanding direction, decreasing $\lambda$ if needed. A subarc of an unstable leaf of length at least $\delta>0$ in one open atom realizes at least $c_\delta e^{hk}$ different continuations at $[1,k]$, with $c_\delta>0$ for small fixed $\delta$. Indeed [CD, (4.1)] counts intersections with open cells. Each contains a relatively open piece, hence a nonsingular point by [CD, Lemma 3.26]. Time reversal gives the past version. We also use the local crossing property of these arcs, explained below.
4. [BD, Theorems 1.1, 1.2 and 2.5]. For $0<t\le1$ the supremum is attained by a mixing, fully supported $\nu_t$ satisfying
$\int |\log d(z,S)|\,d\nu_t(z)<\infty$,
where $S$ is the common one-step singular set including grazing and its forward and backward images. Testing with the smooth invariant measure in [BD, (1.6)] gives $P(t)\ge0$ in this range. We will prove the needed right continuity at zero independently of the sparse recurrence clause in [BD, Theorem 1.1].

We use two elementary entropy observations. For an arbitrary probability supported on a subshift, write $H_N$ for the entropy of its first $N$ symbols. If $\xi_N$ is any sequence of probabilities and $\bar\xi_N=N^{-1}\sum_{j=0}^{N-1}(\sigma^j)_*\xi_N$, then for every fixed $q\le N$,

$$
\frac{H_N(\xi_N)}N\le \frac{H_q(\bar\xi_N)}q+\frac{2q\log|\mathcal A|}{N}.
\tag{5}
$$

Split into $q$-blocks for each initial offset, allow two partial blocks, sum over offsets and use concavity. In particular, along a weakly convergent subsequence of the averages, the limiting invariant probability has entropy at least the limsup of the left side on that subsequence. The same argument works on a product alphabet or in grouped symbols. It also works for finite strings placed in the full shift by arbitrary padding. In this last case fixed forbidden words excluded inside each string have zero limiting probability, since only the ends can cause an occurrence. Second, taking one representative per admissible $N$-word with equal weights gives $\bar\xi_N\to\mu$ by (4), (5) and uniqueness.

## 3. Pressure at zero without sparse recurrence

We construct invariant probabilities of entropy arbitrarily close to $h$ with finite unstable exponent. Two counting facts make this possible.

**Pairs of return blocks.** There is a measurable $R\subset c(M')$ of positive $\mu$-measure such that any past and future from $R$ can be joined at their common zero symbol. This is the local crossing property underlying [CD, Proposition 3.19, Remark 3.21]. Take regular points in one open atom with both arcs extending at least a fixed small horizontal distance to each side inside the atom, then restrict the centers to a sufficiently small box of positive measure. For a common available width $2r_0$, take the box diameter much smaller than $r_0$. On a common horizontal interval about the box center the difference of the unstable and stable graphs has derivative at least $2\kappa_{\min}$ and value at the center bounded by a constant times the box diameter. The two graphs therefore cross in their interiors. The crossing has the specified nonsingular past and future, hence lies in $M'$. Such boxes and length thresholds can be chosen from countable families because regular points have full measure.

For all large odd $N$, let $\mathcal B$ be the distinct $[0,N)$ words from $R\cap\sigma^{-N}R$. By mixing and (4), $M_B=|\mathcal B|\ge c e^{hN}$ for a fixed $c>0$. Any **two** of these blocks concatenate admissibly by the crossing at time $N$. This gives no automatic assertion for three or more.

**Grazing words.** Let $N=2k+1$. At most $C(1+k)^2 e^{hk}$ words on $[-k,k]$ admit a sequence whose projection at the center is grazing. Indeed the past and future subwords on $[-k,-1]$ and $[1,k]$ specify increasing and decreasing domains [LM, Proposition 3.2]. The projected point lies in both closures by approximation. On each horizontal grazing boundary each domain closure cuts out an interval, a singleton or the empty set, by the monotonicity of the bounding graphs on a proper arc. There are $O(e^{hk})$ endpoints. Partition the boundary circles into those points and the intervening arcs. Membership in each closed interval is constant on each piece. At any one point at most $Kk$ domains of each type can meet by [LM, (3.3)]. Count the pairs and allow the fixed alphabet size for the center. This proves the bound even for codes defined only by limits.

**Excluding bad strings.** On the alphabet $\mathcal B$ forbid an $r$-block string whenever a minimally forbidden word meets its first and last blocks and is contained in the string. Do the same for the length-$N$ grazing words. Call the resulting sets $\mathcal E_r$. For minimal forbidden words only $r\ge3$ is possible. If the offending word has length $\ell$, then $\ell\ge (r-2)N+2$. The portions before and after it each lie in one block, so for a fixed placement there are at most $A^2 e^{h(rN-\ell)}$ choices for them. Allow at most $N^2$ choices of endpoints. For grazing words only $r=1,2$ are possible and the same remainder count applies. Consequently, with $C_0$ fixed independently of $r,N$,

$$
\frac{|\mathcal E_r|}{M_B^r}\le
\begin{cases}
C_0^r (N+1)^4 e^{-hN/2},&r=1,2,\\
C_0^r (N+1)^2 e^{-\eta(r-2)N},&r\ge3.
\end{cases}
\tag{6}
$$

For large $N$ this gives $\sum_{r\ge1}2^{r-1}|\mathcal E_r|/M_B^r<1/2$. Let $B_j$ count locally allowed $j$-block strings and $B_0=1$. Subtracting extensions that end with a forbidden string gives

$$
B_j\ge M_B B_{j-1}-\sum_{r=1}^j|\mathcal E_r|B_{j-r}
\ \ge\ (M_B/2)B_{j-1}.
$$

The second inequality follows by induction using $B_{j-r}\le (2/M_B)^{r-1}B_{j-1}$. By (5) applied to uniform locally allowed strings there is a two-sided invariant block process avoiding every exclusion, with entropy at least $\log(M_B/2)$. Concatenate and average the $N$ phases. Its entropy per symbol is at least $\log(M_B/2)/N$ since aligned concatenation is injective, the $N$-step entropy is affine under this finite average, and $h(\sigma^N)=Nh(\sigma)$.

Every resulting sequence belongs to $\Sigma$ since it contains no minimal forbidden word. The compact shift-invariant set of these sequences avoids all the grazing words. Thus $\cos\varphi(\pi x)$ has a strictly positive minimum on this set. Take a positive-entropy ergodic component with entropy at least $\log(M_B/2)/N-1/N$. Its projection is a genuine invariant billiard measure by Section 2 and has bounded $\log J^uT$ almost surely by the derivative formula below. Its entropy tends to $h$ as $N$ grows. First fix such a measure, then send $t$ to zero in the variational definition. This proves $P(0+)=h$, since uniform expansion gives $P(t)\le h-\lambda t$ (decreasing $\lambda$ if needed). In particular $D(t)>0$ and $D(t)\to0$.

## 4. Expansion weights on the regular coding

Write $z=(r,\varphi)$, $z'=Tz$, $u=\cos\varphi$, $u'=\cos\varphi'$, and denote the curvatures by $\kappa,\kappa'$. On a smooth branch the derivative in consistent positive boundary orientations is

$$
DT_z=-\frac{1}{u'}\,L(z),\qquad
L(z)=
\begin{pmatrix}
\tau\kappa+u & \tau\\
\kappa'(\tau\kappa+u)+\kappa u' & \tau\kappa'+u'
\end{pmatrix}.
\tag{7}
$$

Indeed the outgoing direction has angle differential $\kappa\,dr+d\varphi$. Projecting the differentiated flight equation normally to the velocity gives $-u'\,dr'=u\,dr+\tau(\kappa\,dr+d\varphi)$. Reflection gives $d\varphi'=\kappa'\,dr'-(\kappa\,dr+d\varphi)$.

All four entries of $L$ are bounded above and away from zero. This uses both flight bounds and positive curvature. The flight length extends continuously on $\Sigma$ using the initial symbol and the two projected footpoints. To see this, choose one lifted copy of each obstacle. On a connected open atom the target lift relative to the source is constant by continuity and discreteness. Thus the length is the distance between the two corresponding lifted footpoints. On a limiting code use the same lifts, even when a limiting ray has an extra tangency. Accordingly $L$ extends continuously, with $\det L=uu'$.

For completeness, the positive unit vector $e(x)$ of the unstable line extends continuously to codes. Transport any positive slope from time $-j$ by the matrices $L$ and normalize. For a matrix with entries $A_1,B_1,C_1,D_1$ in row order, the slope map is $s\mapsto (C_1+D_1s)/(A_1+B_1s)$. Its derivative in log-slope coordinates has absolute value

$$
\frac{|A_1D_1-B_1C_1|s}{(A_1+B_1s)(C_1+D_1s)}
\le \frac{|A_1D_1-B_1C_1|}{A_1D_1+B_1C_1}<1
$$

uniformly, and its image lies in a fixed compact subinterval of $(0,\infty)$. This gives uniform convergence and identifies the invariant direction on nonsingular codes by cone invariance. Set

$$
\psi(x)=\log\|L(x)e(x)\|-\log u(\pi\sigma x)
$$

with value $+\infty$ at a zero denominator. Here $u(z)=\cos\varphi(z)$ and $L(x)$ means the extended numerator matrix. The function $\psi$ is bounded below, each $\min(\psi,H)$ is continuous, and $\psi=\log J^uT\circ\pi$ on nonsingular codes. Uniform expansion gives $S_k\psi\ge\lambda k-C$, where $S_k\psi=\sum_{i=0}^{k-1}\psi\circ\sigma^i$. Indeed the bound holds on the dense nonsingular codes and passes to limits because $\exp(-S_k\psi)$ is continuous. For nonsingular points,

$$
J^u T^k(z)\le\|DT^k_z\|\le C J^u T^k(z).
\tag{8}
$$

For the upper bound the absolute matrix product is positive and each component of the initial unit unstable vector is bounded below. Apply the product componentwise to the absolute value of any unit vector. Conversely the expansion of any nonnegative unit vector is at least a fixed multiple of $J^uT^k$ for $k\ge1$, by comparing after the first positive matrix. Both comparisons hold for the opposite quadrant by sign reversal.

For a word $w$ of length $k$ define

$$
U(w)=\max_{x_{[1,k]}=w}e^{-aS_k\psi(x)},\qquad U(\varnothing)=1.
$$

Define $V$ in the reversed dynamics for a word on $[-k,-1]$ read in ordinary chronological order. The involution $(r,\varphi)\mapsto(r,-\varphi)$ conjugates $T^{-1}$ to $T$ off the singularities and permutes the atoms, so $V$ amounts to $U$ after word reversal and symbol permutation. Both weights are submultiplicative on allowed concatenations, and uniformly bounded by a constant. Their word sums obey, for every $0<d_0<D(a)$,

$$
\sum_{w\in\mathcal L_k} U(w)=\sum_{w\in\mathcal L_k} V(w)
\ \le\ C_{a,d_0}e^{(h-d_0)k}.
\tag{9}
$$

Here is a direct proof. Put masses proportional to $U(w)$ on maximizing representatives to obtain $\xi_k$. The log of the sum equals the entropy on positions $[1,k]$ minus $ak\int\psi\,d\bar\xi_k$. Moving the entropy window by one costs at most $2\log|\mathcal A|$. Along a subsequence achieving the upper exponential growth rate let $\bar\xi_k$ converge to $\xi$. By (5) and first truncating $\psi$ above, the rate is at most $h_\xi-a\int\psi\,d\xi$. Every ergodic component with positive entropy gives a value at most $P(a)$ by the regular coding. Zero entropy components give at most $-a\lambda$ by the uniform sum bound. Use entropy affinity, monotone convergence after a constant shift, and $P(a)\ge0$. This proves (9).

**One-sided oscillation.** On codes agreeing at every position $\le k$, $k\ge0$, with common word $w$ on $[1,k]$, the essential oscillation of $F=f\circ\pi$ is at most $C U(w)$ for $\|f\|_{C^a}\le1$. To verify this for regular codes, shift by $k$. The two resulting points lie on the same local unstable arc. The segment between them pulls back $k$ steps without cutting, lies in the prescribed forward cell at time zero and has image length bounded by a table constant. The expansion along it is bounded below by $C^{-1}U(w)^{-1/a}$ by (7)–(8) and the definition of $U$. One may first check the derivative lower bound on the dense nonsingular points of the segment [CD, Lemma 3.26] and extend along the smooth branch. This bounds the distance at zero and proves the oscillation estimate. For $k=0$ use boundedness. The reflected assertion uses $V$.

## 5. Counting failures with weights outside the gap

The next estimate is stronger than applying an unweighted mixing bound to the two sup norms. We include the details of the extension to weighted observables.

**Lemma.** There is $b>0$ depending only on the coding with the following property. Suppose $0<d_0<\min(b,D(a))$. Suppose $A_-$ depends on coordinates $\le0$ and $A_+$ on coordinates $\ge d$, $d\ge1$, and almost surely

$$
|A_-|\le U(x_{[-l,-1]}),\qquad
|A_+|\le V(x_{[d+1,d+r]}),\qquad l,r\ge0.
$$

Then
$$
|\operatorname{Cov}_\mu(A_-,A_+)|\le C_{a,d_0}e^{-d_0(l+r+d)}.
\tag{10}
$$

**Proof.** We detail which features of [LM] are used. Take two independent sequences $x,y$ with law $\mu$. The grid exchange of [LM, pp. 9–12, Lemma 2.7] is a measure-preserving involution of this pair. In the gap it tries cuts after $i\in\Lambda=m\mathbb Z\cap[0,d)$, for an integer $m$ fixed below. It swaps tails at a successful cut with equal symbols and two admissible splices. On failure $E$ it is the identity. At success the first output keeps $x_{\le0}$ and takes $y_{\ge d}$. Subtract the independent expectation from the expectation evaluated on the first output. This bounds the absolute covariance by

$$
\mathbb E\left[1_E\,U(x_{[-l,-1]})
\big(V(x_{[d+1,d+r]})+V(y_{[d+1,d+r]})\big)\right].
\tag{11}
$$

Versions can be taken measurable on the specified half-spaces. Null exceptional sets are harmless by invariance of the pair law.

Call a grid site good if the symbols agree and neither splice creates a minimally forbidden word of length $\le m$. This is the clopen event $G_m$ at that site in [LM, Section 2]. Its probability is at least a fixed $p>0$ independent of $m$ by [LM, Lemma 2.3]. Write $N_g=\lceil d/m\rceil$. We use the following deterministic implication of their marker rule [LM, proof of Theorem 2.8]. Failure implies one of the following events.

- Fewer than $pN_g/2$ sites are good.
- There are disjoint integer intervals $I$ meeting $\Lambda$, each of length $s_I>m$, with total length $L\ge pd/8$. On each interval, a prefix of one sequence followed by the complementary suffix of the other forms a minimally forbidden word of length $s_I$.

Indeed a failed equal-symbol trial jumps to the first grid point at or beyond the earliest right endpoint of an obstruction. Every good site visited or skipped on failure is covered by such an obstruction of length greater than $m$. A minimal subcover of the good sites splits by alternating indices in left-endpoint order into two disjoint families, since triple overlap would make the middle interval redundant. Each selected interval covers at most $2s_I/m$ sites. This gives the stated total for one family.

Here are the weighted counts for the two events. On any pair of strings in a common finite window of length $s$, their joint cylinder has mass at most $A^2e^{-2hs}$ by (4). We can split the window into pieces, ignore compatibility between pieces, and count pairs on each piece with normalization $e^{-2h}$ per position. An unrestricted piece costs at most $A^2$, and one carrying a single weight $U$ or $V$ on either sequence costs at most $C_{a,d_0}' e^{-d_0 s'}$ for length $s'$ by (9). All these are counting bounds, with no independence in time assumed.

For the first event, take the window $[-m,mN_g+m-1]$. Its normalized pair count for this event is at most $C_m e^{-c_m d}$ with $c_m>0$. To see this, if the rate loss were zero, choose one pair of extensions per such word pair with equal probabilities along a violating subsequence. Discarding the two margins for the entropy computation costs at most $4m\log|\mathcal A|$. Thus the entropy on the middle $N_g$ grouped symbols is $2hmN_g-o(N_g)$. Apply (5) to the product shift in groups of $m$. By [LM, Lemma 2.1] its unique MME is $\mu\otimes\mu$. Yet the limiting mass of $G_m$ is at most $p/2$ by averaging, contradicting its lower bound. This is the word-count version of [LM, Lemma 2.4]. The window removes at most $3m$ positions of the outside weights in total. By submultiplicativity we may retain their exterior portions and bound the discarded factors by constants. Thus the first event contributes at most $C_{a,d_0,m}e^{-d_0(l+r)-c_m d}$.

For the second event fix the family. On an interval of length $s$ the normalized pair count is at most

$$
2s\,|\mathcal F_s| A^2 e^{hs}e^{-2hs}
\le 2s B A^2 e^{-\eta s}.
$$

Indeed choose the splice, the forbidden word and the two unused pieces. To account for outside weights, enlarge $[0,d]$ just enough to include every selected interval. The enlargement has total extra length at most $L$ since each interval meets the grid. Retain only the parts of the two weights strictly outside this enlarged window. Each retained piece is contiguous. The total lost weighted length is at most $L$. The two exterior pieces therefore cost at most $C_{a,d_0}e^{-d_0(l+r)+d_0 L}$. For $k$ selected intervals, there are at most $k+1$ unrestricted gaps inside the enlarged window. Their factors $A^2$ can be absorbed into the interval bounds with one overall constant. For all sufficiently large $m$, each $2sBA^4e^{-\eta s}$ for $s>m$ is bounded by $e^{-\eta s/2}$. Hence for $d_0\le\eta/4$ the resulting bound is

$$
C_{a,d_0} e^{-d_0(l+r)} e^{-\delta L},\qquad \delta=\eta/4.
$$

There is no pressure-sum constant raised to the number of intervals. Only two exterior pieces use (9). Summing over the families costs at most

$$
e^{-\delta pd/16}\prod_{\substack{I\cap\Lambda\ne\emptyset\\ |I|>m}}
(1+e^{-\delta |I|/2})
\le \exp\left(-\delta pd/16+d\sum_{s>m}s e^{-\delta s/2}\right).
$$

For the first inequality in this summation we used $L\ge pd/8$ and then dropped disjointness. Now fix $m$ large enough that the sum in the exponent is at most $\delta p/32$. We may take $b=\min\{\eta/4,\delta p/32,c_m\}$. This proves (10). $\square$

## 6. Correlation upper bound

Let $F=f\circ\pi$, $G=g\circ\pi$, taking both norms at most one. Put $F_i=\mathbb E(F\mid x_{\le i})$ and $G_j=\mathbb E(G\mid x_{\ge-j})$ for $i,j\ge0$. Write $\Delta_i F=F_i-F_{i-1}$ with $F_{-1}=0$ by convention, and likewise for $G$. Section 4 gives almost surely

$$
|F-F_i|\le C U(x_{[1,i]}),\qquad
|\Delta_i F|\le C U(x_{[1,i-1]})\quad(i\ge1).
\tag{12}
$$

For the second bound condition the first at index $i-1$ on the larger sigma field. The initial level satisfies $|\Delta_0 F|\le1$. Use the reflected bounds for $G$. By (4) and (9) the expected weight on a length-$k$ block is at most $C e^{-d_0 k}$. The expected product on two disjoint blocks of lengths $k,j$ is at most $C e^{-d_0(k+j)}$ by summing the intervening words using (4). The product of the expectations has the same bound.

Expand $F$ through $F_{n-1}$ for $n\ge1$, retaining $F-F_{n-1}$ as an error. Its covariance with $G\circ\sigma^n$ is $O(e^{-d_0(n-1)})$. Against $\Delta_iF$, $0\le i<n$, expand $G$ through $G_{n-i-1}$. The shifted remainder and $\Delta_i F$ have disjoint bounding blocks of lengths $n-i-1$ and $(i-1)_+$, so the covariance error is $O(e^{-d_0(n-2)})$ per $i$. For each surviving pair $i+j<n$ apply (10) with origin shifted to $i$ and

$$
l=(i-1)_+,\qquad r=(j-1)_+,\qquad d=n-i-j.
$$

For example the left weight uses $[1,i-1]$ and the right weight $[n-j+1,n-1]$ when both are nonempty. The sum $l+r+d$ is at least $n-2$. Summing proves $R_n(a)\le C_{a,d_0}(1+n)^2 e^{-d_0n}$ for every $0<d_0<\min\{b,D(a)\}$, giving the first inequality of (1).

## 7. Lower mass of cylinders with controlled endpoint orbits

The covariance lower bound uses cylinders selected with the positive-parameter equilibrium state. We prove a lower Gibbs estimate on a suitable set of words. It will suffice to control distances to singularities from each end of the word, with exponentially decreasing requirements towards the middle.

**A supply of pasts.** Fix a small $\delta>0$. If $V_0$ is a compact stable subarc of length $\delta$ inside an open atom and in the interior of a local stable leaf through a nonsingular point, there are constants $\ell_0,c_1>0$, independent of the particular arc, with the following property. For every $s\ge0$ there are at least $c_1 e^{hs}$ distinct past words on $[-s,-1]$ realized at nonsingular points of $V_0$ whose local unstable leaf has length at least $\ell_0$.

We give details on the regular coding, using the one-sided measure idea of [CD, Sections 2.3 and 5.1–5.2]. On the compact space of pasts through zero from $\Sigma$, let $m^-$ be the metric outer measure obtained by covering by terminal cylinders of lengths $k\ge N$, charging $e^{-hk}$, taking the infimum and then the limit $N\to\infty$. Its restriction to Borel sets is a measure by the metric outer measure theorem, since arbitrarily fine cylinders separate sets at positive distance. From (4) the total mass is at most $A$, and each length-$k$ cylinder has mass at most $A e^{-hk}$ by extending on the left. On a fixed terminal $j$-cylinder, deleting the last $j$ symbols multiplies the measure by $e^{hj}$ on compact subsets. This follows directly by deleting or restoring that suffix in sufficiently fine covers and keeping only cylinders meeting the set.

Let $K$ be the compact set of pasts of sequences projecting into $V_0$. By the past version of the continuation count in Section 2, at least $c_\delta e^{hN}$ length-$(N+1)$ terminal cylinders meet $K$. Give one representative in $K$ per such cylinder equal mass and take a weak limit. Any terminal length-$k$ cylinder then has probability at most $C_\delta e^{-hk}$, by counting its possible extensions via (4). Every cylinder cover therefore costs at least $1/C_\delta$, proving $m^-(K)\ge1/C_\delta$. Only countably many points of $V_0$ are outside $M'$ by the reversed [CD, Lemma 3.26]. For any given projected point at most $|\mathcal A| K_1 k$ terminal length-$(k+1)$ cylinders can occur by the closure multiplicity bound [LM, (3.3)], with $K_1$ its constant. Thus pasts contributed by these countably many points have zero measure.

For a past $p$, let $H(p)$ be the diameter of the projections of all its two-sided extensions in $\Sigma$. This is upper semicontinuous by compactness. When $p$ comes from $z\in M'$, the projections are contained in the closure of the local unstable leaf of $z$ and contain its interior [CD, (3.21)–(3.22), Remark 3.17]. Indeed the fixed past gives membership in every closed past cell, and nonsingular points are dense in the leaf interior. Consequently $H(p)$ is at most the leaf length and vanishes precisely for a trivial leaf.

The Borel set $B_0$ of pasts with $H=0$ and unique projection in $M'$ has zero $m^-$-measure. The singleton projection on $\{H=0\}$ is continuous in the relative topology. For each $j\ge1$, deleting the last $j$ symbols is injective on $B_0$. In fact the point at time $-j$ also has a trivial unstable leaf. If it had a nontrivial arc, even on one side, a small part at that point would follow its next $j$ nonsingular steps in the prescribed open atoms and give a nontrivial arc at time zero. Thus the shorter past determines the earlier point, and its nonsingular orbit determines the deleted string. Here a code projecting to a point in $M'$ is its unique itinerary by continuity of every finite itinerary there. On any compact subset of $B_0$ the images of its different terminal $j$-cylinder pieces are disjoint. The scaling rule thus bounds its mass by $A e^{-hj}$. Let $j$ grow and use inner regularity. This proves the assertion.

Since $m^-$ is finite, choose $\ell_0$ so that $m^-\{0<H<\ell_0\}<1/(2C_\delta)$. Removing the null sets described above leaves at least $1/(2C_\delta)$ mass in $K$ with $H\ge\ell_0$ and nonsingular realizations in $V_0$. The upper cylinder bound and the common symbol at zero give the asserted supply of pasts.

**The cylinder estimate.** Fix $\rho>0$ and $0<\beta<\lambda$. Consider an orbit $x_j=T^j x$ realizing a word $w$ on $[0,L-1]$, $x\in M'$. Suppose it has a stable subarc through $x$ of length at least $\delta$ in its leaf interior and open atom, and

$$
d(x_j,S)\ge \rho\max(e^{-\beta j},e^{-\beta(L-1-j)})
\qquad (0\le j<L).
\tag{13}
$$

We may shorten $\delta$ depending on $\rho$. We claim that

$$
\mu([w])\ge c_{\rho,\delta,\beta} e^{-hL}.
\tag{14}
$$

Use a subarc $V_0$ of length $\delta$ as above. At all its nonsingular points $y$, the common forward symbols give the word $w$. The forward image of the connecting arc stays in a single stable leaf, so applying backward expansion there gives $d(T^j y,x_j)\le C\delta e^{-\lambda j}$. Take $C\delta<\rho/2$. In particular $d(T^j y,S)\ge(\rho/2)e^{-\beta(L-1-j)}$.

For each past word supplied above choose its witness $y$. Take a one-sided unstable segment starting at $y$ of length $\ell_0/4$ within its leaf, shortening $\ell_0$ if necessary. All its points have the specified past through time zero. Keep the maximal connected part from $y$ that follows the open atoms of $w$. Its image at time $L-1$ has length bounded below independently of $L$ and of the past length $s$. If the segment survives in full this follows by uniform expansion. Otherwise at its first excluded endpoint there is a least index $j<L$ where the prescribed open itinerary fails. The first $j$ steps are continuous up to that endpoint, whose image at $j$ lies on the atom boundary in $S$. The image length at $j$ is at least $(\rho/2)e^{-\beta(L-1-j)}$. The surviving arc expands from there by at least $C^{-1}e^{\lambda(L-1-j)}$. These length arguments also follow by exhaustion with compact subarcs if endpoints are excluded. The resulting lower bound is uniform since $\beta<\lambda$.

Inside the image choose an unstable subarc of fixed positive length. The continuation count [CD, (4.1)] gives at least $c_2 e^{ht}$ future words of length $t$ for each such past. All of them extend the entire concatenation since the intervening branch was uncut. Indeed any realized finite itinerary through open atoms persists on a neighborhood, which contains nonsingular points. Take $c_2\le1$ also for the empty continuation. Thus at least $c_1c_2 e^{h(s+t)}$ different words of length $s+L+t$ contain $w$ at the prescribed position, uniformly for all $s,t\ge0$. By (4) the fraction among uniform words is at least $(c_1c_2/A)e^{-hL}$. For fixed $w$, average over positions and let the total length tend to infinity using (5) and uniqueness as in Section 2. This proves (14).

## 8. A matching lower bound from physical observables

Fix $0<a\le1$ and take $\nu=\nu_a$ from [BD]. Abbreviate entropy by $h_\nu=h_\nu(T)$ and $\chi=\int\log J^uT\,d\nu$, so $P(a)=h_\nu-a\chi$. We have $h_\nu=P(a)+a\chi\ge a\lambda>0$. The exponent $\chi$ is positive and finite. The comparison below uses the adaptation of $\nu$, and requires no such assertion for $\mu_0$.

Choose a fixed real Lipschitz $g$ centered for $\mu_0$, and open sets $O_0,O$ with $\overline{O_0}\subset O$, $\nu(O_0)=p_0>0$, such that $g\ge c_0>0$ on $O$. Such choices follow by taking a nonconstant Lipschitz function and using full support of both measures. Fix $\theta>0$, and $0<\epsilon<h_\nu$. Let $m_n=\lceil\theta n\rceil$ and $L=n+2m_n+1$. Select words on $[-m_n,n+m_n]$ by requiring a regular representative $z$ with these properties.

- $T^n z\in O_0$. For the buffered word, (13) holds with indices based at $T^{-m_n}z$, and a stable subarc through this starting point as in Section 7 has length at least $\delta$.
- The word has probability at most $e^{-(h_\nu-\epsilon)L}$ under $c_*\nu$.
- For all $0\le i\le n$,

$$
d(T^i z,S)\ge e^{-\zeta n},\qquad
\|DT^i_z\|\le e^{(\chi+\epsilon)n},
\tag{15}
$$

where $\zeta>0$ is fixed sufficiently small below.

For suitable fixed parameters and all large $n$, the points satisfying these requirements occupy $\nu$-measure at least $p_0/2$. Fix $\beta=\lambda/2$. By adaptation, for either sign the infimum over $j\ge0$ of $e^{\beta j}d(T^{\pm j}x,S)$ is positive almost surely. Indeed the probabilities of $-\log d(T^{\pm j}x,S)>\beta j$ are summable by integrability and invariance, so use Borel–Cantelli and nonsingularity. Choose $\rho$ small enough that each direction fails the bound with probability less than $p_0/16$, and apply invariance at the two buffered endpoints. This gives (13) outside a set of measure at most $p_0/8$. By regularity choose $\delta$ small enough for Section 7 with failure of the starting arc condition of measure less than $p_0/8$. The probability condition follows in measure from Shannon–McMillan–Breiman and stationarity, which allows moving the starting index. For the first part of (15), adaptation gives $s\,\nu\{-\log d(\cdot,S)>s\}\to0$ by integrability. Use the union bound over $n+1$ times. For the second part use (8) and the ergodic theorem for $\log J^uT$. Almost surely all sufficiently long prefixes obey the growth bound with $\epsilon/2$ in place of $\epsilon$ and exponent proportional to prefix length, and the finitely many shorter prefixes are absorbed for large $n$.

There are therefore at least $(p_0/2)e^{(h_\nu-\epsilon)L}$ selected words. Let $K_n\subset M'$ be the union of their nonsingular realizations at time zero. By disjointness and (14),

$$
\mu_0(K_n)\ge c e^{-(h-h_\nu+\epsilon)L}.
\tag{16}
$$

We next thicken $K_n$ in the ordinary metric. This is necessary because symbolic indicators need not be Hölder observables on $M$.

**Perturbation estimate.** Put $q_n=e^{-\zeta n}$, with $4\zeta<\min(\lambda\theta,\epsilon)$, and $r_n=e^{-(\chi+2\epsilon)n}$. Every $y\in K_n$ has a selected representative $z$ for which

$$
d(T^i y,T^i z)\le C e^{-\lambda m_n}\quad (0\le i\le n)
\tag{17}
$$

by the buffer and Section 2. We claim that every point within $r_n$ of $y$ has its first $n$ steps on the same smooth branches and ends in $O$ for large $n$.

Here are details of the uniform derivative control used in the claim. Write $z_i=T^i z$. The ball of radius $q_n^3$ around $z_i$ for $i<n$ lies in its open atom by (15). At $z_{i+1}$ we have $u'\ge c q_n$ by distance to the grazing boundary. Along a short line segment in that ball starting at $z_i$, as long as the terminal cosine is at least half its initial value, (7) gives derivative norm $\le C/q_n$. Therefore the image moves by at most $Cq_n^2$. A first crossing of half the cosine is impossible since cosine is Lipschitz. The flight length likewise changes by $O(q_n^2)$ by the fixed-lift formula. Curvature is Lipschitz by $C^3$ regularity. All absolute matrix entries at any point of the ball are thus bounded above by $1+Cq_n$ times the corresponding absolute entries at $z_i$, by the positive lower bounds on the numerator and the relative cosine estimate.

As long as the iterated segment from $y$ to the perturbed point stays in these balls up to time $i-1$, the derivative of $T^i$ along the initial segment has norm at most

$$
(1+Cq_n)^i\|DT^i_z\|\le 2e^{(\chi+\epsilon)n}.
$$

This uses entrywise comparison of products of positive matrices in (7), so no product of separate operator-norm losses occurs. The image segment has length at most $2 e^{-\epsilon n}$. This and (17) sum to less than $q_n^3$ for large $n$, proving the induction including the initial step. Local shortest segments are used within an annulus. The positive distance from $\overline{O_0}$ to the complement of $O$ proves the claim.

Now let $f_n(y)=(1-d(y,K_n)/r_n)_+$. It is bounded by one, equals one on $K_n$, and has Hölder norm at most $1+r_n^{-a}$ by the bound $\min(1,d/r_n)\le (d/r_n)^a$ on differences. Its positive set maps into $O$ at time $n$. Since $g$ is centered under $\mu_0$,

$$
R_n(a)\ \ge\
\frac{\int f_n(g\circ T^n)\,d\mu_0}{(1+r_n^{-a})\|g\|_{C^a}}
\ \ge\ c' r_n^a e^{-(h-h_\nu+\epsilon)L}.
$$

Thus $\limsup_n -n^{-1}\log R_n(a)$ is at most
$a(\chi+2\epsilon)+(1+2\theta)(h-h_\nu+\epsilon)$.
Let $\epsilon,\theta\downarrow0$. This gives $h-P(a)$ and completes (1). Since $D(a)\to0$, (2) follows.

## 9. The slope

For small $a>0$, lift $\nu_a$ to $\Sigma$. Its entropy tends to $h$, so the lifts converge weakly to $\mu$ by uniqueness and upper semicontinuity of entropy on the finite-alphabet shift (entropy is the infimum of normalized continuous block entropies). The truncations in Section 4 give

$$
\liminf_{a\downarrow0}\frac{D(a)}a
\ \ge\ \liminf_{a\downarrow0}\int\psi\,d(c_*\nu_a)
\ \ge\ \int\psi\,d\mu .
$$

If the last integral is finite, testing the variational principle with $\mu_0$ gives the opposite bound on the limsup. If it is infinite the displayed inequality suffices. This proves (3). By (7), finiteness of the slope is equivalent to integrability of $-\log\cos\varphi$ under the MME. This does not establish logarithmic integrability of distance to the entire singular set. The same lift argument gives $\nu_a\to\mu_0$ weakly on $M$ by continuity of $\pi$.

## Appendix. A second proof of the lower bound at small regularity

Here is an independent way to replace Section 7 for $h_\nu>h/2$, in particular throughout a neighborhood of $a=0$. It uses the strong forbidden-word count in (4), with no one-sided outer measures or growth of segments across the word.

For $w\in\mathcal L_L$, let $E_{s,t}(w)$ count the strings $p w q\in\mathcal L_{s+L+t}$ with $|p|=s$, $|q|=t$. Suppose the word comes from an orbit with a stable subarc of length $\delta$ at its first point and an unstable subarc of length $\delta$ at its last point, each inside its local leaf interior and its open atom. Section 2 provides at least $c_\delta e^{hs}$ choices of $p$ with $pw$ allowed and at least $c_\delta e^{ht}$ choices of $q$ with $wq$ allowed. This uses the common future at the first point and the common past at the last point. Decrease $c_\delta$ to at most one for empty words.

If $pwq$ is forbidden despite both tests, a minimal forbidden subword must use letters on **both** sides of $w$. With $i,j\ge1$ letters taken from the two sides, it has the form $v w z$ with $|v|=i$ and $|z|=j$. For each such obstruction the unused ends can be filled in at most $A^2 e^{h(s+t-i-j)}$ ways. Define

$$
B(w)= A^2\sum_{i,j\ge1}e^{-h(i+j)}
\#\{v w z\in\mathcal F_{L+i+j}: |v|=i,\ |z|=j\}.
$$

Then $E_{s,t}(w)\ge e^{h(s+t)}(c_\delta^2-B(w))$ for every $s,t\ge0$. The sharper count in (4) gives

$$
\sum_{w\in\mathcal L_L} B(w)
\le A^3\sum_{i,j\ge1}(L+i+j)e^{h(L-i-j)/2}
\le C (L+1)e^{hL/2}.
\tag{A1}
$$

Thus apart from at most $C_\delta (L+1)e^{hL/2}$ exceptional words, every word satisfying the two endpoint conditions obeys

$$
\mu([w])\ge c'_\delta e^{-hL}.
\tag{A2}
$$

Indeed outside the exception $B(w)\le c_\delta^2/2$. Among uniform words of length $N\ge L$, the fraction seeing $w$ at any specified internal position $s$ is $E_{s,N-L-s}(w)/|\mathcal L_N|\ge c_\delta^2e^{-hL}/(2A)$. For fixed $w$ average over positions and let $N\to\infty$ using Section 2. This step avoids assuming convergence of unaveraged central word distributions.

To use this argument in Section 8 choose $\epsilon<h_\nu-h/2$. Replace (13) and the starting arc condition by the two endpoint arc conditions here, which hold with arbitrarily high probability for small $\delta$ by regularity and invariance. From the selected words discard the exceptional list in (A1)–(A2). At least $(p_0/4)e^{(h_\nu-\epsilon)L}$ remain for large $n$ as $h_\nu-\epsilon>h/2$. Now (A2) yields (16) and the same perturbation estimate applies. This independently recovers the upper bound on the limsup needed for (2) near zero.

## References

- [LM] Yuri Lima and Carlos Matheus, [Exponential mixing for the measure of maximal entropy of finite horizon Sinai billiards](https://arxiv.org/pdf/2612.37343v1), arXiv:2612.37343v1. The original exponential mixing assertion, exchange construction and minimal forbidden word estimate.
- [CD] Vaughn Climenhaga and Jason Day, [Every finite horizon Sinai billiard map has a unique measure of maximal entropy](https://arxiv.org/pdf/2604.25881), arXiv:2604.25881. Regular coding, geometry and local word counts.
- [BD] Viviane Baladi and Mark F. Demers, [Thermodynamic formalism for dispersing billiards](https://arxiv.org/pdf/2009.10936), arXiv:2009.10936. Geometric pressure and positive-parameter equilibrium states.
- [DK] Mark F. Demers and Alexey Korepanov, [Rates of mixing for the measure of maximal entropy of dispersing billiard maps](https://arxiv.org/pdf/2204.04684), arXiv:2204.04684. Earlier conditional rate.
