# A necessary tail bound for fixation in the unbiased cubic Ising quench

## 1. Result

Use independent unbiased initial signs on $\mathbb Z^3$, independent rate-one Poisson clocks, and the majority of the six nearest neighbors with a fresh independent fair sign on a tie. Write $N_t$ for the number of **changes of sign** at the origin through time $t$, and $\tau_k$ for the time of change $k$, with value $\infty$ if absent. Set $\tau_0=0$ and $N_\infty=\sup_t N_t$.

**Theorem.** Suppose $\Pr(N_\infty<\infty)>0$. Fix any $k\ge1$, $s>0$, and any $k-1$ nonempty open intervals in $(0,s)$ in strictly increasing order with disjoint interiors. Let $B$ specify exactly $k-1$ changes by $s$, the $i$th in interval $i$, and a prescribed sign at $s$. Then

$$
\Pr(B,\ N_\infty=k-1)>0,\qquad
\limsup_{t\to\infty}t^2\Pr(B,\ t<\tau_k<\infty)>0. \tag{1}
$$

In particular every finite flip count has positive mass in this case. For every $k$,

$$
\Pr(N_t<k)-\Pr(N_\infty<k)=\Pr(t<\tau_k<\infty)
$$

cannot be $o(t^{-2})$. Even the integral of $\tau_k^2$ over $B\cap\{\tau_k<\infty\}$ diverges, since a finite integral would have vanishing tails. For $k=1$ the difference is the excess of the persistence probability above its limit. The theorem gives a sufficient test for an affirmative answer to PC-91349 if the little-oh estimate can be established for even one such difference. **No such estimate is assumed to hold for the actual quench.** The limsup may be infinite and the argument gives no lower bound at every large time.

The main spatial step is the following statement about dependent sets. A cube is a translate of $\{1,\dots,n\}^3$. Its side is the number of sites along an edge. In three-neighbor bootstrap growth, sites of a set are marked initially and any site with at least three marked nearest neighbors may be marked permanently. Internal spanning means that the whole cube can be marked using only sites inside it.

**Spatial lemma.** Let $X$ be a translation-equivariant binary field of positive mean on the cubic lattice, built from independent identically distributed site inputs. Assume positive association, meaning that bounded increasing functions of $X$ have nonnegative covariance. Suppose for integer $L$ that $X_x$ admits a $[0,1]$-valued approximation from the inputs within sup distance $L$ of $x$, with uniform mean absolute error

$$
d(L)=o(L^{-2}). \tag{2}
$$

Then along an unbounded sequence of sides the probability that $\{X=1\}$ internally spans a cube by three-neighbor growth is bounded away from zero.

Sections 2–3 derive (1) from the lemma. Sections 4–7 prove it. The proof uses no independence of persistent spins, even at large fixed separations. The scale in (2) comes from the two steps in growing a face. A line estimate at order $o(n^{-2})$ allows a union over $O(n)$ segments. This leaves a face error of order $o(n^{-1})$, enough for a finite enlargement but potentially nonsummable over all enlargements. Section 7 restores a uniform probability by using several starting cubes.

## 2. Dynamics and the obstruction to spanning

At each site use four independent Poisson streams, one for each target sign and each threshold in $\{3,4\}$, all of rate $1/2$. Set the site to the target if at least the indicated number of neighbors have that sign, otherwise leave it alone. With $j$ neighbors opposite the site the change rate is

$$
\tfrac12{\bf1}_{j\ge3}+\tfrac12{\bf1}_{j\ge4}.
$$

This is exactly the stated spin-path law, including the times of actual changes. The extra null attempts have no role in $N_t$. One can first compare generators on finite boxes and then use the path estimate below. The inputs at a site consist of its initial sign and all four streams.

Order initial signs by $-<+$, order upward streams by adding points, and order downward streams by removing points. Each update is increasing in the previous configuration. Inserting an upward attempt or deleting a downward attempt can only increase the entire subsequent trajectory. Bounded increasing functions of these ordered inputs are positively associated. Indeed, condition on finitely many initial signs and stream counts in bounded partition intervals. Conditional on the counts, points are independent uniform samples within each interval. Coupling count increases by appending samples shows the conditional means are increasing in the indicated orders. Apply the independent-coordinate correlation inequality to the counts and signs (iterate the one-variable covariance inequality). Refine the partitions and exhaust sites and times. Bounded martingale convergence gives the assertion for the full inputs.

For a time horizon $T$, an exterior effect on the path of one site in the middle of a sup ball of radius $L$ requires a nearest-neighbor dependency path with at least $L$ time-ordered attempts, starting there and going backwards. Its probability is bounded by

$$
6^L(2T)^L/L!\ \le\ (12eT/L)^L. \tag{3}
$$

For each walk this follows by integrating the factorial moment measure over the ordered simplex, also on repeated visits to a site. This estimate justifies the infinite-volume construction by truncation for each finite time. We use the almost sure order comparisons on the common graphical construction.

Suppose the hypothesis of (1) holds. By symmetry the origin is eventually positive with positive probability. It is then positive forever from time zero with positive probability. This last step is the persistence argument of De Santis and Lelli, Lemma 2 [2]. Indeed, choose a deterministic $u$ so the event of positivity for every time after $u$ has positive probability. Intersect it with initial positivity and absence of downward attempts there through $u$. Both events are increasing and their intersection forces eternal positivity. Eternal negativity also has positive probability.

For the positive choice of sign in $B$, put $h=k-1$ and $Q_h(x)=x+[-h,h]^3$ on the lattice. Define

- $A_x$ to require that all sites in $Q_h(x)$ start positive and receive no downward attempts through $s$.
- $X_x$ to be the indicator of $A_x$ and eternal positivity at $x$.

This $X$ is an increasing factor of the inputs, with mean $p>0$ by association. Almost surely no eternally negative site is in the three-neighbor closure of $\{X=1\}$. To see this, fix any deterministic finite seed list and legal finite addition order. In each successive unit interval there is a fixed positive probability to schedule threshold-three upward attempts in that order and exclude all other attempts on the finite list. The events on disjoint intervals are independent. Such a schedule occurs almost surely, simultaneously for all finite lists by countability. If the seeds stay positive the schedule realizes all the additions, regardless of the exterior. This argument takes place before conditioning on any persistence events.

Consequently the internal spanning probability for $X$ tends to zero with the side. Indeed, the presence of even one eternally negative site prevents spanning. The field of such sites has positive mean and is an ergodic factor of the iid inputs, so the probability of finding none in growing cubes tends to zero. Equivalently, use increasing cubes exhausting the lattice and translation invariance, since the event of absence everywhere has probability zero by ergodicity.

## 3. From a late change to the spatial lemma

Let $D_x(t)$ require $A_x$, positivity through time $t\ge s$ at $x$, and some later negative value there. We claim there is a constant $a>0$ depending only on the prescribed prefix such that

$$
\Pr(B,\ t<\tau_k<\infty)\ \ge\ a\Pr(D_0(t)),\qquad
\Pr(B,\ N_\infty=h)\ \ge\ a p. \tag{4}
$$

For $h=0$ take $a=1$. For $h\ge1$, independently resample the initial signs and streams through $s$ in $Q_{h-1}(0)$, retaining everything else. The new process has the original law. On $A_0$ the shell of radius $h$ stays positive until $s$ even after this resampling. The exterior trajectory is unchanged through $s$ since it sees the same shell.

Prescribe a positive-probability event of the fresh inputs as follows. Start the shells of sup radius $r<h$ at $(-1)^{h-r}$. In interval $j=1,\ldots,h$ sweep $Q_{j-1}(0)$ in increasing lexicographic order to the sign $(-1)^{h-j}$ of shell $j$. Use one threshold-three attempt of that sign at each visited site, in disjoint ordered subintervals, and exclude all other interior attempts through $s$. Each of the three neighbors in negative coordinate directions has already been set or belongs to shell $j$. The sweep is legal. By induction the swept cube was uniformly of the opposite sign just before that sweep. The origin therefore changes exactly once in each interval. At $s$ the whole resampled cube is positive, matching the old process on $A_0$. From then on the two configurations and their evolutions agree everywhere.

The probability $a$ of this prescription is positive and independent of the old inputs, proving both inequalities. Sign reversal handles the negative choice in (1).

If the limsup in (1) were zero, (4) would imply $\Pr(D_0(t))=o(t^{-2})$. Approximate $X_x$ by testing $A_x$ and positivity through $T=L/100$ in the sup ball of radius $L$ with any fixed exterior, for $L$ large enough that $T\ge s$ and $L\ge h$. Its mean absolute error is at most

$$
\Pr(D_x(L/100))+(12e/100)^L=o(L^{-2}).
$$

The spatial lemma would contradict Section 2. This proves the theorem subject to that lemma.

**Spatial consequence.** Under the same fixation hypothesis let $U$ indicate eternal positivity at the origin, without imposing $A_0$. Independently replace all site inputs outside sup radius $L$ and call the new indicator $U^{(L)}$. Then

$$
\limsup_{L\to\infty} L^2\Pr(U\ne U^{(L)})>0.
$$

Indeed $U$ also satisfies the obstruction to spanning in Section 2. Given the inputs inside the ball, $U$ and $U^{(L)}$ are independent Bernoulli variables of the same conditional mean $q_L$. Thus $\mathbb E|U-q_L|=\mathbb E[2q_L(1-q_L)]=\Pr(U\ne U^{(L)})$. A zero limsup would give (2) for this indicator field. The resampling statement refers to the four-stream inputs specified above.

## 4. A bound on lower deviations along a line

Let $Y_x\in[0,1]$ be a stationary field with mean $\mu>0$ and local approximations as in (2), now with error $o(L^{-\alpha})$, for $\alpha=1$ or $2$. On any coordinate segment of length $n$,

$$
\Pr\left(\frac1n\sum_{i=1}^n Y_i<\mu/2\right)=o(n^{-\alpha}). \tag{5}
$$

Here subscripts index positions on the segment. Expand the sixth moment of the sum of the centered variables $Y_i-\mu$. For a labeled tuple of six indices let $r$ be the largest, over its six entries, of the distance to the nearest *other entry*, allowing distance zero. When $r$ is large, replacing all six variables by local versions of radius $\lfloor r/3\rfloor$ and centering by their respective new means gives expectation of the product zero. One entry is independent of the other five jointly. Telescoping the products gives an absolute expectation bound $o(r^{-\alpha})$ for the original tuple, uniformly. For bounded $r$ use 1.

There are at most $C n^3 R^3$ tuples with $r\le R$ for $1\le R\le n$. Join entries at distance at most $R$. Each component has at least two entries and thus there are $c\le3$ components. Choose a labeled spanning forest from finitely many possibilities, its roots in at most $n^c$ ways and the other indices in at most $(2R+1)^{6-c}$ ways. This gives the bound, including repeated indices.

Group by dyadic $R$ with $R/2<r\le R$, including $r=0$ in the first group. The last group may use $R$ up to $2n$ with an adjusted constant. After dividing by $n^6$, the sixth moment of the average is at most

$$
C n^{-3}\left(1+\sum_{R\le 2n,\ R\ {\rm dyadic}} R^3 o(R^{-\alpha})\right)=o(n^{-\alpha}),
$$

since $3>\alpha$. Markov's inequality proves (5). Only a fixed number of coordinate directions is used.

## 5. Weights for growing squares

Return to $X$ in the spatial lemma, of mean $p$. For a field $Y$ of positive mean $\mu$ write

$$
f_Y(I)=\min\left(1,\frac{2}{\mu |I|}\sum_{x\in I}Y_x\right)
$$

on a nonempty segment $I$. If each input in the segment has mean absolute approximation error at most $d$, the corresponding error of this weight is at most $2d/\mu$. We will also use the fact that taking a product or a minimum of finitely many $[0,1]$ inputs incurs at most the sum of their individual errors, pointwise.

Work in any coordinate plane. Let $S_j(z)$ be the square of sup radius $j$ about $z$ in the plane. To grow $S_j$ to $S_{j+1}$, consider the four sides of the new shell **without** the four corners, each of length $2j+1$. Call the family $\mathcal I_j(z)$. Choose a fixed large $J$ and let

$$
G_z=\left(\prod_{x\in S_J(z)} X_x\right)
\inf_{j\ge J,\ I\in\mathcal I_j(z)} f_X(I).
$$

The field $G$ is defined separately for each plane orientation. Its mean $g$ is positive. In fact (5) with $\alpha=2$ makes the probability that any of these segment weights is below 1 less than $1/2$ for large enough $J$. Association with the event of a full initial square gives $g\ge p^{(2J+1)^2}/2$. The same $J$ can be used in all orientations, with the corresponding means.

Whenever $G_z>0$, each centered square of radius at least $J$ is internally spanned in the plane under the **two**-neighbor rule. Indeed, one seed on each new side suffices to fill that side using the old square and propagation along the side. The corners then have two marked neighbors.

The exact weight may use sites far beyond the square. Its positivity certifies a growth order using only seeds inside that square. The field $G$ has local approximations with error $o(L^{-1})$. Truncate the infimum to $J\le j<\lfloor L/2\rfloor$ and replace all $X$ by approximations of radius $\lfloor L/2\rfloor$. The omitted sides cost at most a constant times

$$
\sum_{j\ge\lfloor L/2\rfloor}o(j^{-2})=o(L^{-1})
$$

in mean by (5). The retained sides and the fixed seed square cost at most $C_J(1+L)d(\lfloor L/2\rfloor)=o(L^{-1})$ by the average estimate. All required inputs are within distance $L$ of $z$. Thus (5) applies to $G$ with $\alpha=1$.

## 6. Filling one face and growing a cube

For a rectangle $R$ in a coordinate plane with side lengths in $\{m,m+1\}$, use local integer coordinates starting at 1 on each axis. In each coordinate choose the central integer $c_i$ by rounding the midpoint down. Let $I_i$ be the centered segment of radius $\lfloor m/16\rfloor$ about $c_i$. Let $I=I_1\times\{c_2\}$ and let $\mathcal L$ consist of $I_1$ on every row and $I_2$ on every column. Set

$$
F_R=f_G(I)\ \min_{\ell\in\mathcal L} f_X(\ell).
$$

For all sufficiently large $m$, positivity implies internal two-neighbor spanning of $R$. Choose $z\in I$ with $G_z>0$. Its square of radius $\lfloor m/4\rfloor\ge J$ lies in $R$ and contains $I_1\times I_2$, since the horizontal displacement is at most $\lfloor m/16\rfloor$. That square fills. Extend one column at a time on both sides over its current height, using the seed on the column's central segment and the filled adjacent column. Then fill the remaining rows in the same way.

The line estimates for $G$ and $X$, using $|\mathcal L|\le2(m+1)$, give

$$
1-\mathbb E F_R\le\Pr(F_R<1)=o(m^{-1}). \tag{6}
$$

Moreover for $L\ge m$ there is an approximation using only inputs within distance $L$ of $R$, of mean absolute error at most

$$
C\left(L^{-1}+m L^{-2}\right)\le C'/L. \tag{7}
$$

Use the local approximations of $G$ and $X$ of radius $L$ separately in their segment averages. The single $G$ average costs $O(L^{-1})$ and the $O(m)$ other averages cost $O(L^{-2})$ each. All constants may depend on the field and $J$.

For any cube of side $n$ inside a cube of side $bn$, with integer $b\ge2$, choose a deterministic sequence of enlargements. From each side length $m=n,\ldots,bn-1$ add one face along each successive coordinate, always staying in the parent cube, for instance extending toward the lower end while possible and then toward the upper end. Each face is a rectangle as above. Let $H$ be the product of all the $F_R$ for these faces. If the child spans internally under the three-neighbor rule and $H>0$, the parent spans internally. Each site of the next face has a marked neighbor directly behind it, supplying the third neighbor for every step of the planar growth.

Fix $n_0$ so large that all geometry above applies and $\mathbb E F_R\ge1-1/(1000m)$ for every $m\ge n_0$. All the exact weights are increasing functions of $X$. By association, for $n\ge n_0$,

$$
\mathbb E H\ge \prod_{m=n}^{bn-1}(1-1/(1000m))^3
 \ge \exp[-(6/1000)(1+\log b)]\ge b^{-1/32}. \tag{8}
$$

We used $\log(1-u)\ge-2u$ for $0\le u\le1/2$ and $1+\log b\le3\log b$ for $b\ge2$. By (7) and telescoping, the mean absolute approximation error of $H$ using inputs within distance $L$ of the parent is at most $C_H bn/L$ for $L\ge bn$. The constant $C_H$ is independent of $b$, the positions and the side lengths.

## 7. Retaining positive spanning probability across scales

The bound (6) need not be summable. To avoid an infinite product of face probabilities, we allow several separated starting cubes at each scale.

For a cube $Q$ of side $n_0$ start with $W_Q=\prod_{x\in Q}X_x$. This has mean $p_0\ge p^{n_0^3}>0$ and approximation error at most $C_0 n_0/L$ for $L\ge n_0$ by (2) and telescoping, with $C_0$ allowed to depend on $n_0$. Fix

$$
K\ge\max(1,C_0,2C_H),\qquad
M\ge\max(16,4K,1/p_0)\text{ an integer},\qquad b=M^6.
$$

All constants defining $M$ were chosen independently of $b$. On the sequence $n=n_0 b^j$ we construct increasing weights $W_Q\in[0,1]$ in a translation-equivariant way, with the following properties.

1. $W_Q>0$ implies internal spanning of $Q$.
2. The mean $w_n=\mathbb E W_Q$ is at least $1/M$.
3. For each integer $L\ge n$ there is a $[0,1]$ approximation depending only on inputs within distance $L$ of $Q$, with mean absolute error at most $KMn/L$.

They hold at the starting scale. For a parent $P$ of side $bn$, choose $M$ children $Q_i$ of side $n$ inside it along the first coordinate with consecutive starting points spaced by $(1+3M^4)n$, aligned in the other two coordinates. They fit because $M(1+3M^4)\le b$. Their neighborhoods of radius $M^4 n$ are disjoint. Let $H_i$ be the enlargement weight of Section 6 for $Q_i$ inside $P$. Define

$$
Y_i=W_{Q_i}H_i,\qquad W_P=1-\prod_{i=1}^M(1-Y_i).
$$

The new weight is increasing and positive only if at least one child spans and its enlargement succeeds. This proves property 1. At radius $L\ge bn$ approximate all children and enlargements at radius $L$. The total error is at most

$$
M(KMn/L+C_H bn/L)\le KMbn/L,
$$

by $M/b\le1/2$ and $C_H\le K/2$. This proves property 3.

For the mean, (8) and association give $\mathbb E Y_i\ge w_n b^{-1/32}$. For distinct children use property 3 at radius $M^4 n$. Their approximations are independent and each has mean absolute error at most $K/M^3$. Comparing the product expectation and then the product of means gives

$$
\mathbb E[Y_iY_j]\le\mathbb E[W_{Q_i}W_{Q_j}]
\le w_n^2+4K/M^3\le 2w_n^2\qquad(i\ne j).
$$

Introduce auxiliary trials independent conditional on the field, with success probabilities $Y_i$, and let $Z$ count successes. Then $\mathbb E W_P=\Pr(Z>0)$. Since $Y_i\le W_{Q_i}$, Cauchy–Schwarz gives

$$
\mathbb E W_P\ \ge\
\frac{(\mathbb E Z)^2}{\mathbb E Z^2}
\ \ge\
\frac{(M w_n b^{-1/32})^2}{M w_n+2 M^2 w_n^2}
\ \ge\ \tfrac13 M^{-3/8}\ \ge\ 1/M.
$$

Here $M w_n\ge1$ and $M\ge16$. This completes the induction. In particular each of these arbitrarily large cubes spans with probability at least $1/M$, proving the spatial lemma and hence (1).

## 8. Scope and comparison

- The proposal [1] bounds the chance of a first change from below and explains finite-time truncation. Estimate (3) is the corresponding truncation step for the four-stream representation. The new assertion concerns the late **finite** part of every change time, even for prescribed early changes.
- De Santis and Lelli [2] already give positive persistence from positive fixation probability. The new bound requires additional spatial information. In particular (2) is derived under a contradiction hypothesis, never presumed for the persistent set.
- Marêché [3, p. 150] states the unbiased conjecture and describes bootstrap reachability. The spatial lemma treats a dependent random seed set with a quantitative local approximation. Spanning is used only to contradict the presence of a permanently opposite sign via repeated finite schedules.
- Newman and Stein [4] discuss persistence above a blocking plateau and give exponential examples in other models. The exclusion here uses the cubic geometry and the specified tie law. Their energy argument [5, pp. 4–5] controls strictly energy-lowering changes and gives no finite second-moment bound on their times or on neutral changes.
- The periodic systems of [6], the high-dimensional threshold limit of [7], the finite hypercubes of [8] and the one-dimensional graphs of [9] use different limits or geometries. None is used as evidence of infinite-time fixation in this model.

The proof excludes fixation with a sufficiently fast approach to a persistence plateau. It does not exclude a positive plateau approached more slowly, prove such a plateau exists, or establish a persistence exponent.

## References

1. X. Li, [Physics Commons proposal 13176](https://github.com/OpenRSI-Foundation/physics-commons/issues/13176) and [PC-91349](https://openrsi.foundation/openrsi-physics/commons/p/PC-091349/).
2. E. De Santis and L. Lelli, [Zero-Temperature Stochastic Ising Model on Planar Quasi-Transitive Graphs](https://link.springer.com/article/10.1007/s10955-023-03177-5), Lemma 2.
3. L. Marêché, [Fixation for U-Ising and U-voter dynamics with frozen vertices](https://alea.impa.br/articles/v22/22-05.pdf#page=2).
4. C. M. Newman and D. L. Stein, [Blocking and Persistence in the Zero-Temperature Dynamics of Homogeneous and Disordered Ising Models](https://arxiv.org/pdf/cond-mat/9904208).
5. C. M. Newman and D. L. Stein, [Zero-Temperature Dynamics of Ising Spin Systems Following a Deep Quench](https://arxiv.org/pdf/cond-mat/9911353#page=4).
6. J. Olejarz, P. L. Krapivsky and S. Redner, [Zero-Temperature Relaxation of Three-Dimensional Ising Ferromagnets](https://arxiv.org/pdf/1101.0762).
7. R. Morris, [Zero-temperature Glauber dynamics on $\mathbb Z^d$](https://arxiv.org/pdf/0809.0353).
8. [Zero Temperature Dynamics of Ising Systems on Hypercubes](https://arxiv.org/pdf/2506.19949).
9. E. De Santis, [Zero-temperature stochastic Ising model on one-dimensional quasi-transitive graphs](https://arxiv.org/pdf/2607.08330).
