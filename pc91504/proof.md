# An entropy bound for the square-lattice rotor shape

## 1. Result and scope

Use the independent uniform initial labels, clockwise update before moving, and circuit normalization of [PC-91504](https://openrsi.foundation/openrsi-physics/commons/p/PC-091504/). Thus $A_k$ is the range through the $4k$-th positive return to zero. Write $B$ for its deterministic limit after division by $k$, $\mu$ for the gauge of $B$, and $h_B$ for its support function.

**Theorem.** The centered inradius of $B$ is strictly greater than $47/25=1.88$. At any regular boundary point with unit outer normal $\nu$,

$$
h_B(\nu)\ \ge\ \frac{1}{\max_{z\in K}|\nu\cdot z|},
$$

where $K$ is the following compact set. Use natural logarithms, with $0\log 0=0$, and put

$$
\begin{aligned}
f(t)&=(1/2+\sqrt t)\log(1+2\sqrt t)
       +(1/2-\sqrt t)\log(1-2\sqrt t),\\
F(z)&=f(z_1^2)+f(z_2^2)+2(1/4-z_1^2)(1/4-z_2^2),\\
c&=947/1000,\qquad
K=\{z\in[-1/2,1/2]^2:F(z)\le c\log 2\}.
\end{aligned}
$$

In particular $h_B(\nu)>500/247$ for a coordinate normal at a regular point. The inradius assertion needs no regularity of $B$.

A second conclusion concerns the frozen last exits. In each fixed rational rectangle of positive area whose closure avoids zero, dilated by $n$, their empirical mean in the coordinates $w$ below has distance tending to zero from $K$, almost surely. More generally, a prescribed family of last-exit patterns on such a box with fewer than $2^{1.053N}$ members, for each box of $N$ sites, occurs only finitely often almost surely. The families here must be fixed independently of the initial field. We prove this counting statement with slack.

### Inputs and advance

[Bou-Rabee and Peres, arXiv:2608.23545v1](https://arxiv.org/html/2608.23545v1), Theorem 1.1, Lemma 2.1, Propositions 2.4, 2.6 and 3.1–3.3, give recurrence, the complete-circuit properties and passage convergence used here. We rely on those results. Their Problem 3 asks about roundness.

[Feng-Yuan Kuang, PCR-16090](https://openrsi.foundation/openrsi-physics/commons/r/PCR-16090/), [fixed manuscript and supplements](https://github.com/fykuang02/open-problem/tree/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91504), introduced the frozen-field flux argument and a signed cut argument for initial forests. We adapt the cut argument in Section 3 and give the flux argument with attribution in Section 7. That work proves

$$
|\nabla\mu|^2\le (1/2-\delta)\|\nabla\mu\|_1,\qquad
\delta=4^{-202^2}/202^2.
$$

The inequality permits, for example, a diamond with gauge $(1/2-\delta)\|x\|_1$ and inradius $1/[\sqrt 2(1/2-\delta)]$. It also permits disks of radius $1/(1/2-\delta)$ or larger. It cannot give the new inradius or determine roundness.

The new step is to bound the number of **typical arbitrary initial fields** compatible with one last-exit pattern. A matching of marked edges meets all initial cycles. Selected discovery times give a uniqueness argument, with no extra time to record at a two-cycle adjacent to an earlier one. We bound these data by less than $0.947$ bits per site. A second counting bound uses forbidden mutual last exits under an exponential change of measure. Their combination bounds both coordinates of the mean jointly.

The related [PC-91353](https://openrsi.foundation/openrsi-physics/commons/p/PC-091353/) and [PCR-16095 materials](https://github.com/fykuang02/open-problem/tree/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91353) concern recurrence and first returns under bias. We use no monotonicity or biased-law estimate.

## 2. Finite boxes and clocks

Fix one rectangle as above and let $Q=Q_n$ be its dilate intersected with the lattice, $N=|Q|=\Theta(n^2)$. Take a deterministic integer $k=O(n)$ larger than the maximum graph distance from zero to $Q$ and its one-site outer shell. By Lemma 2.1, each directed edge is used at most once per circuit and every site already visited makes all four departures in the next circuit. Consequently the first discovery circuit $\tau(v)$, with $\tau(0)=0$, is at most graph distance from zero and is 1-Lipschitz for graph distance. Each nonzero site makes one to four departures on discovery. Its endpoint label $b_v$ then remains fixed at all subsequent circuit endpoints. Write $a_v$ for the initial label, ordered $N,E,S,W$ cyclically as $0,1,2,3$.

Let $C_v(j)$ count departures in direction $j$ through circuit $k$. At $v\in Q$ the total is

$$
m_v=4(k-\tau(v))+q_v,\qquad 1\le q_v\le4,\qquad q_v\equiv b_v-a_v\pmod4.
$$

Thus $a_v,b_v,\tau(v)$ fix the row of counts. Equivalently, the row counts the last $m_v$ terms of the cyclic list ending at $b_v$. The counts balance at each site since the walk is closed. The arrows $b$ have no directed cycle contained in $Q$. Along an arrow into another nonorigin site the time of the last departure strictly increases.

Record the incoming counts from the exterior along all boundary edges of $Q$. This costs $O(n\log n)=o(N)$ bits because each count is at most $k$. We condition the following *count* on a specified array $b$ in $Q$ and include all possible boundary records. We make no assumption about the conditional distribution of initial labels.

## 3. Marking cycles and recovering the input

Mark every directed two-cycle of $a$ contained in $Q$ by its undirected edge, called a pair. On each longer directed cycle contained in $Q$ mark one eastward step, say the first in lexicographic order of its tail. There is such a step since a simple lattice cycle of length at least four cannot be confined to a column. This mark is called a long mark. It fixes the initial arrow at its left endpoint. Distinct cycles are vertex disjoint, so all the marks together form a matching. We allow **all** internal edges for pairs, including edges used by $b$.

### Signed cut and propagation

Compare two realizations with the same $b$, incoming boundary data and marks. Set $D_v(j)=C^1_v(j)-C^2_v(j)$ and $d_v=m^1_v-m^2_v$. For $d_v>0$ all four differences are nonnegative, and the entry for $a^2_v$ is positive. Indeed, going backwards in the stack from $b_v$, the first additional term beyond the second row is $a^2_v$. Negative differences have the reversed property with $a^1_v$. All entries vanish if $d_v=0$.

Summing balance over $P=\{v\in Q:d_v>0\}$, outgoing differences across its cut are nonnegative and incoming differences nonpositive, including zero from the recorded exterior. Both sums must vanish. Every positive entry from $P$ therefore leads into $P$. The same holds for negative entries and the negative set. In particular, if $a^1_v=a^2_v$ and $d_v\ne0$, all four entries are the same nonzero integer. All neighbors must have the same strict sign of $d$ as $v$ or there is a contradiction at the boundary.

It follows that when the time of one endpoint of a pair agrees between the two realizations, the other must agree too. Both initial labels are fixed, and a nonzero difference at either endpoint propagates to the other. Agreement also propagates to an adjacent pair by the same argument. **Agreement here compares two realizations at the same vertex.** The times at opposite ends of one pair can differ within a realization.

### Recording times

Use the bottom left site of $Q$ as the corner of a grid of spacing 256 along both axes. Record $\tau$ at the grid sites in $Q$. Store the first time absolutely and differences on a fixed grid spanning tree for the rest. Each difference has at most 513 choices. We allow 1025 to simplify the estimates. Each site is within distance 512 of a grid site.

Order the pairs by increasing midpoint in $(y,x)$ lexicographic order. Define the distance between edges to be the minimum graph distance between endpoints. For a pair let $D$ be the distance to the nearest earlier pair, or infinity when there is none. Break all distance ties deterministically.

* If $D=1$, record nothing.
* For $2\le D\le6$, choose endpoints realizing $D$, one on each of the two pairs. Record the time at the current endpoint minus the time at the earlier endpoint, with $2D+1$ choices.
* Otherwise record the difference from a nearest grid site for a specified endpoint, with at most 1025 choices.

For matching records, induction in this order forces both endpoint times to agree in the two realizations. In the first case use propagation from the already determined pair. In the other cases the recorded difference determines agreement at one endpoint, and propagation covers the other. This uniqueness argument needs no algorithm for reconstructing one endpoint from its partner.

After all pairs, record the time at each long mark's **left endpoint** relative to a nearest pair endpoint if within distance six, or to the grid otherwise. Allow nine choices at distances zero through four, eleven at five, thirteen at six, and 1025 otherwise. These times also agree across the realizations. Every marked cycle of the second initial field has a vertex with $d=0$. A nonempty $P$ would be closed under $a^2$ and would contain an entire directed cycle, which is impossible. Apply the symmetric argument to the negative set using $a^1$. Hence all $m_v$ agree and so do all $a_v$.

This is an injection for fixed $b$ into the boundary, mark and time records. It is sufficient that each input admitting such a realization has some record. The walk outside $Q$ need not be specified.

## 4. Frequencies of marks and gaps

For bounded local functions of the initial field, the box averages converge almost surely to their expectations. One can split the sites into finitely many residue classes with disjoint neighborhoods and apply the variance bound and Borel–Cantelli, since $\sum_n N^{-1}<\infty$. The $O(n)$ sites at bounded distance from the boundary do not affect any frequency. All the estimates below involve only finitely many local tests. They also hold simultaneously on the countable collection of rectangles.

The pair density per vertex tends to $a=1/8$, from two possible edges per site and probability $1/16$ each. The upper limiting density of long marks is less than $d=0.0092$. Here are details of that estimate. A directed cycle of length $j$ is counted at each of its $j$ roots. A prescribed rooted simple cycle has probability $4^{-j}$. For lengths $4,6,8,10,12$, the rooted counts are $8,24,112,560,2976$. These small integers can be obtained by extending a path from zero by each of the four steps, counting a return and stopping that branch, rejecting any other repetition, and pruning when depth plus distance home exceeds 12.

For even $14\le j\le24$ use instead the number $L_j$ of non-backtracking closed walks based at zero. Compute these by starting with one empty path and updating the counts at each position and last direction by every step except the reverse. For $j=4,6,8,10,12$ let $L_j$ denote the exact counts above. A site on a cycle of length at least 26 must give 26 steps with distinct departure sites and no immediate reversal. Reveal one arrow at a time, stopping with failure if a departure site repeats. Conditional on reaching a fresh site after the first departure, the probability of avoiding immediate reversal is $3/4$. The probability of surviving all these tests is at most $(3/4)^{25}$. Thus the long-mark density has upper limit at most

$$
\sum_{j=4,6,\ldots,24}\frac{L_j}{j4^j}+\frac{(3/4)^{25}}{26}<0.009164.
$$

### A local avoidance estimate

For independent arrows, let $M_e$ be the event of a mutual pair across edge $e$. For any finite edge set,

$$
\Pr(\text{no } M_e)\le\prod_e(1-\Pr(M_e)).
$$

Indeed $M_e$ precludes all earlier incident events and is independent of the whole family of earlier nonincident events. Its intersection with avoidance of all earlier events has probability at least $\Pr(M_e)$ times the probability of the earlier avoidance. Iteration proves the estimate, also for nonuniform product laws.

Conditional on a given pair, the edges at distances 1 through $r$ from it use neither endpoint. Exactly $k_r=2r(r+3)$ of these are earlier. To count, the sites within distance $r$ of a horizontal unit edge occupy rows of lengths $2(r-|y|)+2$ for $|y|\le r$. Their number is $2(r+1)^2$ and the edge boundary has size $8r+6$. The number of incident undirected edges is twice the site count plus half the boundary. Subtract seven edges at distance zero and halve by the half-turn about the midpoint. The vertical case follows by rotation for the total and the same half-turn for the split. Consequently the frequency per site of pairs having $D>r$ has upper limit at most $a p_r$, where for $2\le r\le6$

$$
p_r=(15/16)^{k_r}.
$$

For $r=1$ use $p_1=2339/4096$. The eight earlier candidate edges admit the following counts of matchings of size $j$. These counts include the empty matching.

| Pair direction | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Vertical | 1 | 8 | 19 | 13 | 0 |
| Horizontal | 1 | 8 | 19 | 15 | 3 |

To reproduce the table, take the edge from zero to $(0,1)$ or $(1,0)$, list the edges at distance one with smaller midpoint in the stated order and retain subsets with $2j$ distinct endpoints. Inclusion-exclusion evaluates each row at $-1/16$ since only matchings can occur simultaneously. The larger value is $p_1$.

For long marks we need no conditional distribution. There is at most one long mark per left endpoint. The density of left endpoints at distance greater than $r$ from every pair endpoint is bounded by the frequency of **all sites** with this property. A graph ball of radius $r$ has $1+2r(r+1)$ sites and edge boundary $8r+4$, hence $4(r+1)^2$ incident edges. The avoidance bound gives upper limiting density at most

$$
l_r=(15/16)^{4(r+1)^2},\qquad r=4,5,6.
$$

## 5. Cost of the records

Use base-two logs in this section. For fixed small $\epsilon>0$ call inputs typical if the upper bounds of Section 4 for the mark and gap counts hold with additive slack $\epsilon N$ each. Almost surely the initial restrictions are eventually typical. Bounds on long marks refer to the specified selection rule. The following expressions are limiting upper costs per vertex as the slack goes to zero.

Give each pair weight $u=a/[2(1-2a-2d)]$ and each long mark weight $v=d/(1-2a-2d)$. Both lie in $(0,1)$. To bound the total weight of marked matchings, impose disjointness only at the black sites of the checkerboard. Each has at most four pair choices and two long choices, since the latter are horizontal and can have their left endpoint on either color. Thus the weight sum is at most $(1+4u+2v)^{N/2+O(1)}$. Each typical matching has weight at least $u^{(a+\epsilon)N}v^{(d+\epsilon)N}$. The mark cost is at most

$$
C_M=\tfrac12\log_2(1+4u+2v)-a\log_2 u-d\log_2 v.
$$

Write $R_r=(2r+3)/(2r+1)$ for $2\le r\le5$ and $R_6=1025/13$. For given marks, the time choices multiply. Starting with one choice at $D=1$, the jump to five choices costs $\log_2 5$ for every pair with $D>1$. Later jumps have ratios $R_r$ on $D>r$. With the analogous calculation for the left endpoints, the three time costs are at most

$$
\begin{aligned}
C_P&=a\left(p_1\log_2 5+\sum_{r=2}^6 p_r\log_2 R_r\right),\\
C_L&=d\log_2 9+\sum_{r=4}^6 l_r\log_2 R_r,\\
C_G&=256^{-2}\log_2 1025.
\end{aligned}
$$

In order $M,P,L,G$ these are less than $0.727160$, $0.188757$, $0.029662$, $0.000153$. Their sum is below $0.946$. The boundary and first grid time cost $o(N)$ bits. All choices of block lengths for the relative times are determined by the marks. This counts possible records directly without any bit rounding per mark.

In particular choose the fixed slack small enough that for all sufficiently large $n$ the number of typical inputs compatible with **any one** $b$ is at most $2^{0.9465N}$. Each initial restriction has probability $4^{-N}$ regardless of the exterior. A predetermined family of at most $2^{1.053N}$ last-exit patterns can thus occur with a typical input with probability at most $2^{-0.0005N}$. Summing and using eventual typicality proves the family assertion.

## 6. Joint constraint on mean last exits

Use Kuang's potential

$$
w(N)=(-1,1)/2,\quad w(E)=(1,1)/2,\quad
w(S)=(1,-1)/2,\quad w(W)=(-1,-1)/2 .
$$

Fix a possible exact mean $z=N^{-1}\sum_{Q}w(b_v)$. Give a test field of independent arrows the law in which the two signs of $w$ are independent and the probability of a positive sign in coordinate $i$ is $1/2+z_i$. This is a counting device only. Under that law each pattern with this mean has the same probability

$$
\exp\{-N[\log 4-f(z_1^2)-f(z_2^2)]\}.
$$

This also holds at deterministic signs by continuity. Opposite arrows on a given edge now occur as a mutual pair with probability $(1/4-z_1^2)(1/4-z_2^2)$ for either edge orientation. There are $2N-O(n)$ internal edges. The avoidance estimate in Section 4 and $1-x\le e^{-x}$ bound the number of admissible last-exit patterns with this exact mean by

$$
\exp\{N[\log 4-F(z)]+O(n)\},
$$

uniformly in $z$. There are at most $(N+1)^2$ possible means. The family with $F(z)>c\log 2$ therefore has size at most $2^{(2-c)N+o(N)}$. Combining directly with the $0.9465$ bound of Section 5 still gives a summable probability on typical inputs. Almost surely every sufficiently large box in this sequence has mean in $K$.

### Explicit consequences

For $0\le t\le1/4$ the power series, extended to the endpoint by continuity, is

$$
f(t)=\sum_{j\ge1}\frac{(4t)^j}{2j(2j-1)}.
$$

For fixed $s=z_1^2+z_2^2$, write $z_i^2=s/2\pm h$. The quadratic term of $f$ adds $(8/3)h^2$ to the sum relative to the equal split, all higher terms add nonnegative amounts by convexity, and the product term subtracts $2h^2$. Hence

$$
F(z)\ge 2 f(s/2)+2(1/4-s/2)^2 .
$$

This lower bound is strictly increasing in $s$, since the linear contribution has slope 2 and the product term slope at least $-1/2$. At $s=(25/47)^2$, even truncating $f$ after four terms gives more than $0.9500\log 2$. Also $F$ increases separately in each squared coordinate by the same slope comparison. At $(247/500,0)$ it exceeds $0.9513\log 2$. Thus by compactness

$$
\max_{z\in K}|z|_2 <25/47,\qquad
\max_{z\in K}\|z\|_\infty <247/500.
$$

[The local verifier](check.py) checks the numerical inequalities with rational intervals. It reduces positive log arguments to $1\le y\le 2$, puts $t=(y-1)/(y+1)$ and sums $2\sum_{i=0}^{15} t^{2i+1}/(2i+1)$ with upper remainder $2t^{33}/[33(1-t^2)]$. Only the printed decimal approximations use floating point.

## 7. From the mean constraint to the shape

We give the transfer argument of [Kuang, Section "The same field across all scales"](https://github.com/fykuang02/open-problem/blob/4e5c12a94f0c829584b138f8b86a0a516e235179/problems/PC-91504/README.md) to specify exactly where the new estimate enters. The change of $w$ at one clockwise update is the step vector. Set $e(v)=w(b_v)-w(a_v)$, using $b_0=a_0$. Choose a subsequence along which $e(\lfloor nx\rfloor)$ converges weak-star locally in $L^\infty$ to a field $E$. Such a subsequence exists by boundedness and separability of the test spaces. On every rectangle considered above the initial potential has vanishing scaled mean by the law of large numbers. Boundary cells have negligible area. By Section 6 the mean of $E$ on each such rectangle belongs to $K$. Differentiation using shrinking rational rectangles and closedness gives $E(x)\in K$ almost everywhere.

The same subsequence works for every circuit multiplier. For a fixed rational $s>0$, telescope $\phi(v/n)$ around the closed walk ending at circuit $\lfloor ns\rfloor$ for a smooth compactly supported test function $\phi$, then divide by $n$. The first-order term is

$$
n^{-2}\sum_{v\in A_{\lfloor ns\rfloor}}e(v)\cdot \nabla\phi(v/n).
$$

The passage convergence in Bou-Rabee and Peres, Proposition 3.2, gives $\tau(v)/n=\mu(v/n)+o(1)$ uniformly on bounded scaled regions. The range indicators converge off the level boundary, a null set, so this term tends to $\int_{\mu<s} E\cdot\nabla\phi$. Each complete turn contributes $\Delta\phi(v/n)/n^3$ to the divided second-order term. The number of such turns differs by at most one from $(\lfloor ns\rfloor-\tau(v))_+$. Extra partial turns have total second-order cost $O(1/n)$. There are $O(n^2)$ relevant sites and $O(n)$ departures per site, so the divided cubic remainder is also $O(1/n)$. Passing to the limit and integrating by parts yields

$$
0=\int_{\mu<s}E\cdot\nabla\phi+\int(s-\mu)_+\Delta\phi
 =\int_{\mu<s}(E+\nabla\mu)\cdot\nabla\phi .
$$

By continuity this holds for all positive $s$. Put $J=E+\nabla\mu$. Taking $s$ above the maximum on the test support and then integrating the identity from zero to that $s$ gives $\operatorname{div}J=\operatorname{div}(\mu J)=0$. Testing the first with $\mu\phi$ by smooth approximation in $W^{1,1}$ and subtracting the second gives $J\cdot\nabla\mu=0$ almost everywhere. Consequently

$$
|\nabla\mu|_2^2=-E\cdot\nabla\mu,\qquad E\in K\quad\text{a.e.}
$$

Thus the Lipschitz constant of $\mu$ is at most $\max_K |z|_2<25/47$, by mollification. Since $\mu(0)=0$, this proves the inradius assertion. At a regular boundary point $x$, the unique supporting normal gives $\nabla\mu(x)=\nu/h_B(\nu)$ by convexity and homogeneity. Approach $x$ by points of the full-measure identity. Their gradients converge to this gradient since all limit points are subgradients at $x$. Compactness of $K$ gives the support bound in Section 1. No claim about the frequency of regular coordinate normals is needed.

## 8. What remains open

The inequalities still permit a disk and a square. For instance take a disk of radius 3 or the square $[-3,3]^2$ and in the continuum identities take $E=-\nabla\mu$. In each case $|E|_2=1/3$ almost everywhere. The positive-coefficient series gives $f(t)\le4t\log 2$ by convexity between the endpoints. Hence $F(E)\le(4/9)\log 2+1/8<c\log 2$. These are examples for the constraints only. Neither is asserted to arise from the random field. In particular this partial result leaves [the support-function test in #14682](https://github.com/OpenRSI-Foundation/physics-commons/issues/14682) unresolved.
