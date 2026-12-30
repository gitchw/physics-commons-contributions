# The Green function in the long-lifetime frog transition

## 1. Result and precedents

Let $G=(V,E)$ be infinite, connected, simple, undirected, locally finite and vertex-transitive. Use the model of [PC-91393][PC]. Each site, including $o$, has independently $\mathrm{Pois}(\lambda)$ frogs. Activate $o$ with no additional frog. Each awakened frog takes an independent rate-one simple random walk for exactly $t$ time units, activating every site it visits. Write $\theta$ for the probability of infinitely many activated sites. Let $\lambda_c(t)$ and $t_c(\lambda)$ be the infima of the respective parameters giving positive survival. Presample a row at each site, with arrows to all destinations of its frogs. The activated set is its forward cluster from $o$. Each finite path can be followed in finite time, and the dynamics have no explosion. Indeed, counting every jump as discovering fresh Poisson offspring dominates the population, with finite expected size on bounded time intervals by the exponential growth bound for this pure birth process (or by stopping at population $k$ and applying Grönwall). This representation also gives monotonicity.

**Theorem.** Suppose $G$ has no polynomial upper bound on ball volume. Let $W$ be the **non-lazy** discrete simple walk kernel and put

$$
g=\sum_{i\ge0}W^i(o,o),\qquad q=1/g.
$$

Then $g<\infty$. For every fixed $0<\alpha<1$,

$$
\lambda_c(t)=\frac{g}{t}+O_{G,\alpha}(t^{-2+\alpha}),\qquad
t_c(\lambda)=\frac{g}{\lambda}+O_{G,\alpha}(\lambda^{-\alpha})
\tag{1}
$$

as $t\to\infty$ and $\lambda\downarrow0$, respectively. Section 3 gives a sufficient lifetime test for **every** positive density. In addition, if $t\to\infty$ and $\lambda t\to a\in[0,\infty)$, with $\lambda>0$, then

$$
\frac{\theta(\lambda,t)}{1-e^{-\lambda}}\ \longrightarrow\ s(aq),
\qquad s(b)=\max\{s\in[0,1]:s=1-e^{-bs}\}.
\tag{2}
$$

The denominator conditions only on the root being occupied. In particular the unconditional probability still tends to zero in this regime.

Together with [Angel, de la Riva, Hermon and Shi][A], Theorem 1.5(2), this proves the affirmative answer on **all** graphs with $\limsup_n |B(o,n)|/n=\infty$. The polynomial case uses their theorem only for existence. Neither (1) nor (2) is asserted here for that case. For instance $g$ is infinite on the square lattice. Equation (2) at $a=g$ is a limit and gives no assertion of extinction at an individual critical point.

**Attribution.** [A] already proves existence also on nonamenable graphs (Theorem 1.4). [Mönch and Klippel][MK], Theorem A, identify the missing endpoint and determine a short-lifetime constant. They announce companion work on, among other things, quantitative lifespans. [Sri Nesan][N], Theorems 1 and 3, already claims the endpoint and the logarithmic lifetime exponent in the remaining amenable case. Section 8 of [N] leaves the leading constant open. We build on his directed expansion, in particular its two marked vertices, the last shared random object, distance weights and coercivity argument. We give a separate proof of the needed estimates below, without assuming his theorems. The new ingredients include a delayed **distinct range**, an expansion over compulsory vertices in a Bernoulli submodel, a direct power-series estimate for invariant operators and a uniform estimate with previously exposed rows removed. Spacing successive samples by a growing gap, as in [N], would lose the scale in (1). The [proposal][P] already points out the branching obstruction from the range. The main issue here is attaining its leading constant and controlling survival beyond the threshold.

## 2. A walk segment with diffuse destinations

Set $P=(I+W)/2$, $p_j=P^j(o,o)$ and let $d$ be the degree. Then $0\le P\le I$ as operators and $p_j$ is decreasing. As in [N, Section 3.1], we have

$$
p_j=O_k((1+j)^{-k})\quad\text{for every fixed }k.
\tag{3}
$$

Here are details to handle irregular volume growth. By [Tessera and Tointon][TT], Corollary 1.5, a single sufficiently large radius $r$ with $|B(o,r)|\le r^{k+1}/C_k$ for an integer $k\ge1$ would imply a polynomial upper bound at all larger radii. Thus volumes eventually exceed each fixed power. With $v_j=p_{2j}$, the vectors $P^j\delta_x$ have squared norm $v_j$, and the sum of squared differences between the vector at $x$ and those at its neighbors is $4d(v_j-p_{2j+1})\le4d(v_j-v_{j+1})$. If $v_j-v_{j+1}<v_j/(4dr^2)$, along paths of length at most $r$ the squared difference is at most $v_j$. Inner products give $P^{2j}(x,y)\ge v_j/2$ throughout the ball. Hence $v_j\le 2/|B(o,r)|$ in that case. Iteration gives $v_n\le 2/|B(o,r)|+\exp(-n/(4dr^2))$. Take $r=\lfloor n^{1/4}\rfloor$.

Realize a rate-one walk by a lazy $P$-chain $X$ and an independent count $N\sim\mathrm{Pois}(2t)$ of updates. Each visit of the embedded non-lazy chain lasts a geometric number of indices of mean two, so $\sum_j p_j=2g$. Write $r_j$ for the chance of no return in lazy steps $1,\ldots,j$, including $r_0=1$. The renewal property gives $r_\infty=q/2$ and

$$
0\le r_j-q/2\le\sum_{i>j} p_i,\qquad
C_0=\sum_{j\ge0}(r_j-q/2)<\infty .
$$

For $t\ge2$ put $L=\lceil t^\alpha\rceil$, $h=\lceil4t\rceil$, $m=h+1$, $J_*=\min(N,h)$. Retain the **set**

$$
H_x=\{X_i:L\le i\le J_*\},\qquad X_0=x,
$$

empty for $J_*<L$. Visits back to $x$ may be included. Define $D(x,y)=\Pr(y\in H_x)$, $\mu=\mathbb E|H_x|$. Conditional on the count, the last visit to $y$ in this interval gives

$$
D=\mathbb E\sum_{i=L}^{J_*}r_{J_*-i}P^i,\qquad
\mu=\mathbb E\sum_{i=L}^{J_*}r_{J_*-i}=qt+O_G(L+1).
\tag{4}
$$

Indeed the deficit from clipping $N$ is exponentially small by the Poisson exponential moment, and omitting the first $L$ indices costs at most $L$. Thus $D$ is a nonnegative linear combination of powers with exponents at least $L$, total coefficient $\mu\le m$. This gives both $0\le D\le\mu I$ in operator order and $\mu I-D\ge\mu(I-P)$. Entrywise, $D(x,y)\le m p_L$ by Cauchy-Schwarz for positive powers.

For the full range excluding the start, call its cardinality $R_t$. The same last-visit identity gives $\mathbb E R_t\le qt+C_0$ by using $0,\ldots,N$ and subtracting one. We will also use

$$
|H_x|/t\ \xrightarrow{\Pr}\ q,\qquad R_t/t\ \xrightarrow{\Pr}\ q.
\tag{5}
$$

For a fixed interval ending at $n$, let $I_i$ indicate that $X_i$ is never revisited through $n$. For $i<j$, bound $I_i$ above by no return through $j-1$. Conditional on the history through $j$, the mean of $I_j$ is $r_{n-j}$. Thus $\mathrm{Cov}(I_i,I_j)\le r_{j-i-1}-q/2$. The variance of the sum is at most $(1+2C_0)$ times the interval length. Condition on $N$, use $N/t\to2$ in probability and the bounded error $C_0$ in the conditional mean to obtain (5).

## 3. Reduction and a sufficient lifetime test

In the comparison model each row is independently active with probability $p$. An active row at $x$ offers the whole random set $H_x$ and an inactive row offers nothing. This model is contained in the frog cluster at $p=1-e^{-\lambda}$ by taking only the first frog at each occupied site and retaining just its segment. The root obeys the same rule.

Here are explicit sufficient inequalities. They are deliberately generous. All constants in the test refer to the given graph and walk. Set

$$
\begin{aligned}
\sigma&=t^{-10},& p_*&=(1+t^{-2})/\mu,\\
S_0&=\sum_{n\ge0}p_{2n}^{1/64},& M&=4\cdot 8^{16} S_0^{32},\qquad k_0=18M,\\
b_0&=8m^2 M k_0^2(18+4\cdot18^2)\sigma,
& a_0&=4m^3 M k_0^2+b_0,\\
E_0&=8Mm^2\sigma+b_0+a_0 b_0/(1-b_0).
\end{aligned}
$$

Require

$$
p_*\le 1/2,\quad b_0<1,\quad p_*E_0\le t^{-2}/2,\quad
4d h^2 E_0\le\mu,\quad M m p_{2L}^{1/64}\le \sigma .
\tag{6}
$$

In the nonamenable case require also $m\|P\|_{\rm op}^{L}\le\sigma$. Then **$1-e^{-\lambda}>p_*$ suffices for survival**. These conditions hold for all sufficiently large $t$ for each fixed $\lambda>0$. Indeed (3) gives $S_0<\infty$, (4) gives $\mu\sim qt$, $b_0=O_G(t^{-8})$ and $E_0=O_G(t^{-5})$. In the nonamenable case $\|P\|_{\rm op}<1$. To see this, let $\iota>0$ be the infimum of edge boundary size divided by cardinality for finite nonempty sets. Summing level-set boundaries of $|f|^2$ for finitely supported $f$ gives $\sum_{\{x,y\}\in E}\big||f(x)|^2-|f(y)|^2\big|\ge\iota\|f\|_2^2$. Cauchy-Schwarz bounds its square by $4d\langle f,(I-P)f\rangle\|f\|_2^2$.

Let $U(x,y)=\Pr_p(x\to y)$, with paths of length zero allowed, and $\chi=\sum_y U(o,y)$. Let $\|K\|_{\rm r}=\sup_x\|K(x,\cdot)\|_2$. The technical conclusions of Sections 4–6 under (6) and the extra nonamenable condition are

$$
\chi(p_*)=\infty,\qquad
\|U-I\|_{\rm r}\le\sigma\quad(0\le p\le p_*,\ \chi(p)<\infty).
\tag{7}
$$

Sections 7–8 use both conclusions. Diverging expectation alone would not justify positive survival.

## 4. Expansion at a compulsory vertex

Fix $0\le p\le p_*$ with $\chi(p)<\infty$. Countability gives finite forward clusters from every finite seed almost surely. A fresh initial set at a given location is always sampled independently of every row, including the row at that same location.

**Disjoint paths.** For increasing events in rows, where inactive is below every active mark and different active marks are incomparable, the probability of disjoint witnesses is at most the product of probabilities when $p\le1/2$. Here witnesses consist of specified active rows. For completeness, take two events in finitely many rows and denote their last-row sections by $A_0,B_0$ and $A_h,B_h$ for absent and active with mark $h$. Let their probabilities be $a_i,b_i$. At zero the disjoint event is $A_0\Box B_0$. At $h$ it is contained in $(A_h\Box B_0)\cup(A_0\Box B_h)$, whose intersection contains $A_0\Box B_0$. Induction bounds the probability by

$$
(1-2p)a_0 b_0+p(\mathbb E a_h\, b_0+a_0\,\mathbb E b_h).
$$

Subtracting this from the product leaves $p^2(\mathbb E a_h-a_0)(\mathbb E b_h-b_0)\ge0$. Iteration and exhaustion prove the assertion for any finite number of paths. Only departure rows matter. This is the small-probability disjoint-occurrence argument of [N, Section 4] with the entire site mark as one coordinate. In particular $U-I\le pDU$ entrywise by taking the first step of a simple path.

**Stopping a row.** From an independent initial set $A$ with the law of $H_x$, define $F_S(x,y)$ as the probability that $A$ reaches $y$ and every path to $y$ from $A$ visits $S$, counting both endpoints. For $x\in S$ write $G_S(x,y)=F_S(x,y)-F_{\{x\}}(x,y)$. It is the difference between the probabilities of reaching $y$ avoiding $x$ and avoiding all of $S$. Following a simple path after its first step gives

$$
U(x,y)=I(x,y)+p G_V(x,y).
\tag{8}
$$

In particular this holds when $y=x$, since then the difference vanishes.

For a candidate vertex $u$ suppress all departures from $u$, and let $C_u$ be the resulting cluster of $A$. Call a vertex compulsory for a connection if every path realizing it contains that vertex. Write $h_S(A,u)$ for the indicator, in this stopped graph, of all three properties below.

1. $u\in C_u$.
2. Every path from $A$ to $u$ meets $S$.
3. Each compulsory vertex for this connection other than $u$ can be reached from $A$ avoiding $S$.

When computing this indicator, even an avoiding path to an earlier compulsory vertex can be tested without departures from $u$. Indeed a simple path to that vertex through $u$ would already have passed that vertex before $u$.

Write $G_S$ with a set subscript for the difference kernel above, reserving the unsubscripted $G$ for the graph. We claim the exact identity

$$
F_S(x,y)=\sum_u\mathbb E\!\left[h_S(A,u)
  \left(U(u,y)-pG_{C_u}(u,y)\right)\right].
\tag{9}
$$

Only $u\in C_u$ contributes. The kernels inside the parentheses refer to a fresh environment with the indicated set held fixed.

To prove (9), on the event defining $F_S$ order the compulsory vertices along a simple successful path. The order is common to all such paths, since a reversal would splice a prefix and a suffix missing a compulsory vertex. Choose the first compulsory $u$ that cannot be reached avoiding $S$. Such a choice exists since $y$ qualifies. The vertices compulsory on the way to $u$, excluding $u$, are exactly the earlier compulsory vertices on the way to $y$. A bypass to $u$ could be followed by the old suffix, and conversely every simple path to $y$ has a prefix to $u$. Consequently $h_S=1$. The suffix from $u$ avoids $C_u\setminus\{u\}$, since any later meeting would bypass $u$. Conversely, $h_S=1$ and such a suffix force this same choice. Indeed either $y=u$ or $y\notin C_u$, so $u$ is compulsory. Simple paths suffice throughout because cycles can be erased.

Conditional on a particular finite $C_u$ and the indicator, the row at $u$ and all rows outside $C_u$ are untouched. The test uses only the initial set and the rows in $C_u\setminus\{u\}$. The probability of an admissible suffix is $U(u,y)-pG_{C_u}(u,y)$ by the first step argument, also for $u=y$. This proves (9).

**Signed iteration.** At a state $(x,S)$ with $x\in S$, draw $A$ and the environment as above. Send weight

$$
h_S(A,u)-h_{\{x\}}(A,u)
$$

to $(u,C_u)$ for each contributing $u$, taking expectations. Denote this signed transition by $\mathcal L$. The state space needed consists of finite sets and $V$. Let $\mathcal I((x,S),y)=I(x,y)$. Subtract the two versions of (9) to obtain $G=\mathcal L\mathcal I U-p\mathcal L G$. With $B_j(x,y)=(\mathcal L^{j+1}\mathcal I)((x,V),y)$ this will give

$$
Q=\sum_{j\ge0}(-p)^j B_j,\qquad (I-pQ)U=I.
\tag{10}
$$

The estimates next justify the iteration. The subtraction at $\{x\}$ matters because $H_x$ may contain $x$ or return to it via other rows.

## 5. Two marks and control of the error

Suppose temporarily that every word of length at most 16 in $I,U,D$ has row norm $\|\cdot\|_{\rm r}\le M$, and at most $\sigma$ if it contains $D$. Write

$$
w(x,y)=(1+\mathrm{dist}(x,y)/h)^2,\quad
J(x,y)=w(x,y)U(x,y),\quad K=J+4pJDJ .
$$

Weights are submultiplicative along a chain and at most four on one arrow, including an initial choice from $A$. A simple path with $\ell$ arrows has $(\ell+1)(\ell+2)/2$ ordered pairs of nondecreasing cut positions. Each gives distinct cut data with three disjoint connections. Since $w\le(1+\ell)^2$, summing over cut data and using disjoint occurrence gives $J\le2U^3$. Hence $K\le2U^3+16pU^3DU^3$. In particular

$$
\|K\|_{\rm r}\le k_0,\qquad
\|DK\|_{\rm r}\le18\sigma,\qquad
\|DKDK\|_{\rm r}\le18^2\sigma .
\tag{11}
$$

The longest product in the last estimate has 16 factors.

For the following bound write $u$ for the endpoint of the transition. Put

$$
\begin{aligned}
N_S(x,u,r)&=\mathbb E[h_S(A,u)\mathbf1_{\{r\in C_u\}}],\\
B(x,z,u)&=\mathbb E\sum_{a,b\in H_x} K(a,z)K(z,u)K(b,u).
\end{aligned}
$$

The ordered pair may coincide. For any nonnegative tests $f_u$ of $\ell^2$ norm at most one we have, for finite $S$,

$$
w(x,u)\sum_r N_S(x,u,r) f_u(r)
\le 8mM\sum_{z\in S}\left[B(x,z,u)+4p\sum_v (DK)(x,v) B(v,z,u)\right].
\tag{12}
$$

For $S=V$ the following bound suffices instead,

$$
w(x,u)\sum_r N_V(x,u,r) f_u(r)
\le 4mM\,\mathbb E\sum_{a,b\in H_x}K(a,u)K(b,u).
\tag{13}
$$

**Proof of (12)–(13).** We detail the adaptation of [N, Section 6] because disjointness of arrows from the same site would not suffice.

If there is no compulsory vertex before $u$, two paths from $A$ to $u$ are disjoint except for $u$. If $u\in A$ take both empty. Otherwise split each vertex except $u$ into an entrance and exit with capacity one between them, give all other edges capacity two, and connect a source to the entrances of $A$ with capacity two. A cut of capacity one would exhibit a compulsory vertex. The integral max-flow min-cut theorem on the finite stopped cluster gives the paths. They both hit $S$. Split the first at a hit $z$. The three ordinary links are $a\to z$, $z\to u$ and $b\to u$ for $a,b\in A$.

Otherwise let $v$ be the last compulsory vertex before $u$. There is a prefix from $A$ to $v$ avoiding $S$. The row at $v$ is active. Starting from its set $H_v$ with $v$ removed, in the graph with $v$ removed, there are two paths to $u$ disjoint except for $u$. Otherwise the same cut argument supplies another compulsory vertex after $v$. If $u\in H_v$ use two empty paths. The paths cannot touch the prefix before $v$ because that would bypass $v$. Each hits $S$ because the prefix avoids $S$. Here we have the extra ordinary link $a\to v$ and the three links just described with both starts in $H_v$. The distinguished row costs $p$ and an independent set $H_v$. For $S=V$ this case is impossible and we can omit the split at $z$ in the other case.

Now take a simple path from $A$ to the mark $r$ in the stopped graph. If it shares no departure row with the indicated paths, retain it. Otherwise retain just its continuation after the last shared departure. This remainder, possibly empty, uses disjoint rows from all the links and distinguished departures. In the disjoint case it starts from $A$, and for a last shared row $v$ as above it starts from $H_v$. In either case, with the starting set fixed, summation against $f_u$ costs at most $mM$, since $\sum_r U(e,r)f_u(r)\le M$ for each choice of start $e$.

The other possibility is a last shared row on some ordinary link $i\to j$. Distinguish that row at $s$, condition on its mark, and allow **different** destinations $e,e'$ for the link and the continuation. All ordinary pieces and the continuation now have disjoint row witnesses avoiding the distinguished rows. Dropping the avoidance constraints for upper bounds, the weighted cost of that link with the continuation is bounded by

$$
4p\sum_s J(i,s)\,\mathbb E\left[
 \sum_{e\in H_s}J(e,j)\sum_{e'\in H_s}\sum_r U(e',r)f_u(r)\right]
\le 4pmM(JDJ)(i,j).
$$

This uses the uniform bound before averaging the mark. Weights may be charged to every piece on the route to $u$, and extra weights only increase the bound. Unsplit links cost $J$. The product of $K$ over all ordinary links includes the unsplit term and every single split. Multiplying it by $2mM$ covers both starting-set options and every split, with $mM$ enough in (13). The initial choice costs at most four in weight. If present, the distinguished departure at $v$ costs another four and contributes $p$ with the prefix averaged to $DK$. These bounds give (12) and (13). All existence tests after choosing the links use only positive witnesses. The negative tests defining compulsory vertices have been dropped.

**Contraction.** For a positive measure $\nu$ on finite masks $S$ containing $x$, let $f(z)=\sum_{S\ni z}\nu(S)$. Summing (12) against $\nu$ replaces the mark condition by $f(z)$. For fixed $z$,

$$
\sum_u B(x,z,u)\le m k_0^2(DK)(x,z)
$$

by Cauchy-Schwarz on the last two factors, uniformly in the second head. Applying (11) and taking the supremum in the separate tests $f_u$ yields

$$
\sum_u w(x,u)\left\|\sum_S\nu(S)N_S(x,u,\cdot)\right\|_2
\le b_0\|f\|_2 .
\tag{14}
$$

One can first use finitely supported tests and finite sums of endpoints. For $\{x\}$ with weight $\sum_S\nu(S)$ the right side is also valid since this mass is $f(x)$. Summing (13) similarly gives $4m^3 M k_0^2$ for the initial mask $V$.

Dominate the signed transition by replacing the difference with the sum of the indicators. Starting at $(x,V)$ let $\nu_{j,u}$ be the positive measure at endpoint $u$ after $j+1$ such transitions, with $f_{j,u}$ its hit function as in (14). Then

$$
\sum_u w(x,u)\|f_{j,u}\|_2\le a_0(2b_0)^j .
$$

Indeed (13) plus the singleton estimate initializes the bound. At each step (14) and its singleton version multiply it by at most $2b_0$ using submultiplicativity of $w$ and the triangle inequality. The total weight at $u$ equals $f_{j,u}(u)$, so this also bounds the weighted absolute row sum of $B_j$. Since $2pb_0\le b_0<1$, the remainder in the iteration for $G_V$ tends to zero in absolute row sum. After $j+1$ transitions it is bounded by $p^{j+1}a_0(2b_0)^j m\chi$ since every $G_S$ has row sum at most $m\chi$. Thus (8) gives (10).

Finally, if $u\in A$ then $h_V(A,u)=1$. Otherwise its two disjoint paths both have positive length. Weighting the first and using $U-I\le pDU$ on the second, their cost summed in $u$ is at most $4\|J\|_{\rm r}p\|DU\|_{\rm r}\le8Mp\sigma$ per ordered pair of starts. There is no multiplicity error since $A$ is a set. The singleton subtraction costs at most $b_0$ by (14). Including the series tail proves

$$
\sup_x\sum_y w(x,y)|Q(x,y)-D(x,y)|\le E_0 .
\tag{15}
$$

## 6. Closing the row bounds

For a fixed $p\le p_*$ with finite susceptibility, we prove the temporary word estimates of Section 5 throughout $[0,p]$. In the nonamenable case this is immediate from $\|D\|_{\rm op}\le m\|P\|_{\rm op}^L\le\sigma$. The expected number of simple paths is bounded by the sum of the unrestricted matrix products $\sum_{j\ge0}(pD)^j$, since each simple path uses distinct departure rows. Thus $\|U\|_{\rm op}\le 2$ by entrywise domination on absolute values. This settles words without $D$ since $M\ge4\cdot 8^{16}$. To keep the small bound on words containing $D$, observe that

$$
\|D\|_{\rm r}\le m\sqrt{p_{2L}}\le \sigma^{32}
$$

by (6) and $m\ge1$. To use this estimate without a trace, dominate each $U$ entrywise by $(I-pD)^{-1}$. These dominating operators commute with $D$. Move one $D$ to the left and bound the rest in operator norm. This gives at most $2^{15}\sigma^{32}\le\sigma$.

Now assume amenability and the temporary word bounds at one parameter of finite susceptibility, again denoted by $p$. Put $A_0=I-pQ$ and let $c$ be its row sum. By (10),

$$
c=1/\chi>0.
\tag{16}
$$

All kernels in (10) are invariant under simultaneous automorphisms. For invariant nonnegative kernels, the column and row sums agree. Truncate first at distance $r$ and average over a Følner sequence. The difference is supported in a boundary layer of thickness $r$ of vanishing relative size. Now increase $r$. This argument applies also to absolutely summable signed rows, and to products of entries $B(x,y)C(y,x)$ for invariant bounded operators by Cauchy-Schwarz. Thus invariant kernels of finite absolute row sum are bounded on $\ell^2$ by that absolute row sum, and $\tau(B)=B(o,o)$ is tracial on invariant bounded operators.

For finitely supported complex $v$, invariance gives

$$
\operatorname{Re}\langle v,A_0v\rangle
=c\|v\|_2^2+\frac p2\sum_{x,y} Q(x,y)|v(x)-v(y)|^2.
$$

In (15) the absolute error has second distance moment at most $h^2 E_0$ per row. Route each ordered pair uniformly along shortest paths. The square of the end difference is bounded by path length times the sum of squared increments. The invariant transport sending $|Q-D|(x,y)\,\mathrm{dist}(x,y)$ from $x$ to every departure vertex on the path, averaged over paths and summed in $y$, has outgoing and incoming mass at most $h^2 E_0$ per vertex. Bound each outgoing increment at a vertex by the sum there over all neighbors. The error in the double sum is therefore at most $4d h^2 E_0\langle v,(I-P)v\rangle$. The $D$ term in the double sum is $2\langle v,(\mu I-D)v\rangle$. By (4) and (6),

$$
\operatorname{Re} A_0\ge cI+(p\mu/2)(I-P)\ge (cI+I-P)/8.
\tag{17}
$$

For the last inequality, if $p\mu<1/4$ then $c\ge1-p\mu-pE_0\ge1/2$, and otherwise $p\mu/2\ge1/8$.

Here is a direct way of bounding products without compressing an inverse or commuting $U$ with $P$. Write $H=cI+I-P$. Since $A_0U=I$, applying (17) to $v=UH^{1/2}z$ and using Cauchy-Schwarz gives

$$
U=H^{-1/2} B H^{-1/2},\qquad B=H^{1/2}UH^{1/2},\qquad \|B\|_{\rm op}\le8.
$$

The expansion $H^{-1/2}=\sum_{n\ge0}\binom{2n}{n}4^{-n}(1+c)^{-n-1/2}P^n$ converges in operator norm for fixed $c>0$, with coefficients at most one.

For invariant bounded operators the row norm is $\tau(XX^*)^{1/2}$ for $X$. A product in this norm costs the row norm of **any one** factor times the operator norms of the others, by positivity and cyclicity of $\tau$. Expand each $U$ as just described and extract $8$ for each $B$ and $m$ for each $D$. The remaining factors are contractions. There are at most 32 occurrences of $P^n$ or $D/m$ in a term. Their respective row norms are at most $\sqrt{p_{2n}}$ and $\sqrt{p_{2L}}$. The minimum of these bounds with extra ones to length 32 is at most their geometric mean. Summing the resulting majorant over powers gives for a word with $j$ copies of $D$ the bound

$$
8^{16} S_0^{32} (m p_{2L}^{1/64})^j .
\tag{18}
$$

For $j=0$ this improves $M$ to $M/4$. For $j>0$, (6) improves $\sigma$ to $\sigma/4$.

At zero intensity $U=I$ and powers of $D$ alone satisfy the bounds by (4) and (6). On a closed interval ending at a parameter of finite susceptibility, couple the active rows by uniform marks with the same independent sets of destinations. The maximal cluster is finite with finite mean. Only its finitely many marks can affect the cluster and almost surely none equals any given deterministic parameter. Dominated convergence thus gives continuity of $U$ in absolute row sum by transitivity, hence in operator norm. The word bounds define a relatively closed and, by the strict improvements, relatively open subset of the interval. This proves them throughout.

It follows that $\|U-I\|_{\rm r}\le p\|DU\|_{\rm r}\le\sigma$ throughout the finite-susceptibility range up to $p_*$. If $\chi(p_*)$ were finite, (10) and (15) would give the contradiction

$$
0<1/\chi(p_*)\le 1-p_*\mu+p_*E_0\le -t^{-2}/2.
$$

The row-sum identity used here holds also in the nonamenable case by absolute row summability alone. This proves (7).

## 7. Many seeds after some rows have been exposed

Let $p_\chi=\inf\{p\in[0,1]\mid\chi(p)=\infty\}$. Under the test we have $1/\mu\le p_\chi\le p_*$ by the simple path count and (7). Also $\chi(p)\to\infty$ as $p\uparrow p_\chi$. Indeed, for $p<p_\chi$, overlay independent extra rows of parameter $u$ and allow both sets of arrows. This dominates the model at $p+(1-p)u$ by using an extra row only where the old row was inactive. Breaking a simple path at its extra departures and using disjoint occurrence for the old pieces bounds the new expectation by

$$
\chi(p)\sum_{j\ge0}(u m\chi(p))^j .
$$

For a prescribed number of breaks the extra tails of the simple path are distinct. After paying their probabilities and summing their destinations we can drop all restrictions in the resulting nonnegative sum. A uniform finite bound just below $p_\chi$ would thus extend beyond it.

Take disjoint finite sets $A,F$, with $k=|A|\ge1$ seeds and $l=|F|$ rows disabled permanently. Write $\Pr_p^F,\chi_p^F(A)$ for this model and its expected cluster size. For $p<p_\chi$,

$$
\frac{\chi_p^F(A)}{\chi(p)}\ge k-\binom{k}{2}(2\sigma+\sigma^2)-kl\sigma=:b(A,F).
\tag{19}
$$

In fact, if distinct $a,a'$ both reach $y$, take the first meeting of a simple path from $a'$ with a fixed simple witnessing path from $a$. The two prefixes to that meeting $z$ and the remaining suffix to $y$ have disjoint departure rows. Summing over $y$ bounds this overlap by $\chi(p)\sum_z U(a,z)U(a',z)\le\chi(p)(2\sigma+\sigma^2)$ by (7). A connection lost by disabling $F$ must go through some $z\in F$, at cost at most $U(a,z)\chi(p)\le\sigma\chi(p)$ after summing destinations. The union lower bound through pairs proves (19).

For finite $S\supseteq A\cup F$, use internally only active rows whose **entire** offered set stays in $S$. Let $e_x=\Pr(H_x\not\subseteq S)$ and define

$$
\Phi_p(S)=p\sum_{x\in S\setminus F}
  \Pr_p^F(A\to x\text{ internally}) e_x .
$$

A simple path to a point outside $S$ uses a first noninternal row. Its prefix is internal. Its suffix from one of at most $m$ heads can be bounded in the full model by disjoint occurrence, independently of that distinguished row. Thus $\chi_p^F(A)\le |S|+m\Phi_p(S)\chi(p)$ for $p<p_\chi$. Let $p\uparrow p_\chi$. By monotonicity,

$$
\Phi_p(S)\ge b(A,F)/m,\qquad p\ge p_\chi .
\tag{20}
$$

For clarity, we verify the passage to survival for Bernoulli rows. Fix finite $W_0\supseteq A\cup F$ and write $\psi(p)=\Pr_p^F(A\to W_0^c)$. Let $\mathcal S$ be the set in $W_0$ unable to reach $W_0^c$. On failure it contains $A\cup F$. Conditional on $\mathcal S=S$, no enabled row in $S$ exits $S$, and every vertex of $W_0\setminus S$ reaches $W_0^c$ avoiding $S$. These two conditions characterize the event and involve disjoint sets of rows. The rows inside $S\setminus F$ remain independent, each conditioned on no exit. Their internal active probabilities are $p(1-e_x)/(1-pe_x)$, at least the unconditioned probabilities of internal activity, with the same conditional mark laws when present.

Differentiating the finite product for $\psi$ sums the gains from forcing a row active with a fresh mark instead of inactive. At a failing configuration a gain at $x\in S\setminus F$ requires that $A$ can reach $x$ inside $S$ and the replacement exits $S$. Conversely these conditions suffice. The prefix to $x$ can be tested without its row. More explicitly, with all other rows fixed, let $a_x$ be the probability that a fresh mark succeeds when the inactive state fails. Failure then has probability $1-pa_x$. Averaging the replacement gain over failing configurations counts $(1-pa_x)a_x\le a_x$, which is a lower bound on the derivative contribution. When the inactive state succeeds there is no gain. Consequently for $p_\chi\le p<1$,

$$
\psi'(p)\ge \frac1p\sum_{S\supseteq A\cup F}\Pr_p^F(\mathcal S=S)\Phi_p(S)
\ge (1-\psi(p))\,\frac{b(A,F)}{mp}.
$$

Integration and exhaustion by finite balls give, for $b(A,F)>0$ and $p_\chi<p<1$,

$$
\Pr_p^F(|C(A)|=\infty)
\ \ge\ 1-(p_\chi/p)^{b(A,F)/m}.
\tag{21}
$$

This is the finite-set argument of [A, Sections 2–3] and [N, Section 4] with a seed-dependent lower bound. In particular $A=\{o\}$ and $F=\varnothing$ prove the survival test. The factor proportional to the number of fresh seeds will be important below.

In the original model the expected number of fresh sites per explored site is at most $\lambda\mathbb E R_t$. Comparing generations yields extinction for $\lambda(qt+C_0)<1$. Therefore

$$
\frac{1}{qt+C_0}\le\lambda_c(t)\le-\log(1-p_*) .
$$

The upper bound is $g/t+O_{G,\alpha}(t^{-2+\alpha})$ by (4), proving the first half of (1). For inversion, extinction holds at $t<g/\lambda-gC_0$ and the sufficient upper bound on density is strictly below $\lambda$ at $t=g/\lambda+C\lambda^{-\alpha}$ for a sufficiently large fixed $C$ and small $\lambda$. Indeed the decrease of $g/t$ from $\lambda$ there is asymptotic to $(C/g)\lambda^{2-\alpha}$. This proves (1) without making any assumption on survival at equality.

## 8. Survival given an occupied root

Suppose $\lambda t\to a<\infty$. Conditional on occupation the root has one frog with probability tending to one. In the full model, process awakened frogs one at a time, exposing counts only at previously undiscovered sites. Filling in losses to earlier discoveries with fresh independent Poisson counts gives a branching upper bound with offspring law $\mathrm{Pois}(\lambda R_t)$ mixed over $R_t$. The fresh counts are independent of the walk and the range law is independent of the starting vertex by transitivity. By (5) this offspring distribution converges to $\mathrm{Pois}(aq)$. For any fixed generation its nonemptiness probability converges to the corresponding branching probability from one ancestor, by iteration of the generating functions (or truncating the finitely many generation sizes in probability). Letting the generation increase proves the upper bound $s(aq)$ by the branching extinction equation. This suffices if $aq\le1$.

Now let $aq>1$. In the comparison model at $p=1-e^{-\lambda}$ condition on root occupation. Starting with $A_0'=\{o\}$, reveal the rows of $A_i'$ and let $A_{i+1}'$ consist of all their destinations outside $F_{i+1}=\bigcup_{j=0}^i A_j'$. Let $Z_i$ be the number of active rows in $A_i'$, so $Z_0=1$. At any fixed depth we have joint convergence of $(Z_i)$ to a Galton-Watson process $(Y_i)$ with one ancestor and $\mathrm{Pois}(aq)$ offspring, and

$$
|A_{i+1}'|/t-q Z_i\ \xrightarrow{\Pr}\ 0 .
\tag{22}
$$

Here are the details. Conditional on the active sites at a generation but before exposing their destinations, the corresponding sets are independent with the translated range law. For boundedly many active sites and $O(t)$ previously seen vertices, reveal these sets successively. Each intersects any already specified set of $O(t)$ sites with probability at most $O(t)m p_L=o(1)$ by (3)–(4), uniformly in their positions. Each contributes $qt+o_{\Pr}(t)$ vertices by (5). This proves (22) on truncating the numbers of active sites so far. The fresh count conditional on the new frontier is binomial with parameters $|A_{i+1}'|,p$, with $tp\to a$. Its limiting law given $Z_i=j$ is $\mathrm{Pois}(aqj)$ on each fixed bounded history of counts of positive limiting probability. Inductively the counts are tight at each fixed depth, since $|A_{i+1}'|\le m Z_i$ and $mp$ stays bounded. The truncations can therefore be removed.

For fixed depth $i$ and integer $K\ge1$, truncate $Z_0,\ldots,Z_i$ at a fixed large bound. When $Z_i\ge K$, except on an event of probability tending to zero, the frontier has at least $qKt/2$ unqueried sites, and both $|F_{i+1}|$ and $|A_{i+1}'|$ are $O(t)$. Conditional on this exploration all unqueried rows remain independent with their original laws. Disable the exposed ones and apply (21) with $A=A_{i+1}'$, $F=F_{i+1}$. Uniformly under the truncation, (19) gives $b(A,F)\ge |A|/2$ for large $t$, while $m\le5t$ and $p_\chi/p\le p_*/p\to 1/(aq)<1$. Thus after removing the truncation the lower limit of conditional survival is at least

$$
\Pr(Y_i\ge K)\big[1-(1/(aq))^{qK/20}\big].
$$

For fixed $K$, as $i\to\infty$ the probability tends to $s(aq)$. On survival the branching population eventually exceeds each fixed bound since every visit to a bounded positive size offers a uniformly positive chance of extinction in the next step. Finally let $K\to\infty$. This proves (2), with the root law unchanged throughout.

## 9. Cross-check against the earlier packet proof

This section addresses the request on the [problem page][PC] for confirmation. The preceding proof stands on its own apart from the named growth theorem, the known polynomial case and standard elementary tools. The following checks concern the argument in [N] at commit 1335f0b53997d8f3e8d1db9cdfa3745507c61323. Its parameters in this section are separate from those of (4)–(7).

* **Choice of sample.** In [N, Theorem 3], a Poisson row of intensity $\rho$ carries independent lists of $m$ observations spaced $L$ apart. Its one-list expected multiplicity kernel is $D_N=\sum_{i=1}^m P^{iL}$. Thus its mass is $m$, its range bound is $h=mL$, and its off-diagonal dispersion is controlled by $p_{2L}$. Two indexed observations $i<j$ coincide with probability $p_{(j-i)L}$. The total weighted excess multiplicity is at most $4\binom m2 p_L$. This last term cannot be discarded for consecutive observations. Equation (4) removes it before estimating the expansion.
* **Deletion and separation.** In [N, Lemma 6], after deleting a pivotal list at a tail $u$, any successful suffix using a head of the deleted list must avoid the entire exposed cluster, including $u$. A first meeting would concatenate with the prefix in the deleted configuration and bypass the list. Reachability of $u$ itself is unchanged, and an avoiding path cannot use that list if its tail already requires a visit to the prescribed set. These observations give the two directions of the first qualifying pivotal test. For Poisson lists, summation over the chosen copy leaves an ordinary Poisson environment since $j\Pr(N=j)=\rho\Pr(N=j-1)$. For our Bernoulli rows this deletion law would be false. Equation (9) keeps $u$ as a sink and subsequently restores its fresh row.
* **Two marks.** For [N, Lemma 9] the separating capacity is one on each list input. Vertices can be reused. Absence of a later pivotal supplies two list-disjoint suffixes, since any one-list cut there would force that later list on every simple connection. Each suffix is outside the deleted cluster and thus avoids all lists used in the prefix. In the mark estimate the final shared list may offer two different heads. Summing the last continuation against an $\ell^2$ test costs at most $mM$ with all its heads fixed. This explains why the same split-link estimate as in Section 5 works with $\rho$ in place of $p$. In that proof $\rho\le2/m$, so the sum of the two coefficients of the link bound is at most $2+16\rho\le34$. The propagation cost before multiplying by $\rho$ is $O(m^2\sigma_N)$ and the initial cost is $O(m^3)$, giving a tail of order $O(m^4\sigma_N)$ after summation. Here $\sigma_N=m^{-10}L^{-b-10}$ for [N]'s fixed $b>0$.
* **Independent operator check.** The finite matrix comparison in [N, Section 7] can be bypassed. Use the proof of (17)–(18) with [N]'s $R=I+\rho T$ in place of $U$, since $(I-\rho Q)R=I$ and the scalar row sum of $I-\rho Q$ is positive at finite susceptibility. The energy error before multiplication by $\rho$ is $O(h^2 m^4\sigma_N)=O(m^{-4}L^{-b-8})$, and $mI-D_N\ge m(I-P)$. Thus the same bound (18) holds with $D_N$. For every fixed $a,b>0$ and $m\le L^a$, $m p_{2L}^{1/64}=o(\sigma_N)$ uniformly by (3). This closes the estimates for the words containing $D_N$ and the others, with the fixed choice of $M$ in Section 3. At $\rho=(1+L^{-b})/m$ the scalar row sum is $-L^{-b}+O(m^{-7}L^{-b-10})$, a contradiction.
* **Return to the model.** In [N, Lemma 5], the finite-set test counts at most $m$ choices after the first noninternal list. The Poisson internal lists are independent of the exiting lists by thinning, so divergence yields survival at every strictly larger intensity. At lifetime $2mL$ and $mL\ge4$ the probability of at least $mL$ actual jumps is at least $1/2$ by Chebyshev. Independent holds can realize the $mL$ lazy indices within those jumps. For $m\ge4/\lambda$ and large $L$ this supplies intensity $2/m$ above the indicated threshold. The root undergoes the same thinning. This confirms the endpoint mechanism, with the growing factor $L$ still present in the lifetime. Our use of a single initial delay avoids paying $L$ per destination.

These are mathematical checks of the central steps and an alternative proof of the operator estimate. They do not certify any third-party software or assert priority over unlocated work.

[PC]: https://openrsi.foundation/openrsi-physics/commons/p/PC-091393/
[P]: https://github.com/OpenRSI-Foundation/physics-commons/issues/13445
[A]: https://arxiv.org/pdf/2512.06640v3
[MK]: https://arxiv.org/pdf/2609.29699v2
[N]: https://github.com/snesan821/frog-model/blob/1335f0b53997d8f3e8d1db9cdfa3745507c61323/paper.pdf
[TT]: https://arxiv.org/pdf/1908.06044v3
