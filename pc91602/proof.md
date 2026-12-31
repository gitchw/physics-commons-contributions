# Two bounds for the maximum number of eligible sites

## 1. Statement

Write a lattice site as $(x,y)=xa+yb$. The first six entries of the following list are the ordered displacements in [PC-91602](https://openrsi.foundation/openrsi-physics/commons/p/PC-091602/). The extra three will be used in the proof.

| Index | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $d_i$ | $(1,0)$ | $(0,1)$ | $(-1,1)$ | $(-1,0)$ | $(0,-1)$ | $(1,-1)$ | $(0,0)$ | $(2,-1)$ | $(-2,1)$ |

Let $A$ be the set of positive sites, initially $\{(0,0),(1,0),(0,1),(1,1)\}$. For a site with positive neighbours in directions $J$, let $r_p(J)$ be its reset probability of becoming positive. This is zero for $|J|\le1$ and for the three sets $\{0,1,2\},\{2,3,4\},\{4,5,0\}$. It is $1-p$ for $|J|=2$ and one otherwise. Fix $0<p<1$ throughout a run. Choose uniformly among the $N(A)$ sites with an opposite neighbour, counting both signs everywhere, and reset with fresh randomness. Stop at zero eligible sites. Let $M$ be the supremum of $N$ including time zero.

Put

$$
B(r)=1+3r(r+1)/2,\qquad
m(n)=\min\{j\in\mathbb Z_{\ge0}:B(j+2)>n\},
$$

$$
\delta=1/1024,\qquad
b_p=\frac{e^{-9\delta}\delta^4(1-p)^4}{48}.
$$

**Theorem.** For every integer $n\ge14$,

$$
\Pr_p(M>n)\ \ge\ b_p^{\lfloor n/4\rfloor-1}\qquad(0<p<1).
$$

For every integer $n\ge0$,

$$
\Pr_p(M>n)\ \le\ 285\,2^{-m(n)}\qquad(83/100\le p<1).
$$

In particular the requested upper bound holds uniformly on this interval, with any $0<c<\sqrt{2/3}\log 2$ for all sufficiently large $n$, since $m(n)=\sqrt{2n/3}+O(1)$. The lower bound gives $\exp(-C_p n)$, leaving the requested square-root lower exponent open.

On the same interval the proof also gives exponential tails for spatial reach and for extinction time in the rate-one clock representation. Section 6 shows why the area estimate implicit in this approach is sharp even though the interface question remains open.

## 2. Rate-one clocks

Give every site an independent rate-one Poisson clock and every ring an independent uniform mark for the reset. A ring at an ineligible site leaves the configuration unchanged. Between successive eligible rings, the eligible set stays fixed. Thus the next eligible ring is uniform on this set, including rings causing no spin change. The embedded chain is the one in the question. We keep the empty state forever after extinction.

From a finite set there are at most $7|A|$ eligible sites and a ring adds at most one positive site. Consequently the construction is nonexplosive. For example, after $j$ eligible rings the waiting time to the next dominates an independent mean-one exponential divided by $7(4+j)$, using fresh exponentials to generate the waits. The sum diverges almost surely by the law of large numbers on dyadic blocks. One may expose just the clocks needed for the finite evolving set. Write $A_t$ for the state and $\mathcal L$ for its generator. The supremum over continuous time has exactly the required law.

## 3. A tilted potential

For $h(x,y)=-x-2y$ let $w(x,y)=2^{h(x,y)}$ and $W(A)=\sum_{u\in A}w(u)$. The three steps $0,1,2$ have negative height increments. When all three are positive neighbours and all others negative, the drive forbids a positive reset. This suggests controlling high sites by weighting positive sites exponentially. A correction depending on nearby occupied pairs, triples and quadruples makes the drift estimate work down to $83/100$.

The finite certificate in [certificate.txt](certificate.txt) defines a function $F$ with

$$
\frac{9}{100}W(A)\le F(A)\le\frac{6}{5}W(A),\qquad
\mathcal L F(A)\le-\frac{1}{1000}W(A)
\quad(83/100\le p<1).
\tag{1}
$$

Here are the complete decoding rules and proof. A digit string denotes the set $S$ of the indicated displacements, with lexicographically smallest **coordinate pair** $a(S)$. Use

$$
P_S(A,u)=\prod_{v\in S}\mathbf{1}_{u+v\in A},\qquad
Q_S(A,u)=w(a(S))P_S(A,u).
$$

Each line of the form `FS c` contributes coefficient $c/10^5$ times $\sum_u w(u)Q_S(A,u)$ to $F(A)$. For example `F26 16799` corresponds to $S=\{(-1,1),(0,0)\}$ and $w(a(S))=1/2$. All sums over translations are finite for finite $A$ because each shape is nonempty.

Each other line `S|T c` contributes $(c/10^5)(Q_S-Q_T)$ to a local correction $D(A,u)$. For every such line, $T=S+t$ for some $t$. Then $a(T)=a(S)+t$ and $w(u)Q_T(A,u)=w(u+t)Q_S(A,u+t)$. Hence

$$
\sum_u w(u)D(A,u)=0.
\tag{2}
$$

At a fixed site $u$, let $s=\mathbf{1}_{u\in A}$ and let $J$ be the positive directions among indices 0 through 5. To form two local numbers $g,f$, for each potential line and each $v\in S$ take $H=S-v$ and

$$
e=\frac{c}{10^5}w(a(H))
\prod_{z\in H\setminus\{0\}}\mathbf{1}_{u+z\in A}.
$$

Add $e$ to $g$ and $s e/|S|$ to $f$, starting both at zero. In this set difference $0$ is the origin, index 6. Each $H$ lies in the nine-site patch, a check made for every line.

The occurrence of $S$ translated by $u-v$ contributes $w(u)e$ to the difference obtained by setting $u$ positive versus negative. Indeed $w(u-v)w(a(S))=w(u)w(a(H))$. Sharing an occupied occurrence equally among its sites also gives the first identity below.

$$
F(A)=\sum_u w(u)f(A,u),\qquad
F(A\cup\{u\})-F(A\setminus\{u\})=w(u)g(A,u).
$$

Consequently $\mathcal L F(A)=\sum_u w(u)(r_p(J)-s)g(A,u)$. The sum includes ineligible centres, for which $r_p(J)=s$.

**Finite inequalities.** With $p_0=83/100$ the following checks use only the nine occupation bits. All numbers are rational. [verify.py](verify.py) performs the sums above for masks $0$ to $511$, setting bit $i$ for an occupied $u+d_i$.

| Quantity | Range checked | Exact extremum |
| --- | --- | --- |
| $f$ | $s=1$ | minimum $119969/1200000$, maximum $225311/200000$ |
| $g$ | two positive neighbours | minimum $549/20000$ |
| $-(r_{p_0}(J)-s)g-D-s/1000$ | nonempty mask | minimum $1/6250$ |

For the empty mask the last expression is zero. For $s=0$ the definition gives $f=0$. Only when there are two positive neighbours does the reset probability depend on $p$. There the sign of $g$ shows that increasing $p$ can only decrease the local drift. Thus for the whole interval,

$$
(r_p(J)-s)g+D\le -s/1000.
$$

Multiply by $w(u)$, sum, and use (2) and the bounds on $f$ to get (1). This argument uses no monotonicity of the spin dynamics in its neighbours. In fact, adding a third positive neighbour can turn a nonzero reset probability into zero.

## 4. From the potential to all interfaces

Let $R(x,y)=(-x-y,x)$, rotation through $120^\circ$. It advances the direction index by two and preserves the reset rule. Use

$$
V(A)=\sum_{i=0}^2 F(R^i A),\qquad
U(A)=\sum_{i=0}^2 W(R^i A).
$$

By (1), $9U/100\le V\le6U/5$ and $\mathcal L V\le-U/1000\le-V/1200$. For the diamond the three weights are $15/8,9/2,15$, so $U(A_0)=171/8$.

Let $H$ be the largest height ever reached by a positive site, taking the supremum in the three directions

$$
h_0=-x-2y,\qquad h_1=y-x,\qquad h_2=2x+y.
$$

If a site reaches height at least $j$, then $V\ge(9/100)2^j$. Stopping the nonnegative potential at the first such time gives

$$
\Pr_p(H\ge j)\le
\frac{(6/5)(171/8)}{(9/100)2^j}=285\,2^{-j}.
\tag{3}
$$

For detail, stop also at deterministic time $t$ and at the first exit from a finite box containing the diamond. The stopped expectation is at most the initial value by the generator bound on this finite state space, including the one-step exits as absorbing states. Restrict the expectation to a height hit by the stopping time. Increase the box and then $t$ to infinity, using nonexplosion. Likewise, the time-dependent generator applied to $e^{t/1200}V(A_t)$ has nonpositive drift. Stopping and retaining only paths without box exit by $t$, then increasing the box, gives $\Pr_p(A_t\ne\varnothing)\le285e^{-t/1200}$. This time estimate refers to the Poisson clocks.

The triangle $T_r$ on which all three heights are at most $r$ has exactly $B(r)$ sites for every nonnegative integer $r$. Indeed, the three slacks $r-h_i$ are nonnegative, congruent modulo three and sum to $3r$. These conditions suffice because $x=(h_2-h_1)/3$ and $y=(h_1-h_0)/3$. For common residue $k=0,1,2$, subtract $k$ and divide by three to get a weak composition of $r-k$ into three parts. Summing the three counts (zero for negative totals) gives $B(r)$.

If $H\le r$, every positive site stays in $T_r$. Every eligible negative site has a positive neighbour and a single step increases each height by at most two. **Every eligible site therefore lies in $T_{r+2}$.** This holds with any number of components and holes. Thus $M>n$ implies $H\ge m(n)$, and (3) proves the upper bound.

## 5. Growing two arms at exponential cost

A prescribed global order of all updates would be expensive as the interface grows. Instead we control at most nine clocks on two arms during each stage and bound the probability that exterior births get ahead of the tips. The second arm will also allow the area comparison in Section 6.

Fix an integer $L\ge2$. Define

$$
S_j=(\{0,\ldots,j\}\times\{0,1\})
\ \cup\ (\{0,1\}\times\{0,\ldots,j\}).
$$

Start with $S_1$, the stipulated diamond. At the start of stage $m=2,\ldots,L$ require $A\supseteq S_{m-1}$ and

$$
Z_m(A)=\sum_{(x,y)\in A\setminus S_{m-1}} 2^{\max(x,y)-(m-1)} < 1/2.
\tag{4}
$$

These requirements hold initially. In particular the four new sites of $S_m\setminus S_{m-1}$ are empty. Each stage lasts $\delta$.

### Exterior control

Using just the clocks outside $S_m$, run an auxiliary process with all sites in $S_m$ as permanent sources and all of $A\setminus S_m$ initially occupied. It only adds sites outside $S_m$, on a ring at a site with at least one occupied neighbour. Occupied sites are kept forever. Write $Z(t)$ for the weight of its occupied exterior sites with the weights of (4).

The total source weight is less than 16 since at most four source sites have each value of $\max(x,y)$ from 0 to $m$. A neighbour has weight at most twice the weight of a site. Summing over all six neighbours, including possible overcounts, gives a drift bound $12(Z+16)$. The process is nonexplosive by the same linear rate argument as before. Integrating the drift inequality gives

$$
\mathbb E[Z(\delta)-Z(0)]
\le (Z(0)+16)(e^{12\delta}-1)
\le \frac{33}{2}\frac{12\delta}{1-12\delta}
=\frac{9}{46}<\frac{1}{4} .
$$

One can first stop at a fixed number of births, apply the integrating factor to $Z+16$, then pass to the limit by monotone convergence. The second inequality uses $e^u\le1/(1-u)$ for $0\le u<1$.

By Markov's inequality the chance of adding less than $1/2$ in weight is at least $1/2$. On this event $Z(t)<1$ throughout the stage, so no auxiliary exterior site with $\max(x,y)\ge m-1$ is occupied. This event is independent of the current stage's clocks and marks on $S_m$, conditionally on the starting state.

Every true exterior birth needs a positive neighbour. Since the auxiliary process allows even one occupied neighbour and keeps every site of $S_m$ occupied, induction over rings gives containment of the true positives outside $S_m$ in the auxiliary set there throughout the stage. This includes any sites of future arm extensions. No assumption of attractiveness is used.

### Tip updates

Keep the corner $(0,0)$ and the four old tips $(m-1,0),(m-1,1),(0,m-1),(1,m-1)$ free of rings, counting duplicates only once. On the four new sites require one ring each, in this order,

$$
(m,0),\quad (m,1),\quad (0,m),\quad (1,m).
$$

Require all four marks to lie in the interval of length $1-p$ giving a positive reset at two positive neighbours. The time ordering has probability $1/4!$ conditional on one ring at each new site. Including the silent clocks and marks, the conditional probability of this schedule is at least

$$
e^{-9\delta}\delta^4(1-p)^4/24 .
$$

Every unpinned old site has at least four neighbours within $S_{m-1}$. On a straight arm these are the two along the arm and two across its width. Near the elbow $(1,0),(0,1),(1,1)$ each have at least four when $m-1\ge2$, and for $m=2$ the old sites are all pinned. No first loss at an unpinned old site is possible.

On the good exterior event, every exterior neighbour of a new site is negative, since it has maximum coordinate at least $m-1$. Thus the positive directions at the four rings are respectively

$$
\{2,3\},\quad \{3,4\},\quad \{4,5\},\quad \{3,4\}.
$$

The only exception is the last ring at $m=2$, where the set is $\{3,4,5\}$. Its odd start gives a positive reset. Reversing the order of the two arms here could instead give $\{2,3,4\}$ at $(2,1)$. With the stated order all four births succeed, and there is no second ring at those sites in this stage.

At the end $A\supseteq S_m$ and the weight for the next stage is at most $Z(\delta)/2<1/2$, because the reference coordinate has advanced by one. The conditional success probability is at least $b_p$, independently of the length already built. Multiplying conditional bounds gives

$$
\Pr_p(A_{(L-1)\delta}\supseteq S_L)\ge b_p^{L-1}.
\tag{5}
$$

Now each column $x=0,\ldots,L$ has at least two positives. Its topmost and bottommost positives and the negatives just above and below them give four distinct eligible sites, even if the column has gaps or extra positives. Different columns count different sites. Hence $M\ge4(L+1)$ on the event in (5). Taking $L=\lfloor n/4\rfloor$ proves the claimed strict exceedance. The same construction reaches $h_2(L,0)=2L$, so (3) has the correct exponential order for spatial reach on its parameter interval.

## 6. Why area alone does not close the gap

This comparison uses the very same process. Write $A_*=\sup_t |A_t|$. For $83/100\le p<1$, (3) and $|A_t|\le B(H)$ give $\Pr_p(A_*>n)\le\exp(-c\sqrt n)$ for sufficiently large $n$ and some $c>0$. We give the matching order of lower bound for $A_*$ at every $0<p<1$. Thus the loss in using only the quadratic capacity of a triangle is a genuine obstacle to obtaining a stronger upper exponent for $M$ by that route.

After the event in (5), keep the five clocks at the corner and four tips of $S_L$ silent for time $16L$, at cost $e^{-80L}$. The arms stay occupied by the same support check. Define

$$
K_L=\{(x,y):0\le x,y\le L,\ x+y\le L+1\}.
$$

For every site of $K_L\setminus S_L$, the neighbours in directions $3,4,5$ belong to $K_L$ and have strictly smaller rank $x+2y$. Once those three are permanently positive for the rest of the interval, a ring makes the site positive for the rest of the interval. Indeed the triple starts at an odd index, and every larger neighbourhood containing it also resets positive.

For a precise time bound, measure time from the end of the growth stages. Give sites in $S_L$ completion time zero. Recursively use the first ring after the maximum of the three predecessor times at every remaining site, even if it is already positive. The waiting increments are independent mean-one exponentials. Expose the clocks in increasing rank, so each threshold time is determined by earlier clocks and independent of the new clock. These times can be defined beyond the interval, and on completion by $16L$ all sites of $K_L$ are positive at that time.

Each completion time is the largest waiting-time sum along its predecessor paths, each with at most $2L$ increments by rank. There are at most $(L+1)^2 3^{2L}$ paths over all targets. Since a mean-one exponential has exponential moment 2 at argument $1/2$, the probability that any path takes longer than $16L$ is at most

$$
(L+1)^2 3^{2L}2^{2L}e^{-8L}
\le (144e^{-8})^L < 1/2 .
$$

This uses $(L+1)^2\le4^L$ and $e>5/2$. The waits use sites disjoint from the five silent clocks. Since $|K_L|=(L+2)(L+3)/2-2>L^2/2$, we obtain

$$
\Pr_p(A_*>L^2/2)\ \ge\ \tfrac{1}{2} e^{-80L} b_p^{L-1}.
$$

Taking $L=\lceil\sqrt{2n}\rceil$ proves the area claim for large $n$. A filled triangle alone has only a linear number of eligible sites, since away from its edges all six neighbours agree. This construction guarantees a linear interface excursion and a quadratic area excursion at exponential cost in $L$. It supplies no square-root lower bound for the original $M$.

## 7. Scope

The numerical estimate in [Panchariya and Huse, Eq. (7)](https://arxiv.org/pdf/2612.41110) and the scaling picture in their Section IV and Appendix A motivate the question. Neither is an input to the bounds. The rational endpoint $83/100$ is a sufficient condition for the certificate. There is no claim of criticality or of optimality. The existence or nonexistence of one fixed parameter satisfying both requested inequalities remains unresolved.
