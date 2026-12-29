# Detecting a zero of curvature from unmarked billiard lengths

## 1. Results and conventions

Let $K$ be a bounded convex planar table whose boundary is a regular $C^\infty$ simple closed curve containing no line segment. Orient it counterclockwise. Write $P$ for its perimeter, $s$ for arclength, $\gamma$ for the periodic unit-speed parametrization and $\kappa\ge0$ for curvature. Put

$$
 R(K)=\{\,\text{length of a closed reflected ray, allowing every iterate}\,\},
 \qquad L(K)=R(K)\cup P\mathbb N_{>0}.
$$

All lengths are total distances. A periodic polygon may cross itself and may trace a shorter orbit repeatedly. These are sets, with no multiplicity, bounce number, rotation number or primitive flag supplied. The question concerns $L$ as in [PC-13455](https://openrsi.foundation/openrsi-physics/commons/p/PC-013455/) and [De Simoi–Kaloshin–Wei, Definition 2.2](https://arxiv.org/pdf/1606.00230v3). We make no inference from equality of Laplace eigenvalues. We call a point with $\kappa=0$ a flat point, even if isolated.

**Theorem A (a spectral test for flat points).** For a set $S$ with $R(K)\subseteq S\subseteq L(K)$ the following are equivalent.

1. $K$ has a flat point.
2. There exist $x>0$, $0<a<b$ and $0<c<C$ such that for every sufficiently large integer $N$ there are at least $cN$ pairs $u_i<v_i$ in
   $S\cap[x-b/N^2,x-a/N^2]$ satisfying

$$
 cN^{-4}\le v_i-u_i\le CN^{-4},\qquad
 |v_i-v_j|\ge cN^{-3}\quad(i\ne j).
 \tag{1}
$$

When there is a flat point, one can take $x=2P$. The positive-curvature case rules out even an unbounded sequence of such scales for any fixed $x,a,b,c,C$.

In particular, if $R(B)\subseteq L(A)$ and $A$ has everywhere positive curvature, so does $B$. The tables may have different perimeters. Thus equality of the sets in the question cannot pair a table having a flat point with any everywhere positively curved table. The existential test in (1) uses only real numbers in the set.

**Theorem B (recovery at fixed winding).** If both tables have positive curvature and equal $L$, then their perimeters and $\int\kappa^{2/3}\,ds$ agree. For each fixed $p\ge1$, let $G_K(p,q)$ be the set of lengths of reflected $q$-link polygons for which the forward arclength increments in $(0,P)$ sum to $pP$. For every $\epsilon>0$,

$$
 \#\{q\in[N,2N]\cap\mathbb Z:G_A(p,q)\ne G_B(p,q)\}
       =O_{A,B,p,\epsilon}(N^\epsilon).
 \tag{2}
$$

For two real analytic boundaries of positive curvature there are **no exceptions for sufficiently large $q$**, for each fixed $p$. In the smooth case (2) recovers whole sets for most large denominators, including noncoprime labels. The same conclusion holds for equal $R$, or equality after independently adjoining any subsets of the respective perimeter multiples.

**Theorem C (pairwise rigidity for repeated curvature profiles).** Fix any nonconstant smooth $2\pi$-periodic real function $f$ of mean zero and minimum $-1$. Assume its minima at $-1$ are finite in number per period and on each side of each such minimum $f$ is locally monotone. This holds in particular for every nonconstant real analytic profile with the stated normalization. Within the class

$$
 \kappa(s)=\frac{2\pi}{P}\left(1+t f\left(\frac{2\pi m s}{P}+\phi\right)\right),
 \qquad P>0,\quad 0\le t\le1,\quad m\in\{2,4,6,\ldots\},
 \tag{3}
$$

equality of $L$ forces congruence. The result allows an unknown repetition count and includes $t=1$. No mirror symmetry, closeness or bound on $m$ is required. The phase $\phi$ is immaterial. The theorem also holds with the data alternatives in Theorem B. The profile is fixed across the comparison. This is a subclass of centrally symmetric tables.

Sections 2–4 construct the pairs in (1). Sections 5–7 exclude them for positive curvature and prove (2). Section 8 proves Theorem C. Constants below may depend on the fixed table and fixed arcs. We use $U\asymp V$ for positive quantities whose ratio is bounded above and below by positive constants.

## 2. One-turn maxima and redistribution of vertices

Allow zero increments in compact maximization problems. The deficit of a forward edge is

$$
 D(s,h)=h-|\gamma(s+h)-\gamma(s)|,\qquad 0\le h\le P .
$$

It is positive for $h>0$ by strict convexity, including $h=P$. Consequently a total deficit tending to zero forces the largest increment to tend to zero. For small $h$,

$$
 D(s,h)=\kappa(s)^2 h^3/24+O(h^4).
 \tag{4}
$$

Indeed the squared chord is the double integral of $\cos(\theta(u)-\theta(v))$ over the interval, where $\theta'=\kappa$ is the tangent angle. The quadratic cosine term gives $-\kappa(s)^2h^4/12$ in the squared chord. In particular on a fixed positive-curvature arc, splitting a short edge at its arclength midpoint gains at least a constant times $h^3$.

On such an arc use $dy=\kappa^{2/3}ds$. For $w$ the forward $y$-increment, write the deficit as $F(y,w)$. It has the smooth expansion

$$
 F(y,w)=w^3/24+b(y)w^5+O(w^6).
 \tag{5}
$$

For negative $w$ give the chord a sign by multiplying its norm by $\operatorname{sgn}(w)$, so the signed chord is $w$ times the norm of a smooth nonvanishing difference quotient. The cubic term follows from (4). The identity $F(y,w)=-F(y+w,-w)$ and constancy of the cubic coefficient eliminate the quartic term. Taylor remainders here can be differentiated in $y$ and, losing one order, in $w$.

Write $T_n$ for the maximum length of a forward one-turn inscribed $n$-gon. Use the initial point modulo $P$ and a closed simplex of increments summing to $P$. A maximum has no repeated consecutive vertex since a redundant vertex could split a nonzero edge and strictly increase length (the all-coincident polygon has length zero). Differentiation with respect to each vertex gives equality of the tangential components of the two velocities. Strict convexity places the incident and outgoing lines on the correct sides of the tangent, so this is specular reflection. Thus $T_n\in R(K)$ for $n\ge2$.

For large $n$,

$$
 P-T_n\asymp n^{-2},\qquad
 c_0 n^{-3}\le \Delta_n:=T_n-T_{n-1}\le C_0 n^{-3}.
 \tag{6}
$$

Equal arclength steps give the upper deficit bound. For the lower bound take a closed arc of positive curvature and a smaller arc inside it of fixed positive length. Every edge meeting the smaller arc is eventually contained in the larger one. Summing (4) and applying convexity of the cube to their increments gives the lower bound, since their sum is bounded below and there are at most $n$ of them. One of these edges in an $(n-1)$-maximizer has increment at least a constant times $1/n$. Splitting it proves the lower bound on $\Delta_n$. In an $n$-maximizer some two consecutive increments sum to at most $2P/n$. Deleting the middle vertex loses at most the deficit of the combined edge, giving the upper bound.

**Redistribution estimate.** Choose a fixed positive-curvature subarc. Take a block of consecutive edges of an $n$-maximizer inside it spanning a fixed smaller arc, up to endpoint errors tending to zero. Write $k$ for the number of edges and $W$ for their total $y$-increment. Then $W\asymp1$ and $k\asymp n$ by (4), convexity and the total deficit bound. The old block costs at least

$$
 W^3/(24k^2)-O(k^{-4}).
$$

In fact $w^3/24-Cw^5$ is convex for sufficiently small nonnegative $w$ and bounds $F$ from below. Apply Jensen's inequality. With the same endpoints, $k+j$ equal $y$-steps cost at most $W^3/(24(k+j)^2)+O(k^{-4})$ for any fixed integer $j$. In two identical copies of the polygon, replace this block by $k+j$ and $k-j$ steps, respectively. The total length falls by at most $O_j(n^{-4})$ because

$$
 (k+j)^{-2}+(k-j)^{-2}-2k^{-2}=O_j(k^{-4}).
 \tag{7}
$$

The estimate uses no coordinate at a flat point. In particular taking $j=1$ and keeping the two polygons separate gives

$$
 H_n:=2T_n-T_{n-1}-T_{n+1}=\Delta_n-\Delta_{n+1}\le C_1 n^{-4}.
 \tag{8}
$$

There exist a fixed integer $K_0>1$ and constants $\eta,\delta>0$ such that for every large $N$, at least $\delta N$ indices $n\in[N,K_0N]$ satisfy $H_n\ge\eta N^{-4}$. Indeed choose $K_0$ with $C_0 K_0^{-3}<c_0/2$. The sum of the $H_n$ over this interval is at least $(c_0/2)N^{-3}$ by telescoping. Choose $\eta<c_0/(4K_0)$ and use (8) on the remaining indices. This argument needs no sign assumption on individual second differences.

## 3. Two turns and the cost of pinning a vertex

Use lifted vertices $s_{i+2n}=s_i+2P$ with successive increments in $[0,P]$. In what follows all increments are small, as holds automatically at total deficit $O(n^{-2})$.

**Cutting inequality.** Put $z_i=s_{i+k}-s_i-P$ for $1<k<2n-1$. If some $z_i$ vanishes or the signs vary, the length is at most $T_k+T_{2n-k}$. When $z_i=0$, cut at the two occurrences of that vertex separated by exactly one turn. Otherwise take consecutive indices where the sign changes. For instance, for $z_i>0>z_{i+1}$ put

$$
 a=s_i,\quad b=s_{i+1},\quad d=s_{i+k+1}-P,\quad e=s_{i+k}-P .
$$

Now $a<e\le d<b$. Swap the heads of the edges $(a,b),(e,d)$ to get $(a,d),(e,b)$. The new chords are diagonals of the convex quadrilateral in cyclic order $a,e,d,b$. The triangle inequality through their intersection shows that the total length does not decrease. Coincident vertices follow by continuity. The complementary sign change interchanges the two strands. Following the two old chains between the cuts and closing by these swapped chords gives one-turn polygons of $k$ and $2n-k$ links. Indeed the chain $s_{i+1},\ldots,s_{i+k}$ closes at $s_{i+1}+P$ and the other closes at $s_{i+k+1}+P$. All new increments are nonnegative and bounded by the larger old increment.

For $k=n$, $z_{i+n}=-z_i$. Thus **every** such two-turn polygon has length at most $2T_n$, attained by doubling the one-turn maximizer.

**Flat pin lemma.** Fix a flat point at $s=0$. For any fixed $D_0>0$, every two-turn $2n$-gon of length at least $2T_n-D_0 n^{-4}$ has, for all sufficiently large $n$, strictly positive increments and no vertex at the flat point.

*Proof.* By (6) the total deficit is $O(n^{-2})$. For any chosen vertex, deleting it must lose at least $c_2 n^{-3}$. To see this, after deletion the mesh still tends to zero. In a fixed positive-curvature arc there remains an edge of arclength at least $c_3/n$ that is entirely in that arc, by covering a smaller subarc. Splitting this edge gains at least $c_4 n^{-3}$. The result has $2n$ links and is bounded above by $2T_n$ by cutting. The original shortfall is at most $D_0n^{-4}$, giving the claimed deletion loss. This already excludes zero steps.

Suppose there is a vertex at $0$. Denote its two incident arc lengths by $h_-,h_+$, let $d=\min(h_-,h_+)$, and let $\alpha,\beta$ be the acute angles made by the incoming and outgoing directions with the forward tangent, on opposite sides. They tend uniformly to zero. Put $M=\max(\alpha,\beta)$. No reflection condition at this vertex is assumed. If the chord lengths are $l_-,l_+$, the loss on deletion is

$$
 \frac{2l_-l_+(1-\cos(\alpha+\beta))}
 {l_-+l_++|\gamma(h_+)-\gamma(-h_-)|}
 \le C d M^2 .
$$

Consequently $d M^2\ge c_5 n^{-3}$.

In Cartesian coordinates based on the tangent and inward normal, write the boundary locally as $(u,g(u))$ with $g(0)=g'(0)=0$. If $\kappa''(0)>0$, then $\kappa(s)\asymp s^2$ nearby and $|g(u)|\le C |u|^4$. In this case also $d\le C n^{-2/7}$. Indeed an edge of arclength $h$ starting at this point on either side has deficit at least $c h^7$. In the double integral for $h^2-\text{chord}^2$, the first and last quarters of the arc have tangent angles separated by at least $c h^3$. Integrating $1-\cos$ there and dividing by at most $2h$ proves the bound. Apply the total deficit estimate. In the remaining case $\kappa''(0)=0$, nonnegativity gives $\kappa'(0)=\kappa'''(0)=0$, so $\kappa(s)=O(s^4)$ and $|g(u)|\le C |u|^6$. The graph bounds also follow from $g''=\kappa(1+g'^2)^{3/2}$. Write $j=2$ in the first case and $j=4$ in the second, so $|g(u)|\le C|u|^{j+2}$.

Let $V(u)$ be the sum of the distances from $(u,0)$ to the two fixed neighbors. Choose $|u|=d n^{-3/8}$ with sign making $uV'(0)\ge0$. We claim

$$
 V(u)-V(0)\ge c_6 M^2 u^2/d .
 \tag{9}
$$

If the smaller angle is at most $M/2$, then $|V'(0)|=|\cos\alpha-\cos\beta|\ge cM^2$ and convexity suffices. Otherwise the neighbor on the shorter arc has chord length comparable to $d$ and normal coordinate of absolute value at least $c d M$. Its distance function along the tangent has second derivative equal to the square of that coordinate divided by the cube of the distance. Hence $V''\ge cM^2/d$ throughout the displacement, proving (9).

Returning from $(u,0)$ to the boundary loses at most $CM|g(u)|$ by the supporting-plane inequality for each distance function. Indeed their normal derivatives at $(u,0)$ are $O(M)$ since the distances stay comparable to their original values. Relative to the right side of (9) this error is bounded by

$$
 C\frac{d |u|^j}{M}
 \le C n^{3/2-3j/8}d^{j+3/2}=o(1).
 \tag{10}
$$

For $j=2$ the bound is $O(n^{-1/4})$ by $d=O(n^{-2/7})$. For $j=4$ it is $O(d^{11/2})$. The displacement preserves order because $|u|=o(d)$. It increases the total length by at least $c d M^2 n^{-3/4}\ge c' n^{-15/4}$, larger than $D_0 n^{-4}$ for large $n$. This contradicts the cutting bound. The proof includes infinite-order zeros and nonisolated zeros. $\square$

## 4. Producing distinct reflected lengths

Start with the double of a one-turn maximizer. The flat pin lemma shows that no vertex lies at $0$ modulo $P$. Label the first vertex after the cut as $s_0$. Each open lap $(0,P)$ and $(P,2P)$ contains exactly $n$ vertices. Choose a positive-curvature block away from the cut at $0$ and apply (7) with $j=2$, adding two steps on the first lap and removing two on the second. This gives a trial polygon of length at least $2T_n-D_0 n^{-4}$ for a fixed $D_0$. Maximize length over the closed sector

$$
 0\le s_0\le\cdots\le s_{n+1}\le P\le s_{n+2}\le\cdots
 \le s_{2n-1}\le2P,\qquad s_{2n}=s_0+2P,
$$

with all increments in $[0,P]$. Both copies of the chosen block have their endpoints strictly inside their respective laps. Hence the trial lies in this compact sector, with $n+2$ vertices on the first lap and $n-2$ on the second. By the flat pin lemma, at any maximum all ordering and cut inequalities are strict. The upper increment bounds are inactive by the small mesh. Thus unconstrained stationarity at every vertex gives an actual reflected orbit of length $U_n$.

At this maximum $z_0<0$ for $k=n+1$ since $s_{n+1}<P<s_0+P$. The mean of $z_i$ over $2n$ consecutive indices is $P/n>0$ since each step occurs $n+1$ times. The cutting inequality gives $U_n\le T_{n-1}+T_{n+1}$, so

$$
 H_n\le 2T_n-U_n\le D_0 n^{-4}.
 \tag{11}
$$

In particular the indices selected after (8) give lengths strictly below the doubled maxima. The imbalance also excludes a multiple traversal of a shorter closed ray by the sector maximum. An iterate count must divide the total winding two, and a double traversal would put equally many vertices on each lap. Possible coincidences with lengths of unrelated rays do not affect the argument. Use $v_i=2T_n$, $u_i=U_n$ for these indices. Equations (6), (8) and (11) supply the window, separation and cardinality in (1), with $x=2P$ and constants adjusted for $N\le n\le K_0N$. This proves the forward implication of Theorem A.

## 5. Bounded periods and bounded lengths

For a bounded set $E\subset\mathbb R$ let $\mathcal N_r(E)$ be the minimum number of intervals of length $r$ covering it. Say that $E$ has upper box dimension zero if $\mathcal N_r(E)=O_\epsilon(r^{-\epsilon})$ for every $\epsilon>0$ as $r\downarrow0$, including the empty case.

**Bounded periods.** For every fixed $Q$, reflected lengths with at most $Q$ links form a set of upper box dimension zero, even if the critical sets are degenerate. First, for fixed $q$ the adjacent chord lengths of genuine closed $q$-link trajectories are bounded away from zero. Otherwise one chord tends to zero along a sequence. Reverse each trajectory if necessary so that its short chord has small forward arclength. Its direction approaches the forward tangent at its arrival point. Reflection implies the next chord also approaches that tangent, hence its forward increment tends to zero. Here strict convexity excludes any other point on the tangent, and a forward increment tending to $P$ would yield the backward tangent. After $q$ steps this contradicts a total increment of at least $P$.

Thus for each $q$ the vertices lie in a compact subset of the configuration torus away from consecutive diagonals. Length is a smooth scalar function in a neighborhood of this subset and each trajectory is critical. Use finitely many coordinate boxes whose closures stay in this neighborhood. The rank-zero case of the quantitative Morse–Sard theorem gives upper box dimension at most $q/k$ for the critical values on each box for every positive integer $k$ [Burguet, Theorem 1.1](https://www.numdam.org/item/10.1016/j.crma.2011.01.019.pdf#page=2).

For clarity, the scalar argument uses only the algebraic parametrization lemma (ibid., Lemma 2.2, also [Binyamini–Novikov, Theorem 1](https://arxiv.org/pdf/2009.02082v1#page=1) with $r=1$). Subdivide a box into $O(h^{-q})$ cubes of side at most $h$ and rescale each to unit size. A degree $k-1$ Taylor polynomial approximates the rescaled function and its first derivatives with error $O_k(h^k)$ for $k\ge2$. Every critical point is in the semialgebraic region where the polynomial gradient has norm at most $C_k h^k$. Its complexity is bounded in terms of $q,k$. The lemma covers it by a bounded number of images of unit cubes under maps with bounded first derivatives, also allowing points. On each parameter cube the polynomial composition oscillates by $O_k(h^k)$. The critical values are therefore covered at scale $O_k(h^k)$ by $O_k(h^{-q})$ intervals. Let $k$ increase. This uses an upper covering estimate, which would not follow from measure zero alone.

For an analytic boundary the fixed-$q$ set is finite. The length function is real analytic in charts avoiding adjacent coincidences. The [Łojasiewicz gradient inequality, Colding–Minicozzi (0.2)](https://arxiv.org/pdf/1402.5087v3#page=2) bounds $|F(x)-F(z)|^\beta$ by $C|\nabla F(x)|$ near each critical point $z$ of that function (here denoted by $F$), for some $0<\beta<1$. Hence all critical points there have the same value. The closure of the trajectory configurations consists of critical points away from the diagonals, and a finite subcover suffices.

**Concentration at perimeter multiples.** Suppose every curvature zero is isolated and the curvature is monotone on each side sufficiently near it. Positive curvature everywhere is allowed. For a sequence with bounded length and link counts tending to infinity, the largest forward increment tends to zero after suitable reversal. Here are details to exclude a nongrazing portion.

If there were chords bounded below in length, start each trajectory on such a chord, extend it periodically and extract a limiting sequence of vertices by compactness and a diagonal subsequence. Every fixed finite prefix has length bounded by the original common bound once the link count exceeds the prefix size. A nonzero limiting chord has transverse incidence by strict convexity. Its reflection cannot be the limit of collapsing chords, whose directions would be tangent. Induction gives an infinite forward reflected path of finite total length, so its vertices converge to a boundary point.

In a short local arclength chart, all sufficiently late edges of that path must travel in the same arclength direction, since the tangential component of their unit velocities is preserved at a reflection and its absolute value tends to one. Use that direction as increasing arclength, with the limit at zero. If the limiting curvature is positive, successive steps $h,h'$ satisfy $h'=h+O(h^2)$. Indeed both adjacent angles at the common vertex are $\kappa h/2+O(h^2)$ and $\kappa h'/2+O((h')^2)$ with $\kappa$ evaluated there. Thus $|\log(h'/h)|\le C h$, impossible for summable steps tending to zero. Summability follows from chord and arc comparability.

At a zero, curvature is nonincreasing towards the limit. Suppose $h'<h$. Relative to the tangent at the common vertex $s$, the incoming and outgoing unsigned chord angles are the arguments of the averages, for $0\le t\le1$, of

$$
 \exp\left(i\int_{s-th}^{s}\kappa(v)\,dv\right),
 \qquad
 \exp\left(i\int_s^{s+th'}\kappa(v)\,dv\right),
$$

respectively, using positive turning magnitude. The first phases are strictly larger for $t>0$, by monotonicity and positivity before the limit. All are in $[0,\pi/4)$ late enough. Increasing those phases increases the averaged sine and decreases the averaged cosine, contradicting reflection. Hence steps cannot decrease there either. This excludes the limiting path.

All chords therefore shrink uniformly. The signs of the tangential components now force the same orientation around the whole polygon, and we choose the forward one. The sum of forward arcs is $pP$ with integer $p\ge1$ bounded because chord-to-arc ratios tend uniformly to one. The length differs from $pP$ by $o(1)$.

It follows that the set of $x>0$ for which **every** bounded open neighborhood of $x$ meets $S$ in a set of positive upper box dimension is precisely $P\mathbb N_{>0}$. Away from the multiples one may choose a neighborhood with compact closure avoiding them, so only bounded periods occur. At $jP$, use $jT_n$ for $N\le n\le2N$ in (6). These give at least $N$ points separated by a constant times $N^{-3}$ in any fixed neighborhood for all large $N$. This recovers $P$ under the hypotheses of this concentration argument. We impose no such hypothesis on the flat table in Theorem A.

## 6. The scale of a positive-curvature band

Assume $\kappa>0$ everywhere. Let $Y=\int_0^P\kappa^{2/3}\,ds$ and use (5) globally with $y$ of period $Y$. For each fixed $p$, every length in $G_K(p,q)$ has the common expansion

$$
 pP-\frac{(pY)^3}{24q^2}
     -\frac{(pY)^5\bar b}{q^4}+O_p(q^{-5}),\qquad
 \bar b=Y^{-1}\int_0^Y b(y)\,dy .
 \tag{12}
$$

Here and below the error is uniform over the trajectories. Their lengths are bounded by $pP$. By Section 5 they have small forward steps for large $q$ since reversal changes $p$ to $q-p$. From the angle estimate there, summing the logarithmic ratio inequality over total arc $pP$ gives step comparability with $1/q$, also in the $y$ coordinate. Write $w_i=y_{i+1}-y_i$ on the lift and $w_* = pY/q$.

Stationarity of total deficit at $y_i$ gives

$$
 F_w(y_i,w_i)-F_w(y_{i-1},w_{i-1})=F_y(y_i,w_i)=O_p(q^{-5}).
$$

Hence all the $F_w$ differ by $O_p(q^{-4})$. Since $F_w=w^2/8+O(w^4)$, all $w_i=w_*+O_p(q^{-3})$. In the cubic sum the linear term about $w_*$ cancels, leaving an error $O_p(q^{-6})$ in the sum. For the quintic term, replace $w_i^5$ by $w_*^4 w_i$ at a total cost $O_p(q^{-6})$, and use $\sum b(y_i)w_i=pY\bar b+O_p(q^{-1})$. The remaining Taylor errors sum to $O_p(q^{-5})$. Subtracting from $pP$ proves (12).

**End of Theorem A.** Fix a proposed window with endpoint $x$. If $x$ is not a perimeter multiple, only bounded periods occur there eventually. If $x=pP$, all lengths sufficiently close to but below $x$ are from bounded periods or from $G_K(p,q)$ with $q$ large. This uniform alternative follows by contradiction from the bounded-length concentration argument, taking a neighborhood excluding the other multiples. The perimeter multiples themselves miss the window for large $N$.

In the second case (12) forces $q\asymp N$ in the window for the large periods. Within a single $q$ the diameter is $O(N^{-5})$. Distinct $q$ bands there have separation at least a constant times $N^{-3}$ by the leading term in (12). Neither can give a pair in (1). So in both cases every pair needs at least one length from the same fixed bounded-period set. These chosen lengths are separated by at least $(c/2)N^{-3}$ for large $N$ because the upper endpoints are separated and the pair gaps are $O(N^{-4})$. Section 5 permits only $O_\epsilon(N^\epsilon)$ such points for every $\epsilon>0$. This contradicts the linear count and proves Theorem A. $\square$

## 7. Recovering bands from unmarked sets

Under Theorem B's hypotheses, Section 5 gives a common $P$. Use $T_n$ of table $B$ as probes near $P$, for $N\le n\le2N$. They are separated by at least a constant times $N^{-3}$. By the bounded-period estimate, all except $O_\epsilon(N^\epsilon)$ of them are realized in $A$ by a large-period one-turn orbit. As in Section 6, (12) implies that its link count $q$ satisfies

$$
 q=\lambda n+O(N^{-1}),\qquad
 \lambda=(Y_A/Y_B)^{3/2}.
$$

Indeed $q\asymp N$ and the difference of the two leading deficits is $O(N^{-4})$. For every large $N$ there are consecutive nonexceptional $n,n+1$ since one may take $\epsilon<1$. Subtracting their counts shows that the distance of $\lambda$ to an integer tends to zero. Exchanging the tables makes $1/\lambda$ an integer too. Hence $Y_A=Y_B$.

Now fix $p$. The bands of both tables lie within $O_p(N^{-4})$ of the **same** centers $pP-(pY)^3/(24q^2)$ for $q\in[N,2N]$. For a length from such a band in either table, the other table can realize it at large period only with winding $p$ and link count comparable to $N$, hence with exactly the same $q$ by the $N^{-3}$ separation of distinct centers. If the sets for that $q$ differ, a length in their symmetric difference must therefore belong to one of the two bounded-period sets. Choosing one such length per exceptional $q$ again gives separation at least a constant times $N^{-3}$. Section 5 yields (2). For analytic boundaries, the two bounded-period sets are finite. For all large $N$ the shrinking bands strictly below $pP$ avoid that finite union altogether. $\square$

In particular, any asymptotic expansions of the one-turn maxima in inverse powers of $q$ must agree coefficient by coefficient. A first unequal coefficient would force unequal maxima for all sufficiently large $q$, contrary to (2) with $p=1$. For the classical expansions and the possible interference of other windings near $P$, see [Vig, Sections 3.3–3.4, especially pp. 20–22](https://arxiv.org/pdf/2310.05426v3#page=20). The argument above allows that interference by discarding a subpolynomial number of indices per dyadic interval. It does not address cancellations in the wave trace.

This reasoning neither labels all periodic orbits nor equates the maximal marked spectrum at all rational rotations. Coincidence of asymptotic invariants by itself would not suffice for general rigidity, as illustrated by [Buhovsky–Kaloshin, Theorem 1](https://arxiv.org/pdf/1801.00952v1).

## 8. Rigidity for a fixed curvature profile

We prove Theorem C. Shift arclength to take $\phi=0$. Integrating the prescribed curvature gives an increasing tangent angle with total change $2\pi$. It is strictly increasing even at $t=1$ because the zeros are isolated. After each arc of length $P/m$ the unit tangent rotates by $2\pi/m$. Thus the integral of the unit tangent around the curve vanishes by summing rotated copies, and the resulting unit-speed curve closes smoothly. In every direction the linear projection has just one maximum and one minimum on the parameter circle, as follows from the strictly increasing tangent angle. Each parameter point is therefore a unique supporting point in its outward normal direction. This proves embeddedness and strict convexity, and the repeated arcs give rotational symmetry of order at least $m$. In particular the center of symmetry exists since $m$ is even.

Section 5 recovers $P$ throughout (3). Theorem A recognizes exactly the endpoint $t=1$. For $t<1$, Theorem B recovers

$$
 Y=P(2\pi/P)^{2/3}\frac1{2\pi}\int_0^{2\pi}(1+t f(v))^{2/3}\,dv .
$$

The average is strictly concave as a function of $t$ on $[0,1)$, with derivative zero at zero by the mean condition. Hence it is strictly decreasing and determines $t$. At $t=0$ there is only the circle of the given perimeter.

For $0<t\le1$ we show that the centered inradius is strictly increasing with $m$ at fixed $P,t,f$. It is determined by the smallest length in $S$, which equals four times this inradius by [Ghomi, Theorem 1.2 and Corollary 1.3](https://ghomi.math.gatech.edu/Papers/billiards.pdf#page=2). Indeed a maximal disk can be centered by averaging with its opposite, antipodal tangencies give the bouncing ball, and the perimeter is larger than four radii (the two arcs between the tangencies are each strictly longer than their chord).

Here is also a direct verification of the lower bound in this planar setting. For vertices $x_i$, outward unit normals $\nu_i$ and unit outgoing velocities $v_i$, reflection gives $v_{i-1}-v_i=|v_{i-1}-v_i|\nu_i$. With the center at zero and inradius $r$,

$$
 \ell=\sum_i x_i\cdot(v_{i-1}-v_i)\ge r\sum_i|v_{i-1}-v_i|\ge4r.
$$

For the last inequality the velocities have zero in their convex hull by closure with positive edge lengths. Their circularly ordered distinct directions have gaps $\delta_i\le\pi$, so the polygon in circular order has length $\sum 2\sin(\delta_i/2)\ge (2/\pi)\sum\delta_i=4$, including the doubled segment case. Any closed tour through the directions has at least this length. Its variation projected onto each line is at least twice the range, attained by the circularly ordered polygon, and integrating the variation over direction angles from $0$ to $\pi$ gives twice the length.

To compare repetition counts, choose the initial outward normal at angle zero, put $R=P/(2\pi)$ and set

$$
 A(v)=\int_0^v(1+t f(u))\,du .
$$

First let $0<t<1$. At arclength $s=Rv/m$ the outward normal angle is $\theta=A(v)/m$. Write the centered support function as $h_m(\theta)=H_m(m\theta)$ with $H_m$ of period $2\pi$. The radius of curvature equals $h_m+h_m''$, obtained by differentiating the supporting point $h_m\nu+h_m'\nu'$ in normal angle. The shift $A(v+2\pi)=A(v)+2\pi$ gives a common periodic right-hand side for all repetition counts.

$$
 H_m+m^2 H_m''=g,\qquad
 g(w)=\frac{R}{1+t f(A^{-1}(w))}.
$$

For an even integer $l>m$ the inverse of $1+l^2\partial_w^2$ on the $2\pi$-periodic circle is convolution (ordinary integral) with the periodized kernel

$$
 K_l(w)=\frac{\cos((\pi-|w|)/l)}{2l\sin(\pi/l)},\qquad -\pi\le w\le\pi .
$$

Indeed the derivative jump at zero is $1/l^2$, derivatives match at $\pm\pi$ and the homogeneous equation has no nonzero $2\pi$-periodic solution. The kernel is positive almost everywhere and has integral one. Applying this inverse to $g=(m^2/l^2)(1+l^2\partial_w^2)H_m+(1-m^2/l^2)H_m$ gives

$$
 H_l=\frac{m^2}{l^2}H_m+
       \left(1-\frac{m^2}{l^2}\right)K_l*H_m.
 \tag{13}
$$

This identity persists at $t=1$ by uniform convergence. For each fixed repetition count the integrated tangent converges uniformly, hence so does the parametrized curve starting at the origin. Its symmetry center is the arclength centroid, which converges as well. Taking maxima of scalar projections gives uniform convergence of the centered support functions. This passage uses no division by curvature at a zero.

For $t>0$ the support is nonconstant, since a centered circle has constant curvature. At every argument $K_l*H_m$ is strictly above $\min H_m$, and compactness makes the inequality uniform. Equation (13) implies $\min H_l>\min H_m$. This recovers the even count from the smallest length. Integrating the recovered curvature now determines the curve up to a rigid motion. $\square$

For example, one may take $f(v)=-\cos v$. For an analytic example without mirror symmetry, divide $\cos v+\tfrac14\sin(2v)$ by the absolute value of its minimum. The first harmonic would force a reflection center at $0$ modulo $\pi$, which the second forbids. A reflection of the curve would reverse arclength about some center and preserve curvature. Both examples include the flat endpoint.

## 9. Scope and precedence

The question for two arbitrary unknown tables remains open here. In particular we do not reconstruct an unknown profile in (3), or distinguish all tables within either curvature class.

[Bo Chen's Commons submission #11207](https://github.com/OpenRSI-Foundation/physics-commons/issues/11207) addresses ellipse recognition in PC-10300. Its [fixed proof module, §§1 and 4](https://github.com/bochencs/pc10300-unmarked-length-spectrum-ellipse-determination/blob/265a62313edd0801969c8b278b55733c0d7e4786/modules/ELLIPSES-10300.md) also states a flat-point exclusion for an ellipse target and mentions one-turn maxima, doubles and two-turn lengths. We give that statement and choice of probes precedence. The linked flat-point file is absent from the [pinned tree](https://github.com/bochencs/pc10300-unmarked-length-spectrum-ellipse-determination/tree/265a62313edd0801969c8b278b55733c0d7e4786). We do not assume that exclusion, its missing proof, or the ellipse classification. Our results are the quantitative criterion (1) against **every** smooth positive-curvature reference, the recovery (2) in the presence of bounded-period accumulation, and the class (3). No priority claim is made for individual variational techniques or for the usual grazing expansion.
