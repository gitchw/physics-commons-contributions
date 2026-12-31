# Dimension loss and the zero-intensity limit for three-dimensional Brownian loop-catchers

## 1. Statement

Let B be the open unit ball in three dimensions. Write R for the range of Brownian motion W with generator ½Δ from 0 through its first exit time τ. Fix λ in [0,1]. Let K = K(λ) be the random connected compact set of [PC]. It lies in the closed ball, contains 0 and meets the boundary in one point. Independently of K take a Poisson soup of intensity λμ in B. Here μ is the image under forgetting the time origin of

    ∫_B dz ∫_0^∞ (dt/t) p_B(t,z,z) P^{B,t}_{z,z} ,

with killed heat kernel and probability bridge. Take the closure of the union of K and just the loops that meet K directly. Denote it by D. The recovery hypothesis says that D has the law of R. See [CLS], Section 2.2 and Theorem 1.2.

**Theorem.** There are absolute constants c,C > 0 and λ₀ in (0,exp(−e)) with the following properties. Write X(λ) = dim_H K(λ).

1. For each fixed 0 < λ ≤ 1, almost surely

       X(λ) ≤ 2 − c λ^15.

2. For each fixed 0 < λ ≤ λ₀, almost surely

       X(λ) ≥ 2 − C log log(1/λ) / log(1/λ).

At zero X(0) = 2 almost surely. Thus the essential infimum and essential supremum of X(λ) both converge to 2 at zero. Equivalently the essential supremum of |X(λ) − 2| tends to zero. The powers and constants are not claimed sharp. All logs are natural except explicit log₂ and entropy in bits. Constants in estimates may change from line to line.

This rules out the dimension-two plateau on [0,1) raised in [Cai], Section 1.5. It leaves open whether X(λ) is deterministic in the interior and whether the required continuous function exists. There is no comparison of sample paths at different intensities. The result concerns the original compact set.

### How the recovery identity is used

After sampling K and the soup, one can sample a full Brownian path conditionally on having stopped range D, using the regular conditional distribution given the range. The marginal is Brownian motion. The stopped range map is Borel, and path space and compact-set space are standard Borel spaces. This argument also works with a finite list of soups sampled independently of one another and of the same K. Each resulting path has the Brownian marginal. Independence of these paths is never needed.

For the lower bound, a Brownian range has many separated points at most scales around every interior point. If large loops miss that neighborhood, these witnesses must be close to K. Repeated decorations help control the exceptional scales simultaneously in space.

For the upper bound, suppose K carries a measure of dimension close to two. On many scales around points of that measure, K is thick enough to catch a loop but leaves space for a ball disjoint from K. An attached loop can visit this ball. Such visits leave gaps in the Brownian times representing K. A return estimate places enough gaps close to the times under consideration to force a loss of entropy.

## 2. Two loop estimates

Write B(x,r) for an open Euclidean ball. Closed balls work as targets below.

### 2.1. Large loops

For all a,d > 0,

    μ{loops meeting B(x,a) of diameter ≥ d} ≤ C [(a/d)^3 + a/d].       (1)

Indeed, the killed bridge measure including its kernel equals the free bridge measure including its kernel restricted to paths staying in B. Use the free measure for an upper bound. For duration u² the root integral of the hitting indicator is the volume V of the a-neighborhood of a translated free bridge rooted at zero. Its L² norm is at most C(a³ + a u²). Subdivide the time interval into at most 1 + u²/a² pieces of length at most a², covering the neighborhood for each piece by a ball of radius a plus its oscillation. Each oscillation has sixth moment at most C a⁶ by the representation W(s) − (s/u²) W(u²) and the Brownian maximal inequality. Sum the L² bounds. The same representation and the reflection principle give a diameter tail C exp(−c d²/u²). By Cauchy–Schwarz, the required integral is bounded by

    C ∫_0^∞ [(a/u)^3 + a/u] exp(−c d²/u²) du/u ,

which proves (1). Forgetting the root does not change the integral of these invariant events.

### 2.2. Catching a loop from a hole

Suppose B(x,6r) lies in B, and a compact subset F of K in the closed ball of radius 2r about x carries a probability σ satisfying

    σ(B(z,v)) ≤ L (v/r)^(3/2)       for all z and v > 0.             (2)

If |y−x| ≤ r and dist(y,K) ≥ 2δr, where 0 < δ < 1/4, then the μ-mass of loops hitting F and visiting B(y,δr/2) is at least b(L,δ) > 0.

To see this, translate and rescale to x = 0 and r = 1. Brownian scaling preserves the given loop measure, as is also seen by cancellation of the spatial Jacobian and the kernel scaling. Keep bridges in the ball U of radius 5, with roots in B(y,δ/2) and durations in [3,4]. For Brownian motion from such a root z, killed on leaving U, let f_ε be σ mollified by a probability density supported in a ball of radius ε < 1/4. Put

    Z = ∫_1^2 f_ε(W(s)) 1{s < τ_U} ds.

The transition density on the relevant compact interior region at times 1 through 2 is bounded above and bounded away from zero. Hence E Z ≥ c. Also E Z² ≤ C(L) by ordering the two times, bounding the first density from above and integrating the second against the free Green kernel 1/(2π|w−v|). Indeed the mollified measures still satisfy (2), so summing over dyadic distances gives uniformly bounded potential. Cauchy–Schwarz and then decreasing ε to zero give a uniform positive probability of hitting F in [1,2] before exit. Here one uses continuity and compactness of the stopped path, with F separated from the killing boundary. At the hitting time the remaining killed transition density back to z is bounded below for remaining times in [1,3]. The strong Markov property at the first hit after time 1 therefore lower bounds the unnormalized returning bridge mass. Integrating roots and durations proves the assertion. In particular the conditional probability of at least one such loop is at least

    1 − exp(−λ b) ≥ λ (1 − exp(−b)).                                (3)

## 3. Lower bound near zero

Let q be a sufficiently large integer, l = log q, M = ceil(20 l), r_j = q^(−j) for j ≥ 1. All assertions below are for fixed q. A bound on upper frequency refers to the limsup of counts among the first N indices divided by N.

### 3.1. Rich scales of Brownian motion

Almost surely for every point x of R inside B, apart from a set of indices of upper frequency at most 2/(M l), the range in B(x,r_j/3) contains at least

    m = floor(c₀ q² / l⁷)

points separated by more than 10 r_j/q. Here c₀ > 0 is absolute. We give the uniformity argument because exceptional points of a Brownian range may matter for K.

Use h = l^(−4). For deterministic time g ≥ 0, consider the disjoint forward time intervals, expressed relative to g,

    I_j = [h r_j²/2, h r_j²].

Partition each into ceil(1000 l³) equal blocks. Within a block sample at spacing L₀ r_j²/q² starting at the block's left endpoint. The number n of samples is at least c q²/(L₀ l⁷). The expected number of pairs within 10 r_j/q of each other is at most

    C n L₀^(−3/2) ∑_{k≥1} k^(−3/2) ≤ n/4

by the three-dimensional Gaussian density, taking L₀ a sufficiently large fixed constant. With probability at least 1/2 there are at most n/2 close pairs. Deleting one endpoint of every remaining close pair leaves at least n/2 separated points. Choose c₀ accordingly. These tests involve only increments internal to each block. The chance that no block succeeds at scale j is at most 2^(−ceil(1000 l³)), independently over j. Thus the chance of more than N/(M l) such failures among the first N scales is at most

    2^N 2^(−ceil(1000 l³) N/(M l)).

We also need the locations of these blocks relative to W(g). On [h r_(k+1)²,h r_k²] relative to g let Z_k be the oscillation divided by √h r_k. These variables are independent, with E exp(c Z_k²) ≤ C, by the reflection principle. The displacement supremum on [0,h r_j²] divided by √h r_j is bounded by

    Y_j = ∑_{k≥j} q^(j−k) Z_k.

This follows by joining the adjacent intervals down to time zero. Weighted Cauchy–Schwarz gives

    ∑_{j=1}^N Y_j² ≤ C [∑_{k=1}^N Z_k² + ∑_{k>N} q^(N−k) Z_k²].

The right side has an exponential moment at a fixed positive parameter bounded by exp(C' N), using independence and convexity for the tail weights. Consequently the probability of more than N/(M l) indices with displacement supremum greater than r_j/8 is at most exp(C' N − c N l³/M).

Since M ≤ 21 l, both exponential bounds are at most exp(−4 N l) for sufficiently large q. They are summable over N even after a union bound on a time grid of mesh q^(−3N) in any fixed bounded interval, for q large enough. Almost surely the conclusions hold eventually for every grid time, on each integer horizon. We use the elementary Brownian Hölder bound of every order 0 < α < 1/2 on compact intervals. It follows by bounding all dyadic neighboring increments by a random constant times 2^(−αk) at level k, using Gaussian tails and summing, then chaining. For any t < τ use the neighboring grid time g ≤ t. The order 2/5 gives |W(t)−W(g)| ≤ r_N/8 eventually. For j larger than a fixed cutoff depending on t, the blocks lie before τ. Thus the two tests imply the claimed packing at W(t), since 1/8 + 1/8 < 1/3. Every interior point of R has such a t. This establishes the assertion simultaneously, including for points chosen after seeing the path.

### 3.2. Controlling many scales with the same soup

Assume 0 ≤ λ ≤ q^(−5). Use M = ceil(20 l) independent soups with this intensity and the same K. Call scale j spoiled for a soup at x if any loop in that soup meets B(x,r_j) and has diameter at least r_j/q. Count even loops that miss K.

Almost surely for every x in the closed unit ball, the upper frequency of scales spoiled in **all** M soups is at most 1/l. For a fixed grid point z, enlarge the test balls to radius 2r_j. For a single loop let f count its enlarged tests passed among j = 1,...,N. If it passes at least k tests and the last index is j, its diameter is at least q^(k−2) r_j. By (1),

    μ{f ≥ k} ≤ C N [q^(3(2−k)) + q^(2−k)].

Thus for θ = l/2,

    ∫ (exp(θ f) − 1) dμ
       ≤ ∑_{k≥1} q^(k/2) μ{f ≥ k} ≤ C N q^(7/2).

The two series have ratios q^(−5/2) and q^(−1/2). The Poisson exponential formula now bounds the probability that a single soup spoils at least N/l enlarged tests by

    exp(−N/2 + C N q^(−3/2)) ≤ exp(−N/4).

Indeed the number spoiled is at most the sum of f over its loops. If at least N/l indices are spoiled in all soups, every soup spoils at least that many. Independence gives exp(−MN/4). A grid of at most C q^(3N) points covering the closed unit ball to distance r_N suffices, since enlargement absorbs this shift. The union bound is summable, proving the assertion. In particular we have charged the possibility that a single loop accounts for a long string of spoiled scales.

### 3.3. From the ranges to K

Use the recovered paths in Section 1. Summing the bounds of Section 3.1 over the M paths costs upper frequency at most 2/l, regardless of their dependence.

At each x in K inside B, outside a set of indices of upper frequency at most 3/l, all Brownian packings hold and some soup is unspoiled there. Take the packing from that soup's range. Each witness lies within distance r_j/q of K. Indeed approximating points in the defining union eventually belong to B(x,r_j), and every contributing loop there is smaller than r_j/q and hits K. Compactness gives the same distance bound in the closure. Therefore

    K ∩ B(x,r_j/2) has m points separated by more than 8 r_j/q.       (4)

### 3.4. A branching argument for Hausdorff dimension

Start at 0 at a sufficiently fine fixed level j₀. At level j with center z in K, if there are m points of K in B(z,r_j) separated by more than 8 r_(j+1), use any such m as child centers with equal weights. Otherwise give the single child center z all the weight. Continue. All centers and limits are in the interior of B by the geometric displacement bound. An infinite branch converges to a point x of K. When a node has only one child, the distance from its center to x is at most r_(j+1)/(1−1/q) < r_j/2. Thus (4) must fail at x at every such node. The lower frequency of branching is at least 1−3/l on every branch.

Limits on branches that split at j are separated by at least

    [8 − 2/(1−1/q)] r_(j+1) > 5 r_(j+1).

For any ε > 0, some positive mass of branches has at least (1−3/l−ε)N branching steps through level N for every N beyond a common cutoff. This follows by a countable union over cutoffs. Restrict the branch probability to this set and push it to K. A ball of radius r_(N+1) meets at most one cylinder through the choices at level N, and if it meets one in the restriction, the mass is at most m^(−(1−3/l−ε)N). Interpolating between scales costs a fixed factor. Summing the mass bounds over any cover and letting ε decrease to zero gives

    dim_H K ≥ (1−3/l) log(m)/l ≥ 2 − C log(l)/l.

Choosing q = floor(λ^(−1/5)) proves the lower bound. At λ = 0 take countably many q tending to infinity. The Brownian Hölder bound gives dimension at most two for R and hence for K at every fixed λ.

## 4. Brownian time windows for the upper bound

Here and below r_n = 2^(−n), n ≥ 1. We need a bound on remote returns as well as local oscillation.

**Window lemma.** For 0 < η ≤ 1/4 there are deterministic A,H ≥ 1 with

    A ≤ C η^(−8),       H ≤ C η^(−2)

such that almost surely, outside a set of times of Hausdorff dimension at most 1−c₁η, the following two conditions hold together except at a set of n of upper frequency at most η.

- If |W(u)−W(t)| ≤ 3 r_n, then |u−t| ≤ A r_n².
- For s,u within 2 A r_n² of t,

      |W(s)−W(u)| ≤ H r_n (|s−u|/r_n²)^(2/5).

One can use the full path on nonnegative times. For the proof extend it to two-sided Brownian motion by an independent past.

### 4.1. Remote returns

For a deterministic center time g, write Y(v) = W(g+v)−W(g), v ≥ 0. Use the same argument for reversed time. Choose a positive integer a = ceil(4 log₂(C₀/η)) with large absolute C₀. Consider indices n ≤ N for which some

    v ≥ 4^a 4^(−n)    has    |Y(v)| ≤ 4 · 2^(−n).

For j ≥ 1 define X_j as the largest integer k ≥ 1 such that the path on [4^(−j),4^(1−j)] visits the closed ball about 0 of radius 4 · 2^(−j−k), or zero if there is none. Define X₀ using [1,∞) and the same formula with j = 0. Uniformly in j,

    P(X_j ≥ k | path through 4^(−j−1)) ≤ C 2^(−k).                   (5)

Indeed at time 4^(−j) the conditional Gaussian has scale comparable to 2^(−j), with arbitrary mean. From w the probability of ever entering a ball of radius b about 0 is min(1,b/|w|), by stopping the harmonic function 1/|w| on annuli. Integrating gives (5), splitting at |w| = 2^(−j) and using the density bound inside. This also proves finiteness.

For v ≥ 1 we have X₀ ≥ n. Otherwise the witness belongs to an interval with 1 ≤ j ≤ n−a (assign a boundary tie to the smaller j), and X_j ≥ n−j. Thus the count is bounded by

    X₀ + ∑_{j=1}^N X_j 1{X_j ≥ a}.

At a fixed exponent θ = (log 2)/2 the conditional exponential moment of each truncated summand is at most 1+C 2^(−a/2) by (5), and that of X₀ is bounded by an absolute constant. Within each parity class, going from larger j to smaller j, the earlier intervals end by time 4^(−j−1). Iteration bounds the exponential moment of the sum in that class by C exp(C(N+1) 2^(−a/2)). A union bound over signs and parities, with C₀ large enough, gives probability at most C exp(−c η N) for more than ηN/2 bad indices in either direction combined. No independence across overlapping return tests has been assumed.

### 4.2. Local oscillation

Set A = 2 · 4^a. Take an integer b with 4 A ≤ 4^b < 16 A. For k integral let Z_k denote the Hölder seminorm of order α = 2/5 on [4^(−k−1),4^(−k)] of Y, divided by 2^(−k(1−2α)). They are independent, with a uniform exponential moment. Indeed after scaling, dyadic neighbor increments on a fixed interval exceeding u 2^(−αj) have union probability at most

    C ∑_{j≥0} 2^j exp(−c u² 2^((1−2α)j)) ≤ C' exp(−c' u²)   (u ≥ 1),

and dyadic chaining bounds the seminorm by a constant times u on the complement. Again take both directions. On the full window of radius 4^b r_n² around g the seminorm, divided by r_n^(1−2α), is bounded by

    C 2^(b(1−2α)) ∑_{k≥n−b} 2^(−(k−n+b)(1−2α)) (Z_k^+ + Z_k^−).

Indeed split any time difference at the interval boundaries, bounding each piece's length by the full length, and use continuity at the center. The sum over n ≤ N of these weighted sums without the prefactor has exponential moment at a small fixed exponent at most exp(CN). This follows by summing coefficients first, since they are bounded individually and their sum is O(N), and using independence and convexity. With probability at least 1−C exp(−cN) the sum is at most C' N. On this event at most ηN/2 indices violate the desired bound with

    H = C'' 2^(b(1−2α))/η ≤ C η^(−2).

### 4.3. Moving the center

On a fixed bounded time interval use a grid of mesh d_N = 4^(−N) N^(−4). Almost surely for all large N, any time within d_N of a grid point has displacement from it at most 2^(−N), by the reflection principle and the summable bound C d_N^(−1) exp(−c N⁴). The enlarged tests at a nearest grid point g now suffice at t for every n ≤ N. In particular |u−t| > A r_n² implies |u−g| ≥ 4^a r_n², and the oscillation window is contained in the larger window used above.

Call g bad when more than ηN/2 of its return tests fail or more than ηN/2 of its oscillation tests fail. The expected number of bad grid points is at most C d_N^(−1) exp(−c η N), with constants allowed to depend on the time horizon. The sum over N of the expected costs of covering their d_N-neighborhoods in dimension 1−c₁η is finite for a sufficiently small absolute c₁ > 0. Thus the limsup has dimension at most 1−c₁η almost surely. Outside it the claimed upper frequency follows. Take countably many horizons. This proves the lemma.

## 5. Two measure estimates

### 5.1. Many scales supporting a local measure

Let ν be a probability carried by a compact subset of B and satisfying

    ν(B(z,v)) ≤ C_ν v^s,        7/4 ≤ s < 2.                         (6)

The constant C_ν can be arbitrary. There are absolute γ > 0 and L < ∞ and Borel sets G_n of points in the support such that

    liminf_N (1/N) ∑_{n=1}^N ν(G_n) ≥ γ,

and for every x in G_n the support in the closed ball of radius 2r_n about x carries a probability as in (2).

Use half-open dyadic cubes Q_n(x) of side 2^(−n) and ignore zero-mass cubes. At a point sampled from ν put

    h_n = −log₂ ν(Q_n(x)) − 3n/2,       m_n = inf_{j≥n} h_j.

By (6), h_n ≥ n/4 − O_ν(1), so m_n is finite and nondecreasing. Its increment is zero unless h_n = m_n. In that case the increment is at most the information

    i_n = log₂(ν(Q_n(x))/ν(Q_(n+1)(x))).

The second moment of i_n is absolutely bounded, since conditionally on a cube it is a sum of at most eight terms p log₂²(1/p), interpreted as zero for p = 0. Let E_n denote the event h_n = m_n. Telescoping and Cauchy–Schwarz on the product of ν and uniform counting measure give

    N/4 − O_ν(1) ≤ ∑_{n=1}^N ∫ 1_{E_n} i_n dν
                  ≤ C N [(1/N) ∑_{n=1}^N ν(E_n)]^(1/2).

Here m₁ has finite expectation since only finitely many starting cubes occur. Choose an absolute γ > 0 small enough that the liminf average of ν(E_n) is at least 2γ.

Take for G_n the support points in cubes Q with positive mass and ν(E_n ∩ Q) ≥ γ ν(Q). The loss from ν(E_n) is at most γ. For any such cube normalize ν restricted to E_n ∩ Q. Any descendant k levels below Q that contains a point of E_n ∩ Q has original mass at most 2^(−3k/2) ν(Q) by the defining future-minimum condition. Balls at that scale meet a bounded number of descendants. Hence (2) holds with an absolute L, and the support of the restriction lies in the closure of Q, of diameter √3 r_n. This proves the estimate.

### 5.2. Gaps cost time entropy

Let ρ be a probability supported on a compact time set T with ρ(I) ≤ C_ρ |I|^β for intervals I, 0 < β ≤ 1. Let J_n consist of t in T such that [t−2 A r_n²,t+2 A r_n²] contains an open subinterval of length h r_n² missing T, where A ≥ 1 and 0 < h ≤ 1. Put

    b = ceil(log₂(24 A)),        m = ceil(log₂(4 · 2^b/h)).

Then

    limsup_N (1/N) ∑_{n=1}^N ρ(J_n) ≤ 6m 2^m (1−β).                 (7)

For each of the three grids of dyadic intervals translated by 0, 1/3, 2/3, let H_k be the entropy in bits at level k. The grids are individually nested. At each nonnegative level, the combined boundaries are spaced by one third of the cell length. For k = 2n−b ≥ 0 some grid has the whole window in one cell, since its length is 4 A r_n². In that cell a descendant m levels down lies in the gap, as the descendant length is at most h r_n²/4.

The set J_n is Borel, as one can use the countably many component intervals of the complement of T to test for a gap. For a fixed grid the entropy increment H_(k+m)−H_k is the average entropy of the conditional child distributions. If any child is missing, that entropy is at most log₂(2^m−1) ≤ m−2^(−m). Otherwise it is at most m. Therefore, summing over the three grids,

    2^(−m) ρ(J_n) ≤ ∑_grids [m − (H_(k+m)−H_k)].

The deficits 1−(H_(i+1)−H_i) are nonnegative. Each occurs at most m times in the sum over n ≤ N. For each grid, H_i ≥ βi − log₂ C_ρ by the mass bound, and H₀ is finite. Telescoping through level 2N+m and dividing by N proves (7). Endpoints of grid cells are harmless, and the finitely many negative k do not contribute in the limit.

## 6. Upper bound at positive intensity

Work at fixed λ > 0. The parameters below are deterministic. We use the window lemma twice, at a fixed tolerance and at a smaller tolerance depending on λ.

### 6.1. Conditioning and time representation

Take the joint realization in Section 1 and include an independent Brownian past for Section 4. Almost every K has the property that, conditionally on K, the soup is the prescribed Poisson process and the path has all the almost sure properties used below with probability one. The latter assertion follows by disintegration of the path properties under the joint law. In the window lemma the exceptional sets may be taken as the grid limsup sets from its proof, with the stated dimension bound. Only the two specified choices of η and countably many compact horizons and Hölder orders are needed.

Fix such a K and suppose dim_H K > s, where 7/4 ≤ s < 2 will be specified near the end. Since K has only one boundary point, some compact interior portion has dimension greater than s by countable stability. Take a probability ν on that portion satisfying (6). For completeness, the usual mass distribution construction assigns capacities side(Q)^s to dyadic cubes in a large enclosing cube. The infimum cost of dyadic covers of this portion is positive, as costs tending to zero would give covers of vanishing diameters and zero s-measure. In the finite tree of cubes meeting the portion down to any depth, the maximum mass transferable from the root to that depth equals the minimum cut cost, by recursively taking the smaller of a cube's capacity and the sum of its children's transferable masses. Each cut covers the portion. Pass to a subsequence of these flows on all finite levels and use the limit measure on branches, mapping to the limiting point of the nested closed cubes. Compactness puts the image in the portion. A ball at a given scale meets only boundedly many cubes of comparable side length. Normalization gives (6). The choice of ν occurs after K is fixed and before averaging over its independent soup.

For each recovered Brownian path define T as the compact set of times in [0,τ] with W(t) in K. Lift ν by the first visit t(x) to x to a probability ρ on T. This map is Borel by testing membership in compact initial ranges. Almost surely for each Hölder order α < 1/2 used here,

    ρ(I) ≤ C(W,ν,α) |I|^(αs).                                     (8)

Indeed the image of the interval has diameter at most the corresponding Hölder bound. Consequently ρ ignores the exceptional times in Section 4 whenever s/2 > 1−c₁η, by taking α close enough to 1/2. Also, (7) can be used with 1−β replaced by 1−s/2 by taking a countable limit in (8).

### 6.2. Holes and visits

Take η₀ = min(γ/4,1/8). At good scales of Section 4 for t = t(x) with this tolerance, the part of K in B(x,3r_n) is contained in the Brownian image of the window of radius A₀ r_n² about t, restricted to the stopped time interval. In units of r_n this image can be covered by C(A₀,H₀) δ^(−5/2) balls of radius δ, by partitioning time using the second window bound. The volume of its 2δ-neighborhood in scaled space is at most C' δ^(1/2). Choose a fixed δ in (0,1/4) making this less than the volume of the unit ball. The part of K outside B(x,3r_n) cannot interfere. Thus there exists y with

    |y−x| ≤ r_n,       dist(y,K) ≥ 2δ r_n.                            (9)

This test depends only on x and K. Whenever s/2 > 1−c₁η₀, for ν-almost every x it fails with upper frequency at most η₀, by (8) and the window lemma. This conclusion follows from any path with the stated full-probability properties. Integrating the bounded averages, the limsup average ν-mass of the failure sets is at most η₀.

Combine (9) with G_n from Section 5.1. The liminf average ν-mass where both hold is at least γ−η₀. The support of ν stays a positive distance from the boundary, so B(x,6r_n) lies in B for all sufficiently large n there. Define V_n as the set of x for which D contains a point w satisfying

    |w−x| ≤ 2r_n,       dist(w,K) ≥ δ r_n.

The tests for (9) and V_n are measurable by compactness. Given K, (3) implies for each x where both conditions hold that the probability of x in V_n is at least p λ with the absolute p = 1−exp(−b(L,δ)) > 0. Indeed an attached loop visiting the indicated hole supplies w. This pointwise bound needs no joint choice of loops, centers or local measures. Hence with E_K denoting conditional expectation,

    liminf_N E_K [(1/N) ∑_{n=1}^N ν(V_n)] ≥ p λ (γ−η₀).             (10)

### 6.3. Turning visits into gaps

Take η = p γ λ/8 ≤ η₀, shrinking γ to at most 1/2 at the outset. Use Section 4 with this tolerance and its A,H, and set

    h = (δ/(2H))^(5/2).

If x is in V_n and the scale is good at t(x), the Brownian visit to w occurs at some time u within A r_n² of t(x). Throughout the open interval from u to u+h r_n² the path stays within δ r_n/2 of w by the second window bound. This interval misses T, also if it runs beyond τ, since T is restricted to stopped times. It lies inside the window in Section 5.2. Thus t(x) belongs to J_n.

Provided s/2 > 1−c₁η, the upper frequency of bad scales is at most η for ρ-almost every t. Integration, (7) and (8) give almost surely, conditionally on K,

    limsup_N (1/N) ∑_{n=1}^N ν(V_n) ≤ η + 6m 2^m (1−s/2).

All averages are bounded by one, so the reverse Fatou inequality and (10) give

    p λ (γ−η₀) ≤ η + 6m 2^m (1−s/2).                               (11)

The constants have been kept quantitative. Since A ≤ C η^(−8) and H ≤ C η^(−2), we have h ≥ c η⁵, 2^m ≤ C η^(−13), and m ≤ C η^(−1). The left hand side of (11) is at least 6η. It follows that

    1−s/2 ≥ c₂ η^15

for an absolute c₂ > 0. Now choose s = 2−c λ^15 with an absolute c > 0 sufficiently small that s ≥ 7/4 and

    1−s/2 < min(c₁η, c₂ η^15)

for all 0 < λ ≤ 1. This is possible because η = p γ λ/8. The contradiction proves the upper bound. It applies to almost every K at the given intensity, without any assertion of simultaneous almost sure bounds on an uncountable collection.

## 7. Relation to the literature

- [PC] [Physics Commons, PC-91647](https://openrsi.foundation/openrsi-physics/commons/p/PC-091647/) and [proposal #15992](https://github.com/OpenRSI-Foundation/physics-commons/issues/15992) specify the question and the fixed-intensity quantifier.
- [Cai] Gefei Cai, [The Brownian loop-catcher](https://arxiv.org/abs/2607.18070v2), Section 1.5 poses the three-dimensional alternatives. Corollary A.7 concerns monotone coupling on finite graphs. Neither monotonicity nor the planar one-point estimate is used as a dimension estimate here.
- [CLS] Gefei Cai, Xinyi Li and Daisuke Shiraishi, [Characterization and scaling limit of three-dimensional loop-erased random walk and random-walk loop-catchers](https://arxiv.org/abs/2610.12047v1), Section 2.2 and Theorem 1.2, supply the normalization and the identification of the law.
- [CCLS] Gefei Cai, David A. Croydon, Xinyi Li and Daisuke Shiraishi, [Universality of loop-erased random walks, uniform spanning trees and random walk loop-catchers in three dimensions](https://arxiv.org/abs/2612.24071), Theorem A′, gives range convergence at fixed intensity. The dimension statement immediately following it concerns loop erasure. The estimates here are derived directly from continuum recovery.

The bounds are analytic. The accompanying finite checks illustrate selected inequalities and failure modes. They do not certify the probabilistic proof.
