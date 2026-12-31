# A power bound for whole-site noise in geometric last-passage percolation

## 1. Statement and method

Fix 0 < p < 1 and write q = 1 − p. Every weight has mass p q^k at each integer k ≥ 0. Write N = 2n. A site has coordinates (i,z) = (x+y,x−y), with i and z of the same parity. Each step advances i by one and changes z by ±1. Use iid weights throughout the lattice, which leaves the law in the prescribed square unchanged. A path between the prescribed corners cannot leave the square.

**Theorem.** If each entire weight is independently redrawn with probability u, there are C < ∞ and ε > 0 depending only on p such that

    0 ≤ Corr(T_n, T_n^u) ≤ C (1 + u N^(1/3))^(−ε).                  (1)

Both endpoints are counted. In particular the answer to [PC-91646](https://openrsi.foundation/openrsi-physics/commons/p/PC-091646/) is yes.

The main estimate compares the block variances of a smoothed energy with its one-site variances. The block size s is chosen so u s^(1/3) is small. Two ingredients matter. We need many common sites locally, where the noise is weak. We also need error probabilities relative to the mass of a selected location, since unconditioned errors summed over the transverse bins would overwhelm the estimate. Sections 2–3 give the analytic and static tools, §§4–5 prove the local intersection estimate, §6 handles selection and §§7–8 give the block comparisons and power bound. [The quantitative continuation](sharp.md) proves the exact order up to constants.

The strategy of conditional bin masses, reference paths, first regular scales and integration follows [Gladden, §§3–6](https://hexagonmath.org/pdf/2612.10070v1). The flow covers, sparse perturbation and disjoint crossing argument adapt [Armstrong, §§20–21](https://hexagonmath.org/pdf/2612.02098v1). These are preprints about undirected first passage. We prove the estimates used here for directed geometric weights, including ties, with no assumption about undirected passage. This part stops at a power bound. The continuation develops the translation argument for the directed geometric model. The earlier [Shen submission, #16143](https://github.com/OpenRSI-Foundation/physics-commons/issues/16143) also adapts the same methods for qualitative decorrelation. Its [fixed main proof](https://github.com/Brandon3555-ops/pc91646-geometric-lpp/blob/4daf170e26d9758ef30b92d2e20d15550a14b5a0/proof.md) takes an interior cutoff first. We develop estimates up to the ends of the path with constants independent of that cutoff, needed in §§9–11. See [README.md](README.md) for the comparison and sources.

Write Q_b = b^(1/3), W_b = b^(2/3). Scores on a time interval (a,b] omit the starting weight and include the last one, so they add under concatenation. Write L for the maximal such score and use the leftmost maximizing path when a choice is needed. Equivalently minimize the sum of the z coordinates among maximizers. Taking pointwise minima and maxima preserves feasibility and the sum of two path scores, proving uniqueness of the leftmost choice and consistency on subpaths. This convention applies also in rectangular tubes. All statements about every maximizer include ties. The initial weight will be added separately.

Constants denoted by c,C can change. Fixed aspect ratios, positive time margins and fixed error exponents may affect constants. Cell boundaries can be half open. We round times to integers and positions to the nearest admissible parity. An interval partition into m equal pieces uses lengths differing by at most one. Comparisons with slack in the constants are understood for sufficiently large scales. We specify where lower cutoffs are needed.

## 2. Two completions of a common field

Let f be L from (0,0) to (N,0). Its scored domain consists of the sites in the square at times 1 through N, including the terminal site. Write o = (0,0) for the omitted origin, so T_n = W_o + f. Take a base field X and independently complete it twice, obtaining U,V. Each completion copies each X_v with probability ρ = √(1−u), otherwise drawing a fresh weight. All choices and fresh weights are independent. The two copies are conditionally independent given X. Their joint law is the redraw coupling because both copy with probability 1−u. Put g(X) = E[f(U) | X] and C(u) = Var g(X).

For the orthogonal product decomposition, f_S is obtained by applying identity minus averaging on the sites in S and averaging on all other sites. Expanding the commuting projections gives f = ∑ f_S. Put w_S = E f_S². With sums over nonempty sets,

    C(u) = Cov(f(U),f(V)) = ∑ (1−u)^|S| w_S,
    D(u) = −C′(u) = ∑_v D_v(u),
    D_v(u) = ∑_{S containing v} (1−u)^(|S|−1) w_S
           = E Var_x E[f(U off v, x) | X off v].                  (2)

Here x is a fresh geometric variable. The formulas follow because averaging a completion multiplies component S by ρ^|S|. For v outside the scored domain set D_v(u) = h_v(X) = 0. In particular D_o(u) = 0 because f is independent of W_o.

For a scored site v, fix the off-site values. Then the score as a function of the weight x at v is max(A+x,B), allowing a missing class. If both classes exist, put d=B−A. For d ≥ 0 the variance in x is at most E[(x−d)_+²] ≤ C P(x>d) by memorylessness and integrality. For d < 0 it is Var x. A strict win forces every optimizer through v. The same bounds apply with a missing class. Summing over the scored domain gives D(0) ≤ C N since each optimizer has exactly N scored sites. For any deterministic pair at time separation b apply the same argument to its b scored layers, excluding its starting site. By (2) and 1−(1−u)^k ≤ ku this gives

    E[(L(U)−L(V))²] ≤ C u b.                                     (3)

Conversely, fix a nonnegative integer K. For each scored site v put h_v(X) = P(v on the chosen U path, U_v ≤ K | X). This is at most P(d ≤ K | X off v), with d = ±∞ for a missing class. The averaged score increment between x = 0 and x = K+1 is at least this latter probability, since the score is nondecreasing and the increment is at least one for d ≤ K. Using those two atoms in the independent-pair variance identity gives

    D_v(u) ≥ c_K E h_v².                                         (4)

Here one may take c_K = P(x=0) P(x=K+1) = p² q^(K+1) > 0. At o, (4) reads 0 ≥ 0 by the convention h_o = 0 even though every path visits o. The cutoff places no lower bound on the weight of a scored site.

## 3. Static and moving-endpoint estimates

### 3.1 One pair

For b steps and displacement z the shape, its diagonal slope in time and the linear tangent at spatial velocity a are

    F(b,z) = [q b + √q √(b²−z²)] / p,     μ = (q+√q)/p,
    ℓ_a(b,z) = b φ(a) + φ′(a)(z−ab),     φ(a) = F(1,a).

Write R(π) = score(π) − μ b. For |z| ≤ 0.95 b,

    P(|L−F(b,z)| > x Q_b) ≤ C exp(−c x),    x ≥ 1.               (5)

For the lower tail use [Baik et al., Theorem 1.1, (1.21)](https://arxiv.org/pdf/math/0112162), with their t = √q, dimensions 1+(b±z)/2 in decreasing order, and bounded aspect ratio. The shape changes by O(1), and the scaling coefficient is bounded above and away from zero. Beyond the moderate range use monotonicity at a small fixed multiple of b^(2/3) in x, then nonnegativity. Removing the initial weight costs an exponential tail.

Here is a derivation of the upper bound. Denote a geometric law of tail ratio a by G_a and its log moment generating function by K_a(h) = log[(1−a)/(1−a exp(h))]. In original axes write m=(b+z)/2, k=(b−z)/2. Put ratios A,B on the horizontal and vertical axes with AB=q and

    A/(1−A) = (q+√(q k/m))/p,    B/(1−B) = (q+√(q m/k))/p.

Boundary weights are independent and the bulk has ratio q. The outgoing increments of a cell with incoming increments I,J and bulk weight w are w+(I−J)_+, w+(J−I)_+. For independent inputs of ratios A,B,q the outputs and min(I,J) are independent with those same ratios. Indeed this is an involution preserving A^I B^J q^w. Sweeping the rectangle, replacing a pair of incoming boundary edges at each corner by the outgoing ones, gives independent G_B increments on the right boundary.

Change just the bottom ratio to A exp(−h) for small positive h. The modified axes still dominate the ordinary weights uniformly on this compact velocity range. The density relative to the stationary construction is exp(−h times the bottom sum − m K_A(−h)). Writing the score as bottom sum plus right increments gives

    log E exp(h L) ≤ k K_B(h) − m K_A(−h) ≤ h F(b,z) + C b h³.    (6)

The quadratic term vanishes since m Var G_A = k Var G_B. Take h = c / Q_b. This also proves the corresponding upper bound for any tangent in place of the shape for these directions.

[Johansson, Theorem 1.2](https://arxiv.org/pdf/math/9903134) along the diagonal gives a nondegenerate scaled limit with unbounded upper support. With (5) this gives Var f comparable to Q_N². We also need a strict mean deficit. For diagonal lengths the scaled centered score Y=(L−μ b)/Q_b has uniformly bounded exponential moments near zero by (5), and E Y² is bounded below. By (6), E exp(λY) ≤ exp(Cλ³) for small positive λ. Taylor expansion at a sufficiently small fixed λ gives E Y ≤ −c. In particular, for small fixed λ the exponential moment is ≤ 1−cλ. This argument avoids a numerical use of the mean of the limiting distribution.

### 3.2 Uniform control in a time band

In a deterministic band of length b and about any deterministic transverse center y, there is a control Z ≥ 1 determined by the band weights with P(Z>x) ≤ C exp(−c x). Simultaneously for M ≥ 1 the following hold.

* Any path in the band staying within M W_b of y, of duration d and displacement v, has score at most

      ℓ_a(d,v) + C Q_b [Z + log(2+M)]                              (7)

  for all |a| ≤ 0.7. This includes arbitrary subintervals.
* For endpoints in that window, d ≥ c₀ b for a fixed c₀ > 0 and |v| ≤ 0.6 d, there is a path scoring at least F(d,v) − C Q_b [Z + log(2+M)].

We give details since using a union bound over the individual sites here would lose the critical scale. For an interval of length l with fixed time faces and two cells of width W_l, consider the maximum score over feasible endpoint pairs. Extend the cells outwards in time by 4l at each end, with anchors on the lines of velocity a through the two cell centers. For an endpoint pair maximizing the excess over ℓ_a in the original band, the fresh connectors have score at least their respective tangents minus C Q_l with conditional probability at least 1/2, by (5) and Taylor's formula. The enlarged displacement has velocity of absolute value less than 0.95 for large l. Its upper tail from (5) bounds the original excess. To get all tangents without a large grid, take the velocity given by the cell-center displacement divided by l, clipped to [−0.7,0.7]. Its tangent is within C Q_l of the minimum over that interval of tangents at every feasible displacement in the cells. This follows by integrating the derivative φ″(a)(v−ad) over a length at most C W_l/l, or the minimizing endpoint is unchanged. Bounded l uses the exponential tail and finitely many paths per cell.

Use dyadic time intervals inside the band, aligned at its left face. At scale l there are at most C b/l intervals and C(1+M)(b/l)^(2/3) cells per face. Union bounds, also over dyadic M, cost C[Z + log(2+M) + log(b/l)] in Q_l units. Decomposing any integer interval into at most two intervals per dyadic length and summing proves (7). The events being bounded involve only original weights.

For the lower bound approximate each chord by knots near its two ends. For precision, take a dyadic integer l₀ comparable to c₀ b/32 and ≤ c₀ b/16. At distances between 2l and 3l inward from either endpoint take a time multiple of l relative to the band origin and round the chord there to a spatial grid of spacing at most 2 W_l, respecting parity. Use l = l₀, l₀/2, ... down to a sufficiently large fixed constant. Consecutive durations are between l/2 and 2l for larger scale l. The central link has length comparable to b. Each pair of successive knots has velocity within C l^(−1/3) of the chord velocity. Its shape is at least the chord tangent minus C Q_l. The counts of grid times and positions in the enlarged window are polynomial in (2+M)b/l. Apply (5) and the same logarithmic allowances to every such deterministic link, then sum. The last bounded links to the actual endpoints are feasible by the choice of cutoff and lose at most a constant by nonnegativity. Small b is covered by increasing the constant. These constructions define Z by the tested inequalities and work for translated bands.

### 3.3 Consequences and a uniform comparison of the two fields

For |a| ≤ 0.4 we may improve (7) by subtracting c(v−ad)²/b on its right. Indeed choose the tangent velocity a+δ(v−ad)/b with a small fixed δ and integrate the derivative of the tangent, using the curvature bounds. In particular a path with endpoints within H W_b and R ≥ −H Q_b stays within C(1+H+Z) W_b. Split at its greatest offset, use the improvement at zero on both pieces with the actual range M in (7), and absorb log(2+M) into the quadratic bound. Applying (7) to the two outside pieces bounds every subpath below in reduced score by −C(1+H+Z) Q_b. For a subinterval of length l ≤ b in a prescribed band of size O(l) with control Z′, we obtain

    |v| / W_l ≤ C [ (1+H+Z) Q_b/Q_l + Z′
                    + log(2+(1+H+Z) W_b/W_l) ]^(1/2).             (8)

At a given l, O(1+b/l) overlapping bands suffice for all such subintervals, intersected with the original band. Use the same proof with comparable lengths at the ends. In particular (8) bounds the oscillation on the whole short band by applying the improved (7) with its fixed band size to all its subpieces. We will also use these facts for polynomial allowances in H. When Z ≤ H, the resulting bounds are polynomial in H. For optimizers with endpoints in fixed multiples of W_b, durations comparable to b and b large, the second part of §3.2 supplies the required lower score, with a constant times (1+Z) in place of H.

For any fixed endpoint allowance A W_b on two faces of separation b and any fixed gain B Q_b, with probability at least κ(A,B)>0 **every** pair has a path with R ≥ B Q_b in a tube of fixed width in W_b units. In fact join all starts to a common central position after a quarter, and join a central position to all ends in the last quarter. The loss in those connections is bounded in Q_b units with probability at least 3/4 by §3.2. The independent middle link has the requisite positive chance by Johansson's diagonal limit (choose parity-compatible times and equal positions). Increasing the tube width makes the range failure smaller than half that chance by the preceding paragraph. This proves the assertion for sufficiently large b.

We record a comparison with adjustable accuracy. Here and below a bound with **arbitrary powers** means that after specifying fixed exponents for the allowances, desired accuracy and failure, we may increase the fixed exponent L in the length and noise conditions. In estimates with fixed polynomial allowances one applies the displayed bounds at a larger power of H, increasing L accordingly. For large H, if

    b ≥ H^L,                  u Q_b ≤ H^(−L),                    (9)

then for pairs of duration at least a fixed fraction of b, with both endpoints in a window of polynomial radius in H times W_b, simultaneously

    |L(U)−L(V)| ≤ H^(−D) Q_b                                     (10)

except with probability ≤ H^(−D), for any requested fixed D. Here L with field argument denotes the passage score. The same holds if the time band or the lower duration bound is changed by a fixed factor.

To see the needed continuity, use (7) and the lower bound on all subbands at dyadic lengths l down to δb, including the overlapping bands of (8). Their controls are ≤ C(H+log(b/l)) except with probability C exp(−cH). The whole path has polynomial range in H. On each optimizer compare its first v steps with its first 2v, using the parent chord velocity in the improved upper bounds on both halves and the lower bound on the parent. With z_v the displacement from the start this gives

    |z_v|/W_v ≤ 2^(−1/3) |z_(2v)|/W_(2v) + C (H+log(b/v))^C.     (11)

Indeed the quadratic penalty controls |z_v−z_(2v)/2|²/v. The parent velocity is in the required core by the whole range bound if v ≥ δ b and b is a sufficiently large power of H, for δ = H^(−J) with fixed J. Doubling to a macroscopic length proves |z_v| ≤ C(H+log(b/v))^C W_v, also from the other end. Round endpoints to a grid of time mesh at most δ b and space mesh at most δ W_b. Keep the optimizer between cuts at distance about 4δ b from its endpoints and join from the rounded pair. The removed parts have reduced score at most C(H+log(1/δ))^C Q_(δb) by (7). The new parts have at least its negative by (11), the lower bound and the quadratic shape loss. The same comparison in reverse bounds the difference of the two **reduced** maxima. The exponent C here is independent of J. Choose J for the accuracy, then use (3) and Chebyshev on the polynomial grid and increase L for the failure bound. This proves (10), including moving faces.

## 4. Counting crossings and separating near maximizers

The next estimates are for a time band of length b. Windows are measured from a deterministic transverse center. A crossing has one vertex at each time. Whenever paths are counted with a site capacity we may include the unscored initial vertex. Auxiliary tests of weights in a subband use its half-open time convention.

### 4.1 Fractional covers

A cover assigns nonnegative masses to vertices with sum at least one along each indicated path. For H large and b ≥ H^L with L sufficiently large, all crossings staying within H W_b and having R ≥ −H Q_b have a cover of total mass ≤ H^C except with probability ≤ H^(−D), for any specified D. The exponent C can be fixed independently of D. The same is true on any fixed fractional subband with the bounds measured at scale b.

Here are the details. There are constants δ,λ,c > 0 such that for any two endpoint cells of width δ W_l on faces separated by l, writing P for their maximum reduced score,

    E exp(λ P/Q_l) ≤ exp(−c)                                      (12)

for all sufficiently large l. Empty maxima are −∞. For fixed endpoints, concatenate an independent copy with reflected displacement. The result is bounded by a diagonal maximum of length 2l. The strict diagonal exponential moment in §3.1 thus gives (12) for points, also for λ in a small fixed compact interval of positive values. For the cells, append fresh links of length h = ⌊δ l⌋ before and after the maximizing pair, from and to the two respective cell centers rounded for parity. The two conditional mean reduced scores are at least −C(δ^(1/3)+δ) Q_l by (5) and quadratic shape loss. Jensen and the point estimate for length l+2h give (12) by taking δ small. This proof also allows cells near the edge of feasibility.

We will use a disjointness comparison. For a finite list of possible tuples of vertex-disjoint paths, the probability that some tuple meets a lower bound on the **sum** of its scores can only increase on giving the paths independent fields. The same holds for separate lower bounds and deterministic geometric restrictions. Freeze all copies except at a single site. Each candidate uses that site for at most one score, so the union is a union of upper intervals, one per copy. Its probability with a common variable is their largest marginal probability, at most the independent union probability. Separate the sites successively. This works also for two copies with the redraw law, by its mixture formula. For exponential moments of the best sum integrate the tail inequality. No optimality test involving the rest of a field is retained in this comparison.

If the least cover mass is ≥ k, finite linear programming duality gives a fractional packing of total k with vertex loads ≤ 1. Regard it as a flow from a common source to a common sink, splitting each vertex by a capacity-one arc carrying its score. Allowed starts and ends range over their entire faces inside the window. Other arcs have integer capacities k. Integral flow of at least the same total score exists. Indeed the nonintegral arcs contain an undirected cycle by integer divergence. Perturb around the cycle in the nondecreasing score direction up to an integer and iterate. Decompose in the acyclic network. We get k vertex-disjoint paths with total R ≥ −k H Q_b, though individual scores may have changed.

Cut into m = ⌈H³⌉ subbands, take k = ⌈H⁶⌉. Record the cell at each cut for each path, using width δ times the smallest subband width W_l. Paths retain their order by planarity and parity. Each cut list is nondecreasing with at most B = C(1+H m^(2/3)) possible labels. There are at most (k+1)^(B(m+1)) arrays, whose log is o(km). For a fixed array, separate the k fields, drop disjointness, use independence of the half-open subbands and (12) with a common exponential parameter λ/Q_l (decrease λ slightly for rounding). The probability for the total score threshold is at most

    exp(−c k m + C λ k H m^(1/3)).

This proves the cover estimate. Covers can be chosen measurably, for instance by a fixed rule on the finitely many possible path families. For fixed window and cost bounds the mass is thus tight as b increases.

### 4.2 Variation along high crossings

We give a counting estimate used three times below. Partition a band into m comparable pieces, of lengths between fixed positive multiples of l = b/m ≥ 1. Take cells of width W_l at each cut. Suppose the initial cell ranges over at most a fixed polynomial in m and R ≥ −A m Q_l for a fixed A. Except with probability C exp(−c m), every such path satisfies

    ∑ |h_j−h_(j−1)| + ∑ |R_j|/Q_l ≤ B m,                         (13)

where h_j are cell indices and R_j are the actual piece scores after reduction. B depends on the fixed allowances. To prove this, for a fixed starting cell, the supremum of R_j/Q_l + c |h_j−h_(j−1)| over pieces from that cell has a uniform exponential upper tail. Use the fixed-face estimate in §3.2 with the best clipped tangent, whose loss from μ times duration is at least c times squared displacement divided by duration (by the improved tangent argument), and sum over terminal cells. For a fixed array the positive parts of these suprema are independent with bounded exponential moments. Their sum bounds c times total variation minus A m and also the sum of positive scores in Q_l units. The negative scores are bounded in absolute sum by the positive sum plus A m. For an array violating (13) the sum of the controls is therefore at least c′ B m + c′ times total variation − C A m, by averaging the bounds. Use exponential Markov and sum over signed increments with weights exp(−c″|j|). This costs a constant to the power m and the initial polynomial, absorbed by B. This proves (13), without assuming that the path was chosen independently of these bands.

### 4.3 A sparse change of weights

Fix a band of length l, with the exterior fixed. Let Z₀ be a threshold depending only on the exterior of a specified region in the band. Consider a maximum over a fixed finite family of full paths, possibly with fixed prices, nondecreasing in the region. We use the following version. A witness has a crossing of this band within R W_l about a specified center and reduced score at least −R Q_l. Inside the larger region of width 4R W_l about that center the weights are fresh. R ≥ 1. Suppose a witness is within Δ of Z₀ in total priced score, and increasing its crossing score by more than 2Δ by a local substitution in this region would be allowed in the full optimization. Suppose also that the full maximum is at most Z₀+Δ. Then, uniformly in the exterior, the probability of such a witness is ≤ C m^(−1/12) provided

    R ≤ m^(1/12),     l ≥ C m,     0 ≤ Δ ≤ Q_(l/m)/10,            (14)

with m sufficiently large and l/m sufficiently large. It suffices that substitutions preserve the crossing endpoints of each of the m short pieces. Region widths here and below denote radii unless specified.

Indeed, divide into m pieces of typical length d = l/m. Apply (13) to crossings confined to the region, using only the independent inside weights. The probability estimate follows by extension to a full band. In (13) the condition on the total score holds since R Q_l ≤ m Q_d, where d=l/m. At least half the pieces have both endpoints within a fixed multiple of W_d of their starting cell center and |R_j| ≤ C₁ Q_d. In each piece put disjoint boxes of radius K W_d on a grid of spacing 3K W_d, retaining only boxes inside the larger region. Choose K large for the favorable crossing event of §3.3 with the required endpoint allowance and gain C₁+2. Randomize the grid shift independently per piece so the chance of placing the two endpoints in its specified central window is bounded below for each good piece. For example use a uniform real shift modulo the spacing and allow one extra W_d for the starting point. The event in each box is increasing, of probability at least κ > 0. The number of boxes is ≤ C R m^(5/3).

Mark each box independently with probability θ = m^(−23/24). In marked boxes change to the conditional law given that event by only increasing the site weights. Such a coupling follows by exposing sites in order with common independent uniform quantiles. For any admissible prefix the conditional success probability is nondecreasing in the next weight, so its tilted distribution stochastically dominates the original law. For fixed grids, after averaging marks the likelihood ratio on each box is 1+θ(1_event/P(event)−1). The product density has second moment at most exp(C R m^(5/3) θ²), hence total variation distance at most C m^(−1/12) by (14). The bound survives mixing the grids.

Choose the witness before the marks and grids. The probability that it gets no suitable marked piece is at most exp(−c m θ) on (13). Otherwise the new maximum exceeds Z₀+Δ and the old one did not. The maximum never decreases, so this upward crossing probability is bounded by the total variation distance. This proves the assertion. Only box substitutions that join the given pair of short-piece endpoints are needed.

### 4.4 Near-optimal visits for a fixed pair

Fix two endpoints in opposite outer portions of a band of length b. Leave a central time interval of fixed positive relative length fresh and condition on everything outside that interval. The endpoints may be chosen from that outside information. In a closed subinterval of its interior, except with conditional probability ≤ H^(−D), the following event cannot occur **together with the static controls below**. Two paths between these endpoints, both within H^(−L) Q_b of optimal, with ranges ≤ H W_b and reduced scores ≥ −H Q_b, have positions differing by more than W_b/H at some common time in the subinterval. Here b ≥ H^L. Any fixed polynomial allowances or inverse-polynomial diameter can be substituted by increasing L and the control thresholds. We specify the controls to keep the conditioning precise.

Use (7) on the full band and on a mesh of short bands of length comparable to l = b/P with P = ⌈H^24⌉ covering the target subinterval inside the fresh interval. Require Z ≤ H in these estimates, increasing the constant if necessary. The unconditional control failure is ≤ C P exp(−c H). By §3.3 the reduced score on every mesh piece is ≥ −C H Q_b. By (8) the oscillation on a piece is at most

    C W_b P^(−2/3) [H P^(1/3) + H + log P]^(1/2) < W_b/(200H).

If two visits differ as stated, one piece contains a crossing inside radius W_b/(20H) around some grid center of spacing W_b/(100H), while the other crossing avoids the fourfold enlargement. There are at most C P H² tests. Work at one such test, additionally conditioning on all sites outside the larger region. Let Z₀ be the best full score between the fixed endpoints avoiding that region of sites. If no such path exists the test is void. Otherwise the full optimum is between Z₀ and Z₀+Δ, and the first crossing belongs to a path within Δ of Z₀, where Δ = H^(−L) Q_b. In (14) take R = W_b/(20H W_l), adjusted for rounding. This dominates C H Q_b/Q_l for large H and grows only polynomially. Choose m a sufficiently large power of H for (14) and the union bound, then L for the length and tolerance. The full optimization allows every required substitution. The witness event used in §4.3 needs only the displayed crossing conditions, not the controls, so this is a conditional bound on the intersection as claimed. In particular the common control failure is paid just once, unconditionally.

### 4.5 Applying the fixed-pair assertion to whole families

For crossings with endpoints, ranges and negative reduced scores bounded by fixed powers of H in the natural units, take two disjoint flanking bands of fixed proportional length on either side of the fresh interval, traversed by every crossing. The crossing pieces in the flanks have the same kind of bounds by (7) on the complementary pieces. Take covers α,β as in §4.1 there. Their masses are polynomial in H, and they depend only on the flanks. Each path contains ordered vertex pairs carrying product mass at least one, since it meets both covers in mass at least one each.

Condition on the exterior of the fresh interval. Sum the conditional failure bounds from §4.4 against α(x)β(y) on the mass cutoff, and use Markov at 1/2. By increasing the requested power there, outside probability H^(−D) the total bad product mass is less than 1/2, including the cost of the common controls and covers. Thus every such crossing contains a good pair. For any paths within the specified slack of their own optima, their pieces between a common pair have at most the same slack by substitution. Use the polynomial bounds on subpieces when calling §4.4. This gives small diameter on the target subinterval for all qualified near-optimal paths through that pair. This is a product-mass argument, with no union bound over possible lattice pairs.

Two consequences will be useful.

1. For allowed endpoints in a fixed window on two faces, the set of midpoint positions of all paths within λ Q_b of their own optima is, with probability arbitrarily close to one, covered by a bounded number of intervals of radius η W_b. The number bound depends on the endpoint window and failure probability but **not** on η > 0. First fix range, cost and cover cutoffs for that probability by §§3–4.1, for λ ≤ 1. Then take H large for diameter η and the failure bound above, λ sufficiently small and b sufficiently large. A maximal set of positions separated by more than η W_b has at most twice the product of the cover masses, since their good pairs must be disjoint as sets of pairs. This proves the claim, also for any fixed larger endpoint window.
2. The union of the central portions of the consistently chosen exact optimizers with these allowances has at most C b vertices with probability arbitrarily close to one. Indeed a common pair determines the entire intervening chosen path by consistency. Distinct central lists consume disjoint sets of pairs, each of mass at least one. This second assertion only needs the covers and static controls. The two flanks can be placed anywhere between the allowed endpoints and the target interval with fixed room. In particular endpoints need not lie on fixed faces if all relevant paths traverse both flanks.

## 5. Local intersections

### 5.1 Excluding two close disjoint crossings

In a band of length b consider paths in U and V with respective scores R ≥ −H Q_b and ranges inside H W_b. For any fixed D, by taking J and then L sufficiently large, for H large and b ≥ H^L the chance that there exist two such vertex-disjoint crossings within H^(−J) W_b of each other at every time is at most H^(−D). This estimate is uniform in the redraw probability.

First note a fact for **independent** fields on a short band of length d. Among paths with endpoints in a fixed window A W_d on its faces and within λ Q_d of optimum for their endpoints, the probability that the fields admit midpoint positions within η W_d tends to zero as η,λ go to zero and d goes to infinity. To prove it, translate the second field by an independent uniform even shift of size at most W_d. Its law is unchanged. Before translation enlarge its endpoint window to (A+2) W_d. Use consequence 1 of §4.5 for the first and enlarged second families, with any fixed small covering radius ζ W_d, and then λ small and d large. On the covering events at most B² pairs of intervals occur before the shift. The chance for a close pair is at most C B²(ζ+η+1/W_d). Choose the failure probabilities first, then ζ,η and finally λ and d. In particular the bound is uniform when the window center is translated.

For the disjoint assertion, apply the site separation argument in §4.1 to the geometric restrictions, disjointness and two score thresholds. In independent fields now drop disjointness. Cut into m = ⌈H^6⌉ pieces of typical length d=b/m. By (13) the first array has variation ≤ Bm outside probability C exp(−cm), with B fixed independently of H. There are ≤ exp(C₁ m) such arrays, by summing the exponential of minus the variation over signed increments and allowing the polynomially many starts. On at least 9m/10 indices the first cell moves at most 10B. The closeness condition puts both pairs of endpoints in a fixed window about the first starting cell there, with midpoint separation ≤ C H^(−J) m^(2/3) W_d.

For both fields (7) and the range bound give a full optimal reduced score at most C H Q_b for those endpoints on the **outer faces**, except with probability C exp(−cH). For clarity, the upper bound for paths that leave the window follows by the split at maximal offset in §3.3 whenever R ≥ −H Q_b. Replacing all pieces by their respective optimal crossings shows that the sum of piece slacks on each path is ≤ C H Q_b. Hence on at least m/2 indices satisfying the cell bound both slacks are ≤ C′ H m^(−2/3) Q_d. For a fixed array these necessary tests are independent across the short bands. Their probabilities are at most a common number tending to zero by the preceding fact, for J > 4 and L large. The union bound exp(C₁ m) 2^m times this number to power m/2 is exponentially small in m. This proves the assertion. Neither a rate in the short-band fact nor a uniqueness assumption is necessary.

### 5.2 Propagating meetings

Consider a window [−20r,20r] after translation, of spatial center y. A U optimizer crosses it with endpoints within H W_r of y. A V optimizer connects two vertices of that path, whose times are in [−9r,−3r] and [3r,9r]. Then, outside probability H^(−D) under (9) with b replaced by r and L sufficiently large, **simultaneously** for all these choices the two paths meet in each of the slabs [1.2r,1.8r] and [−1.8r,−1.2r]. One can use any fixed smaller slabs strictly inside the two target regions. For this statement, the fields and the tests use only the indicated time window, with unrestricted spatial coordinate.

Indeed, use (7) and the lower bound for polynomial range and subscore cutoffs on both paths. In the U crossing use covers on flanks with distances 12r to 15r and a fresh central interval [−10r,10r]. Take a good pair x,y′ of §4.5. For a visit z of the second path in either target slab, write a,b′ for the two shared anchors. In U the deficit

    L_U(a,b′) − L_U(a,z) − L_U(z,b′)

is at most three errors from (10), because the V expression is zero. Insert the maximizing U pieces via z and keep the original U path before and after the anchors. This gives a near-optimal U path between x and y′. Range and subscore cutoffs for these insertions follow from §3.3. By §4.4 applied to the good pair, the V and U positions are therefore uniformly close throughout the slab. For the required precision first apply §5.1 at the polynomial range and cost cutoffs on the slab, then request this diameter in §4.5, then choose the accuracy in (10). All powers are finite. Disjointness on a slab is now excluded. The anchor points can depend on both fields. The estimates just used hold simultaneously or use the exterior-measurable cover, never conditioning on those anchors.

There is a starting version in [−l,l]. For every U optimizer between faces with endpoints within A W_l, with arbitrarily high fixed probability for l large and u Q_l sufficiently small, there is a consistently chosen V optimizer between two vertices on that U path in the flanks at distances 0.65l to 0.8l. They meet on a prescribed finite list of fixed positive-length fractional subintervals inside [−0.3l,0.3l]. Use those flanks for the U covers, the fresh interval [−0.6l,0.6l], and the good pair itself as the two anchors. The insertion proof is identical, with no extension needed beyond the anchors. In V the union of the middle thirds of **all** candidate chosen paths between those outer flanks with the resulting fixed endpoint allowance has size at most C l with arbitrarily high fixed probability, by §4.5(2) with new flanks at distances 0.4l to 0.55l. Define this reference set from V alone, returning the empty set above the size cutoff.

### 5.3 A positive fraction of meetings

We prove the following local statement. For any fixed endpoint allowance A and any fixed failure tolerance, for l large and u Q_l small enough, there is a V-only reference set of at most C l vertices in the central third such that **every** allowed U optimizer meets it in at least c l distinct sites with U weight at most a fixed K. It suffices to construct many meetings with the companion chosen above.

Take a large fixed integer r₀, radii r = 4^j r₀ up to the largest ≤ l/40, and integer centers i with |i| ≤ l/100. At the top radius r > l/160 choose initial meetings at distances in [4r,8r] on both sides of every center. This follows from the starting version by using a fixed mesh of intervals of length at most l/1000 in the central region. For a successful application of §5.2 at radius r the new meetings will have distances in [r,2r], as needed for r/4. We verify that only a small fraction of centers is lost **in total**, even for a path chosen after seeing the fields.

Group the centers at mesh about r/100 (take r₀ large), using a representative i′ with |i−i′| ≤ r/50. The slightly wider anchor ranges and narrower target slabs in §5.2 accommodate this rounding. Put m=l/r and

    H_r = H₀ min(m,r)^β,

where H₀ is large. Fix the failure power D in §5.2 sufficiently large as specified below, let L be its length and noise exponent, then choose β > 0 with β L < 1/4 and β < 1/4. After H₀ is fixed, choose r₀ sufficiently large and u Q_l sufficiently small. Indeed H_r^L ≤ H₀^L r^(β L) and u Q_r H_r^L ≤ u Q_l H₀^L m^(β L−1/3).

Here are details of uniform counting for these groups. Restrict to the fixed range and score cutoffs from the starting step. At each radius, record the cells of width W_r visited at the **left and right faces** i′±20r, with the mesh adjustment below. Each of the two ordered arrays has total variation at most Bm outside probability C exp(−c m), with B as large as needed. Apply (13) separately to the two meshes, extending each to a partition of [−l,l] with spacings comparable to r/100. The endpoints of the groups are well inside this interval. The initial cell has O(1+m^(2/3)) possibilities. By enlarging B we can make the sum of the failure probabilities arbitrarily small, since m starts at ≥ 40 and grows by factors of four. The sum over groups of the absolute left-to-right index changes is also O(m). To see this directly take an integer mesh step a = ⌊r/100⌋ and take the two faces at distance 2000a from each representative, using §5.2 with radius 100a instead of r. Both faces now lie on one mesh and each mesh change is used at most 4000 times. The rounding is a relative change below 1% by choice of r₀ and leaves room for the anchor and target intervals. Use H_r/2 for this test and adjust (9) by constant factors.

O(m/H_r) groups can thus have endpoint separation larger than H_r W_r/4. For the rest use the left cell center as y. Apart from those large changes the only possible failures are failures of §5.2 at these cells. Color the deterministic time windows in a bounded number of classes so windows within a class are disjoint. For a fixed subsequence of k groups and specified cells in one class, failure probability is ≤ (C H_r^(−D))^k by independence of the site pairs in disjoint bands. The number of specifications for any k is bounded by

    C m^C (C m/k)^(C k).

Indeed choose the k positions from O(m) groups, an initial cell, then signed increments of absolute sum at most Bm by stars and bars. This count concerns just the failing subsequence. Its exponents can be fixed before choosing D. Take k = ⌈m/H_r⌉. If k = 1 the resulting bound is at most C m^C H_r^(−D) with enlarged C. More generally, for D sufficiently large the bound is ≤ C m^C H_r^(−D k/2). For m ≤ H₀² sum this using H_r ≥ H₀. For larger m use k ≥ m^(1/2−β). The sums can be made as small as desired by H₀. Thus fewer than k groups fail in each class, including zero when k = 1.

The lost fraction of centers is at most C/H_r per scale. Its sum is O_β(1/H₀), since 1/min(m,r)^β ≤ m^(−β)+r^(−β) and the two geometric series run in opposite directions. A positive fraction of centers reaches the last step. Each final meeting can serve at most 4r₀+1 centers, so the number of distinct common sites is at least c l. For the weight cutoff, the probability that any allowed path has at least c l/2 weights above K is bounded by a polynomial in l times 2^(4l+2) q^((K+1)c l/2), by counting starts, paths and subsets. Choose K after c. This completes the local assertion.

We will use a localized version. For a sufficiently large fixed M, in the tube of radius M W_l the same assertion for tube optimizers and a reference contained in the tube holds with failure ≤ M^(−D₀) for any prescribed D₀. First fix M, then choose all the preceding fixed failure tolerances sufficiently small. For the U face allowance A, unrestricted maximizers are inside this tube except with probability C exp(−c M) by §3.3. To avoid a dependence of the V endpoint allowance on the cover and failure cutoffs, note that the two V endpoints lie on the U path. Restrict the whole U range to M W_l/10 except with exponentially small error. For V paths with those endpoints separated by at least 1.3l, the chord stays in that smaller window. For large l the chord velocity is ≤ 0.4. Use the improved (7) with the chord tangent on both sides of the greatest deviation and the lower bound of §3.2. A deviation of size M W_l/2 requires Z ≥ c M² − C log(2+M), by absorption of the log of the actual range. This holds simultaneously for the endpoints. Use all the allowed V endpoint pairs in this smaller window in the reference definition and choose its cutoff after M. On confinement the respective tube choices agree with the unrestricted ones. The failure event for the localized assertion can now be tested entirely inside the tube.

## 6. Relative estimates for a location chosen by the global path

Let γ be the chosen global U path and Y its transverse coordinate at a deterministic time i. Write d = min(i,N−i). For integer s ≤ d use bins I_k(s) of width W_s with centers y_k = k W_s. Define

    b_k(s) = P(Y in I_k(s) | X),      B_s² = ∑_k E b_k(s)².

All vector norms below are the square root of the sum of the expected squares. In applications the conditioning can include extra independent bases, e.g. for replacement of a block, without changing b_k. Let V_s(K) be the same norm for conditional probabilities of touching the boxes |time−i| ≤ s, |z−y_k| ≤ K W_s, with touching at any vertex.

### 6.1 End control and comparison of scales

The maximum absolute displacement in the first h steps, divided by W_h, has a uniform exponential tail, likewise for the last h. Here is a proof. Denote this ratio by X_h just in this paragraph. At lengths h comparable to N this follows from §3.3 at the full pair. If the endpoint at 2h has speed in absolute value at most 0.4 from the origin, compare the initial segment to its chord, using §3.2 in the band of length 2h and splitting at any time up to h. The quadratic improvement in §3.3 bounds the departure from the chord in W_(2h) units by C[Z_(2h)+log(2+X_(2h))]^(1/2). The linear chord contributes at most 2^(−1/3) X_(2h) in W_h units. Absorbing the logarithm gives

    X_h ≤ θ X_(2h) + C(1+Z_(2h)),     2^(−1/3) < θ < 1.

Iterate at h,2h,... up to a length comparable to N. If all required speeds are small the weighted sum has a uniform exponential moment by convexity, without independence. Otherwise the largest parent with excessive speed has X_v ≥ 0.4 Q_v and the same good iteration from v upwards. The probability of this for any v ≥ h in the doubling list is ≤ C exp(−c Q_h). Since X_h ≤ Q_h this proves the tail bound. The argument from the other end uses the same half-open path pieces, so no reversal of a weight convention is needed.

Consequently Y has a fixed positive probability in a window of size C W_d. Cauchy–Schwarz there and deterministic grouping of intersecting bins give

    B_s ≥ c (s/d)^(1/3),    B_s ≤ C B_t ≤ C′(t/s)^(1/3) B_s
    for s ≤ t ≤ d.                                                (15)

We will prove, for fixed large K and all sufficiently large s ≤ d,

    V_s(K) ≤ C_K B_s.                                             (16)

We also need the following consequence for events E_k of marginal probability ≤ δ in boxes about (i,y_k) of time radius Ls and spatial radius L W_s, L ≥ 1. They may use a fixed number of auxiliary fields, jointly independent across sites with the original field and bases, each weight field having iid geometric marginals. In particular they can use V. For J ≥ C L² and d ≥ 4J² s we will have

    ‖( P(Y in I_k(s), E_k | bases) )_k‖ ≤ C (J² √δ + J^(−2)) B_s. (17)

Use a single joint site vector at each vertex including the fields and all conditioning variables. Auxiliary couplings may vary deterministically with position, and may be chosen separately for each component k provided the conditional law of U still uses just X. Projection of independent inside and outside events then factors. The estimates below are uniform in such choices.

### 6.2 Tests on nested boxes

We give the localization details of (16)–(17). Fix a bin center y and suppose |Y−y| ≤ W_s. Consider radii s,2s,... up to t₀ in (d/4,d/2]. If d < 2s only the comparable-scale bound in §6.4 will be needed. Write J_t for the box about (i,y) of time interval (i−t,i+t] and spatial radius K W_t. Split each side at distances 0,s,2s,4s,..., using half-open bands in increasing time. For each band of length v take the maximum Z_v of the §3.2 controls about y for the original and auxiliary fields. The index v includes the band label when lengths repeat. The controls are independent across bands. For t including this band let Z_v(t) be its conditional mean given the band site vectors retained in J_t. For any fixed t the quantities

    M_v = 2 max_{r ≤ t, band included at r} Z_v(r)

are J_t-measurable, independent across bands and have uniform exponential tails. Indeed the retained sets increase, and the martingale maximal inequality in each integer moment k ≥ 2 bounds the k-norm by twice that of Z_v before the factor 2. These norms grow at most linearly in k, giving the stated tail. We can include 2Z_v in the maximum for a full-field estimate.

Here are the deterministic estimates used with these tests. Take a small fixed α > 0. Suppose all band controls out to radius w are ≤ A(w/v)^α. For any path piece there staying within M W_w, (7) holds with error

    C Q_w (1+A+log(2+M)).                                        (18)

Split at band boundaries and sum, using α < 1/3 and the summable cost of log(W_w/W_v). The same bound holds with the quadratic improvement at velocities |a| ≤ 0.4, by changing the tangent for the **whole piece** as in §3.3. For a chord joining cuts at 0 and ±w relative to i, or at −w and w, of speed at most 0.4 and endpoints within M W_w, there is a path scoring at least the shape minus (18). Join rounded chord positions at the constituent cuts and use the lower estimate of §3.2 on each band. Their slopes are in the lower-bound range for s sufficiently large. Rounding costs O(1) per piece by bounded derivatives. These joins can be taken within

    C (1+M+A) W_w                                                 (19)

of y. Indeed, on a band of size v compare an optimizer to its chord as in §3.3 using (7) with its actual range. At speed up to 0.4+O(1/s) the same quadratic improvement holds, by the spare room up to 0.7. In W_v units the excursion is bounded by C[1+Z_v+log(2+M W_w/W_v)] after absorbing the log of the excursion. Summing or maximizing the bounds gives (19).

Let X_r now be the largest displacement from Y on either side out to radius r divided by W_r. If the two parent chord velocities from Y at 2r are in the 0.4 core, substitution of (19) and the split comparison as in §6.1 imply

    X_r ≤ θ X_(2r) + C(1+A),                                      (20)

where A envelopes the controls at w = 2r and the same fixed θ < 1 may be used. Here M ≤ 2+X_(2r) in the upper bound because |Y−y| ≤ W_s. The comparison needs only that the substituting paths fit in the tested box and that the original piece be optimal there.

Fix H large, H⋆ a sufficiently large fixed multiple of 1+H, and then K sufficiently large depending on both. Call a radius t regular if

* the path in [i−t,i+t] stays within H⋆ W_t of y, and
* Z_v(t) ≤ H(t/v)^α on every constituent band.

At regularity choose a completion of the retained vectors on each band with Z_v ≤ 2 Z_v(t), possible by conditional Markov. This is a deterministic existence argument. The actual path is unchanged inside J_t and maximizes between its endpoints there. The upper bound (18) gives R ≤ C⋆ Q_t for this piece. In each auxiliary field a replacement with the same endpoints and R ≥ −C⋆ Q_t exists in J_t by (18)–(19), using s large for the slope bound and increasing K. The constants C⋆ are independent of K once the paths fit. Only weights with times in the half-open box enter. The left face position is fixed by the endpoints. We can take the lower bound also in U.

We claim that for every prescribed power P, choosing constants in this order, **first** regularity at t on bin selection implies an event measurable in J_t of probability at most C_P(s/t)^P. Here no part of the global path is used to define that event. To verify it, in the just-chosen completion put

    A_r = max_v M_v 2^(−α |log₂(v/r)|)

over the bands up to t. For u between r and t, the controls out to u are bounded by A_r (u/r)^α (u/v)^α. Here u denotes a radius locally. At any scale u the chosen completion also has Z_v ≤ 2H(t/v)^α. Thus the substitutions for (20) fit in J_t at every smaller radius while the parent speeds are small. In (19) the endpoints are within H⋆ W_t, and H(t/u)^α W_u ≤ H W_t. Iterating, as long as all required parent speeds are small,

    X_r ≤ θ^(log₂(t/r)) (H⋆+1) + C(1+A_r).                       (21)

Choose α so θ 2^α < 1. After a bounded number of top scales, A_r ≤ H would make r regular, by (21), the definition of M_v and a sufficiently large H⋆. If in descending order a first excessive speed occurs at r, then 0.4 Q_r ≤ X_r and (21) still holds **at** r. By taking the bottom cutoff s large compared with H⋆ we obtain A_r > H² and Q_r ≤ C(1+A_r). The remaining number of scales is at most C(1+log A_r), chargeable to one maximizing band. With no such stop, a band with M_v > H can be responsible for A_r > H at at most C(1+log(M_v/H)) radii. Thus first regularity implies

    log₂(t/s) ≤ C⋆′ + C ∑_v 1_{M_v>H} (1+log(M_v/H)).             (22)

The coefficient C of the sum is independent of H. This inequality defines the desired local event. At any fixed positive parameter, the exponential moment of each summand tends uniformly to one as H increases, by the exponential tails. There are at most C′(1+log₂(t/s)) independent summands. Exponential Markov with parameter first large for P and then H large gives the claim.

For **no** regular radius the probability intersected with bin selection is ≤ C_P(s/d)^P per bin. Use the full controls in the maxima and start with the actual segment at t₀. Its displacement X_(t₀) has a uniform exponential tail by §6.1. A nonsmall top speed has probability at most C exp(−c Q_d). Otherwise use (21) with X_(t₀) in place of H⋆+1 and no transverse restriction on substitutes. At most C(1+log(1+X_(t₀))) initial scales are needed to reduce that term to one. If a speed stop occurs earlier, Q_r ≤ C(1+X_(t₀)+A_r), so the remaining scales are charged to the same initial term and, if A_r > H², to its maximizing band. A bounded contribution depending on H is harmless. Cauchy–Schwarz separates the initial term in the exponential moment argument. This proves the no-regular bound.

### 6.3 Comparison with an exterior event

For each J_t define an exterior event as follows. There must be positions on the two time faces within H⋆ W_t of y for which the best prefix through the left face and the best suffix **after** the right face, plus 2μt + C⋆ Q_t, reach or exceed the best total score avoiding the sites of J_t. Both exterior pieces must exist. The avoiding score is −∞ if avoidance is impossible. This event uses only exterior weights. Regularity implies it by the bound on the middle score. Conversely, given this event an independent filling of J_t forces every maximizer to touch the box with probability at least κ > 0 by the favorable crossing of §3.3 with gain greater than C⋆. Increase K to fit these crossings. The constants in (22) did not require an upper bound on K.

Let m be the probability of this exterior event conditional on exterior bases and e that of any inside event conditional on inside bases. For an inside event of probability at most δ,

    E[(m e)²] ≤ δ E m²,        ‖m‖₂ ≤ κ^(−1) ‖P(γ touches J_t | X)‖₂.   (23)

The first follows from independence. For the second average the forced-touch comparison over exterior weights given exterior bases, then use contraction of projection from all bases to exterior bases. The touch probability uses the original completion only.

Combining (22) and (23), the norm of the vector over bins for selection and first regularity at t is bounded by

    C_P (t/s)^(1/3−P/2) V_t(K+2).                               (24)

Indeed at most C(t/s)^(2/3) fine centers map to the same nearest t-bin center. This argument also works with a different auxiliary field for each bin. The no-regular event N_k intersected with bin selection has probability bounded by the minimum of C_P(s/d)^P and C exp(−c |y_k|/W_d) by §6.1. For variables L_k of uniformly bounded fourth moments,

    ∑ E |E[L_k 1_{N_k} | bases]|² ≤ C ∑ P(N_k)^(1/2)
                                  ≤ C_P (d/s)^(2/3−P/4).         (25)

This uses Jensen, Cauchy–Schwarz and the geometric mean of the two probability bounds.

### 6.4 Closing the estimates

For d/s bounded, (16) follows from (15) and the expected number of boxes touched, bounded by §6.1. Otherwise split by the selected bin and its first regular radius. At t ≤ J s the touched indices differ from the selected one by at most C_K J^(2/3), so the norm is at most C_K(1+J^(2/3)) B_s by summing shifts. At larger t the same shift count with t/s replaces J, applied to (24). In the no-regular case the shift j satisfies

    |j| ≤ C_K (1+Z′) (d/s)^(2/3)

with Z′ of uniform exponential tail from §6.1. For each j apply (25) after multiplying by (1+|j|(s/d)^(2/3))³ on this event. The required fourth moments follow from that shift restriction. Sum the reciprocal weights, costing C(d/s)^(2/3), and use (15) with P large.

At fixed i,N take the finite supremum of V_s(K)/B_s for bottom cutoff ≤ s ≤ d. Cover K+2 by boundedly many shifts of K. By (15) and (24) the coefficient of this supremum on the right is at most

    C_P ∑_{dyadic R>J} R^(4/3−P/2).

Choose P large, then J large for absorption. This proves (16). In particular (24) is at most C_D (t/s)^(−D) B_s for any prescribed D, fixing the regularity parameters accordingly. For a different fixed box multiple K′ the bound (16) costs at most C(1+K′) by shifts.

For (17) start instead at a radius s′ comparable to L² s large enough for the given boxes to fit, retaining the fine centers. Require J ≥ C L² so s′ ≤ Js. For t ≤ Js′ apply (23) directly with the inside event E_k. By (16) and (15) the norm costs C √δ (t/s)^(2/3) per scale. For t > Js′ replace √δ by C_P(s′/t)^(P/2) from first regularity. The two geometric sums are bounded by C(J²√δ+J^(−2)) B_s for P large. For the no-regular case (25) now has (d/s)^(2/3) (s′/d)^(P/4) on the right up to a constant. Use (15), s′/s ≤ J and d/s′ ≥ 4J to obtain the same bound. This proves (17).

## 7. Block variances and local derivative mass

For a band of width at most s centered at i, d ≥ C₀ s, partition its sites by the transverse bins I_j(s). Let X[j] replace just the base in block j by an independent base. We claim

    ∑_j E[(g(X[j])−g(X))²] ≤ C Q_s² B_s²,                        (26)
    ∑_{v with |time(v)−i| ≤ C₁s} D_v(u) ≥ c s B_s²               (27)

where (27) requires u Q_s ≤ c₀ and s ≥ s₀. All constants are fixed in terms of the weight law. Choose C₀ sufficiently large after C₁. We detail both estimates since one concerns the energy and the other concerns common use of sites.

For (26) couple the auxiliary U[j] using the same completion coins and fresh weights, with X[j] in place of X. Given both bases the mean difference of the scores is the difference of g. By exchangeability it suffices to bound the vector norm of the conditional expectations of (f(U)−f(U[j]))_+. A positive drop requires the original chosen path to use the block. If it selects bin k and the first regular radius for U,U[j] is t, then

    |j−k| ≤ C (t/s)^(2/3),     drop ≤ C Q_t.

The drop bound follows by substituting the auxiliary crossing of §6.2. The changed times are strictly between the cuts (use bands of width s with s large). Estimates (24) and (16) apply at each fixed shift j−k. The cost at ratio R=t/s in vector norm is at most C_D Q_s B_s R^(1−D), summable over dyadic R.

On the no-regular event splice instead at radius t₀ comparable to d. The drop divided by Q_d has bounded moments of all fixed orders uniformly in j on this event. Indeed both cut positions have offsets in W_d units bounded by a variable of exponential tail by §6.1. Use (7) for the original piece and the lower estimate of §3.2 for the other between the same positions, with quadratic loss in those offsets. If the displacement is outside the core, the offset bound is at least c Q_d. Nonnegativity of the replacement then suffices since d/Q_d = Q_d². The shift is bounded as in §6.4. Use (25) with the normalized drop and cubic shift weight, then sum the reciprocal weights. The factors Q_d/Q_s, (d/s)^(2/3) and 1/B_s are all absorbed by choosing P large. This proves (26).

An end band of width a fixed multiple of s can be taken as **one** block. Replace up to a cut at twice that width from the end, using the same estimates from the fixed endpoint. This gives expected squared difference at most C Q_s² without a bin factor, provided N is sufficiently large compared with the width.

For (27), work with U,V completed independently over X. Discard selected mass whose first regular radius exceeds J₀s or is absent. By (24)–(25) and (16) the lost vector norm is ≤ B_s/8 if J₀ and then C₀ are sufficiently large. At every remaining radius t about each bin center apply the tube version of §5.3 with allowance H⋆ and tube radius M W_t for a fixed M > H⋆. The regular U crossing is an optimizer there, since it is globally optimal between its two positions and stays in the tube. The local failure event uses only that tube. Apply (17) with L a constant multiple of M J₀, J a sufficiently large multiple of L², and δ = M^(−D₀) for, say, D₀ = 20. Sum over the fixed number of radii. Choose M large, enlarge C₀ to accommodate J, and finally choose s₀ large and c₀ small for all those applications. This loses at most another B_s/8. All choices are independent of i,N,u in the indicated range.

Let b′_k be the conditional mass given X of the remaining successful selection of bin k. Its vector norm is at least B_s/2. For each k take the union R_k(V) of the reference sets for the finitely many radii. Its size is bounded deterministically by C s and it is contained in a tube of time radius C₁s and spatial radius C₂ W_s. On success at least c s vertices of γ there have U weight at most K and belong to R_k(V). They are all scored sites since d ≥ C₀s with C₀ > C₁. The reference is a function of V alone even though success was a joint event. Taking conditional expectations and using independence given X gives

    c s b′_k ≤ ∑_{v in tube k} h_v P(v in R_k(V) | X),
    c² s² (b′_k)² ≤ C s ∑_{v in tube k} h_v².

The second line is Cauchy–Schwarz and the deterministic reference size bound. The tubes have bounded multiplicity across k. Take expectations, sum and apply (4) to obtain (27).

## 8. Integrating the energy bound

Partition time into two end bands of length comparable to C₀ s and interior bands of length between s/2 and s, with centers satisfying §7. For s₀ ≤ s ≤ c₂ N with c₂ small this is possible by rounding or absorbing a shorter remainder into an end. Use the two end blocks and the interior blocks of (26). For independent base blocks the sum of half the squared replacement differences dominates Var g, since every nonconstant product component is counted at least once. The enlarged derivative neighborhoods in (27) have bounded multiplicity in time. Consequently

    C(u) ≤ A s^(2/3) + B s^(−1/3) D(u)       if u Q_s ≤ c₀.        (28)

For a_N = N^(−1/3) ≤ u ≤ u₀ choose s = ⌊c₃ u^(−3)⌋ with c₃ small enough for both upper restrictions and then u₀ small enough for the lower cutoff and s ≥ c₃ u^(−3)/2. With new positive constants,

    C(u) + B u C′(u) ≤ A u^(−2).

Take 0 < ε < min(1,1/B). Since C ≥ 0,

    (u^ε C(u))′ ≤ (A/B) u^(ε−3).

Integrate from a_N using C(a_N) ≤ C(0) ≤ C′′ N^(2/3). The integral is at most a constant times a_N^(ε−2). Thus C(u) ≤ C′′′ N^(2/3) (u N^(1/3))^(−ε). Below a_N use the variance bound, and above u₀ use monotonicity in (2), increasing constants also for bounded N.

The origin pair is independent of both off-origin fields. Thus the total covariance is C(u) + (1−u) Var W_o and the total variance is Var f + Var W_o, where Var W_o = q/p². Since Var f ≥ c N^(2/3) and ε < 1, (1) follows. Finally u = 1−exp(−t) ≥ (1−exp(−1)) min(t,1). Thus u N^(1/3) diverges for **every** deterministic sequence of the question, including oscillating sequences and t = n^(−1/3) log log n for large n. This proves energy decorrelation. A bound of order o(N) on the expected overlap alone would not justify the integration in (28).
