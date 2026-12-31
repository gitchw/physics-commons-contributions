# Finite boxes and parameter stability for the supercritical finite-connection shape in three dimensions

**Partial result for Physics Commons [PC-91582](https://openrsi.foundation/openrsi-physics/commons/p/PC-091582/).** We give uniform rates for two approximations to the shape. The first replaces infinite-distance rates by finite-box probabilities. The second permits discretization of the percolation parameter. Together they reduce the question to a sequence of finite calculations with an explicit grid and box size, independent of any near-critical exponent. A separate corollary uses a recent preprint to bound these scales by powers of the inverse distance from criticality. We do not identify a limiting body or establish that it exists.

## 1. Statements

Use independent nearest-neighbour bonds of the cubic lattice. Write Λ_r(y) for the closed lattice cube of sup radius r about y, omitting y at the origin. All distances in the proof use the sup norm unless indicated. Write

    τ_p(x) = P_p(x ∈ C(0), |C(0)| < ∞),
    W_p = closure { t : Σ_x exp(t·x) τ_p(x) < ∞ },
    ξ_p(v) = max { t·v : t ∈ W_p },     m_p = ξ_p(e₁),     K_p = W_p / m_p.

Thus ξ is extended homogeneously to all vectors. Fix any p₀ strictly between p_c and 1 and consider p_c < p ≤ p₀. Constants c,C may change and depend at most on p₀ and fixed numerical choices. Logarithms are natural.

**A finite test.** Take L ≥ 16 a multiple of 8. Partition the lattice into cells Q_a of vertices in La + [−L/2,L/2)³, indexed by a ∈ ℤ³. An arm at v means an open connection from v to the boundary of Λ_{L/2}(v) inside that box. Call a good if

1. each of Q_a and its six face neighbours contains an arm vertex, and
2. all arm vertices of Λ_{2L}(La) are connected to one another inside Λ_{4L}(La).

Call L admissible at p when the probability of failure at a given cell is at most η = 2^(−150000). This unoptimized threshold makes the counting estimates below immediate. Only bonds inside Λ_{4L}(La) are tested. Section 2 explains availability.

**Theorem A (one finite box for all targets).** If L is admissible at p, n ≥ C L⁴ is an integer and |x|∞ ≤ n, then

    0 ≤ −log P_p(x ∈ C(0) ⊆ Λ_{8n}) − ξ_p(x) ≤ C m_p L² √n.                  (1)

The event includes the closing of all exits of the actual cluster. It can be tested with bonds incident to Λ_{8n}. For Euclidean unit u let x_n(u) be nu rounded componentwise to a nearest integer, with fixed ties. Put

    F(p,n,u) = −log P_p(x_n(u) ∈ C(0) ⊆ Λ_{8n}).

Then, with h denoting a support function,

    sup_{|u|₂=1} | F(p,n,u)/F(p,n,e₁) − h_{K_p}(u) | ≤ C L² / √n.           (2)

**Theorem B (parameter stability).** If L is admissible at both p and q in the stated interval, then

    sup_{v≠0} | log(ξ_q(v)/ξ_p(v)) | ≤ C L^{3/2} |q−p|,                      (3)
    d_H(K_q,K_p) ≤ C min{1, L^{3/2} |q−p|}.                                  (4)

Here d_H is Euclidean Hausdorff distance. No test at intermediate parameters is needed. In particular the set of subsequential limits at criticality is a nonempty compact connected set of convex bodies. If two limits differ in any direction, every intermediate value in that direction occurs on some limiting body.

**Near-critical consequence.** With the external input [D, Corollary C.2], put β = 1024/α, where α is the positive exponent in [D, Theorem 1.1]. For 0 < δ small, throughout p,q ∈ [p_c+δ,p_c+2δ] one can use the same L ≤ C δ^(−β). Hence (2) has error at most C δ^(−2β)/√n for n ≥ C δ^(−4β), and (4) is bounded by C δ^(−3β/2)|q−p|. Section 6 gives the discrete criterion. Theorems A and B, the connectedness assertion and the discrete criterion are independent of the power law in [D].

## 2. Block facts and the norm

For fixed supercritical p the probability of goodness tends to one. Here are details translating the established good-box result [PG, §3.1, (2)]. Take their spacing N = L/2 and box radius 3N/4. Require their good boxes at all N-grid centres in Λ_{2L}(La), a bounded number. A vertex in this cube lies within N/2 of such a centre. Its arm produces a connected piece of diameter at least N/4 in that box, hence belongs to its unique large crossing component. Adjacent boxes have their crossing components joined inside their union. Indeed a crossing of a common corner subbox of side N/2 in the first large component belongs to the second large component by its diameter. The centres form a connected grid, and the boxes are inside Λ_{4L}(La). Each of the seven required cells contains the box centred at its own centre. Opposite faces of that box are 3N/2 apart, so a crossing supplies an arm vertex. This proves the assertion. At fixed L the failure probability is a finite polynomial, so an L with strict slack works on a neighbourhood of p.

For the quantitative specialization only, the event U_{2L} of [D, Appendix C] at La supplies condition 2. The seven translates of U_L at the cell centres each give a vertex within L/4 of the centre connected to infinity, hence condition 1. Although U involves an infinite event, the two conditions themselves are local. A union bound and [D, Corollary C.2] give failure probability at most

    C exp(−c L (p−p_c)^β).

We use that preprint as a stated input, without assuming any rotational invariance or any critical scaling limit.

Call cells star neighbours if their indices have sup distance one. For any specified set of s cells all bad, the probability is at most η^(s/729) by selecting a largest residue class modulo 9 in the three coordinates. The number of star-connected sets of size s containing a given index is at most 26^(2s) by a tree traversal. Consequently the probability of any such set of size at least t containing the origin with at least half its cells bad is at most C exp(−c t), by summing over subsets. We will also use this with all cells bad and a root anywhere in Λ_s, at the cost of a polynomial factor in s before summation.

For a finite cluster through 0 of diameter at least L, let A be the indices of cells it visits, H the result of filling all finite nearest-neighbour components of the complement of A, and B the inner vertex boundary of H (cells of H with a face neighbour outside H). Then

- H and its complement are nearest-neighbour connected. B lies in A and is star-connected.
- All cells of B are bad. Every vertex of the cluster has an arm, by the diameter assumption. In a good visited cell the cluster must therefore hit every face neighbour.
- B contains indices at both extrema of H in every coordinate. Thus H ⊆ Λ_s for s = |B|, since 0 ∈ H and the star diameter of B is at most s−1.

For the first fact, each filled hole attaches to A. To see boundary connectivity, group cut edges by the equivalence relation generated by lying on a common elementary square. Each class has even parity on each square, hence on each closed walk (commute coordinate steps and cancel reversals). Its parity from a fixed base point defines a potential modulo two constant on each of the two sides of the cut. If the class is nonempty those two constants differ. Thus all cut edges belong to a single class. Their inner endpoints are star-connected. This is the square argument also used in [D, Appendix B].

The counting bound gives

    P_p(L ≤ diam C(0) < ∞, |B| ≥ t) ≤ C exp(−c t).                           (5)

In particular τ_p(x) ≤ C exp(−c |x|∞/L). We record why the exponential rate used below is exactly the support function in the question. By [BHK, Theorem 1.2], conditional on the cluster of x avoiding the boundary of a large cube around x, the connections of x to 0 and x+y are positively correlated. Let the cube grow. Avoidance increases to finiteness, and the simultaneous connections imply the finite connection from 0 to x+y on this conditioning event. Thus

    τ_p(x+y) ≥ τ_p(x) τ_p(y) / P_p(|C(0)| < ∞) ≥ τ_p(x) τ_p(y).

Write a(x) = −log τ_p(x). Subadditivity gives g(x) = lim_{k→∞} a(kx)/k = inf_k a(kx)/k on lattice vectors. Isolating a shortest coordinate path gives a(x) ≤ C(1+|x|∞), uniformly since p ≥ p_c > 0 and p ≤ p₀. With (5), g extends by homogeneity and continuity to a norm. The set {t : t·v ≤ g(v) for every v} has support function g by convex duality. In its interior the transform converges by a ≥ g and a positive linear margin. Outside it a strict violation on a lattice vector makes the terms along its multiples unbounded. Taking the closure identifies the body with W_p. In particular, writing m = m_p and ξ = ξ_p,

    c/L ≤ m ≤ C,    m |v|∞ ≤ ξ(v) ≤ m |v|₁,    τ_p(x) ≤ exp(−ξ(x)).            (6)

The middle bounds follow by sign averaging and coordinate permutations, then the triangle inequality. This also gives the unit octahedron and cube inclusions for K_p already stated in [PC].

## 3. Tilted slabs at a single scale

For |z|∞ = 1 let ρ(z) = max{s ≥ 0 : sz ∈ W_p}. Thus m/3 ≤ ρ(z) ≤ m. For an integer R ≥ 8 define

    b_R(z) = min { a(v)/(z·v) : v ∈ ℤ³, |v|∞ ≤ 8R, R−2 ≤ z·v ≤ R }.

The set is nonempty by a signed coordinate step of length R. We claim that for R ≥ C₀ m L⁴, with C₀ sufficiently large,

    ρ(z) ≤ b_R(z) ≤ ρ(z) + C m L² √(m/R).                                   (7)

The first bound follows from (6). In proving the other bound put λ = min{b_R(z),2m}. We first prove it for λ and then remove the cap.

### 3.1. Choice of a distant target

Fix z. Since ρ(z) is the infimum of ξ(w)/(z·w) over lattice w with z·w > 0, choose w with this ratio below ρ(z)+ε, 0 < ε < m/4. Take x = k w, D = z·x, and let k tend to infinity at fixed p,L,R,z,w. Then a(x)/D tends to that ratio. By (5), for a large absolute constant A₀, the event

    x ∈ C(0), |C(0)| < ∞, |B| ≤ A₀ m D                                      (8)

has probability at least τ_p(x)/2 for all large k. Indeed the discarded tail has exponent greater than 2mD for large k. The cluster diameter exceeds L in this use of B.

### 3.2. Cutting a filled set obliquely

Write f(y)=z·y. By the signed permutation symmetry of (7) take z₁=1 from the outset, before forming the half-open cells. Let V be the union of the microscopic cells in H. For a real height h put

    b(h) = # { a ∈ B : |f(La)−h| ≤ 4L }.

At most L² b(h)² vertices of V have height in [h,h+1), and the same bound holds separately for [h−1,h). To prove this, take an occupied pair of transverse coordinates (y₂,y₃). For a given strip there is exactly one integer first coordinate at each such pair in the full lattice. Keeping y₂ fixed, increase y₃ by one at each step, adjusting y₁ by at most one to stay in the strip. Join consecutive points by one or two coordinate steps. The first exit from the finite V gives an inner boundary cell counted in b(h), since all intermediate heights differ from h by at most 2 and a cell centre differs in height by at most 3L/2. Its second coordinate interval contains y₂. Interchanging 2 and 3 gives the other projection bound. Each projection therefore has size at most L b(h), proving the count. The same walk exits within L b(h)+1 transverse steps, as otherwise the third projection would be too large. In particular each such vertex is within C L (1+b(h)) of a centre in LB, where LB denotes {La : a ∈ B}.

Choose an offset j among 1,…,R and use the levels h_i = j+iR, i = 0,…,M, with h_M the last level strictly below D. Then M ∼ D/R. Summing over offsets counts each boundary cell at most 8L+2 times. Thus on (8) some offset satisfies, with b_i = b(h_i),

    Σ_{i=0}^M b_i ≤ C L |B| / R ≤ C L m D / R.                                (9)

All R offsets will be allowed in the probability bound. No independence is asserted for the selected offset.

### 3.3. Independent slab tests

In each slab S_i = {y : h_i ≤ f(y) < h_{i+1}}, i < M, a path from 0 to x has a crossing subpath. Use the first entrance to heights ≥ h_{i+1} and the last preceding vertex below h_i. Since a step changes height by at most one, the intervening subpath starts at some y_i in the bottom unit strip and ends in the top unit strip. This works even with arbitrary returns to previous slabs.

For fixed offset, counts and starting vertices, test only the bonds with both ends in S_i. Require the component of y_i in this induced slab to be finite, to hit the top unit strip, and to have at most L² b_i² and L² b_{i+1}² vertices in the bottom and top strips, respectively. These conditions are necessary on (8) for the chosen data. The tests are independent across slabs for fixed data.

There are at most 6 L²(b_i²+b_{i+1}²) bonds from that component out of the slab. Conditionally on the internal bonds, closing those exit bonds has probability at least (1−p₀) raised to that upper bound on their number. It turns the slab component into a finite full-lattice cluster. The top endpoint v+y_i has R−2 ≤ f(v) ≤ R. For |v|∞ ≤ 8R its probability of finite connection is at most exp(−λ(R−2)). The probability of any finite connection beyond radius 8R is at most C R² exp(−8mR) by the sphere at radius 8R and (6). Thus the test probability is bounded by

    min{ 1, C R³ exp[−λ(R−2) + C L²(b_i²+b_{i+1}²)] }.

This uses independent exit bonds only in a single-slab estimate. No bonds between slabs enter the joint tests. Taking logs and using min{a,b²} ≤ √a b for nonnegative a,b gives an upper bound

    −λR + C log R + C L √(mR) (b_i+b_{i+1}).                                 (10)

Here λ ≤ 2m ≤ C. Capping at probability one before summing is important because (9) controls a first moment.

### 3.4. Counting starting vertices

The number of possible data sets is at most exp(C M log R) for each offset, for all large k. Here and below R ≥ C₀ m L⁴, so R ≥ L by (6) and the choice of C₀. The count vectors in (9) have total at most C L m M, giving the bound by weak compositions. To count the starting vertices, there is a walk from 0 through LB of length at most C L |B| in coordinate steps, by a star spanning tree and the location bound in Section 2. Detour from this walk to each y_i and back at cost C L (1+b_i) using Section 3.2. The total length is at most C L m D by (8), (9) and mR ≥ 1.

Record the M starting vertices in the order of these visits, as increments from the previous one starting at 0. Their total ℓ¹ length is at most C L m R M. The number of lists is at most

    2^(3M) binom(⌊C L m R M⌋+3M, 3M) ≤ exp(C M log R).

The offset and the height of each vertex determine its slab. No ordering factor is necessary. We count only these lists and the b_i, without specifying the entire enclosing boundary.

Multiplying (10) in exponential form, using (9), and taking the union over data and offsets gives, on dividing the negative log by D and taking k to infinity,

    ξ(w)/(z·w) ≥ λ − C (log R)/R − C L² m √(m/R).

In this display the factor 2 in (8) and the number R of offsets contribute zero in the limit. Send ε to zero. Since m ≥ c/L, the logarithmic term is absorbed by the last term (log R ≤ C √R). For sufficiently large C₀ the resulting error is at most m/2. As ρ(z) ≤ m, λ < 2m and the cap is inactive. This proves (7), with constants independent of the tilt.

## 4. From radial costs to all lattice targets

At scale R as in (7), form the polytope

    P_R = { t : t·v ≤ a(v) for every lattice v with R/4 ≤ |v|∞ ≤ 8R }.

It contains W_p by (6). Every candidate in b_R has |v|∞ ≥ (R−2)/3 ≥ R/4. Comparing the radial functions along every z in (7) and using ρ(z) ≥ m/3 gives

    W_p ⊆ P_R ⊆ (1 + C L² √(m/R)) W_p.                                       (11)

We spell out the rounding step because a statement for radial functions alone would not bound the probability at a prescribed target. For x ≠ 0 one can write

    x = Σ_j r_j v_j,     r_j ≥ 0,     Σ_j r_j a(v_j) = h_{P_R}(x),

with at most four vectors from the defining shell. Indeed the polar of P_R is the convex hull of v/a(v) over the shell, by separation. This hull contains x/h_{P_R}(x), which is a convex combination of at most four points (eliminate affine dependencies). Multiplying by h_{P_R}(x) gives the representation.

Write E(x) = a(x)−ξ(x) ≥ 0. Round each r_j down and let y be the integral remainder. Then |y|∞ ≤ 32R, and ξ(y) is at most the cost of the fractional parts by (6) and the triangle inequality. By subadditivity and (11),

    E(x) ≤ E(y) + C L² √(m/R) ξ(x).

If d = |x|∞ is at least A m L⁴ for a sufficiently large constant A, use R = ⌊d/128⌋. It satisfies the threshold in (7), and |y|∞ ≤ d/4. The error increment is at most C m L² √(m d). Iterate until the remaining radius is below A m L⁴, where the isolated-path bound gives E ≤ C m L⁴, also at 0. Summing the geometric series yields

    0 ≤ a(x)−ξ(x) ≤ C m (L⁴ + L² √(m |x|∞)).                                  (12)

For |x|∞ ≤ n and n ≥ C L⁴ this is at most C m L² √n, and a(x) ≤ 4mn by increasing the threshold constant. Removing finite clusters that leave Λ_{8n} costs at most C n² exp(−8mn) in probability by (6). Since mn ≥ c n/L, this is at most half of τ_p(x) on the stated range after increasing the constant. The negative log increases by at most log 2. This proves (1). Rounding nu changes ξ by at most 3m/2. Now F(p,n,e₁) ≥ mn and ξ(u)/m ≤ √3. Dividing (1) for both targets by the same axial value proves (2).

## 5. A finite observation procedure and the parameter bound

We show that at the exponential scale of a distant finite connection, a deterministic procedure need only inspect O(L³ ξ_p(x)) independent bonds. Its output certifies both connectivity and finiteness. This improves the parameter comparison one would obtain by revealing an entire cube around x.

### 5.1. Path localization

Here is the square detour of [GP, Lemma 2.8] in the present notation. Let I be a finite nearest-neighbour connected set of indices, J the union of all bad star components meeting I, and assume J is finite. Let U consist of I, J and all star neighbours of J. The set U is nearest-neighbour connected (replace a diagonal step by coordinate steps in its unit cube), and U outside J consists entirely of good cells.

For two indices in U outside J that are joined in the complement of J, there is such a path within U outside J. Take a path in U and a path avoiding J. Their symmetric difference as edge chains modulo two is a sum of elementary square boundaries by commuting and cancelling steps. Add to the first path just the boundaries of squares meeting J in this sum. The resulting chain is in U. It also equals the second path plus the boundaries of squares missing J, hence avoids J. Its odd-degree endpoints give the required path. Equal endpoints require only the trivial path.

Inspect all bonds internal to Λ_{4L}(La) for a ∈ U. In any configuration agreeing on these observations, consider an open path whose endpoint cells are in U and each of whose vertices has an arm. The two endpoints are then connected using only inspected open bonds. Indeed, on its sequence of cells, split the path at visits to J. Bonds touching J along the path are inspected. Each remaining run avoids J and has endpoint cells in U outside J, since any neighbour of J is in U. The square detour gives a path of good cells in U between those cells. At each end the original arm vertex belongs to the common component in its good cell's test. Consecutive good cells share an arm vertex in one of their two cells by condition 1, and both tests include it by condition 2. All these joins use inspected bonds. The same argument works for a run in a single cell. The arm property at the endpoints of a run is determined in the inspected boxes even if the given path leaves the inspected region.

### 5.2. Certifying finiteness

Fix a nonzero lattice direction w, let x = k w and t = ξ_p(x). Let I consist of a deterministic shortest coordinate path from index 0 to the cell of x, together with the index ray segment from 0 to ⌈A₁ t⌉ e₁. This is a fixed set once p,L,x have been specified. By (6), |I| ≤ C(A₁) t for all large k. Compute J by testing I and exploring every bad star component it meets, including its neighbours. Read the boxes of U as above. Abort if the total number of distinct bonds queried would exceed

    N = ⌈A₂ L³ t⌉.

Use a deterministic order and never reread a bond. Accept if 0 and x connect using inspected open bonds and the component of 0 remains finite when every uninspected bond is declared open. The second check is finite. Take a box strictly enclosing all observed edges and 0, and reject if its boundary can be reached in that completion. Acceptance always implies the target event.

On a finite connection to x with |B| ≤ A₁ t and no abort, B is contained in J. In fact the ray meets B by the extrema bound in Section 2, and B is a bad star-connected set. More explicitly, the first index outside H on the positive ray has a predecessor in B at distance at most |B|. The true connecting path has arms at every vertex for large k. Localization supplies the inspected open connection. If the all-open completion connected 0 to infinity, follow an infinite simple open path to its first cell outside H. That cell is a neighbour of B and lies in U. Every vertex of this prefix has an arm by continuation along the infinite path. Localization would connect 0 by inspected open bonds to a vertex outside H, impossible in the true configuration. Hence the test accepts. This argument does not require discovering the holes or even identifying B.

The probability of losing a finite connection through |B| > A₁ t is at most C exp(−c A₁ t) by (5). For the budget, I ∪ J is star-connected, contains 0 and has at most |I| good sites. The counting estimate of Section 2 shows that its size exceeds s ≥ 2|I| with probability at most C exp(−c s), including the infinite case by truncation. Since |U| ≤ |I|+27|J| and each box costs at most C L³ bonds, first choosing A₁ and then A₂ sufficiently large makes the total loss at most C exp(−3t). Thus for the acceptance event E_k,

    P_p(E_k) = exp(−t + o(t)),    P_q(E_k) ≤ τ_q(x)                            (13)

for every q, with the same decision rule in the two measures. The first assertion follows from the ray limit of Section 2. The rule can depend on a real-valued rate for this comparison proof. Formula (2) itself uses no such oracle.

### 5.3. Changing the bond parameter

Pad the procedure to N distinct queries, ignoring extra answers. By independence the ordered answers have the law of N independent Bernoulli variables under either parameter, even though the edge labels depend on previous answers. For a string of answers s let Z = log(P_p(s)/P_q(s)), a sum of N single-bit log ratios. Put Δ = |p−q|. As both parameters stay in [p_c,p₀], each summand has range length ≤ C Δ and mean under p at most C Δ², by Taylor expansion. For Δ > 0,

    P_p(Z > C N Δ² + C Δ √(Nt)) ≤ exp(−3t)

with sufficiently large constants. Indeed the log moment generating function of each centred summand has second derivative equal to its variance under exponential tilt, bounded by the squared range length. Integrating twice and optimizing the exponential Markov bound gives the display. For Δ = 0 the comparison is immediate.

On the remaining part of E_k, change measure using exp(−Z). From (13), dividing negative logs by t and taking k to infinity yields

    ξ_q(w)/ξ_p(w) ≤ 1 + C L^{3/2} Δ + C L³ Δ².

Taking logs, using 1+Cs+Cs² ≤ (1+C' s)² for s ≥ 0, and repeating with the parameters reversed proves (3) on lattice vectors. Homogeneity and continuity extend it to all directions. Apply the bound also at e₁. The normalized support functions are bounded by √3, and hence their absolute difference is at most √3 times the difference of their logs in absolute value. For compact convex bodies the sup distance of support functions on the Euclidean sphere equals d_H, by applying separation to inclusion in the other body plus a Euclidean ball. This proves (4).

## 6. Implications for the limit

**Structure without a power-law input.** At every fixed p in (p_c,1), choose a test with slack as in Section 2. Equation (4) makes p ↦ K_p locally Lipschitz. All K_p lie between the unit octahedron and the cube, so their support functions are bounded by √3 and √3-Lipschitz on the sphere. They are precompact in the uniform norm: take a subsequence convergent on a countable dense set, then use finite nets. Limits are support functions by preservation of sublinearity after homogeneous extension. The cluster set at p_c is the nested intersection of the compact connected closures of the images of shrinking open intervals above p_c. It is nonempty and connected (a separation of the intersection would separate a sufficiently late compact member). Evaluation in a fixed direction is continuous. Thus two different directional subsequential values force an entire interval of such values. In particular, if uniqueness fails, there must be uncountably many limiting shapes.

**A finite sequence of tests at each stage, without a power-law input.** The procedure does not take p_c or any unknown exponent as input. At stage T = 16,24,32,… proceed as follows.

1. For j = 1,…,T²−1, call q = j/T² successful if at least one test size L = 16,24,…,T has failure probability at most η/2 at q. This adds slack to Section 1.
2. Define g_T as the start of the last uninterrupted run of successes, taking g_T = 1 if the highest grid point fails. Equivalently g_T is one grid step above the largest failing point, or 1/T² if none fails. Set g_8 = 1.
3. Retain all grid points q with g_T ≤ q ≤ max{g_T, g_{T−8} + 1/T²}. For each retained q use the function u ↦ F(q,T⁶,u)/F(q,T⁶,e₁). Skip empty stages.

These calculations involve only finitely many probabilities at rational parameters. The rounding in F gives finitely many outputs on the sphere, with the sets of directions specified by coordinate inequalities. The functions need not be support functions. The family of all their subsequential uniform limits as T tends to infinity is **exactly** the set of support functions of subsequential limits in PC-91582. Thus a unique limit, or specifically the ball, can be tested by convergence of this one sequence of finite families, flattening each stage in any order. This is an asymptotic criterion. The box sizes and number of configurations preclude a claim of numerical practicality.

Here are the details ensuring that no critical parameters or directions are lost.

- A passing parameter is supercritical. Indeed if the good component of the origin is finite and nonempty on the index lattice, fill its holes. The exterior face neighbours of the filled set form a star-connected set of bad cells, by the same cut argument as in Section 2 on the other side. Its coordinate extrema enclose 0, so a boundary of size s is in Λ_s. Including a bad origin, the exceptional probability is at most

      η + Σ_{s≥1} (2s+1)³ 26^(2s) η^(s/729) < 1.

  This remains true with 2η in place of η. An infinite good path yields an infinite open cluster by the shared-arm joins of Section 5.1. Positive probability of such a cluster implies positive percolation probability at the origin by countability and translation invariance. Polynomial continuity of the test allows a small decrease of the parameter before applying the same argument, proving strict supercriticality.
- We have g_T > p_c and g_T → p_c. Indeed on any compact interval [p_c+ε,1] each p has some L with failure probability strictly below η/2 by Section 2 (trivially at 1). The same L works on a relative neighbourhood by continuity. A finite subcover shows that every grid point in the interval succeeds for all sufficiently large T. In particular the final run is eventually nonempty. All retained q therefore tend uniformly to p_c and eventually lie below p₀. Since L ≤ T, (2) gives a uniform error C/T. Precompactness proves one inclusion.
- Conversely let p tend to p_c from above and choose the first T with g_T ≤ p. Necessarily T → ∞, since every fixed g_T exceeds p_c. Rounding p **up** to a grid point q at this stage gives g_T ≤ q ≤ g_{T−8} + 1/T², with q < 1 for large T. Thus q is retained, regardless of any nonmonotonicity of the tests or thresholds. Its successful L ≤ T is admissible at p as well for large T. In fact the failure event uses at most C L³ bits. For any event on b independent bits its probability derivative at r is the covariance of the indicator with the sum of the bits divided by r(1−r), by differentiating the product weights. Cauchy–Schwarz bounds this by C √b in our parameter interval. The failure probability changes by at most C T^(−1/2) < η/2 eventually. Equations (4) and (2) now give a uniform error at most C(T^(−1/2)+T^(−1)) relative to h_{K_p}. Along any sequence realizing a limiting shape, pass to strictly increasing T. This proves the converse.

**Optional scale bound with [D].** The union bound in Section 2 implies g_T ≤ p_c+C T^(−1/β)+T^(−2) for large T using L = T alone. For p = p_c+δ the first stage in the converse thus satisfies T ≤ C δ^(−β) for small δ. No claim of polynomial running time is made.

In particular the ball assertion is equivalent to the maximum uniform deviation from 1 among the retained functions tending to zero. None of the estimates above shows that this last deviation vanishes.

## 7. Context and sources

- [PC] [Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091582/) and [Xiaotian Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15753). The symmetry bounds, the support-function metric and the dense-direction observation are in the proposal.
- [BHK] J. van den Berg, O. Häggström and J. Kahn, [Some Conditional Correlation Inequalities for Percolation and Related Processes](https://arxiv.org/pdf/math/0408176), Theorem 1.2. This supplies the conditional inequality in Section 2.
- [PG] C. Panagiotis and A. Georgakopoulos, [Analyticity of the percolation density θ in all dimensions](https://arxiv.org/pdf/2001.09178), §3.1 and Lemmas 3.2–3.6. We use the fixed-p box input and adapt the idea of controlling an enclosing component of bad boxes. Our decision procedure uses a deterministic search segment and a path detour.
- [GP] C. Gorski and E. B. Procaccia, [Chemical distance in graphs of polynomial growth](https://arxiv.org/pdf/2507.09120), Lemmas 2.3 and 2.8. Their localization for open paths gives the square detour in Section 5. We also need a certificate excluding an infinite continuation and control the probability cost at the finite-connection rate.
- [D] D. Demin, [Polynomial one-arm decay and the correlation length in Bernoulli percolation](https://zenodo.org/records/25188363), v2.0, 14 December 2026, Appendix B and Corollary C.2. Only the bounds in powers of the inverse parameter gap use the local uniqueness estimate from this recent preprint. The elementary boundary connectivity argument is given in Section 2.
- A. Fribergh and A. Hammond, [Mass gap for finite connections in supercritical percolation](https://arxiv.org/pdf/2611.31981v1), Eq. (1), Theorem 1.4 and §1.4. Y. Aoun and K. Khettabi, [Non-perturbative finite connectivities in supercritical Bernoulli percolation on ℤᵈ with d ≥ 3](https://arxiv.org/pdf/2610.08682), Theorems 1.1–1.2 and (3). Their fixed-p asymptotics are sharper in distance at fixed p. Our estimates quantify the error on a scale determined by a local event as p varies. We do not use a uniform version of their asymptotics.
- H. Duminil-Copin, [Limit of the Wulff crystal when approaching criticality for site percolation on the triangular lattice](https://arxiv.org/pdf/1305.6034), Theorem 1.1. This is background on the planar analogy. All probabilities in our argument concern the cubic bond model.
