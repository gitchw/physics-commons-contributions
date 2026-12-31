# Chemical clocks on critical FK clusters

## 1. Statements

Work on the nearest-neighbour square lattice at the self-dual critical point with fixed cluster weight 1 ≤ q < 4, so the edge parameter is √q/(1+√q). In the application to PC-8522 take q = 2. Use free boundary conditions on Sₙ = [0,n]², integer vertices, and the map f(x) = x/n. All boxes and diameters in the lattice use the sup norm. A path uses only open edges, and its cost is the number of edges. D is graph distance in the actual cluster, allowing paths throughout Sₙ. Put

    ρ(x,y) = (1/n) min {diam P : P joins x to y in Sₙ},
    μ = counting measure on the cluster divided by n² π(n),
    π(r) = Φ(0 ↔ ∂Bᵣ),     Bᵣ = [−r,r]²,

where Φ denotes the critical infinite-volume law. The minimum diameter defines a metric by concatenation, dominates projected distance and has cluster diameter equal to projected diameter. Write "macroscopic" at cutoff b for clusters of projected diameter at least b, where 0 < b ≤ 1 is fixed. No boundary vertices are identified.

### A quantile and a reduction on the full sequence

For a sufficiently small **fixed** p > 0 let

    Fₘ(t) = {some path in B₂ₘ has diameter ≥ m and cost ≤ t},
    aₘ = min {integer t : Φ(Fₘ(t)) ≥ p}.                       (1)

B₂ₘ means the box of radius 2m. This probability is unconditional. The quantile exists by rectangle crossings, and m ≤ aₘ ≤ (4m+1)² by loop erasure between two witnesses of the diameter.

**Theorem 1.** For some 1 < s < 2 and A,C finite,

    aₘ ≤ C (m/n)^s aₙ                         if n ≥ A m.    (2)

For any deterministic positive sequence uₙ, the following are equivalent.

1. The macroscopic clusters with metric D/uₙ, measure μ and map f are tight in Gromov–Hausdorff–Prokhorov–function topology, for every cutoff.
2. uₙ is comparable to aₙ by two positive constants and the macroscopic clusters with metric D/aₙ alone are tight in ordinary Gromov–Hausdorff topology, for every cutoff.

In fact, tightness of just the maximum D/aₙ diameter among clusters of projected diameter ≥ 1/2 implies a polynomial comparison aₙ ≤ C(n/m)^B aₘ for all m ≤ n with some finite B > 2, and the full-sequence short-path estimate (4) below. This implication does not assert GH tightness from diameter bounds.

Tightness of collections means tight counts and simultaneous compact containment of the members with arbitrarily high probability. Equivalently use finite lists up to permutation with different counts in separate components. The function is the spatial map to the closed unit square.

### Unconditional partial compactness

**Theorem 2.** For every B > 2 there is a deterministic union G of dyadic blocks of integers (2^(k−1), 2^k] with lower density of block indices at least

    1 − (2−s)/(B−s)

and with

    aₙ ≤ C_B (n/m)^B aₘ                  (n in G, 1 ≤ m ≤ n).  (3)

For example B = 3 gives strictly more than half the indices. For any set of n satisfying (3) with a fixed constant, all integer 1 ≤ r ≤ n and 0 < t ≤ 1,

    P(∃ path in Sₙ of diameter ≥ r and cost ≤ t (r/n)^B aₙ)
        ≤ C (n/r)² exp(−c t^(−1/(B−1))).                       (4)

In particular, for each β > B, simultaneously on every cluster,

    ρ(x,y) ≤ Kₙ (D(x,y)/aₙ)^(1/β),                              (5)

with Kₙ tight, even with uniformly bounded moments of every fixed order. The same bound with projected diameter on the left holds for any path and its own cost. Constants may depend on the fixed exponents and comparison constants.

**Theorem 3.** Without any upper-tail assumption, along G the following data are jointly tight on each macroscopic cluster.

* The compact reference space with metric ρ, measure μ and map f.
* The closed graph of the normalized chemical distance in the product of two copies of this reference space and [0,∞], the latter compactified by t ↦ t/(1+t).
* For each positive integer T, the collection of time graphs of **all** directed discrete shortest paths of duration at most T. A path (v₀,…,vₗ) has graph {(i/aₙ,vᵢ) : 0 ≤ i ≤ l} in [0,T] times the reference space. Include one-point paths.

The topology for the last two items is Hausdorff after common isometric embedding of the reference spaces, using Hausdorff twice for collections of time graphs. In every joint subsequential limit, almost surely on every retained cluster,

* the measure has full support,
* zero in the limiting distance graph occurs exactly over the diagonal,
* every limiting time graph is a continuous path on an interval starting at zero, Hölder of order 1/β for each β > B, and each subinterval's duration belongs to the distance graph over its endpoints,
* **every nonempty relatively open set contains an entire limiting path with distinct projected endpoints**, already for T = 1.

These statements also hold on the full sequence under the diameter hypothesis in Theorem 1 with the resulting B. For FK-Ising one may adjoin the converging interface ensemble and take joint subsequences. This uses tightness of that additional coordinate only. The interface marginal is the one in the given CLE prior.

A limiting distance graph can a priori have several values over a pair or include infinity. A limit of shortest paths need not minimize an identified continuum metric. Neither the upper modulus of D/aₙ in ρ nor uniqueness of a limiting metric is claimed.

## 2. Inputs

Links and locators are in [README.md](README.md).

* Duminil-Copin, Manolescu and Tassion (DMT), (1.2), (1.11), Theorem 1.2, Proposition 1.3, §2, Proposition 6.3 and the proof of Lemma 7.8. In particular, events read in the half-size concentric box have probabilities comparable under arbitrary exterior conditions and Φ, by (2.4) and spatial Markov. We use comparison with free conditions on a subgraph, positive association, and square-lattice critical planar duality. The last follows by complementing dual edges in the finite planar FK formula, which interchanges free and wired and sends the edge odds v to q/v, then taking the unique infinite-volume limit.
* Aizenman and Burchard (AB), roughness estimate (6.8) with (1.17) and (1.21), for **some** s > 1. We use the exponent range in the proof on pp. 32–33, where γ^s < √(m(m+1)) in their notation. We do not use the apparently reversed inequality on s in the preprint's introductory Theorem 1.3.

Upper bounds for increasing events under Φ transfer to the free square. For lower bounds inside a revealed region we use free comparisons. Constants c,C may change between displays.

## 3. Fast cells and the lower tail

Tile the lattice vertices into translates of [0,m−1]² by mℤ². Call a cell with lower corner z fast if the translate by z of Fₘ(aₘ−1) occurs. Its probability under Φ is less than p, including when (1) has a jump. For cells with indices in one residue class modulo 12 in both coordinates, the boxes z+B₄ₘ are disjoint. By conditioning successively outside such boxes and using DMT (2.4), the probability of any k specified cells of that class all being fast is at most (C₀p)^k.

For a connected set of l cells (even allowing diagonal adjacency), if at least half are fast there is a same-class subset of at least l/288 fast cells. There are at most 2^l subsets and at most 8^(2l) connected sets containing a given cell by a doubled spanning-tree walk. Fix p so small that 128(C₀p)^(1/288) < 1/2. It can be decreased for the fixed crossing requirements in §5 before fixing any p-dependent constants. Thus in a window of side O(N), N ≥ m, the probability of **any** such set of size ≥ L meeting the window is at most

    C (N/m)² exp(−c L).                                        (6)

An open path of diameter r ≥ 2m visiting l cells has l ≥ r/m. From any visited vertex at least one direction along the path reaches sup distance m from that vertex. Stop there. The resulting piece lies in the cell's z+B₂ₘ. For a nonfast cell it costs at least aₘ. If fewer than half the cells are fast, summing over a largest residue class of the nonfast cells gives at least l aₘ/288 steps, since the pieces lie in disjoint boxes. Thus for r ≥ 2m in a window of side O(N), N ≥ r,

    P(∃ path of diameter ≥ r with cost < (r/m) aₘ/288)
        ≤ C (N/m)² exp(−c r/m).                                (7)

This argument uses neither independence nor a BK inequality.

To get (2), use AB in B₂ₙ scaled by 1/n, under Φ, with the finite family of simple open lattice paths. Here are details on its hypothesis H2. In the middle of each well-separated test rectangle of long side L lattice units take a lattice-centred square of radius floor(L/10) about a nearest lattice point to its centre. For sufficiently large L and a fixed thin aspect ratio with half-width < L/200, a longitudinal traversal enters the concentric box of radius floor(L/40) and exits twice that box. Indeed it hits the transverse midsection, with at most two lattice units of rounding. A surrounding dual circuit between those radii prevents this. Its conditional probability given the exterior of the testing square is uniformly positive by duality and the circuit estimate in this buffered annulus, with harmless lattice rounding or four fixed-aspect dual rectangle crossings. The testing squares are disjoint by AB separation. For lengths between one lattice spacing and the fixed large cutoff, close all edges whose relative interiors meet the rectangle. This costs bounded conditional probability by finite energy and prevents traversal. Such edge sets for distinct separated small rectangles are disjoint since their distance is at least one, and they miss the testing squares of large rectangles. Multiplying conditional bounds gives H2 uniformly in arbitrary orientations.

Hence for some 1 < s < 2 and cₚ > 0, with probability ≥ 1−p/4, every simple path of diameter ≥ n in B₂ₙ visits ≥ cₚ(n/m)^s cells whenever n/m is sufficiently large. Indeed the cells enlarged by one lattice spacing cover the polygonal path with Euclidean diameters ≤ 4m, so this follows from the simultaneous covering bound from AB. We only need large n, ensured by n/m large. A witness in (1) may always be reduced to a simple one. By (6) with L = cₚ(n/m)^s the exceptional probability for the fast-cell count is less than p/4 for n/m ≥ A. Intersect both good events with Fₙ(aₙ), of probability ≥ p. The cost estimate l aₘ/288 on this nonempty intersection proves (2).

## 4. Deterministic selection and continuity

Set Vₖ = max over integers 1 ≤ i ≤ 2^k of log₂(aᵢ/i^s), k ≥ 0. It is nondecreasing and Vₖ ≤ (2−s)k + O(1). Retain k ≥ 1 precisely when

    Vₖ − Vⱼ ≤ (B−s)(k−j)       for all 0 ≤ j < k.               (8)

Among 1,…,K the number discarded is at most (V_K−V₀)/(B−s). Indeed take the last discarded k and a violating j, charge the interval (j,k] against its increment, then work backwards from j. The charged intervals are disjoint and cover all discarded indices. This proves the density claim.

Suppose n belongs to a retained block k. For any 1 ≤ m ≤ n put j = max(0, floor(log₂(m/A))). By enlarging A to at least 2 we have j < k. If m ≥ A, (2) gives log₂(aₘ/m^s) ≥ Vⱼ − O(1). The same holds for m < A by changing the constant. Since k−j ≤ log₂(n/m)+O(1), (8) proves (3).

To see (4), write H = t^(−1/(B−1)). For large H choose m = ceil(L r/H) with a fixed large L. If the event is possible then

    r ≤ t(r/n)^B aₙ ≤ C_B a₁ t r^B,

so H ≤ C' r. Taking L ≥ C' ensures Lr/H ≤ m ≤ 2Lr/H. For H ≥ 4L we may apply (7). By (3),

    (r/m) aₘ/288 ≥ (m/r)^(B−1) (r/n)^B aₙ / (288 C_B)
                  > t (r/n)^B aₙ

if L is large enough. Absorb the polynomial in H from (7) into its exponential. For bounded H increase the prefactor. This proves (4), also under any full-sequence version of (3).

For a path whose diameter is in [r,2r), take r a power of two. A violation of diam(P)/n ≤ K (cost(P)/aₙ)^(1/β) entails the event in (4) with t = (2/K)^β (r/n)^(β−B). For K ≥ 2 the sum over r is bounded by C exp(−c K^(β/(B−1))) since n/r grows geometrically. Apply this to shortest paths to obtain (5).

## 5. Full-sequence reduction

First note two uniform bounds.

* In a fixed-aspect rectangle the number of vertex-disjoint vertical open crossings has an exponential tail, uniformly for restrictions of the free square. Dominate by Φ. In the dual take a horizontal rectangle extending past both vertical sides and lying strictly between the top and bottom levels. Use height floor(h/2) for primal height h and a sufficiently large fixed integer aspect ratio. For h bounded the assertion follows from the width bound. Each dual horizontal crossing uses a distinct dual defect (a closed dual edge) for each disjoint primal crossing. Under the infinite-volume self-dual law the minimum defect count has a geometric upper tail by the proof of DMT Lemma 7.8. Specifically, the chance to succeed with one more allowance, given failure so far, is uniformly positive in that exploration. We use only this bound for flat rectangles.
* For each b, the number of macroscopic clusters and the sums of their covering numbers at any fixed positive ρ-radius are tight. To see this, choose h = floor(δ n) with δ small compared to b and the desired radius. In each cell of side h choose a maximal set of vertices separated by more than 6h/n in ρ, pooling the macroscopic clusters and taking distance across clusters infinite. From each such point a path goes to distance 2h from the point. These stopped paths are disjoint since an intersection would give a connection of diameter at most 5h. Each contains a crossing between consecutive horizontal or vertical grid lines h apart, inside the cell expanded by 2h on every side. There are boundedly many choices of such strips per cell. The preceding bound applied to the containing rectangles controls the number selected. There are O(δ^(−2)) cells. Bounded small n can be handled separately. This also bounds counts by taking one fixed radius.

For the measures, each vertex of a macroscopic cluster has an arm to distance floor(bn/2). Thus the expectation of their total μ is bounded by C_b, by domination and fixed-ratio comparison of π (proved in §6). Consequently the reference spaces with μ and f are jointly tight, since f is 1-Lipschitz in ρ. We use here and below the elementary compactness criterion for compact marked metric spaces. Uniform diameter and covering bounds allow subsequential isometric embeddings with Hausdorff convergence in a common compact space by GH compactness. Bounded measures admit weakly convergent subsequences there. Equicontinuity and compact range imply the converging subsequential graphs of maps are graphs of continuous maps. Conversely convergence with maps entails uniform equicontinuity by uniform continuity of the limiting map. To use the criterion in probability take simultaneous bounds at a countable sequence of radii with summable error budgets.

Suppose now D/uₙ gives tightness with the spatial maps as in Theorem 1. The free square has a left-right crossing with probability ≥ c₁ > 0. Require p < c₁/2. The probability in the square of any path of diameter n and cost < aₙ is less than p by domination and (1). Thus with probability at least c₁/2 some macroscopic D-diameter is at least aₙ. Tightness implies aₙ/uₙ is bounded. Conversely put m = floor(n/M) with fixed M > max(A,12). Fit a translate of B₄ₘ inside Sₙ. The event Fₘ(aₘ) in its inner box has probability ≥ c p by mixing. It gives two vertices in a cluster of projected diameter ≥ 1/(2M), separated by at least that much in projection, with D ≤ aₘ ≤ C aₙ by (2). Equicontinuity in probability excludes any subsequence with uₙ/aₙ tending to infinity. Forgetting marks and scaling by bounded factors now gives ordinary GH tightness at aₙ.

For the converse we prove the promised implication from the diameter hypothesis. Let m ≥ 4 and m ≤ n ≤ 2m. Place four squares of side m with common bottom level, shifted successively by floor(m/2) horizontally. Their total span is at least 2m and they fit in B₂ₙ. Ask for horizontal crossings of each square and vertical crossings of the three consecutive overlaps. For each of these seven requirements also demand that **some** witness crossing have every pair of its vertices at distance ≤ H aₘ measured in its associated m-square. For an overlap use the left square of the pair. The connector crossing must stay in the overlap, while the paths bounding the distances between its vertices may use that entire left square.

Each enriched event is increasing, since a fixed witness persists and distances can decrease. Under the free law of its associated square, each plain requirement has probability ≥ c₂ > 0 by rectangle estimates and domination. Every witness belongs to a cluster spanning that square in one direction. Thus for H sufficiently large, uniformly in m, each enriched event has probability ≥ c₂/2 by the diameter hypothesis. Under Φ all seven occur together with probability ≥ (c₂/2)^7 by domination and FKG. Choose p less than this last **fixed** bound, independent of H, as well as the earlier bounds and the uniform lower bound assuring (1). Intersecting adjacent witnesses share lattice vertices by planarity. Starting on the extreme left and ending on the extreme right, use at most seven paths of length ≤ H aₘ to join successive intersections. This proves aₙ ≤ 7H aₘ. Bounded m can be absorbed in the constant. Iterating for ratios at most two proves (3) for all n with some B > 2.

Ordinary GH tightness for D/aₙ supplies this diameter hypothesis. Now (5) gives equicontinuity for the projections. The total mass bound and compactness criterion give GHPf tightness, also after uniformly comparable rescaling. This proves Theorem 1.

## 6. Attaching both mass and a short path

This section gives a local lower bound in every macroscopic cluster. It uses no chemical upper tail. All constants can depend on the p fixed above.

### Volume in a box

Write α(r,R) for the infinite-volume probability of an arm from Bᵣ to ∂B_R. For 1 ≤ r ≤ R,

    π(R) ≍ π(r) α(r,R),       π(r)/π(R) ≤ C R/r.                (9)

The first comparison follows from DMT Proposition 6.3 for a single arm, with the bounded innermost scale handled by opening a fixed finite box using FKG. For the second, a horizontal crossing of [−R,R]² hits its middle vertical line. Cover that line by O(R/r) translates of Bᵣ centred on the line. From the hit there is an arm to distance R from the corresponding centre. The rectangle lower bound and a union bound give α(r,R) ≥ c r/R. This also gives π(R) ≥ c/R.

Use large R divisible by four and count

    Y = #{x in B_(R/4) : x ↔ ∂B_(2R) in B_(2R)}.

Under Φ, E Y ≥ c R²π(R) by arms to distance 3R from x. For two distinct counted vertices at separation d, both have arms of radius floor(d/10) and for d ≤ R/8 there is an arm from radius 2d to R about the first vertex. By conditioning outside the two disjoint twice-enlarged small boxes and using mixing, the joint probability is at most C π(d)² α(2d,R) ≤ C' π(d)π(R). For bounded d use the one-point upper bound. For d > R/8 the two separated inner arms suffice by (9). Summing over the O(d) sites at distance d and using (9) gives

    E Y² ≤ C R² π(R) [1 + Σ_{d=1}^R d π(d)] ≤ C' R⁴ π(R)².

Cauchy–Schwarz on the part above half the mean gives probability ≥ c of Y ≥ c R²π(R).

### A patch to the right of a crossing

Let γ be a simple open bottom-top crossing of a lattice rectangle of height h and width at most 10h, touching the horizontal sides only at its endpoints. Assume the whole curve is at distance ≥ h from the right edge. Consider the closed lattice polygon to its right, bounded by γ, the right edge and the two horizontal segments joining their endpoints. Suppose for now we have revealed γ and the edges strictly to its left, leaving all edges of this polygon off γ available with arbitrary induced boundary conditions.

Take m a large multiple of 8, R = 16m, with h ≥ 200R. For each of at least c h/R integer rows between heights 20R and h−20R separated by 22R, walk leftwards from the right side until the sup distance to γ first reaches 5R/2. This is possible since γ visits every row and distance changes by at most one. The resulting point z is in the right polygon, at least h−5R/2 from the right edge. Relative to z this is an R-centred domain in DMT's sense. It contains B_(2R) but does not contain B_(3R) as a graph. In detail, a boundary edge incident to a nearest vertex on γ has an exterior unit face beside it. This face has an edge-neighbour in the exterior since the exterior of the simple polygon connects to infinity (take a path avoiding lattice vertices). Their common edge is absent and lies in B_(3R). This argument also covers a one-face-wide indentation. DMT define domains by enclosed edges on pp. 2–3.

For a genuinely local trial, intersect the polygon with z+B_(10R) and keep the edge-connected component of unit faces containing the central box, including all their edges. This is a simple lattice polygon. Indeed the complement in the grid of faces is edge-connected. The exteriors of the polygon and square are edge-connected and meet, and every omitted finite component of the intersection has a side adjacent to their union. A vertex with four alternating incident faces inside and outside is impossible, since joining the two inside faces by a simple path of face centres and closing it through the vertex would separate the two outside faces. Thus boundary edges form disjoint simple cycles, and a second cycle would disconnect either the inside or the outside. The new domain still contains B_(2R) about z and misses the same edge in B_(3R). Within z+B_(9R) its boundary is part of γ, since neighbouring inside faces across a shared edge belong to the same component.

By DMT Proposition 1.3 in this local polygon with free conditions, a path from z+B_R reaches its boundary inside z+B_(9R) with probability ≥ c. It necessarily meets γ.

Require also the following increasing events in z+B_(2R), using z as origin.

* Fₘ(aₘ) in B_(2m), and Y ≥ c R²π(R).
* An open circuit around B_R inside B_(2R).
* Vertical open crossings of [j m/4,(j+1)m/4] × [−2R,2R] for −8 ≤ j < 8 and their horizontal counterparts with the coordinates exchanged.

These events have uniformly positive probabilities in the polygon by Köhler-Schindler and Lehmkuehler, Corollary 2.1 (fixed buffer, here the box of radius 9R/4 fits), (1), the volume estimate and ordinary rectangle and circuit bounds.

Every witness for Fₘ(aₘ) spans a coordinate interval of length m, so it crosses one of the strips transversely inside B_(2m). It intersects that strip's required long crossing by planarity. This long crossing meets the circuit since it visits B_R and reaches ∂B_(2R). Each counted arm and the boundary connection must also hit the circuit, including possible contact at an endpoint. Hence the same cluster in the rectangle contains γ, a path of span ≥ m and cost ≤ aₘ, and at least c R²π(R) vertices. These assertions are simultaneous with probability bounded below by FKG and free comparison.

These local polygons are edge-disjoint. Conditional on all edges outside any one, the induced law there dominates its free law for increasing events, even if we further force the edges on γ to be open. This follows by boundary comparison and FKG. Consequently the conditional probability that no trial succeeds is ≤ C exp(−c h/m). This is a product bound by successive conditioning. There is **no** bound on the cost of reaching the short path from γ.

### Reaching every crossing cluster

Consider a width at most 10h rectangle and a bottom-top crossing P that stays at least h away from its right side. The aim is a statement uniform over the choice of P. Reduce crossings to simple paths touching the horizontal sides only at the endpoints. Repeatedly select the leftmost such open crossing, each time deleting the vertices of already selected paths for the purpose of the search.

Here are details of the reveal rule. Order simple crossings from left to right by inclusion of the regions on their left, using an auxiliary left edge just outside the rectangle and extending bottom and top rails to it. The closed region bounded by this edge, the rails and the crossing is its left region. Two allowed crossings have a left envelope made of their edges, allowed under the same vertex deletions and no farther right than either. To see this, augment both paths by rail segments to the two auxiliary corners and add the auxiliary left edge. The union is two-connected since it is a union of cycles sharing that edge. In the face next to that edge on the paths' side, the rest of the simple facial cycle follows a bottom rail, path edges, then a top rail. No further rail visit is possible since that face can approach each rail only up to the first endpoint there (it lies inside both cycles). Removing the rails gives the envelope. This proves existence and uniqueness by finiteness. After a selection, any remaining disjoint crossing must be on the right, since disjoint crossings are ordered.

The assertion that a given open candidate is leftmost among the eligible paths can be read from its closed left region. It suffices to rule out any strictly smaller eligible crossing there, by the envelope property. The prefix fixes exactly which vertices have already been deleted. Thus specifying a prefix of the greedy selections never tests an edge strictly to the right of its last path, and the only edges of its right polygon needed for the test are the path edges themselves. The paths in that prefix are vertex-disjoint. Conditional on the selections, one may condition further on the left edges and the exterior of the rectangle, then apply the preceding local trials without bias.

Unless P meets an earlier selection, it remains eligible. Eventually a selection γ meets P, and at that step its left region is contained in P's. In particular its rightmost coordinate is bounded by that of P, so it has the required margin. We can therefore sum the conditional failure bounds for the eligible selections with this margin. The sum of the probabilities that a kth selection exists is the expected count, bounded by the exponential crossing tail in §5. With failure probability ≤ C exp(−c h/m), **every** crossing with that margin belongs, inside the rectangle, to a connected set with the short path and the stated mass. The reflected and rotated versions have the same bound.

### Consequence for reference balls

For each b > 0, 0 < ε < b/4 and η > 0, there exist δ > 0 and v > 0 such that, for all sufficiently large n, with probability ≥ 1−η every ρ-ball of radius ε centred in any macroscopic cluster has μ-mass ≥ v and contains a path of diameter ≥ m and cost ≤ aₘ, where m = 8 floor(δ n/8). We may take δ arbitrarily small below a threshold depending on b,ε,η.

Indeed take h = floor(ε n/20). From each such centre follow a path up to its first visit to sup distance 3h. Its initial part lies in the centre's cell of side h expanded by 3h and crosses a complete horizontal or vertical strip between consecutive grid lines h apart. Trim to a crossing of this strip. In the transverse direction use the expanded cell clipped to the square, and add a margin h on one available side before taking the rectangle. At least one side is available as n ≥ 9h. Thus the height after rotation is h, the width at most 8h, and the trimmed path has the required margin. The original initial part and its rectangle lie in a common box of side at most 9h containing the centre. Consequently the entire attached set is in the desired ρ-ball. There are O((n/h)²) deterministic candidate rectangles, allowing either choice of side, with boundedly many strips per cell. A union bound gives error ≤ C(n/h)² exp(−c h/m), which has the stated size for sufficiently small δ, with h ≥ 200R. The mass is at least c R²π(R)/(n²π(n)) ≥ c' δ² by monotonicity. This proves the assertion, on the full sequence.

## 7. Passage to the limit

Use the reference compactness in §5. In a common compact ambient space the additional graph and time data have convergent subsequences by compactness of the nonempty compact subsets under Hausdorff distance, twice for collections of time graphs. Take a diagonal subsequence for integer T. In this topology the underlying spaces, measure and map use the usual simultaneous embeddings for GHPf. Equivalently equip each fixed-count list with the infimum over common embeddings of the maximum of the Hausdorff discrepancies of spaces and spatial graphs, the Prokhorov discrepancy, the distance-graph discrepancy and the weighted sum of the truncated time-collection discrepancies (weights 2^(−T)), minimizing over permutations. For this ambient space take 1-Lipschitz spatial maps and allow arbitrary nonempty compact marks of the indicated types. These metrics on isometry classes are separable and complete. Indeed a zero distance yields a mark-preserving isometry by taking a Hausdorff limit of increasingly accurate correspondences in the product of the two compact spaces. For separability take finite nets, move measures and compact marks to nets with rational weights and times, and truncate to finitely many time coordinates. Approximate the spatial maps by rational values on the net. Round distances up to a common rational mesh and take the maximum with the sup distance of the approximated map values to keep the Lipschitz constraint. For completeness glue consecutive common embeddings of a subsequence at summable distances along their shared copies. Its union has compact completion by total boundedness. Take limits there. The 1-Lipschitz constraint passes to the limit and ensures the spatial graph is still a map. Limiting graphs need not remain discrete graphs. The same compact-containment argument gives joint tightness with additional tight coordinates, in particular the loops in the FK-Ising setting described by Köhler-Schindler and Lehmkuehler, p. 16.

Along (3) include the constants Kₙ in (5) for a countable sequence β decreasing to B, taking them to control all paths as in §4. They are jointly tight. Work after subsequence and almost sure representation, or use closed conditions on compact sets. Each pair of points in a limiting time graph satisfies the ρ-bound by K times their time difference to power 1/β. Its time projection is an interval [0,l] since 1/aₙ → 0. Thus it is the graph of a continuous path. Every subpath of a shortest path is shortest, so approximating any two points on this graph along the same discrete paths gives the claimed membership in the limit of the distance graphs. By (5) a distance value of zero forces equal reference points, and the entire diagonal with value zero persists by Hausdorff convergence.

Finally fix b, ε and a small error budget. Use the ball assertion in §6 at radius ε/4, reducing ε if needed, and take a deterministic high-probability bound K on the path constant for one β. Choose δ small enough there also to ensure

    aₘ/aₙ ≤ C δ^s < 1,                 K (C δ^s)^(1/β) < ε/4,

by (2). Replace the short path between two span witnesses by an actual shortest path in the entire cluster. It may leave the small patch. But (5) bounds the ρ-distance of each of its points from its start by ε/4. The resulting time graph lies in the ball of radius ε/2, with endpoints at projected distance ≥ δ/2 for large n. Its duration is at least (δ/(2K))^β, since its endpoints remain separated.

These simultaneous assertions pass to the limit with a radius slack. On any subsequence of good realizations converging under common embeddings, approximate a limit centre by discrete centres. A further subsequence of the witnessing graphs converges inside the limiting collection for T = 1 and has the stated projected separation inside the ε-ball. The closed ball of radius 3ε/4 in the ambient space about the limit centre has limiting mass ≥ v by the closed-set inequality for weak convergence. This argument is deterministic for every centre once the simultaneous event holds. In an almost sure representation the probability of infinitely many good realizations is at least the limsup of their probabilities. Let the error budget tend to zero and intersect over a countable sequence ε tending to zero. This proves Theorem 3.

## 8. What remains

The estimates prevent distant reference points from coalescing at zero chemical time on the retained scales. They also prevent all bounded-time paths from disappearing from any open part of a retained cluster. The connecting paths used in §6 have uncontrolled cost. Consequently we have not bounded all point-to-point distances from above, proved the ordinary GH tightness in Theorem 1, identified the reference space and measure with the canonical gasket data, or proved uniqueness or full-sequence convergence for the chemical metric.
