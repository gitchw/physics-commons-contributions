# Strict increase of the chemical-distance exponent on simple CLE carpets

**Theorem (PC-91507).** For the canonical geodesic carpet metric of Miller and Tian, every pair 8/3 < κ₁ < κ₂ < 4 satisfies

> θ(κ₁) < θ(κ₂).

This proves the strict-ordering assertion of [MT, Conjecture 1.11]. The proof gives no numerical gap. It uses the continuum metric throughout.

## 1. Strategy and inputs

Write θᵢ = θ(κᵢ) and Dᵢ for the corresponding distances, with arbitrary fixed deterministic normalizations. Suppose that θ₁ ≥ θ₂. A local inclusion of carpets will make a unit-speed D₂-geodesic P Lipschitz for D₁. We will find short D₁-curves winding around P(t) on arbitrarily small scales. They join the two arms of P across t. At a differentiability point of the scalar function

> f(t) = D₁(P(0), P(t)),

these shortcuts force f′(t) = 0. The main issue is that the path has already used information from the full loop soup. We therefore choose P from the larger-parameter CLE **before** revealing independent thinning marks. Bounds uniform over Euclidean centers allow the centers to be chosen using P. A conditional argument handles dependence of the shortcuts at different scales.

Write B(z,r) for an open disk and A(z,a,b) for the open annulus of radii a,b. A circuit here is a continuous closed path of winding number one around the indicated center. It may have self-intersections. A filled hull is the complement of the unbounded component of the complement of a compact planar set. Filling preserves diameter, since the hull lies in the convex hull.

We use the following inputs.

1. [MT, (1.2), (1.3), Definition 1.2 and Theorems 1.3–1.6] give the strong metric, its Euclidean topology, locality of internal distances, translation and scale covariance, same-parameter monotonicity under inclusion, and θᵢ > 1. We use [MT, Lemmas 2.16, 2.25, Remark 2.19 and §5.1] for the marginal scale estimates specified below.
2. Use the Brownian loop soup representation of non-nested CLE [SW, §§9–11], [MT, §2.2], [QW, Theorem 1]. In the central-charge convention the intensity parameter is
   c(κ) = (3κ − 8)(6 − κ)/(2κ) = 13 − 3κ/2 − 24/κ.
   Its derivative is 24/κ² − 3/2 > 0 on the given interval. Set cᵢ = c(κᵢ) and p = c₁/c₂ ∈ (0,1). Any common factor in the normalization of the loop measure cancels in p.
3. [QW, Theorem 1 and §2] describe the conditional law inside each outermost cluster boundary. We will use rotational invariance after uniformization and the boundary dimension gap recalled in [QW, pp. 2–3]. [LW, §4.1, (15)] gives the loop measure as an integral of Brownian bridge laws.

The references are listed at the end. All almost sure claims involving countably many scales, centers or tests are taken on common full-measure events. One can use completed probability spaces. Path tests below are measurable there by projection from continuous path space. Membership in a compact carpet and metric length are tested at rational times and by finite rational partitions, and winding is locally constant for closed paths missing the center. Auxiliary conditional probabilities may be defined from Borel versions under their marginal laws. Diameter cutoffs used for an individual configuration form a countable family.

### The allowed domains and two consequences of the metric axioms

For either parameter take the largest surrounding loop contained in B(0,M) in a whole-plane nested CLE. This is the M-dilate in law of the loop in the question. Choose one deterministic M > 10 large enough that for each parameter its interior contains the closed disk of radius 10 with positive probability. This follows by dilation since the original inradius is positive. Condition on that containment, and denote the interior by Oᵢ. Given the loop the immediate children are a fresh non-nested CLE in Oᵢ by nesting. The selection only inspects the loop and its ancestors, as in [MT, proof of Lemma 2.29]. Keep the enclosing boundary in the carpet Xᵢ and remove the open interiors of the children.

These laws satisfy [MT, (1.2)]. So do deterministic translates and dilates, conditioning on positive-probability events, and laws absolutely continuous with respect to these. We use two consequences.

- At a fixed parameter, deleting soup loops enlarges the carpet in a fixed enclosing domain. Each cluster of the smaller soup belongs to a cluster of the larger one, and filled hulls are monotone. Hence a path in the old carpet has no greater length in the enlarged one by [MT, Definition 1.2(V)] applied to partition sums. We use this only for coupled admissible laws, for instance after deleting all loops above a fixed size. For each fixed enclosing domain the deletion has the law of conditioning on a finite-intensity set being empty. When the domain is random we keep its law and use absolute continuity in each fiber.
- If two admissible carpets at the same parameter agree in a deterministic open set V, their internal distances there agree almost surely on that event. Apply [MT, Definition 1.2(II)] to a mixture of the two laws with positive weights. This supplies one function of the restriction for both. Therefore every path contained there has the same length in the two metrics. Indeed replacing a metric by its internal distance in V preserves lengths of paths in V, by the partition definition in one direction and by using the subpaths themselves in the other. Mixtures likewise allow a common normalization. No covariance under general changes of domain is required.

## 2. Small clusters, a coupling, and avoidance of individual traces

**Small-loop fact.** In a bounded disk, at either intensity, the largest cluster diameter of the soup restricted to loops of diameter less than d tends to zero almost surely as d decreases to zero. The same holds in subdomains by restriction. Consequently, for each b > 0 there is positive probability that all clusters of the full soup in the disk have diameter less than b.

Here clusters are formed by finite chains of intersecting traces, and we use their closures. To see the first assertion, work in a strictly larger disk. [SW, Lemma 9.6] gives almost sure finiteness of the number of disjoint chains crossing each fixed annulus, where disjoint means using disjoint sets of loops. In §9 of [SW] the loops used for this statement are individual outer frontiers. The following observation suffices to transfer the bound. For a finite connected family of intersecting Brownian traces, fill the traces individually and retain the inclusion-maximal filled sets. Their union is connected and contains the original family. Their boundaries are Jordan loops almost surely, and two intersecting maximal fills have intersecting boundaries, by Jordan separation. Thus the frontiers contain a connected chain spanning at least the original diameter, with no increase of individual diameters. All these frontiers belong to the same underlying list of soup atoms. The resulting union of frontiers has the same convex hull as the union of fills, so its diameter is at least the span of the original traces.

If the assertion failed, at arbitrarily small cutoffs there would be finite chains spanning some fixed positive distance. This follows also for closures by approximating two separated points by traces. Choose the next cutoff smaller than every diameter used in the preceding finite chains. We get infinitely many disjoint families of frontiers of macroscopic span in a compact region, so infinitely many cross the same rational annulus in the larger disk, by compactness. This contradicts the bound. For the positive-probability assertion take a fixed small cutoff with positive chance of all remaining clusters having diameter less than b and independently impose absence of loops above the cutoff.

**Coupling.** Take O₁,O₂ independently as in §1. Independently sample a master soup S of intensity c₂ in B(0,M), and give each loop an independent Bernoulli(p) mark. Call mark 1 retained and mark 0 deleted. Use all loops contained in O₂ for X₂, and just the retained loops contained in O₁ for X₁. Poisson restriction and thinning give the correct marginal laws. Let H be the event that all master clusters have diameter less than 1/10. It has positive probability and uses no marks. On H,

> X₂ ∩ B(0,2) ⊂ X₁ ∩ B(0,2).   (1)

In fact a hole in X₁ meeting this disk belongs to a master cluster whose entire hull stays inside B(0,3), hence inside O₂. The hole is contained in the removed open set of X₂. We will prove almost sure statements in the original coupling and restrict them to H. In particular, we never use a Poisson law conditional on H.

**Avoidance lemma.** Given the enclosing domain and the full collection of child CLE boundaries at parameter κ₂, any point of the carpet picked measurably from this information almost surely belongs to no Brownian trace of the soup in O₂.

Only points on the child boundaries have to be considered. By [QW, Theorem 1, first two assertions, and Lemmas 2–3], conditionally on these boundaries, mapping the inside of any such boundary γ to the disk gives a loop collection whose law is invariant under rotations and independent of the CLE configuration. This includes the loops touching γ. The result transfers to a Jordan domain by conformal invariance and boundary extension, or one can first map O₂ to the disk. Thus for a fixed conditional configuration, each point of γ has the same conditional probability q of being on a trace. The statement here is pointwise for the conditional kernel on collections of loops, by rotation of that kernel. One can index the boundaries by the first rational point in each interior.

Almost surely γ has dimension 1 + κ₂/8 > 4/3, whereas the points of γ on actual traces lie in a countable union of individual Brownian frontiers of dimension 4/3 [QW, pp. 2–3]. Indeed a point in the interior of an individual fill could not be on the outer boundary. Disintegrate this almost sure dimension bound. For almost every fixed CLE configuration choose a Frostman probability on γ with exponent strictly between 4/3 and 1 + κ₂/8. The trace contacts have zero mass under this probability almost surely in the conditional law. Integrating pointwise hit probabilities against it gives q = 0. No measurable choice of Frostman measures across configurations is needed. This proves the lemma for all the countably many boundaries, including a boundary chosen using the CLE.

Choose a nonconstant unit-speed D₂-geodesic segment P in B(0,1) using only O₂ and its child boundaries whenever such a segment exists. On H such a segment exists. The carpet meets B(0,1/2) since the holes are small, and one can take a short initial segment of a geodesic from such a point to the enclosing boundary. For measurability one may select endpoints by compact selection, choose a constant-speed geodesic on [0,1] by measurable selection from the closed path constraints at rational times, and restrict at the first exit from B(0,3/4). Reparameterize by D₂-length on [0,T]. The metric is a function of the carpet. Make the selection before restricting to H, using an empty path if necessary.

By the avoidance lemma and Fubini (first use times t/T in the unit interval), almost surely on H, for Lebesgue-almost every t ∈ (0,T),

> P(t) belongs to no trace in S.   (2)

Loops outside the restriction to O₂ cannot meet B(0,1) on H. This argument does not assume that a geodesic avoids contact with CLE boundaries.

## 3. A Lipschitz comparison if the exponents are reversed or equal

Use rⱼ = 16⁻ʲ for j = 1,…,n. Let Gₙ be the square grid of mesh rₙ/100 in B(0,2), of cardinality at most C · 16^(2n). Each x ∈ B(0,1) has a grid point w with |w − x| < rₙ/100. Fix a deterministic tie rule.

There are deterministic a > 0 and A finite such that almost surely, for all sufficiently large n and every w ∈ Gₙ, each of the following two tests succeeds on at least 9n/10 of the indices j, separately.

- **Lower test.** Each X₂-path from the circle of radius rⱼ/2 about w to the circle of radius rⱼ has D₂-length at least a rⱼ^θ₂.
- **Upper test.** Points of X₁ joined by a path in B(w,6rⱼ) ∩ X₁ are at D₁-distance at most A rⱼ^θ₁.

Here and below powers written with a caret apply to the full following exponent symbol. To justify the tests, apply the whole-plane estimates of [MT] separately to each parameter. For the first, one can test paths crossing between the indicated circles inside the buffered annulus A(w,rⱼ/4,2rⱼ). Every crossing contains such a subcrossing. The test is local by the internal metric axiom, as in [MT, §5.1]. At one scale its probability for the union of carpets of one parity tends to one as a decreases to zero, by the tight lower bound of [MT, Definition 1.7(IV)(ii)] with cᵣ = r^θ₂ and translation invariance. Internal distances dominate unrestricted ones. Apply [MT, Lemma 2.16 and Remark 2.19] to the disjoint buffered annuli, enlarging them to radii 2rⱼ₊₁ and 2rⱼ if needed. For the second test use [MT, Lemma 2.25] at radii 6rⱼ and absorb 6^θ₁ into A. Both bounds allow failure probability C exp(−αn) with arbitrarily large prescribed α for a fixed center. Use a union bound over the two parities so the estimates include the selected carpet. A path in the selected carpet is also a path in its parity union, and the ambient distance of two points of that carpet in the union is their original distance by [MT, (1.1)]. Then condition on the enclosing-loop event of fixed positive probability. A union bound with α > 2 log 16 and Borel–Cantelli give the assertion. No independence of the two CLEs is used.

On H fix 0 ≤ s < t ≤ T. Starting at s, choose the nearest grid point to the current path point, and an index j ≥ n/2 good for both tests there. Move forward until first hitting the circle of radius 5rⱼ about w or arriving at t. Repeat until t. The whole subpath is in X₁ by (1). Every completed exit costs at least a rⱼ^θ₂ in time, and the D₁-distance of the two ends is at most A rⱼ^θ₁. For fixed n there are only finitely many exits by the positive minimum cost. A final incomplete piece costs at most A · 16^(−θ₁ n/2) in D₁ since j ≥ n/2. Since θ₁ ≥ θ₂, summing and sending n to infinity gives

> D₁(P(s),P(t)) ≤ (A/a)(t − s).   (3)

All centers and thresholds in the tests were simultaneous, so this holds for all s,t. In particular f is Lipschitz. We next force its derivative to vanish.

## 4. How many large soup loops have to be deleted?

**Incidence estimate.** For each fixed δ ∈ (0,1) there exists a deterministic finite integer K = K(δ) with the following almost sure property on H. For every sufficiently large n and each w ∈ Gₙ with X₂ meeting B(w,rₙ/100), at least 9n/10 of the indices satisfy

> Nⱼ(w) = #{ℓ ∈ S meeting B(w,6rⱼ) with diam ℓ ≥ δ rⱼ} ≤ K.   (4)

The dependence between different scales matters. We prove the estimate by charging each loop for all the scales at which it occurs.

Fix w,n and set ρ = rₙ/100. Call a loop safe if its trace contains no closed subpath outside the closed disk of radius ρ about w with nonzero winding about w. On H, if the small disk meets X₂, every loop counted in (4) is safe. Indeed it lies in O₂ by the diameter bound on H, and such a subpath would put the entire small disk in the interior of its filled hull. It suffices to bound the total incidences of safe loops of diameter at most 1 in the **unconditioned** soup. The test for safety is on a single loop.

For a loop ℓ let m(ℓ) be the number of indices counted by this loop in (4), ignoring the bound K. In a diameter bin [u,2u) we claim the intensity of safe loops with m ≥ k is at most

> C(δ) exp(−b k),   k ≥ 1,   (5)

with b > 0 and constants uniform in n,w,u. Indeed the earliest counted scale has rⱼ ≤ 2u/δ and the last of at least k scales has radius at most (2u/δ)16^(1−k). Thus the loop visits the closed disk about w of radius

> v = (12u/δ)16^(1−k).

If the event is possible then v ≥ 6rₙ > ρ. Rescale u to one and put w at the origin, writing v,ρ for the rescaled radii in the next two paragraphs. The finitely many k for which v ≥ 1/32 are harmless. Loops of diameter in [1,2) meeting a fixed bounded disk have finite loop measure, as also follows from the bridge integral below.

For planar Brownian motion the probability of visiting the disk of radius v < 1/32, subsequently reaching radius 1/2, and making that passage without a closed subpath winding around the disk of radius ρ is at most C v^β for some β > 0, uniformly in the starting point. After the first visit use the strong Markov property at successive circles of radii R = 2v, 8v, 32v,… with 4R ≤ 1/2. From each such circle there is a fixed positive chance before reaching 4R to create the required subpath outside radius R/2. For example, after rotation and scaling start at (1,0), follow the radial segment to (3,0), go counterclockwise along the circle of radius 3 to (0,−3), go to (2,−1), then to (2,1). In a sufficiently thin uniform tube about this parameterized curve the final vertical crossing intersects the initial horizontal crossing in a small square about (2,0). Between the two visits to an intersection the winding is one, by continuous lifting of the argument. Brownian motion has positive probability of following this tube, by Gaussian increments and the positive small-ball probability of Brownian bridges on a finite subdivision. The product bound over the trials proves the stated power estimate.

For clarity, pass to loops using [LW, (15)]. Up to a fixed factor integrate the duration-t bridge from z to z against t⁻² dt d²z. The root is in a bounded disk, since the diameter is less than 2. The loop has a point at radius at least 1/2. Among the four cyclic windows of length 3t/4 starting at multiples of t/4, one contains a near visit and a far visit in one order or the other. Allow time reversal to put the near visit first. Circular shifts preserve the integrated rooted measure at each duration, since the bridge finite-dimensional densities times root area are a cyclic product of heat kernels. After shifting, the new root is still bounded. On the first 3t/4 a bridge has density at most 4 relative to Brownian motion, by the heat kernel ratio. The previous paragraph gives the bound C v^β. Also the diameter constraint gives probability at most C exp(−c/t) for t ≤ 1 by the Gaussian maximum bound for a bridge (write it as Brownian motion minus the linear interpolation of its endpoint). Taking the geometric mean of the two upper bounds for t ≤ 1 makes the integral at zero finite and retains a factor v^(β/2). For t ≥ 1 use integrability of t⁻². This proves (5), including uniformity in the bin by scale invariance.

Only O(n) dyadic diameter bins from δ rₙ to 1 are relevant for fixed δ. For λ ∈ (0,b), (5) bounds the integral of exp(λm) − 1 over the safe loops of each bin by a constant depending on δ and λ. The Poisson exponential formula thus gives

> E exp(λ Σ m(ℓ)) ≤ exp(C′(δ,λ) n),

where the sum is over safe loops in these bins. The formula follows directly by conditioning on the Poisson count in this finite-intensity set and integrating the product of the individual factors. Choose K so large that λK/10 − C′(δ,λ) > 2 log 16. Markov's inequality, the grid union bound and Borel–Cantelli imply that eventually this sum is at most Kn/10 at every grid center. At the centers of interest on H it dominates Σⱼ Nⱼ(w). This proves (4).

## 5. Short circuits in the retained carpet

We first give a fixed-radius construction for κ₁, and then install many small copies in an annulus. The only exponent input in this section is θ₁ > 1.

### 5.1. A local circuit after a diameter cutoff

There is a law of an auxiliary enclosing domain W with

> closure of B(0,4) ⊂ W ⊂ B(0,M),

obtained by further conditioning the enclosing domain O₁ on an event of positive probability, and a deterministic C < ∞ with the following property. In W take a fresh intensity-c₁ soup and keep only loops of diameter less than d. In its carpet with the κ₁ metric the probability of a circuit in A(0,1,1.1) of length at most C tends to one as d decreases to zero along a deterministic decreasing sequence.

To see this, in the original uncut soup there is positive probability that all holes have diameter less than 1/100, by §2. In that case there is a continuous circuit in the carpet in the desired annulus. Start with the circle of radius 1.05, based at a point outside the open holes. Such a point exists by connectedness and the diameter bound. On each open interval in a hole, replace the arc by a boundary arc with the same endpoints. Choose the smaller-diameter boundary arc. This is continuous even at accumulation times. For distinct holes the diameters tend to zero by local finiteness, and in a single Jordan boundary the chosen arcs shrink when their endpoints coalesce. The modification moves points by at most 1/100 and preserves winding. A sufficiently fine partition followed by metric geodesics between successive points now gives a circuit of finite metric length in the annulus. This follows from compactness and equality of the two topologies, since the interpolating arcs can be made uniformly close to the original path.

Thus a fixed integer C gives positive probability of a circuit of length at most C. Condition the domain law on those domains for which this conditional probability is positive. This event uses only the domain. For almost every such fixed W, couple the cutoffs d = 2⁻ᵐ to the original soup. The circuit event is increasing as m increases by the same-parameter monotonicity in §1, and its union over m has positive probability. That union belongs, up to null sets, to the tail of the independent diameter bins. Indeed it equals the union taken from any later index onward. By Kolmogorov's zero-one law it has probability one. Integration over W proves the assertion. All uses of the metric on cutoffs are justified by absolute continuity at each finite cutoff, before taking the countable intersection.

### 5.2. A test depending only on small loops in a band

Fix any η > 0. We will obtain a δ ∈ (0,1) depending on η. At center w and scale r = rⱼ write

> U = A(w,r,5r).

Here w ∈ Gₙ, so the whole band lies inside both enclosing domains. Take N equally spaced centers bᵢ in their cyclic order on the circle of radius 3r. Set h = 4 sin(π/N), so adjacent centers are 1.5hr apart. Take N so large that

> Mh < 1/10,     N C h^θ₁ < η.   (6)

This is possible since Nh ≤ 4π. At these centers use independent auxiliary domains Wᵢ with the law of §5.1, rescaled and translated to Vᵢ = bᵢ + hr Wᵢ ⊂ U. These choices are independent of the master soup and marks. Use fresh auxiliary choices for each grid, center, scale and target η under consideration.

Use only the retained master loops contained in U of diameter less than δr. Call this collection F. Test the following event J.

1. All clusters of F have diameter less than hr/100.
2. In each Vᵢ use the loops of F contained in Vᵢ. In the resulting auxiliary carpet there is a circuit in A(bᵢ,hr,1.1hr) of κ₁-length at most C(hr)^θ₁.

The unconditional probability of J can be made as close to one as desired, uniformly in the grid and scale, by taking δ = h·2⁻ᵐ for a sufficiently large m. The first test follows from the small-loop fact in a containing disk after scaling. For each of the finitely many auxiliary domains the second test follows from §5.1 and deterministic scale covariance. Only marginal laws and a finite union bound are required. In particular no independence between overlapping Vᵢ is asserted.

Let qⱼ(w) be the probability of J over the marks alone, given S and the auxiliary domains. It is a function only of the auxiliary choices and the locations and shapes of the master loops contained in U below the cutoff, before marks. If the probability of failure of J is at most ε, the probability that qⱼ(w) < 1/2 is at most 2ε. For each fixed n,w the bands U over j are disjoint, so these latter bad events are independent in the unconditioned law. The probability of more than n/10 failures is at most

> 2ⁿ (2ε)^(n/10).

Choose ε with 16² · 2 · (2ε)^(1/10) < 1 and fix the resulting cutoff. For instance ε = 2⁻¹¹⁰ works. By the grid bound and Borel–Cantelli, almost surely for all large n, at every grid point at least 9n/10 indices satisfy

> qⱼ(w) ≥ 1/2.   (7)

This statement also holds on H. We use independence only before restricting to H.

### 5.3. Transferring the circuit to the actual metric

Suppose X₁ meets B(w,r/100), J holds, and every master loop of diameter at least δr meeting B(w,6r) has mark 0. We show that in X₁ there is a D₁-circuit in A(w,2r,4r) of length at most η r^θ₁.

First the actual and auxiliary carpets agree in B(bᵢ,2hr) for each i. Here are details to handle possible enclosure from far away. Any actual retained cluster with closure meeting the closed band of radii 2r through 4r about w has diameter less than hr/100 and is a cluster of F. In fact a trace point arbitrarily close to that band is on a small loop contained in U. Its F-cluster stays well inside U by test 1. Every retained neighbor of this cluster must itself be small by the deletion condition, hence is also contained in U and belongs to that cluster. This proves the assertion by finite chains. The same argument works starting near the band, for instance at radii between 1.9r and 4.1r, taking δ < 1/10.

If an actual open hole contains y ∈ B(bᵢ,2hr), its boundary must meet the closed band. Otherwise the connected boundary would lie wholly inside radius 2r or wholly outside radius 4r. The former cannot enclose y. The latter, if it enclosed y, would enclose the disk B(w,r/100), contrary to the assumed carpet point. Thus the hole is tiny. Its cluster is wholly in B(bᵢ,3hr) ⊂ Vᵢ and is unchanged in the auxiliary restriction. Conversely each auxiliary cluster whose hull contains y is tiny by test 1, is well inside Vᵢ, and belongs unchanged to the actual soup there. For this last statement, any F-neighbor must stay in Vᵢ since the full F-cluster is tiny, and larger retained neighbors are excluded. Interiors of filled clusters are removed whether or not the cluster is outermost. This proves the agreement, including the retained boundaries.

Apply §1 with the deterministic disks B(bᵢ,2hr). The auxiliary laws are admissible by the cutoff argument, translation and dilation. Hence the circuits in test 2 have the same lengths in the actual metric. All such local identities are used only for a countable list of disks. They hold outside a joint null set, which also has conditional probability zero for almost every unmarked environment.

Adjacent circuits intersect. Along the segment from one center to the next, the first circuit has a point at distance between hr and 1.1hr from its center, hence within hr of the next center. Along the opposite ray it has a point farther than 1.1hr from that next center. These two points have different winding indices relative to the next circuit if they are off that circuit, so connectedness forces intersection. Choose one intersection for each adjacent pair. Follow a subarc of each closed path between its two chosen intersections. The concatenation winds once about w when taken in cyclic order. Indeed each subarc can be homotoped to two segments through its center inside the disk of radius 1.1hr, and each resulting broken edge to the corresponding polygon edge in the triangle with the two centers and their chosen intersection. All these homotopies miss w. The resulting path is within the required band and has length at most N C (hr)^θ₁, which proves the claim by (6).

## 6. Infinitely many shortcuts and the contradiction

Use η = 1/m for all positive integers m, with the choices of §5 made separately. Condition on the environment consisting of the enclosing domains, the master soup and all auxiliary domains, leaving only the independent marks. The path P, the lower tests of §3, the incidences in §4 and the conditional probabilities in (7) are now fixed. The upper test depends on the marks and will only be used through the almost sure conclusion (3).

Work on H in a typical such environment. For almost every t ∈ (0,T) let x = P(t) satisfy (2). Fix η. At each sufficiently large n choose the grid point w near x and an index j ≥ n/2 satisfying the lower test, (4) for the chosen δ, and (7). Such a choice exists since the three failure counts total at most 3n/10. Use the smallest eligible index. For r = rⱼ, consider the event Eₙ that J holds and all Nⱼ(w) large loops have mark 0. Its conditional probability is at least

> d(η) = (1 − p)^K / 2 > 0.   (8)

Indeed J uses only marks below the diameter cutoff, while the deletion uses only marks at or above it. The possible dependence of P on the master soup has already been accounted for by the simultaneous tests. In particular we did not select j using the upper test for the retained carpet.

Enumerate the master loops measurably before marking, for example by decreasing diameter with ties broken measurably. For any fixed first L marks, eventually none of those L loops meets B(w,6r), since their compact traces miss x and |x − w| < rₙ/100. Thus (8) still holds conditional on the first L marks for all sufficiently large n. For the event E that Eₙ occurs infinitely often, it follows that

> Pr(E given the first L marks and the environment) ≥ d(η)

for each L, by taking the decreasing limit of unions over the tails of n. The increasing prefix σ-fields generate the full mark σ-field, so these conditional probabilities converge almost surely to the indicator of E by martingale convergence. The strictly positive lower bound forces that indicator to equal one. This step needs no independence of Eₙ across n. Fubini and countable intersection show that almost surely on H, for almost every t this holds for every chosen η. On the same event (1), (3) and the local length identities hold.

Fix such a t at which f is differentiable. For every η and infinitely many n, §5.3 supplies a circuit around w of length at most η r^θ₁. It surrounds x since |x − w| < r/100. Both arms of P from t must hit it for large n, since the two endpoints of P have positive Euclidean distance from x. Let s₋ < t < s₊ be the closest such hits in time from the two sides. They tend to t since P is a continuous injection on a compact interval and the circuits shrink to x. Each arm up to its hit crosses the annulus of the lower test. In unit speed, t − s₋ and s₊ − t are therefore both at least a r^θ₂. Consequently

> |f(s₊) − f(s₋)| / (s₊ − s₋) ≤ η r^(θ₁ − θ₂) / (2a) ≤ η/(2a).

The first inequality follows by the triangle inequality and travel on the circuit. Since the intervals straddle t, the left side tends to |f′(t)|, with no balance assumption on the two arm times. Let m tend to infinity. At a differentiability point the two remainder terms divided by s₊ − s₋ tend to zero since their respective time offsets sum to s₊ − s₋. We obtain f′(t) = 0 almost everywhere. By (3) the function is absolutely continuous, so f(T) = f(0) = 0. This contradicts separation of the distinct endpoints in X₁ on the positive-probability event H.

This rules out θ₁ ≥ θ₂ for the arbitrary original pair. The choice of larger disks and the conditioning on H were used only to exhibit a local coupling of positive probability for the very same deterministic exponents. The proof does not require a joint almost sure construction for uncountably many parameters.

## References

- [MT] Jason Miller and Yi Tian, [Existence and uniqueness of the conformally covariant geodesic metric on simple conformal loop ensemble carpets](https://arxiv.org/pdf/2511.16208v1), 2025.
- [SW] Scott Sheffield and Wendelin Werner, [Conformal loop ensembles: the Markovian characterization and the loop-soup construction](https://arxiv.org/pdf/1006.2374), §§9–11.
- [QW] Wei Qian and Wendelin Werner, [Decomposition of Brownian loop-soup clusters](https://arxiv.org/pdf/1509.01180), Theorem 1, introductory dimension comparison and §2.
- [LW] Gregory F. Lawler and Wendelin Werner, [The Brownian loop soup](https://arxiv.org/pdf/math/0304419), §4.1.

The problem is [Physics Commons PC-91507](https://openrsi.foundation/openrsi-physics/commons/p/PC-091507/), from [proposal #14686](https://github.com/OpenRSI-Foundation/physics-commons/issues/14686).
