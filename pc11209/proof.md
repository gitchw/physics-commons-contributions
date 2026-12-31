# A two-gap estimate for three approaching SQG sheets

## 1. Statement

Consider the inviscid unforced SQG evolution in the plane in [PC-11209](https://openrsi.foundation/openrsi-physics/commons/p/PC-011209/). The stream function is the convolution of the scalar with 1/(2π|X|), and the velocity is (∂₂ψ, −∂₁ψ). Use finitely many bounded patches with constant nonzero real strengths and initially smooth simple closed boundaries with disjoint closures. We consider classical motion on [0,T), T finite, up to possible first breakdown. The curves are embedded and the closed patches are disjoint at each earlier time. Smooth regular parametrizations on compact subintervals, with the normal velocity prescribed by the contour law, suffice. No boundary velocity in the tangential direction is prescribed.

A **k-sheet approach** means that at times tending to T there are k points of the boundaries whose diameter tends to zero, with all same-curve pairs separated by at least some fixed positive intrinsic distance. Intrinsic distance is shorter arclength at the time in question. Different folds count separately. The location need not converge. Call a three-sheet approach mixed if both signs of patch strengths occur among the points. These signs refer to the scalar inside the patches, irrespective of the orientation of the arcs.

**Theorem.** Suppose the unit tangents have a common modulus of continuity in arclength, uniformly for t < T. Assume also

```text
K(t) = 1 + max over the boundaries of |curvature|,     ∫₀ᵀ K(t) dt < ∞.
```

If there is a two-sheet approach, there must be a four-sheet approach or a mixed three-sheet approach. In particular, for patches of one sign, including a single patch of either sign, a first contact with at most three sheets anywhere is impossible under these bounds. The criterion places no lower bound on the ratio of the two neighboring gaps.

Equivalently, in the absence of the two exceptional configurations, distinct contours stay uniformly separated and each contour has a uniform bound on shorter arclength divided by chord. Uniformly bounded curvature suffices for both regularity hypotheses of the theorem. A common tangent modulus and an integrable curvature maximum also allow curvature to become unbounded. The result is about contact. A loss of regularity without contact is outside the conclusion.

The main step is to handle the third sheet even when it lies in every fixed neighborhood of a minimizing pair. In a graph chart the logarithms of the two gap ratios give a 2 by 2 matrix. We integrate a positive left eigenvector to obtain a scalar function of both gaps. When the thin patch is stronger than the patch across the exterior gap, that scalar can go to zero with the exterior gap alone. Section 6 handles this case by also testing pairs.

## 2. Uniform charts and the possible orders of crossing

Argue under the absence of a four-sheet approach and a mixed three-sheet approach. All small length thresholds below can be decreased finitely many times. Fix η > 0 so small that on arclength intervals of length 20η the unit tangent varies by less than 1/100. Each perimeter exceeds 20η, since a shorter closed curve could not have zero integral of its unit tangent. Chords of arcs of length at most 20η are at least half their length by projection. Use the closed constraint that points on the same curve be at intrinsic distance at least η, and call such collections separated in parameter. For a collection of diameter less than η/2 this constraint forces same-curve distances above 20η. It also captures any approach in the definition eventually, by the short-arc chord bound.

We record the consequences used for uniformity.

1. Tangent **lines** at points separated in parameter become parallel uniformly as the distance goes to zero. Otherwise translate one point to zero, take unit-speed arcs of fixed length about each point and pass to a subsequence in C¹ by the common modulus. Two transverse limiting arcs intersect stably in their interiors, contradicting disjointness of the original arcs. For example, one can project both to graphs on a common axis and use a change of sign of their difference. The same compactness argument works with moving centers, without a bound on their locations.
2. At points of a small cluster choose a unit vertical direction e with |n·e| ≥ 1/2 at each point, where n is the corresponding outward normal. Take the horizontal axis so the frame is positively oriented. There are graphs of uniformly bounded slope over a common interval of fixed width around the cluster. Indeed the horizontal projections have derivative of modulus at least 1/2 at the points and at least 1/2 − 1/100 for arclength η to either side. Use smaller intervals for estimates. The graphs are disjoint and ordered, and their second derivatives are bounded by C K(t) by the curvature formula. In particular a cluster can be replaced by collinear points on the vertical through one of them with diameter still tending to zero, taking e normal to that arc for sufficiently small clusters.
3. There is a positive lower bound on the diameter of four points separated in parameter. Otherwise take a sequence, using compactness and embeddedness on every compact time interval before T. Consequently for any sufficiently small triple all other curve pieces outside the chosen local arcs stay a fixed distance away. In detail, a point near the cluster within intrinsic distance η of a center belongs to its local graph, by the projection bound. Points outside a fixed smaller graph interval on that arc have horizontal distance bounded below. Any remaining arbitrarily close point would give a fourth point separated in parameter. The same argument applies to a family of shrinking pairs whenever one has excluded a third point approaching along that family.
4. In a small triple, the line crosses three consecutive boundaries. The occupied and empty intervals alternate because the closed patches are disjoint. Reverse e if necessary to get entry, exit, entry. Then the lower two arcs bound one occupied strip of a patch of strength σA and the top arc enters a patch of strength σB, where A,B > 0 and σ is a common sign. A mixed triple is excluded at sufficiently small diameter by hypothesis and compactness before T. The top patch may be the same one. In particular the signed jumps **upwards** are (σA, −σA, σB). The interval from the middle to the top arc is empty. Reversing e also reverses the horizontal axis to preserve orientation.

Throughout, a claim about all sufficiently small configurations follows from its sequential version by contradiction. There are only finitely many choices of patch labels. We use fixed length units, natural logarithms and L(d) = 1 + log(1/d) for 0 < d ≤ 1.

## 3. Graph velocities with a gap-by-gap remainder

Use two or three ordered local graphs with the rest uniformly remote, as in Section 2. At a point of evaluation freeze the axes and put x = 0 there. Write yᵢ = fᵢ(0), sᵢ = fᵢ′(0), λᵢ = (1+sᵢ²)^(−1/2), and cᵢ for the upward jumps. Primes mean horizontal derivatives and subscripts t mean time derivatives in the fixed graph frame. The following expansion holds at this column, omitting diagonal terms.

```text
π fᵢ,t = Σ_{j≠i} cⱼ λⱼ (sᵢ − sⱼ) log |yᵢ − yⱼ| + U sᵢ + Rᵢ,
|Rᵢ − Rₖ| ≤ C K(t) d L(d),                 d = |yᵢ − yₖ|.           (1)
```

The scalar U is common to the column. Only differences of the remainders matter. Constants are uniform once the chart and isolation radii are fixed.

To prove (1), the contribution to 2π fᵢ,t of graph j over |v| < l for a fixed small l is

```text
cⱼ ∫ (fⱼ′(v) − sᵢ) G(v, fⱼ(v) − yᵢ) dv,     G(v,w) = (v²+w²)^(−1/2).
```

Indeed the rotated distributional gradient of the scalar on graph j is cⱼ(1,fⱼ′) dv, and graph motion takes velocity component two minus sᵢ times component one. The self term is absolutely integrable after this projection. This formula also follows by smoothing the stream kernel to (|X|²+ε²)^(−1/2) and then taking the projected limit. The self numerator is O(K|v|), so dominated convergence applies at each earlier time.

The remaining velocity is a common smooth vector field near the column with uniformly bounded first derivatives there. To see uniformity even for long contours, put a smooth spatial cutoff equal to one around the column and supported in a slightly larger fixed ball meeting only these graph pieces. For the complementary part, move the derivative off the scalar by integration by parts. A first derivative of the resulting velocity uses a kernel bounded by C|X|^(−3) away from the ball and bounded terms on the cutoff annulus. This is integrable at infinity in two dimensions and the scalar is uniformly bounded. Replacing the cutoff pieces by the indicated hard intervals adds only bounded-length arcs uniformly away from the column. The field itself is finite at each time since the patches are bounded. Thus its contribution consists of two functions of height with uniformly bounded derivatives, one multiplied by the target slope.

For each local integral write fⱼ(v) = yⱼ + sⱼv + E(v), with |E| ≤ CKv² and |E′| ≤ CK|v|. For h = yⱼ − y, define

```text
Iⱼ(h) = ∫ G(v, h+sⱼv+E(v)) dv = −2λⱼ log|h| + Hⱼ(h)    (h ≠ 0),
Jⱼ(h) = ∫ E′(v) G(v, h+sⱼv+E(v)) dv .
```

Both Hⱼ and Jⱼ extend across zero with modulus CK d L(d) for increments d at the heights in the chart. For the straight line the integral equals

```text
λⱼ [asinh(((1+sⱼ²)l + sⱼ h)/|h|) + asinh(((1+sⱼ²)l − sⱼ h)/|h|)] .
```

After adding 2λⱼ log|h| this has bounded derivative for sufficiently small |h| by the logarithmic formula for asinh. In the difference of the curved and straight integrands, use |G_w| ≤ C/|v|² and |G_ww| ≤ C/|v|³. The difference is bounded by CK and its h derivative by CK/|v|. The same bounds hold for the integrand of Jⱼ. Integrating the first bound for |v| ≤ d and the derivative bound times d elsewhere proves the assertion.

**Choice of the common coefficient.** For three graphs use the middle height y₂ as reference for *every* coefficient of sᵢ, including the remote velocity. For two graphs use either height. Each omitted diagonal logarithm has zero multiplier. In fact the local regular terms before the factor of 1/2 are cⱼ[(sⱼ − sᵢ)Hⱼ(yⱼ − yᵢ) + Jⱼ(yⱼ − yᵢ)]. Thus the full regular part has the form F(yᵢ) + sᵢ B(yᵢ) with both functions having the stated modulus. For two graphs the reference is in the pair. For three graphs each adjacent pair includes y₂, and the outer pair spans it. Hence replacing the coefficient of sᵢ by its value at the reference leaves an error difference at most CK d L(d) for each pair, since slopes are bounded and d L(d) is increasing. This proves (1) with this common choice of U.

For two graphs with gap d, (1) immediately yields

```text
|d_t| ≤ C K d L(d)   wherever d′ = 0.                                (2)
```

For three graphs set a = f₂ − f₁, b = f₃ − f₂, r = a+b, z = a/r, X = log(r/a), Y = log(r/b). Put g = (a,b)ᵀ. Subtraction in (1) gives

```text
π g_t = V g′ + σ λ₂ M g′ + σ D + E,
V = U + (Σ cⱼ λⱼ) log r,

M = [[ 0,   B Y        ],
     [ A X, (A − B) Y  ]],

D = (−1,1)ᵀ [A(λ₁−λ₂) X a′ − B(λ₃−λ₂) Y b′],
|E₁| ≤ CK a L(a),        |E₂| ≤ CK b L(b).                            (3)
```

For instance, the third sheet contributes σBλ₃(r′ log r − b′ log b) to the first logarithmic difference. This is σBλ₃(a′ log r + b′Y). Retaining the common advection term V is important when the gaps have very different sizes.

Each gap d satisfies |d′|² ≤ CK d. Indeed Taylor's bound a distance h against the slope gives |d′| ≤ d/h + CK h by positivity. Use h = √(d/K) inside the uniform chart, decreasing the gap threshold if necessary. Since λ is Lipschitz in slope, this yields

```text
|D| ≤ CK(a X + b Y).                                                   (4)
```

## 4. A positive scalar adapted to the two gaps

For fixed A,B > 0 define ρ(z) as the unique positive solution of

```text
B Y ρ² + (A−B) Y ρ − A X = 0.                                         (5)
```

Then (ρ,1) M = μ(ρ,1), where μ = B Y ρ + (A−B)Y = A X/ρ. To integrate this direction set

```text
N = zρ + 1−z,
h(z) = exp ∫_{1/2}^z (ρ(u)−1)/N(u) du,
W(a,b) = r h(z),        P = W_a = hρ/N,        Q = W_b = h/N.         (6)
```

Indeed W_a = h + (1−z)h′ and W_b = h − zh′. Both derivatives are positive, and Pa + Qb = W. For equal strengths the ratio is simply ρ = √(X/Y). The construction uses only the leading logarithmic system. We next bound all other terms of (3) after projection.

Here “comparable” means upper and lower bounds with positive constants depending only on the fixed strengths. For small enough r we claim

```text
W ≤ C r,   W ≥ c b,
P a L(a) + Q b L(b) + (P+Q)(a X + b Y) ≤ C W L(W).                  (7)
```

If A ≤ B, then W is comparable to r. If A > B, then W(a,b) tends to zero as b decreases to zero at any fixed a > 0.

To verify these statements first use the middle range 1/4 ≤ z ≤ 3/4, where they follow from smooth positivity and homogeneity for small r. At either endpoint use

```text
a X + b Y ≤ m [1 + log(r/m)],     m = min(a,b),
```

since the larger gap times the logarithm of r divided by that gap is at most m.

* As z tends to zero, Y is comparable to z and X = log(1/z). By (5), ρ is comparable to √(X/z), so N tends to one. The logarithmic derivative of h is integrable at this end. Thus h is bounded above and below by positive constants, Q is bounded and P ≤ C√(X/z). In (7) use L(a) = L(r)+X and L(b) = L(r)+Y. The extra factors are bounded because √(z X)(1+X) stays bounded.
* As w = 1−z tends to zero, X is comparable to w and Y = log(1/w). If A < B then ρ tends to (B−A)/B, so h has a finite positive limit and both derivatives are bounded. If A = B, then ρ is comparable to √(w/Y), N is comparable to ρ and the logarithmic derivative of h is integrable. Here P is bounded and Q ≤ C√(Y/w). The preceding estimates with the two gaps interchanged give (7).
* If A > B at this end, then ρ is comparable to w/Y by (5). In particular Qb/W = w/N tends to one. More explicitly, (5) gives ρ ≤ A X/((A−B)Y), and X ≤ w/z. Hence

  ```text
  1 ≥ Qb/W ≥ 1 / (1 + A/((A−B)Y)).
  ```

  Thus Qb/W lies between 1/2 and 1 when Y ≥ A/(A−B). This threshold depends on both strengths. Integration of the logarithmic derivative ∂ log W / ∂ log b = Qb/W at fixed a from b to a fixed small multiple of a, using homogeneity at that multiple, gives
  **c b ≤ W ≤ C √(a b)**.
  Thus L(b) ≤ C L(W) for small r. Since a ≥ b and Pa+Qb = W, the first two terms in (7) are bounded by W L(b). Also (P+Q)b ≤ W, so the bound for a X + b Y controls the last term by W(1+Y) ≤ W L(b). This proves the remaining assertions.

Consequently at a stationary point of W in the horizontal variable, the first two terms on the right in (3) vanish upon multiplication by (P,Q). Equations (4) and (7) give

```text
|W_t| ≤ C K W L(W)   wherever W_x = 0.                               (8)
```

For A > B we also need a test on an isolated pair with gap b. Fix a small constant a₀. At a stationary point of W(a₀,b), positivity of Q gives b′ = 0. By (2) and (7),

```text
|∂_t W(a₀,b)| ≤ C K W(a₀,b) L(W(a₀,b)).                             (9)
```

There is no assumption that the third sheet stays at distance a₀ in (9). This is a function of a single gap with a constant argument inserted.

## 5. How the minima are taken

A column consists of collinear points separated in parameter, listed in order along a variable unit vector e, with |n·e| ≥ 1/2 at each point. Impose the given entry and exit signs, the patch labels and closed upper bounds on the gaps. We minimize over the points and e. These are compact tests at fixed t, since the curves are compact, sign conditions are closed under the angle restriction, and the positive intrinsic cutoff prevents coincident points. We always include a small positive constant as another competitor, so empty families cause no difficulty.

Here are details concerning boundary constraints and changes of minimizer.

**Direction.** For all sufficiently small columns, a minimum of a strictly increasing function of the gaps cannot occur with some |n·e| ≤ 2/3. Draw the normal line through the middle point for triples or through one endpoint for pairs, choosing the normal with positive projection on e. Each new gap is the old one multiplied by (|n₀·e| + o(1)), where n₀ is the normal at the fixed point and the error is uniform as the diameter tends to zero. Indeed in coordinates perpendicular and parallel to that normal, the old displacement to an adjacent point at distance d has normal projection ±d |n₀·e| and horizontal projection of modulus ≤ d. Moving that neighbor to horizontal coordinate zero changes its height by o(d), by the parallel-line property and common tangent modulus. This is a separate relative error for each gap. The new column satisfies the angle constraint strictly and preserves the crossings, labels and intrinsic separation. If one projection was ≤ 2/3, then |n₀·e| ≤ 2/3 + o(1) and all gaps strictly decrease. This proves the assertion, including for the pair test with one constant argument.

**Motion of tests.** At an active column with strict constraints, freeze its frame. The same sheets persist as graphs locally in space and time. Varying x in this frame gives a stationary test value at the column. Varying t with x fixed gives an upper support for the minimum, touching it at the chosen time. We also allow one upper bound on a to be active when a continuing test beyond the bound still majorizes the minimum, as verified in Section 6.

For precision, on a compact time interval before T the minimum capped by a sufficiently small constant is locally Lipschitz. All minimizing columns with value at or below the cap have gaps bounded below there by compactness, and are away from the angle and intrinsic cutoffs and the other forbidden boundaries as just described or proved below. In this statement one may use the full compact set of candidates with value at most the cap and projections at least 2/3, for the constraints other than the allowed a cutoff. Local graph continuations have bounded time derivatives on a finite cover, with positive common duration on a smaller time neighborhood. In the allowed cutoff case the same continuations still give upper bounds. Carrying a minimizer at either time to the other, or carrying the constant, proves the Lipschitz assertion. At a differentiability time the derivative equals that of any touching upper support, by the two-sided derivative test. No smooth choice of a minimizer is required.

Thus if the nonconstant active tests satisfy (8) or (9) below a fixed small cap, the capped minimum m obeys |m′| ≤ CK m L(m) almost everywhere. The same argument applies to (2). Integrating gives

```text
L(m(t)) ≤ L(m(0)) exp(C ∫₀ᵗ K(s) ds).                                (10)
```

The initial minimum is positive. Hence such a family cannot have values approaching zero.

## 6. Exclusion in two stages

Choose a₀ > 0 small enough for all the preceding triple estimates and direction comparisons at diameter ≤ 2a₀, and well below η/4. This choice includes uniform isolation of the three local graphs. It is possible by the four-point bound of Section 2, first fixing the chart and isolation radii and then decreasing a₀. In particular there are no intervening crossings on such triple columns. For the pair estimates the isolation radius will be obtained separately.

**First stage, A ≤ B.** For each choice of labels and order in Section 2 with A ≤ B, take triple columns with a,b ≤ a₀ and test W(a,b). It is comparable to r, so both upper constraints are strict at a sufficiently small active value. Section 5 and (8) give (10). Consequently there is no shrinking triple of this type. Indeed, a noncollinear shrinking triple gives shrinking columns by Section 2, with the ordered graphs and crossings preserved once a frame is chosen. The orientation giving entry, exit, entry specifies which patch supplies the strip. This stage includes every triple of a single patch.

**Second stage, A > B.** Fix the patch of magnitude A and the one of magnitude B, with the same sign. Minimize jointly over the following tests and a small positive constant.

* Use W(a,b) on triples entering A, exiting A, entering B, with a,b ≤ a₀.
* Use W(a₀,b) on pairs exiting A and entering B, with b ≤ a₀.

The pair test requires only the two indicated crossings, with no restriction on other sheets. Since W ≥ c b, a sufficiently small value makes the upper bound on b strict. A triple with a = a₀ has exactly the pair value. Following it slightly past a₀ in x or t gives an upper bound for the minimum via the corresponding pair, by monotonicity in a. Hence stationarity and the support argument remain valid also at this cutoff.

We prove that at all sufficiently small **minimizing pair** values there is a uniform isolation radius for the pair. If this failed, take such minimizers of value tending to zero with a third sheet approaching. The gap b tends to zero and the pair projections are above 2/3. The third arc can be intersected with the same vertical line at distance tending to zero from the pair, by Section 2 and transversality. Its projection exceeds 1/2. There are just three nearby graphs. A third crossing between the two is impossible, since one leaves A and enters B with empty space immediately after the first crossing and immediately before the second. A single intervening crossing would change occupancy once. If the extra crossing lies above B's entry, it exits B. Reversing the frame gives a shrinking triple with an occupied strip of magnitude B facing a patch of magnitude A, with B < A, already excluded in the first stage. If it lies below A's exit it enters A. Its gap a from that exit tends to zero. The triple value W(a,b) is strictly smaller than W(a₀,b), contradicting minimality. This exhausts all cases. The isolation assertion follows, with a possibly smaller cap and radius. Equivalently, failure of every choice of a positive cap and radius would supply just the sequence used in this contradiction.

For active triples use (8), and for active pairs now use (9). Decrease the cap once more if needed for the pair chart estimates. Section 5 proves (10) for the joint minimum. Since W ≤ C r, this excludes shrinking triples of the second type.

**Conclusion.** No three-sheet approach remains. For all pairs separated in parameter minimize Euclidean distance with a small constant cap. At a small nonconstant minimum the intrinsic cutoff is inactive and the joining segment is perpendicular to both tangents. Use that segment as vertical axis. There is a uniform pair isolation radius by absence of a third sheet. The vertical gap is stationary, and its time derivative at the fixed column equals the derivative of the minimum whenever the latter exists, using the same support argument. Equations (2) and (10) finish the exclusion of two-sheet approaches.

For completeness the resulting positive distance δ between points separated in parameter also bounds perimeter in this setting. Area is conserved for each contour since the normal velocity is, up to orientation, the tangential derivative of the single-valued stream trace. Equivalently use the smoothed stream of Section 3, integrate the normal flux around the curve and pass to the limit at a fixed time by the projected self bound and positive nonlocal separation at that time. On each curve place points equally spaced in arclength with spacing between η and 2η. Disks about them of a fixed radius much smaller than min(δ,η) are disjoint. Each disk contains at least a fixed fraction of its area inside the patch, since only the local nearly straight graph passes through it. More explicitly, the arc of arclength η to either side projects monotonically in the central tangent direction with slope in this frame below 1/10, and the rest stays at distance at least δ. A sector on the interior side is therefore contained in the patch. The number of disks is bounded by conserved area divided by this fixed area. Thus lengths are bounded and the short-arc chord estimate plus δ gives the asserted arc-chord bound.

## 7. What the argument leaves open

A fourth nearby graph would add terms to (3) outside the two-gap system. With opposite scalar signs, a positive eigenvector need not exist. For example, formally setting A = 1, B = −1 in (5) gives a negative discriminant for X > Y. These are limitations of the argument. The proof neither constructs singular data nor guarantees a common tangent modulus or an integrable curvature maximum for arbitrary smooth initial contours.
