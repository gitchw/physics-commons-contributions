# Uniform plane extensions for Mandelbrot hyperbolic components

## 1. Result and inputs

Write D for the open unit disk, T for its boundary and B(a,r) for an open Euclidean disk. Let H be a hyperbolic component of the quadratic family z ↦ z² + c. Its inverse multiplier is ψ = ψ_H. Set

    a_H = ψ(0),    r_H = |ψ′(0)|,    f_H = (ψ − a_H)/ψ′(0),
    P(w) = w/2 − w²/4.

For a satellite use the model map m(w) = w. For a primitive component, including the main cardioid, use m(w) = P(w).

**Theorem.** There is an absolute L ≥ 1 such that for each H there is an orientation-preserving homeomorphism E of the plane satisfying

    E(m(w)) = f_H(w)                                  (|w| ≤ 1),
    |x − y|/L ≤ |E(x) − E(y)| ≤ L |x − y|             (x,y in the plane).

The map is conformal inside the model. Multiplication by ψ′(0) and translation by a_H give a plane quasiconformal map of dilatation at most L² taking the closed model onto the closure of H. In particular the constant is independent of all periods, denominators and tuning depths. The primitive model retains its cusp.

**Dependence on prior results.** This is a deduction using two uniform estimates from a recent preprint [J]. We take them as inputs. Thus if those estimates are regarded as provisional, the theorem has the same qualification. There is no assumption about local connectivity or the diameters of little copies. The last corollary on copies will separately specify its input [P].

* [M], Lemma 5.2, its proof and equation (7), §6 including Remark 6.4 and Theorem 6.5. On the curve of cycles of formal period n modulo cyclic order, the multiplier λ is proper. Off λ = 1 the parameter c is a local coordinate. At λ = 1 the multiplier is a local coordinate, and projection to c has local degree two at a primitive root and one at a satellite root on the corresponding sheet. The attracting sheet gives the chart ψ. Its restriction to D is univalent and its boundary parametrization is a homeomorphism. At a primitive q-th root of unity ξ, q ≥ 2, the attached component S exists, is satellite, and

      ψ_S(1) = ψ_H(ξ),       ψ_S′(1) = −ξ ψ_H′(ξ)/q².                 (1)

  Indeed the derivative of the child multiplier with respect to the q-th power of the parent multiplier is −q there. See also [J], Proposition 10.9. The two component interiors are disjoint.
* [J], Corollary 1.5. There is ρ > 0 independent of n such that λ has no critical value in B(0,1+ρ) on those curves.
* [J], Proposition 10.8. At a center of period n every other cycle of exact period n has log modulus of its multiplier at least ε > 0, independent of n.
* [K], Theorem 1.1, in particular (1.3). A bi-Lipschitz embedding of T into the plane extends to a bi-Lipschitz homeomorphism of the plane with bounds depending only on the two Lipschitz bounds.

The distinction between local and global injectivity matters. For instance, [J], Theorem 1.4(2) gives univalence in disks centered on T for satellites. This alone leaves open whether two remote arcs approach one another after normalization. We will use the space occupied by the satellites of **each** H, including those of primitive H, to rule this out and to control the opening of the cusp.

## 2. Compactness on a common larger disk

Choose 1 < R < min(1+ρ, exp(ε/3)). Properness and the critical-value gap make the multiplier a finite unbranched covering over B(0,R). Each sheet there has a single-valued holomorphic inverse since the disk is simply connected. Project the inverse for H to c. This extends ψ holomorphically. The projection facts in §1 imply that f_H′ is zero-free on B(0,R) for satellites. For primitives its only zero there is simple and at 1. This argument concerns the sheet, and asserts no global injectivity of the projection on the larger disk.

Here is the normalization argument, adapted from [J], §10.8, to the whole outer annulus and both types. We claim

    ψ({1/2 < |w| < R}) ∩ ψ({|u| ≤ 1/2}) = ∅.                        (2)

On H all cycles other than the attracting one are repelling. All the zeros of the n-th iterate minus the identity are simple there, so they continue over simply connected H with exact periods preserved. For each other n-cycle, log modulus of the multiplier is a positive harmonic function of u in D, at least ε at zero. By Harnack it is at least ε/3 for |u| ≤ 1/2. Thus a point of the intersection cannot correspond to a different cycle by the choice of R, or to the attracting cycle because its multiplier has modulus at most 1/2. There is no formal-period exception at w = 1 over H, since it would require a parabolic cycle. This proves (2).

Koebe's quarter theorem on B(0,1/2) gives B(0,1/8) in its normalized image. Consequently 1/f_H is bounded by 8 on 1/2 < |w| < R. In D the normalized univalent family is locally bounded by the growth theorem. From every sequence extract limits on D for the maps and on the annulus for their reciprocals. The first limit is univalent by normalization and Hurwitz. The second agrees with its reciprocal on the overlap, so is nonzero there and hence everywhere in the annulus by Hurwitz. Inverting and gluing gives locally uniform convergence on B(0,R), with all derivatives.

Denote the compact closures for the two types by F_s and F_p and their union by F. Every member f is univalent in D. By Hurwitz applied to f_H′ in the satellite case and f_H′/(w−1) in the primitive case, the zero descriptions persist. The functions to which Hurwitz is applied have value 1 or −1 at zero. In particular there are absolute two-sided bounds

    |f′(w)| ≍ 1  on F_s,          |f′(w)| ≍ |1−w|  on F_p            (|w| ≤ 1).   (3)

Throughout, ≍ means upper and lower bounds with absolute positive constant factors. Compactness also bounds all fixed derivatives on any fixed smaller closed disk.

## 3. Space outside a limit component

**Exterior disk lemma.** There are absolute b > 0 and B < ∞ such that for every f in F, every primitive q-th root of unity ξ with q ≥ 2, and every 0 < h ≤ q⁻², there is an open disk disjoint from f(D) of radius b h |f′(ξ)| whose center is within B h |f′(ξ)| of f(ξ).

First use f = f_H and let g = f_S for the satellite in (1). In the normalized parameter plane of H the open child is exactly

    f(ξ) − [ξ f′(ξ)/q²] · (g(D) − g(1))/g′(1).                      (4)

For δ = q²h ≤ 1, the disk B(1−δ,δ/2) is in D. Koebe's quarter theorem applied to g on this disk, together with (3), puts a disk of radius at least a constant times δ inside (g(D)−g(1))/g′(1), centered within a constant times δ of zero. The distance estimate follows by integrating g′ on the radius. Now (4) gives the lemma for actual charts.

For a limit fix ξ and h first. Along an approximating sequence the centers have a convergent subsequence and the radii converge to b h |f′(ξ)|. If f(w) for some w in D belonged to the open limiting disk, the approximating values at w would belong to the corresponding disks eventually. That contradicts disjointness. This proves the lemma for all limits. No simultaneous convergence of an infinite list of children is required.

## 4. No contacts between distinct boundary points

We will use one elementary fact about rescaling. If holomorphic maps on the upper half-plane converge locally uniformly there to a nonconstant map, each point of the limiting image is in every sufficiently late image. Apply Rouché on a small circle about a preimage. In particular two limiting images cannot overlap if the approximating maps have disjoint images on every chosen pair of bounded preimage neighborhoods for all sufficiently late indices. An omitted open disk with converging center and positive limiting radius must miss the limiting image. These arguments also work for domains eventually containing every given compact subset.

Fix f in F and write γ(t) = f(exp(it)), holomorphic for complex t near the real line and defined throughout the upper half-plane. Boundary values cannot lie in f(D). Otherwise continuity of the inverse on f(D) applied to a radial sequence would give an interior preimage as its limit.

Suppose γ(u) = γ(v) = p for distinct arguments modulo 2π. At a regular argument u the rescalings

    [γ(u + h z) − p]/h  →  γ′(u) z                 (h ↓ 0, Im z > 0)

give an open half-plane through the origin as limiting image. At a critical argument use √h in the input, obtaining γ″(u) z²/2, whose image misses only a closed ray. The two limiting images must be disjoint. Indeed an overlapping point would give preimages in two disjoint small angular neighborhoods for the same parameter, by the rescaling fact and injectivity in D. A slit plane intersects every open half-plane, so both arguments must be regular. The two half-planes must then be complementary, leaving only their common boundary line.

At least one of the two regular arguments, say u, is nonzero modulo 2π. Choose h tending to zero and roots ξ of orders q ≥ 2 with

    h ≤ q⁻²,             |ξ − exp(iu)| ≤ 2π h.

For rational u/(2π) keep the root fixed. For irrational u/(2π) use reduced continued-fraction convergents a/q and h = q⁻². Equivalently, pigeonholing Q+1 multiples modulo one gives |u/(2π) − a/q| ≤ 1/(qQ) for q ≤ Q, with unbounded reduced denominators as Q increases.

The exterior disk lemma in the coordinates (c−p)/h gives omitted disks with bounded centers and radii bounded below, since f′(exp(iu)) ≠ 0. A subsequential limiting disk would have to miss both complementary half-planes. No open disk fits on a line. This contradiction proves injectivity on the closed disk for **every** f in F.

## 5. The primitive cusp has a uniform opening

For f in F_p put

    A = −f″(1)/2,           d = i(1 + f‴(1)/(3 f″(1))),
    Γ(t) = [f(exp(it)) − f(1)]/A = t² + d t³ + O(t⁴).               (5)

Here |A| ≍ 1, d is bounded and the remainder is uniform by §2. We prove that Im d has a strictly positive absolute lower bound. This is an additional nondegeneracy statement beyond the simple zero of f′.

Take t = 2π/q with q tending to infinity. In the coordinates centered at Γ(t) and divided by t³, the two limits for Im z > 0 are

    [Γ( t + t² z) − Γ(t)]/t³  →   2z,
    [Γ(−t + t² z) − Γ(t)]/t³  →  −2z − 2d.                          (6)

Their images are disjoint by the same preimage argument. The input separation is 2t, whereas bounded z perturbs the inputs by only O(t²). Thus Im d ≥ 0. The two images leave a closed horizontal strip of width 2 Im d.

Use the exterior disk lemma at exp(it) with h = 1/q². After the normalization of (6), the centers are bounded and the radii are

    b |f′(exp(it))| / (q² |A| t³)  →  b/(2π²),

because |f′(exp(it))|/|A| = |Γ′(t)| = 2t + O(t²). A limiting open disk of that radius must fit in the strip. Hence

    Im d = Re(1 + f‴(1)/(3 f″(1))) ≥ b/(2π²) > 0.                 (7)

The bound also holds for ψ_H in place of f_H since the ratio is unchanged. In particular the two sides cannot collapse to a cusp of higher order in a limit.

## 6. A plane extension that keeps the multiplier correspondence

We give the details because the inverse of the cardioid parametrization is singular at its cusp. A circle extension theorem applied directly to that parametrization would lose the required bounds.

### 6.1. Regular boundaries

In fact all f in F_s are uniformly bi-Lipschitz on a common slightly larger disk B(0,1+η), with η > 0 absolute. If no such lower Lipschitz bound existed, there would be f_j in F_s and distinct x_j,y_j in B(0,1+1/j) with difference quotients tending to zero. Take a convergent subsequence of maps and points. Distinct limiting points contradict §4 and coincident points contradict (3), since the quotients then converge to the derivative by integration on the segment. An upper bound follows from compactness on a smaller disk than B(0,R). Thus the embeddings of T are uniformly bi-Lipschitz. Apply [K] on the outside and use f itself on the closed disk. The pieces are homeomorphisms onto the corresponding closed sides by the Jordan curve theorem and agree on the boundary. The global metric bounds follow by the gluing argument in §6.4.

### 6.2. Filling the narrow exterior at a primitive cusp

Include P in the primitive family for this construction. It is a fixed scalar multiple of the normalized main chart and has A = 1/4 and d = i. For each map f of this enlarged family write F_f(w) = (f(w)−f(1))/A. Use its boundary Γ from (5) to define real-analytic functions of s near zero by even and odd parts,

    U(t²) = [Γ(t) + Γ(−t)]/2,
    V(t²) = [Γ(t) − Γ(−t)]/(2t³),
    G_f(s,y) = U(s) + y V(s)                          (s,y real).

The quotients extend by their power series since the linear coefficient of Γ vanishes. These series converge on a common neighborhood with uniform bounds on the derivatives on smaller neighborhoods. The two columns of the real derivative of G_f at zero are 1 and d, with determinant Im d uniformly positive. On a fixed small rectangle about zero the maps G_f are orientation-preserving and uniformly bi-Lipschitz. Indeed the derivatives there differ from the respective derivatives at zero by less than half a common lower singular-value bound. Integrate on segments in the rectangle.

In these coordinates the boundary near zero is exactly

    Γ(t) = G_f(t²,t³).

Choose a single small t₀ > 0. The closed region

    W = {(s,y) : 0 ≤ s ≤ t₀², |y| ≤ s^(3/2)}

maps under G_f to the closure of the narrow exterior between the two arcs, cut off by the straight segment s = t₀² in these coordinates. Here and below “exterior” refers to the Jordan domain Ω_f = F_f(D). To justify a common choice, first fix t₁ > 0 small enough that the arcs |t| ≤ t₁ are in the rectangle in (s,y) coordinates. The rest of the boundary, t₁ ≤ |t| ≤ π, stays a uniform positive distance from zero by compactness and §4. Take 0 < t₀ < t₁ small enough that G_f(W) avoids that rest for every f. Rectangle injectivity now shows that the only boundary intersections are the two prescribed arcs. The interior of W is on the right of the oriented upper arc (t positive and increasing). Since the boundary of Ω_f is positively oriented and G_f preserves orientation, this connected interior maps outside Ω_f. The open cutting segment is also exterior by continuity and avoidance of the boundary.

It follows that the union of the closed Ω_f and G_f(W) is the closed Jordan region bounded by the remaining arc and the cutting segment. For detail, the two closed disks meet exactly in the common boundary arc from −t₀ through zero to t₀. Gluing two topological disks along a proper boundary arc gives a disk, as seen by parametrizing them by the two closed half-disks with the common arc as diameter. Its outer curve is the stated simple curve. The cutting segment is straight because G_f is affine in y.

### 6.3. Matching the two filled regions

Work first in the F_P and F_f coordinates. On the closed Ω_P take F_f composed with the inverse of F_P. On G_P(W) take G_f composed with the inverse of G_P. These maps agree along both arcs, including the tip. In the open Ω_P the modulus of the conformal derivative is bounded above and below by absolute positive constants, by (3) and P′(w) = (1−w)/2. On the added region the two-sided Lipschitz bounds follow from the rectangle construction.

Parametrize each new outer boundary on T using Γ(t) for t₀ ≤ t ≤ 2π−t₀ and linear interpolation from Γ(−t₀) to Γ(t₀) on [−t₀,t₀]. These parametrizations are uniformly bi-Lipschitz. Indeed they are injective, have uniformly bounded piecewise second derivatives and speeds bounded above and away from zero on each piece. At each joint the segment and curved arc meet transversely with a uniform angle bound. In rectangle coordinates the segment is vertical and the tangent of the curve is (2t,3t²) at t = ±t₀. The derivatives of G_f have uniformly bounded condition number. For points just across a joint the two outgoing tangent vectors therefore separate their images by at least a fixed multiple of the sum of the parameter distances to the joint, after absorbing the quadratic Taylor errors. On a single piece use the speed bound with the same Taylor estimate. For pairs separated in parameter, compactness and injectivity give the remaining lower bound.

Apply [K] to the two outer parametrizations to obtain plane bi-Lipschitz maps Q_P and Q_f. Use Q_f composed with the inverse of Q_P on the closed exterior of the filled region. This matches the map already defined on its boundary, including the interpolated segment since both G maps are affine there. We have a plane homeomorphism by gluing, preserving orientation because it is conformal on Ω_P. Undoing the two affine changes of coordinates costs only absolute factors in the metric bounds, since |A| ≍ 1. The resulting map agrees with f composed with the inverse of P on the entire original closed cardioid.

### 6.4. Global metric bounds

In both constructions the seam curves in the source and target consist of a real-analytic Jordan parametrization (possibly with one critical point) and, in the primitive case, one straight segment. Every line meets the analytic curve in finitely many points. Otherwise the real-analytic equation of membership in the line would vanish identically on the parameter circle, impossible for a Jordan curve. Partition any line segment at these intersections and at its intersection with the cutting segment, allowing a collinear subinterval. On each resulting open piece integrate the uniform derivative bound in the conformal region or use the bi-Lipschitz bound on the other closed pieces. Pass to endpoints by continuity and sum lengths. The identical argument with the inverse gives the lower bound. This proves the theorem. An orientation-preserving L-bi-Lipschitz plane homeomorphism is L²-quasiconformal by the bounds on its extreme stretches.

## 7. What this gives for sizes

For any parent H and child S as in (1),

    diam(H) ≍ r_H,
    diam(S) / diam(H) ≍ q⁻² · σ_H(ξ),
    σ_H(ξ) = 1 for satellite H,     σ_H(ξ) = |1−ξ| for primitive H.   (8)

Indeed the first statement follows from the theorem and the fixed model diameters. Apply (3) to both charts in (1) for the second. In particular the primitive-parent child at angle 1/q has relative diameter of order q⁻³. The satellite-parent comparison was already in [S], following Lemma 2.2. All constants in (8) are independent of the position of that edge in any chain.

For clarity, one consequence for **copies** with a restricted final string of satellites can be stated without an implicit dependence on the entire renormalization history. Start at any primitive H₀ (or the main cardioid) and take m ≥ 1 successive direct satellite steps of denominators q₁,…,q_m, with first root of unity ξ₁. Write M_j for the canonical copy at H_j. With [P], Theorem 1.1 as an additional input, there are absolute C₀ and D₀ ≥ 1 such that

    diam(M_m) / diam(H_m) ≤ C₀ D₀^m (q₁ ⋯ q_m)² / |1−ξ₁|.           (9)

Indeed the M_j are nested by tuning [M, §8], and [P] gives diam(M₀) ≤ C₀ diam(H₀) (enlarge C₀ for the main cardioid). Multiply the lower bounds from (8) for this string. Thus a bound on the final relative period q₁⋯q_m suffices for a bound independent of all earlier levels, since each q_j ≥ 2 and |1−ξ₁| ≥ 4/q₁. This is only a consequence of component scales and containment, with no sharpness claim.

**Unresolved here.** Estimate (9) grows with the final string. It does not give a universal diameter comparison for satellite copies. The plane extensions concern the principal closed component only. They impose no prescribed map on the rest of its tuned copy.

## Sources

* [Problem PC-5084](https://openrsi.foundation/openrsi-physics/commons/p/PC-005084/) and D. Dudko, [On the MLC Conjecture and the Renormalization Theory in Complex Dynamics](https://arxiv.org/html/2512.24171v1), §1.2, Conjecture 1.2.
* [M] J. Milnor, [Periodic Orbits, Externals Rays and the Mandelbrot Set](https://arxiv.org/pdf/math/9905169), §§5–6 and 8.
* [J] M. Jaswal, [Nearly neutral cycles of unicritical polynomials](https://hexagonmath.org/pdf/2612.06494v1), Corollary 1.5, Propositions 10.8–10.9 and §10.8.
* [K] L. V. Kovalev, [Optimal extension of Lipschitz embeddings in the plane](https://arxiv.org/pdf/1808.04830), Theorem 1.1.
* [P] M. Jaswal, [The size of primitive copies of the Mandelbrot set and local connectivity](https://hexagonmath.org/pdf/2612.06496v1), Theorem 1.1 and pp. 4–5.
* [S] M. Jaswal, [Local connectivity of the Mandelbrot set at satellite parameters with unbounded denominators](https://hexagonmath.org/pdf/2612.06501v1), Theorems 1.2–1.3, Lemma 2.2 and the following comparison.
* M. Jaswal, [The Mandelbrot set is locally connected](https://hexagonmath.org/pdf/2612.06189v1), §8, paragraph on hyperbolic components, for the earlier statement of what remained open.
