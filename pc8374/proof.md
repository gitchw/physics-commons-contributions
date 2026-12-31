# Metric emergence at the birth of the bounded region of the quadratic Hénon map

## 1. Result and scope

Fix a sufficiently small positive real h. Throughout the quantization problem use just

    f(x,y) = (2x + x² − h⁴ − y, x).

This is a polynomial Hénon map with b = 1. Let B be **all** points with bounded two-sided orbit. Use ordinary Euclidean distance in the original plane. For an invariant measurable subset S of B of positive area, write Dₙ(S) for the optimal mean distance from the limiting orbit law to n probabilities on the closure of S, in 1-Wasserstein distance W₁. The mean uses normalized planar area on S. Empirical limits exist almost everywhere by the ergodic theorem, applied to a countable dense set of continuous test functions on B. The required count is the least n with Dₙ(S) < ε.

**Theorem.** There are absolute positive c, C, h₀ such that for every 0 < h < h₀ the following hold.

1. B is compact. Its area satisfies

       |B| = h⁵ (24√2/5 − (2√2/7)h² + O(h⁴)).                      (1)

   There is a compact invariant union G of irrational invariant circles in B with

       |B ∖ G| / |B| ≤ C exp(−c/h).                                  (2)

2. For every n ≥ 1, a list of at most n actual orbit laws on G covers **every** law from G within C h²/n. For arbitrary probability centers,

       c h²/n ≤ Dₙ(G) ≤ C h²/n,
       c h²/n ≤ Dₙ(B) ≤ C h² (1/n + exp(−c/h)).                      (3)

   At this same fixed h, high emergence on **any** bounded invariant S of positive area is equivalent to positive area and high emergence on S ∖ G. Each cost uses its own normalized area and allowed center space.

3. There is a specific positive finite constant L, given by (15) below, such that

       n Dₙ(G) / h² → L                 as h → 0 and n → ∞,
       n Dₙ(B) / h² → L                 in the same limit if n exp(−c/h) → 0.    (4)

   The first limit requires no relation between the two parameters. Thus the coefficient for the entire bounded set is sharp over a range extending to exponentially many representatives. In particular, if ε/h² → 0 and h² exp(−c/h)/ε → 0, then the required count on B is asymptotic to L h²/ε, by bracketing with counts just above and below this value.

Constants may be increased, and c decreased, to make finitely many estimates simultaneous. Parts 1 and 2 hold for individual maps. Part 3 compares their quantization curves. No conclusion about the rate on the exceptional set at arbitrarily fine scales is inferred from its small area. This leaves the existential question open.

The central point is to control the entire bounded region, including the outer edge and the cost in the original collapsing coordinates. For the role of classical interpolation, KAM and quantization results see §10. We give the estimates needed here, including a quantitative invariant-circle argument in §9.

## 2. A uniform box and a symmetric interpolation

Write g(q) = q² − 1. The transformation

    (x,y) = h² Zₕ(q,p),    Zₕ(q,p) = (q, q − hp + h²g(q)/2)

has absolute Jacobian h⁵ for (x,y) and gives the symmetric step F

    Q = q + hp + h²g(q)/2,      P = p + h (g(q)+g(Q))/2.               (5)

F is a half kick, a drift and a half kick. Replacing p by −p conjugates F to its inverse. In these coordinates use planar area dq dp.

Along a bounded two-sided orbit the second difference of q is h²g(q). Taking a sequence approaching its supremum shows that the supremum belongs to [−1,1]. Put M = max(1,−inf q) and R = 1 + M. Every forward increment v satisfies

    j v ≤ R + h² j(j−1)/2

by the lower bound −h² on the second difference. Time reversal bounds negative increments the same way. Taking j = ceil(√R/h) gives |v| ≤ 2h√R for h ≤ 1. For M ≥ 4, start at q < −3M/4 and take k = floor(M/(8h√R)). Through time k we have q ≤ −M/2. The increase in the forward increment over k steps is at least k h² M²/8 and at most 4h√R. For small h, k ≥ M/(16h√R), so M³ ≤ 512 R. This bounds M and then p by (5). The same box works for all small h. For clarity, the bound on increments at indices k and 0 is applied to q[k+1]−q[k] and q[1]−q[0], so the k second differences use indices 1 through k. B in these coordinates is the intersection of all integer iterates of a closed box, hence compact. Invariance modulo null sets suffices for S, by intersecting all iterates and ignoring null sets. If only forward inclusion is assumed, finite area and invertibility give equality modulo null sets. The center arguments use actual typical laws supported on the closure of the original set.

We use a real analytic Hamiltonian H = Hₕ on a sufficiently large fixed box with a fixed complex neighborhood. It is even in p, has critical points (±1,0), and with V(q) = q − q³/3 satisfies

    H = p²/2 + V(q) + h² H₂ + O(h⁴),
    H₂ = p² V″(q)/12 − V′(q)²/24,
    ‖F − flow_H(h)‖ ≤ C exp(−a/h)                                    (6)

for some a > 0. The norm is a supremum norm on a complex neighborhood and additive constants are fixed by convention. Boxes can be enlarged by any fixed amount before choosing a and h₀.

Here are details of exponential interpolation for this step. Formally take the logarithm of the pullback U of (5) with step z, using powers of U−1. The coefficient of zʲ only uses powers through j. This logarithm is a derivation preserving the Poisson bracket in the infinitesimal sense. Indeed each coefficient of exp(t log U) is polynomial in t and both product and bracket identities hold for every nonnegative integer t by iteration. Differentiate them at t = 0. Thus the coefficients act by divergence-free polynomial vector fields Xⱼ, as seen on q,p and their bracket. They vanish at the two fixed points by the difference formula. Only odd j occur because replacing z by −z inverts F. Reflection in p sends each Xⱼ to its negative as a vector field, so its Hamiltonian is even in p.

For example, the derivation applied to q and p gives polynomial components (a,b). Differentiating the bracket identity on this pair yields ∂q a + ∂p b = 0, so a polynomial Hamiltonian exists by integration.

On nested fixed complex boxes the iterates through j stay in the larger box for |z| ≤ ρ/j with ρ small, by the uniform O(|z|) step bound. Applying the logarithm series to the two coordinate functions and using the binomial sums ≤ 2ᵏ for power k, Cauchy's estimate gives ‖Xⱼ‖ ≤ (Cj)ʲ on the smaller box. Set m = floor(κ/h), truncate the log through m and take its time-one flow. For |z| ≤ 2h and κ small the truncated field is O(h) there, so its flow on a slightly smaller box is analytic and bounded. The pullback of this flow is the exponential of the truncated derivation. Its Taylor series agrees with the step through degree m by the formal identity. The error at z = h is O(2⁻ᵐ) by the maximum principle. At z = h divide the field by h to obtain the Hamiltonian field of H. The tail starting at j = 5 is O(h⁴) after division, by bounding (Cjh)ʲ by (Cjh)⁵ times a geometric factor. Matching terms through degree three yields (6). Explicitly the extra velocity at order h³ is (p V″/6, (V′V″ − p²V‴)/12). The estimates apply also to any fixed number of derivatives on a smaller neighborhood.

## 3. Outer confinement and lobe area

Put Uₕ(q) = H(q,0), e = Uₕ(−1), s = Uₕ(1), Rₕ = √(s−e). Below, h = 0 in a Hamiltonian expression means the unperturbed cubic oscillator. On fixed boxes we can set

    H = Uₕ(q) + w²/2,    w = p (1 + O(h²)),    p = bₕ(q,w),
    A(q,w) = ∂w bₕ(q,w) = 1 + O(h²).

Indeed use the positive square root of 2(H−Uₕ)/p² with the removable value at zero. The function A is even in w. All changes are analytic on fixed smaller neighborhoods. On the real interval of interest Uₕ has only the two stated critical points, because (6) gives simple critical points there and the step fixes them exactly. The closed lobe Ω is the part of H ≤ s with q ≤ 1 in our box. It runs from the simple left root ℓₕ = −2 + O(h²) of Uₕ = s to q = 1.

**Confinement.** For d = exp(−β/h) with any sufficiently small fixed β > 0, the transformed B is contained in

    {q ≤ 1, H ≤ s + d}.                                               (7)

In fact consider a point of B with larger energy E and choose the time direction by reflection so p ≥ 0. The continuous H-orbit moving right has speed w/A, w = √(2(E−Uₕ)). Even if it starts at rest it is at a left turning point with strictly positive acceleration. The time to q = 1 + η for a fixed small η > 0 is ≤ C(1 + |log d|). Near the saddle this follows by integrating C/√(d + (q−1)²). On the part to the left of, say, −3/2, use −Uₕ′ ≥ c and integrate the inverse square root from the left turning point or starting point. The remaining compact portion away from the saddle has a uniform energy gap. These paths through the next mesh time stay in a fixed box. To choose boxes without circularity, first bound E using the box of §2 and (6), then enlarge the momentum range using E and the minimum of V on the traversed q interval, with a fixed margin for (6).

On this time interval the discrepancy at mesh times is bounded by C h⁻¹ exp(−a/h) exp(C(1 + |log d|)) by summing one-step errors, since the flow step has Lipschitz constant ≤ exp(Ch). Choose β so this tends to zero. At the mesh time just after crossing we get q > 1 for the discrete orbit, a contradiction. This proves (7). Integrating the difference of the two w widths for levels s and s+d gives an area outside Ω of at most C d(1+|log d|). At the simple root the loss is O(d) by the change of variable Uₕ. At q = 1 bound the width difference by C min(√d, d/(1−q)). This argument treats the entire bounded set, independently of a choice of inner invariant circle.

**Area of Ω.** It depends smoothly to second order on perturbations in (6) preserving the two critical points and evenness. Indeed s−Uₕ factors on [ℓₕ,1] as (q−ℓₕ)(1−q)² times an analytic function uniformly bounded away from zero. Use q = ℓₕ + (1−ℓₕ)t² to integrate the two momentum branches on a fixed interval. The simple root varies smoothly by the implicit function theorem. The divisions by the root factors are bounded in fixed differentiability norms with a finite derivative loss by Taylor's formula. Thus the O(h⁴) remainder in (6) changes area by O(h⁴), and the linear variation in h² is obtained by differentiating the boundary graphs.

At h = 0 the positive graph is p₀(q) = √(2/3)(1−q)√(q+2). Since H₂(1,0) = 0, the first variation of area is −∮ H₂ dt, integrating along the two separatrix branches in flow time. This follows also by differentiating p at fixed q, giving −H₂/p on each branch. Endpoint terms vanish and the singularity at the left end is integrable. Integrating the derivative of p V′ along the orbit gives ∮ p² V″ dt = ∮ (V′)² dt. Consequently

    |Ω| = 2 ∫[−2,1] p₀ dq − (h²/24) · 2 ∫[−2,1] (1−q²)² / p₀ dq + O(h⁴)
        = 24√2/5 − (2√2/7) h² + O(h⁴).                               (8)

For the two integrals with their factors 2, substitute q = 3t²−2. The integrands become 36√2 t²(1−t²) and 18√2 (1−t²)(3t²−1)². We still need a lower bound for the area of actual bounded points.

## 4. Period and uniform twist up to the saddle

Use the increasing potential coordinate

    u = sign(q+1) √(Uₕ(q)−e),   q = Qₕ(u),   −Rₕ ≤ u ≤ Rₕ.

Near −1 this is regular. Near q = 1 it has a nondegenerate maximum. Thus Qₕ is regular at the left endpoint and analytic in √(Rₕ−u) at the right endpoint with a nonzero linear coefficient. All local representations have uniform bounds on fixed smaller neighborhoods. For example factor Rₕ−u(q) = (1−q)² times a positive analytic unit and invert its signed square root. On compacts away from the right endpoint there is smooth convergence as h → 0. For an orbit with H = e + r², 0 < r < Rₕ, put

    u = r sin θ,    w = √2 r cos θ,
    Yₕ(θ,r) = (Qₕ(u), bₕ(Qₕ(u),w)),
    ρ(θ,r) = Qₕ′(u) A(Qₕ(u),w) / √2,     T(r) = ∫[0,2π] ρ(θ,r) dθ.     (9)

Here dt = ρ dθ by Hamilton's equations, including the regular continuation through the turning points. The area element is 2rρ dθ dr. Set δ = Rₕ−r and Λ = 1+|log δ|. Near the outer endpoint and with t denoting the angular distance to π/2 modulo 2π,

    ρ ≍ (√δ + t)⁻¹,    |∂r ρ| ≤ C (√δ + t)⁻³,
    T ≍ Λ,             T′(r) ≍ 1/δ.                                 (10)

The first line follows from the square-root expansion, since Rₕ−r sin θ ≍ δ+t². For the lower bound on T′, the Qₕ″ sin θ term near π/2 is positive and comparable to (δ+t²)^(−3/2). Derivatives falling on A there are at most C/(δ+t²), and terms away from this neighborhood are bounded. Integration proves (10). The symbol ≍ means comparison on both sides by positive constants independent of the small parameters.

On the remaining range T′(r) ≍ r. To see the strict sign at h = 0, u(q) = (q+1)√((2−q)/3) has u′ > 0, u″ < 0 and u‴ < 0 for −2 ≤ q < 1, by differentiation. Hence Q₀‴ = (3(u″)²−u′u‴)/(u′)⁵ > 0. Pairing opposite sines in ∫ Q₀″(r sin θ) sin θ dθ gives the lower bound by a positive constant times r. The bound persists on compact ranges including r = 0 because T is even analytic there and its first two derivatives converge. Thus the action and angle

    I(r) = ∫[0,r] 2v T(v) dv,    φ = ∫[−π/2,θ] ρ(α,r) dα / T(r)   mod 1

give dq dp = dφ dI in oriented coordinates (q,p), ordered (φ,I), and the flow step adds ω(I) = h/T(r) to φ. In particular

    |ω′(I)| = h T′(r)/(2r T(r)³) ≥ c h.                              (11)

The growth of T close to the saddle is important both for this estimate and for the regularity of the orbit laws.

## 5. Passing to the exact invariant circles

We detail the size bookkeeping because a qualitative fixed-annulus KAM theorem alone would give no exponential rate here. Restrict to d ≤ r ≤ Rₕ−d, with d from (7). In this section a polynomial bound means C d⁻ᴺ for a fixed finite N independent of h, d. Constants in such bounds can be chosen before making β small, since h⁻¹ ≤ d⁻¹ for sufficiently small h. We first work on the slightly larger real annulus with cutoff d/2.

The chart Y expressed in (φ,I), written Ψ, its local inverse, T and ω have analytic extensions to neighborhoods of widths at least c dᴺ, with polynomial bounds, including any fixed number of derivatives needed below. Here are the details.

* The regular and square-root inverses in §4 extend about each real u used here on disks of radius c d. Substitution of the sine and cosine is valid in widths c′d after reducing the constant. The real bounds on Qₕ and its analytic factors then give polynomial bounds by Cauchy estimates. The primitives in (9) and §4 extend by integration on a bounded real interval followed by a short complex segment, working on one lifted period. Since T ≥ c, shrinking by a power of d allows division by T.
* The real derivatives dI/dr = 2rT and ∂θφ = ρ/T are bounded below by powers of d times constants. The chart in (φ,I) has determinant one. For any of these inversions, if the inverse differential and second derivatives are bounded by M ≥ 1, the contraction mapping for the linearized inverse works on input balls of radius c/M² and image balls of radius c/M³, also reducing the first radius to stay in the analytic domain and the second proportionately. Thus only powers of d are lost. Real inverse branches for the monotone variables agree and glue by uniqueness, with lifts translated by one across the seam.
* To conjugate F, use the local inverse of Ψ at the **predicted** image (φ+ω(I), I). For complex arguments in a smaller power-width strip, the analytic flow identity continues from the real annulus. By (6) the discrepancy is exponentially smaller than the inverse radius for small β. The inverse close to the predicted image is unique by contraction and depends analytically on the arguments. This avoids any global separation assumption about distinct complex branches.

The conjugated map therefore has a lift

    (φ,I) ↦ (φ+ω(I), I) + E(φ,I),    ‖E‖ ≤ C d⁻ᴺ exp(−a/h)            (12)

on a power-width neighborhood of the restricted annulus, with the same type of bound for a fixed number of derivatives. It preserves area and the integral of I dφ on each essential graph in this domain. Indeed the latter integral, with a fixed choice of sign, is the signed area inside its image in the plane by the definition of I and area preservation of Ψ. More explicitly, for a graph I = j(φ), integrate from any inner reference circle below the graph, adding the reference area I_ref. The result is ∫ j(φ) dφ. The plane map is orientation and area preserving. If the image of the graph is no longer a graph, its area integral still follows from the primitive argument below. Equivalently the planar area primitive and the cylinder primitive differ after pullback, up to sign, by a closed form whose integral is unchanged on homologous curves. For the iteration it suffices to use this identity on graphs near horizontal circles.

Keep exactly the action labels in this interval with

    dist(k ω(I), integers) ≥ d / |k|²     for all nonzero integers k.

Their complement within the interval has length O(d/h) by (11). Indeed ω lies in [0,1], and at level k ≥ 1 the excluded frequency intervals have total length ≤ 2(k+1)d/k³. Write Dₕ for the corresponding compact set of r labels. Its omitted action length in the whole lobe is O(d/h + d(1+|log d|)) by (10).

Use the invariant-circle lemma of §9 on (12), with the lower twist bound (11), Diophantine constant d and the polynomial bounds just verified. It gives, for the kept labels, the simultaneous parametrization in cylinder coordinates

    K(φ,I) = (φ,I) + ψ(φ,I),     F_cyl K(φ,I) = K(φ+ω(I), I).

The sup and joint Lipschitz norms of ψ are bounded by C d⁻ᴺ exp(−a/h) for some fixed N. The same estimate with a possibly larger N holds for the difference

    Ψ(K(φ,I(r))) − Ψ(φ,I(r))

in sup and joint Lipschitz norms in (φ,r), by the derivative bounds on the full annulus. All required smallness inequalities, including those in §9, are a finite list of inequalities C d⁻ᴺ exp(−a/h) ≤ c′ dᴹ. First fix the exponents, then take β small enough that all hold with exponentially small slack. We can and do require the last two norms to be ≤ d².

Let G be the image of these circles in the original coordinates. They are conjugate to irrational rotations, so every point of each circle has the law given by uniform φ on its parametrization. They lie in B. In scaled area their distribution of labels r is **between** the two measures

    (1 ± C d²) 1_{Dₕ}(r) 2r T(r) dr.                               (13)

In fact K is bi-Lipschitz with factors 1 ± O(d²) on the product of the angle with the kept actions, by subtracting the identity on lifts. Area distortion is bounded by the squares of these factors, also on arbitrary measurable subsets, by the Lipschitz bound for two-dimensional Hausdorff measure. Ψ preserves area. This proves (13) without differentiating across missing labels. In particular the scaled area of G is at least |Ω| − C exp(−c/h). Combined with (7) and (8) this proves (1) and (2).

## 6. A uniform length bound for the laws

For now divide original coordinates by h², so that the cost is measured after Zₕ. Write λₕ(r) for the law on the exact circle for r in Dₕ. Write Y(φ,r) = Ψ(φ,I(r)) for the integrable parametrization. The next estimate has a constant uniform even as the cutoff disappears:

    ∫[0,Rₕ] ∫[0,1] |∂r Y(φ,r)| dφ dr ≤ C.                            (14)

The estimate must use the normalization of time near the saddle. A pointwise bound by a large inverse power of d would lose the conclusion.

On each half of the orbit let θ run from −π/2 to π/2, reversing direction on the lower branch. Evenness in w gives equal times for the two branches. Use the conditional uniform label z ∈ [0,1] with

    z = J(θ,r) = (2/T(r)) ∫[−π/2,θ] ρ(α,r) dα.

The same q is used on both halves, with opposite p. At fixed θ, |∂r Yₕ(θ,r)| ≤ C/√δ near the saddle, and |∂θ Yₕ| ≤ C because the cosine cancels the singular derivative of Qₕ. Away from the saddle these bounds are uniform, including at r = 0. When holding z fixed, the extra term from varying θ has integrated norm bounded by C∫ |∂r J| dθ, by changing variables dz = (∂θ J)dθ. For t = π/2−θ > 0 estimates (10) imply

    |∂r J| ≤ C / (Λ(√δ+t)²) + C(1+|log t|)/(δ Λ²).

Indeed the integral of |∂rρ| up to θ is ≤ C/(√δ+t)² and that of ρ is ≤ C(1+|log t|). The integral over θ is at most C/(Λ√δ) + C/(δΛ²), integrable in r. This proves (14).

The derivatives of Zₕ are uniformly bounded on this box. Coupling equal angles on exact circles, using (14) and the Lipschitz error from §5 **on differences**, gives for r < r′ in Dₕ

    W₁(λₕ(r),λₕ(r′)) ≤ ∫[r,r′] b(v) dv,     ∫[0,Rₕ] b ≤ C

with b = C(1 + ∫ |∂r Y| dφ). Divide the range of the primitive of b into n equal intervals. In each occupied interval choose an actual law. This gives the claimed uniform cover after multiplying distances by h². It works also on any subset of kept labels by choosing representatives there. The full B has diameter O(h²) by §2, so (2) gives the upper bounds in (3).

For the comparison on an arbitrary S, set A = S ∖ G. On any positive-area subset of S the empirical laws are supported on its own closure almost everywhere if the subset is invariant modulo null sets. Any code on S restricts to A with the area normalization factor |S|/|A|. To meet the center constraint, in each non-null nearest-center cell on A replace its center by an actual law there within an arbitrarily small additive amount of the cell's mean distance to that center or better. The triangle inequality costs at most a factor two plus a vanishing additive error. Conversely one may pool a code on A with the cover just proved on S ∩ G, using typical laws from this intersection. Thus polynomial bounds pass in both directions when |A| > 0, and when |A| = 0 the cover suffices. The change of tolerance by a fixed positive factor preserves polynomial boundedness of the required count. This proves the fixed-map reduction.

## 7. Interior metric speed in the original geometry

Use a subscript 0 for the oscillator at h = 0, so R₀ = √(4/3). On the upper half-orbit define the quantile

    q₀(z,r) = Q₀(r sin θ),    J₀(θ,r) = z.

The h = 0 formulas in this section are only for evaluating a constant. Here z is uniform on [0,1]. In the scaled original plane Z₀(q,p) = (q,q). The limit law λ₀(r) is thus the distribution of (q₀,q₀). Put

    v(r) = √2 ∫[0,1] |∂r q₀(z,r)| dz,      w₀(r) = 2r T₀(r) / (24√2/5),
    L = (1/4) ( ∫[0,R₀] √(v(r) w₀(r)) dr )².                         (15)

Here T₀(r) denotes the period in (9) at h = 0. The speed v is positive and continuous in the open interval. For positivity, q₀(1,r) = Q₀(r) has strictly positive derivative, and the derivative is continuous up to z = 1 on every interior compact range of r. Finiteness of L follows by (14) and Cauchy–Schwarz. The curve λ₀ is injective by its rightmost support point.

We record two local estimates with respect to r. On a fixed compact interval J⋆ inside (0,R₀), the exact laws converge uniformly on the kept labels to λ₀. The normalized label density on G, or its contribution with B normalization, is (1+o(1)) w₀ on those labels in the measure comparison sense of (13). The length of J⋆ ∖ Dₕ tends to zero. These facts follow from (6), the regular inverses in §4, and (13). On this compact interval all integrable parametrizations converge in C¹, and the difference for the exact parametrizations tends to zero in Lipschitz norm by §5. In particular

    W₁(λₕ(r),λₕ(r′)) ≤ (sup_[r,r′] v + o(1)) |r−r′|                  (16)

by coupling equal angles and integrating the speed of the limiting parametrization. The o(1) is uniform on J⋆. Only the ordinary Euclidean metric after scalar division by h² is being used.

For each interior r₀ and any η > 0, on a sufficiently small fixed neighborhood of r₀ and for h sufficiently small,

    W₁(λₕ(r),λₕ(r′)) ≥ (v(r₀) − η) |r−r′|.                           (17)

Indeed take a smooth test function of (X+Y)/√2 with derivative bounded by one, where X,Y are the scaled original coordinates. At r₀ its limiting mean has derivative

    √2 ∫[0,1] test′(√2 q₀(z,r₀)) ∂r q₀(z,r₀) dz.

This can be made as close to v(r₀) as desired. The quantile is strictly increasing in z, so a continuous approximation to the sign of ∂r q₀, for instance a/(|a|+τ) with a that derivative, can be regarded as a continuous function of the projected coordinate and then smoothed. Extend constantly first and mollify to preserve the bound. By continuity the lower slope persists locally. The means for the exact circles differ from the limiting means by functions tending to zero in Lipschitz norm on the kept labels. This follows by the mean value formula for the smooth test applied to uniformly Lipschitz parametrizations whose differences tend to zero in sup and Lipschitz norms. The test is 1-Lipschitz in the plane, proving (17).

On one such fixed interval with positive lower slope a and lower density b, the kept length m is bounded below. For any center, the labels there within distance t of it have length ≤ 2t/a by (17) and the triangle inequality. Integrating the uncovered length (m−2nt/a)₊ over t gives cost ≥ b a m²/(4n). This applies with either normalization and arbitrary probability centers. Restoring the h² factor proves the lower bounds in (3).

## 8. Sharp coefficient with no relation between h and n on G

All errors in this section are divided by h². We show that along every sequence h → 0, n → ∞ the lower limit of n times the error is at least L and the upper limit on G is at most L.

For the lower bound, select finitely many pairwise separated closed intervals Jᵢ inside a compact interior range, small enough for lower slopes aᵢ from (17) and lower densities bᵢ approximating the minima of w₀ from below. The limit images of these intervals are compact and pairwise disjoint by injectivity. Hence for small h they admit disjoint neighborhoods of a common fixed radius τ > 0 also around the kept images. Count centers within τ of each kept image, obtaining nᵢ with sum at most n. With mᵢ = length(Jᵢ ∩ Dₕ), use the preceding uncovered-length bound up to τ. It gives the lower bound

    ∑ᵢ bᵢ aᵢ mᵢ² / (4 (nᵢ + M)),

where a fixed positive integer M satisfies aᵢ |Jᵢ|/(2M) ≤ τ for every i. Indeed increasing nᵢ to nᵢ+M can only reduce the bound on the uncovered length, and the resulting triangle ends by τ. By Cauchy–Schwarz this sum is at least

    (∑ᵢ √(aᵢ bᵢ) mᵢ)² / (4 (n + M · number of intervals)).

Take the limit first for fixed intervals, then approximate the integral in (15) by refining on compact ranges, leaving arbitrarily short gaps and exhausting the interior. Local bounds can be chosen uniformly on a finite cover with arbitrarily small losses by continuity and compactness. This proves the lower assertion, also on B.

For the upper bound, first reserve a fraction α of the n centers, 0 < α < 1, for the two tails outside a fixed compact interior interval. By §6 their contribution times n is bounded by C times their probability divided by α in the limit. That probability can be made arbitrarily small as the compact interval expands, by (13) and convergence of interior masses to w₀ dr, whose total mass is one.

Partition the compact interval into finitely many intervals Jᵢ, and choose upper bounds Aᵢ, Bᵢ arbitrarily slightly above the suprema of v, w₀ there. Assign nᵢ centers in proportions |Jᵢ|√(Aᵢ Bᵢ) from the remaining budget, rounding with bounded losses. Divide Jᵢ into nᵢ equal parts of length Δᵢ and use one kept label nearest the midpoint in each occupied part. Endpoints may be included in both adjacent parts as they have zero weight. If the midpoint is missing, its distance to the nearest kept label in that part is at most the missing length there. By (16) the cost on this interval is at most

    Aᵢ Bᵢ ( |Jᵢ|²/(4 nᵢ) + Δᵢ length(Jᵢ ∖ Dₕ) ).

The first term uses the integral of distance to a midpoint over a full part. After multiplying by n the second term tends to zero even if the mesh is much finer than individual gaps. Thus the upper limit for the interior is at most (∑ᵢ |Jᵢ|√(Aᵢ Bᵢ))²/(4(1−α)). Refine, expand the interval and finally let α decrease to zero. This proves (4) for G. The same code on B adds at most C exp(−c/h) in scaled mean error by (2) and the diameter bound. This proves the second part of (4).

## 9. Quantitative invariant-circle lemma used in §5

We include a proof to specify precisely the dependence on shrinking domains. The argument uses the moving symplectic frame of the parameterization method. Let D be a compact set of real action labels in a bounded interval. Use an analytic cylinder lift

    M(x,y) = (x+ω(y), y) + E(x,y)

on a complex neighborhood of the full real cylinder strip over the interval, of width σ ≤ 1 in both variables. All periodic quantities have period one in x. Assume M preserves area and preserves ∮ y dx for all real degree-one graphs in this domain, as holds for an exact symplectic lift throughout the strip. Suppose |ω′| ≥ t > 0 for the labels and dist(kω(y), integers) ≥ γ/|k|² on D, k ≠ 0. Let B⋆ ≥ 2 bound σ⁻¹, t⁻¹, γ⁻¹, and the sup norms of ω and its first three derivatives and of the first three derivatives of M there. Bounds on derivatives can always be taken on a smaller domain at polynomial cost.

**Lemma.** For absolute constants C,N, if ε = ‖E‖ ≤ 1/(C (B⋆)ᴺ), there are embeddings K(x,y) = (x,y) + ψ(x,y) on the circle times D satisfying

    M(K(x,y)) = K(x+ω(y), y).

The sup norm and joint Lipschitz constant of ψ are at most C (B⋆)ᴺ ε. The embeddings are analytic in x on a strip of positive width. No smooth interpolation through the gaps of D is needed.

**Norms and divisors.** Use the sum of the sup norm on an x strip and the supremum of the Lipschitz quotients in real y ∈ D on that strip. For lifts use periodic displacements. These norms satisfy the product inequality. Write P for a bound C (B⋆/δ⋆)ᴺ, where δ⋆ is a strip loss in (0,1), and allow C,N to increase a fixed finite number of times **within one step**. Cauchy differentiation costs 1/δ⋆ also for differences. Substitution of x+ω(y), indicated by a subscript +, costs at most 1+B⋆/δ⋆ after this loss, by integrating the x derivative along a real segment. A zero-mean equation

    v₊ − v = u,      ∫ v dx = 0

costs at most P in these norms. Indeed the inverse divisor for mode k has modulus ≤ C |k|²/γ, and its difference quotient in y is ≤ C B⋆ |k|⁵/γ² by subtracting the two fractions. Fourier coefficients for both the input and its difference quotients have exponential strip decay. On losing δ⋆ the resulting sums are bounded by C (B⋆)³ (δ⋆)⁻⁶. The means throughout are over real x at fixed y.

**One step.** Start at K = (x,y). For a current K write e⋆ = M(K)−K₊ and let ε⋆ be its norm. Maintain K−(x,y) and its first x derivative small in the above norms, bounded by a sufficiently small inverse power of B⋆. Put u = ∂x K₁ and use the determinant-one frame

    A = [ ∂x K, (0,1/u)ᵀ ],    R = A₊⁻¹ DM(K) A,    T = R₁₂.

The average of T has modulus ≥ t/2. In fact T = ∂y M₁(K)/(u₊ u), which is uniformly close to ω′(y) by the maintained smallness and the Cauchy bound on E. All frame, torsion and inverse-average norms are bounded by P after a strip loss, by products and differences of reciprocals. Differentiating e⋆ gives first column (1,0)ᵀ + A₊⁻¹ ∂x e⋆ for R. Since det R = 1, its difference from the triangular matrix with diagonal 1 and upper entry T has norm ≤ P ε⋆ whenever P ε⋆ is sufficiently small. This follows by solving for R₂₂ using R₁₁ near one.

Write η = A₊⁻¹ e⋆. Its second component has quadratically small mean. Indeed the exact integral identity applied to K and M(K) = K₊ + e⋆, with one integration by parts, gives

    ∫ η₂ dx = ∫ (∂x K₁₊ e⋆₂ − ∂x K₂₊ e⋆₁) dx = −∫ e⋆₂ ∂x e⋆₁ dx.

The right side has norm ≤ P (ε⋆)², including parameter differences. K is a graph for real x since u is positive. Solve successively

    ξ₂₊ − ξ₂ = η₂ − mean η₂,
    ξ₁₊ − ξ₁ = η₁ + T ξ₂.

Choose the constant in ξ₂ so the second right side has mean zero, dividing by mean T, then take ξ₁ of mean zero. The correction Δ = A ξ and its first x derivative have norm ≤ P ε⋆. For K + Δ the new error has norm ≤ P (ε⋆)². Indeed the triangular linear part leaves just A₊ times (0,mean η₂), the omitted matrix times ξ is quadratic, and Taylor's remainder is bounded using the second and third derivatives of M. For the Lipschitz bound on the latter, use the integral remainder with two factors Δ. Differences of its second-derivative coefficient are bounded using the third derivative along joining segments in the full complex strip. All evaluations have a margin to the boundary by the smallness maintained on K. The finite sequence of losses here can be divided into equal sublosses of δ⋆, changing only absolute constants.

**Convergence.** Begin at width σ/2 and lose δ⋆ⱼ = σ 2^(−j−3) at step j starting at zero. The initial error norm is ≤ C B⋆ ε by Cauchy in the action variable on the full interval. The preceding estimates, including smallness tests at each step, can all use one majorant Pⱼ = A₀ 2^(Nj), A₀ = C (B⋆)ᴺ. In particular ε⋆ⱼ₊₁ ≤ Pⱼ (ε⋆ⱼ)². Then aⱼ = 2ᴺ Pⱼ ε⋆ⱼ satisfies aⱼ₊₁ ≤ aⱼ². By choosing ε below a sufficiently small inverse power of B⋆, the sum of the correction bounds Pⱼ ε⋆ⱼ is at most 2 P₀ ε⋆₀ and is as small an inverse power as required for the maintained conditions, including the width margin. This closes the induction. The limit on width σ/4 proves the lemma, using the x derivative for joint Lipschitz control. This proof uses no uniform lower bound independent of h on the unscaled twist or the strip width.

## 10. Fixed-map coefficient and prior work

**Corollary for arbitrary subsets of the good region.** At any one sufficiently small fixed h, let S be a positive-area invariant measurable subset of G. Let ν be the law of its limiting probabilities in the compact metric space X of probabilities on the closure of S with W₁ in original units. Then ν has a density f with respect to one-dimensional Hausdorff measure on a compact rectifiable subset C of X, and

    lim [n → ∞] n Dₙ(S) = (1/4) ( ∫_C √f dℋ¹ )² ∈ (0,∞).             (18)

For proof, keep the support of the distribution of action labels of S. It is compact, and the distribution is absolutely continuous by (13) and restriction. The map from labels to the actual circle laws in original units is Lipschitz for fixed h because both annular endpoints were cut off. On the support these laws belong to X by continuity and the almost sure support property. The inverse on the image is Lipschitz too. Indeed the cylinder parametrization K is bi-Lipschitz, and the coordinate map from its compact image to the original plane is a smooth embedding on a neighborhood with nonsingular derivative. Its inverse is Lipschitz on this compact image by local inverse bounds and compactness away from the diagonal. Consequently the distance between any two points on different labeled circles bounds the action difference from below up to a fixed positive factor. This passes to every transport coupling. The image C therefore has finite length and ν is absolutely continuous there. If an interval parametrization is desired, interpolate across the gaps by convex mixtures of the endpoint probabilities in X. These have constant W₁ speed by the dual formula for W₁.

Every submeasure of ν of mass m has n-center integrated error at most C₁ h² m/n by §6. Thus the quantizability condition in [Aydin, Definition 1.2 and Theorem 1.8](https://arxiv.org/pdf/2503.18779) holds for p = 1 and dimension one, giving (18). The unit-interval constant 1/4 follows from equal intervals with midpoint centers and the uncovered-length lower bound. Positivity and finiteness follow from total mass one and finite length. This last application of the metric Zador theorem is separate from the uniform two-parameter analysis of §§7–8.

**Context and attribution.**

* [Physics Commons PC-8374](https://openrsi.foundation/openrsi-physics/commons/p/PC-008374/) specifies bounded invariant area and representatives on its closure. [Berger, §3.5](https://arxiv.org/html/2609.28264v1) asks the conservative Hénon question. The restriction and pooling inequalities for a common center space are already in that survey, §§4.2–4.3. Section 6 here accounts also for the changes in the allowed supports. The degree-six wandering-domain construction of [Berger and Biebler, Theorems 1.44, 1.46 and Corollary 1.49](https://arxiv.org/pdf/2001.08649) uses dissipation and divergent empirical measures.
* [Meiss, Average exit time for volume-preserving maps](https://amath.colorado.edu/faculty/jdm/papers/AverageExitTimes.pdf) studies the bounded area of the quadratic map via entry and exit dynamics. Our area estimate comes from bracketing all bounded orbits by an interpolated lobe and actual invariant circles. We make no priority claim for the cubic oscillator or its leading separatrix area.
* For exponentially accurate interpolation compare [Gelfreich and Vieiro, §5](https://arxiv.org/html/2411.02190v1). For the symplectic frame and triangular reduction compare [Figueras, Haro and Luque, §2](https://arxiv.org/pdf/1601.00084). These are classical methods. Sections 2 and 9 provide the versions and parameter bounds used here.
* [Berger and Bochi, Proposition 4.1 and Corollaries 5.5 and 5.7](https://arxiv.org/pdf/1901.03300) treat integrable twists, continuity of the ergodic decomposition under perturbation and KAM lower bounds. [Berger and Turaev](https://arxiv.org/html/2507.11375v1) discuss polynomial complexity on integrable regions and maximal emergence in generic smooth symplectic families. The inverse-linear KAM scale alone is prior work. Aydin's theorem gives the general fixed-measure coefficient under its hypotheses. The contribution here is exponential localization on the **full** bounded set, uniform control through the singular ends and the joint sharp coefficient with a collapsing Euclidean chart and gaps on arbitrarily fine scales.
* For comparison, the fixed proofs for [PC-8373](https://github.com/gitchw/physics-commons-contributions/tree/fcd10aaf6f7d30793310cce6f777eaf2ab15f712/pc8373), [PC-8375](https://github.com/DTitovAI/physics-commons-research/tree/ea6a2f5738fb67bfe4ee3660e4dc90b0998bd640/pc-8375-horseshoe-emergence) and [PC-8371](https://github.com/bochencs/pc8371-kolmogorov-typicality-maximal-emergence-volume-preserving/tree/0b43876d61d626f7b1aef097621184cf4ac4e2f6) deal respectively with action-minimizing standard-map orbits, a constructed C¹ horseshoe and higher-dimensional smooth families. No conclusion here uses their results. The cylinder here is a chart on a Hamiltonian annulus. There is no minimizing hypothesis or selection of a periodic code via rational slopes.
