# A restriction on gravity-scale formation of a graph crest

## 1. Statement in the original problem

Take the two-dimensional incompressible, inviscid, irrotational infinite-depth Euler problem with constant downward gravity of magnitude g > 0, no surface tension, a material free surface and constant vacuum pressure. Normalize density to one and subtract the vacuum pressure. Start with a smooth height graph and smooth compatible velocity. Suppose there is a **first** singular time T < ∞, with a singularity at a crest, with a graph throughout the smooth evolution and no self-contact at T.

The following is a necessary condition for one mode of approach to such a first singularity. Choose the prospective singular point p and a constant frame velocity v. Put

    τ = T − t,    s = −log τ,    X = (physical position − p + τv)/τ²,
    U = (physical velocity − v)/τ,    P = physical pressure/τ².

Write X = (x,y) and the rescaled surface as y = h(x,s). Suppose the rescaled fields converge locally to a time-independent classical profile on a whole subgraph Ω = {y < h(x)}, with h smooth. More precisely, it suffices that translates in s along some sequence tending to infinity converge on compact space-time sets to this stationary limit, with the graphs in C² and the fields in C¹ up to the graph in flattened coordinates. There must be no other boundary in the limit. Thus this also tests local asymptotic similarity. No global self-similarity, finite energy of the profile or uniform convergence at spatial infinity of the original solution is required.

Let L be a downward pointing crest graph made of two rays,

    L(x) = m₋ x for x ≤ 0,    L(x) = m₊ x for x ≥ 0,    m₋ > 0 > m₊.

Write α ∈ (0,π) for the opening on the fluid side, ν = π/α, λ = min(ν,3/2). Assume only these additional bounds on the *limit* at large distances, with r = |X|,

    |U(X)| = O(r^(1/2)) throughout the closed fluid,
    h(x) − L(x) = o(|x|^(λ−1)) on the two ends.                     (1)

Bounded height error always suffices. At 120° the condition is strictly sub-square-root error. The assumption on height does real work. A general leading normal velocity can induce a square-root displacement.

**Theorem.** Under these hypotheses all of the following are necessary.

1. The opening α is 2π/3. The leading complex potential is a nonzero homogeneous Stokes corner mode, tangent on both rays. Its coefficient and the orientation determine a translation a of the comparison vertex, given in section 4.
2. The graph cannot be mirror symmetric about any vertical line, even with no velocity symmetry imposed. It cannot be globally concave.
3. Set Hₐ(x) = a₂ + L(x − a₁) and D = h − Hₐ. Then D = O(|x|^(−9/4)) at infinity, and the following absolutely convergent integrals over the full line vanish.

       ∫ D dx = 0,       ∫ x D dx = 0,       ∫ (h² − Hₐ²) dx = 0.    (2)

   In particular the profile must cross its translated comparison graph at least twice in the sense of changes of sign. A smooth rounding lying entirely on either side is impossible.

If the profile has a nondegenerate maximum at x₀, the curvature magnitude at the corresponding physical maximum is (|h''(x₀)| + o(1))/τ² along the converging times. This follows from graph convergence and the inverse-length scaling of curvature. The theorem restricts such an approach. It does not assert that the limit exists or that an asymmetric profile satisfying these tests is realizable. Other rates, larger tail displacements, nonstationary rescalings and losses of regularity without a wedge are left open.

## 2. Equations and complex conventions

Use G = (0,g), W = 2X + U. In the rescaled equations the momentum left side is U_s − U + (W·∇)U and the graph equation is h_s = W₂ − W₁ h_x. Passing to the stated limit gives

    div U = curl U = 0,    (W·∇)U − U = −∇P − G                in Ω,
    P = 0,                 W₂ = W₁ h'                          on ∂Ω. (3)

This uses constant pressure at zero surface tension. Since Ω is simply connected, take U = ∇φ and write Φ = φ + iψ holomorphic, z = x + iy, Φ' = U₁ − iU₂. Real vectors used as complex numbers have **positive** imaginary second component. Choose the real additive constant so that

    P = 3φ − 2X·U − |U|²/2 − G·X.                                 (4)

Indeed ∇(2X·U) = 2U + 2(X·∇)U. For b(x) = φ(x,h(x)), the two boundary identities are

    2x b' − 3b = −|U|²/2 − G·X − 2(h−xh') U₂,
    dψ(x,h(x))/dx = −U₂ + h'U₁ = 2(h−xh').                        (5)

All tail estimates below are uniform on the two ends. On them r is comparable with |x|. Kinematics gives h' = (2h+U₂)/(2x+U₁) = m± + O(|x|^(−1/2)), so h − xh' = O(|x|^(1/2)). In particular the whole graph is Lipschitz. Integrating the velocity bound along a vertical and horizontal path inside the subgraph gives Φ = O(r^(3/2)). One may join points at radius r to the central vertical line at depth C r, with C larger than the slope bound plus a constant, and then follow the central vertical line to a fixed interior base point.

## 3. Determining the leading term without assuming a velocity expansion

The first right side in (5) is O(|x|). Integrate the derivative of b/|x|^(3/2) on each end to obtain b = b± |x|^(3/2) + O(|x|), with real constants b±. Integrating the second equation gives a constant plus 4∫(h−L) dx − 2x(h−L) on each end. Hence ψ = o(|x|^λ).

Let ζ be z rotated so that the interior bisector of the downward fluid sector is the positive real axis. At large radius the whole fluid lies in a fixed sector |arg ζ| ≤ θ₀ < π/2. Powers below use this branch. For large circles the fluid arc is connected, with endpoints tending in angle to ±α/2, since x + h h' has the sign of x on the tails. The quotient Q = Φ/ζ^(3/2) is bounded and has limits c₋ and c₊ on the two sides, by the preceding estimates.

These limits agree. Integrate Q dz/z around the portion of Ω between a fixed large circle and radius R. The arcs contribute O(1). Each side contributes its limiting constant times ±log R plus o(log R), since ∫ |dz/z| = O(log R) there and the argument stays bounded. Cauchy's theorem proves equality. Denote the common value by c. For c ≠ 0 both c exp(±3iα/4) are real, forcing α = 2π/3. Put

    Φ₀ = c ζ^(3/2),    φ₀ = Re Φ₀,    U₀ = ∇φ₀,    K = 9|c|²/8.

For c = 0 these are all zero. In either case U₀ is tangent to both rays, with |U₀|²/2 = K r. On the actual boundary Φ − Φ₀ = o(r^λ). Indeed, moving the leading monomial from the ray costs O(r^(1/2)|h−L|), and the real trace error O(r) is o(r^λ).

The same complex estimate holds uniformly in the fluid at infinity. Here is a maximum principle detail that avoids a growth assumption on derivatives. For F = (Φ−Φ₀)/ζ^λ and any ε > 0 choose the inner radius large enough that |F| ≤ ε on both tails. For δ > 0 compare |F exp(−δ ζ)| with ε + C Re(1/ζ). The latter dominates on the inner circle for some C independent of δ and on all sufficiently large outer arcs for each δ, by polynomial growth. Subharmonic comparison, then δ ↓ 0, gives limsup |F| ≤ ε. This proves

    Φ − Φ₀ = o(r^λ).                                                (6)

## 4. The comparison frame and a harmonic estimate

Write e₋, e₊ for unit vectors pointing outward along the two rays. Define G⋆ uniquely by G⋆·e₋ = G⋆·e₊ = −K, and set a = (G⋆ − G)/2. In coordinates Y = X − a, replace U by U(Y+a) + 2a and P by P(Y+a). Then W is unchanged and (3) holds with G⋆. The potential gains a linear term and a constant. Translating Φ₀ changes it by O(r^(1/2)) at infinity. Thus (1) and (6) persist for the translated unknowns, with the same leading monomial and with the real gauge fixed by (4) for G⋆. In sections 4–7 use x,y,X,h,U,Φ for the new coordinates and fields. Now d = h−L is the deviation in this frame. In the original frame D(x) = d(x−a₁).

The comparison solution in {y < L(x)} has velocity U₀ and pressure

    P₀ = −B₀,    B₀ = K r + G⋆·X.

It solves (3) away from the vertex by homogeneity and tangency. Near infinity we can evaluate its formula on both sides of either ray. On the actual surface |B₀| ≤ C |d|. For c = 0 the comparison acceleration G⋆ vanishes. This is a derived change of profile coordinates in a positive-gravity problem.

We need the following exterior estimate. If a real harmonic function f in the exterior part of Ω is continuous to the sides, is o(r^ν) uniformly and is O(r^q) on the sides with |q| < ν, then f = O(r^q) throughout that exterior part.

To prove it, note that the side angles differ from ±α/2 by O(r^(−1/2)). Thus A = ζ^ν + M ζ^(ν−1/2) has positive real part for all sufficiently large radii if M is a sufficiently large positive constant. Near the sector edges the first real part is bounded below by −C r^(ν−1/2) and cos((ν−1/2)α/2) > 0. Away from the edges the first term dominates. Also |A| is comparable with r^ν. The harmonic function Re ζ^q is bounded below by a positive multiple of r^q. Use it with a fixed large multiplier to bound ±f on the sides and the fixed inner circle. Truncate at |A| = N. On this last boundary

    Re [ (A/N)/(1+(A/N)²) ] = 1/(2 cos(arg A)) ≥ 1/2.

The expression is positive harmonic for Re A > 0 and |A| < N, and is O(1/N) at any fixed point. Add it to the comparison function multiplied by twice the supremum of |f| on |A| = N, which is o(N). Letting N increase proves the estimate. The little-oh condition at the critical exponent is essential to this argument.

## 5. From the surface to decay in the fluid

Let f = φ−φ₀ and V = ∇f = U−U₀ in the exterior. For side functions use the root mean square on R < |x| < 2R, and for bulk functions use the L² norm on Ω ∩ {R < r < 2R} divided by R. These norms are denoted by side and bulk RMS (root mean square) respectively. Fixed enlargements or fixed multiples of the annuli cost only constants. We initially have side RMS of V bounded by O(R^p) for p = 1/2. We prove one improvement step.

**Geometry.** On a tail of slope m, (3) gives

    (2x + U₁)d' − 2d = V₂ − m V₁ + ((U₀)₂ − m (U₀)₁)(x,h).

Here subscripts 1,2 indicate vector components. The last term is O(R^(−1/2)|d|) by tangency and homogeneity. More precisely it is a scalar multiple of d with that coefficient bound. After division, d' = (1/x + O(|x|^(−3/2))) d + O(|V|/|x|). After moving the multiple of d to the left, the integrating factor is comparable to 1/|x| because the correction O(|x|^(−3/2)) is integrable. The terminal value of the product is zero by (1). Summing the integrals of |V|/|x|² on dyadic intervals using Cauchy–Schwarz gives, for p < 1,

    sup |d| = O(R^p),        side RMS of d' = O(R^(p−1)).           (7)

**Real boundary trace.** With b now denoting f(x,h(x)), subtract the homogeneous potential from (4). This yields

    2x b' − 3b = −B₀ − (U+U₀)·V/2 − 2(h−xh') V₂.

Use (7), |U|+|U₀| = O(R^(1/2)) and the original pointwise bound on h−xh'. The right side has side RMS O(R^(p+1/2)). Since b/|x|^(3/2) tends to zero by (6), the same dyadic integration gives

    sup |b| = O(R^(p+1/2)),     side RMS of b' = O(R^(p−1/2)).      (8)

Choose q ≥ p+1/2 with |q| < ν. By (6) we have f = o(r^ν), so section 4 gives f = O(r^q) throughout the exterior.

**Bulk and boundary gradients.** We give details because a pointwise differentiated asymptotic expansion would require extra assumptions. In a fixed enlargement of the annulus extend b vertically by E(x,y) = b(x) with a smooth cutoff in |x|/R, equal to one wherever the enlarged annulus meets the graph and supported where |x| is comparable to R. This is possible by the asymptotic ray geometry. Equations (8) give

    ∫ |E|² ≤ C R^(2q+2),      ∫ |∇E|² ≤ C R^(2q)

there, as each vertical slice has length O(R). Test Δf = 0 with χ²(f−E), with a smooth annular cutoff χ equal to one on a smaller annulus and |∇χ| ≤ C/R. The test function vanishes on the graph. Cauchy–Schwarz with absorption bounds ∫ χ²|∇f|² by a constant times ∫ (χ²|∇E|² + |∇χ|² |f−E|²). Thus the bulk RMS of V is O(R^(q−1)).

To transfer this estimate to the sides, take the divergence-free vector field

    J = |∇f|² e_y − 2 f_y ∇f.

Here e_y is the upward unit vector. For upward outward unit normal n, unit tangent T and a nonnegative annular cutoff χ, use

    J·n = n_y (f_T² − f_n²) − 2 T_y f_T f_n.

Since n_y has a positive lower bound, the mixed term is absorbed at the cost of C f_T², because 2|T_y f_T f_n| ≤ n_y f_n²/2 + 2 f_T²/n_y. Integrating div(χJ) bounds ∫ χ f_n² on the graph by C times the tangential integral plus C/R times the enlarged bulk integral of |∇f|². Choose the cutoff to cover the desired side interval, using an enlarged bulk annulus in the previous estimate. By (8), f_T = b'/sqrt(1+h'²), so the side RMS of V is also O(R^(q−1)).

**Iteration.** For p = 1/2, 0, −1/2, −1, −3/2 take q = p+1/2, in order. Every |q| ≤ 1 < ν. This reaches p = −2. If c ≠ 0 then ν = 3/2, so one more step with q = −5/4 gives p = −9/4 without using an endpoint estimate. Reapply (7). In this case we have

    d = O(R^(−9/4)),    f = O(R^(−5/4)),
    bulk and side RMS of V = O(R^(−9/4)).                          (9)

**Elimination of c = 0.** In that case the p = −2 bound already gives finite ∫Ω |U|², and the last q = −1 step gives φ = O(R^(−1)). In the translated frame G⋆ = 0. Put k = |U|²/2. Dot (3) with U and use div W = 4 to get

    div(kW + PU) = 6k.

There is zero normal flux on the surface. Integrate with a smooth cutoff at R, one on the inner disk, zero past 2R and with derivative O(1/R). The kW error tends to zero by finite energy. Formula (4) gives |P| ≤ C(R^(−1) + R|U|) on the annulus, using |U| = O(R^(1/2)). The pressure error is bounded by C∫annulus |U|² + C R^(−2)∫annulus |U|, which also vanishes. Thus U = 0. Kinematics forces h = xh', incompatible with a smooth graph of two distinct asymptotic slopes. This proves c ≠ 0, hence the asserted opening and (9).

## 6. Area and the two first moments

Continue in the translated frame. Denote by [F] the zero extension from Ω minus the zero extension of the corresponding wedge field from {y < L(x)}. In particular [1] is a difference of indicators. All identities below are differences of local identities tested with cutoffs. No infinite total background mass or momentum is subtracted after integration.

The distributional equations in the plane are

    div [W] = 4[1],
    div [U ⊗ W + P I] = 5[U] − G⋆ [1],
    div [Xⱼ W] = 6 Xⱼ [1] + [Uⱼ],     j = 1,2.                       (10)

Divergence of a matrix is taken by rows. Tangency and zero pressure remove the boundary flux. An excised small circle at the comparison vertex makes a vanishing contribution, since U₀ = O(r^(1/2)) and P₀ = O(r).

Here are explicit estimates on R < r < 2R. The symmetric difference has area O(R^(−5/4)) by (9). There the fields U or U₀ are O(R^(1/2)), W is O(R), and pressure is at most O(R^(3/2)) by (4) and (9). On the overlap,

    ∫ |V| = O(R^(−1/4)),
    |P − P₀| ≤ C (R^(−5/4) + R |V|).

Consequently [1], X[1] and [U] are absolutely integrable by dyadic summation. Testing (10) with the same cutoff as above, the largest errors on the overlap are bounded by

    C ∫annulus∩overlap (|V| + R^(−9/4)) = O(R^(−1/4)).

Indeed [W] = V there, and the stress difference is bounded by C(R|V| + R^(−5/4)). On the symmetric difference the largest flux is O(R²) from Xⱼ W. Multiplication by the area and the cutoff derivative again gives O(R^(−1/4)). Passing to the limit successively gives

    ∫ [1] = 0,      ∫ [U] = 0,      ∫ X [1] = 0.

By vertical slicing these are the area and first moments in (2), with a factor 1/2 for the vertical moment. Translation back adds only a multiple of the zero area to either first moment.

A continuous nonzero D with zero integral has both signs. A single sign transition at x₀ would give (x−x₀)D a fixed sign and a nonzero integral, contradicting (2). And D cannot vanish identically by smoothness at the vertex. If h were concave, its slopes would lie between the two limiting slopes by secant comparison. Then d would be nonincreasing to the left of the vertex as x increases and nondecreasing to the right. Since d tends to zero on both tails, d ≤ 0 everywhere, which is impossible.

## 7. Excluding a symmetric shape even with asymmetric velocity

Suppose the graph has a vertical reflection axis. The slopes are opposite, so G⋆ is vertical. In the translated frame the axis must be x = 0 by d → 0 on both rays. Write φ = φₑ + φₒ for the even and odd parts under x ↦ −x, and Uₑ = ∇φₑ, Uₒ = ∇φₒ. Kinematics and its reflection imply

    Uₒ·n = 0,       (2X + Uₑ)·n = 0.

Taking the odd part of the pressure boundary equation (4) gives

    (2X + Uₑ)·Uₒ = 3φₒ.                                              (11)

The harmonic conjugate of φₒ is constant on the connected boundary by the first tangency. Normalize it to zero there and denote the resulting holomorphic potential by F. In this symmetric sector ζ = iz = −y + ix. The nonzero coefficient c is purely imaginary because c exp(±iπ/2) is real. Thus φ₀ is odd. The holomorphic odd projection (Φ(z) − conjugate(Φ(−conjugate z)))/2, with an imaginary constant adjustment, shows by (6) that

    F = c ζ^(3/2) + o(r^(3/2))

uniformly in the closed exterior. Reverse the sign of F and both odd quantities in (11) if needed so that c in this last formula is positive imaginary.

**Half-plane coordinate.** F maps Ω bijectively and conformally onto the open upper half-plane. Here are details. For a fixed nonreal value w, close the graph by a large fluid arc oriented counterclockwise around the fluid. The arc runs from the left end to the right end through the lower fluid. Its image divided by |c|R^(3/2) converges uniformly, after linear angular parametrization, to the upper semicircle from 1 to −1. The return along the graph lies on the real axis from a negative to a positive value. Its backtracking can be removed by straight-line homotopy within the real axis. The arc can be deformed to the semicircle, moving its endpoints on the real axis and adjusting that return segment, while staying away from the scaled w, since the arc stays close to the unit circle. Thus the winding number about w before scaling is one above the real axis and zero below. The argument principle applies by interior approximation of the piecewise smooth contour, since the boundary values avoid w. This holds for all sufficiently large R. Openness excludes real values inside. The multiplicities give bijectivity and a nonvanishing derivative inside.

On the graph Im F is zero and positive inside, so the boundary normal derivative is nonzero by the interior disk barrier (equivalently the Hopf lemma). For clarity, in an internally tangent disk of radius ρ compare Im F in its outer half-annulus with a small positive multiple of log(ρ/distance to its center). The inner circle has strictly positive minimum. The derivative conclusion follows by approaching the contact radially. Hence the real boundary map is strictly monotone, onto by its two limits. The inverse Z is C¹ up to each finite real boundary point by the inverse function theorem in a boundary chart, and Z(w) = O(1+|w|^(2/3)) by the uniform asymptotic formula.

**Reflection argument.** Identify vectors with complex numbers. For real w, the chain rule and (11) give

    F'(z) (2z + Uₑ(z)) = 3F(z),       z = Z(w).

Indeed the real part is (11) and the imaginary part vanishes since F is real along the graph and the vector is tangent. Therefore

    3w Z'(w) − 2 Z(w) = Uₑ(Z(w))                                  (12)

on the real line. The left side extends holomorphically above, while the right side extends holomorphically below as Uₑ(Z(conjugate w)), since the complex vector Uₑ is antiholomorphic. To control growth without a derivative estimate on Z, glue **primitives**. Above, use

    3w Z(w) − 5 ∫₀ʷ Z(ξ) dξ.

Below, take the primitive of the indicated extension with value zero at zero. Both are continuous to the line and agree there by (12). Integrals from zero are defined by boundary limits, or directly on radial segments. Morera's theorem gives an entire function, by splitting triangles along the real line. The upper primitive is O(1+|w|^(5/3)). The lower one is O(1+|w|^(4/3)) from (1). Cauchy's estimates make the entire function affine. Its derivative below shows that Uₑ is constant throughout Ω.

Now 2X + Uₑ is dilation about a fixed point and is tangent everywhere on the graph. With that point as origin the graph solves h = x h' on each side. Smoothness forces a single straight line, a contradiction.

This finishes the necessary-condition theorem. In particular, assuming a symmetric height without imposing a velocity parity would not by itself have allowed one to discard the odd potential. The argument uses that mode to obtain the rigidity in (12).
