# Radial velocity concentration at a possible first singular time

## 1. The test

Consider the equations and data of [PC-5899](https://openrsi.foundation/openrsi-physics/commons/p/PC-005899/) in a smooth bounded domain of revolution Ω meeting its axis. Take smooth compatible data through and slightly beyond a finite time T, including **prescribed velocity on the entire boundary**. The statement below includes zero wall velocity and allows flow through the wall subject to incompressibility. It assumes the local smooth axisymmetric solution exists on [0,T). It makes no size or decay assumption on the swirl, the axial velocity, the pressure or the wall stress. The proof uses the smooth-domain hypothesis, including at the poles. It covers balls and smoothly rounded cylinders. No extra assertion about regularity at a sharp circular edge is intended.

Normalize viscosity to one by replacing time t by νt, velocity by u/ν, pressure by p/ν² and force by f/ν², using fixed length units. Use these variables throughout. Write r for distance to the axis, z for axial position and D for the open meridian with r > 0. Extend scalar functions on D by zero in the meridian when taking distribution functions. Define

    Q(R,y) = (R,2R) × (y,y+R),     R > 0, y real
    m(g) = sup over R>0, y real, λ>0 of λ |Q(R,y) ∩ {|g| > λ}|₂^(1/2)
    mρ(g) = m(1_{r<ρ} g).

The subscript 2 on a set denotes planar area dr dz. In particular m is a supremum of weak L² quantities on squares, with no sum over radii. It is invariant under g(r,z) ↦ L g(Lr,Lz). No lower cutoff on r is imposed. A square reaching the wall arbitrarily close to an axis intersection is treated by the same rule as an interior square.

**Theorem.** There are numbers ε, γ > 0 depending only on the normalized domain with the following property. Choose any fixed ρ > 0 and any t₀ < T in the interval of existence. At each time put

    K(t) = inf { k ≥ 0 : mρ((|uʳ(t)| − k)₊) ≤ ε }.

If T is a first failure of smooth continuation, then

    liminf as M → ∞ of
       (1 / log M) ∫[t₀,T) min(K(t)², M²) dt   ≥ γ.                 (1)

Thus a smaller liminf gives smooth continuation. The thresholds here are existential. Only the radial component uʳ of the actual velocity is measured. In dimensional variables the spatial threshold is νε and the time integral uses normalized time and threshold speeds as above.

The distribution-function definition gives the same supremum on rational square parameters and positive rational levels, by continuity in the square and approximation of a level from above. For fixed time the test is nonincreasing in k and is continuous from the right by monotone convergence on every square and level. It vanishes for k ≥ ‖uʳ‖∞. This proves measurability of K and admissibility of the infimum.

**Consequences.**

- Uniform smallness of mρ(uʳ) on a terminal interval suffices. In particular |r uʳ| ≤ ε near the axis suffices, since the area of a square is R².
- One can instead allow |uʳ| ≤ g + h(t) there with mρ(g) ≤ ε, g ≥ 0 and h ≥ 0 in L² in time. Even a weak L² time tail with limsup as λ → ∞ of λ² |{t ∈ [t₀,T) : h(t) > λ}| < γ/2 suffices. Indeed K ≤ h and the truncated integral for h is the integral of 2λ |{h > λ}| from 0 to M.
- The logarithmically relaxed condition ∫ K²/log(e+K) dt < ∞ suffices without any smallness of the integral. Divide the truncated integrand in (1) by log M. It tends pointwise to zero and, for M ≥ 2, is bounded by a fixed multiple of K²/log(e+K) since x²/log(e+x) is increasing. Apply dominated convergence.
- For example, a radial Serrin bound in L^q in time and Lᵖ in three-dimensional space near the axis, p > 3 and 2/q + 3/p = 1, suffices. For finite p, Hölder on Q gives the weak L² bound C R^(1−3/p) B for uʳ restricted to r < ρ, with B its spatial Lᵖ norm. On large squares the tail above k has weak L² bound C R^(−1/2) B^(p/2) k^(1−p/2) by the Lᵖ bound and Chebyshev. Split at R = (ε/(C B))^(p/(p−3)) and take k = C(ε,p) B^(p/(p−3)), with the constant sufficiently large. The zero case is immediate. This k is in L². For p = ∞ use k = B.

The proof uses the radial stretching and quartic swirl estimates familiar from the whole-space radial criterion of Neustupa and Pokorný [1]. The Dirichlet Stokes projection, its wall contribution, and the scale and time tests are essential here. The result gives no a priori guarantee that (1) is impossible for all data.

## 2. Reduction and notation

Use a smooth solenoidal axisymmetric lift U of the prescribed boundary data. For clarity, one construction is to extend the tangential part smoothly into an inward normal collar. In collar coordinates, with volume Jacobian J, set the normal coordinate component by integrating ∂ₛ(J Uˢ) = −div_surface(J Uᵗᵃⁿ) from its prescribed value at the wall, using the surface measure at s = 0 and contravariant tangential components. Cut off in the interior. The resulting divergence is compactly supported with integral zero by the total flux condition. It has a smooth compactly supported divergence inverse. Indeed, cover its support by finitely many interior boxes, adding connecting boxes. Split by a partition of unity and move the means along a spanning tree using unit-integral bumps in overlaps, to obtain pieces of mean zero. On each box subtract a unit-integral bump in the first coordinate times the first-coordinate marginal. The difference has a compactly supported primitive in that coordinate. Solve for the remaining marginal inductively in the other coordinates. Subtract the inverse and average the field over rotations. All operations can use fixed charts and cutoffs in time. This works also with several boundary components.

Set v = u − U, so v is solenoidal with zero trace. Write

    v = b + s eθ,    b = a er + q ez,    w = ∂z a − ∂r q,
    ∂r a + a/r + ∂z q = 0.

The letters a, q, s are radial, axial and swirl components of the lifted difference. In particular a and s are O(r) at the axis on compact time intervals, and q is smooth and even there. Both b and s eθ are smooth Cartesian fields with zero trace. The difference equation is

    ∂t v + (v·∇)v − Δv + ∇p = F,
    F = f − ∂t U + ΔU − (U·∇)U − (U·∇)v − (v·∇)U.

The physical pressure can be normalized to be axisymmetric since its gradient is equivariant and Ω is rotation invariant. Unmarked norms and integrals are over Ω with dx = 2πr dr dz for axisymmetric integrands. Testing by v, the U-transport contributes zero by the trace. The other terms give by Gronwall

    sup ‖v‖₂² + ∫[t₀,T) ‖∇v‖₂² dt < ∞.                            (2)

Let P be the orthogonal projection onto solenoidal fields of zero normal trace and A = −PΔ the Dirichlet Stokes operator. Write

    Ab = −Δb + ∇π,      Δπ = 0,      B = ‖Ab‖₂,
    ‖b‖_{H²} + ‖∇π‖₂ ≤ CΩ B.                                        (3)

Here π is the Stokes pressure of b. Its gradient is axisymmetric and meridional by invariance and single-valuedness. For (3), apply the bounded-domain Stokes estimate [2, Thm 1.1] with both exponents two on [0,1] to velocity τb and pressure τπ, with b frozen in physical time and right side b + τAb. Use Poincaré and (Ab,b) = ‖∇b‖₂². The same estimate holds for v. We use ordinary Cartesian derivatives for vector Sobolev norms. Subscripts on constants, also written CΩ, C(η) or Cdata, indicate dependence, so in particular C(η) can grow as η decreases.

At each time we will use a cutoff k with

    m(g) ≤ 2ε,    g = (|a| − k)₊,      0 ≤ k ≤ ‖a‖∞.                 (4)

This global version costs only an integrable term in k². On r < ρ use K + ‖U‖∞. On r ≥ ρ write H = ‖1_{r≥ρ} a‖_{L⁴(dr dz)}. The weak L² size of (|a| − h)₊ there is at most H²/h, by its strong L² norm for h > 0. If H = 0 take zero outer cutoff. Take the sum of the inner cutoff and H²/ε, capped by ‖a‖∞. The two disjoint tails may combine to give √2 ε. This gives (4). By planar interpolation away from the axis,

    ∫[t₀,T) H⁴ dt < ∞,        k² ≤ 2K² + L(t),       L ∈ L¹.       (5)

For the first assertion, multiply a by a radial cutoff vanishing for r ≤ ρ/2, extend by zero across the wall and apply the two-dimensional L⁴ inequality with (2). The same argument applies to every fixed positive radius. Constants multiplying K² below can be chosen independent of ρ and of the lift. Constants in time-integrable errors can depend on the fixed data and ρ.

## 3. Three spatial estimates

Use disjoint squares Q at dyadic R and y an integer multiple of R to tile r > 0, ignoring edges. The following estimates apply at any fixed smooth time. Constants denoted by C do not depend on k.

### A quadratic form

For any smooth axisymmetric scalar h with finite right side,

    ∫ (g/r) h² dx ≤ C ε ∫ (|∇h|² + h²/r²) dx.                       (6)

To see this, extend h from Ω to three-dimensional space by an H¹ extension with bounded support that also controls the h/r term. For the functions used below it is simpler to use either zero extension for zero trace, or the following construction for w. Extend the Cartesian vector w eθ = curl b by an ordinary bounded H¹ extension on the smooth domain. Average equivariantly over rotations about the axis, then project onto its pure swirl part by taking the odd part under reflection in a meridian plane (reflect vectors as polar vectors). Both operations are bounded on H¹ and preserve the original pure swirl field. Its angular derivative contributes precisely the weighted square of the extended w divided by r². The lower order L² cost inside Ω is bounded by the weighted integral since Ω is bounded. This construction works for general h with the indicated finite energy by applying it to h eθ.

On each square the planar weak L² estimate implies ‖g‖_{4/3,Q} ≤ C ε R^(1/2) by integrating its distribution function. The planar H¹ to L⁸ embedding rescaled from a unit square gives

    ∫_Q g h² dr dz ≤ C ε R (‖∇h‖²_{2,Q} + R⁻² ‖h‖²_{2,Q}).

Sum using r comparable to R. The low part satisfies for any η > 0

    ∫ (k/r) h² dx ≤ η ‖h/r‖₂² + C(η) k² ‖h‖₂².                        (7)

### A product of radial velocity and its own derivatives

Let V = a er. We claim

    ‖ |a| |∇V| ‖₂ ≤ C ε B + 2k ‖∇b‖₂.                                (8)

This controls both |a| |∇a| and a²/r. Test −ΔV by g³ V/|V|, taken as zero where V vanishes. The test is zero on the wall. The differential of the test as a function of V has eigenvalues 3g² along V and g³/|V| transverse to V. Thus the angular derivative initially contributes g³|a|/r², which dominates g⁴/r² but need not dominate g² a²/r² when k > 0. Accordingly use

    Y² = ∫ (g² |∇a|² + g⁴/r²) dx ≤ ‖ΔV‖₂ ‖g‖₆³.

Here ‖ΔV‖₂ ≤ C B since V is the horizontal Cartesian projection of b. No second derivative across the cutoff level was used.

We give the interpolation step explicitly. On a planar unit square, with h = g² and A₁ = sup_{λ>0} λ |{h>λ}|₂,

    ‖h‖₂² ≤ C A₁^(1/2) ‖h‖₃^(3/2),
    ‖h‖₃³ ≤ C ‖h‖₂² (‖∇h‖₂ + ‖h‖₂).

The first follows by splitting the distribution integral at (‖h‖₃³/A₁)^(1/2), the second by planar interpolation between L² and L⁴ and the L⁴ inequality. Zero norms are trivial. Combining and scaling to side R yields

    ‖g‖_{6,Q}³ ≤ C ‖g‖_{2,weak,Q} (‖∇(g²)‖_{2,Q} + R⁻¹ ‖g²‖_{2,Q}).

Use the zero extension of g across the wall. Square, multiply by R and sum to obtain ‖g‖₆³ ≤ C ε Y in three dimensions. It follows that Y ≤ C ε B. To obtain exactly (8), bound the radial and axial derivatives by g |∇a| + k |∇a|. For the angular term use a² ≤ g² + 2k|a|. The triangle inequality gives (8).

### A harmonic estimate at the poles

Let d denote distance to the physical boundary. The distance to the edge of D in the plane is δ = min(d,r), by rotational invariance. If G belongs to H¹, is axisymmetric, has zero trace at the physical boundary and satisfies G/r ∈ L², then for axisymmetric harmonic H₀ in Ω,

    ∫ g |G| |H₀| dx
      ≤ C ε ‖H₀‖₂ (‖∇G‖₂ + ‖G/d‖₂ + ‖G/r‖₂).                      (9)

Use a planar Whitney decomposition of D into squares S of side ℓ with distance comparable to ℓ from the edge, and with dilations 2S inside D of bounded overlap. For instance take maximal dyadic squares with closed 8S inside D. Maximality gives the upper distance bound and comparable sizes when doubled squares meet. Put R equal to the central radius, so r is comparable to R on 2S and ℓ ≤ R/2. A bounded number of the test squares cover S. On S,

    ‖g‖_{4/3,S} ≤ C ε ℓ^(1/2),
    ‖G‖_{4,S} ≤ C ℓ^(1/2) (‖∇G‖_{2,S} + ℓ⁻¹ ‖G‖_{2,S}),
    sup_S |H₀| ≤ C ℓ⁻¹ ‖H₀‖_{2,2S}.

These norms are planar. For the last inequality apply the three-dimensional harmonic mean-value bound on a ball of radius ℓ/4 about a point of S. The angular arc length inside the ball at each meridional point is at most Cℓ. Thus its volume integral of |H₀|² is bounded by Cℓ times the planar integral over 2S. Multiply the three bounds and the volume weight C R, then sum by Cauchy–Schwarz and bounded overlap. This proves (9).

In order to use (9) with H₀ = ∂z π we need a wall correction to ∂r q. Near each point of the boundary on the axis, rotational symmetry forces the normal to be axial, so the boundary is locally z = Z(r) with Z smooth even and Z′ = O(r). The intersections are isolated and finite by compactness. Take a fixed small r₀ such that every boundary point at r ≤ 2r₀ is in these disjoint charts. Choose β(r,z) smooth in meridian coordinates, equal to Z′ on those graphs, with β = O(r), bounded derivatives, using cutoffs in disjoint neighborhoods. Choose χ radial, equal to 1 up to r₀, zero from 2r₀ on. Then

    G = χ (∂r q + β ∂z q)

has zero trace, by differentiation of q = 0 along each graph. Moreover

    ‖∇G‖₂ + ‖G/r‖₂ + ‖G/d‖₂ ≤ CΩ B.                                  (10)

Indeed ∂r q/r is a tangential Hessian entry of the axisymmetric scalar q, and the remaining axis term uses β/r bounded. Use (3) and the zero-trace Hardy inequality at the physical boundary for the last term. That inequality follows by applying the one-dimensional Hardy inequality in a normal collar with bounded Jacobian, and using the L² norm in the interior.

## 4. Testing meridional convection

Let N = (b·∇)b and P₀ = ‖∇b‖₂. We prove, for each fixed small η > 0,

    |(N,Ab)| ≤ (CΩ ε + η) B² + C(Ω,η) (k² + J(t)) P₀²,               (11)

where J is time integrable. First, −Δb = curl(w eθ). Integration by parts has zero wall term since N vanishes at the wall. The θ component of curl N is b·∇w − (a/r)w. The transport term integrates to zero, hence

    (N,−Δb) = −∫ (a/r) w² dx.

Use (6)–(7), ‖w‖₂ ≤ C P₀ and ‖∇w‖₂ + ‖w/r‖₂ ≤ C B from the Cartesian derivative of curl b.

For the Stokes pressure use the exact identity

    N + curl(aq eθ) = a (∂r a − ∂z q) er + 2a ∂r q ez.              (12)

Here aq eθ is smooth across the axis because a er is smooth and horizontal rotation through a right angle gives a eθ. The added curl pairs to zero with ∇π by the trace of aq eθ. This identity follows by expanding the curl and substituting ∂z q = −∂r a − a/r. It eliminates undifferentiated q. The radial term is controlled by (8), (3) and Young's inequality. In the axial term split

    ∂r q = G − χβ ∂z q + (1−χ) ∂r q.

The middle term is covered by (8) and incompressibility. For G the high part is bounded by (9)–(10) and the low part by C k P₀ B. For the last term choose

    J(t) = ‖1_{r≥r₀} a‖⁴_{L⁴(dx)}.

This is integrable by the argument for (5). Away from the axis planar interpolation gives ‖1_{r≥r₀} ∂r q‖₄ ≤ CΩ P₀^(1/2) B^(1/2). To apply it up to the wall, cut off at r₀/2 and use the usual H¹ extension on smooth meridian charts, bounded also on L². The product with a and ∂z π is bounded by CΩ J^(1/4) P₀^(1/2) B^(3/2). Young's inequality, dividing the η budget among terms, proves (11). No vorticity boundary value has been imposed.

## 5. Closing the two energies

The θ equation has the form

    ∂t s + (b + Uₘ)·∇s + (a/r)s − (Δ − 1/r²)s = Fₛ,

where Uₘ is the meridional part of U. Moving the scalar transport by Uₘ to the left leaves |Fₛ| ≤ Cdata (1 + |b| + |s|). In fact the θ component of (U·∇)v in addition to that transport is Uθ a/r, with Uθ/r bounded. All derivatives of U appearing in (v·∇)U are bounded Cartesian derivatives. Testing by s³ gives

    (1/4) d‖s‖₄⁴/dt + (3/4) ‖∇(s²)‖₂² + ‖s²/r‖₂²
       = −∫ (a/r) s⁴ dx + ∫ Fₛ s³ dx.

The transport integrates to zero even for inflow since s vanishes at the wall. Axis integrations are legitimate by the O(r) behavior. For the last term, ‖b‖₄ is bounded by Cdata (1 + P₀^(3/4)) from (2) and three-dimensional interpolation. Thus the forcing term is bounded by Cdata (1 + P₀²)(1 + ‖s‖₄⁴). Apply (6)–(7) with h = s². Choose η and then ε small to obtain

    d‖s‖₄⁴/dt + c (‖∇(s²)‖₂² + ‖s²/r‖₂²)
       ≤ [C k² + Cdata (1 + P₀²)] (1 + ‖s‖₄⁴).                       (13)

For the meridional equation the convective term is N − (s²/r) er. The meridional part of F is bounded in L² by Cdata (1 + P₀ + ‖s‖₂). In particular the meridional transport correction arising from the swirl in (U·∇)v is −Uθ s/r in the radial direction. Testing by Ab eliminates the physical pressure. Use (11) and bound the centrifugal pairing by B ‖s²/r‖₂. Reducing ε if needed gives

    dP₀²/dt + c B²
       ≤ C ‖s²/r‖₂² + [CΩ (k² + J) + Cdata] (1 + P₀²).              (14)

Here and in (13) constants denoted by c > 0 can be fixed before the lift or solution is chosen. Add (14) to a sufficiently large fixed multiple L₀ of (13). With

    E = 1 + P₀² + L₀ ‖s‖₄⁴,

we have for a domain constant C₀ > 0

    E′ + c₀ B² ≤ (C₀ k² + F₀(t)) E,       F₀ ≥ 0,  ∫ F₀ dt < ∞.       (15)

Here F₀ absorbs constant terms, J and P₀² using (2). This use of (2) only concerns the time integral of P₀². It does not assume a uniform H¹ bound.

## 6. The temporal obstruction

Let

    W(t) = sup_{t₀≤τ≤t} E(τ) + c₀ ∫[t₀,t] B² dτ.

It is finite and continuous before T. Integrating (15) with an integrating factor gives, using (5),

    log W(t) ≤ C₁ + 2 C₀ ∫[t₀,t] K² dτ.                              (16)

The finite constant C₁ may increase from line to line and is independent of t but may depend on the solution. To see why one can truncate **K**, use K ≤ ‖uʳ‖∞ ≤ ‖U‖∞ + ‖b‖∞. The three-dimensional interpolation inequality ‖b‖∞ ≤ CΩ ‖b‖_{H¹}^(1/2) ‖b‖_{H²}^(1/2) follows, for instance, from a simultaneous Sobolev extension and splitting the Fourier L¹ integral at an optimized radius using one and two derivatives. Consequently

    ∫[t₀,t] K⁴ dτ ≤ C₁ + CΩ W(t)².                                   (17)

If W is unbounded, for every large M choose t before T with W(t) = M. The excess of the integral of K² over the integral truncated at M² up to that time is bounded by M⁻² times (17), hence uniformly bounded. Equation (16) now gives (1) with γ = 1/(2 C₀). The use of every sufficiently large M explains the liminf.

## 7. Continuation when W stays bounded

Then v is uniformly L⁴ in space by H¹ control of b and the swirl estimate. For completeness, test the whole difference equation by Av. Write X = ‖∇v‖₂ and Y = ‖Av‖₂. The nonlinear pairing is bounded by

    ‖v‖₄ ‖∇v‖₄ Y ≤ CΩ ‖v‖₄ X^(1/4) Y^(7/4)
                     ≤ Y²/4 + CΩ ‖v‖₄⁸ X².

The F term costs at most Y²/4 + Cdata (1 + X²). Thus sup X and the time integral of Y² are finite.

Here are details on restarting, to specify the regularity facts being used. On an interval of length τ ≤ 1 the homogeneous Dirichlet Stokes solution map takes solenoidal H¹₀ initial data and L² space-time forcing into

    C_t H¹₀ ∩ L²_t H²,     ∂t v ∈ L²_t L²,

with bound independent of τ by [2, Thm 1.1] and the H¹ energy test (or extension of the force by zero to length one). For functions in this space with norm denoted by Z,

    ‖x·∇y‖_{L²_t L²} ≤ C τ^(1/4) ‖x‖_Z ‖y‖_Z

by L⁶ times L³ in space and interpolation on ∇y. The two lift terms have Lipschitz constant at most Cdata τ^(1/2) in the same forcing norm. The contraction on a ball of twice the linear bound plus one thus gives a lifespan uniform in the starting time for bounded initial X. Uniqueness on overlaps follows from the same difference estimate on sufficiently short intervals. Restart before T to extend beyond it.

For clarity, the interior-in-time bootstrap also works up to the wall. Always cut off in time and pass to a shorter interval about T. In the parabolic Sobolev space W²,¹_p (two space derivatives and one time derivative in space-time Lᵖ), the usual parabolic Sobolev embeddings in dimension 3 have effective dimension 5. Only strict embeddings are needed. Extend in space by a simultaneous Lᵖ and W²,ᵖ extension and cut off inside the time interval. Represent the extended field by the heat kernel applied to its heat operator. On a bounded time range the kernel is in space-time Lᵐ for 1 ≤ m < 5/3, its spatial gradient for 1 ≤ m < 5/4, by Gaussian scaling. Young’s inequality gives the embeddings below, with reciprocal integrability gains strictly below 2/5 and 1/5 respectively. Starting at p = 2 gives v in L⁹ and ∇v in L³, so the cut-off forcing is in L^(9/4). Apply [2] with equal exponents 9/4. Now v is in L¹² and ∇v in L⁴, giving forcing in L³. The next Stokes estimate with p = 3 gives v bounded and ∇v in L⁶, hence W²,¹_6 after one more application. In particular v and ∇v are bounded.

Time differences divided by the step, with another time cutoff, satisfy a linear Stokes equation with bounded first and zeroth order coefficients and uniformly L⁶ right side. Indeed the undifferentiated differences divided by the step are bounded in L⁶ by ∂t v in L⁶, also controlling the cutoff derivative. Apply [2] at p = 6, absorbing first derivatives by spatial interpolation against the second derivatives and L⁶ norm, and pass to the limit. This gives ∂t v in W²,¹_6 locally in time. Iteration gives the same for all time derivatives, since lower order products then involve bounded functions and bounded first spatial derivatives. Finally the stationary Dirichlet Stokes higher regularity estimate [3, Thm 10] at almost every time gives all spatial orders by induction, using the equation with the time derivative on the right, also for time differentiated equations. In this induction each time derivative is continuous in time into W²,⁶ on smaller closed intervals because its next derivative lies in L⁶ in time into that space. The elliptic estimates first give uniformly bounded W³,⁶ norms and then each higher spatial norm, since W¹,⁶ is an algebra. Smooth representatives follow by Sobolev embedding. This proves continuation and completes the theorem.

## 8. Scope and stress tests

### A kinematic separation with swirl

The following kinematic fields compare hypotheses. No equation or smooth forcing through T is asserted. Inside Ω choose a small solid cylinder around an interior axis segment. In disjoint time intervals accumulating at T with lengths Rⱼ² take

    Rⱼ = 2^(−4j),     Nⱼ = 2^j,     ℓᵢ = Rⱼ 2^(−i)/32,    i = 1,…,j,

starting at large j. Use a smooth temporal cutoff equal to one on the central half and supported strictly inside each interval, between zero and one. For fixed j write R = Rⱼ. Place Nⱼ groups along z spaced 4R apart. Within each group place j disjoint planar squares of sides ℓᵢ centered radially at 3R/2 and stacked axially inside a length R/2. This fits since Nⱼ R tends to zero. In square i with center (rᵢ,zᵢ) take the stream function

    ψ = α R Φ((r−rᵢ)/ℓᵢ, (z−zᵢ)/ℓᵢ),     (a,q) = (−ψ_z/r, ψ_r/r),

where Φ is a fixed smooth bump compactly supported in the centered unit square with a nonzero second-coordinate derivative. Add swirl R⁻¹ times a fixed nonzero smooth bump in the largest square of each group, rescaled in both coordinates to that square. Multiply everything by the time cutoff. The fields are smooth before T, solenoidal and zero on the wall. Their circulation r u^θ is uniformly bounded. Arrange the groups symmetrically about a fixed interior axis point, so every sufficiently small fixed spatial cylinder about it contains all sufficiently late groups.

In each square |a| ≤ Cα/ℓᵢ with a matching lower bound on a fixed fraction at plateau times. Any test square meeting these supports has side comparable to R and meets at most a bounded number of groups. At a given level λ only sizes ℓᵢ ≤ Cα/λ contribute. The sum of their areas is at most C′α²/λ² by the geometric series. Thus m(a) ≤ Cα uniformly and K = 0 for small α. Nevertheless, at plateau times a single test square containing one group has strong planar L² norm at least c α √j, and sup r|a| grows at least as c α 2^j.

The kinetic energy per time slice is at most C(1+α²) Nⱼ R j. The integrated squared gradient over the interval is at most C(1+α²) Nⱼ R 4^j, summable in j. Indeed the volume factor per square is comparable to R ℓᵢ² and the derivative cost for the meridional velocity is at most Cα/ℓᵢ², including differentiation of the basis. At plateau times, on the union of the largest squares of the groups revolved about the axis, the three-dimensional Lᵖ norm of a is at least cₚ α Nⱼ^(1/p) R^(3/p−1). This rules out uniform L³, even weak L³ by the matching level set, and makes every radial Serrin integral with p > 3 and 2/q + 3/p = 1 diverge, including p = ∞. The example also violates a uniform L^(3/2) bound on a/r by those same squares. These estimates also distinguish the tests in Huang [4, Thm C]. Since Φ is compactly supported and its second-coordinate derivative takes both signs, the same level-set lower bound holds for the inward part a₋ = max(−a,0). For every fixed finite p ≥ 3 the spatial weak Lᵖ norm of a₋ is at least cₚ α Nⱼ^(1/p) R^(3/p−1) throughout the plateau. Choose a window of length h² with h = R/2 inside it. Multiplying the time integral by h^(−1−3/p) gives a lower bound c′ₚ α Nⱼ^(1/p), which diverges. The other window test there uses h⁻¹ times the integral of the inward spatial supremum. The smallest square gives a lower bound c α 2^j, whose square outgrows the iterated logarithms in that test.

Conversely take just one group with one square of side R/64 per interval and replace α by a fixed large A. This still has bounded energy and finite integrated dissipation by the same sums. Its inward weak L³ norm is uniformly bounded by C A. On the plateau a fixed fraction of the square has |a| ≥ c A/R, so K ≥ c A/(2R) if A is large enough relative to ε. For every sufficiently late j (so that 2Rⱼ < ρ and the plateau lies after t₀) with Rⱼ ≥ c A/(2M), the truncated integral gains at least c² A²/8 on that plateau. The number of such late intervals is (log M)/(4 log 2) up to a bounded additive error for fixed A. Thus the normalized liminf can exceed any fixed γ. The two sets of hypotheses are incomparable on these kinematic fields.

This distinguishes spatial and temporal tests within the energy bounds. It asserts no separation between actual solution classes. In particular, the kinetic bound here is a norm bound only, with no assumption of an energy balance for the test fields.

### A pressure term that survives projection

In the unit ball take ψ = r²z(1−r²−z²)² and b as above. One may add swirl r(1−r²−z²) without changing the test on b. Direct substitution gives

    w = 4 r z (7−9r²−9z²),     π = 8z² − 4r².

The tangential derivative z ∂r q − r ∂z q equals 2r(3r²−3z²−1)(1−r²−z²), while ∂r q alone is nonzero at (3/5,4/5). This illustrates the correction in (10). Also Δπ = 0 and the normal component of −Δb + ∇π vanishes on the sphere. Dividing all pairings by 2π, the unprojected convection pairing is −4096/61425 and the additional pressure work is −4096/27027. Ignoring this work is incorrect even at zero wall velocity. The companion script checks the identities and integrals with rational arithmetic. Neither this example nor the script verifies the analytical inequalities for general flows.

## References for the proof

1. J. Neustupa and M. Pokorný, [whole-space axisymmetric flow with nonzero angular component](https://dml.cz/manakin/handle/10338.dmlcz/134015), Mathematica Bohemica 126 (2001), 469–481, Theorem 1 and its proof. Prior radial criterion and energy strategy.
2. V. A. Solonnikov, [non-stationary Stokes estimates](https://www.mathnet.ru/eng/rm613), Russian Mathematical Surveys 58 (2003), 331–365, Theorem 1.1 for bounded domains.
3. J. D. Cook, [Introduction to Stokes’ Equation](https://www.johndcook.com/NavierStokes.pdf), §5, Theorem 10 for higher stationary regularity.
4. H. Huang, [one-sided interior regularity](https://hexagonmath.org/pdf/2612.06085v1), Hexagon version 1, 23 December 2026, equation (1.1), Theorem C and (1.8). Used for the comparison of hypotheses only.

See [README.md](README.md) for comparisons with other criteria.
