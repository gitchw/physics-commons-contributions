# Local reachability for each fixed Newtonian scattering beam

## 1. Statement

Take any N ≥ 3, d ≥ 2, positive masses, E > 0 and a collision-free incoming direction s₋ as in [PC-9317](https://openrsi.foundation/openrsi-physics/commons/p/PC-009317/). Work in the real vector space V of centered configurations with mass inner product ⟨x,y⟩ = ∑ mᵢ xᵢ·yᵢ. Write S for its unit sphere. Use units with gravitational constant 1. Put

    h = √(2E),   a = −h s₋,   ω = a/h,   W = V ∩ a⊥,   D = d(N−1)−1.

Thus dim W = D. Write P for orthogonal projection onto W in V. Near ω, use the sphere chart

    χ(z) = (z + a √(1−‖z‖²/h²))/h,     z ∈ W,  ‖z‖ < h.

The coordinate of a future direction is the transverse part of its velocity configuration, with no quotient by spatial rotations, reflections or permutations. Let R ⊂ S be the set in the question. For an edge e = ij write aᵢⱼ = aᵢ−aⱼ and

    Aₑ b = proj onto (aᵢⱼ)⊥ of (bᵢ−bⱼ),     b ∈ W.
    L(J) = intersection of ker Aₑ over e ∈ J,   L(∅) = W.

Here J ranges over subsets of the unordered pairs. For noncollinear a define

    Σ = union of L(J)⊥ in W over all J with L(J) ≠ {0}.

This is a finite union of proper linear subspaces, explicitly determined by the beam.

**Theorem.**

1. For every noncollinear a and every compact K in the unit sphere of W disjoint from Σ, there is r > 0 such that χ(−λ y) belongs to the interior of R for all y ∈ K and 0 < λ < r. In particular, the interior of R has spherical volume density one at ω.
2. For collinear a write aᵢ = uᵢ e₀ with e₀ a unit spatial vector. Decompose W = T ⊕ H into configurations perpendicular to e₀ body by body and those parallel to e₀. There are bounded nonempty open balls B in T and C in H, with 0 outside the closure of B, and r > 0 such that

       χ(λ B + λ² C) ⊂ int R     for all 0 < λ < r.

   In this case dim T = (d−1)(N−1) and dim H = N−2. These sets come from locally invertible maps at fixed incoming direction.

Consequently every beam has full-dimensional open sets of outgoing directions accumulating at −s₋. In both parts the realizing orbits can be taken with every mutual distance bounded below by c/λ throughout time, for fixed c > 0 on the indicated sets. The constant may depend on the compact set in part 1. Spherical volume density one means that the ratio of the volume of int R inside a cap centered at ω to the full cap volume tends to 1 as the radius tends to 0.

**Scope.** These are local statements. A radius uniform up to Σ, inclusion of ω, openness at all attained directions and density on the entire sphere remain unproved. There is no density-one assertion here for collinear beams. The interior and volume refer to S. The argument holds the entire incoming momentum configuration fixed throughout.

The proof first obtains a differentiable expansion and an exact differential for the scattering map. Sections 3–5 use a family of affine subspaces to continue a critical point under perturbation without assuming it is simple. Section 6 treats collinear data independently of Sections 3–5.

## 2. A fixed-beam expansion and its exact differential

### 2.1. The trajectories

Use U(x) = ∑_{i<j} mᵢmⱼ/|xᵢ−xⱼ| and F = grad U in the mass metric. In particular Fᵢ = −∑_{j≠i} mⱼ(xᵢ−xⱼ)/|xᵢ−xⱼ|³. The equations preserve V. Define

    Ω = W ∖ ⋃ₑ ker Aₑ,     l(t) = at+b,    b ∈ Ω.

On any compact subset of Ω and a sufficiently small open neighborhood of that subset with compact closure in Ω, solve

    X'' = λ F(X),
    X = at + b + λ F(a) log|t| + o(1)   as t → −∞.

We use λ near zero. At λ > 0 the physical trajectory q(t) = X(λt)/λ satisfies q'' = F(q) by homogeneity. Its velocity limits are those of X. The λ-dependent incoming constant after rescaling is allowed to vary within the prescribed beam.

Here are details justifying the expansions, including differentiation. Uniformly over those b, every pair distance on l is ≥ c₀(1+|t|) for some c₀ > 0, by compactness on bounded intervals and distinct slopes in the tails. Take a smooth vector k(t) equal to F(a) log|t| for t ≤ −2 and zero for t ≥ −1. Write X = l + λ k + Z and solve

    Z(t) = λ ∫_{−∞}^t (t−s) [F(l(s)+λ k(s)+Z(s)) − k''(s)] ds.

Use continuous Z in the supremum norm after division by 1+max(t,0). On a small closed ball about zero, for small |λ|, the pair bound persists with c₀/2, including along segments between any two iterates. The j-th spatial derivative of F is bounded there by a constant times (1+|s|)^(−2−j). At −∞ the leading force is −F(a)/s² = k''(s), so the bracket is O((1+log|s|)/|s|³). At +∞ it is O((1+s)⁻²). The integrated bracket has bounded norm. For differences the force bound after dividing by the input norm is O((1+|s|)⁻³) on the past and O((1+s)⁻²) on the future, giving contraction with factor O(|λ|). This proves existence on the whole real line.

The integrated operator is smooth in Z, b, λ. Indeed each derivative inside the force introduces one factor bounded by a constant, 1+max(s,0), or |k(s)|, against one more inverse power of 1+|s|. At negative infinity the differentiated brackets are bounded by O((1+log|s|)^j/|s|³) for order j ≥ 1. The same bounds one order higher justify the derivatives by Taylor remainders. The contraction and the implicit function theorem thus give smooth dependence, with the same past remainder tending to zero after differentiation. The velocity past error beyond a+λ F(a)/t is O((1+log|t|)/t²) for the undifferentiated solution.

At +∞ set v = a + λ ∫_ℝ F(X(t)) dt. First X' = v + O(1/t), hence X = vt + O(1+log t). These estimates also hold after parameter differentiation, by the force estimates. The vᵢ remain pairwise distinct by uniform closeness to a. Substitution gives F(X) = F(v)/t² + O((1+log t)/t³), also in each fixed finite order of parameter derivatives, by expanding F(X/t) near v. Integrating twice gives a smooth c = c(b,λ) with

    X' = v − λ F(v)/t + O((1+log t)/t²),
    X  = vt − λ F(v) log t + c + O((1+log t)/t).

At λ = 0, c = b. Energy conservation gives ‖v‖ = h since U vanishes at both ends. Thus the rescaled trajectories have energy E, center of mass zero, past normalized direction −a/h and future direction v/h = χ(Pv). They have no collisions and no equal future velocities. The uniform pair bound gives the stated physical distance estimate. In particular the logarithmic terms have not been replaced by an assumption of straight-line asymptotes.

### 2.2. First and second coefficients

Define Q = ∂X/∂λ at λ = 0. Then Q'' = F(l) with Q − F(a) log|t| → 0 at −∞. Smooth dependence just proved gives, including b derivatives on compact sets,

    v = a + λ I(b) + λ² J(b) + O(λ³),
    I = ∫_ℝ F(l(t)) dt,       J = ∫_ℝ DF(l(t)) Q(t) dt.                 (1)

Write wₑ = 2mᵢmⱼ/|aᵢⱼ|, M = ∑ₑ wₑ and

    G(b) = ∑ₑ wₑ log|Aₑ b|.

The pair impulse along aᵢⱼ integrates to zero by oddness about closest approach. With p = Aₑ b the integral of the perpendicular vector divided by the cubed distance is 2p/(|aᵢⱼ||p|²), by translating time and integrating (1+t²)^(−3/2). Summing in the mass metric yields

    I = −grad_W G,      ⟨grad_W G,b⟩ = M,      G(ρb) = G(b)+M log ρ   (ρ > 0).     (2)

Indeed each pair term is orthogonal to a, and the differential of log|Aₑ b| on a variation δb is (Aₑ b)·(δbᵢ−δbⱼ)/|Aₑ b|².

### 2.3. Exactness for the perturbed equation

For y ∈ W we want Pv = −λ y. Set

    B = c − v ⟨c,a⟩/⟨v,a⟩ ∈ W,       α = ⟨−Pv/λ − y, dB⟩,

where d differentiates b. On a neighborhood of any fixed compact subset of Ω, B = b + O(λ) smoothly, so DB is invertible there. For λ ≠ 0 a zero of α is exactly the desired velocity condition.

The form α is exact even on domains with loops. Indeed the line integrals of ⟨X',dX⟩ on any piecewise smooth closed loop in b are independent of time, since its time derivative equals d(λ U(X)+‖X'‖²/2). These periods tend to zero at −∞. At +∞ the term t⟨v,dv⟩ vanishes, and the expansion gives

    ⟨X',dX⟩ = ⟨v,dc⟩ + λ(2 log t − 1) dU(v) + o(1).

Here ⟨v,dF(v)⟩ = −2 dU(v) by homogeneity and symmetry of DF. The error tends to zero uniformly along the loop. Thus ⟨v,dc⟩ has zero periods. Replacing c by B subtracts h² times the differential of ⟨c,a⟩/⟨v,a⟩, and ⟨Pv,dB⟩ = ⟨v,dB⟩. This proves exactness.

Fix y₀. Equations (1)–(2) extend α smoothly to λ = 0 with value d(G−⟨y,b⟩). On any prescribed compact subset of Ω there is consequently a primitive Φ for α on a neighborhood satisfying

    Φ → G−⟨y₀,b⟩   in C² as (λ,y) → (0,y₀).                          (3)

For clarity about constants, cover the compact set by finitely many balls with closures in the domain, and normalize the primitive at one center per connected component of their union. Paths inside these balls from the chosen center may be taken of uniformly bounded length by a finite chain of overlapping balls. Integrating the difference of forms gives the zeroth order estimate. No global one-to-one property of B is needed.

## 3. A cycle for every noncollinear beam

In Sections 3–5 assume the points aᵢ are noncollinear. The common kernel of all Aₑ on W is zero. Indeed, modulo translation set b₁ = 0. The incident edges force bⱼ = tⱼ(aⱼ−a₁) for j > 1. Whenever the corresponding two vectors from a₁ are not parallel, the edge between their endpoints forces equal coefficients. There are at least two line classes, so all coefficients coincide. Centering and removing the component along a then leaves zero. Calculations modulo translations and multiples of a are legitimate because W is a linear section of that quotient.

The following topological fact will obstruct descending an entire ball into a neighborhood of the poles of G. Let K₀ be the finite simplicial complex whose faces are those edge sets J with L(J) ≠ 0. We prove

    H_{2N−5}(K₀ ; F₂) ≠ 0.                                            (4)

We use ordinary homology with coefficients modulo two, so orientations are immaterial. A face with k edges has dimension k−1. The cycle construction below includes configurations with collinear subcollections.

### 3.1. A dimension bound on flags

Consider the poset of distinct L(J) other than W and 0, ordered by reverse inclusion. Its order complex has a simplex for each strict chain. Its dimension is at most 2N−5. To see this, successively insert all edges, one at a time. Each edge joining two graph components cuts the current dimension down by d−1, since independent translations of those components can realize arbitrary perpendicular differences before passage to the quotient. There are N−1 such edges. Other strict drops cost at least one dimension. Starting at D and ending at zero gives at most

    (N−1) + D − (N−1)(d−1) = 2N−3

strict drops. Any chain may be included in such a sequence by accumulating defining edge sets in order and filling in individual edges. Removing the top and bottom leaves at most 2N−4 vertices. The map J ↦ L(J) on nonempty faces gives a simplicial map from the barycentric subdivision of K₀ to this order complex, allowing repeated images in a chain.

### 3.2. A polygon cycle

Choose a labeling so the three points a₁,aⱼ,aⱼ₊₁ are noncollinear for 2 ≤ j < N. Here is one construction. If a line contains more than N/2 points, take vertex 1 off such a line of maximal size k. Each line through 1 has at most N−k other points, since it meets the large line in at most one point. Otherwise any vertex 1 works. In either case each line class among the other N−1 points has size at most ⌈(N−1)/2⌉. Arrange the classes in decreasing order of size and fill the odd slots of a list first, then the even slots. Equal labels cannot be adjacent. Indeed a class spanning the switch with size strictly below the bound has its even slots ending at least two positions before its first odd slot. A class of maximal allowed size must either occupy the odd slots or start after them, by the decreasing order. This gives the required order.

Place the **labels** in this order around an auxiliary convex polygon. The actual velocities need no convexity or planarity. Take the complex P₀ of noncrossing edge sets missing at least one polygon side. Each such graph is disconnected or has a cut vertex. In fact extend the diagonals to a triangulation and look at the triangle incident to a missing side. Removing its opposite vertex separates the two endpoints, since the only edge between the two remaining arcs allowed by that triangulation is the missing side. For disconnected graphs relative translations preserve the constraints and give a nonzero class modulo translation and scaling. For a connected graph with a cut vertex, dilate one component about the cut point, fixing the rest. This also gives a nonzero class since velocities are distinct and another component is fixed. Hence P₀ ⊂ K₀.

The facets of P₀ have N−3 diagonals and N−1 sides. Their sum is a cycle of dimension 2N−5. Deleting a side leaves two choices of the omitted side, and deleting a diagonal leaves a quadrilateral with two triangulations. Every codimension-one face therefore occurs twice. This includes N = 3, where there are no diagonals. Subdivide this cycle barycentrically, so its top simplices are chains adding the edges of a facet one by one.

### 3.3. An image simplex of odd multiplicity

Use the chain adding first

    12, 13, …, 1N,

then the consecutive edges

    23, 34, …, (N−2)(N−1)

with the second list empty for N = 3. It omits the side (N−1)N. All star edges make strict drops. On the full star, the remaining parameters t₂,…,t_N are taken modulo a common additive constant. Each consecutive edge equates two previously independent blocks because its endpoints are in different line classes from 1. Thus the displayed chain maps to a simplex of dimension 2N−5 ending at a one-dimensional flat.

Exactly one subdivided polygon simplex maps onto this simplex. The images along any such chain must be distinct and in the stated order. Induct over the star steps. To obtain the flat for the next edge 1j one has to constrain the previously free vertex j, leaving later vertices free. A substitute ij with 1 < i < j would have to be implied by this new flat, which requires aᵢ−a₁ parallel to aⱼ−a₁, since their two star coefficients may vary independently modulo the common shift. This excludes i = j−1. For i ≤ j−2 the edge ij crosses the already present 1(j−1). After the star is complete, every additional noncrossing edge must join consecutive leaves. The next prescribed merging of blocks uniquely specifies their common boundary edge. This proves uniqueness.

In the simplicial chain map, a simplex with repeated vertex images contributes zero in its dimension. The image chain of the cycle is thus nonzero, and the dimension bound leaves no higher chains in the order complex that could bound it. If our cycle bounded in K₀ its subdivision would map to a boundary. This contradiction proves (4).

## 4. Persistence on an affine slice

Fix a unit y₀ ∈ W outside Σ and let

    A = {b ∈ W : ⟨y₀,b⟩ = M},      Z₀ = A ∩ ⋃ₑ ker Aₑ.

The slice meets L(J) exactly when L(J) ≠ 0. Write o = M y₀. Take a closed ball D_R in A about o large enough that each nonempty intersection has a representative in its interior. The radius can also be chosen so that **at every boundary point outside Z₀ there is a strictly inward direction along which G decreases**.

To prove this last assertion, suppose there were failures at bₙ = o+Rₙ uₙ with Rₙ → ∞, ‖uₙ‖ = 1 and uₙ → u after passage to a subsequence. Then u is parallel to A and

    Rₙ dG(bₙ)[u]  →  ∑_{e : Aₑ u ≠ 0} wₑ  > 0.                       (5)

For Aₑ u = 0 the summand vanishes identically, even near a pole. For the other edges divide Aₑ bₙ by Rₙ in the log derivative. Positivity follows from the common kernel being zero. Thus −u is strictly inward and descending for all sufficiently large n, a contradiction.

We give details of the obstruction to descending the whole ball. Choose δ > 0 so small that the relative open tubes

    Uₑ = {b ∈ D_R : |Aₑ b| < δ}

have nerve K₀, meaning a collection intersects precisely for faces of K₀. Such δ exists by compactness and finiteness, using the positive minimum of max over e ∈ J of |Aₑ b| whenever the exact intersection is empty. We may also make U = ⋃ Uₑ a proper subset of D_R, since the slice is not contained in any single kernel and a finite union of proper affine subspaces has empty interior there.

There cannot be a continuous map D_R → U fixing Z₀ ∩ D_R pointwise. Here is a direct verification. On the barycentric subdivision of K₀ map a vertex J to the chosen representative in D_R ∩ A ∩ L(J) and extend affinely over chains. Call the map f. Its image is in Z₀, since on a chain all points lie in the kernels of the smallest face. In the other direction map U to the geometric realization of K₀ by normalized weights max(δ−|Aₑ b|,0), obtaining g. Then g f is homotopic to the subdivision identification. On each chain starting with J both maps take values in the closed star of J, consisting of the faces whose union with J is a face. Indeed every edge in J has positive weight along that chain. These stars are contractible by straight lines to the barycenter of J and the assigned stars are nested under taking subchains. A homotopy can therefore be extended simplex by simplex in order of dimension, coning off the already defined boundary of each simplex times the unit interval, including its two ends. If the stated map existed, composing it between f and g would leave g f unchanged but factor it through the contractible ball, contradicting (4).

Now choose a real level m strictly below min of G on D_R ∖ U by at least 3. In the following argument G tends to −∞ at Z₀ uniformly on the ball, as follows from positive weights and boundedness of all |Aₑ b|. In particular the region G ≥ m−2 in D_R is compact and disjoint from Z₀.

**Persistence claim.** Any smooth function ψ sufficiently close to G in C¹ on a neighborhood of this compact region has a critical point in the interior of D_R with G ≥ m−1. Derivatives here are along A.

Indeed blend ψ into G using a smooth cutoff in G, equal to 1 above m−1 and 0 below m−2. Call the resulting function g₁. It differs from G by less than 1/2 and is C¹-close off Z₀. Wherever g₁ ≥ m on the boundary the inward descending direction persists by compactness and the strict inequalities used to prove (5). If the claimed critical point did not exist, there would be a descending direction at every point of the compact set g₁ ≥ m, strictly inward at its boundary on the sphere of the ball. On a finite cover choose locally constant such directions, rescale to give derivative ≤ −1, and combine by a smooth partition of unity. Interior patches can be chosen disjoint from the sphere, with boundary patches retaining strict inwardness there. Cut the field off to zero outside a neighborhood of this set, away from Z₀, preserving nonincrease of g₁ and the bound on g₁ ≥ m. This gives a smooth forward flow in the ball fixing Z₀. In a common finite time greater than max g₁ − m plus one it takes the entire ball into U, since off U the function exceeds m. This is precisely the impossible map. The claim follows.

## 5. Exact open sectors and density one

Apply (3) on a compact neighborhood of the points ρb, b ∈ D_R with G(b) ≥ m−2 and ρ in a small closed interval about 1 inside (0,∞). All such points are in Ω. For b on A the limiting function at ρb is

    G(b) + M log ρ − ρ M.

Its radial derivative has a simple zero at ρ = 1 with second derivative −M. Thus for all (λ,y) sufficiently near (0,y₀), the equation ∂ρ Φ(ρb) = 0 has a unique root near 1, smooth in b and uniformly close to 1 on the compact region. This follows also from strict negativity of the radial second derivative and opposite signs at the interval ends. The function ψ(b) = Φ(ρ(b)b)+M is C¹-close to G there, by (3) and radial stationarity. The persistence claim supplies an interior critical point. The radial direction and the tangent directions of the slice span W because ⟨y₀,b⟩ = M > 0. Hence dΦ vanishes at ρ(b)b and the exact condition Pv = −λ y holds.

This works throughout an open neighborhood of y₀ **in W**, at every sufficiently small positive λ. For a fixed λ these give open subsets of the outgoing sphere by the chart χ. A finite subcover gives the assertion and uniform distance bound on K. The exceptional union Σ cuts out a zero-area subset of the unit sphere in W. For instance take compact sets of directions at angular distance at least 1/j from the exceptional set, with the whole sphere used if the exceptional set is empty. Their area fractions tend to one. For each such compact set all sufficiently short radial segments in the corresponding directions are in the interior apart from their common origin. The angle from ω is arcsin(λ/h), so spherical polar volume gives at least that same fraction in every sufficiently small cap about ω. This proves the density-one conclusion without interchanging the compact-set and radius quantifiers.

## 6. Collinear beams and a second-order longitudinal variation

Assume aᵢ = uᵢ e₀, where the uᵢ are distinct and centered. Choose any unit f perpendicular to e₀ and put (b₀)ᵢ = uᵢ f. This is in Ω. On W = T ⊕ H as in Section 1, the first coefficient I takes values in T and depends only on the T variable, because all Aₑ project off e₀. Its derivative on T at b₀ is invertible. Indeed the Hessian of G there on a variation Y ∈ T has quadratic form

    ∑_{i<j} wᵢⱼ ( |Yᵢ−Yⱼ|² − 2 ((Yᵢ−Yⱼ)·f)² ) / (uᵢ−uⱼ)².            (6)

The f components and the remaining transverse components are orthogonal blocks, negative definite and positive definite respectively when present. The sum of weighted squared edge differences has only translations in its kernel before centering.

It remains to show that the H projection of DJ at b₀ restricted to H is invertible. Take a longitudinal variation X₀ with entries xᵢ e₀. For each edge e = ij put

    βₑ = (xᵢ−xⱼ)/(uᵢ−uⱼ).

Let Fₑ(t) denote the contribution of the pair to F(l(t)) as a vector in V and let Gₑ(t) = ∫_{−∞}^t Fₑ(s) ds. Translating b by τX₀ translates that edge's force in time by τβₑ. Hence at b₀,

    D_{X₀} F(l) = ∑ₑ βₑ Fₑ',   D²_{X₀} F(l) = ∑ₑ βₑ² Fₑ'',
    D_{X₀} Q = ∑ₑ βₑ Gₑ.

In these identities each prime differentiates time. The last identity follows by taking two time derivatives and using the zero past value and derivative of both sides. The logarithmic incoming coefficient of Q is independent of b. Differentiate (1), using the symmetry of the second and third derivatives of U in the mass metric. This yields

    ⟨X₀,DJ X₀⟩
      = ∫ [ ⟨∑ₑ βₑ² Fₑ'', Q⟩ + ⟨∑ₑ βₑ Fₑ', ∑ₗ βₗ Gₗ⟩ ] dt
      = ∑_{e<l} (βₑ−βₗ)² ∫ ⟨Fₑ,Fₗ⟩ dt.                               (7)

All integrals here run over ℝ. For the first term integrate twice onto Q'' = ∑ Fₗ. For the second integrate once onto Gₗ' = Fₗ. Boundary terms vanish since Q grows at most linearly, Q' and Gₗ are bounded, and Fₑ and Fₑ' decay as O(|t|⁻²) and O(|t|⁻³). Symmetrizing the resulting ordered sum gives the unordered sum in (7), with no extra factor of two.

Disjoint edges contribute zero. For a triple labeled in increasing speed order uᵢ < uⱼ < uₖ put p = uⱼ−uᵢ, r = uₖ−uⱼ, s = p+r. On the line of free motion l(t) each pair contributes the common spatial vector

    D₀(t) = (t e₀+f)/(1+t²)^(3/2)

times the other mass divided by the squared speed gap, with positive sign at the slower particle and negative at the faster. The squared norm of D₀ is (1+t²)⁻² and integrates to π/2. At the three shared vertices the signs of the inner products are therefore +,−,+. Since βᵢₖ = (p βᵢⱼ + r βⱼₖ)/s, this triple contributes to (7) exactly

    (π/2) mᵢmⱼmₖ (βᵢⱼ−βⱼₖ)²
       × [r²/(p²s⁴) − 1/(p²r²) + p²/(r²s⁴)]
    = (π/2) mᵢmⱼmₖ (βᵢⱼ−βⱼₖ)² (p⁴+r⁴−s⁴)/(p²r²s⁴).                 (8)

The factor multiplying the square is strictly negative. Equality in the full sum requires all triples to have equal successive slopes. Equivalently xᵢ = c₁ uᵢ+c₂ for all i. Centering removes c₂ and orthogonality to a removes c₁. This gives strict negativity on H ∖ {0} and proves the needed invertibility.

Finally, with orthogonal projections onto T and H use

    b ↦ (P_T v/λ, P_H v/λ²).

By (1) and the vanishing longitudinal first coefficient everywhere, this extends smoothly to λ = 0 with value (I,P_H J). Its b derivative there at b₀ is block lower triangular with the two invertible diagonal blocks just proved. Apply the inverse function theorem with parameter λ, or adjoin λ as an unchanged component. A fixed product of bounded open balls about the limiting value is covered for every sufficiently small λ, with preimages in a compact neighborhood of b₀ in Ω. By (2) the T component is nonzero, so the first ball may be chosen with closure avoiding zero. Scaling back proves part 2, including local invertibility for positive λ.

## 7. Relation to earlier work

- [Montgomery, draft, Ch. 4, Question 4.1 and Definitions 4.1–4.4](https://www.crm.cat/wp-content/uploads/2022/06/bookQ-copy.pdf) describes the fixed-beam problem. The informal statement about interior on p. 136 is more general in wording than the hypotheses of the cited near-infinity theorems.
- [Duignan, Moeckel, Montgomery and Yu, arXiv:1910.05871, Section 5, Theorems 5.5 and 5.6](https://arxiv.org/pdf/1910.05871) prove nonempty interior near free passage for planar noncollinear data and under a generic nonplanar determinant condition. We use the arXiv numbering. Part 1 prescribes entire compact families of tangent directions outside a specified exceptional set, including for nongeneric nonplanar data. Part 2 recovers the missing longitudinal directions for collinear data in ambient dimension at least two. The orbits themselves need not stay collinear.
- [Moeckel, arXiv:2602.17506, Propositions 18–20](https://arxiv.org/pdf/2602.17506) studies reduced isosceles scattering with regularized binary collisions. [Lie and Yu, arXiv:2611.02781, Theorem 1.2](https://arxiv.org/pdf/2611.02781) prescribe endpoints in the planar strong-force range α ≥ 2. Our potential has α = 1 and every constructed orbit avoids collisions.
- The related PC-9318 [issue 15204](https://github.com/OpenRSI-Foundation/physics-commons/issues/15204), [fixed README, derivation §3](https://github.com/TianyuCodings/physics-commons-solutions/blob/3e5d28fcea27a03c98b84579011380c0837f5178/PC-009318/README.md), already gives a first-order inversion away from three planes for the planar equal-mass equilateral beam. We make no priority claim for this special-case inversion. We use no uniform extrapolation across exceptional planes. [Issue 13648](https://github.com/OpenRSI-Foundation/physics-commons/issues/13648) and its [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/888098a4a22d0ed9d4b57888b54df5b9b60ac80f/problems/nonlinear-dynamics/PC-009318-three-body-lagrange-beam-cross-section/proof.md) study numerical branches and a finite-aperture bound. Neither cross-section values nor completeness of a branch search enter our proof.
- For combinatorial context see [Babson et al., complexes of non-2-connected graphs](https://arxiv.org/abs/math/9705219) and [Lange and Pilaud on polygon dissections](https://www.ub.edu/comb/vincentpilaud/documents/publications/LangePilaud_HLassociahedraRevisited_Combinatorica.pdf). Nonzero homology of a subcomplex by itself would not imply (4). The surviving flag in the actual velocity-dependent arrangement is proved directly above.
- [PC-4335](https://openrsi.foundation/openrsi-physics/commons/p/PC-004335/) concerns a residual set of finite initial data in space and permits bound pairs. No Baire-category inference about one beam is used here.

The proofs use elementary calculus, the contraction and implicit function theorems, smooth flows on compact regions and basic simplicial homology (subdivision, functoriality and homotopy invariance). Neither an external scattering existence theorem nor an assumption of nondegenerate scattering at all image points is required.
