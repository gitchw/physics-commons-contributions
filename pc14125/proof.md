# Generic global uniqueness for attained time-symmetric Bartnik extensions

## 1. Statement and conventions

Let S be a closed smooth surface, possibly disconnected. Give

    D = Met∞(S) × C∞(S)

its usual smooth topology, with the first factor the smooth Riemannian metrics. These are **marked** data. A residual property here holds off a countable union of nowhere dense sets. Fix the conventions of [PC-14125](https://openrsi.foundation/openrsi-physics/commons/p/PC-014125/) and [Huang–Lee](https://arxiv.org/pdf/2007.00593), §3, Definitions 7.4, 7.6, 7.8, footnote 11 and Remark 7.10. In particular initial data manifolds are connected. The compact fill-in Ω has nonnegative scalar curvature and zero second fundamental form in spacetime. Identify S with its boundary. The common unit normal points out of Ω into the end. Mean curvature is the trace of A(X,Y) = g(∇_X ν,Y).

Use the full one-ended complete asymptotically flat dominant-energy class with matching data

    (γ, H, tr_S K, K(ν,·)|_TS) = (γ, H, 0, 0).

Use N1, excluding MOTS that are outer embedded boundaries, including the allowed type of self-contact from the enclosed side in that definition, with the exception for the matching boundary itself. Write m for the infimum of the invariant ADM mass √(E² − |P|²) in this class. We work with smooth minimizing exteriors, smooth up to the boundary, with the source's asymptotic flatness (Appendix A, in particular a weighted C² Hölder rate q strictly between 1/2 and 1 and integrable scalar curvature when K = 0). The proof only needs the full class to include its smooth time-symmetric competitors and both proposed minimizers to attain its infimum.

**Theorem.** There is a residual subset of D with the following property. For any such fill-in inducing a pair in this subset, if two admissible exteriors (Mᵢ,gᵢ,0), with boundary identifications ιᵢ from S, both attain m, there is an isometry F from the whole first exterior onto the whole second with F ∘ ι₁ = ι₂. No common exterior topology, closeness of the two solutions, outer area inequality, strict stability or static lapse is assumed.

The same conclusion holds for a residual set of smooth metrics of nonnegative scalar curvature on each fixed compact Ω with the relative smooth topology. The residual statement on D also holds relative to the set of fillable pairs. At zero attained mass the conclusion holds for **all** the data under the connectedness convention.

These are conditional uniqueness statements. No assertion is made that attainment itself is generic, or even that there is attainment on a residual subset of any open set. The exceptional set can contain special families, including analytic data and H identically zero. In particular the theorem is a partial answer.

The proof has three parts. Different first variations at two minimizers impose a restriction on the directions between nearby data exhibiting that discrepancy. Equal first variations supply the missing Cauchy data. Finally the possibility that a local isometry stops at the other manifold's boundary, or returns with different markings, is excluded by two generic properties of the data.

## 2. What attainment gives

### 2.1. Sign and the zero case

For any admissible time-symmetric competitor for the given Ω, P = 0 and R ≥ 0. Gluing it to Ω in signed distance coordinates gives a complete locally Lipschitz metric. Its scalar curvature distribution is nonnegative. Indeed the singular term is 2(H_inside − H_outside) times surface measure, hence zero, by the normal derivative term −2∂_s H in the scalar curvature formula in a geodesic collar. This also follows by integration by parts on the two sides.

Apply [Lee–LeFloch, Theorem 1.1, §2.2 and Proposition 2.4](https://arxiv.org/pdf/1408.4431). An orientable three-manifold is spin. In the nonorientable case use the connected orientation double cover, with two identical ends, using the multiple-end version noted at the end of §2.2. The glued metric belongs to the required continuous weighted first-order Sobolev class with exponent 3 at any rate strictly between 1/2 and q. On each smooth end the generalized mass is the ordinary one. The difference in the flux from replacing inverse metrics by the Euclidean inverse is O(r^(1−2q)) after integration, and annular averaging preserves the limit. Thus E ≥ 0. Equality gives Euclidean space, which also rules out equality on the two-ended cover.

If both masses vanish, identify the two glued spaces with Euclidean space. The two restrictions to the connected interior of Ω are Euclidean local isometries onto their images. On one small ball align them by a rigid motion, then they agree throughout by uniqueness of a local isometry from its value and derivative, and by continuity on the boundary. The complements of these identical marked interiors therefore agree. Their induced exterior metrics agree as well, since the identifications are smooth isometries on the interiors and extend in normal collars. This proves the zero assertion.

In general 16πE of each minimizer is consequently minimal against the admissible K = 0 variations at its own data. This uses actual attainment of the spacetime infimum. It requires no identification of the two infima at other data.

### 2.2. Coordinates for variations

From here on discard data for which H vanishes identically on any component. This discards a finite union of closed sets with empty interior. For a K = 0 minimizer the matching boundary is then not a MOTS. [Huang–Lee, Proposition 7.5, final paragraph of its proof, pp. 39–41](https://arxiv.org/pdf/2007.00593) give openness of N1 for small weighted perturbations here. The proposition as stated assumes equality on a fixed collar. The last paragraph of its proof on p. 41, immediately before Definition 7.6, removes that assumption when the matching boundary is not a MOTS, since the limiting MOTS cannot equal the boundary. This is the only openness of the horizon condition used below.

Fix one minimizer g. We use [An–Huang, Lemmas 4.2–4.3 and Corollary 4.4](https://arxiv.org/pdf/2609.28101), an external input from a preprint. For a nearby metric G and a decaying scalar w, their local coordinates at (g,0) are

    (R_G, Δ_g G + L*_G w, G|_S, H_G),                       (1)
    L*_G w = Hess_G w − (Δ_G w)G − w Ric_G.

Here Δ_g on tensors is the rough Laplacian. The boundary restriction is the **full tensor** at S. Split it into the tangential part and the remaining slots using the fixed g-normal. In the weighted C^(2,α) spaces of rate q this is a smooth local diffeomorphism, with interior outputs of order zero and rate q+2, boundary outputs of orders two and one. We may lower the Hölder exponent and rate slightly within their ranges. The auxiliary tensor and the remaining slots are free. In particular one can vary the tangential metric and H jointly, keeping R_G = R_g exactly.

For clarity, smooth input fields in these coordinates give locally smooth solutions up to S. One way to see the regularity is to pull back the solution, the background in (1), and all target fields by compactly supported smooth flows tangent to S. The inverse function theorem with the background as a parameter gives smooth dependence on the flow parameters, because the given smooth fields only change on compact sets. The pulled back solution is in the local inverse neighborhood for small parameters (use a slightly lower Hölder exponent if necessary, or first construct the solution in a higher Hölder exponent and use the inverse at the lower one). Finite compositions give all interior and tangential derivatives with two further derivatives. At the boundary, the coefficient matrix of the pure second normal derivatives is invertible by the normal principal symbol in Lemma 4.2 and openness. The equations are quasilinear of second order in (G,w). Solving for these derivatives and differentiating successively gives all normal derivatives. This argument applies as well when smooth, locally defined variations of the input fields have just the stated weighted bounds at infinity.

The competitors below stay complete and one-ended by uniform equivalence and the fixed end. We use w only for solving (1). The physical second fundamental form stays zero, so both momentum data remain exactly zero. Whenever we prescribe R_g or R_g plus a compactly supported nonnegative increment, the scalar curvature remains integrable and the dominant energy condition holds. Signed changes supported where R_g > 0 are permitted if sufficiently small.

### 2.3. Derivation of the interior lapse and the boundary derivative

We give the multiplier argument to specify exactly which static hypotheses follow here. Define a smooth functional near g by

    J(G) = lim_{r→∞} [Flux_r(G) − ∫_{M_r} R_G dV_g],

where M_r is truncated at the coordinate sphere and Flux is the unnormalized ADM integral (limit 16πE). The volume element is fixed. In end coordinates subtract the Euclidean linearization ∂ᵢ∂ⱼGᵢⱼ − ∂ᵢ∂ᵢGⱼⱼ from the scalar curvature density relative to coordinate volume. Its integral cancels the outer flux up to a smooth flux term on a fixed inner sphere. The remainder consists of second derivatives times coefficients O(r^(−q)) and terms quadratic in first derivatives, with smooth bounded inverse metric factors. It and its variations in the weighted spaces are O(r^(−2−2q)), integrable since 2q > 1. This proves the required differentiability, even when the separate limits are unavailable.

Use (1) as coordinates for J, independent of w before changing coordinates. Denote the derivative in the scalar coordinate by ℓ and that in (γ,H) by b. For smooth directions in the other two groups of coordinates (auxiliary tensor and remaining boundary slots) the derivatives vanish. Indeed, varying just these coordinates fixes R and the prescribed boundary pair, and gives admissible variations of either sign. On this slice J differs from 16πE by a constant. Thus for smooth variations h of the metric, in the weighted class, with L = DR_g and B(G) = (Gᵀ,H_G),

    DJ_g(h) = ℓ(Lh) + b(DB_g h).                              (2)

Only smooth directions are needed, so no density assertion for a large Hölder space is involved. The scalar coordinate derivative ℓ is bounded on the weighted order-zero Hölder space.

For smooth compactly supported φ define

    U(φ) = ℓ(φ) + ∫_M φ dV_g.

This is the derivative of 16πE when varying just the scalar coordinate by φ. It is nonnegative on nonnegative tests and zero on tests supported in the open set R_g > 0, by the admissible one-sided and two-sided variations above. For h supported in the interior with compact support, the flux derivative vanishes, so (2) gives U(Lh) = 0. In the interior U therefore solves L∗U = 0 distributionally, where we identify functions with distributions using dV_g. Taking the trace gives 2ΔU + R_g U = 0. Elliptic regularity gives a smooth nonnegative function u there.

It is important that U does not vanish in the interior. Take h zero near S and equal to δ/r far out in the asymptotic chart, with a smooth cutoff, δ the Euclidean metric. The derivative of the flux is 8π, since the radial flux density is 2/r². The Euclidean scalar linearization vanishes there. Hence Lh is O(r^(−3−q)) with the corresponding scaled Hölder bound. Its compact interior cutoffs converge both in the target norm of ℓ and in L¹. Differentiating J and using (2) gives

    ℓ(Lh) + ∫_M Lh dV_g = 8π.

If U vanished in the interior, this would make the left side zero by cutoff approximation. The strong minimum principle now gives u > 0 throughout the connected interior. Since U vanishes on the open positive scalar curvature set, that set is empty. Thus

    R_g = 0,      Δ_g u = 0,      Hess_g u = u Ric_g.           (3)

The function extends smoothly to S. Along each inward collar geodesic solve the ordinary differential equation u″ = Ric_g(ν,ν)u backwards from a fixed interior level, with smoothly varying initial data. The trace is nonnegative. It cannot vanish on an entire open boundary patch where H is nonzero. Otherwise on that patch the tangential part of (3) gives A ν(u) = 0, forcing ν(u) = 0 there, contrary to positivity by the same ODE. In particular the trace is positive somewhere. We need neither strict positivity on all of S nor a separate normalization theorem at infinity.

To compute b, given any smooth pair (a,c), take a compactly supported h up to S with DB_g h = (a,c) and (Lh)|_S = 0. In geodesic coordinates s toward the end take h with tangential slots only. Prescribe hᵀ(0) = a and the trace of its first normal derivative to obtain c, since H = tr(γ⁻¹ ∂_s γ)/2. The trace of the second normal derivative enters Lh with coefficient −1 and can then set Lh to zero at S. Cut off in the collar. Since Lh vanishes on S it can be approximated by interior cutoffs in C^(0,α), with an error O(ε^(1−α)) across a collar of width ε, and also in L¹. This avoids assuming anything about a possible boundary functional in ℓ.

For this h, (2), zero flux derivative, and [An–Huang, equation (2.6)](https://arxiv.org/pdf/2609.28101) give

    b(a,c) = −∫_M u Lh dV_g
           = −∫_S [ ⟨uA − ν(u)γ, a⟩_γ + 2u c ] dσ_γ.          (4)

The sign uses the normal into the end. For nearby smooth data y varying just (γ,H) in (1), denote the resulting 16πE by f_g(y). This is a differentiable function of the pair, since R is fixed and J is smooth. Its derivative at the base pair x is b. If y also comes from a fill-in in the question, the constructed exterior is admissible for that fill-in. Section 2.1 implies

    16π m(y) ≤ f_g(y),             16π m(x) = f_g(x).           (5)

Here m(y) uses the full spacetime infimum. Only comparisons at data with attainment will be needed. In particular we never differentiate m.

## 3. Competing derivatives and a common collar

**Lemma 1.** Outside a meagre subset of D, any two such minimizers at the same data have identical b on all smooth directions.

Choose a countable base of open sets V bounded in C³ of smooth directions in the ambient Fréchet vector space (refine a countable base by C³ balls). If two derivatives differ, choose a direction on which the first is smaller, then rationals a < d strictly between them. There exist such a V about that direction and an integer n such that at the data x

    f₁(x+t v) ≤ 16πm(x) + a t,
    f₂(x−t v) ≤ 16πm(x) − d t                                 (6)

for every v in V and 0 < t < 1/n. The variations must be defined and satisfy all exterior conditions there, apart from the need for y itself to have a fill-in for (5). The uniform choice follows from differentiability in the boundary Hölder norms, the strict derivative margins, openness, and boundedness of V in those norms. The same C³ bound works for the possibly different exponents at the two exteriors.

Group the data satisfying (6) by V,a,d,n, allowing the witnessing exteriors to depend on x. Two members x,y of one group cannot satisfy y − x = t v as above. Applying (5) and the first inequality at x and the second at y would give

    16π(m(y) − m(x)) ≤ a t < d t ≤ 16π(m(y) − m(x)).

The forbidden differences form an open set accumulating at zero, so the exclusion holds also for the closure of the group. Its closure cannot contain an open set. This proves the lemma by countability. No uniform bound over all solutions or countable parametrization of exteriors is being assumed.

**Lemma 2.** Equal b implies a marked local isometry on a nonempty open collar patch. Each metric is analytic in the interior in suitable charts.

Indeed (4) tested first with c gives identical boundary lapse traces, then with a gives identical tensors uA − ν(u)γ. Taking their traces and using the same H yields identical ν(u). Where the common u is positive this recovers A. Such a patch exists by §2.3. On a sufficiently small collar there consider the Riemannian metrics

    gᵢ + uᵢ² dz²

with an extra interval coordinate z. They are Ricci-flat by (3) and the warped product Ricci formula. Their first and second fundamental forms on the common boundary patch are γ + u² dz² and A + u ν(u) dz². Apply the local boundary uniqueness theorem of [Anderson–Herzlich, Theorem 1.1 and the proof of Theorem 3.1](https://arxiv.org/pdf/0710.1305) to obtain an isometry equal to the given identification on this patch. It preserves the inward unit normals and their geodesics, which have constant z. Restricting to z = 0 gives the desired three-dimensional collar isometry.

Throughout the interior u is positive. The same Ricci-flat metrics are analytic in harmonic coordinates there. The slices z = constant are totally geodesic, hence analytic locally by their description using the ambient exponential map on a tangent plane. This gives interior analyticity of each gᵢ. Neither the given markings nor the metrics at S are presumed analytic.

## 4. Two generic properties of the marked pair

### 4.1. A boundary obstruction to continuation through a patch

**Lemma 3.** Outside a meagre subset of D, no nonempty open patch of S can be smoothly immersed in a real analytic Riemannian three-manifold with induced metric γ and mean curvature H for some choice of normal.

The immersion is allowed to be nonanalytic. The reason for the obstruction is a derivative estimate for prescribed mean curvature followed by the Gauss equation.

Choose countably many coordinate disks D₀ with compact closures forming a basis on S. For each disk and positive integer N, consider the set of pairs admitting on that disk a smooth immersion X into a coordinate cube (−1,1)³ with a smooth ambient metric b there, inducing the pair. Impose the bounds

    ‖X‖_C² ≤ N,        N⁻¹ I ≤ b ≤ N I,
    sup |∂^j b| ≤ N^(j+1) j!             for every order j ≥ 0.    (7)

We can require the image to lie in the half-size cube. Every immersion in the lemma falls into such a set after shrinking the source patch and choosing and rescaling a relatively compact analytic chart. Analytic functions have these factorial derivative bounds on smaller compact cubes by convergence of their local power series.

Fix a smaller disk D₁ compactly contained in D₀ and 0 < α < 1. On such a set, for any integer k ≥ 1, upper bounds for

    ‖γ‖_C^(k+1,α),     ‖γ⁻¹‖_C⁰,     ‖H‖_C^(k,α)               (8)

on D₀ imply a bound for ‖K_γ‖_C^k on D₁ depending only on these bounds, k, α, the disks and N. Here K_γ is Gauss curvature. To see this, the coordinate immersion satisfies

    Δ_γ X^i = −H ν^i − γ^{ab} Γ^i_{jl}(b)(X) ∂_a X^j ∂_b X^l.  (9)

The unit normal is a smooth function of b(X) and the two first derivatives, up to a constant sign on the disk. Its denominator stays uniformly away from zero by the induced metric and (7)–(8). Start with the C² bound on X, hence a C^(1,α) bound. Interior Schauder estimates for (9) give a C^(2,α) bound on a smaller disk. Inductively, a C^(j+1,α) bound on X bounds the right side in C^(j,α) for j ≤ k. The coefficients, including the first order coefficients of Δ_γ, have these bounds by (8). Using nested disks gives X bounded in C^(k+2,α) on D₁. Now K_γ is the ambient sectional curvature of the tangent plane plus det(γ⁻¹A). The latter uses at most second derivatives of X and first derivatives of b. This proves the asserted estimate, with no sign condition on A.

Suppose the closure of one of the sets (7) contains a smooth open neighborhood of some (γ,H). A smaller neighborhood can be imposed by finitely many C^j bounds, say through order p. Choose k > p and α < β < 1. Near an interior point of D₁ with first coordinate x¹ = 0, use a cutoff χ supported in D₁ and identically one near the point. Keep H fixed and replace γ by exp(2w_λ)γ with

    w_λ = λ^(−k−1−β) χ cos(λ x¹ − kπ/2).

As λ tends to infinity this tends to zero in C^(k+1,α) for the conformal exponent, so the new pairs stay in the neighborhood and (8) is uniformly bounded. Yet the curvature formula

    K_{exp(2w)γ} = exp(−2w)(K_γ − Δ_γ w)

gives an unbounded derivative of order k in the first coordinate at the point. The leading term is γ^{11} λ^(1−β) and all terms with at most k+1 derivatives on w are bounded. For each such pair in the closure one can take a smoothly converging sequence from (7). Its bounds (8) are eventually at most a common enlarged bound, independent of λ. The estimate just proved therefore passes to each pair with the same constant, a contradiction. Countability proves Lemma 3.

### 4.2. No ambiguity of local markings

**Lemma 4.** For a residual subset of D the map

    I(p) = (H, Δ_γ H, Δ_γ² H, Δ_γ³ H, Δ_γ⁴ H)(p)

is injective. In particular every isometry between open subsets of S preserving H fixes every point of its domain.

Fix an auxiliary distance on S inducing its topology. For pairs of points at distance at least 1/n, separation by I is an open condition by compactness. To see density keep γ fixed. At each distinct pair p,r we can vary H by five smooth functions supported near p away from r so as to vary I(p) − I(r) surjectively. Use cutoff powers of one centered coordinate of degrees 0,2,4,6,8. The evaluation matrix is triangular with diagonal entries (2j)! times (γ^{11}(p))^j for j = 0,…,4. Surjectivity persists locally in p,r. A finite cover of the compact set of pairs thus supplies a single finite-dimensional perturbation space of dimension l giving surjectivity over an open neighborhood of that set away from the diagonal. The zero locus of the difference map in this neighborhood times the parameter space has dimension 4 + l − 5 = l − 1. Its projection has measure zero by Sard's theorem. Arbitrarily small perturbations therefore suffice. Intersecting these open dense sets over n proves the claim. This also separates distinct components.

## 5. From a local isometry to a global marked one

**Lemma 5.** Let two connected smooth Riemannian manifolds be complete as length spaces including their compact nonempty boundaries, and analytic in the interior. Suppose their common marked pair satisfies the conclusions of Lemmas 3 and 4. If there exists even one interior local isometry germ between them, there is a global marked isometry.

Write ρᵢ for distance to the full boundary of Mᵢ. First observe that a local isometry germ can be continued uniquely along any given piecewise smooth path as long as source and image stay in compact interior sets. Indeed, use normal balls and the expression

    exp_y ∘ D ∘ exp_x⁻¹,

where D is the isometric differential of the germ at x with image y. On any common sufficiently small normal radius this is an isometry by the analytic identity theorem applied to the metric tensors, since they agree near the center. The radii have a positive lower bound on compact interior sets. This construction also gives uniqueness along the chosen path, by overlapping neighborhoods. At a finite endpoint, a finite-length image has a limit by completeness, so the only obstruction with source remaining interior is a target boundary limit. We use here that the complete locally compact length spaces are proper.

**Distance preservation.** For every such germ sending x to y one has ρ₁(x) = ρ₂(y). Suppose, for instance, ρ₂(y) < ρ₁(x). Continue the inverse germ from y along a shortest geodesic to its boundary, of length ρ₂(y). Such a segment exists by properness and compactness of the boundary, is interior before the endpoint and hits orthogonally by first variation. Its image cannot reach the first boundary, since its entire length is strictly less than ρ₁(x). Thus continuation exists before the endpoint and the image tends to an interior point of M₁.

Here is the detail turning this single contact into an open patch. Extend the smooth metric near the terminal boundary point of M₂ smoothly across the boundary in a chart, solely to use exponential coordinates. Take a center on the segment sufficiently close to the endpoint that the terminal segment lies inside a normal ball of the extended metric, and that the corresponding image ball lies in a normal neighborhood in the interior of M₁. Uniform positive radii near the two limiting points allow this choice. The exponential formula at that center defines a smooth local diffeomorphism up to and past the terminal point. In the interior it is analytic wherever the radial segments stay interior, using the original analytic metrics there. The open set of tangent vectors in the ball whose entire radial segments stay interior is star-shaped and contains zero. The pullbacks agree on it by the analytic identity theorem. Transversality of the terminal segment to the boundary implies that nearby directions have smoothly varying first hitting times. In fact the segment away from the hit stays a positive distance inside, and a defining function is strictly monotone near the hit. Thus the exponential formula agrees with an isometry on the interior side of a whole open boundary patch. By smoothness it induces the same metric and second fundamental form there with the transported normal. This realizes the pair on a patch in the analytic interior of M₁, contradicting Lemma 3. Reversing the roles gives distance equality.

**Independence of paths.** Along any compact piecewise smooth interior path in M₁, ρ₁ has a positive lower bound. All continued image points have the same lower bound for ρ₂ and lie within a bounded distance of the starting image. They stay in a compact interior set, so continuation works along the entire path. The same applies to inverse germs.

Take thin uniform normal collars on both sides with the same width. Any germ in such a collar preserves ρ and hence its gradient. In normal coordinates it has the local form (p,s) ↦ (ψ(p),s), since it intertwines the unit gradient flows. Continue it down the normal segment to every positive smaller height. On any compact subsegment the same projected germ ψ persists by a finite chain of overlapping flow boxes. To see that it is a boundary isometry on an **open** set, start with a small product patch on which the original formula holds. For each p in that patch continue down its own normal line. On that line the projected germ at every positive smaller height equals the original germ at p. Consequently ψ pulls back the target level metrics to the source level metrics at every p of the original patch for all these heights. Taking the limit and the first normal derivative at zero gives ψ∗γ = γ and ψ∗H = H in the markings. By Lemma 4, ψ is the identity.

There is therefore only one possible germ at a collar point. Two germs at any interior point can be continued along the same path to a collar point. They agree there and hence agree back at the start by uniqueness along the reverse path. Connectedness of the interiors now gives a single global local isometry by continuation of the given germ. Applying the argument to its inverse gives the inverse global map, as the compositions agree with the identity on a germ and hence everywhere. The collar formula extends it smoothly with the given markings on **every** boundary component. This proves Lemma 5 without a fundamental group restriction.

## 6. Conclusion and the space of fill-ins

Remove the exceptional sets from §2.2 and Lemmas 1, 3 and 4, taking closures of the countably many nowhere dense pieces. What remains is dense by the Baire theorem. For a pair there, actual attainment gives the two comparisons (5). Lemmas 1 and 2 supply a local isometry, and Lemma 5 makes it global and marked.

For a fixed Ω the map from smooth metrics to the boundary pair is continuous and locally open on the open set R > 0. In a fixed normal collar of a base metric ds² + γ_s, s increasing out of Ω to zero, prescribe the new endpoint metric η and target mean curvature h. Set the new endpoint derivative to

    T = γ′₀ + (h − tr_η(γ′₀)/2) η.

It has half-trace h in dimension two. Add the cutoff of (η − γ₀) + s(T − γ′₀) to γ_s with cutoff one near zero. This is a continuous local section through the base metric and preserves strict scalar positivity for small changes. Moreover R > 0 is dense among R ≥ 0 metrics. Solve −Δv = 1 with zero Dirichlet data on Ω, and replace g₀ by (1+εv)⁴ g₀. Its scalar curvature is

    (1+εv)^(−5) [8ε + R_{g₀}(1+εv)] > 0

for small positive ε. The metrics converge smoothly. Thus every open dense condition used above pulls back to an open dense condition in the relative R ≥ 0 space. This space is Baire as a relatively closed subset of the smooth metric space, which is completely metrizable. The same reasoning shows that the pairs with a strictly positive scalar curvature fill-in form an open subset of D dense in the fillable pairs. Intersecting our residual set with the fillable pairs is therefore relatively residual and dense. This proves the stated transfer and completes the proof.

There are also nonempty open sets of pairs having both fill-ins and admissible exteriors. For example, take a cap of radius θ in the unit round three-sphere with 0 < θ < π/2. Its scalar curvature is 6, its boundary area radius is a = sin θ and H = 2 cos θ / a. Take the Schwarzschild metric

    dr²/(1 − 2M/r) + r² σ,     r ≥ a,     M = a³/2,

where σ is the unit round metric. It is scalar-flat and its boundary mean curvature is 2√(1 − 2M/a)/a = H. No closed immersed minimal surface is possible, since at a maximum of r on such a surface the trace of the ambient Hessian on the tangent plane is 2(1 − 2M/r)/r > 0. Now use the local section on the cap, and (1) with R fixed and N1 openness on the exterior. Thus the generic theorem applies densely even within an open set where both sides are realizable. This example does not assert that the perturbed exteriors attain the infimum.

## 7. Scope checks

- The proof varies the data to compare different points in a function space. At every comparison the test exterior matches **all four** data of the receiving problem. No strict inequality in H or change to the horizon rule is used.
- Without the two global attainments there need be no equality in (5), so the argument does not select among arbitrary stationary or static solutions. A local uniqueness neighborhood around one known solution need not contain the second.
- Local analytic continuation alone would not suffice. Two Euclidean exteriors of pairs of disjoint balls with different center separations are locally isometric, but the distance between boundary components is different. They fail the obstruction in Lemma 3. Taking two disjoint balls as the fill-in would also violate the connectedness convention. This is a test of the continuation argument, not a counterexample to PC-14125.
- [PC-6437](https://openrsi.foundation/openrsi-physics/commons/p/PC-006437/) concerns static **nonattainment** for data of noninjective Euclidean immersions. Those data have local immersions in analytic Euclidean space and are deliberately outside Lemma 3. Neither nonattainment nor uniqueness in that special family is inferred.
