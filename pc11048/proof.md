# Global comparison at negative Schwarzschild data with a marked, possibly nonround seam

## 1. Result and conventions

Use the exact boundary data of [PC-11048](https://openrsi.foundation/openrsi-physics/commons/p/PC-011048/). The normal points into the exterior, A(X,Y) = g(∇_X ν,Y), and H = tr A. Write AF for connected complete three-manifolds with one asymptotically flat end and compact boundary, smooth up to that boundary. In end coordinates require

    g − δ = O₂(|x|^(−q)),    q > 1/2,    R_g integrable.

The subscript counts derivatives, each gaining one inverse power. We can decrease q so q < 1. Use Δ = div grad. The mass is the limit of

    m(r) = (16π)⁻¹ ∫_{|x|=r} (∂ⱼgᵢⱼ − ∂ᵢgⱼⱼ) xⁱ/r dS_δ .

All comparisons below allow **every** such competitor with R_g ≥ 0 and the exact marked metric and H, including competitors with horizons. No outward area inequality is imposed. The reference passes the actual no-horizon test. In particular the conclusions apply when competitors are required to pass that test. No compact fill-in of nonnegative scalar curvature is assumed in the card.

Fix a > 0. In Euclidean coordinates with ρ = |x| put

    G₀ = (1 − a/ρ)⁴ δ,    ρ > a,    m₀ = −2a .

Let i₀ be any smooth embedding of the marked two-sphere enclosing the closed ball of radius a, with strictly positive H in G₀ toward infinity. Use its induced data. Denote the closed outside by E₀. The singular sphere is disjoint from the candidate E₀.

**Theorem 1.** E₀ realizes the unique global minimum −2a against all competitors in which every closed embedded two-sided surface of positive Euler characteristic separates (apply this condition to connected surfaces in the interior). In the orientable case it suffices that every embedded two-sphere separates. This includes the standard exterior of a ball, as in [Anderson–Jauregui, p. 2](https://arxiv.org/pdf/1611.08755). Equality gives an isometry E₀ → E with F ∘ i₀ = i, the prescribed marking of the competitor.

More precisely, for **any** competitor, including arbitrary topology, we construct a nonsingular metric h with a possible Lipschitz corner and a capacitary function u. Write χ(t) for the total Euler characteristic of its regular level t. If the competitor is not marked-isometric to E₀, then

    m_ADM(g) + 2a > −(a/2) ∫₀¹ W(t) [χ(t) − 2]₊ dt,             (1)
    W(t) = ((1−t)⁻² − 1)/2 .

Consequently a distinct competitor tying or beating E₀ needs regular levels with χ > 2 on a set of positive measure. For orientable E this requires at least two nonseparating spherical components on each such level. This gives a comparison even when the topology permits nonseparating spheres.

**Theorem 2.** A competitor beating E₀, or tying it without the marked isometry, would give a **strict violation**, in the same topology, of the smooth single regular zero area singularity mass inequality (11) below. This implication uses no topology hypothesis and needs no rigidity assertion for singularities. It is a separate reduction. We do not claim a proof of (11) in unrestricted topology.

The card does not explicitly fix topology. A marked isometry here need not preserve a chosen coordinate frame at infinity. The first theorem supplies unconditional global attainment and uniqueness in the indicated class, and a necessary obstruction to failure in the full class. It would be incorrect to infer the topology hypothesis from the excluded separating immersed spheres. The second theorem gives an additional inequality sufficient for the broader conclusion for these data. Neither theorem classifies general data or asserts uniqueness among all static critical points.

### Reference and examples

The reference is smooth, complete as a metric space including its boundary, and AF. The scalar curvature law R_{v⁴k} = v⁻⁵(−8Δ_k v + R_k v) gives R = 0. The ADM flux of (1 − a/ρ)⁴δ gives −2a. Its area coordinate r = ρ(1−a/ρ)² gives

    G₀ = dr² / (1+4a/r) + r² σ,    N₀ = (1+4a/r)^(1/2),

where σ is the unit round metric. In radial length s we have r′ = N₀, r″ = −2a/r². The Ricci eigenvalues are 4a/r³ radially and −2a/r³ tangentially, giving Hess N₀ = N₀ Ric and ΔN₀ = 0. At a maximum of r on a closed minimal immersion the tangential trace of Hess r is 2(r′)²/r > 0, impossible. This includes immersed spheres irrespective of stability or separation.

For an explicit family take Euclidean spheres of radius b centered at distance d from the origin with 0 < d < b−a. The Euclidean outward derivative of 1−a/ρ is positive on them. The mean curvature law

    H_{v⁴k} = v⁻² (H_k + 4 ∂ν log v)

gives strict positivity. At the nearest and farthest points, of radii b−d and b+d, respectively, H equals

    2ρ² / (b(ρ−a)²) + 4aρ / (ρ−a)³ ,

strictly decreasing with ρ. The intrinsic metric is nonround too. For z the direction cosine from the center along the displacement, ρ² = b²+d²+2bdz. Its conformal factor relative to σ is b²(1−a/ρ)⁴. Were the curvature constant, the reciprocal square root of this factor would be affine in z by the round sphere conformal group (a round metric in this conformal class is a scaled Möbius pullback). But ρ²/(b(ρ−a)²) has positive second derivative in z, by strict decrease and convexity in ρ and concavity of ρ(z). Taking d down to zero gives round CMC data with rH/2 > 1. The construction also allows arbitrary small smooth perturbations of the embedding preserving enclosure and H > 0.

## 2. A regular metric with prescribed capacity flux

Glue the annulus from S = {ρ = a} to the image of i₀ to E along the given marking. Initially use G₀ on the open annulus and g outside, writing G for the result away from S. The annulus is a product topologically by smooth Schoenflies and the annulus theorem. In signed distance from the joining surface Γ this is a Lipschitz metric ds² + γ_s with matching γ and tr(γ⁻¹γ′)/2 at zero. The second fundamental forms can differ. This auxiliary space X retains the topology of E, with S as boundary.

Choose ψ positive away from S, equal to 1−a/ρ near S and 1 well before Γ and thereafter, smoothly interpolated within the model. Set

    k = ψ⁻⁴ G,    V = 8 Δ_k ψ / ψ,    P = −8Δ_k + V .

Here k is Euclidean near S and V extends by zero there, smooth and supported away from S and Γ. We have Pψ = 0 and Q = R_k − V = ψ⁴ R_G ≥ 0 on the smooth pieces. The matching H kills the singular scalar term −2[H] at Γ.

There is a unique positive solution of

    Pw = 0,     w|S = 1,     w → 1 at infinity                    (2)

with w−1 of finite Dirichlet energy and in L⁶. For details, on the completion of compactly supported interior test functions in the gradient norm the form of P is coercive. The AF Sobolev inequality ‖v‖₆ ≤ C‖dv‖₂ follows from the Euclidean end inequality with a cutoff and compact Poincaré with zero boundary trace at S. For test functions integration by parts gives

    ∫ (8|dv|² + Vv²) = 8 ∫ ψ² |d(v/ψ)|² .

This gives nonnegativity by density. A zero of the form must be proportional to ψ by localization of the right side and cannot be nonzero in L⁶. If unit-gradient-norm functions had form tending to zero, a weak limit would have nonpositive form by local compactness on the support of V, hence would vanish. Then the potential integrals would tend to zero, a contradiction. Solve for w−1 by the coercive form theorem. Testing against the negative part and applying interior Harnack gives positivity. Across the seam, uniformly Lipschitz metric coefficients give local W^{2,p} regularity for 1 < p < ∞ (first W^{2,2} by difference quotients, then bootstrap in nondivergence form). Thus w is C¹ with locally Hölder first derivatives. It is smooth on each side up to the seam by tangential differentiation of the equation and recovery of normal derivatives in collar coordinates.

Here and below a finite-energy L⁶ correction harmonic on the end tends uniformly to zero by rescaled local estimates. It has expansion c/|x| + O₂(|x|^(−1−q)) after decreasing q if needed. To see this, comparison with |x|^(−β) for β < 1 close to one gives O(|x|^(−β)). Rescaled elliptic estimates give the corresponding first two derivatives with scaled Hölder bounds. The Euclidean Laplacian of the correction cut off onto the end is O(|x|^(−2−β−q)), with scaled Hölder control. For β+q > 1 its Newtonian potential is a monopole plus O(|x|^(−β−q)) by splitting at |x|/2, expanding the kernel on the inner ball and integrating the outer part directly. The decaying entire harmonic difference vanishes. This improves β to 1 for the original correction, so repeating gives the stated remainder, with derivatives by rescaling. This argument uses only two metric derivatives.

Define

    h = w⁴ k,    u = ψ/w,    G = u⁴ h .

Then Δ_h u = 0 by the quotient identity, u = 0 on S and u → 1 at infinity. Also 0 < u < 1 in the interior, R_h = w⁻⁴ Q on each side, h|TS = a²σ and |du|_h = 1/a on S. The harmonic flux is 4πa, also across Γ by the weak equation. Near infinity ψ = 1 and w is harmonic for g, so the expansion just proved for w and the flux determine the leading term of u. Consequently

    u = 1 − a/|x| + O₂(|x|^(−1−q)),    m(h) = m(g)+2a .         (3)

The mass transformation follows by substituting G = u⁴h into the flux. In particular the transformed problem has a fixed flux even for a highly nonspherical seam. We next prove the required comparison including rigidity at that seam.

## 3. A weighted level-set estimate

The smooth calculation uses [Miao, §§2–3, Appendix A](https://arxiv.org/pdf/2207.03467). We keep the Euler term, allow a signed scalar error in a compact set and supply the limit at infinity with two derivatives. In particular we avoid the extra hypothesis in his Remark 3.2.

First suppose h is smooth with u as in (3), harmonic, and with the same inner data as above. Let f = |du|_h. On regular levels Σ_t orient the normal toward increasing u. Use H and A for their mean curvature and second fundamental form and A° for the trace-free part. Write

    I(t) = ∫_{Σ_t} f²,       J(t) = ∫_{Σ_t} Hf,
    B(t) = 4π/(1−t) − I(t)/(1−t)³,
    Ψ(t) = 4π(1−t) + J(t) − 3I(t)/(1−t),
    D = |A°|²/2 + |∇_Σ log f|² + (3/4)(H − 2f/(1−u))² .

Surface measures here are induced by h. On compact subintervals of [0,1) we have I′ = −J in the integral sense by integrating div(f∇u) between regular values and using coarea. Thus B is locally absolutely continuous (using the continuous representative) with B′ = Ψ/(1−t)³ almost everywhere.

For regular l < b < 1 the integrated Bochner inequality gives

    J(l) − J(b) ≥ ∫_l^b [ ∫_{Σ_t} (|Hess u|²/f² + R_h)/2
                            − 2πχ(t) ] dt .                    (4)

Here is a justification covering disconnected levels and critical points. Integrate Δ(f²+ε²)^(1/2) on the slab. By Bochner and |df| ≤ |Hess u| off the critical set, the integrand is bounded below by −C f on this compact set. At a regular point the limit is

    Δf = (|Hess u|²/f² + R_h − 2K_Σ) f/2 ,

by the Gauss equation, harmonicity and the normal-tangent decomposition of Hess u. The normal derivative of f along ∇u/f is −Hf. Fatou, coarea and Gauss–Bonnet give (4). For integrability, on the regular set the absolute curvature term |K_Σ| f is bounded by C f + C |Hess u|²/f. The latter quotient is locally integrable by the same Bochner regularization since |df|² ≤ (2/3)|Hess u|² for a trace-free symmetric Hessian in dimension three. This follows by taking the first basis vector along ∇u and bounding the two remaining diagonal squares by half the first diagonal square. Thus (4) needs neither a sign assumption on R_h nor an assumption on connectedness. It agrees with Miao (3.4).

Since |Hess u|²/f² = |A°|² + 3H²/2 + 2|∇_Σ log f|², completing the square with I′ = −J gives

    Ψ(l) − Ψ(b) ≥ ∫_l^b [ 2π(2−χ(t)) + ∫_{Σ_t}(D + R_h/2) ] dt .   (5)

### The end term

Put s = |x| in the AF chart, h = δ + e, n = x/s, and let brackets denote unit-sphere averages. Set

    p(s) = ⟨tr_δ e − e(n,n)⟩/2,     b₀(s) = ⟨e(n,n)⟩,
    1−u = a/s + v .

By (3), large levels are radial graphs and Ψ → 0 since f = O(s⁻²), H = O(s⁻¹) there. The coordinate ADM flux of h is exactly

    m_h(s) = −s² p′(s)/2 + s(b₀(s)−p(s))/2 .

Indeed the average radial divergence of e is b₀′ + (2b₀−2p)/s, the tangential divergence integrating to zero. Expanding the constant flux of u through coordinate spheres gives

    ⟨v⟩′ = a(p−b₀/2)/s² + O(s^(−2−2q))
          = −(a/2)(p/s)′ − a m_h(s)/s³ + O(s^(−2−2q)) .

In the first equality the radial inverse metric times volume factor is 1 + tr e/2 − e(n,n) to first order. Mixed terms with derivatives of v are quadratic errors. On the level t = 1−a/r the coordinate radius is r + r²v(r,·)/a + O(r^(1−2q)), with the same error order for angular first derivatives by the implicit equation. Its area L satisfies

    L/(4πr²) = 1 + p(r) + 2r⟨v⟩/a + O(r^(−2q))
              = 1 + 2r ∫_r^∞ m_h(s)/s³ ds + O(r^(−2q))
              = 1 + m(h)/r + o(r⁻¹) .

The flux of f on that level is 4πa and f = a/r² + O(r^(−2−q)) uniformly. Integrating its variance gives I = (4πa)²/L + O(r^(−2−2q)). Therefore

    B(0) = 0,      lim_{t→1} B(t) = 4π m(h)/a .                 (6)

This derivation does not differentiate the level mean curvature at infinity.

### Integration and topology

For a regular value in (0,1), the lower and upper open sets are each connected. Each lower component must reach the connected inner collar by the maximum principle, and each upper component must reach the single end. If the level has k ≥ 2 components, every one is nonseparating, since paths can use another component to go between the two sides. Moreover k−1 ≤ b₁(X). Indeed for each of the first k−1 components one can cross it and return through the last, joining endpoints within each side. The signed intersection numbers against the first k−1 cooriented components give the coordinate vectors. This argument uses real first homology and also works on a nonorientable ambient manifold. The number b₁(X) is finite because X is a compact core with a product end. In particular [χ−2]₊ ≤ 2b₁(X), and it vanishes near infinity. A two-sided embedded surface here can equivalently be taken smooth by a small isotopy.

Let b increase to 1 in (5) and integrate in l with weight (1−l)⁻³, using (6). The negative terms have finite weighted integral since the negative scalar part is compactly supported away from infinity and the Euler surplus is bounded and vanishes on high levels. Tonelli on the remaining terms gives

    4π m(h)/a + 2π ∫₀¹ W(t)[χ(t)−2]₊ dt
       ≥ ∫_{du≠0} W(u) f (D + R_h/2) dV_h .                  (7)

We discarded the nonnegative Euler deficit. The weight is ∫₀ᵗ (1−l)⁻³ dl. In particular disconnected levels of sufficiently large genus do not weaken the bound.

## 4. Passage across the corner and marked rigidity

Use k from §2. In the Gaussian collar replace γ_s by its convolution in s with an even smooth mollifier of radius ε, using the convolution on |s| ≤ ε and cutting it off to the original between ε and 2ε. Denote the result by k_ε. The metrics converge uniformly, are uniformly Lipschitz on compact sets and converge smoothly off Γ. The scalar curvatures are bounded uniformly on the shrinking collar. In fact

    R = R_{γ_s} − |A|² − H² − 2∂_s H,     H = tr(γ⁻¹γ′)/2 .

Only the term with γ″ can be singular. Its convolution includes the jump of γ′ times the mollifier. The trace of that jump against γ₀⁻¹ vanishes, and the new inverse differs by O(ε) on its support. In the cutoff strips the convolution differs from the original by O(ε²) in value and O(ε) in first derivative, sufficient for the second derivative bound there. All tangential derivatives needed for R_{γ_s} are bounded.

The same ψ solves P_ε ψ = 0 for P_ε = −8Δ_{k_ε}+V since ψ = 1 on the surgery region. Solve (2) for w_ε. Coercivity is uniform by convergence of the forms in operator norm on the gradient space. The corrections converge in energy, locally in C¹ by the uniform interior estimates in §2 and compactness, and smoothly off Γ. Dirichlet estimates apply near S where the coefficients are unchanged. On the common end the expansion estimates are uniform by the fixed coefficients and bounded data on a fixed large sphere. Thus

    h_ε = w_ε⁴ k_ε,       u_ε = ψ/w_ε

have exactly the boundary flux and mass in (3). The scalar curvature is nonnegative outside the shrinking strip and bounded within it. In particular (7) is applicable even though the approximants need not be Bartnik competitors.

For almost every t the level of u is regular. Apply Sard on each open side and to the smooth trace on Γ, using C¹ matching. For each such value, C¹ convergence in a compact band gives isotopic levels for u_ε and u, by representing them as graphs along a smooth vector field transverse to the level. No components escape by the uniform end estimates. The bound 2b₁(X) and uniform spherical high levels permit dominated convergence for the surplus in (7). The negative scalar error tends to zero by its uniform bound, the strip volume and uniform bounds on W(u_ε) and |du_ε| there. Fatou on the open regular parts away from Γ proves (7) for h, integrating on those parts. This establishes the weak form of (1).

If the left side of (7) vanishes then D = 0 at every regular point off Γ. The Hessian decomposition gives

    Hess_h u = (f² h − 3 du ⊗ du)/(1−u).                       (8)

At an interior critical point off Γ this follows by continuity or local constancy. It holds weakly across Γ since du is continuous and u is locally W^{2,p}. In particular

    d(f²/(1−u)⁴) = 0,       f = (1−u)²/a

by connectedness and the boundary value. For the global coordinate y = a/(1−u) we get

    |dy|_h = 1,      Hess_h y = (h − dy ⊗ dy)/y .               (9)

The right side of (8) and the Christoffel symbols are locally bounded, so ∇_h y is locally Lipschitz. Its integral curves map S × [a,∞) bijectively onto X using y as parameter. Indeed y is proper by (3), has no critical point, and decreases at unit speed on backward curves until they reach S. On each compact slab the flow and its inverse are Lipschitz. The pullback metric along this flow is

    dy² + (y/a)² h|TS = dy² + y²σ .

For clarity at the seam, in flow coordinates the tangential metric differentiates to twice the tangential Hessian in (9) almost everywhere. This follows by differentiating the integral equation of the Lipschitz flow in its initial point, using Fubini and the a.e. chain rule. The preimage of Γ has volume zero by local bi-Lipschitzness. The tangential derivatives of the flow solve a bounded linear ODE along almost every curve and have the initial tangential identity, giving the displayed formula a.e. A locally bi-Lipschitz map preserving continuous metrics a.e. preserves length distance. On small coordinate balls compare both metrics to their constant central values within factors 1±ε, apply the essential derivative bound to the map and its inverse by integration on almost every parallel segment and continuity, then subdivide paths and let ε decrease to zero. This also gives the boundary statement by continuity.

Thus G = (1−a/y)⁴ h is globally the model off S. To check the marking, identify the angular sphere at S by the original Euclidean directions in the attached annulus. Near S the resulting isometry of G into G₀ preserves the model radius, since |Ric|² = 24a²/r⁶ in area radius r, strictly monotone. Its angular map is independent of radius by the absence of radial cross terms and is the identity at S. It therefore agrees with the original model identification on an open collar. On the connected open attached annulus the two smooth local isometries agree throughout by uniqueness from value and differential, hence coincide up to Γ by continuity. Restricting the inverse global isometry to E₀ proves the marked assertion. Smoothness up to the boundary follows in inward normal collars from the smooth boundary identification and the normal geodesics.

This proves strictness in (1) for every inequivalent competitor. When every two-sided positive-Euler surface separates, no disconnected regular level can have positive total Euler characteristic. A connected one has χ ≤ 2. In the orientable case, if χ > 2 there must be at least two sphere components, each nonseparating. This completes Theorem 1.

## 5. A strict reduction for topologies left over

The argument in this section is independent of the level-set bound. It turns even a tied competitor with a different marking or geometry (meaning no isometry respects the marking) into a **strict** smooth inequality violation.

On X consider smooth metrics k′ up to S, Euclidean on a collar of the same S of radius a. Let z be smooth, positive in the interior, zero on S, with μ = ∂ν z > 0 there, harmonic near S and near infinity for k′, tending to 1 at infinity. Put

    ℳ(k′,z) = −(1/4) [(1/π) ∫_S μ^(4/3) dA_{k′}]^(3/2) .      (10)

The input that suffices, if valid in the topology in question, is

    m_ADM(z⁴ k′) ≥ ℳ(k′,z)                                    (11)

for smooth such resolutions with R_{z⁴ k′} nonnegative and integrable, and AF decay as above. This is the single regular zero area singularity (ZAS) inequality in [Robbins, Definition 2.9 and Theorem 4.6](https://arxiv.org/pdf/1008.1781). The inner end is a regular ZAS because z vanishes simply on the compact boundary, so nearby graphs converging in C¹ have area tending to zero in z⁴ k′. We need only (11) for resolutions exactly Euclidean near S and outside a compact set, with the singular metric harmonically flat at infinity. Section 5.4 below ensures the stronger falloff required by his Definition 2.1. We use **no** equality clause.

Robbins states the lower bound for a single regular ZAS. His Lemma 4.4 uses Geroch monotonicity. In [Huisken–Ilmanen, (5.24), pp. 408–409](https://pure.mpg.de/rest/items/item_152169/component/file_152168/content) the Euler term has a sign issue if χ > 2. Their §6 construction uses an exterior region, with the topology in Lemma 4.1. A connected starting sphere and the card's horizon exclusion do not provide that argument here. We therefore state the unrestricted implication explicitly as a reduction. [Bray–Jauregui, Theorem 31](https://arxiv.org/pdf/0909.0522) also has a conformal conjecture hypothesis and is not used as an unconditional rigidity theorem.

### 5.1. Variations and passage from the corner to smooth tests

Retain k, ψ, V, Q from §2. Take a smooth-in-parameter family k_t of continuous piecewise smooth metrics equal to k off a compact set away from S. Require the matching of H at Γ throughout the variation, in the same Gaussian gauge when the variation reaches Γ. Use k₀ = k. Keep Q fixed as a function on the two pieces. Solve

    P_t z_t = 0,   P_t = −8Δ_{k_t} + R_{k_t} − Q,
    z_t|S = 0,     z_t → 1 at infinity .

Then P₀ = P, z₀ = ψ. The potentials are compactly supported since V is, and only the smooth-side values are needed since H matches. Coercivity persists for small t by operator norm continuity and gives z_t−ψ in the gradient space. Differentiability there follows by differentiating the bounded inverse of the form operator and the compactly supported right hand side for the correction. Interior and boundary estimates give differentiability on the unchanged inner collar and of the outer flux, which can be measured at a fixed large sphere. Positivity follows by testing the negative part, Harnack and the boundary point lemma. On each side R_{z_t⁴ k_t} = z_t⁻⁴ Q ≥ 0. Q vanishes near S and the scalar curvature is integrable at infinity.

For each fixed small t smooth the corner of k_t as in §4. Replace Q within the shrinking strip by a bounded smooth nonnegative interpolation Q_ε, unchanged elsewhere (a smooth cutoff to zero in the middle suffices). Use the potential R_{k_{t,ε}}−Q_ε in the equation for z_{t,ε}. It differs from R_{k_t}−Q by a bounded term supported in a shrinking set. Its L^(3/2) norm of the difference tends to zero, which controls the form by Sobolev. The right hand sides for the corrections converge as well by the same compact support and the Lipschitz bound. Coercivity, local regularity and harmonicity on fixed inner and outer collars give convergence of both the normal derivatives at S and the ADM fluxes. Each smoothed test has nonnegative scalar curvature z_{t,ε}⁻⁴ Q_ε and meets all conditions of (11). No test here is required to preserve Bartnik data because these are **tests of (11)**.

Each smooth test has a coercive operator and compact potential. Section 5.4 shows that a strict violation can also be made harmonically flat at infinity. Consequently if (11) has no strict smooth violation on X, then

    F(t) = m_ADM(z_t⁴ k_t) − ℳ(k_t,z_t) ≥ 0

for all such families and small t of either sign. At t = 0 the inner derivative is 1/a, giving ℳ = −2a. Thus any cheaper competitor already gives a strict violation after smoothing. Assume now a tie, so F′(0) = 0.

### 5.2. The adjoint boundary values and the seam

Let η = ż₀ and put W₀ = 2w−ψ. Then PW₀ = 0 with boundary value 2 and limit 1. At μ = 1/a the derivative of −ℳ is (1/π) ∫_S ∂ν η. The mass derivative is −(1/(2π)) ∫_∞ ∂ᵣη, where the integral is limiting flux. Here the background k_t is unchanged at infinity. Green's identity gives

    16π F′(0) = ∫_X W₀ Pη dV_k
              = −∫_{X ∖ (Γ ∪ S)} N DR_G[b] dV_G,             (12)
    N = W₀/ψ = 2/u − 1 > 0,    b = ψ⁴ k̇₀ .

Indeed the outer normal at S for integration is −ν. The term with η times the outer derivative of W₀ goes to zero. Since ψ is fixed,

    P_t ψ = ψ⁵ R_{ψ⁴ k_t} − Qψ ,

so Pη = −ψ⁵ DR_G[b] on the pieces. The supports avoid S. In the common collar gauge ψ = 1 and the differentiated normal flux of z_t has matching traces, so no interface term arises in the first integral. Equivalently, differentiate the weak divergence equation. All integrals use densities, also for a nonorientable X.

Arbitrary variations supported in the open pieces give

    Hess_G N − (Δ_G N)G − N Ric_G = 0 .

Here DR_G[b] = div div b − Δ tr b − ⟨Ric,b⟩. Also Δ_G N = 0 by the quotient identity. In particular R_G = 0 on both sides.

To test the seam, prescribe an arbitrary symmetric trace-free tensor B on Γ. Vary γ_s on each side to have exactly the same area form for each s by taking

    γ_{s,t}(X,Y) = γ_s(exp(t L_s)X,Y)

with L_s self-adjoint and trace-free, compactly supported in the collar and L₀ = γ₀⁻¹B. Such a field is obtained by extending B, projecting to trace-free tensors for γ_s and raising an index, with a cutoff. The two perturbed metrics agree on Γ, and H = ∂_s log √det γ_s is unchanged on both sides. Thus b is tangential with identically zero trace there and on the collar. In integrating (12) by parts on each side the outward boundary term of ∫ N DR[b] reduces to N(div b)(ν_out) = −N⟨A_out,B⟩, since b(ν_out,·) = 0. The sum vanishes for every B. Positivity of N gives matching trace-free A. The trace already agrees.

Consequently G and N are C¹ across Γ in signed distance coordinates, using also the C¹ matching of w. They are smooth there. In detail, G + N² dθ² is Ricci-flat on both sides by the static equations. In the same Gaussian coordinate its tangential metric λ_s has matching value and first derivative. The tangential Ricci equation determines λ″ from λ, λ′ and tangential derivatives by the formula

    Ric^ambient_T = Ric_{λ_s} − ∂_s A − H A + 2 A λ_s⁻¹ A,     A = λ′/2 .

Successive differentiation matches every jet, proving the claim.

### 5.3. From the local static equations to the whole marked exterior

On the attached open annulus G = G₀. Its static lapse there must be a constant multiple of N₀. To see this on a full inner subannulus, the mixed static equation reads ∂_s ∂_A N = (r′/r) ∂_A N in the area coordinates of §1, hence N = c(s)+r(s)L(ω) with L of mean zero. The radial equation for the nonconstant part would require r″ L = (4a/r³) r L, impossible for a > 0 unless L vanishes. The tangential equation now reads (r′/r) N′ = −(2a/r³)N, giving N proportional to r′. Since ψ N tends to 2 on S and ψ N₀ tends to 2 there, the multiple is one.

Thus h = ((1+N)/2)⁴ G is Euclidean and u = 2/(1+N) = 1−a/ρ on the inner collar. Equation (8) holds on this open set. It propagates to the entire connected interior by analyticity. Indeed the smooth Ricci-flat metric G + N² dθ² is analytic in harmonic coordinates by [DeTurck–Kazdan, Theorem 5.2](https://www.numdam.org/item/10.24033/asens.1405.pdf). Use harmonic coordinates for the three-dimensional base metric N²G and append a local coordinate θ. To verify this, write J = √det G. The four-dimensional volume density is NJ and θ is harmonic, since the coefficients are independent of θ and the mixed entries vanish. For any θ-independent function f,

    Δ_{G + N² dθ²} f = (NJ)⁻¹ ∂ᵢ(NJ Gⁱʲ ∂ⱼ f)
                      = Δ_G f + ⟨d log N, df⟩_G
                      = N² Δ_{N²G} f .

Indeed N²G has volume density N³J and inverse N⁻²G⁻¹. This proves harmonicity of the appended chart. Hence the base components and N are analytic in these charts. We continue a tensor identity, without assuming that a local isometry continues globally. Equation (9) and the marked flow argument in §4 now give exactly that global isometry.

This contradicts a distinct tying exterior under the assumption of no strict smooth violation. Equivalently, for such an exterior some allowed variation has nonzero first derivative in (12), so one sign gives F < 0 and then a sufficiently close smooth test still has F < 0. The last step is to arrange the stronger end condition.

### 5.4. Matching the decay in the singularity comparison

For any strict smooth violation produced above, temporarily call its background j, positive factor z, nonnegative source Q and compact potential T = R_j − Q. Here (−8Δ_j + T)z = 0, z vanishes on S and tends to 1, and this operator is coercive with zero boundary values and decay. Choose a smooth radial cutoff ξ_L equal to 1 through radius L and 0 beyond 2L, scaled from a fixed smooth profile between 0 and 1. Interpolate the end by

    j_L = δ + ξ_L (j−δ),    Q_L = ξ_L Q,    T_L = R_{j_L} − Q_L ,

retaining all data inside. On L < |x| < 2L, T_L = O(L^(−2−q)), so its norms there in L^(3/2) and L^(6/5) are respectively O(L^(−q)) and O(L^(1/2−q)). Coercivity persists. Solve for z_L with the same Dirichlet values, using j_L and T_L. The gradient norm of z_L−z tends to zero by the form estimate. Indeed the metric error paired with dz tends to zero in L² and the new potential times bounded z tends to zero in L^(6/5). As before z_L is positive, and the inner derivatives converge. Its metric has scalar curvature z_L⁻⁴ Q_L and is harmonically flat outside 2L. In particular it meets Robbins' end estimates.

Integrating the equation and using the ADM conformal law gives

    m(z⁴ j) = m(j) − (1/(2π)) ∫_S ∂ν z − (1/(16π)) ∫_X T z dV_j

and the same identity for the cutoff data with m(j_L) = 0. On the new annulus one can replace z_L by 1 in the last integral with o(1) error by the L^(6/5) estimate and bounded L⁶ norm of z_L−1. The Q_L integral is o(1) by integrability. The integral of R_{j_L} there is −16π m(j) + o(1), since its Euclidean linearization is the divergence of the ADM integrand and the integrated quadratic and volume-form errors are O(L^(1−2q)). The outer flux is zero and the inner flux tends to 16π m(j). All remaining compact terms converge. Thus both masses in (11) converge to their pre-cutoff values and strict violation persists. This finishes Theorem 2.

## 6. Boundaries of the result

- The negative mass sign is essential to this construction. At a = 0 there is no inner sphere S of positive radius and the radial Ricci invariant no longer identifies the marking. For positive mass the model has a horizon in place of this regular zero area end. The comparison does not assert the analogous result there.
- The exact equality of mean curvatures is used in the bounded scalar smoothing and again in the trace-free variation. Equality of the full second fundamental forms was derived in §5 and was never imposed on competitors.
- The reference tests the boundary-data problem. It cannot be filled by an ordinary compact nonnegative-scalar-curvature interior with matching data in the orientable setting, since gluing would yield negative ADM mass with a Lipschitz seam of zero scalar jump, contradicting [Lee–LeFloch, Theorem 1.1](https://arxiv.org/pdf/1408.4431). The glued complete orientable three-manifold is spin, its C⁰ and weighted W^{1,3} regularity holds at any rate between 1/2 and q, and on the smooth end the generalized flux agrees with ADM (quadratic integrated errors O(r^(1−2q))). No conclusion for the restricted problem of fillable data follows.
- The scalar, flux and variation checks accompanying this proof test identities and examples. They do not verify the geometric inequalities or the elliptic arguments by machine.
