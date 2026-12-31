# A dimension gap for failure of Keplerian shear

**Partial result for [Physics Commons PC-4291](https://openrsi.foundation/openrsi-physics/commons/p/PC-004291/).**

## Theorem

Let X be a connected compact translation surface. Normalize area and angular measure to probabilities m and σ. Use the marked disk

    D = {Q real symmetric positive definite 2 by 2, det Q = 1}.

Write X_Q for the surface obtained by applying A to the charts, where AᵀA = Q and det A = 1. The choice up to a rotation has no effect. Let B(X) consist of Q where the unit-speed geodesic flow on X_Q fails the weak operator limit

    U_t f = f ∘ g_t   ⇀   E[f | I]       for every f in L², as real t → +∞.       (1)

Here I is the invariant sigma-algebra modulo null sets for that flow. Use Hausdorff dimension in smooth charts of D.

**For each unit-area stratum of genus at least two there exists γ > 0 such that, for Masur–Veech almost every X in it,**

    dim_H B(X) ≤ 1 − γ.                                                      (2)

One can take any positive γ below both 1 and the spectral exponent of Bufetov–Solomyak, Theorem 1.1, for that stratum. Use the minimum over components if needed. For each such X, on **every** immersed C¹ curve of shapes the exceptional parameters have dimension at most 1 − γ. This follows by a countable cover by locally bi-Lipschitz parameter intervals, using a coordinate with nonzero derivative. The curve may be chosen after X. For example one may fix any axes and vary the diagonal stretch with eigenvalues exp(s), exp(−s) of A.

The statement does not single out the undeformed metric or cover all base surfaces. The gain below one requires spectral size. It gives no fixed-source circle limit. The proof first gives a transfer bound on an arbitrary disk and then verifies its hypothesis on typical disks.

## 1. Invariants, changes of metric and a single spectral test

In the original coordinates let v(θ) = (cos θ, sin θ), and write F_θ^s for straight motion. For fixed θ the points on a separatrix reaching a cone in finite forward or backward time have area zero. Indeed each incoming or outgoing ray at a cone sweeps a countable union of finite length segments. Away from such orbits, translations in flow boxes give an invertible area-preserving flow. The flow is jointly measurable by continuation in the translation charts away from hits. Its Koopman operators are strongly continuous for each θ, by bounded convergence at time zero on continuous functions and density. The same argument applies on the product space and to each fixed change of metric.

The Kerckhoff–Masur–Smillie theorem gives ergodicity for σ-almost every θ on **each fixed X**. For an invariant L² function, take all rational times first, intersect the corresponding conull sets of angles by Fubini, then extend to real times on each such fiber by strong continuity. The function is therefore spatially constant on almost every fiber. Conversely the direction is conserved. Applying this also to indicator functions identifies I with the completed direction sigma-algebra modulo null sets. Hence

    P f(x,θ) = E[f | I](x,θ) = ∫ f(y,θ) dm(y).                              (3)

An exceptional periodic direction can have many additional invariants on its own. No conclusion for it is required.

Write q_Q(θ) = v(θ)ᵀQv(θ) and α = arg(A v(θ)). Differentiation of the argument by the oriented area determinant, and transport of unit velocity by A⁻¹, give

    dα/dθ = det(A v, A v′)/|A v|² = 1/q_Q(θ),
    A⁻¹ v(α) = v(θ)/√q_Q(θ),       s = t/√q_Q(θ).                            (4)

The point spaces are identified, area is unchanged and angular null sets are preserved in both directions. The pulled-back measure is dm dσ/q_Q. Multiplication by 1/√q_Q identifies its L² space unitarily with L²(dm dσ), commutes with P, and intertwines the flow with the fiber action at time s in (4). Thus in this fixed Hilbert space the angle has law σ for every Q. This explains why the Jacobian will not reappear in the spectral test.

Choose real Lipschitz functions h_j of mean zero and L² norm one, j ≥ 1, dense in the real unit sphere of the centered space. For each θ let ρ_{j,θ} be the positive spectral probability of h_j for F_θ, using the unitary spectral theorem with inner products linear in the first variable and e(u) = exp(2π i u). Define

    ⟨h_j ∘ F_θ^s, h_j⟩ = ∫ e(sλ) dρ_{j,θ}(λ),
    dν_j(θ,λ) = dσ(θ) dρ_{j,θ}(λ),       ν = Σ_j 2^(−j) ν_j.                 (5)

These are measurable kernels. For instance Fourier inversion proves measurability of integrals of smooth compactly supported frequency tests from the measurable correlations, then approximation and a monotone class argument give Borel tests. The zero-frequency projection is onto the invariant vectors. Thus ν gives no mass to λ = 0 by (3). All ν_j and ν have angular marginal σ.

For a finite measure τ define

    H_Q(θ,λ) = λ / √q_Q(θ),       I_τ(Q,t) = ∫ e(t H_Q) dτ.                  (6)

Then (1) on X_Q is equivalent to I_ν(Q,t) → 0. Necessity follows by applying (1) to the h_j in the common space and summing by dominated convergence. For sufficiency let E_Q be the spectral resolution of the flow on the centered space ker P. By (4)–(5) and uniqueness of Fourier transforms, the spectral measure of b(θ)h_j for bounded b is the pushforward of |b|² ν_j under H_Q. Let μ_Q be the pushforward of ν by H_Q. If μ_Q vanishes on a Borel set, E_Q of that set kills all these vectors, hence is zero by complex linear density. In particular every cross spectral measure is absolutely continuous with respect to μ_Q.

For any finite positive measure whose Fourier transform tends to zero at +∞, this property passes to all L¹ densities. Finite sums of exponentials are dense in that L¹ space, since any bounded annihilator would give a finite measure with identically zero Fourier transform. Each exponential shifts time by a fixed amount, and L¹ error controls the transform uniformly. This proves sufficiency on ker P. On the range of P the action is the identity. In particular the test handles the full L² correlation question, including angle-dependent observables.

## 2. Joint spectral size and the transfer bound

Use product distance in local angle-frequency coordinates. Suppose for some 1 ≤ d ≤ 2 each ν_j is carried by countably many measurable pieces whose restrictions τ satisfy, in those coordinates,

    τ(B(y,r)) ≤ C r^d       for 0 < r ≤ 1.                                  (7)

Constants may depend on the piece. One may disjointify the pieces, restrict to compact frequency bands away from zero and split into short angular arcs. These operations preserve the bound and the domination of the angular marginal by σ. We claim

    dim_H B(X) ≤ 2 − d.                                                       (8)

It suffices to show I_τ(Q,t) → 0 off such an exceptional set for each piece. Countable unions preserve the bound, and the discarded tail of the weighted sum is uniformly bounded by its mass. For d = 1 the angular marginal alone gives (7). The gain in (2) comes from d > 1.

For a quantitative version on a single piece and any b ≥ 0, the set of Q where |I_τ(Q,t)| ≥ t^(−b) for arbitrarily large real t has dimension at most 2 − d + 6b. Only the fixed positive threshold version will be needed in (8). Constants and rates on individual pieces need not survive the summation.

Fix a compact patch in D, a dyadic T ≥ 2 and T ≤ t ≤ 2T. Introduce three coordinates z by

    Z(z) = [[z₃+z₁, z₂], [z₂, z₃−z₁]] = (T/t)² Q,
    w(θ) = (cos 2θ, sin 2θ, 1),        π(z) = Z(z)/√det Z(z).
    vᵀZ(z)v = z · w(θ),       t H_Q(θ,λ) = T φ(z,θ,λ),
    φ(z,θ,λ) = λ (z · w(θ))^(−1/2),    π(z) = Q.                              (9)

All these z lie in a compact subset of z₃ > √(z₁²+z₂²), where π is locally Lipschitz. In particular a cover in three dimensions projects to a cover of the shapes for **all** t in the dyadic interval. No choice of countably many times is involved.

## 3. The sixth moment

We prove the following localized estimate, with constants depending on the patch, piece and cutoffs. For smooth compactly supported a inside the positive cone put

    G(z) = a(z) ∫ e(T φ(z,y)) dτ(y),        y = (θ,λ).
    ∫ |G(z)|⁶ dz ≤ C_ε T^(−1−d+ε)         for every ε > 0.                    (10)

Take the angle arc shorter than π/2 and λ in a compact interval of one sign bounded away from zero. Conjugation allows either sign, so use λ < 0 for the forward Fourier cone. We may further subdivide the parameter boxes and the y sets finitely. Indeed by continuity and compactness we can ensure throughout each product that

    ∇_z φ(z,y) = c(z,y) w(θ),       c(z,y) = −λ / [2(z · w(θ))^(3/2)],
    L < c(z,y) < 2L                                                         (11)

with some L > 0 and fixed positive margins at both ends. A smooth partition for a and finite measurable restrictions for τ suffice. Use the triangle inequality to recover (10).

### 3.1. A second moment that sees the spectrum

For a measurable angular subset J let G_J use only θ in J, with restricted mass m_J. We have

    ‖G_J‖∞ ≤ C m_J,                 ‖G_J‖₂² ≤ C T^(−d) m_J.                    (12)

For the second bound, expand the square and integrate first in z. Uniformly on the compact support, the gradient difference of the two phases has length at least c₀ |y−y′|. To see this, from the vector in (11) recover c as its third coordinate, recover the doubled unit angle by division, then recover λ from c and z. These inverse steps are uniformly Lipschitz on the stated arc and band. All positive-order z derivatives of the phase difference are O(|y−y′|) by smoothness. When y ≠ y′, divide the difference by |y−y′|. The normalized phase ψ has bounded derivatives and gradient bounded away from zero. Repeated integration by parts using the field ∇ψ/|∇ψ|² on the exponential, or the trivial bound at small separation, gives

    |∫ |a|² e(T(φ(z,y)−φ(z,y′))) dz| ≤ C_N (1+T|y−y′|)^(−N).                (13)

Integrate in y′ using a ball of radius 1/T and doubling annuli. By (7) and finiteness, N > d gives O(T^(−d)). Integration in y gives (12). For d = 1 this only saves the angular scale. The extra T^(−(d−1)) in the squared norm is the step that improves the exceptional dimension.

### 3.2. Localization and cone decoupling

Use the Fourier kernel e(−z · ξ). Fix 0 < η < 1/4 and R = T^η. By (11) the transform of a(z)e(Tφ(z,y)) is concentrated in the radius R tube about

    {s w(θ) : (L+u)T ≤ s ≤ (2L−u)T},

where u > 0 is chosen so that the actual coefficients c in (11) lie in [L+2u, 2L−2u]. More precisely the L¹ and L² norms of this transform off the tube are O_M(T^(−M)) for every M, uniformly in y. For |ξ| larger than a sufficiently large multiple of T, integration by parts in z gives O_N(|ξ|^(−N)), using the phase divided by |ξ|. For |ξ| ≤ C T and distance to the line spanned by w greater than R/2, differentiate in the direction of the perpendicular component of ξ. The nonlinear phase is constant in that direction, so this costs only derivatives of a and yields O_N(R^(−N)). In the remaining region outside the tube the projection coefficient along w lies outside the displayed interval. The derivative along the unit vector w/|w| is then separated from zero by a constant times T in the total phase Tφ − z · ξ. Repeated integration by parts gives O_N(T^(−N)). The bounded-frequency region has volume O(T³), and N is arbitrary. This argument uses transverse localization only along a straight line.

After scaling frequencies by 1/(LT) these tubes lie inside the δ-neighborhood of the forward cone

    {(ξ₁,ξ₂,ξ₃) : ξ₃ = √(ξ₁²+ξ₂²), 1 ≤ ξ₃ ≤ 2},

with δ = C₀ R/T for fixed sufficiently large C₀. The radial margins are fixed. Use the angular partition in Bourgain–Demeter, Theorem 1.2, for this neighborhood, with sectors of aperture comparable to h = √δ. We can take a partition of the circle into comparable intervals. There are O(1/h) sectors. Remove θ for which 2θ modulo 2π is within C₁ R/T of a boundary. The omitted mass is O(h) by angular domination. Its contribution has sixth power integral O(h⁶) because a has fixed compact support. For the remaining angles J of each sector the tube stays inside that sector by the elementary angular perturbation bound at horizontal radius comparable to T.

In Fourier space cut each G_J to its own sector of that neighborhood, in the original frequency units, and denote the result in physical space by K_J. Integrating the tube tail estimates against τ gives an error O_M(T^(−M)) in physical L∞ and L² by inversion and Plancherel, hence also in L⁶. Equivalently one may use smooth cutoffs equal to one on the retained tubes and supported strictly inside the sector, by increasing the removal constant and neighborhood width in advance. This gives Schwartz inputs with exactly the indicated sector restrictions. We use only fixed η, so polynomially many errors remain negligible.

Here m_J ≤ C h. Thus (12) and interpolation give

    ‖K_J‖₆⁶ ≤ C T^(−d) h⁵ + O_M(T^(−M)).                                    (14)

The cited theorem with ambient dimension 3 and p = 6 gives, for each κ > 0,

    ‖Σ_J K_J‖₆ ≤ C_κ δ^(−κ) (Σ_J ‖K_J‖₆²)^(1/2).

Indeed the cone is truncated as above, dilation affects both sides equally, and the fixed exponent at p = 6 is −1/4 + 3/12 = 0. Taking sixth powers costs at most the cube of the sector count times the largest bound in (14). Including the removed angles yields

    ‖G‖₆⁶ ≤ C_κ δ^(−6κ) T^(−d) h² + C h⁶ + O_M(T^(−M)).                       (15)

Since h² = C₀ T^(−1+η) and d ≤ 2, first choosing η and then κ sufficiently small gives (10).

## 4. From a moment to every sufficiently large real time

Take a equal to one on the compact region in (9) and supported a little farther inside the positive cone. We use (10) on this cutoff, combining finitely many subpatches as above. For a fixed threshold δ₀ > 0, |∇G| ≤ C T already suffices. Each point where |G| ≥ δ₀ has a ball of radius c(δ₀)/T on which |G| ≥ δ₀/2. By disjoint packing and (10), at most

    C(ε,δ₀) T^(2−d+ε) balls of radius O(1/T)                                 (16)

cover all such points. Project as in (9), using bounded derivatives on a compact enlargement. For any s > 2 − d take ε < s − (2 − d). The sum of the s-th powers of the projected diameters, over dyadic T, is finite. Hence the limsup has zero s-dimensional Hausdorff measure, by covering it with each tail. Countably many patches and thresholds δ₀ = 1/k prove (8).

Here are details for the optional varying threshold. The high frequency estimate in §3.2 shows that the L¹ Fourier tail beyond C T is O_M(T^(−M)). Take a Schwartz function k with Fourier transform smooth, compactly supported and identically one on the ball of radius C. Then G = k_T ∗ G + O_M(T^(−M)) uniformly, where k_T(z) = T³ k(Tz). For any finite 1/T-separated set of points z_i, Hölder's inequality and summation of the rapidly decreasing kernel give

    Σ_i |(k_T ∗ G)(z_i)|⁶ ≤ ‖k‖₁⁵ ∫ |G(z)|⁶ Σ_i |k_T(z_i−z)| dz
                            ≤ C T³ ‖G‖₆⁶.

Indeed the separation bounds the number in a ball of radius j/T by C(1+j)³. At points of interest the value of G is at least (2T)^(−b). Choosing M > b and a maximal separated subset now gives (16) with 6b added to the exponent, as asserted. This estimate concerns a single piece.

## 5. Why the improvement applies on typical disks

Use [Bufetov–Solomyak, Theorem 1.1](https://arxiv.org/pdf/1908.09347#page=2). In any stratum of Abelian differentials of genus g ≥ 2 their result gives a common positive exponent for almost every differential with respect to Masur–Veech measure, for the spectral measure of each Lipschitz test under vertical translation, locally on compact positive frequency intervals away from zero. Only fixed normalized tests and individual finite constants are used here. One can also use [Forni, Corollary 1.9](https://ems.press/content/serial-article-files/32774#page=5) on smooth tests supported off the zeros, centered within that dense class and normalized. In that version one takes γ below the exponent on r in that corollary. Its frequency-dependent factor is bounded on the bands used here.

Rotation of the differential preserves the stratum probability and the metric, and changes vertical flow into a directional flow. Fubini therefore gives a full-measure set of X on each of which the estimate holds for almost every θ. The theorem holds for all Lipschitz tests on the good rotated surfaces, so one may choose the countable family in (5) on X after this step. Real tests give symmetric spectral measures, hence both signs are covered. No uniformity in θ is assumed.

Fix j and a compact band in either open half-line. With γ as in (2), for almost every θ the restriction of ρ_{j,θ} to this band has interval masses at most C(θ) r^γ for all radii 0 < r ≤ 1. Use a slightly larger band for centers, or recenter an intersecting interval in the band and double its radius. Larger radii are absorbed by the mass bound. The angles split measurably into countably many classes with a common constant on each. For example test the restricted measures on all open intervals with rational endpoints of length at most 4 against integer multiples of length^γ, and enlarge intervals by approximation when needed. Measurability follows from (5).

On each class a joint ball of radius r projects to an angular interval of length at most 2r and meets each fiber in an interval of length at most 2r. Thus (7) holds with d = 1 + γ. Countable bands exhaust λ ≠ 0. Equations (8) and (3) now give (2) with exactly the limit in (1).

A useful local consequence on **any** X is that for one-dimensional Hausdorff almost every Q, all parts of ν with lower local dimension greater than one have vanishing transforms in (6), even after any L¹ reweighting of those parts. In fact at points where liminf as r ↓ 0 of log ν(B(y,r))/log r exceeds a rational d in (1,2), the bound ν(B(y,r)) ≤ r^d holds eventually. Split by a uniform starting scale using dyadic radii, absorbing a factor 2^d. Recenter intersecting balls at a point of the piece. Apply (8)'s single-piece proof and the absolute continuity argument in §1 to countably many disjoint pieces. The lower local dimension is at least one almost everywhere by angular domination. Thus at these Q any remaining obstruction must come from the part of lower local dimension one. This does not exclude such a part on a particular X.

## 6. Checks on scope and limiting cases

* For a function of direction alone (3) leaves the entire function fixed. Subtracting the global mean would already fail on cos θ. For a centered torus character of wave vector k ≠ 0 the old frequencies are k · v(θ). On the deformed torus this becomes (A⁻ᵀk) · v(α), whose derivative vanishes at only two angles. Splitting into monotone arcs gives an absolutely continuous frequency law and Fourier decay by the Riemann–Lebesgue lemma. Density recovers the torus case. Its graph measure need not have d > 1.
* A common nonzero frequency over all angles has joint dimension one and can fail decay at Q = Id. This is a test of the analytic criterion, with no assertion that such a component occurs on a translation surface. A zero atom would obstruct the centered test for every shape. It was removed using ergodicity. At the other extreme, bounded density in angle and frequency on a band gives d = 2 and even direct decay for every Q by fiberwise Fourier decay and dominated convergence.
* The angular doubling in (11) identifies antipodes. Without the arc restriction the lower bound preceding (13) would be false. At λ = 0 all angular gradients collapse. At d = 1 formula (15) recovers the exponent −2 up to losses, and at d = 2 the boundary term still has the required exponent −3 up to losses.

## Prior work

[Thomine, §1.3](https://numdam.org/item/10.5802/ahl.42.pdf#page=4) records the conjecture. [Chaika–Hubert, Definition 3 and Theorem 1](https://arxiv.org/pdf/1510.05955#page=2) concern density-one times. We use the [Kerckhoff–Masur–Smillie theorem](https://annals.math.princeton.edu/1986/124-2/p04) in its fixed-surface formulation as stated, for instance, by [Dozier, §1.2](https://arxiv.org/pdf/1705.10847#page=4). The only decoupling input is [Bourgain–Demeter, Theorem 1.2](https://arxiv.org/pdf/1403.5335#page=3).

* [#10440, PC-8858](https://github.com/OpenRSI-Foundation/physics-commons/issues/10440), [fixed argument](https://github.com/JD-AI-Research-Labs/physics-commons-pc8858/blob/2b1a86f914a997819b8adc8fbfab405263678cdf/metric.md), gives full time and the shear consequence for typical deformations.
* [#14321, PC-8861](https://github.com/OpenRSI-Foundation/physics-commons/issues/14321), [fixed argument, Theorem 1 and §§2–3](https://github.com/hmyuuu/OP/blob/d6d3a3a14b27afcbb74150d932358843ac0b3045/problems/pc-008861-recurrence-point-source-rays-almost-every-direction/proof.md), gives dimension at most one in the shape disk for each prescribed regular source. Its covering estimate also applies after averaging the bounded profiles against a bounded starting density, giving the dimension-one benchmark for correlations. Both contributions precede this work for the inverse-square change, cone decoupling and the passage to full time.
* [#4945, PC-8859](https://github.com/OpenRSI-Foundation/physics-commons/issues/4945) ([fixed text](https://github.com/QingyunQian/OpenProblemHunter/blob/1c875e337b11093a49b7b07b721530d11edb9148/problems/PC-008859-cover-illumination/README.md)) and [#15820, PC-8860](https://github.com/OpenRSI-Foundation/physics-commons/issues/15820) ([fixed text](https://github.com/QingyunQian/OpenProblemHunter/blob/b3a581dd618f820447c06946a0ca2889394654a6/problems/mathematical-physics/PC-008860-countable-circle-exceptions/submission/solution.md)) address mean-square or density-one statements. Countability for that weaker limit would not give (1).

The new step is (12)–(15) for the joint angle-frequency measure, which saves the extra spectral dimension throughout the sixth moment. It gives the strict bound (2) on typical disks and the transfer (8) on any disk under (7). No exclusion of every exceptional shape is claimed.
