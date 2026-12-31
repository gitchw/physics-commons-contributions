# Non-renormalized Euler flows below 94/93 by a modification of the Bruè–Colombo–Kumar construction

## 1. Statement and provenance

On the unit flat two-torus there exists **one** mean-zero distributional solution of unforced incompressible Euler on (0,1) such that

    u ∈ C([0,1], L²),      curl u ∈ C([0,1], Lᵖ) for every 1 ≤ p < 94/93,
    u(0) = 0,              u(1) is a nonzero smooth shear.

It violates the transport identity of [PC-12324](https://openrsi.foundation/openrsi-physics/commons/p/PC-012324/) for a smooth compactly supported scalar function. Thus **p* ≥ 94/93**. No endpoint counterexample at 94/93 is claimed. The known upper bound is 3/2, inclusive on the renormalization side, as discussed in §9.

[Bruè, Colombo and Kumar (BCK)](https://arxiv.org/pdf/2408.07934v1), Problem 1.5, Proposition 3.1 and §5.3, give the explicit exponent 1 + 1/6500. Remark 5.1 suggests 1 + 1/2000. The traveling dipole, long rational directions, varying radii, auxiliary source and time primitive below build directly on BCK §§2–4. The improvement here comes from combining the following estimates.

- Smooth only in space and majorize the entire resulting stress by a positive function with bounded relative spatial derivative. The covariance has such a majorant even for a velocity controlled only in spatial H¹ at the current finite stage.
- Fix the potential cutoff at the orbit spacing. Retain the two derivatives with respect to amplitude and radius as localized sources. Use their exact masses and a periodic inverse divergence.
- Fit **one complete circuit** into each constant-amplitude interval. Estimate the L² size of every partial time integral by the occupation of that circuit. Include the oscillation of the original smoothed stress in the same primitive. There is no iterative time-derivative bound.

We prove all construction estimates below. In particular we do not apply BCK's iteration proposition at changed exponents. The known transport theorem is used only for the upper bound.

## 2. Conventions and scales

Write T² = R²/Z² with volume one. Norms without t are spatial, uniform in time where appropriate. For time-measurable stresses the bounds are essential suprema. Use the Euclidean matrix norm, row divergence and (a ⊗ b)ᵢⱼ = aᵢ bⱼ. The operator P is the orthogonal projection onto divergence-free, mean-zero fields. It has multiplier I − k ⊗ k/|k|² at k ≠ 0 and zero at 0. It commutes with derivatives and preserves curl. On distributions use the same Fourier multiplier. For norm estimates on the projection we need only L² contraction and the curl identity. Constants C are independent of the stage and time cell.

Use the projected Euler–Reynolds equation

    ∂t u + P div(u ⊗ u) = P div R,       Pu = u,       R symmetric.        (1)

Start with a sufficiently large integer λ₀. Put λ_{q+1} = λ_q⁶ and at step q write λ = λ_{q+1}. Define

    E(z) = exp(√(log z)),      D(z) = z⁻³ E(z),       D = D(λ),
    L = λ¹³,     N = λ²⁸,     h = 1/N,     τ = λ⁻⁴¹,     ε = L/N = λ⁻¹⁵,
    r₀ = τ √D / N.                                                         (2)

Here log is natural. E grows slower than every positive power, and E(λ⁶) = E(λ)^√6. The input is u ∈ C([0,1], H¹), R measurable with

    ‖u‖₂ ≤ 1,     ‖∇u‖₂ ≤ λ_q⁶⁹ E(λ_q),     ‖R‖₁ ≤ D.                      (3)

The output u⁺, R⁺ will have the same regularity, satisfy (1), and obey

    ‖u⁺ − u‖₂ ≤ C √D,     ‖∇u⁺‖₂ ≤ λ⁶⁹ E(λ),     ‖R⁺‖₁ ≤ D(λ⁶).          (4)

We ensure the first bound of (3) for all stages by summing the increments at the end. We also need a separate curl estimate because the H¹ bounds grow.

## 3. Spatial averaging and a relative derivative bound

Use the periodization K of L² κ(Lx), where κ(x) is a positive constant times exp(−√(1+|x|²)), normalized to mass one on the plane. Then |∇ʲK| ≤ C Lʲ K for j = 1,2 by differentiation. In this section L² multiplying a kernel denotes the square of the number L. Set

    U = K * u,       C₀ = K * (u ⊗ u) − U ⊗ U,       S = K * R − C₀.

Here and below * is spatial convolution. The pair U,S satisfies (1). With w = u(y) − u(z), the covariance is

    C₀(x) = (1/2) ∫∫ K(x−y) K(x−z) w ⊗ w dy dz.

Replacing w ⊗ w by |w|² gives its trace. Translations in L² cost at most the translation distance times ‖∇u‖₂. Thus

    ‖U − u‖₂ ≤ C L⁻¹ ‖∇u‖₂,
    ∫ tr C₀ ≤ C L⁻² ‖∇u‖₂² ≤ C λ⁻³ E(λ)^(2/√6) ≤ C D.

For the second line one can use the variance bound with center u(x) and the second moment of the plane kernel. For the first line the same estimates give C √D. Define

    H = D + K * |R| + tr C₀.

Then H ≥ D, |S| ≤ H and ∫H ≤ C D. Differentiating the positive-kernel expressions gives

    |∇ʲS| + |∇ʲH| ≤ C Lʲ H       (j = 1,2).                               (5)

The bound on |∇ log H| makes H comparable at any two points of distance at most C₁/L, with constant depending only on C₁. Integrating over a ball of radius 1/L shows ‖H‖∞ ≤ C D L². Hence for 1 ≤ s ≤ 2, with θ_s = 2 − 2/s,

    ‖∇ʲS‖_s ≤ C D L^(j+θ_s)       (j = 0,1,2),      ‖U‖∞ ≤ C L.            (6)

The last bound uses ‖K‖₂ ≤ C L and (3). Time averages of S,H over a common interval satisfy the same pointwise majorization and estimates.

## 4. Directions, coefficients and a sampling kernel

Divide [0,1] into cells I of length τ and each cell into four equal slots. Overbars in a cell denote averages over **the entire cell**. Use the four axes e₁, e₂, (e₁+e₂)/√2, (e₁−e₂)/√2 rotated together by arctan(1/N), as in BCK §4.2 up to the rotation sign. Each resulting ξ is along a primitive integer vector m of length ℓ comparable to N. Before division by the gcd the vectors are

    (N,1), (−1,N), (N−1,N+1), (N+1,1−N).

The last two gcds are at most two. In the rotated coordinate frame let x,y,z be entries 11,22,12 of S̄. The four coefficients in the displayed direction order are

    4H̄ − x,      4H̄ − y,      4H̄ − z,      4H̄ + z.

Consequently

    Σ aᵢ ξᵢ ⊗ ξᵢ = 8H̄ I₂ − S̄,
    3H̄ ≤ aᵢ ≤ 5H̄,      |∇aᵢ| ≤ C L aᵢ,      ‖aᵢ‖₂ ≤ C D L.              (7)

For a given direction choose g ≥ 0 of integral one, supported within C/N of zero, satisfying

    (1/ℓ) ∫₀^ℓ g(x − sξ) ds = 1,      ‖∇ʲg‖_s ≤ C N^(j+θ_s),  j = 0,1.   (8)

For clarity, convolve uniform probability on the segment [−1/(2ℓ),1/(2ℓ)] ξ⊥ with a smooth nonnegative probability bump supported in the disk of radius h, scaled from a fixed bump. Here ξ⊥ is the counterclockwise unit normal. The norm bounds follow by differentiating the bump. Averaging the segment over the orbit gives uniform measure. Indeed its Fourier coefficients after averaging vanish unless k·m = 0. Such integer k are multiples of the primitive vector m⊥, and the segment kills all its nonzero multiples. This proves (8) and also explains the gcd normalization.

For any starting point X₀ set Y(s) = X₀ + sξ and write ⟨·⟩ for average over 0 ≤ s ≤ ℓ. For the coefficient a from this slot,

    B(x) = ⟨ a(Y(s)) g(x−Y(s)) ⟩,       A = ⟨ a(Y(s)) ⟩ = ∫ B.
    |B(x) − a(x)| ≤ C ε a(x),          cD ≤ A ≤ C D.                     (9)

Indeed on the support of g the log of a differs from its value at x by at most C L/N. Apply (8), then integrate and use (7). This argument works for every starting point, even when the coefficient is concentrated.

## 5. A dipole with a fixed cutoff

We give details to fix the signs and the factor 2π. This is a variant of BCK §§2.1–2.5. First use direction e₁. In polar coordinates (ρ,φ) take

    ψ = F(ρ) sin φ,        V = (∂₂ψ, −∂₁ψ),
    F(ρ) = ρ − 2 J₁(bρ)/(b J₁′(b))       for ρ ≤ 1,
    F(ρ) = 1/ρ                            for ρ ≥ 1,

with b a positive zero of J₁. For example the series Σ_{j≥0} (−1)^j (s/2)^(2j+1)/(j!(j+1)!) is positive for small positive s and negative at 4 (truncate through j = 6 for an upper bound). It satisfies the order-one Bessel equation by substitution. A positive zero is simple by ODE uniqueness. The odd series gives regularity at the origin. At ρ = 1 the two formulas have value 1 and derivatives −1, 2 of orders one and two, by the Bessel equation. Thus V is C¹ across the circle. Inside, curl V = −Δψ = b²(ψ−x₂), and outside the curl is zero. In particular

    −∂₁V + div(V ⊗ V) + ∇p = 0,
    p = V₁ − |V|²/2 − (b²/2) 1_{ρ≤1} (ψ−x₂)².

Indeed the convective derivative in the moving frame is the gradient of |V−e₁|²/2 plus (curl V) ∇(ψ−x₂). The final pressure term joins continuously with zero. Outside the circle V = ∇Φ with Φ = −x₁/|x|². Rotate these formulas to ξ and use the rotated Φ below. Set V_r(x) = V(x/r)/r and p_r(x) = p(x/r)/r² in rotated coordinates. The speed is 1/r and the exterior velocity is r∇Φ.

Fix a smooth radial χ equal to zero up to radius h and one from 2h out, scaled from a fixed profile. For 0 < r < h/4 put

    W_r = V_r − r ∇(χΦ),          T_r = W_r ⊗ W_r − V_r ⊗ V_r.

Importantly h stays fixed as r changes. Direct subtraction gives the plane identity

    −r⁻¹ ∂_ξ W_r + div(W_r ⊗ W_r) + ∇(p_r − ∂_ξ(χΦ)) = div T_r.           (10)

W_r is supported in the 2h disk. Outside that disk the adjusted pressure is −|V_r|²/2, so this pressure and T_r have integrable O(r² |x|⁻⁴) tails. Periodize every term of (10), summing the **plane tensor** T_r itself. For large λ the copies of W_r are disjoint, so the quadratic term on the left is the tensor square of the periodized field. We keep the same letters for periodizations.

The following bounds are uniform in r and h, with J = 1 + log(h/r).

    ∫ W_r = 2π r ξ,       ∫ ∂ᵣ W_r = 2π ξ,
    ‖W_r‖₁ ≤ C r J,        ‖∂ᵣ W_r‖₁ ≤ C J,       ‖W_r‖₂ ≤ C,
    ‖∇W_r‖_s ≤ C r^(−θ_s)     (1 ≤ s ≤ 2),
    ‖T_r‖₁ ≤ C (r/h)²,    ‖P W_r − W_r‖₂ ≤ C r/h.                        (11)

For the first integral, before rotation integrate on a plane disk of radius > 2h. The boundary integral of the stream function ψ(x/r) against (n₂,−n₁) is πr e₁. The boundary integral of rχΦ against n is −πr e₁. Differentiate at fixed h for the second identity. On the core the bounds for W_r, ∂ᵣ W_r and ∇W_r are C/r, C/r² and C/r². On r < ρ < 2h they are C r/ρ², C/ρ² and C r/ρ³. Integration gives the stated norms. T_r vanishes up to radius h and is bounded thereafter by C r²/ρ⁴. Finally, the velocity from the compactly supported stream function (1−χ)ψ(x/r), rotated and periodized, is divergence-free of zero mean. It agrees with W_r up to h, and both have magnitude at most C r/h² in the remaining annulus. The distance to the projected space is therefore at most C r/h.

### A localized source estimate

For a vector f with zero integral, supported in a disk of radius C h, there is a symmetric tensor Z with

    div Z = f,        ‖Z‖₁ ≤ C h (1 + |log h|) ‖f‖₁.                       (12)

Take v = Δ⁻¹f with zero mean and Zᵢⱼ = ∂ⱼvᵢ + ∂ᵢvⱼ − δᵢⱼ div v. For the periodic kernel K₁ of ∇Δ⁻¹ one has |K₁(x)| ≤ C/|x| and |∇K₁(x)| ≤ C/|x|² near zero, and smoothness elsewhere. To see this, cut off (log |x|)/(2π) near zero in a coordinate disk and correct its Laplacian to δ₀−1 by solving for a smooth periodic remainder via Fourier series. For displacement |y| ≤ C h, integrating the first bound near the two singularities and the derivative bound outside a disk of radius 2C h gives

    ‖K₁(·−y) − K₁‖₁ ≤ C h (1 + |log h|).

Subtract the kernel centered at the disk center in the convolution, using ∫ f = 0. This proves (12).

## 6. One circuit per slot

Use local time in a slot of length τ/4. Take a smooth cutoff ζ between 0 and 1. It vanishes near both ends and equals one on the middle interval of length T = τ(1/4 − 2ε). Its derivative is bounded by C/(τε). The other two intervals, called ramps, each have length τε. For the slot's a, A, ξ and ℓ in §4 define

    η₀² = τ A / (2π T),         η = η₀ ζ,        η₀ > 0,
    r(y) = (T η₀ / (ℓ A)) a(y),       X′ = η ξ / r(X).

Set X = X₀ at the start of the middle interval and solve in both directions. The velocity here is smooth and the positive radius has a positive minimum. Write r(t) for r(X(t)) in time-dependent expressions. Then

    η₀ ≍ √D,       c r₀ ≤ r(t) ≤ C r₀ L² =: r_max,       |∇ log r| ≤ C L,
    |r′(t)| ≤ C √D L,        |η′| r + |η r′| ≤ C D L.                     (13)

The last bound uses √D r_max/(τε) ≤ C D L because ε = L/N. We have r_max/h ≤ C τ √D L² → 0 and J ≤ C log λ. On the middle interval the time needed for one circuit equals ∫₀^ℓ r(Y(s)) ds / η₀ = T exactly. In particular for any integrable function along the orbit its time integral there is T times the orbit average weighted by a/A.

The projected perturbation is w = η P W_r(·−X). Define the concentrated and auxiliary sources, with all spatial profiles centered at X,

    f = η′ W_r + η r′ ∂ᵣ W_r,         F = 2π (ηr)′ ξ g(·−X).

The integrals agree by (11), the difference is supported within C h, and ‖f − F‖₁ ≤ C D L log λ by (13). Use (12) to write f − F = div Z. From (10) and the translation velocity, with all T_r terms translated as well,

    ∂t w + P div(w ⊗ w) = P F + P div M,
    M = Z + η² T_r + w ⊗ w − η² W_r ⊗ W_r,
    ‖M‖₁ ≤ C D [ ε (log λ)² + (r_max/h)² + r_max/h ].                     (14)

Indeed before projecting, differentiating η W_r(·−X) gives f − (η²/r) ∂_ξ W_r. The projection kills the gradient in (10). The last two quadratic terms are estimated by L² times L² and the projection bound of (11). This calculation includes the spatial mean removed by P. There is only one active dipole at any given time.

For each whole cell I put

    B_I = (2π/τ) Σᵢ ξᵢ ⊗ ξᵢ ∫_{slot i} η² g(·−X) dt.

The cell average of F is div B_I. In fact the derivative of 2πηr ξ g(·−X) is F − 2πη² div(g ξ ⊗ ξ), and the primitive vanishes at both slot ends. On the plateau the scalar coefficient of B_I is exactly B in (9), because 2π η₀² T/(τ A) = 1. The two ramps contribute at most C D ε to its L¹ norm by mass one of g. Thus (7) and (9) imply

    ‖S̄ + B_I − 8H̄ I₂‖₁ ≤ C D ε.                                          (15)

In particular, for a single plateau its contribution is (2π η₀²/τ)(T/A) B ξ ⊗ ξ. The estimates include all four directions. Slot endpoints cause no time jumps in w since it vanishes there.

## 7. Control of the time primitive and of the new stress

Let t_I be the left endpoint of I, and let overbars again denote whole-cell averages. Use the following variant of BCK §4.8.

    G = div S + F,           Q(t) = −P ∫_{t_I}^t (G − Ḡ) ds.

In particular Q is zero at every cell boundary. Its use of div S inside the integral is essential. No time modulus of R or of S is assumed.

Here is the L² estimate that permits the scales (2). Over any portion of a ramp, the norm of the integral of F is bounded by

    C τε D L N = C τ D L²,

by (8) and (13). On any portion of a plateau use |(ηr)′| ≤ C D L, g ≥ 0 and the full circuit. Pointwise,

    |∫_{portion} F(x,t) dt| ≤ C D L ∫_{plateau} g(x−X(t)) dt
                            = C D L (T/A) B(x) ≤ C τ L a(x).

Thus the L² norm is at most C τ D L² by (7). This also handles the full cell, up to a constant. The integral of div S has the same bound by (6). Subtracting a fraction of the full integral at most doubles the uniform bound on primitives. Hence

    ‖Q‖₂ ≤ C τ D L² = C D ε.                                               (16)

The instantaneous L² bound on the auxiliary source alone would give C τ D L N for its primitive. It would lose the factor N/L and would not close this step.

For the curl we can drop P before estimating, and for the full gradient in L² use contraction. For 1 ≤ s ≤ 2, (6), (8), (13) imply

    ‖curl Q‖_s ≤ C τ D ( L^(2+θ_s) + L N^(1+θ_s) )
               ≤ C τ D L N^(1+θ_s).                                      (17)

The last bound holds for ‖∇Q‖₂ with θ₂ = 1 as well. These estimates use only first spatial derivatives of F, hence no derivatives of X or r beyond (13). For each fixed stage the time primitive is continuous with values in H¹, including across cell boundaries. At that stage w is also continuous in H¹, by (11), continuous dependence of the profiles on positive r and translations, and the vanishing cutoffs.

Set u⁺ = U + w + Q. For vectors v,z put v ⊙ z = v ⊗ z + z ⊗ v. Adding the equations of U,w,Q gives (1) with symmetric stress

    R⁺ = S̄ + B_I − 8H̄ I₂ + M + U ⊙ w + (U+w) ⊙ Q + Q ⊗ Q.                  (18)

Indeed Ḡ = div(S̄+B_I), and subtracting the scalar matrix changes only the gradient. All time derivatives here hold distributionally because the velocity pieces match at every join. A stress jump in time produces no time derivative of the stress in (1).

Use (11) to split w into η W_r and η(P W_r−W_r). By (3) and (6),

    ‖U ⊙ w‖₁ ≤ C √D (L r_max log λ + r_max/h) ≤ C D ε (1+log λ).

The last inequality uses √D r_max/h ≤ C D τ L² = C D ε and L ≤ N. Also ‖w‖₂ ≤ C √D. From (14)–(16) and (18),

    ‖R⁺‖₁ ≤ C D ε (1+log λ)² = C λ⁻¹⁸ E(λ) (1+log λ)² ≤ D(λ⁶).

The final inequality holds uniformly for sufficiently large λ₀ since E(λ)^(√6−1) dominates any fixed log power. This is why an allowance beyond pure powers was retained. The first estimate in (4) follows from (16), the w bound and §3. Finally

    ‖∇U‖₂ ≤ C L,        ‖∇w‖₂ ≤ C √D / r₀ = C λ⁶⁹,
    ‖∇Q‖₂ ≤ C τ D L N² = C λ²⁵ E(λ).

Together they prove (4). The stress is measurable in time with values in L¹ by the formulas, including the convolution in (12). No further regularity is needed in the next step.

## 8. Limit, endpoint data and the bounded witness

At step q write u⁺ = K * u + v_q, v_q = w + Q. For any fixed 1 ≤ p < 94/93, θ = 2 − 2/p < 1/47. Equations (11), (13), (17) and preservation of curl by P give

    ‖curl v_q‖_p ≤ C ( √D r₀^(−θ) + τ D L N^(1+θ) )
        = C [ λ^(−3/2 + 141θ/2) E(λ)^((1−θ)/2) + λ^(−3+28θ) E(λ) ].       (19)

Both exponents of λ are strictly negative. At 94/93 the first vanishes and the argument stops. There are no p-dependent choices of profiles or scales. The estimates are summable in q for each such p.

For the starting pair take, on [0,1],

    u₀(t,x) = (0, d t sin(2π x₁)),
    R₀,₁₁ = R₀,₂₂ = 0,    R₀,₁₂ = R₀,₂₁ = −d cos(2π x₁)/(2π),
    d = D(λ₁)/10.

The seed is allowed to depend on the chosen starting frequency. The convective term vanishes and div R₀ = ∂t u₀. This meets (3) for q = 0. Choose the common λ₀ large enough for the estimates above and for ‖u₀‖₂ + C Σ_q √D(λ_{q+1}) < 1, with the constant in (4). Induction gives (3) at every stage and convergence in C([0,1], L²). Tensor squares converge in C([0,1], L¹). Equation (1) passes to the limit against smooth tests since R tends to zero. All means are zero and the limit is divergence-free. A pressure distribution is recovered by solving ΔP_pressure = −div div(u ⊗ u) with zero spatial mean, which gives precisely the unforced momentum equation.

We justify strong curl convergence despite the successive mollifications. Write K_j for the kernel at step j. For any f ∈ C([0,1], Lᵖ), the successive convolutions from any fixed index converge in that space. Indeed all are contractions, and the difference caused by factors j ≥ m on a smooth-in-space approximation is bounded by C ‖∇f_approx‖_{C_t Lᵖ} Σ_{j≥m} L_j⁻¹ using the first moments. Such approximations converge uniformly in time by compactness of the image of [0,1] in Lᵖ. Now expand curl u_q as convolutions of curl u₀ and of each curl v_j with the subsequent kernels. Every fixed term converges and the remaining tail is uniformly small by (19). Thus the limit curl is in C([0,1], Lᵖ) and agrees with curl u in distributions, including the endpoint traces by continuity.

At t = 0 and 1 each v_q vanishes. Consequently u(0) = 0 and u(1) is the starting shear multiplied by the product of the first-frequency multipliers of the K_j. Each multiplier is real by evenness and differs from 1 by at most C/L_j by the first moment. Taking λ₀ large, all are positive and the product is positive since Σ_j L_j⁻¹ is finite. In particular curl u(1) is a nonzero cosine with amplitude at most 2πd < 1.

Take b(s) = s² χ₀(s) with χ₀ smooth, compactly supported, nonnegative and one on [−1,1]. The map t ↦ ∫ b(curl u(t)) is continuous by L¹ continuity and bounded derivative. It is zero at 0 and strictly positive at 1. If the required identity held, spatially constant tests with compact temporal support would force this map to be constant on the open interval, hence on its closure. This contradiction uses exactly the allowed bounded b. It requires neither an interpretation of uω for the constructed exponent nor an inference from energy change or nonuniqueness.

The unit-period convention is immaterial. For spatial period l and duration T replace the solution by (l/T) u(t/T,x/l) and pressure by (l/T)² times the rescaled pressure. The curl scales by 1/T, so one can use b(Ts) as the scalar witness.

## 9. The known upper endpoint and its hypotheses

For completeness, here is the reduction from the momentum formulation in the question to the prior transport result. This is not part of the lower-bound improvement.

On a finite time interval and the torus, p ≥ 3/2 implies ω ∈ L∞_t L^(3/2). The spatial mean of u is constant by testing momentum against constant spatial vectors. The periodic div-curl estimate (Biot–Savart and the Calderón–Zygmund estimate, also used in [Huysmans, proof of Theorem 1.2](https://arxiv.org/pdf/2612.05928v1)) gives u ∈ L∞_t W^(1,3/2), with the mean controlled by the assumed L² bound. Sobolev embedding gives u ∈ L∞_t L⁶. In particular uω ∈ L∞_t L^(6/5). Spatial smoothing of the identity

    div(u ⊗ u) = ∇(|u|²/2) + ω (−u₂,u₁)

is justified by applying it first to smooth spatial approximants of u, which converge strongly in the relevant finite space-time norms along with their curls. Taking curl of momentum therefore gives ∂tω + div(uω) = 0.

On any closed interior interval one can take a weakly continuous L^(3/2) representative of ω. Indeed pairings with smooth spatial tests are absolutely continuous by the integrable flux. A countable dense family, the uniform norm bound and duality extend the traces to all times. Integrate first against smooth tests retaining both endpoint terms, using temporal cutoffs and these weak traces. For a Lipschitz test vanishing at the right endpoint, extend by reflection in time and mollify in space and time. The approximants converge uniformly, their derivatives are uniformly bounded and converge almost everywhere in the interior. Use dominated convergence for the integrable density and flux. The right boundary integral tends to zero by uniform convergence of the tests. This gives the initial-value formulation required below.

Apply [Huysmans, Theorem 1.1](https://arxiv.org/pdf/2612.05928v1) directly with density ω, velocity u, time exponents ∞, spatial exponents both 3/2 and d = 2. The spatial sum is 2/3 + (1/2)(2/3) = 1. The excluded pair (2,1) is avoided. This theorem imposes no zero-mean condition and includes every compactly supported smooth b. It yields renormalization on the interior, as needed. To use the Euler-specific Theorem 1.2 instead, subtract the constant mean c in the moving coordinates x ↦ x + ct and translate ω accordingly. This supplies its zero-mean convention. [Colombo and Sorella, Corollary 1.3](https://arxiv.org/pdf/2612.02149) also gives the spatial threshold in vorticity form.

The set of exponents admitting a counterexample is downward closed by finite-volume nesting. It is nonempty by §8 and bounded above by the transport result. Its supremum therefore has the strict-sided threshold property of the question and lies in **[94/93, 3/2]**. Whether every exponent below 3/2 admits such examples remains open here.
