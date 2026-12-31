# One initial velocity for every autonomous force on a flat three-torus

Proposed solution of [Physics Commons PC-10078](https://openrsi.foundation/openrsi-physics/commons/p/PC-010078/). All integrals use Lebesgue measure. The only external Navier–Stokes construction used as a theorem is the whole-space profile and eigenpair in §2.

## 1. Result and relation to earlier work

Write D = ℝ³/Λ for a flat torus, ℋ for the real mean-zero solenoidal subspace of L²(D), and ν > 0 for viscosity. Distances on D are Euclidean quotient distances. Write E for the heat semigroup of diffusivity one, with domain indicated when needed.

**Theorem.** There is a dense set of data u₀ in ℋ, independent of the force, with the following property. For each finite G > 0 there is a T > 0 and a family u(g,α) on [0,T] for all g in ℋ with ‖g‖₂ ≤ G and all real |α| ≤ 1. Each member solves

    ∂ₜu − νΔu + div(u⊗u) + ∇p = g(x),    div u = 0,    u(0) = u₀.

They belong to C([0,T];ℋ) ∩ L²(0,T;H¹) ∩ L⁴((0,T)×D) and satisfy the energy **equality** between every two times, including from zero. For each fixed force they are pairwise distinct at every time in (0,T], after a common shortening of T. More precisely, for an exponent 0.105 < μ < 0.12,

    ‖u(g,α)(t) − u(g,β)(t)‖₂
    ────────────────────────────  →  1                              (1)
    ν |α−β| (νt)^(1/4+μ)

as t ↓ 0, uniformly in the force ball and in α ≠ β. The family can be taken real analytic in (g,α) in the interior of these bounds, with values in the indicated intersection of spaces. There is no claim about continuing the analytic selection for long times or about branching from smooth data.

Here is a more precise description of the data. At viscosity one, let b ∈ ℋ satisfy

    limsup as t ↓ 0 of t^(1/8) ‖E_D(t)b‖₄ < ε,                       (2)

for a sufficiently small constant ε > 0. It can be chosen independently of b and the radius of the insertion below. At any center o for which b/d(·,o) ∈ L², one can add to b a specific solenoidal singularity supported in an arbitrarily small ball about o, as in (10) below. The resulting datum works for every G. Almost every center is admissible by Fubini since d(·,o)⁻² is locally integrable in dimension three. Every b ∈ ℋ ∩ L³ satisfies (2) with zero limit by the L³ to L⁴ heat estimate and approximation by bounded fields. The proof also allows small nonvanishing limsup. For general ν multiply the entire unit-viscosity datum by ν.

**Priority and scope.** Zero is an admissible force. In [PC-714 #640](https://github.com/OpenRSI-Foundation/physics-commons/issues/640), Denis Titov already proposed unforced periodic branching, density and smooth backgrounds using whole-space inputs. See the [fixed periodic manuscript, §§1–8](https://github.com/DTitovAI/physics-commons-research/blob/d2d585b9a8726e45b908bf4316f7a6f97346462d/pc-714-periodic-stresses/periodic.md) and [review #2780](https://github.com/OpenRSI-Foundation/physics-commons/issues/2780). His [#641](https://github.com/OpenRSI-Foundation/physics-commons/issues/641) treats [separated sites](https://github.com/DTitovAI/physics-commons-research/blob/2e584e61caef09fd1c1ed1bf39eb9ee2fa8fd900/pc-714-isotropic-bands/localization.md) in the unforced setting. I credit the idea of localizing the stress inside the projected heat integral and comparing image kernels to that work. The unforced existential answer follows already if the earlier periodic argument and its inputs are accepted.

Two preprints of Dave Goel bear directly on priority.

- [Hexagon 2612.05263v2](https://hexagonmath.org/pdf/2612.05263v2), Theorem 1.1 on p. 3, treats the unforced equations on ℝ³. Its g denotes an **initial background**. A single small compactly supported singular field can be added at almost every center to any solenoidal L² background, giving a continuum of global suitable solutions. The sufficient centered hypothesis is bounded average of the squared background over balls of radii up to one. It holds almost everywhere for each background. This permits a broader class of backgrounds than (2) here. In local coordinates that centered bound even implies our weighted integrability at the chosen point by summing dyadic shells, each contributing O(r) to the squared weighted integral. We also need (2) here, a separate condition on the global heat evolution. The comparison of background classes is for almost every center, without a claim of nesting at an exceptional fixed center.
- [Hexagon 2612.06941v1](https://hexagonmath.org/pdf/2612.06941v1), equation (1), Theorem 1.1(i) and the remark on p. 3, includes the mean-zero torus. There G is a diffusion coefficient, with **no extra body force**. Its prevalent set of initial data is independent of the allowed diffusion. At zero noise it also gives distinct deterministic suitable solutions. Thus this preprint too covers the existential alternative in PC-10078 at g = 0. Its discontinuity conclusion concerns varying initial velocities. Here the initial velocity is held fixed throughout the analytic parameter family.

We claim no priority for unforced periodic multiplicity, rough insertion at almost every center, the time-one spectral split or separation by a leading mode. The point here is their use in a **prescribed deterministic force** result. One initial velocity works for every autonomous g in ℋ. On each bounded force ball there is a common interval and a choice jointly real analytic in force and amplitude in the interior. Equation (19) controls the error on the whole cell with a factor |α−β| uniformly down to arbitrarily small amplitude gaps. This yields the uniform normalized limit (1). We do not assert prevalence for this forced family.

The proof does not assume either preprint or the earlier torus argument as a theorem. It uses two corrections on a fixed cell and a spatially weighted bound on the background. This avoids differentiating g or requiring a power rate in (2).

## 2. Precise imported input

Use [Hou, Wang and Yang (HWY), v3, (1.8), (1.12), Theorem 2 and Propositions 1–4](https://arxiv.org/pdf/2509.25116v3) in the sharpened form of [George, Yang, Song, Hou and Anandkumar (GYSHA), Theorem 4.3, pp. 15–16 and p. 19 just before §6](https://arxiv.org/pdf/2612.04720v1). We use the **original** eigenpair of their Theorem 4.3. The last paragraph before §6 places that eigenvalue in the indicated interval as well as discussing another construction. No identification of two profiles is required.

Specifically, with P the whole-space solenoidal projection and f ⊙ h = f⊗h + h⊗f, write

    L₀ = Δ + (1 + ξ·∇)/2,       LZ = L₀Z − P div(Q ⊙ Z).

There is a real smooth solenoidal Q, with L₀Q = P div(Q⊗Q), such that

    Q(ξ) = a(ξ) + O(|ξ|⁻²),      a(ξ) = |ξ|⁻¹ A(ξ/|ξ|),

where a is solenoidal with bounded angular datum. Boundedness also follows from the uniform asymptotic on any sufficiently large sphere. There is a real solenoidal φ ∈ H¹(ℝ³), normalized here to ‖φ‖₂ = 1, with Lφ = μφ and 0.105 < μ < 0.12. The sign in HWY (1.12) is the opposite of L. Weak equations against compactly supported solenoidal tests suffice. We use this computer-assisted existence result as a cited theorem. No profile coefficient, certificate or formal proof was recomputed here.

We first work at ν = 1. All spatial projections below act on the first (velocity) index after taking row-wise divergence of a tensor, so div(f⊗h) has entries ∂ⱼ(fᵢ hⱼ) summed over j. For t > 0 put

    q(t,x) = t^(−1/2) Q(x/√t),       e(t,x) = t^(μ−1/2) φ(x/√t).

The position origin will be the insertion center. For Ω = ℝ³ or D, use

    B_Ω F(t) = −∫₀ᵗ E_Ω(t−s) P_Ω div F(s) ds,
    X₂(v,t) = t^(−1/4) ‖v(t)‖₂,     X₄(v,t) = t^(1/8) ‖v(t)‖₄,
    X = X₂ + X₄,                     Y(F,t) = t^(1/4) ‖F(t)‖₂.

Thus X is the sum of the L² and L⁴ norms of √t v(t,√t ·) on the dilated domain. Y is the L² norm of t F(t,√t ·). Write v² for v⊗v. Then Y(f⊗h) ≤ X₄(f)X₄(h). We suppress time arguments when no confusion is possible.

## 3. Heat estimates and the leading mode

The kernel Kₛ of −E_∞(s)P div satisfies |Kₛ(x)| ≤ C(√s+|x|)⁻⁴. Indeed the multiplier gives first derivatives of the Gaussian and integrals of third derivatives from s to infinity. The latter are bounded by integrating C r⁻³ exp(−|x|²/(8r)). The symbol extends to zero with value zero. Periodizing this integrable kernel gives the periodic multiplier, including the zero coefficient, by direct Fourier integration. On a fixed centered Voronoi cell noncentral images are bounded in sum for 0 < s ≤ 1. Consequently, in either domain,

    ‖Kₛ‖ₚ ≤ Cₚ s^(−2+3/(2p)),    1 ≤ p ≤ ∞,    0 < s ≤ 1.

The whole-space estimate holds at all times. In particular for γ ≥ 0 and t ≤ 1,

    Y(F,s) ≤ M s^γ  for 0 < s ≤ t   ⇒   X(B_Ω F,t) ≤ C M t^γ.        (3)

Use Young's inequality with kernel norms L¹ and L^(4/3), integrating (t−s)^(−1/2) or (t−s)^(−7/8) against s^(γ−1/4). The same proof gives continuity away from zero for continuous stresses by truncating the integrals at the endpoints.

Two whole-space identities will be used.

    q = E_∞(t)a + B_∞(q²),        e = B_∞(q ⊙ e).                     (4)

Indeed X₄(q) is bounded and X(e) ≤ C t^μ by the far field and H¹ embedding. The profile equations give the physical equations away from zero by scaling. Q−a ∈ L², so ‖q(s)−a‖₂ = O(s^(1/4)), and ‖e(s)‖₂ = s^(1/4+μ). Apply the heat formula from s > 0 and pass to zero. In the q formula the heat evolution of a converges distributionally at the upper time as s ↓ 0. For precision about pressure, the difference from the heat formula on [s,t] has curl solving the homogeneous heat equation with zero data, since curls of compact tests are admissible. It is tempered and continuous in distributions with polynomial growth, so the curl is zero by heat uniqueness. The difference is solenoidal and belongs to L⁴ at each positive time by the L⁴ bounds and (3). A harmonic L⁴ field on ℝ³ vanishes. This also proves the second identity.

We need a tail estimate for φ that is not a separate spectral assumption.

    |q(t,x)| ≤ C/(√t+|x|),        |e(t,x)| ≤ C t^μ/(√t+|x|).          (5)

The first bound follows directly. In the second formula of (4) take t = 1. For R = |x| ≥ 2 split the integral at |y| = R/2. Inside, the restricted kernel has L² norm ≤ C R^(−5/2), while ‖q ⊙ e‖₂ ≤ C s^(μ−1/4). Outside, |q| ≤ C/R, ‖e(s)‖₆ ≤ C s^(μ−1/4), and the L^(6/5) kernel norm is ≤ C (1−s)^(−3/4). Both integrals converge. For bounded x use ‖q(s)‖∞ ≤ C s^(−1/2) instead with the L⁶ estimate throughout. This proves the assertion for φ and hence (5).

The far field cannot vanish identically. Otherwise (4) would give q with zero L² trace and q² in spacetime L² on (0,1). Testing the heat equation with source −P div(q²) in the energy class gives zero energy, by the same approximation as in §8 (on ℝ³ use Fourier truncations and include the L² norm). Then (4) gives e = 0, contrary to normalization. The insertion in §6 is genuinely singular.

## 4. A linear inverse with a faster remainder

The time-one split above a selected growth rate already appears in [Goel, 2612.05263v2, §3.1 and Appendix A](https://hexagonmath.org/pdf/2612.05263v2). Goel uses a finite-dimensional exit argument in §5 to choose the fast coordinates by shooting. The spatial truncation and Hilbert–Schmidt argument below have the same precedent in his Lemma A.1. [Goel, 2612.06941v1, §1.2](https://hexagonmath.org/pdf/2612.06941v1) explains the conflict of such shooting with future noise and uses a bound on the full linearized evolution to avoid it. Here there is no stochastic causality constraint. We give the compactness argument for the profile in §2 and explicitly construct a bounded linear right inverse on weighted L² stresses by low and high discrete sums. The choice is compatible with analytic dependence on the prescribed autonomous force.

There exists a number

    μ < δ < min(1/8, 2μ)                                              (6)

and a linear operator R on whole-space physical stresses, depending on the terminal time T ≤ 1, such that for J continuous into L² at positive times with finite right-hand norm below,

    y = R J,      y = B_∞(q ⊙ y + J),
    sup t^(−δ) X(y,t) ≤ C sup t^(−δ) Y(J,t).                          (7)

Both suprema are over 0 < t ≤ T. The constant is independent of T. The assertion is a choice of a solution, without uniqueness in this weighted space.

Use τ = log t and ξ = x/√t. The rescaled data are Z = √t y(t,√t ·) and j = t J(t,√t ·). On the complexified solenoidal L² space, the free evolution and stress operator are

    S₀(r)f(ξ) = exp(r/2) [E_∞(exp(r)−1) f] (exp(r/2) ξ),
    D₀(r)F = −S₀(r)P div F.

The free norm is ≤ exp(−r/4). For 0 < r ≤ 1, D₀ maps L² tensors to L² and L⁴ with norms ≤ C r^(−1/2) and C r^(−7/8), respectively. The free L² to L⁴ bound is C r^(−3/8). Directly from the heat formula, evolution on [τ₀,τ₀+1] is

    Z(τ) = S₀(τ−τ₀)Z(τ₀)
           + ∫[τ₀,τ] D₀(τ−s) [Q ⊙ Z(s) + j(s)] ds.                  (8)

Here the time derivative in similarity variables has linear part L. Equivalently, one obtains (8) in the physical heat integral by changing the integration time to its logarithm. The factor from the divergence is canceled by the velocity and stress scalings and the time Jacobian.

Since Q is bounded, the Volterra operator on continuous L² paths has norm ≤ C√h on an interval of length h. Subdivision and uniqueness give a bounded evolution over a unit interval, with sup L² controlled by C times the initial L² plus sup ‖j‖₂. The estimates into L⁴ give continuity and the same bound in L⁴ at distances between 1/2 and 1 from the starting time. In particular the one-step homogeneous map M is bounded on L².

We give details of the compactness underlying the choice of rate. In M−S₀(1), omit the last h units of the integral in (8) at a cost O(√h) in operator norm. Truncate Q to a ball at a cost controlled by its exterior supremum, tending to zero. For h ≤ r ≤ 1, the operators D₀(r)(Q_truncated ⊙ ·) are Hilbert–Schmidt and norm continuous in r. Their kernels are the dilated K at heat time exp(r)−1 multiplied on the input side by a bounded compactly supported coefficient. This gives square integrability and continuity by dominated convergence. A common finite-dimensional output projection approximates all these operators to arbitrary accuracy, by a finite norm net and finite-rank approximation at the net points. Applying it to the integral costs at most that accuracy times the uniform evolution bound. Thus M−S₀(1) is compact.

The spectrum of M outside the disk of radius exp(−1/4) consists of isolated eigenvalues of finite algebraic multiplicity, with only finitely many outside any strictly larger disk. For a direct argument, fix any radius b₀ > exp(−1/4) and approximate the compact part by a finite-rank map F₀ so closely that M = A₀ + F₀ with ‖A₀‖ < b₀. For |z| > ‖A₀‖ factor zI−M as [I−F₀(zI−A₀)⁻¹] (zI−A₀). The first factor is invertible exactly when its restriction to the range of F₀ is, by splitting off that finite-dimensional range. Its finite determinant tends to one at infinity. Thus its zeros on |z| ≥ b₀ are finite in number, and the inverse has only finite-rank principal parts at the poles. Choose δ in (6) with the circle |z| = exp(δ) free of spectrum. The Riesz splitting into inside and outside parts, denoted by subscripts l and h, respects conjugation. By the spectral radius formula there are aₗ < exp(δ) < aₕ, both positive, such that for k ≥ 0,

    ‖Mₗ^k‖ ≤ C aₗ^k,       ‖Mₕ^(−k)‖ ≤ C aₕ^(−k).

Only the finite-dimensional outside part is inverted. A zero outside space is allowed. These facts are elementary spectral theory of a bounded map, with no spectral mapping assertion about the unbounded generator.

Set τₙ = log T + n for integers n ≤ 0. Denote the zero-initial-data output of (8) on step n by fₙ, n < 0. If sup exp(−δτ)‖j(τ)‖₂ = N, then ‖fₙ‖₂ ≤ C N exp(δτₙ). Solve Zₙ₊₁ = M Zₙ + fₙ by

    Zₙ,l =  Σ_{k < n}     Mₗ^(n−1−k) fₖ,l,
    Zₙ,h = −Σ_{n ≤ k < 0} Mₕ^(n−1−k) fₖ,h.

The projected components of f include their Riesz projections. The two geometric ratios after weighting are aₗ exp(−δ) and exp(δ)/aₕ. This bounds ‖Zₙ‖₂ by C N exp(δτₙ). Interpolate in time by (8), which agrees at the step endpoints. The same estimate holds throughout in L² and also in L⁴ by restarting one half unit before any requested time. The construction preserves reality. Returning to physical variables gives the heat formula on every positive subinterval. Since ‖y(t)‖₂ ≤ C N t^(1/4+δ), and the full stress has Y ≤ C N t^δ, passage to zero by (3) proves (7).

## 5. A rough common background

Identify D with a bounded centered Voronoi cell 𝒞, up to null boundaries, so d(x,o) = |x| there. Put m(x) = 1/d(x,o). We construct V satisfying

    V = E_D(t)b + ∫₀ᵗ E_D(t−s)g ds + B_D(V²)
    with sup X₄(V) ≤ η,          sup ‖mV(t)‖₂ ≤ M_b.                 (9)

The small η will be fixed in §7. The finite constant M_b can depend on b and o. The interval can be chosen uniformly on any force ball.

Here are elementary weighted estimates. For a convolution kernel k and f, the triangle inequality gives

    m |k ∗ f| ≤ |k| ∗ |mf| + m [(d |k|) ∗ |mf|],

where d in d |k| is distance from the kernel origin. For k = Kₛ, 0 < s ≤ 1, the first term maps mf in L^(4/3) to L² with cost C s^(−7/8). For the second, on d ≥ √s use m ≤ s^(−1/2) and ‖d Kₛ‖_(4/3) ≤ C s^(−3/8). On d < √s use ‖m‖_(L² of this ball) ≤ C s^(1/4) and ‖d Kₛ‖₄ ≤ C s^(−9/8) for convolution into L∞. These bounds follow by integrating the pointwise kernel estimate on the cell. For the periodic Gaussian the same split gives a uniform L²(m² dx) bound. The ordinary L¹ norm is one and the distance-weighted L¹ and L² norms are O(√s) and O(s^(−1/4)).

In particular the weighted nonlinear output is bounded by

    C ∫₀ᵗ (t−s)^(−7/8) ‖mV(s)‖₂ ‖V(s)‖₄ ds
    ≤ C' sup ‖mV‖₂ sup X₄(V).

The force contribution in X₄ is ≤ C G t^(3/4) by the L² to L⁴ heat bound. Its weighted L² norm is ≤ C G t^(1/4) by m ∈ L² and L² to L∞ heat smoothing. Choose ε in (2) smaller than η/4. Shorten time so the sum of both linear contributions in sup X₄ is ≤ η/2. By (3) Picard iteration contracts in the ball of radius η when η is small. Iteration also gives a uniform weighted bound by the preceding integral, since C'η < 1/2. Convergence at each positive time in L⁴ gives the weighted bound for the limit by lower semicontinuity. We can impose G T^(1/4) ≤ 1. All paths here are continuous in L⁴ away from zero. The bound also shows why the location condition is useful. By (5) on 𝒞,

    Y(V ⊙ q) ≤ C M_b t^(1/4),      Y(V ⊙ e) ≤ C M_b t^(1/4+μ).

Merely making sup X₄(V) small would not give these powers.

## 6. Two corrections on a fixed cell

Choose a ball compactly contained in the interior of 𝒞. Take a smooth cutoff ρ equal to one near zero and supported in that ball, and define the periodic initial insertion

    a★ = curl [ρ(x) (a(x) × x)].                                      (10)

The potential is bounded near zero. We use a scaled cutoff supported within the chart so that the potential vanishes near the cell boundary. The identity curl(a × x) = 2a + (x·∇)a = a follows from homogeneity and solenoidality. It holds in distributions across zero, since the shrinking-sphere flux error is O(r²), or directly by distributional homogeneity. Thus a★ equals a near zero, is solenoidal, is mean zero by periodic integration, and is in L². With a fixed cutoff shape scaled to radius r the bound |a★| ≤ C/|x| gives ‖a★‖₂ ≤ C√r. In particular the background cannot cancel this insertion. The angular field is nonzero in L² by §3, so the integral of |a★|²/d(x,o)² near the center contains a positive multiple of ∫₀ʳ s⁻² ds. The cancellation choice b = −a★ fails the weighted hypothesis.

Use a second smooth cutoff χ, supported in the interior of 𝒞 and equal to one on a smaller ball about zero, with 0 ≤ χ ≤ 1. Products carrying χ can be extended by zero to ℝ³ or used on D. Put

    H(t) = E_D(t)a★ − E_∞(t)a    on 𝒞.

Then X₄(H) ≤ C_loc t^(1/8). In a small central ball the two initial fields agree in a larger ball. Their heat difference is bounded there by Gaussian tails, using the uniform local L¹ mass of the periodic extension and of a. On the remainder of 𝒞 both heat evolutions are bounded uniformly for 0 < t ≤ 1 by splitting off the separated singularities. Here and below constants marked with the suffix loc may depend on the cutoffs, the torus and M_b. We never require X₂(H) small.

Let I F be the difference (B_D F)|_𝒞 − (B_∞ F)|_𝒞 for a tensor supported in supp χ. For Y(F,s) ≤ M s^γ, γ ≥ 0,

    X(I F,t) ≤ C_loc M t^(γ+1/2).                                      (11)

Indeed the central kernel cancels. For x ∈ 𝒞 and y ∈ supp χ every noncentral translate of y has a positive uniform distance to 𝒞, and the distant images are bounded by a summable lattice tail of order four. Hence the difference is bounded in L∞ by C_loc M times the integral of s^(γ−1/4). Multiplying the resulting cell L² and L⁴ bounds by their scale factors gives (11).

For a given α define l = α e. Unknowns y on ℝ³ and d on 𝒞 both have finite norm sup t^(−δ)X, are continuous in L² ∩ L⁴ at positive times, and y is solenoidal. Use the maximum of these two norms. We impose no condition on boundary traces of d. With V from (9) set

    W = q + l + y + H + d                           on 𝒞,
    N(W) = W² + V ⊙ W,          F = χ N(W),
    d' = I F + B_D[(1−χ)N(W)]                       on 𝒞.            (12)

All cell operations in a periodic convolution use Lᵖ equivalence classes. For the next step use the newly computed d'. Put h = H + d' on 𝒞, and define a whole-space tensor and the new y by

    J = (χ−1)[q² + q ⊙ (l+y)]
        + χ [q ⊙ h + (l+y+h)² + V ⊙ (q+l+y+h)],
    y' = R J.                                                        (13)

Only the bracket following χ uses cell fields. The first line of J is defined on all of ℝ³, including the exterior of 𝒞. The order in (12)–(13) removes an otherwise large map from d to y. Formula (7) absorbs q ⊙ y. We prescribed l separately so that the inverse can act at the faster rate δ.

## 7. Uniform contraction and parameter dependence

Here are estimates including the dependence on α. They apply to |α| ≤ 2. Work on the closed unit ball of the two unknowns for 0 < t ≤ T ≤ 1. Let Δ₀ be the distance between two inputs, A₀ the absolute difference of their parameters, and Δ a difference with the **same** V.

On the support of 1−χ, including the whole-space exterior when applicable, (5) gives X₄(q) ≤ C_loc t^(1/8) and X₄(l) ≤ C_loc t^(1/8+μ), by integrating |x|⁻⁴ away from zero. The latter difference has an extra factor A₀. Shorten T so each fixed constant times T^(1/8−δ) needed for these bounds and H is ≤ 1. On 𝒞 this gives

    X₄(W) ≤ C,                  X₄(ΔW) ≤ C(t^δ Δ₀ + t^μ A₀),
    X₄(W on supp(1−χ)) ≤ C t^δ,
    X₄(ΔW on supp(1−χ)) ≤ C t^δ (Δ₀ + A₀).

Unstarred constants can be fixed independently of the insertion scale. In particular Y(F) ≤ C and Y(ΔF) ≤ C(t^δ Δ₀ + t^μ A₀). In the exterior term of (12) the product bound gives Y ≤ C(t^δ+η)t^δ and the difference has the extra factor Δ₀ + A₀. By (3) and (11),

    X(d') ≤ C_loc t^(1/2) + C(t^δ+η)t^δ,
    X(Δd') ≤ [C_loc t^(1/2) + C(t^δ+η)t^δ] (Δ₀ + A₀).                 (14)

For compact bookkeeping write κ = Cη + o(1), with o(1) tending to zero as T ↓ 0 for the fixed data and cutoffs. Different occurrences can increase the fixed constants. By (14), X₄(h) ≤ κ t^δ and X₄(Δh) ≤ κ t^δ (Δ₀+A₀). Choose η and then T small enough that κ ≤ 1 in these two estimates.

For clarity the contributions to Y(J) in (13) are bounded as follows. The last column bounds the difference after division by Δ₀+A₀, with zero differences understood when the divisor vanishes.

| Tensor, with its indicated cutoff | Size | Difference divided by Δ₀+A₀ |
|---|---|---|
| (χ−1)q² | C_loc t^(1/4) | 0 |
| (χ−1) q ⊙ (l+y) | C_loc t^(1/8+μ) | C_loc t^(1/8+μ) |
| χ q ⊙ h | C κ t^δ | C κ t^δ |
| χ (l+y+h)² | C t^(2μ) | C t^(2μ) |
| χ V ⊙ (q+l) | C_loc t^(1/4) | C_loc t^(1/4+μ) |
| χ V ⊙ (y+h) | C η t^δ | C η t^δ |

The fifth row uses (9) and (5), including the spatial weight. In the second row it suffices to take the exterior bound on q alone. In the fourth row X₄(l+y+h) ≤ C t^μ. Thus (6), (7) and (14) give

    ‖(y',d')‖ ≤ C₁η + o(1),
    ‖Δ(y',d')‖ ≤ [C₁η + o(1)] (Δ₀ + A₀).                            (15)

Here C₁ depends on the profile, the chosen inverse and ordinary heat bounds on the torus. In particular no large cutoff constant multiplies η without a positive power of T. All o(1) estimates are uniform on the force ball, by §5. Fix η to make C₁η < 1/4 as well as satisfying §5, then shorten T to make the total < 1/2. The weighted continuous-path spaces are complete by local uniform convergence on positive subintervals. All integrals preserve the stated continuity by (3), (7), (11) and the product bounds. Thus there is a fixed point. Taking different parameters in (15) gives

    X(y_α − y_β,t) + X(d_α − d_β,t) ≤ C |α−β| t^δ.                   (16)

The construction is uniform in an entire ball of autonomous forces. It also gives analytic dependence. To justify the latter, run (9) and (12)–(13) on the complexified spaces with the same bounds, using bilinear tensor products. For (9) use the background norm sup X₄ + sup ‖mV‖₂. Picard convergence in the second summand follows by subtracting successive squares and putting m on the difference factor in **both** products, giving contraction factor ≤ 2C'η. This norm controls all V terms in the table. The integrals are bounded linear maps on the indicated weighted spaces and products are continuous bilinear maps with the displayed bounds. Iterating from zero therefore gives holomorphic polynomials in the parameters at each finite stage for (9), then holomorphic maps at each stage for (12)–(13) with the limit V. Uniform convergence on smaller open balls preserves holomorphy. Restricting to real parameters proves real analyticity into sup X₄ for the resulting velocity. The energy-space assertion follows in §8.

## 8. Exact reconstruction and admissibility

At a fixed point h = H + d. Expansion of (13) gives the whole-space identity

    q² + q ⊙ (l+y) + J = χ [(q+l+y+h)² + V ⊙ (q+l+y+h)] = F.

Adding (4), its linear second equation multiplied by α, and (7) yields

    q + l + y = E_∞(t)a + B_∞ F.

On 𝒞 add H + d using (12). Both the nonperiodic heat term and the central convolution cancel exactly. Hence

    W = E_D(t)a★ + B_D F + B_D[(1−χ)N(W)]
      = E_D(t)a★ + B_D N(W).
    U = V + W = E_D(t)(b+a★) + ∫₀ᵗ E_D(t−s)g ds + B_D(U²).           (17)

The equality is in torus L⁴ at each positive time. No derivative is taken across the boundary of the chosen cell. In particular there is no boundary distribution or free pressure term. The projection in (17) makes U solenoidal. Its spatial mean vanishes by the initial data, the force and the zero Fourier coefficient of the projected divergence. The gradient part removed by projection is recovered by the periodic pressure with zero mean satisfying −Δp = div div(U²), so (17) solves the stated weak equation.

We have sup X₄(U) < ∞. Thus ∫₀ᵀ ‖U(t)‖₄⁴ dt ≤ C ∫₀ᵀ t^(−1/2) dt < ∞ and U² belongs to spacetime L². The linear heat equation in (17) with ℋ data and right side g − P_D div(U²) in L²(0,T;H⁻¹) gives

    U ∈ C([0,T];ℋ) ∩ L²(0,T;H¹),       ∂ₜU ∈ L²(0,T;H⁻¹).

For example, project the mild formula onto finitely many modes. Testing the difference of two truncations by that difference bounds its squared C L² and L² H¹ norms by a constant times the squared L² data tail and squared L² H⁻¹ source tail, by Poincaré and Young. These tend to zero. This proves the claimed linear continuity, the strong trace b+a★, and the derivative estimate from the equation. Since sup X₄ embeds continuously in spacetime L⁴, the linear bounds and (17) also transfer analyticity to the energy norms.

For the real solutions pass to the limit in the same projected energy identities. Pairing the source with U is justified in L² H⁻¹ against L² H¹. Almost everywhere in time the convection pairing is zero by approximation of a periodic solenoidal H¹ field by smooth solenoidal fields in H¹ and hence L⁴. Consequently, for **every** 0 ≤ s ≤ t ≤ T,

    ½‖U(t)‖₂² + ∫ₛᵗ ‖∇U(r)‖₂² dr = ½‖U(s)‖₂² + ∫ₛᵗ (g,U(r)) dr.     (18)

No assumption on the time derivative of the pressure, smoothness of g, or positive-time smoothness of U is used.

## 9. Separation, rescaling and quantifiers

[Goel, 2612.05263v2, §6, pp. 12–13](https://hexagonmath.org/pdf/2612.05263v2) already separates each fixed pair on balls of radius R√t by a leading eigenmode and a faster error for each branch. Individual error estimates alone can lose uniformity on division by the parameter gap. In this construction the difference estimate (16) retains the gap. For two parameters and the same force, (12) and (16) give on the entire cell

    ‖U_α(t) − U_β(t) − (α−β)e(t)‖_(L²(𝒞))
        ≤ C |α−β| t^(1/4+δ).                                        (19)

The squared norm of e(t) divided by t^(1/2+2μ) is the integral of |φ|² over 𝒞/√t, tending to one. By (6) and the reverse triangle inequality the ratio in (1) at ν = 1 tends to one uniformly. Thus the same small time interval works even for arbitrarily close but distinct amplitudes. In fact (19) identifies the leading vector in rescaled L².

For general ν take the unit solution with force g/ν² and velocity datum b+a★, then put

    u(g,α)(t,x) = ν U(g/ν²,α)(νt,x),        p_ν(t,x) = ν² p(νt,x).

The ordinary Laplacian acquires coefficient ν, the nonlinear term and time derivative both acquire ν², and the right side is exactly g(x). The initial datum is ν(b+a★). Equation (18) becomes

    ½‖u(t)‖₂² + ν ∫ₛᵗ ‖∇u(r)‖₂² dr = ½‖u(s)‖₂² + ∫ₛᵗ (g,u(r)) dr.

Taking the unit force bound G/ν² proves (1) on the correspondingly shortened interval. First choose the background, center and insertion, then the force ball. No part of the initial velocity depends on G, g or α. Smooth solenoidal mean-zero backgrounds are dense in ℋ by heat approximation, and (10) can be made arbitrarily small in L². This proves the asserted density.

In particular b = 0 and any fixed insertion suffice. On the 2π-periodic cube one may, for example, fix the nonzero force (sin x₂, 0, 0) and use α = 0 and α = 1. No parameter of the external force is adjusted between the two solutions. The common interval answers the question as posed.

For completeness one may continue each branch as a global weak trajectory. Start Fourier Galerkin approximations at T with projections of u(T) and the same projected force. Finite-mode energy equality and Poincaré give uniform L∞ L² and L² H¹ bounds on each finite interval. Every fixed Fourier coefficient is equicontinuous since the nonlinear coefficient is bounded by a frequency constant times the squared L² norm. Diagonal extraction gives weak L² convergence at every time, and strong spacetime L² by the integrated H¹ bound on high modes. This suffices to pass the tensor in distributions. Extract further for strong convergence in L² at almost every time. The energy inequality follows by lower semicontinuity for every final time, starting at T or any such strong-convergence time, with the work converging by strong spacetime convergence. Weak continuity and this inequality give strong attainment at T. Adding the inequality to the local identity across T proves the required global starting-time property. Analytic dependence and equality are asserted only on the constructed short interval.
