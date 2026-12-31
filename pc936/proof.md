# The two possible local densities of stationary coexistence in PC-936

## 1. Statement and scope

Fix dimension d ≥ 3 and parameters as in [PC-936](https://openrsi.foundation/openrsi-physics/commons/p/PC-000936/), with (A1)–(A3). Set h = δ = exp(−ε⁻³). Use coordinates x ∈ hℤᵈ and time t before the final rescaling. Write η for this process. Thus ξ at time s and position εx is η at time s/ε² and position x. This deterministic relabeling preserves the class of translation-invariant stationary laws. The nearest-neighbor clock has total rate h⁻², split equally among the 2d coordinate neighbors. The nonlinear clock has rate one and uses the five labelled inputs, focal site first, with probability aₖ of output one when their sum is k. We allow uniform sampling of the four offsets from the specified cube, including iid draws with multiplicities. The same proof covers sampling without replacement and the convention of excluding the focal site. Use the chosen sampling law consistently, including in the definition of the root below.

Write νₚ for the nearest-neighbor voter equilibrium on the integer lattice obtained by assigning independent Bernoulli(p) colors to the eventual classes of coalescing walks. Let bₓ(η) be the mean output of the nonlinear update at x minus η(x), averaging over the samples. Define

    f(p) = E_{νₚ} b₀,           g(p) = p + f(p).

Here b₀ uses integer offsets on the integer lattice. Throughout the proof L is sufficiently large and **fixed and finite**. Let a = a(L) be the smallest interior zero of f. Then a tends to the stated u* as L increases.

**Theorem.** For all sufficiently small ε there exist translation-invariant stationary laws giving zero mass to both absorbing configurations (the existence part is known). Choose *any* such law μₕ for each h. Identify its spins with integer-indexed spins when looking at a fixed stencil. Put

    ρₕ = E_{μₕ} η(0),             Mₕ(t) = hᵈ Σₓ ηₜ(x) δₓ,

where δₓ denotes unit point mass. Along any sequence h ↓ 0 on which ρₕ → ρ, we have the following joint limit.

* Mₕ(0) converges in law locally weakly to Z dx, a spatially constant random density. The law of Z is supported on {a, 1−a}, with P(Z = 1−a) = (ρ−a)/(1−2a).
* Jointly with this convergence, the spins at time zero in any fixed integer stencil converge to a sample of ν_Z conditional on Z.
* For every continuous compactly supported test φ,

      sup_{0 ≤ t ≤ h^(−1/40)} |Mₕ(t)(φ) − Mₕ(0)(φ)| → 0 in probability.

  In the question's time units this interval has length ε² exp(ε⁻³/40).

Section 9 gives the corresponding two-point formula, including the voter meeting correction at microscopic spacetime separations.

In particular, for a spin-symmetric coexistence law (always obtained by symmetrizing), the density on any fixed positive-volume diffusion-scale box with negligible boundary converges in law to the equal two-point mixture. Its variance tends to (1/2−a)². All finitely many such boxes see the **same** random value. These statements hold uniformly over the choice of symmetric stationary law by subsequences. The interval assertion concerns the evolution of spatial averages from stationarity.

This is a partial result. It leaves open whether there are stationary laws at each small positive ε with ρₕ close to the individual roots. A unique symmetric law whose correlation length in diffusion units diverges is consistent with the theorem. There is no assertion uniform over L growing with 1/h.

## 2. Input from coexistence theory

Run coalescing unit-rate simple walks from the five sampled sites in integer coordinates, including the focal site. Let π be their eventual partition. For a block i of π let nᵢ be its size. For bits z indexed by the blocks put

    Aπ(z) = a_{Σᵢ nᵢ zᵢ},      gπ(p) = E Aπ(B),      g = Eπ gπ,

with B independent Bernoulli(p) bits. In particular

    gπ′(p) = Σᵢ E [Aπ(B with i set to 1) − Aπ(B with i set to 0)].       (1)

This follows by differentiating the multilinear extension in each argument, even when several labels share that argument. Each summand is nonnegative by (A2). Both absorbing values are exact. Complementation gives f(1−p) = −f(p). The probability of any merger tends to zero as L increases. Indeed each pair's initial distance escapes every fixed ball in probability, and the hitting probability of zero by the difference walk tends to zero at infinity by transience and the heat kernel bound below. Thus, coefficientwise, f tends to the independent-input drift

    φ(p) = p(1−p)(1−2p) [b₁ + (b₂−b₁)p(1−p)].

Here b₁ = 5a₁−1 and b₂ = 10a₂−4, as is seen by averaging aₖ against Binomial(5,p) and subtracting p. By (A1), b₁ > 0 and 0 < b₁/(b₁−b₂) < 1/4. All five roots are simple. For large fixed L the endpoint and middle roots persist by symmetry and absorption, with positive derivative, and the other two are a and 1−a with negative derivative. In particular f > 0 on (0,a). We will not need the extra concavity condition (A3).

We use [Cox, Durrett and Perkins, *Voter Model Perturbations and Reaction Diffusion Equations*](https://arxiv.org/pdf/1103.1676) (CDP), Proposition 1.4, Theorem 1.15 and its **proof** in §6. Numbering throughout is for that arXiv text. For comparison the existence theorem is Theorem 1.4 in the [published monograph](https://www.numdam.org/item/AST_2013__349__R1_0.pdf), with the one-sided construction on printed pp. 91–95. Here is the precise input and the check of its hypotheses.

* Their small parameter is h. Their symmetric irreducible copying kernel has covariance I/d here and finite support. Their random vector Y consists of our four offsets. The two nonnegative flip functions for respective target states 1 and 0 are aⱼ and a₄₋ⱼ when the sample sum is j. This follows from complement symmetry even if an offset equals zero. Thus (1.7) holds with the subtractive term zero, (1.8) holds by bounded range and the errors in (1.9), (1.63) vanish. We use the general theorem since CDP's example in §1.5 chooses distinct nonfocal neighbors.
* In their Assumption 1 take lower and upper targets a and 1−a, and thresholds a/2 and 1−a/2. Their Proposition 1.4 applies at a by the signs just proved. A fixed nonzero continuous bump bounded by a/2 in the starting box and zero outside provides the lower comparison. Complementation provides the upper one. The two speeds can be reduced to a common positive speed. The PDE diffusion constant is D = 1/(2d).
* The theorem supplies existence. To exclude consensus in the limit, we use the **one-sided block estimate** in its proof on printed p. 87, the one-sided analogue of (6.9) just before the appeal to (5.2). Here and only here denote their growing block radius by R, to distinguish it from the fixed sampling radius L. With a seed of zeros, the probability of density at most 1−a+γ/4 throughout a target block in the inner cone has liminf at least 1−γ/4 as the number of steps grows, for each small fixed γ and h sufficiently small depending on γ. Density refers to their grid cells of vanishing side (4.6). This is the conclusion of the one-sided Lemma 6.2 construction with (6.9). The time step and R are positive multiples of log(1/h). The threshold separation required after Lemma 6.2 holds for small γ by our choice of thresholds.

Two details about passing from that estimate to our use of it are worth making explicit.

1. The zero consensus mass condition is (6.6). Infinitely many zeros occur almost surely by translation invariance (the event of a finite positive number would give a translation-invariant random choice of one site by choosing uniformly among them). For each fixed h, take disjoint lattice boxes of radius R+2 around a separated subsequence of zeros. There is strictly positive probability of copying the center zero throughout such a box within a unit of time. Prescribe finitely many outward tree arrows in order, with no other updates at the sites of the box. These events are conditionally independent given the start. Stationarity therefore gives a monochrome seed including the cell margin almost surely at time zero. This replaces the displacement restriction printed in CDP's Lemma 6.5 proof, which as written would preclude travel to the center from distance greater than one.
2. Condition on the initial state and use the one-sided estimate from the chosen seed as origin. By the Voronoi radius bound before CDP (5.2), with their spacing R/(2(d+1)), a target center at each level lies within R/2 of the physical origin, up to lattice rounding. For fixed h and seed it eventually lies in the inner cone. Thus for any **fixed** compact test box and small enough h a single target block contains it with a margin. No cover of an entire radius-R cube by one shifted cube of the same radius is needed. Integrating the conditional liminf and using stationarity, the test box has average at most 1−a+γ/4 plus a vanishing boundary-cell error with probability at least 1−γ/3. This reasoning only requires a measurable choice of target given the start, as the cone estimate is uniform over those targets. Complementation gives the lower bound a−γ/4 up to the same error, with the same probability, even for nonsymmetric laws.

Consequently any locally weak limit of Mₕ(0) has density between a and 1−a almost everywhere, almost surely. Indeed one can test first on a countable family of rational boxes, discard boundary cells of vanishing volume and let γ decrease to zero. This use of the box inequality matters. A bound on the expected density by itself would allow a mixture of all-zero and all-one states.

## 3. Smoothing a stationary field

Let Pₜʰ be the copying walk semigroup with generator

    Aₕ z(x) = h⁻² [(1/(2d)) Σ_{e ∈ {±e₁,…,±e_d}} z(x+he) − z(x)].

Let Pₜ denote the continuum heat semigroup with generator DΔ. For t ≥ h² the discrete kernel has maximum at most C hᵈ t^(−d/2), and its ℓ¹ distance from a translate by x is at most C min(1, |x|/√t). For clarity, coordinates are independent Poissonized one-dimensional walks. Fourier inversion with 1−cos θ ≥ 2θ²/π² on [−π,π] gives the maximum bound. The one-dimensional kernel is symmetric decreasing away from zero. This follows by approximating it by convolutions of symmetric unimodal lazy steps (symmetric unimodal laws are mixtures of centered discrete uniforms, preserved by convolution). A shift by one then has ℓ¹ cost twice the maximum. Telescoping gives the stated bound. For fixed positive t the scaled kernel divided by hᵈ converges uniformly to the Gaussian density by the same Fourier bound and dominated convergence after rescaling. Tails are tight by the second moment. We use these facts also for fixed t plus an o(1) change in time.

We record two estimates from deterministic initial data.

**Variance.** For F(η) = Σₓ w(x) cₓ(η), with summable bounded weights and cₓ translates of a bounded function of a fixed finite stencil,

    Var_η F(ηₜ) ≤ C_T t h⁻² ‖w‖²_{ℓ²},       0 ≤ t ≤ T.              (2)

The estimate also holds with extra nearest-neighbor OR updates at rate ≤ 1 on any specified finite set. To see this, bound the change in the conditional mean due to changing one spin at a remaining lag r by running the graphical ancestry backwards. Copying moves an ancestor, nonlinear clocks retain it and add four, OR clocks retain it and add one. Expected counts are bounded by ignoring coalescence and allowing rate-one extra clocks everywhere. The dominating expected counting kernel is translation invariant of mass at most exp(5r), by conditioning on the next birth. Equivalently the first-moment inequality follows by adding a nonpositive loss at coalescences. Convolution with this kernel and the stencil bounds the ℓ² norm of single-spin oscillations by C_T ‖w‖₂. The martingale of the conditional expectation of the terminal F has squared jump rate bounded by this norm squared times h⁻²+2. Integration gives (2). One may first work on periodic boxes with finitely supported weights. For fixed h and time the finitely many ancestral trees have almost surely finite size and range, giving the infinite-volume limit, followed by ℓ¹ truncation of the weights. All constants may depend on fixed L.

**Short voter comparison.** Take r = h^(1/10). For a bounded fixed stencil function c write c̄(p) = E_{νₚ} c. Uniformly over all deterministic starts and x,

    E_η cₓ(ηᵣ) = c̄(Pᵣʰ η(x)) + O(h^(1/10)).                         (3)

Indeed the probability of encountering a nonlinear clock on the copying paths is O(r). Run the voter dual for time h, or h⁻¹ in unit walk time. The cost of ignoring later meetings, or of replacing this early partition law by the eventual one, is O(h^((d−2)/2)). For each pair this follows by integrating the difference-walk heat kernel from h⁻¹ to infinity, allowing a constant factor for the mean holding time after a hit. For this bound one needs only the two-line marginal of the coalescing system, which follows the independent pair up to its first meeting. A union bound covers the fixed stencil. After the early stage use independent continuations from the surviving sites. Conditional on the early paths their colors have independent Bernoulli laws, since the start is deterministic. Each parameter differs in mean absolute error from Pᵣʰ η(x) by at most C(√h+h)/√(r−h), by translation of the kernel and the displacement bound, including a fresh length-h segment for the time difference. This proves (3).

Set s = h^(1/5), U = Pₛʰ η, B = Pₛʰ b(η). At a stationary observation time, condition on the state ζ time r earlier. Both U(x) and B(x) have conditional variance at most C r h^(d−2) s^(−d/2) by (2). By (3) their conditional means are within C(h^(1/10)+√(s/r)) of pₓ = Pᵣʰ ζ(x) and f(pₓ), respectively. This uses the translation bound to average over the additional time s. Thus

    E |B(0)−f(U(0))|² + E |U(0)−p₀|² ≤ C h^(1/10).                  (4)

From now on expectations of fields without a spatial argument mean evaluation at zero under a translation-invariant law. Products such as E[U Aₕ U] use this convention.

## 4. Dissipation and static profiles

Write H = Aₕ U + f(U). Apply stationarity to the expected energy per site

    E[−U Aₕ U / 2 + W(U)],                 W′ = −f.

The drift of U is Aₕ U+B. Spatial summation by parts in expectation (shift invariance) makes the first variation −E[H(Aₕ U+B)]. The remainder in the generator identity is bounded in absolute value by

    C(h⁻²+1) [Σ_z k(z)² + Σ_z k(z)(−Aₕ k)(z)]
        ≤ C h^(d−2) s^(−d/2) (1+1/s),                              (5)

where k is the copying kernel at time s. In fact a spin jump adds ±k translated to the jump site. The W remainder uses bounded W″. The quadratic term uses the same expected flip rate at every site and the nonnegative Dirichlet form of k. The last estimate follows by Fourier inversion with multiplier λ exp(−2sλ) ≤ C s⁻¹ exp(−sλ) for λ the symbol of −Aₕ. For fixed h all kernel sums and their generator differences converge absolutely, so the identities also follow by cylinder truncation. Combining stationarity, (4), (5) and Cauchy–Schwarz gives

    E H² + E (Aₕ U+B)² ≤ C h^(1/10),         E (Aₕ U)² ≤ C.         (6)

In d = 3 the right side of (5) is O(h^(1/2)) and it decreases faster in higher dimensions. The martingale part of U(0) has expected squared jump rate at most C h^(d−2) s^(−d/2). Doob's inequality and integration of the drift in (6) give

    E sup_{0≤t≤T} |Uₜ(0)−U₀(0)|²
       ≤ C [T² h^(1/10) + T h^(d−2) s^(−d/2)].                      (7)

This vanishes for T = h^(−1/40). Integrate the absolute change against compactly supported weights. Moving Pₛʰ to a continuous compact test changes the empirical integral by o(1) deterministically, uniformly in the configuration, by translation continuity and the walk second moment. This proves the interval claim and, in any metric for local weak convergence built from countably many such tests, gives uniform closeness to the initial profile in probability.

The laws of Mₕ(0) are relatively compact, since the masses are bounded locally and limits are dominated by dx. Write m dx for a random subsequential limit. Its law is invariant under all real translations by approximating shifts with lattice shifts. We next show

    D Δm + f(m) = 0.                                                 (8)

Here are details of the nonlinear limit. In stationary spatial L², Jensen's inequality and (6) give E|Pᵥʰ U−U|² ≤ C v² by integrating Pₜʰ Aₕ U. For fixed v > 0, Pᵥʰ U converges locally uniformly in a realization of weak profile convergence to Pᵥ m, by the Gaussian kernel convergence, tight tails and uniform translation bound. Equivalently this is a continuous-mapping argument along each convergent sequence of measures. In a compact test integral we may therefore replace f(U) by f(Pᵥʰ U) with expected absolute error O(v), pass to the limit and then let v decrease to zero using local L¹ heat approximation. The linear part passes by moving Aₕ to the smooth test. The tested residual tends to zero in L¹ by (6), proving (8) almost surely by a countable dense test family. The same smoothing argument gives joint convergence of U(0) with the profile to m(0) once m is continuous.

Indeed bounded distributional solutions have smooth representatives with bounded derivatives of every fixed order. Use m = P₁m + ∫₀¹ Pₜ f(m) dt in distributions, differentiate once using the integrable C/√t norm of the heat kernel gradient, and iterate using the polynomial f. The derivative bounds are uniform. The almost sure box bounds in §2 now hold everywhere for this representative.

## 5. A uniform lower bound on the effect of a single spin

Fix a smooth limiting profile m as above. We will show it must satisfy the stability inequality

    Qₘ(ψ) = ∫ [f′(m) ψ² − D |∇ψ|²] dx ≤ 0      for every real ψ ∈ C_c^∞.   (9)

Suppose first that Qₘ(ψ) > 0. We construct a box E, a weight w strictly positive and continuous on the closed box and zero off it, a time τ > 0 and a number q > 1. For a configuration define

    Fₕ(η) = hᵈ Σₓ w(x) η(x).

For all small h and ordered configurations η ≤ ζ sufficiently near m dx in the local weak topology, we claim

    E_ζ Fₕ(η_τ) − E_η Fₕ(η_τ) ≥ q [Fₕ(ζ)−Fₕ(η)].                      (10)

The key is a **relative** lower bound, even for a difference of one spin. An absolute hydrodynamic approximation would have an error larger than the difference.

For a single site y in E set the bit there first to 0 and then to 1 in a configuration θ. Divide the change in expected Fₕ by hᵈ. Couple by the same copy arrows, samples and threshold uniforms. Every update is monotone, so any subset of backward histories gives a lower bound on the change. Retain histories with no nonlinear mark, and those with one nonlinear mark and only voter ancestry thereafter. For now use any nonnegative weight as described above.

In the second case let r be the remaining backward time after the mark. From the five relative positions run coalescing voter walks for r. Let πᵣ be their final partition and Hᵢ the position of its ith distinct endpoint relative to the mark. Write Δᵢ A for the difference in (1) with the other bits specified. The chance of no additional marks conditional on the voter tree is at least exp(−5r), since at most five lines are active. With P acting on the restriction of w to the lattice, the resulting lower bound for the normalized change is

    e^(−τ) P_τʰ w(y)
      + ∫₀^τ e^(−τ−4r) E Σᵢ (P_{τ−r}ʰ w)(y−Hᵢ)
                  Δᵢ A_{πᵣ}((θ(y+Hⱼ−Hᵢ))_{j≠i}) dr.                 (11)

To verify the shift, sum over the output root x and the location z of its first mark. The root walk contributes the kernel at z−x and the mark density exp(−(τ−r)) dr. The ith ancestor must be at y, so z = y−Hᵢ. The endpoints are distinct after partitioning, hence at most one of them is y. Symmetry of the kernel gives the weight in (11). This summation avoids conditioning the initial configuration on a rare endpoint event.

If h ↓ 0, y → y₀ and the empirical measures of θ tend locally weakly to m dx, (11) tends to

    e^(−τ) P_τ w(y₀)
      + ∫₀^τ e^(−τ−4r) Pᵣ [g′(Pᵣ m) P_{τ−r} w](y₀) dr.              (12)

For each fixed 0 < r < τ cut at early time h as in (3). Ignore later collisions at cost o(1) in this bounded expression. The early positions tend to zero in physical units and the partition tends in law to π. Given the early history and the independent continuation of the distinguished endpoint i, the other continuations are independent. Their deterministic colors have respective means (P_{r−h}ʰ θ)(y−Hᵢ+zⱼ) for early positions zⱼ. These converge to (Pᵣ m)(y−Hᵢ) up to an error tending to zero in probability by local uniform heat convergence and tightness. Coincidences in independent continuations cause no conditioning. Each color is a function of its own independent endpoint. The distinguished displacement converges conditionally in the limit to a centered heat displacement independent of the early partition. Use (1) and sum over i. The weight convolution also converges since w is continuous except possibly on the box boundary of zero volume. The bound 5‖w‖∞ gives dominated convergence in r. This proves (12).

Put V_τ(x) = min_{0≤r≤τ} g′(Pᵣ m(x)) ≥ 0. A lower bound on (12) is (T_τ w)(y₀), where

    T_τ = e^(−τ) P_τ + e^(−5τ) ∫₀^τ Pᵣ V_τ P_{τ−r} dr.               (13)

Here V acts by multiplication. The integral is self-adjoint by reversing r. As τ ↓ 0, V_τ → g′(m) uniformly. Strong continuity of heat evolution gives

    lim_{τ↓0} ⟨ψ,(T_τ−I)ψ⟩ / τ = Qₘ(ψ),

since g′−1 = f′. Choose τ small enough for a positive quotient and take a closed cube E containing the support of ψ in its interior. The compression to E has a symmetric continuous strictly positive kernel. Indeed the integral kernel in (13) at each interior r is continuous and bounded by ‖V_τ‖∞ times the time-τ heat kernel, and the first term is strictly positive. Thus this compact self-adjoint operator has a largest eigenvalue λ > 1. Replacing a maximizing function by its absolute value can only increase its Rayleigh quotient, so we may take a nonnegative eigenfunction. Its integral equation provides a continuous version w with positive minimum on E. Extend w by zero outside.

Choose 1 < q < λ. For all small h the single-spin gain in (11) is at least q w(y) uniformly on E for configurations in some neighborhood of m dx. Otherwise take a sequence converging to m dx, h ↓ 0 and a subsequence y → y₀ ∈ E. Equations (12)–(13) give at least λw(y₀), contradicting positivity and continuity on the closed box. The neighborhood may be taken to be given by finitely many nonnegative continuous compact tests with open intervals as constraints. These generate the local weak topology on positive measures and make the neighborhood order convex. Telescoping the differing spins inside E keeps all intermediate configurations in this neighborhood. Changes outside E can only increase the final expectation. This proves (10).

## 6. A fluctuation of sufficient size costs bounded likelihood

We prove (9) by contradiction at a point m in the support of the limiting profile law. Take E, w, q, τ and the neighborhood from §5. All constants below are fixed before sending h to zero. Put σ = h^((d−2)/2). One application of (2) to Fₕ gives conditional variance at most C σ² in any fixed time interval of bounded length, given the starting configuration.

Use two ordered copies started identically. For time one only, in the upper copy add nearest-neighbor OR updates at rate β = Kσ per site of E, choosing the neighbor uniformly. An OR update replaces the focal spin by the maximum of the two spins. Here K is a large constant, so β ≤ 1 for small h. After time one use the original dynamics in both copies. The lower copy always runs the original process. The following two properties are both essential.

**Law of the upper path.** Relative to the original path from the same initial distribution the squared likelihood has expectation bounded by exp(C_E K²), uniformly in the subsequent observation time. To see this, represent each copying clock by two independent clocks of the original rate, one OR and one AND, with uniform neighbor marks. Only the OR clock can change a zero and only the AND clock can change a one. The resulting marginal generator is exactly the copying generator. Raising the OR clock rate from h⁻² to h⁻²+β in E for one unit gives the upper marginal. For a Poisson variable of mean R the likelihood of mean R+β is exp(−β)(1+β/R)^N, whose second moment is exp(β²/R). Multiply over O_E(h⁻ᵈ) sites. Taking the conditional expectation given the path only reduces the second moment. This comparison of marginal laws does not require the two-clock representation in the ordered coupling. In particular every original path event with probability o(1) still has probability o(1) for the upper path.

**Initial gain.** There exist c > 0 and a possibly smaller neighborhood of m dx such that for every common start in it,

    E [Fₕ(upper at 1) − Fₕ(lower at 1)] ≥ c Kσ.                       (14)

Here use ordinary shared copying arrows for the two copies, with extra OR clocks for the upper copy. At a root x in a smaller interior cube E′ follow a voter path back from time one. Require one extra OR proposal at z ∈ E at backward elapsed time v ∈ [1/4,1/2]. Trace the original line and the sampled nearest-neighbor line back to the initial time. Require no nonlinear marks and no other extra proposals along this tree. Conditional on voter arrows the first proposal density and exclusions contribute at least β exp(−2(1+β)) dv on this event, by total line length at most two. Equivalently integrate over the unique extra proposal with these exclusions. Distinct choices are disjoint since the original voter line itself sees exactly one. If the focal continuation ends at color zero and the neighbor at color one, the upper root is one and the lower root zero. Both colors are read in the same deterministic initial state.

For z in E and 1−v ∈ [1/2,3/4], the probability of that ordered color pair converges, along starts converging to m dx and z → z₀, v → v₀, to

    p_esc [1−P_{1−v₀}m(z₀)] P_{1−v₀}m(z₀),

where p_esc > 0 is the nonmeeting probability of two unit walks started adjacent. This follows by the early cut and independent continuations of §5, with a coalescence giving zero contribution. Transience gives strict positivity and a ≤ m ≤ 1−a gives a uniform lower bound. The probability that the first voter path is in E at v is uniformly positive on E′ by heat convergence. Integrating and summing the weights hᵈw(x) over E′ gives (14), uniformly in a neighborhood by the same subsequence argument as in §5. The constants here work for all β ≤ 1.

**Iteration.** Choose an inner open neighborhood with positive limiting probability whose finitely many test constraints have a positive margin inside the neighborhoods for (10) and (14). Let A be the event that the initial empirical measure lies there. Its probability has a positive lower limit. From stationarity of the lower process, (7) and the likelihood bound for the upper marginal, with probability 1−o(1) on A both paths stay in the neighborhood for (10) through time h^(−1/40). This follows by controlling just the finitely many tests. There is no assertion that the upper process itself is stationary.

Write dⱼ for the nonnegative difference of Fₕ at time 1+jτ. Conditional on the common start in A, (14), (2) and Var(X−Y) ≤ 2 Var X+2 Var Y imply

    P(d₀ < cKσ/2 | start) ≤ C/K².

At a step with both configurations in the neighborhood, conditional on the past, the mean of dⱼ₊₁ is at least q dⱼ and its variance at most C σ². For 1 < q₀ < q the chance of dⱼ₊₁ < q₀ dⱼ while dⱼ ≥ q₀ʲ cKσ/2, given such a past, is at most C′ q₀^(−2j)/K². Sum the first-failure bounds, choosing K large and fixed so their sum, including the initial failure, is below 1/2. This estimate is conditional on the initial state in A and stops on leaving the neighborhood. Subtract separately the o(1) probability of leaving on A. Hence with positive probability all the lower bounds hold up to any prescribed N = O(log(1/h)) steps.

But Fₕ is between zero and hᵈ Σ w ≤ C_w. Taking N just large enough that q₀ᴺ cKσ/2 > C_w contradicts this bound, since 1+Nτ < h^(−1/40) eventually. This proves (9). More precisely, if an unstable profile had positive probability in aggregate, we could choose one such smooth profile in the support since the support has full measure in this metrizable separable space. The argument rules out every such choice.

## 7. Translation invariance makes stable profiles constant

We include the rigidity argument because stability of an individual entire solution does allow interfaces. Fix a coordinate derivative v = ∂ᵢm. It is bounded and solves (DΔ + f′(m))v = 0 by (8). Let Kₘ be the time-one kernel of this linear heat equation with potential. Three facts suffice.

1. Its kernel kₘ(x,y) is symmetric, strictly positive and bounded above by C times the time-one heat kernel. Expand the semigroup with generator DΔ−1+g′(m) by iterating the heat integral equation. The term with no potential insertions is e⁻¹ times the heat kernel. Each term with n insertions is bounded by e⁻¹ ‖g′‖∞ⁿ/n! times that kernel by convolution. Reversing time proves symmetry.
2. Kₘ v = v by the bounded solution integral equation and uniqueness by iteration.
3. Kₘ is an L² contraction. Differentiate the squared L² norm along the evolution from a smooth compactly supported function. Its derivative is twice Qₘ of the evolving function, nonpositive by (9) and approximation in the first Sobolev norm. For justification, the bounded smooth potential with bounded derivatives acts boundedly on the first and second Sobolev spaces. The heat integral series converges in either space by the same factorial estimate with the multiplication norm. This justifies differentiation in L² for second-order data and extension by density.

Take the cube C_R = [−R,R]ᵈ. Apply contraction to |v| restricted to C_R and use Kₘ v = v on the full space. Subtracting gives

    0 ≤ ∫_{C_R × C_R} kₘ(x,y) (|v(x)v(y)|−v(x)v(y)) dx dy
      ≤ ∫_{C_R × C_Rᶜ} kₘ(x,y) v(x)v(y) dx dy ≤ C R^(d−1)             (15)

for R ≥ 1. The last bound follows by Gaussian domination, integrating the volume of a boundary strip of thickness |y−x|. Take expectation over m. For each fixed displacement z the expected integrand at (x,x+z) is independent of x by translation covariance. The overlap volume divided by |C_R| tends to one. Fatou's lemma after division by |C_R| shows that the expected nonnegative integrand at (0,z) vanishes for almost every z. By stationarity and Fubini this holds almost surely for almost every pair (x,y). Positivity and continuity of v imply that v never takes both signs on one profile.

In fact ∫_{C_R} |v| = |∫_{C_R} v| ≤ 2(2R)^(d−1) by integrating the derivative, for either sign. Taking expectations and using translation invariance gives E|v(0)| = 0. Repeat for each coordinate and use continuity. Thus almost surely m is constant. Equation (8) forces a zero of f in [a,1−a]. At 1/2 the derivative is positive, so a smooth bump dilated to large scale violates (9). Only a and 1−a remain.

## 8. Identifying the microscopic law

For any fixed stencil observable c and any bounded continuous test of U(0), use the stationary observation with past ζ from §3. Equation (4) allows replacement of U(0) by p₀ inside the test with error o(1). Conditional on ζ, (3) replaces c by c̄(p₀). As U(0) converges jointly with the macroscopic profile to Z, this gives the asserted conditional law on each stencil. Translation invariance gives E Mₕ(0)(φ) = ρₕ hᵈ Σ φ(x), so E Z = ρ. This determines both weights and removes the need for further subsequences. The variance and joint box claims follow by approximation since limit boundaries have zero mass.

The two limiting local values are separated for every parameter pair in the stated region once L is sufficiently large. Conditioning on the observed low or high value at a finite scale need not preserve stationarity at fixed h. Controlling phase selection at arbitrarily large spatial and temporal scales for that same h is the missing part of [Huang–Durrett, Conjecture 1.8](https://arxiv.org/pdf/2006.03090). No exchange of infinite time and vanishing mesh, or mean-curvature propagation assumption, is used here.

## 9. A space-time test for phase selection

One can read off an observable of the **actual** stationary processes. Let S be a rate-one simple walk on the integer lattice, let H₀(n) be its probability of ever visiting zero from n (including time zero), and set

    Γ(n,u) = E H₀(n+Sᵤ),                 S₀ = 0.

For every fixed C < ∞, uniformly over the stationary coexistence laws of §1, integer n with |hn| ≤ C, and 0 ≤ t ≤ h^(−1/40), one has

    Cov(η₀(0), ηₜ(hn))
       = (ρₕ−a)(1−a−ρₕ) + a(1−a) Γ(n,t/h²) + o(1).                 (16)

In particular for a symmetric law the first term is (1/2−a)². The second term vanishes if |n| + t/h² → ∞. This follows from H₀ vanishing at infinity, using the heat kernel bound for unbounded times and tightness of the displacement for bounded times. At n = 0, t = 0 the right side without the error equals ρₕ(1−ρₕ), as it must.

**Proof.** Take arbitrary sequences of the laws, sites and times in this range. Pass to subsequences on which ρₕ → ρ and hn converges. The smoothing argument after (8) gives joint convergence of U₀(0) and U₀(hn) to (Z,Z), using translation invariance for the uniform fixed-v approximation at the moving site. Equation (7) also permits replacing either time by any time up to 2h^(−1/40), with an error tending to zero in L². Recall that r = h^(1/10).

If t ≥ r, condition at t−r. By (3) the conditional mean of ηₜ(hn) differs by o(1) from Pᵣʰ η_{t−r}(hn), and by (4) this last variable is L²-close to Uₜ(hn). Since the earlier bit is measurable at t−r, the expected product differs by o(1) from E[η₀(0) U₀(hn)], which tends to E Z² by §8. Here Γ → 0.

If t < r and |n| + t/h² → ∞, put the observations at r and r+t by stationarity. Given the initial state, discard nonlinear marks on the two voter ancestries at cost at most 3r. Continuing independently in place of coalescing alters the result by at most Γ(n,t/h²). Indeed the later line first moves alone for t, then the difference walk has twice the speed but the same hitting probability. Thus the conditional product is within o(1) of

    (Pᵣʰ η₀)(0) (P_{r+t}ʰ η₀)(hn).

Each factor is L²-close to U at the corresponding observation by the proof of (4), which works unchanged for lags in [r,2r]. Again the expectation tends to E Z².

In the remaining subsequences n and t/h² stay bounded. The voter path for the later spin back to time zero incurs error at most t from nonlinear marks. Its integer displacement is tight and independent of the configuration at zero. For each fixed displacement j, the joint local limit gives limiting product expectation E Z² + H₀(n+j) E[Z(1−Z)] by eventual coalescence of a voter pair. Truncating the displacement uniformly and averaging gives the term Γ. Since E[Z(1−Z)] = a(1−a) and Var Z = (ρ−a)(1−a−ρ), subtraction of ρₕ² proves (16). These alternatives exhaust subsequences, proving uniformity.

For example take t = ε⁻² and n = 0, so the two readings in the question's final clock are **one unit apart at the same site**. The term Γ tends to zero. Existence of a choice of coexistence laws with this one autocovariance tending to zero as ε ↓ 0 is equivalent to existence of laws with densities tending to a and, by reflection, 1−a. In fact (16) forces the distance to the nearer root to vanish, and the converse follows from the same formula. This is a criterion for the fixed-L asymptotic version of phase selection. The required vanishing for a choice of stationary laws remains open.
