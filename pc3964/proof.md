# All late times for a prescribed sublinear target for log ‖∇ω(t)‖∞

## 1. Statement

Use the unforced Euler equations on the whole plane, with scalar curl
ω = ∂₁u₂ − ∂₂u₁, kernel K(x) = (−x₂,x₁)/(2π|x|²), and G(t) = ‖∇ω(t)‖∞. Norms without a domain are spatial norms on the whole plane. Hᵐ is the inhomogeneous L² Sobolev space.

**Theorem.** Given any function Γ from [1,∞) into [1,∞) with Γ(t)/t → 0, there is one smooth solution with

- u = K ∗ ω, u continuous in time into H³, ω continuous in time into H²,
- ω₀ integrable, bounded, with bounded gradient, noncompact support of finite area and zero integral,
- ω odd in x₂ and nonnegative for x₂ > 0,
- G bounded on bounded time intervals, and

> lim as t → ∞ of log G(t) / Γ(t) = +∞.                                      (1)

All fields are smooth jointly in time and space. One may take the sum of the initial norms ‖u₀‖H³, ‖ω₀‖H², ‖ω₀‖₁ and ‖ω₀‖W^{1,∞} arbitrarily small. The datum depends on Γ. There is no monotonicity or regularity assumption on Γ.

**Perturbation version.** Given any fixed smooth compactly supported vorticity of integral zero, the same conclusion about growth holds after adding an arbitrarily small perturbation in the norms above (including the induced velocity norm). The perturbation can avoid any prescribed ball. For a general background the symmetry and sign conclusions are dropped.

**Scope.** The bound holds at every late time for the same solution. It gives neither a fixed positive exponential rate nor the requested double exponential. Smoothness means C∞ on space-time. Global bounds of every derivative and membership in every Hᵐ are not asserted. [Chen and Zhang](https://arxiv.org/abs/2611.11705v1) (CZ) prove arbitrary prescribed sublinear comparison along a sequence, and a specific all-time rate, with stronger global regularity. Theorem 1.2 of [del Pino, Musso and Wei](https://arxiv.org/abs/2612.46662v1) (DMW) improves the explicit all-time comparison. See the [source guide](README.md).

## 2. Smooth seed and a perturbation at the critical scale

We use CZ Proposition 3.3 (1), (2), (4), with their equations (1.1) and (3.12). Fix one sufficiently small positive smoothing parameter. It gives a smooth compactly supported vorticity Q, odd in x₂, nonnegative above the axis, with velocity U = K ∗ Q. The field

    W(s,x) = U(x − s e₁),      curl W(s,x) = Q(x − s e₁)

is a traveling solution. Here e₁ = (1,0). We can and do arrange an axis point q = (b,0) with

    U(q) = e₁,                  ∂₁U₁(q) > 3/2.                              (2)

Indeed the limiting Lamb velocity is C¹ and its horizontal component on the exterior negative axis is x₁⁻² by CZ (3.4) and (3.6). At −1 its value is 1 and its derivative is 2. On a sufficiently short interval about −1 this derivative is greater than 7/4, with the values straddling 1 at the two ends. Uniform C¹ convergence in CZ (3.12) preserves the crossing and the weaker derivative bound. Oddness of the vorticity makes the vertical velocity zero on the axis. This use of the wave imposes no impulse constraint on perturbations. We do not apply the orbital stability theorem.

For any smooth compactly supported scalar f of zero integral, K ∗ f belongs to all Hᵐ. Indeed the velocity is bounded on bounded sets by local integrability of K. Subtracting K(x) in the integral at large |x| gives decay O(|x|⁻²). For higher derivatives Plancherel and the divergence and curl identities give

    ‖∇(K ∗ f)‖Hᵐ = ‖f‖Hᵐ

with the Fourier norm. In particular these observations apply to Q and to every finite sum used below.

Take a smooth radial cutoff χ on the plane, valued in [0,1], supported in the closed unit disk and equal to 1 on the disk of radius 1/2. Put

    M(z) = z₂ χ(z),             Pₕ(x) = h M((x − q)/h),       0 < h ≤ 1.
    ωₕ(0) = Q + Pₕ,             uₕ(0) = K ∗ ωₕ(0).

The perturbation is odd in x₂ and nonnegative above the axis. At q it has vertical derivative 1. Since Q vanishes on the axis and is nonnegative just above it, ∂₂ωₕ(0,q) ≥ 1. Direct changes of variables give

    ‖Pₕ‖₁ = h³ ‖M‖₁,            ‖∇Pₕ‖∞ = ‖∇M‖∞,
    ‖DᵏPₕ‖₂ = h^(2−k) ‖DᵏM‖₂,
    K ∗ Pₕ = h² (K ∗ M)((x − q)/h),        ‖K ∗ Pₕ‖₂ = h³ ‖K ∗ M‖₂.          (3)

Here Dᵏ denotes the array of derivatives of order k. Thus ωₕ(0) has uniform L¹, W^{1,∞} and H² bounds, with support in a fixed ball, and uₕ(0) has a uniform H³ bound. For k = 3 the vorticity seminorm of the perturbation costs h⁻¹. The loss matters in the infinite sum.

## 3. One interval with no loss in the initial derivative

We prove that for every finite T ≥ 1 we may choose h = h(T) so that, on one axis trajectory Xₕ starting at q,

    ∂₂ωₕ(s,Xₕ(s)) ≥ exp(s)                  for 0 ≤ s ≤ T.                  (4)

The axis derivative mechanism is the one in CZ Proposition 4.1. Their bound (4.4) has prefactor c∗(1+T)⁻⁶ and uniform bounds in all initial Sobolev norms. In (4) we shrink the marker in both coordinates and its height in the same proportion, leaving its slope unchanged. The following finite-time argument explains why.

For finite smooth data as above use classical global smooth planar Euler evolution in every velocity Hᵐ, as in CZ Lemma 2.3 and the existence argument at the start of its proof. The data are divergence free, belong to all these spaces, and have ∇u₀ in L². All finite evolutions used here meet those hypotheses. For negative times apply the same result with reversed velocity and time.

The high norm estimate needed here is

    |d ‖v‖H³ / ds| ≤ C ‖∇v‖∞ ‖v‖H³                                       (5)

for a smooth Euler velocity v, using the equivalent derivative norm. To see this, differentiate up to three times, pair with the same derivative of v and integrate. Pressure and undifferentiated transport cancel by divergence freedom. Terms with a first derivative as one factor cost at most C ‖∇v‖∞ (‖v‖H³)² in the squared norm estimate. The remaining products at order three cost C ‖D²v‖₄² ‖D³v‖₂. For f a component of ∇v, integrating div(|∇f|²∇f) against f and applying Cauchy–Schwarz gives ‖∇f‖₄² ≤ C ‖f‖∞ ‖D²f‖₂. This proves (5), with density justifying integration on the plane.

Set w = uₕ − W. Its equation has transport by uₕ and source −w·∇W up to a pressure gradient. Pairing with w gives (1/2) d(‖w‖₂²)/ds ≤ ‖∇W‖∞ ‖w‖₂². Thus (3) gives

    ‖w(s)‖₂ ≤ C h³ exp(Cs),                 s ≥ 0.

On the time interval starting at zero where ‖∇w‖∞ ≤ 1, (5) and the boundedness of ∇W give ‖w(s)‖H³ ≤ C exp(Cs). By Fourier interpolation and H^(5/2) embedding into bounded C¹ in two dimensions,

    ‖w(s)‖C¹ ≤ C ‖w(s)‖₂^(1/6) ‖w(s)‖H³^(5/6) ≤ C h^(1/2) exp(Cs).         (6)

Constants can increase between displays and are independent of h and T. The interpolation bound holds initially by (3), so the interval starts for small h. Choosing the last bound below 1/2 up to T closes the estimate by continuity. In particular uₕ → W uniformly in C¹ on every fixed finite interval.

Reflection symmetry persists by uniqueness, so Xₕ(s) stays on the axis. As W transports q to q + s e₁, Gronwall's inequality bounds |Xₕ(s) − q − s e₁| by T exp(T ‖∇U‖∞) times the supremum of ‖w‖∞ on [0,T]. Fix T first. By (2), continuity and (6), a sufficiently small h makes ∂₁(uₕ)₁(s,Xₕ(s)) ≥ 1 throughout. There is no requirement that the trajectory remain inside the original support of Pₕ.

On the axis ∂₁ωₕ = 0. Differentiating transport in x₂ and using incompressibility gives

    d [∂₂ωₕ(s,Xₕ(s))] / ds = (∂₁(uₕ)₁)(s,Xₕ(s)) ∂₂ωₕ(s,Xₕ(s)).

This proves (4), including its sign. The same trajectory may be used for the whole interval. We fix one such solution for each T and denote it by (u[T], ω[T]), with trajectory X[T].

## 4. Covering all sufficiently large times

Index by integers j ≥ J ≥ 1. Write rⱼ = 2⁻ʲ and aⱼ = rⱼ² = 4⁻ʲ. Choose finite times tⱼ recursively, with tⱼ ≥ j and successive gaps at least 1, so that for every t ≥ tⱼ,

    Γ(t) ≤ aⱼ t / (2j),              aⱼ t ≥ 2(j+1) log 2.                    (7)

Such thresholds exist by the definition of the limit Γ(t)/t → 0. No upper bound on tⱼ₊₁ in terms of tⱼ is imposed. Use the j-th interval Iⱼ = [tⱼ,tⱼ₊₁] and choose Tⱼ = aⱼ tⱼ₊₁ ≥ 1. Define an isolated solution by Euler scaling,

    Vⱼ(t,x) = aⱼ rⱼ u[Tⱼ](aⱼ t, x/rⱼ),
    Ωⱼ(t,x) = aⱼ ω[Tⱼ](aⱼ t, x/rⱼ),
    Yⱼ(t)   = rⱼ X[Tⱼ](aⱼ t).

For t in Iⱼ we have 0 ≤ aⱼ t ≤ Tⱼ. The vertical derivative gains the factor aⱼ/rⱼ = rⱼ, so (4) gives

    ∂₂Ωⱼ(t,Yⱼ(t)) ≥ rⱼ exp(aⱼ t).                                           (8)

The right side is independent of the interval's right endpoint. There is no need to compare aⱼ tⱼ with log Tⱼ.

At time zero, with constants independent of both endpoints,

    supp Ωⱼ ⊂ B(0,C rⱼ),       ‖Ωⱼ‖₁ + ‖Vⱼ‖₂ ≤ C aⱼ rⱼ²,
    ‖DᵏΩⱼ‖₂ ≤ C aⱼ rⱼ^(1−k)     (k = 0,1,2),
    ‖Ωⱼ‖W^{1,∞} + ‖Ωⱼ‖H² + ‖Vⱼ‖H³ ≤ C aⱼ/rⱼ = C rⱼ.                         (9)

These follow from (3), the two-dimensional Jacobian and the curl identity. In particular all the displayed norms are summable and the sum of the support areas is finite. The exponent aⱼ in (8) tends to zero. There is no fixed linear comparison in (7).

## 5. Separation and local smoothness

Here we use the finite separation lemma of CZ, adapting the assembly in their Lemma 2.4 to keep smoothness on compact sets without summing arbitrarily high global norms.

**Finite separation including time derivatives.** Let A and B be two of the finite smooth velocities above, write τ_d B(t,x) = B(t,x − d e₁), and let C_d be the exact evolution from A(0) + τ_d B(0). For any finite S, any integer m ≥ 3 and any nonnegative integer l,

    sup over |t| ≤ S of ‖∂ₜˡ(C_d − A − τ_d B)(t)‖Hᵐ → 0    as d → +∞.         (10)

For l = 0 this is CZ Lemma 2.3, applied also to the time reversals. A and B are in C([−S,S],Hᵏ) for every integer k, and the sum datum is again smooth and divergence free with all these norms finite. For time derivatives, use ∂ₜv = −P(v·∇v), where P is the divergence-free Fourier projection, bounded in each Hᵐ. The bilinear map on the right is continuous from H^(m+1) × H^(m+1) to Hᵐ by the Sobolev product inequality. Thus every finite solution has continuous time derivatives into every Hᵐ by induction.

Differentiate the projected equation l times. After subtraction every product either contains a derivative of the difference of order at most l in time, or is a cross product between derivatives of A and τ_d B. The first group vanishes by induction at order m+1 and uniform bounds for the other factors. The cross products vanish uniformly because the ranges of the fixed derivatives on [−S,S] are compact in H^(m+1). Approximate each range to any accuracy by finitely many smooth compactly supported functions. The translated and untranslated approximants have disjoint supports for large d. The bilinear estimate controls the errors, as in the spatial argument of CZ Lemma 2.3. This proves (10) for l+1. In addition, τ_d B tends to zero with all fixed space-time derivatives on each fixed compact cylinder. This follows by the same compact approximation and Sobolev embedding. The corresponding decay of A holds near a translated compact set.

**Induction.** Let U[J−1] be zero, or the chosen background evolution. To distinguish the finite assemblies from the isolated waves, only uppercase U with an integer index in brackets denotes an assembly. Having fixed U[j−1] and the earlier shifts, choose dⱼ large and let U[j] evolve from

    U[j−1](0) + τ_(dⱼ) Vⱼ(0).

Require the new initial vorticity support ball to be disjoint from all previous balls and the background support, to avoid the prescribed ball, and to lie outside B(0,j). Put Sⱼ = tⱼ₊₁ + j and εⱼ = 2^(−j−2). Require also

    sup over |t| ≤ Sⱼ of ‖U[j] − U[j−1] − τ_(dⱼ) Vⱼ‖H³ ≤ εⱼ,                 (11)
    ‖U[j] − U[j−1]‖Cʲ([−j,j] × closed B(0,j)) ≤ εⱼ.                         (12)

For each i ≤ j among the added indices define the compact graph

    Eᵢ = { (t, dᵢ e₁ + Yᵢ(t)) for t in Iᵢ }.

For the scalar operator ℒv = ∂₂ curl v we also require

    |ℒ U[j] − ℒ U[j−1]| ≤ εⱼ       on each Eᵢ with i < j,
    |ℒ U[j] − ℒ(τ_(dⱼ) Vⱼ)| ≤ εⱼ  on Eⱼ.                                    (13)

These requirements all hold for sufficiently large dⱼ. For (12), use (10) for l up to j and spatial order j+3, then use decay of the translated Vⱼ on that cylinder. For (13), use (10) in H⁴, which controls two continuous derivatives. On earlier graphs the translated Vⱼ has vanishing derivatives as dⱼ → ∞. On the new graph it is U[j−1] whose derivatives vanish, since the unshifted graph of Yⱼ is compact for fixed j. The finite interval [−Sⱼ,Sⱼ] includes all the relevant times. Only finitely many conditions are imposed at each step, regardless of their sizes. The field evolved at each step is the exact nonlinear solution.

**Passage to one solution.** By (12) the sequence converges in C∞ on compact subsets of space-time to a smooth u. At t = 0 its curl is the locally finite sum of the prescribed vorticities. For any fixed S, (11) controls the interaction errors in C([−S,S],H³) on the tail. The isolated velocities are summable there as well. In fact by (5) and Sobolev embedding, for Fⱼ(t) = ‖Vⱼ(t)‖H³ in the derivative norm,

    |Fⱼ′| ≤ C Fⱼ²,                 Fⱼ(0) ≤ C rⱼ.

For fixed S, once C S Fⱼ(0) ≤ 1/2, integration gives Fⱼ(t) ≤ 2Fⱼ(0) on [−S,S]. The finitely many remaining norms are finite on that interval. Thus (11) telescopes to convergence in C([−S,S],H³) to the same u. In particular ω = curl u belongs to C([−S,S],H²). Energy is finite and conserved by L² convergence of the finite evolutions at each time, including zero.

Local smooth convergence gives div u = 0 and ∂ₜω + u·∇ω = 0. Hence the smooth field −∂ₜu − u·∇u is curl free. Its line integral from the origin along straight segments gives a smooth pressure since the plane is simply connected. As u and ∇u are bounded on each finite time interval by the H³ bound, the flow is complete and area preserving. Transport yields conservation of the L¹ and L∞ norms of ω and

    G(t) ≤ G(0) exp( ∫ from min(0,t) to max(0,t) of ‖∇u(s)‖∞ ds ).

The initial gradient is bounded by (9). For the zero background odd symmetry passes to the limit. The invariant axis prevents particles from crossing it, so the sign above it is preserved.

Finally u = K ∗ ω at every point. For a fixed time and point x, the convolution tails on |x−y| > R are bounded by C/R times the vorticity L¹ norm, uniformly for all finite assemblies by (9) and transport, and for the limit. On |x−y| ≤ R use local convergence and integrability of K. Each finite solution obeys this law because its transported smooth compact vorticity has zero integral and its velocity is in L². The difference from the convolution is an L² field with zero divergence and curl, hence zero by Fourier transform. This also proves absolute convergence for the limit and excludes a hidden constant drift.

## 6. The lower bound and the perturbation size

For each fixed j, (13) and local convergence on Eⱼ imply, simultaneously at every time in Iⱼ,

    G(t) ≥ rⱼ exp(aⱼ t) − ∑_(k≥j) εₖ ≥ rⱼ exp(aⱼ t) − 1.

Pointwise tests are legitimate for the essential supremum by continuity. By (7) the first term is at least 2. Subtracting 1 therefore leaves at least half the first term. Consequently

    log G(t) ≥ aⱼ t − (j+1) log 2 ≥ aⱼ t / 2 ≥ j Γ(t).                       (14)

The closed intervals meet and cover [t_J,∞). Their indices tend to infinity, proving (1). The witnessing points in the final field need not lie on a single trajectory. The velocity, vorticity and initial datum are fixed once for all intervals.

Taking J large makes the sum of all added initial norms arbitrarily small by (9), independently of the chosen background. Each added vorticity has zero integral. Its support has positive area since Q is nonzero, and their support balls escape to infinity and are disjoint. This gives noncompact support of finite measure. The term D³Pₕ in (3) illustrates why no summability of higher global derivatives should be inferred from this construction. The small derivative errors in (12) are local. They do not assert such global summability.
