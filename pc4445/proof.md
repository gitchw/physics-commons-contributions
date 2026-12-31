# A one-sided test for a simple elliptic orbit on the tight three-sphere

## 1. Statement

Let α₀ = ½ Σ (xⱼ dyⱼ − yⱼ dxⱼ) on the unit S³ in ℂ², let ξ = ker α₀, and use the unit round metric. A smooth form with this kernel is a nowhere zero multiple of α₀. The sign is constant. Negating the form reverses Reeb time and inverts the return matrix, preserving the least period and the unit-circle test. Thus write the positive choice as

    α = α₀ / h,       h > 0,       m = min h,       M = max h.

At z let a(z) ≤ b(z) be the two eigenvalues in the round metric of the symmetric form on ξ(z)

    Q = 4h g|ξ + (Hess_S³ h)|ξ,       A = min a,       B = max b.       (1)

The Hessian is taken on the sphere first and then restricted. Write cₖ for the Gutt–Hutchings capacities of the closed radial domain

    W = { r z | z ∈ S³,  0 ≤ r ≤ h(z)^(−1/2) }.

The word elliptic here means that both transverse multipliers have modulus one, including ±1 and nonsemisimple endpoints. For a real symplectic plane map P this is exactly |tr P| ≤ 2, by the characteristic polynomial. We make no assertion of nonlinear stability.

**Theorem.** The first two conditions below are independent sufficient tests.

1. If B ≤ 5m, there is an elliptic orbit of **least** period c₂. In this case every closed orbit has least period at least 2π/(3m).
2. If A ≥ 3M, there is an elliptic orbit of **least** period c₁.
3. If both hold there are at least two geometrically distinct elliptic orbits.

The two constants are sharp for the respective conclusions at the specified capacity. They need not be sharp for existence somewhere. Part 1 admits a family with a positive hyperbolic orbit of index two and A/m unbounded below. The hypotheses involve no symmetry, finiteness, nondegeneracy or dynamical convexity.

The proof also gives an orbit-average test at every cₖ. In particular, failure of the conjecture requires B > 5m **and** A < 3M. No argument here rules out that remaining region.

## 2. The angular velocity in a global frame

Write J for multiplication by i and G for the round gradient of h projected onto ξ. Then

    R = 2h Jz + JG,                         |R|² = 4h² + |G|².        (2)

Indeed α₀(R) = h, and for v in ξ, dα₀(R,v) = ⟨JR,v⟩ = −dh(v). This makes dα(R,v) zero. Since R and ξ span the tangent space, these are the Reeb equations.

The antiunitary map E(z) = (−conj(z₂), conj(z₁)) gives the round orthonormal frame (E, JE) of ξ. Multiplying both columns by √h gives a symplectic frame for dα|ξ. In particular it extends over every spanning disk in S³. The radial parametrization z ↦ z/√h pulls the Liouville form back to α, so these disk trivializations compute the index used on ∂W. Equivalently the symplectic radial and Reeb pair also extends over the disk, leaving no extra winding from the ambient trivialization.

Let v be the round unit direction of a transported nonzero transverse vector. The flow preserves α and hence ξ and its symplectic form. The angle θ in either frame has derivative

    θ′ = ⟨Jv,DᵥR⟩ − ⟨JE,D_R E⟩ = 4h + Hess_S³ h(v,v) = Q(v,v).     (3)

Here D is ambient differentiation. For the first term use G = grad h − dh(Jz)Jz. The derivative of the subtracted term pairs to zero with v, so ⟨Jv,DᵥR⟩ = 2h + Hess_S³ h(v,v). For the frame term use antiunitarity, which gives ⟨JE,E(R)⟩ = −⟨Jz,R⟩ = −2h. Normalizing lengths and scaling the frame by a positive function do not change the angle.

In the symplectic frame the infinitesimal transverse matrix is J S(t), where S is symmetric because the flow is symplectic. By (3) the quadratic form of S on coordinate unit vectors is exactly (1) in the round frame. Write u for the Euclidean unit vector in the direction of a solution w in these coordinates. With q = θ′ and ρ = (log |w|)′,

    q = ⟨u,Su⟩,        ρ = ⟨u,JSu⟩,        ρ² = (b − q)(q − a).     (4)

For the last identity, diagonalize S or subtract q² from |Su|². This identity is why equality in either one-sided test is allowed. An eigenline moving at the extremal angular speed at every instant cannot expand.

## 3. A capacity at which hyperbolicity forces strict inequalities

We use the following precise inputs.

- [Gutt–Hutchings, Theorem 1.1 and Lemma 2.1](https://arxiv.org/pdf/1707.06514). On a smooth strictly star-shaped domain in ℝ⁴ with nondegenerate boundary flow, cₖ is the action of a possibly covered orbit of Conley–Zehnder index 2k+1. Monotonicity and degree-two scaling apply without nondegeneracy. On the ellipsoid π|z₁|²/d₁ + π|z₂|²/d₂ ≤ 1 the sequence lists the positive integer multiples of d₁ and d₂ together with repetitions.
- [Irie, Lemma 3.2 and Remark 3.3](https://arxiv.org/pdf/1812.01869). Smooth forms with the given cooriented distribution can be approximated smoothly by nondegenerate ones. For example, apply the lemma to generic families close to the constant family and choose a nondegenerate parameter.
- [Hutchings, §2, equation (2.2)](https://arxiv.org/pdf/0805.1240). For a hyperbolic return in a disk trivialization the index is the total change of argument of a transported return eigenvector divided by π. Iteration multiplies this integer.

Here nondegeneracy of the form excludes multiplier +1 for **every traversal**. We only apply the index selection theorem to forms meeting that hypothesis. In particular the proof does not delete or reclassify a simple orbit with multiplier −1.

The two concentric balls of squared radii 1/M and 1/m bound W from inside and outside. Thus

    π/M ≤ c₁ ≤ c₂ ≤ π/m.                                            (5)

For any k ≥ 1 put T = cₖ. There is a closed trajectory of period T satisfying at least one of the following conclusions.

- Its least-period orbit is elliptic.
- Its T-return is negative hyperbolic. If λ is the eigenvalue of greater modulus of that return and L = log |λ|, then for the integrals along this trajectory over [0,T],

      I₋ = ∫ a dt  <  (2k+1)π  <  I₊ = ∫ b dt,
      0 < L² ≤ (I₊ − (2k+1)π) ((2k+1)π − I₋).                      (6)

To prove this, take nondegenerate αⱼ = α₀/hⱼ converging smoothly to α. Their radial domains lie between dilates of W by factors tending to one. Scaling and monotonicity give Tⱼ = cₖ(Wⱼ) → T > 0. Choose the index-selected trajectories, whose periods are their actions because αⱼ(Rⱼ) = 1. Compactness gives a convergent subsequence of initial points. Smooth dependence of the flows and their derivatives, on rescaling time to [0,1], gives a closed limiting trajectory of period T and convergence of the framed paths of transverse maps.

Write T = dT₀ for its least period T₀ and a positive integer d. The T-return is the d-th power of the T₀-return. If it has unit-circle spectrum the same holds at T₀. Otherwise both returns are hyperbolic. Hyperbolicity persists along the converging endpoints. Choose expanding unit eigenvectors there converging to an expanding unit eigenvector of the limiting return, and lift their transported angles continuously. Their argument changes are (2k+1)π by the cited index formula and converge to the same value in the limit. This gives negative eigenvalues at T and forces d odd. Integrating (4) on the expanding solution and applying Cauchy–Schwarz to √(b − q) and √(q − a) gives (6), since ∫ρ dt = L > 0 and ∫q dt = (2k+1)π.

In particular the second alternative fails whenever BT ≤ (2k+1)π or AT ≥ (2k+1)π. More generally the same test works with upper or lower bounds for the integrals on closed T-trajectories. For instance b may be replaced by b + Rψ in the upper test for any smooth real ψ, since the integral of Rψ around a closed orbit is zero.

With k = 2 and B ≤ 5m, (5) gives Bc₂ ≤ 5π. With k = 1 and A ≥ 3M it gives Ac₁ ≥ 3π. These conclusions give ellipticity at the underlying prime orbit. The next step proves that the selected periods are themselves least periods.

## 4. A least-period estimate from horizontal great circles

Fix z and a round unit vector v in ξ(z). The great circle z(t) = z cos t + v sin t stays tangent to ξ because z and v are Hermitian orthogonal. For y(t) = h(z(t)), y″ + 4y is the value of (1) on the unit tangent. If Q ≤ C g on ξ, variation of constants gives, for 0 ≤ t ≤ π/2,

    y(t) ≤ C/4 + (h(z) − C/4) cos(2t) + ½ dh(v) sin(2t).             (7)

The integral of y″ + 4y − C against sin(2(t−s))/2 from s = 0 to t has nonpositive sign. For Q ≥ C g the inequality reverses.

In the upper case take any C ≥ B and choose v with dh(v) = −|G|. The minimum on this half-circle of the right side is C/4 − √((h−C/4)² + |G|²/4). It is at least m. Note that C ≥ 4m by evaluating (1) at a minimum of h. Squaring and rearranging gives

    |G|²/4 ≤ (h−m)(C/2−m−h),         m ≤ h ≤ C/2−m.                   (8)

The upper bound on h also follows directly at t = π/2. In the lower case take C = 3M, dh(v) = |G| and maximize. The maximum on the right is at most M. Hence

    |G|²/4 ≤ (M−h)(h−M/2),          M/2 ≤ h ≤ M.                    (9)

When G = 0 any horizontal unit v works. In both cases we have |G|²/4 ≤ (h−l)(u−h) with (l,u) equal to (m,C/2−m) or (M/2,M). Thus (2) yields

    |R|²/4 ≤ h² + (h−l)(u−h) = uh − l(u−h) ≤ uh.                    (10)

For a T-periodic Reeb trajectory x on the unit sphere, subtract its Euclidean mean x̄ and use Cauchy–Schwarz and the periodic Wirtinger inequality. Explicitly, the nonconstant Fourier modes have frequencies of modulus at least 2π/T, so ‖x−x̄‖₂ ≤ T ‖x′‖₂/(2π). Then

    2 ∫ h dt = ∫ ⟨J(x−x̄),x′⟩ dt ≤ T/(2π) ∫ |x′|² dt
              ≤ 2Tu/π ∫ h dt.

Consequently T ≥ π/u. Taking C = 5m in the upper case gives T ≥ 2π/(3m). Any double or higher cover there has period at least 4π/(3m), larger than c₂ by (5). This proves part 1.

In the lower case the bound is π/M. If the selected c₁-trajectory is a multiple cover then (5) and (9) force c₁ = 2π/M and T₀ = π/M. Equality in (10) along the prime orbit forces h = M there because l > 0. Thus G = 0 and this orbit is a full Hopf fiber. Choose unitary coordinates placing it on z₂ = 0. Starting at any point on this fiber with dh = 0, the reversed inequality (7) gives

    h(z) ≥ 3M/4 + (M/4) cos(2t) = M(|z₁|² + |z₂|²/2),

where z is reached at t ∈ [0,π/2] by taking the initial point with the phase of z₁ and the horizontal direction with the phase of z₂. Either phase can be arbitrary at a zero coordinate. Thus W lies inside the ellipsoid with parameters π/M and 2π/M. Its first capacity is π/M, contradicting c₁ = 2π/M by monotonicity. This proves part 2.

If both conditions hold and c₁ < c₂, the two least periods differ. If c₁ = c₂, [Gutt–Ramos–Tanny, Theorem 3](https://arxiv.org/pdf/2511.18401) for the equivariant symplectic homology capacities of a smooth star-shaped domain gives a Zoll flow with that common least period. The common time map is the identity, so all orbits count. Only this coincidence case of part 3 uses that preprint.

**A further restriction on potential counterexamples.** Take C = B in (8). Whenever B < 6m, every period is at least π/(B/2−m) > π/(2m), so both c₁ and c₂ can only be realized by prime orbits. In this range a counterexample would require two distinct simple negative hyperbolic orbits, one of index three at c₁ and one of index five at c₂. They are distinct by their indices. For the latter, the logarithm of the expanding multiplier modulus satisfies

    L² ≤ (B c₂ − 5π)(5π − A c₂)
       ≤ π² (B/m − 5) (5 + max(0,−A)/m).

This follows from (5)–(6) and B > 5m. Thus if A/m stays bounded below and B/m approaches 5 from above, this forced hyperbolic return would have both multipliers approaching −1.

## 5. A family outside dynamical convexity

Let x = Re z₂ and take

    h = 1 − ε √(δ² + x²),       ε = 1/10,       0 < δ ≤ 1/100.

Since Hess_S³ x = −x g, writing s = √(δ²+x²) gives

    Q(v,v) = 4h + ε x²/s − ε δ² dx(v)²/s³ ≤ 4 − 3εs < 4

on horizontal round unit vectors. Also m = 1 − ε√(1+δ²) > 4/5, so B < 5m. On the circle z₂ = 0, h = h₀ = 1 − εδ and dh = 0. It is a Reeb orbit of period π/h₀. In the fixed z₂-plane, (2) linearizes along it to

    w′ = J diag(2h₀ − ε/δ, 2h₀) w.

This matrix has two nonzero real eigenvalues of opposite signs, so the return is positive hyperbolic. Its eigenvectors stay on fixed rays there, while the disk frame has first column proportional to (0, exp(−2ih₀t)). The angle in that frame increases by 2π over the prime period. The index is two, violating dynamical convexity. At the same orbit the smaller value in (1) is 4h₀ − ε/δ, which tends to minus infinity. Thus the upper test places no uniform lower bound on A/m.

The strict test and this hyperbolic orbit with its index persist under sufficiently small smooth perturbations by continuity and the return-map implicit function theorem. For example, adding a sufficiently small nonzero multiple of Re z₁ breaks all nonidentity scalar rotations, as can be seen on z₂ = 0. The new form still has an elliptic orbit of least period c₂. The example also has infinitely many simple orbits, since a finite set on the standard sphere would consist of two irrationally elliptic orbits by [the two-or-infinity theorem](https://arxiv.org/pdf/2310.07636) and [the exactly-two theorem](https://arxiv.org/pdf/2102.04970).

## 6. Sharpness at the selected capacities

The following test of both endpoints treats the least-period issue separately from the location of the capacity. For r = 1 or 3 and real τ with |τ| < 1/2 put

    hᵣ,τ(z) = |z₁|² + (r/2)|z₂|² + τ Re(conj(z₁)ʳ z₂²).

These are positive on S³. For r = 3 their minimum is 1 and for r = 1 their maximum is 1, since the perturbation has magnitude at most |τ||z₂|². At τ = 0 the horizontal Hessian of |z₂|² on a unit v is 2(|v₂|²−|z₂|²) = 2(1−2|z₂|²), using |v₂|² = |z₁|². Hence Q = (2+r)g on ξ at τ = 0. For r = 3 at τ = 0 the second axis has least period 2π/3 with m = 1, attaining the period bound in part 1.

For all these parameters z(t) = (exp(2it),0) is a prime orbit of period π. In the fixed second coordinate its transverse equation from (2) is

    w′ = i r w + 2iτ exp(2irt) conj(w).

Indeed the perturbation has zero first jet on the axis and horizontal Hessian given by the quadratic term τ Re(exp(−2irt) w²). Setting w = exp(irt) u gives u′ = 2iτ conj(u), a real linear system with eigenvalues ±2τ. As r is odd the return has multipliers −exp(±2πτ). They are both −1 at zero. The return is negative hyperbolic for τ ≠ 0. On the axis Q has eigenvalues 2+r ± 2|τ|. The angle change in the disk frame on either eigenline is (2+r)π. Equality holds in the quantitative product bound (6) on this orbit for τ ≠ 0.

At τ = 0 the parameters of W are π and 2π/r. By the ellipsoid formula c₁ = π for r = 1 and c₂ = π for r = 3. The **only** trajectory of period π up to time translation is the indicated axis. Indeed the second coordinate changes sign at π under the ellipsoid flow. The transverse return −I lacks eigenvalue +1. Thus the implicit function theorem on a small transverse disk gives a unique trajectory near this orbit with period near π, up to translation, for small |τ|. This is the persisting axis itself. To see that no others enter the period window, any sequence with τ → 0 and periods tending to π has a subsequence converging to that axis by compactness and smooth flow dependence. After shifting time to the disk it must be the unique local return.

The relevant capacity tends to π by radial comparison. Section 3 produces a trajectory of exactly that period even if the form has other degeneracies. Therefore for all sufficiently small nonzero |τ| the relevant capacity equals π and only the negative hyperbolic axis realizes it. Its only positive period at or below π is its least period. Smooth convergence and the values on the axis give

- for r = 3, B/m > 5 and B/m → 5, with no elliptic trajectory of period c₂,
- for r = 1, A/M < 3 and A/M → 3, with no elliptic trajectory of period c₁.

Thus raising 5 or lowering 3 by any amount invalidates the corresponding capacity-specific assertion. These examples do not disprove PC-4445. The question for arbitrary smooth h remains open here.
