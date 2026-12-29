# Prescribing a solitary wave as a long-period limit of finite-depth gravity waves

## 1. Scope and result

The official PC-12213 statement is the two-dimensional, irrotational, finite-depth **pure-gravity** Euler problem with zero surface tension. This note follows that statement. The phrase “capillary-gravity” would describe a different problem and is not used below.

Let g > 0, let d > 0 be the far-field depth, and let c > √(gd) be the speed of a regular right-going solitary wave. Reflection gives the left-going case. We use conformal strip variables S = R × (0, 1), with Y = y + w. The function w is even in x, harmonic, zero on the bed, and tends to zero with its first two derivatives as |x| → ∞. Put a = gd/c² ∈ (0, 1).

### Theorem: regular-target subclass

Assume that the solitary wave satisfies

    (1 − 2aw)(Y_y² + w_x²) = 1  on y = 1,       (1)

that Y_y > 0 on the closed strip, and that w_x(x, 1) < 0 for x > 0. Assume also that the linearization of (1), together with Δw = 0 and w = 0 on y = 0, is an isomorphism on the even Hölder space whose derivatives vanish at infinity.

Then, for every sufficiently large conformal period T, there is an even T-periodic classical traveling-wave solution of the same finite-depth Euler equations whose conformal profile converges to w locally in C^(3,β) as T → ∞. After a uniform similarity rescaling to make the physical mean depth exactly d, and a Galilean shift chosen so that the spatial mean laboratory velocity at the bed is zero, the physical wave speeds converge to c, and the crest-centered free-surface profiles converge uniformly on every fixed horizontal interval to the prescribed solitary profile.

The linearization hypothesis is a real restriction. It is known on the small-amplitude branch constructed in Haziot–Wheeler, Theorem 7.1, and hence gives a rigorous subclass of PC-12213. The argument does not prove that every member of their global curve is regular.

### Explicit obstruction to the unrestricted statement

At a singular target, periodization alone does not force a zero of the nonlinear periodic problem. Lyapunov–Schmidt reduction gives a finite-dimensional equation p(z) = 0 for nearby solitary waves and a periodic equation p_T(z) = 0 with p_T − p → 0. The scalar model

    p(z) = z²,       p_T(z) = z² + exp(−T)

has a zero at T = ∞ but no real zero for any finite T. This is a logical obstruction, not a counterexample to Euler. A proof of the full PC-12213 statement therefore needs an additional degree, sign, variational, or transversality argument at every singular target.

## 2. Exact Euler formulation in strip variables

Let Z = X + iY be the conformal map from S to the fluid domain, normalized by X(0, 1) = 0. The Cauchy–Riemann relations are X_x = Y_y and X_y = −Y_x. For a periodic w, X(x + T, y) = X(x, y) + ℓ_T, where

    ℓ_T = ∫₀ᵀ Y_y(x, 1) dx.

The map is locally injective when Y_y > 0. The relative velocity potential is −cX. Thus the relative velocity is tangent to the bed and free surface, incompressible and irrotational. Bernoulli’s identity, in units of d and c, gives

    P = 1/2 + a(1 − Y) − 1/(2|Z′|²).

The condition P = 0 at y = 1 is exactly (1), since |Z′|² = Y_y² + Y_x². The far-field limit of a solitary wave has Z′ → 1, so adding the uniform wave velocity gives a fluid at rest at infinity.

For the irrotational specialization of Haziot–Wheeler, their first boundary equation gives w₂ = 0, and their second boundary equation is exactly (1). Their nodal property gives the stated sign of w_x. The decay and regularity are their equations (2.11g–j), and their condition (2.11k) keeps the conformal derivative nonzero.

## 3. The fixed-period problem and its linearization

For 0 < β < 1, use the even Hölder space

    X = {u in C₀^(3,β)(closed S): u(x, 0) = 0, u is even in x}.

The subscript 0 means that the function and its derivatives through order two vanish uniformly at infinity. Near a target w, write the top residual as

    G(u, a) = 1 + u_y − sqrt((1 − 2au)^−1 − u_x²)  on y = 1.

The positive square root is fixed by Y_y > 0. The map F(u, a) = (Δu, G(u, a)) is real analytic whenever 1 − 2au and the radicand are bounded below by a positive constant.

The derivative at w is

    A v = (Δv, Bv),
    Bv = v_y + b v_x − m v,
    b = w_x/Y_y,
    m = a/((1 − 2aw)² Y_y).

The coefficients converge exponentially to b = 0 and m = a. The translation mode w_x is odd, so it is absent from the even space.

### Uniform estimates

On unit strip patches, the Dirichlet condition at y = 0, the oblique condition at y = 1, and standard Schauder estimates give

    ||v||C^(3,β)(Q) ≤ C( ||Δv||C^(1,β)(Q′)
                         + ||Bv||C^(2,β)(I′)
                         + ||v||C⁰(Q′) ).

The constant depends only on coefficient bounds and the obliqueness margin. The same constant applies to periodic cylinders of period T ≥ 6 because the estimate is local.

In a tail where (b, m) is close to (0, a), choose D(y) = ε + y − κy² > 0 with D′(1) − aD(1) > 0. For a small ν > 0, D(y) exp(±νx) are strict barriers for the interior and top operators. The maximum principle on finite rectangles, followed by sending the far endpoint to infinity, gives exponential tail bounds for solutions of

    Δv = f,    Bv = g,    v = 0 on y = 0.

Consequently the coefficients of A and every solution of its homogeneous equation in the vanishing-at-infinity space have exponentially small tails in local Hölder norms.

For the limiting flat operator A₀v = (Δv, v_y − av), uniqueness follows from

    ∫S |∇v|² = a∫R |v(x, 1)|² dx
                ≤ a∫S |v_y|² < ∫S |∇v|²,

when a < 1. Standard oblique boundary regularity gives the decaying-space inverse on the line and the periodic inverse on each cylinder. A cutoff and local compactness argument transfers the estimates to the exponentially localized coefficients of A. Under the isomorphism assumption in the theorem, there is therefore a bound ||A⁻¹|| < ∞.

## 4. Periodization and persistence

Let

    w_T(x, y) = Σ[n in Z] w(x + nT, y).                         (2)

The exponential tail estimate makes the sum and all derivatives through order three converge uniformly on a period cell. It is even, T-periodic, harmonic, and zero on the bed. On a fixed core |x| ≤ T/3, w_T − w and its derivatives are O(exp(−σT)). The same is true near every translated core. Substitution into the nonlinear top condition yields

    ||F_T(w_T, a)|| ≤ C exp(−σT).                              (3)

Let A_T = D_w F_T(w_T, a) on the even periodic space. The uniform inverse estimate

    ||v||X_T ≤ C ||A_Tv||Y_T                                  (4)

holds for all large T. If (4) failed, choose T_j → ∞ and unit vectors v_j with A_Tj v_j → 0. The tail barriers prevent concentration in a flat region. Translating a point of nonvanishing size into a fixed core and using the local Schauder estimate gives a bounded nonzero solution of Av = 0 on the line, contradicting the isomorphism assumption. The remaining possibility is concentration in the flat tail, which contradicts the flat uniqueness estimate. This proves (4).

The analytic implicit-function theorem on the periodic cylinder, applied to (3) and (4), gives a unique small correction r_T with

    F_T(w_T + r_T, a) = 0,    ||r_T||X_T ≤ C exp(−σT).        (5)

Thus the periodic conformal profiles converge to w in C^(3,β) on every fixed interval. Since the conformal maps and their derivatives converge there, the free-surface profiles converge uniformly on every fixed physical horizontal interval after centering the crest.

## 5. Mean depth, current, and speed

Let D_T be the physical mean depth of the periodic solution before normalization. Local convergence and the exponentially flat complement of one period imply D_T → d. Scale all lengths by d/D_T. Euler’s equations are preserved if the speed is scaled by the square root of the same factor, so the normalized speed is

    c_T = c sqrt(d/D_T) → c.

A Galilean transformation adds a constant horizontal velocity and the same constant to the wave speed without changing the relative profile. Choose that constant to cancel the spatial mean laboratory velocity at the bed. The bed velocity differs from its far-field value only on a uniformly bounded core of each large period, so this correction is O(T⁻¹), hence tends to zero. The local profile limit and speed convergence are unchanged.

## 6. What this proves for PC-12213

The result proves the requested long-period approximation for every regular target in the stated strip class. Haziot–Wheeler’s local small-amplitude curve has an invertible linearization (their Theorem 7.1(iii)), so it is included. Kozlov–Kuznetsov’s near-critical Corollary 2.3 is a separate, stronger classification result for their near-critical regime. The Haziot–Wheeler global continuation theorem gives a curve of large solitary waves, but it does not state that the fixed-speed linearization remains invertible at every point. Therefore the argument stops at the regular subclass and does not claim the full “every solitary wave” statement.

The scalar z² + exp(−T) example above identifies exactly why compactness, global continuation, or an approximate periodic equation by itself cannot close the singular case. A complete solution must establish a nonzero local degree or another persistence mechanism at each singular solitary wave.

## References opened

* Haziot, Hur, Strauss, Toland, Wahlén, Walsh, Wheeler, “Traveling water waves — the ebb and flow of two centuries”, arXiv:2109.09208, §§5.2, 5.6, 5.7. https://arxiv.org/abs/2109.09208
* Kozlov and Kuznetsov, “The Benjamin–Lighthill Conjecture for Near-Critical Values of Bernoulli’s Constant”, Archive for Rational Mechanics and Analysis 197 (2010), 433–488, DOI 10.1007/s00205-009-0279-9. https://doi.org/10.1007/s00205-009-0279-9
* Haziot and Wheeler, “Large-Amplitude Steady Solitary Water Waves with Constant Vorticity”, Archive for Rational Mechanics and Analysis 246 (2022), 1–42, arXiv:2110.04901. https://arxiv.org/abs/2110.04901
* Kozlov, Lokharu, Wheeler, “Nonexistence of Subcritical Solitary Waves”, Archive for Rational Mechanics and Analysis 241 (2021), 535–552, arXiv:2001.10447. https://arxiv.org/abs/2001.10447
* Chen, Walsh, Wheeler, “Center Manifolds without a Phase Space for Quasilinear Problems in Elasticity, Biology, and Hydrodynamics”, arXiv:1907.04370. https://arxiv.org/abs/1907.04370
* Amick and Toland, “On periodic water-waves and their convergence to solitary waves in the long-wave limit”, Philosophical Transactions of the Royal Society A 303 (1981), 633–669, DOI 10.1098/rsta.1981.0231. https://doi.org/10.1098/rsta.1981.0231
