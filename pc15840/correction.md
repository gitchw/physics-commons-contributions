# PC-15840 · Proposed correction to the scattering input

**I withdraw the unconditional claims in [#16281](https://github.com/OpenRSI-Foundation/physics-commons/issues/16281) that the doubly oscillatory set has Hausdorff dimension greater than 21/5 on the reduced flow manifold and greater than 16/5 on a transverse section.**

**The physical nonlinear splitting estimate (S) in §4 remains unproved here.** With (S), the other inputs in §4 and the remaining hypotheses of the fixed proof, the argument below recovers both strict lower bounds for positive masses that are not all equal at sufficiently large normalized angular momentum. I have no counterexample to either bound.

This correction concerns [the fixed proof, especially §§2.1–2.2](https://github.com/gitchw/physics-commons-contributions/blob/58a998c46557c2572ad75b159a6b9a3e59d08f95/pc15840/proof.md). The specific source under review is [GMPS, arXiv:2207.14351v1](https://arxiv.org/pdf/2207.14351v1). I have not checked the later manuscript listed as revised by the [Annals](https://annals.math.princeton.edu/articles/23097).

I relied on the derivative estimate in GMPS Theorem 4.5 and on (48). I withdraw those uses as unconditional justifications in §2.1. The conditional argument in §§4–5 below derives the two centers and the required derivative control using splitting estimates **only at equal asymptotic labels**, without (45)–(48) or (154)–(157). The Melnikov calculation in §3 alone cannot establish (S).

## 1. What the dimension argument needs

Keep the same complete, collision-free Newtonian flow at one regular negative energy and one fixed angular momentum, with center of mass and total momentum zero and rotations removed. Normalize the limiting inner action to one, reflect if needed and put T = Θ − 1. Denote the past center label by z = η and its conjugate by ξ. The inner pair has unequal masses.

A sufficient input to the fixed proof is two smooth transverse channel graphs over a disk with the regular finite passages of its §2.2. Their center maps S₀ and S₁ have fixed points a₀ and a₁. Write d = |a₁ − a₀|. It suffices that d > 0, that a disk of radius 50d about a₀ fits inside the common chart, and that on this disk

    DS_b = Id + h J + o(h),      h > 0,    h → 0,      b = 0,1,            (I)

where J is the same signed quarter turn. Indeed integrate the derivative from each exact fixed point and put w = (z − a₀)/(a₁ − a₀). This gives (1) of the fixed proof in C¹, since a complex scalar commutes with J. The formula for d, a specified rate for d, a high-order normal form for S_b and the numerical leading coefficient of h are extraneous. In particular O(T⁻⁴) in the derivative suffices if h is comparable to T⁻³. No change to the exponents 5/3, 16/5 or 21/5 is involved.

## 2. Problems with the former justification

1. With the coefficients printed in GMPS Proposition 4.2, put U = T²z and Bₚ = N₃/(24√2 N₂). On bounded U-disks separated from Bₚ, the leading first harmonic is a positive scalar times Bₚ − U. A real critical phase satisfies σ = γ − ωu₀ = −arg(Bₚ − U) + o(1) modulo π, using the scalar error in (39). The negative harmonic is the conjugate of the positive one. Dividing by its complex coefficient does not eliminate the argument. At U = Aₚ = 15Bₚ and U = Aₚ + i|Aₚ − Bₚ|/2 the change modulo π tends in magnitude to arctan(1/2), while ωu₀ changes by O(T⁻²) at fixed u₀. Both points fit (44) with its small constant suitably chosen. The claimed uniform (156) and the first derivative estimate in (157) on that domain cannot hold together with these inputs. This two-point test on the larger domain alone does not disprove a derivative estimate on an exponentially smaller disk. The [argument on pp. 63–64](https://arxiv.org/pdf/2207.14351v1#page=63) explicitly invokes (157) for Theorem 4.5.
2. Even on the printed normalization, differentiating the prefactor of the zero mode with respect to ξ adds −3N₂z/[8(T + zξ)⁴] at leading order, with the common factor removed. Its derivative costs order T⁻⁴. I do not assert the O(T⁻⁵) derivative remainder after (45). In addition (39),(153) and (154) differ in the signs used to solve for displacement, and the last row of (41) interchanges the center derivatives relative to (40).
3. In (41) the displacement is fixed. Substitution of a phase-dependent displacement p into a remainder R introduces the term D_p R times ∂γ p. Bounds on D_z R at fixed displacement do not bound it. In particular a small real sup norm permits arbitrarily rapid oscillation in p. The center domains (101) and (151) are insufficient on their own to justify a Cauchy bound in this independent variable. The argument below never makes this substitution in (41).
4. There is a separate normalization issue. Equation (33) uses ν, while the exponent printed in Proposition 4.2 and (39)–(41) uses the distinct symbol ν̃ of (8). On making the canonical length changes on p. 14 and dividing energy by μ₂[m₂(m₀+m₁)]², the inner Kepler coefficient computed from (6) is μ₁(m₀m₁)²/{μ₂[m₂(m₀+m₁)]²}. An exponential error estimate must use the actual fast frequency. One cannot replace its coefficient in an exponent by a generic positive constant when comparing two exponentially small quantities.

## 3. Independent check of the two leading centers

This section computes the **linear Melnikov data**. It also gives the conversion for the two multipoles as printed on [p. 101](https://arxiv.org/pdf/2207.14351v1#page=101). Use f > 0 for the actual limiting inner frequency in the time units of the scaled outer Kepler problem and write G = T + |z|², ω = f G³. Use signed constants Q₂,Q₃ for the multipoles of the perturbing Hamiltonian, so that the terms of degrees two and three, before multiplication by the outer time factor G³, are

    Q₂ ρ² (1 + 3 cos(2θ))/(4 R³),
    Q₃ ρ³ (3 cos θ + 5 cos(3θ))/(8 R⁴).

Here R = G²r, ρ is the inner radius and θ is the relative true longitude. In the signs of the displayed potential on p. 101, Q₂ = ν̃ N₂ and Q₃ = −ν̃ N₃. Changing the overall sign changes both. For the physical Hamiltonian in the length units on p. 14 and with the above energy divisor, put M = m₀ + m₁ and b = μ₂m₂M/(μ₁m₀m₁). Expansion of the two distances in Jacobi coordinates gives

    Q₂ = −[m₀(b m₁/M)² + m₁(b m₀/M)²]/M,
    Q₃ = −[−m₀(b m₁/M)³ + m₁(b m₀/M)³]/M.

These follow by the Legendre expansion of the two inverse distances, with a plus sign inside the first distance and a minus sign in the second. The dipoles cancel. Hence Q₂ ≠ 0 and Q₃/Q₂ = b(m₀−m₁)/M ≠ 0. Keeping Q₂,Q₃ symbolic avoids silently identifying different unit conventions.

### 3.1 Zero mode

Write u = (τ + τ³/3)/2, r = (1 + τ²)/2, du = r dτ and exp(iφ) = (τ+i)/(τ−i) from (24). Thus dφ/du = −1/r² and 1/r = 1 − cos φ. The integrals over the real passage of r⁻³ and r⁻⁴ exp(iφ) are respectively 2π and −2π. The integrals with modes 2 and 3 for the respective multipoles vanish by Fourier orthogonality.

With eccentric anomaly t and eccentricity eᵢ, use ρ = 1 − eᵢ cos t, ρ exp(iv) = cos t − eᵢ + i√(1−eᵢ²) sin t and dℓ = ρ dt. The inner means of ρ² and ρ³ exp(iv) over mean anomaly ℓ are 1 + 3eᵢ²/2 and −5eᵢ/2 + O(eᵢ³). Also eᵢ exp(iϖ) = z√(2−|z|²) for the asymptotic periapse angle ϖ. Therefore (32) gives

    L₀/π = (Q₂/2) G⁻³ (1 + 3|z|² − 3|z|⁴/2)
           + [15 Q₃/(8√2)] G⁻⁵ (z + ξ + O(|z|³)) + O(G⁻⁷).               (II)

The zero-mode tail has the indicated order with any fixed finite number of center derivatives on a smaller fixed near-circular disk. Indeed degree n carries G^(1−2n) times the integrable factor r^(−n−1), r ≥ 1/2. The inner position is analytic in the regular eccentricity variables on a uniform small neighborhood, so a geometric majorant on a larger disk also controls these derivatives. The cubic remainder inside the octupole is analytic with vanishing orders as shown.

In units πν̃ the p. 101 potential consequently gives N₂/2 and −15N₃/(8√2) in place of the N₂/8 and −15N₃/(64√2) of [p. 19](https://arxiv.org/pdf/2207.14351v1#page=19). The factors are 4 and 8. In particular, treating ξ as the conjugate Wirtinger variable, uniformly for bounded U = T²z,

    −i ∂ξ L₀ = T⁻⁵ K(U − A) + O(T⁻⁶),     K = −i 3πQ₂/2,
    A = −5 Q₃/(4√2 Q₂).                                                   (III)

The error in (III) is also O(T⁻⁶) in first U derivatives. This changes the formal balance point in the p. 101 convention from 5/8 to 5/4 in units N₃/(√2 N₂).

### 3.2 First harmonic

For the coefficient multiplying exp(iσ), let E = exp(−f T³/3), q = E T^(−1/2), p = E T^(3/2), and L₁ denote that Fourier coefficient. Here p and q denote sizes only, unrelated to the local normal variables of the fixed proof. One obtains

    L₁ = q [C(B − U) + o(1)],      B = −Q₃/(12√2 Q₂),
    C = (9√2/8) Q₂ (4√(2π)/3) f^(3/2) ≠ 0.                               (IV)

The small error inside brackets holds in C¹ in U. The opposite mode is its conjugate. Here is a derivation to check the relative factor independently of (48).

The inner Fourier coefficient at frequency one of ρ² exp(2iv) is −3eᵢ + O(eᵢ³). To check it, multiply (ρ exp(iv))² by ρ exp(−it + i eᵢ sin t) and take the constant term. That of ρ³ exp(iv) is 1 + O(eᵢ²). The factors exp(i(m−1)ϖ) for an angular mode m convert the first leading coefficient to −3√2 z and leave the second unchanged. The outer integrals for these terms are

    J₂ = 4 ∫ exp(iωu) (τ−i)⁻⁴ dτ,
    J₃ = 8 ∫ exp(iωu) (τ−i)⁻⁴ (τ+i)⁻² dτ.

Indeed the two outer angular factors are exp(2iφ) and exp(iφ). Shift the contour to Im τ = 1 − ω^(−1/2), below i, and set y = √ω(τ−i). The exponential is exp(−ω/3) exp(−y²/2 + iy³/(6√ω)). On Im y = −1 the second factor is bounded by a constant times exp(−(Re y)²/4) for large ω. Vertical sides at infinity vanish by the rational decay and the nonpositive quadratic contribution in Re τ. Dominated convergence gives

    J₂ ∼ (4√(2π)/3) ω^(3/2) exp(−ω/3),       J₃/J₂ → −1/2.

For the first integral, two integrations by parts give the integral of exp(−y²/2)/y⁴ along this line as √(2π)/3. For the second take the limiting multiplier 2/(2i)². The two leading terms of L₁ are thus

    −(9√2/8) Q₂ z G⁻³ J₂ + (3/16) Q₃ G⁻⁵ J₃.

Here G⁻² = T⁻²(1 + o(1)). Thus (3/32)/(9√2/8) = 1/(12√2). As a direct substitution check with Q₂ = 1, Q₃ = −1, the two terms cancel at U = (3/32)/(9√2/8) ≈ 0.0589255651. Substitution of 1/(24√2) leaves 3/64.

For completeness the discarded terms are small on the same contour. Denote t₀ = ω^(−1/2). Near τ = i the absolute value of r is comparable to |τ−i| ≥ t₀, and |exp(iφ)| is comparable to 1/|τ−i|. The angular mode m of multipole n in frequency one has inner coefficient O(|z|^|m−1|) in magnitude. This follows by expanding the eccentric-anomaly integrand above. At order j each correction to exp(imt) changes frequency by at most j, including the factor exp(i eᵢ sin t) and the averaging weight. The periapse factor makes the series analytic in z,ξ. The contour bound including du is

    O(E G^(1−2n) t₀^(1−n−m) |z|^|m−1|).

For n = 2 and m = 0,−2, and for n = 3 and m = −1,3,−3, this is o(q) on |z| = O(T⁻²). The same bound on the leading modes with the next eccentricity powers gives o(q) as well.

For n ≥ 4 first extract frequency one in the mean longitude in the analytic inner potential, and then insert the rotation by φ. This gives just one outer factor exp(iφ) and evaluates the inner coefficient at exp(iφ)z, exp(−iφ)ξ. Both arguments are O(T⁻¹/2) or smaller throughout the deformation. Since 1/|G²r| = O(T⁻¹/2), the tail in the scaled integrand before du is bounded near the saddle by a constant times G⁻⁷ |τ−i|⁻⁶, including that outer factor. Integration costs O(E G⁻⁷ t₀⁻⁴) = O(E T⁻¹). Away from the saddle the Gaussian supplies stronger bounds. This also justifies shifting the contour for the coefficient of the full potential.

The bounds hold for first U derivatives. One way to see this is to hold the contour fixed when differentiating. For the inner coefficients alone use Cauchy estimates on independent scaled z,ξ disks with G fixed. Differentiating G on the real slice costs O(T⁻⁴) and differentiating ω costs O(T⁻²) in U. The extra factor u in differentiating the exponential is integrable against the shifted Gaussian. Also exp(−ω/3)/E = 1 + O(T⁻²). Higher positive frequencies k ≥ 2 have the additional decay exp(−(k−1)ω/3) up to a factor of the form (constant times T^(3/2))^k times a fixed polynomial in T. This follows on the same contour, using exp(ikφ), bounded Fourier coefficients of the analytic inner potential, and the shifted Gaussian with kω. Thus summing with any fixed number of phase derivatives is harmless. Use conjugacy for negative frequencies.

In particular **A = 15B ≠ B**. With the p. 101 multipoles A, B and A−B have respective coefficients 5/4, 1/12 and 7/6 in units N₃/(√2 N₂). These statements refer to the secular balance and the first harmonic of the potential. Neither one locates a physical fixed point to exponential precision. The algebraic distance |A−B| T⁻² separates the working region from the vanishing leading harmonic. It is distinct from the exponentially small distance between two scattering fixed points.
## 4. A sufficient local input and a conditional proof

Here is a precise way to isolate the unresolved step. Use the real section u = u₀ > 0 in the graph overlap of GMPS (30), away from the radial turning point. The physical radius used for a given past label z is G(z)² r(u₀). At the same radius and λ = γ + φ(u₀), compare unstable and stable graphs with **the same** asymptotic label z. Write Δ for unstable minus stable in (Y,Λ,α,β), with β the conjugate of α. Write H = Δα and D = ΔΛ. Brackets denote phase average, superscript ° the result of subtracting that average. Use σ = γ − ω(z)u₀ and k = 3πQ₂/2, so K = −ik. Define

    l = T³ p = E T^(9/2),      q = p/T².

The following sufficient conditions concern physical graph functions. They can be weakened further as indicated below.

* **Regular graphs.** Use the regular hierarchical graph families and local normal form as in the fixed proof. In the real overlap assume polynomial C² bounds in the label for H,D and smoothness for fixed T. Use the stable estimates in §5. The ordinary graph input is separate from the exponentially accurate comparison.
* **Secular input.** In a fixed small U-disk about A assume T⁵⟨H⟩ = K(U−A) + o(1) in C¹(U). For example (III) and an o(T⁻⁵) C¹(U) error relative to the averaged linear response suffice. By contraction after division by K this gives a zero c of ⟨H⟩ with T²c = A + o(1).
* **Oscillatory input.** On z = c + l x for x in any sufficiently large fixed bounded disk require, uniformly in x, in C¹ in γ only,

      D° = −∂σ L + o(q),
      H° = −i ∂ξ (L − L₀) + o(p).                                    (S)

  Here L is the physical Melnikov integral and ∂ξ is taken at fixed σ. Reversing the overall perturbation sign changes both leading terms consistently. The essential part is a nonzero sinusoid with two simple zeros and different center responses at the zeros. No derivatives in a second independent label occur. For the **nonlinear physical system** I have not independently established (S) at the actual exponential scale, or certified the upstream normalizations and graph estimates. This is a conditional implication.

### 4.1 Removal of the mean and the label derivatives

On this disk ⟨H⟩/p = Kx + o(1) in C¹(x), by integrating from c. In particular H = O(p). The two section loops at fixed u₀ and fixed z have equal action. To see this in physical variables, each fixed-label sheet is swept by the Hamiltonian flow from a one-dimensional curve on the energy level, so its restricted two-form vanishes. Compute the action on loops farther along each tail at constant radius with the original canonical coordinates. The radial term vanishes, L tends to the limiting inner action, and the center tends in C¹ in angle to a constant by the smooth local sheet. Both action limits agree. The curves have degree one in phase by the graph parametrizations and continuation of the tail loop. Equivalently use the Poincaré invariant argument of GMPS §8.5, with the center primitive chosen for i dα ∧ dβ.

On the comparison section the radial term again vanishes. Subtracting the integrals and integrating by parts gives

    |⟨D⟩| ≤ const · sup |H| · (sup |∂γ αˢ| + sup |∂γ H|).

This follows by expanding the primitive iβ dα at αᵘ = αˢ + H. The stable derivative is O(T⁻³) by §5 and ∂γ H = O(p) by (S). Hence ⟨D⟩ = o(q). Only the oscillatory parts in (S) are needed.

By (IV), with σ₀ = γ − ω(c)u₀, the normalized functions now satisfy

    D/q = 2C Im[(B−A) exp(iσ₀)] + o(1),
    H/p = K x + i C exp(−iσ₀) + o(1).                                (V)

Indeed the derivative of the conjugate first harmonic supplies the second oscillatory term. The phase change from c to z is O(l) since D_z ω = O(1) here. The errors are uniform and C¹ in γ. They also tend to zero in first x derivatives. To justify this last statement, hold γ fixed and note that the second x derivatives of the left sides are bounded by a polynomial in T times l²/q or l²/p, both tending to zero. Take unit difference quotients in each coordinate on a slightly larger x-disk and use Taylor's theorem. The leading terms are affine in x. This real argument avoids any estimate on mixed complex displacement derivatives.

### 4.2 Matching the actual future label

Now let the future label be y = z + p v. Both components of v are real coordinates of one complex displacement. Express the stable graph at the **same physical radius and angle** as the unstable graph by §5. Write H̃,D̃ for the resulting unstable-minus-stable differences. Then on bounded x,v,

    H̃/p = K x + i C exp(−iσ₀) − v + o(1),
    D̃/q = 2C Im[(B−A) exp(iσ₀)] + o(1),                               (VI)

in C¹(x,v,γ). For the first equation the mean-value formula uses the stable center derivative Id + o(1). The correction to the second equation costs (p/q) O(T⁻³) = O(T⁻¹). The same estimates hold for a γ derivative. An x derivative of the correction from changing the stable label, after normalization, costs at most a polynomial times lp/q or l. No derivative of a splitting remainder in displacement has been used.

At the two simple zeros θ₀, θ₁ = θ₀ + π of the limiting sine, solve (VI) for (v,σ₀). The limiting derivative in these three real unknowns is block triangular with invertible diagonal blocks −Id and ±2C|B−A|, up to the sign of the slope. Uniform C¹ convergence gives unique nearby smooth branches on the compact x-disk. For example first solve the center equation by contraction in a large v-ball and then use opposite endpoint signs and strict monotonicity on two fixed small phase intervals. Differentiating gives

    v_b(x) = K x + i C exp(−iθ_b) + o(1)     in C¹(x).

Equality of Λ and the center at the common radius and phase also gives the same radial momentum by equal energy on the same radial branch. The nonsingular matching derivative says that the unstable phase curve at fixed past label crosses the stable hypersurface transversely. The stable label columns parametrize its center directions by §5. Transport between regular sections preserves this transversality. At fixed label the phase on an end section is a local coordinate on the same one-dimensional curve, by transversality of the sections to the flow. Compact subdisks give the finite charts needed in the fixed proof.

Each v_b has a zero x_b = −i C exp(−iθ_b)/K + o(1), again by contraction with invertible linear part. In particular

    a_b = c + l x_b,         d/l → 2|C/K| > 0,
    S_b(z) = z + p v_b(x),   DS_b = Id + T⁻³(K + o(1)).                (VII)

Choose the initial x-disk with radius greater than 110(1 + |C/K|) and a margin. This contains the disk of radius 50d about a₀ for large T. It is far inside the algebraic scale because T²l tends to zero. The two opposite signs come from the simple phases before any use of fixed points. The transformation in §1 now applies with h = |K| T⁻³ and J = K/|K|. For this inference the precise coefficient in (VII) is dispensable.
## 5. Ordinary stable derivatives and the section change

The estimates used here are consequences of the real stable graph approximation (93)–(94),(102) of [GMPS §§7.3–7.4](https://arxiv.org/pdf/2207.14351v1#page=37), taken as an external input **at zero label displacement**. Use a compact positive u-interval away from the turn. In the stable graph's own chart with base label y, the corrections to the center and to Λ and their first derivatives in u, phase and y, including one further phase derivative, are O(T⁻³). Here is a justification of the differentiation of the leading operator, where the frequency depends on y.

At zero graph argument the forcing components in (89) are derivatives of P₁. The real multipole series gives O(T⁻³(1+s)⁻²) along u+s, s ≥ 0, for the potential and any fixed number of phase and center derivatives at fixed fast argument. One slow derivative improves the decay by a power, since r grows as (1+s)^(2/3), its logarithmic derivative is O((1+s)⁻¹), and φ' = −1/r². For the stable integral of h(u+s, γ+ωs), a frequency derivative can introduce s ∂γ h. On integrating by parts its integral from zero to infinity equals

    − ω⁻¹ ∫₀^∞ [h + s ∂u h](u+s, γ+ωs) ds.

The boundary terms vanish. Equivalently change variable to ωs before differentiating, which gives absolutely integrable majorants even for further fixed-order derivatives. D_y ω = O(1) here and D_y² ω = O(T²), with ω comparable to T³. For an explicit check on Λ, the first term in (93) for that component is the stable integral of −∂γ P₁. Integrating once divides by ω and gives O(T⁻⁶) including first label derivatives.

For the other terms use the fundamental matrix expression (91),(93). In the real positive tail f₁ = O(T⁻¹(1+s)^(−2/3)) and f₂ = O(T⁻¹(1+s)^(−4/3)) from (77). Primitives in (91) grow at worst as O(T⁻¹(1+s)^(1/3)) with bounded integration constants on a compact initial interval. The matrix minus identity has square zero at each point by its displayed form, so its inverse obeys the same growth bound. Multiplying by the forcing preserves integrability, including after the frequency change of variable. This proves the stated coarse estimates with the remainder controlled by (102). Only polynomial bounds are needed for second label derivatives.

For fixed past z, evaluate the stable graph at y and u' determined by

    G(y)² r(u') = G(z)² r(u₀),        γ' = γ + φ(u₀) − φ(u').

Since r'(u₀) ≠ 0 and D_y G = O(T⁻²), the derivatives of u' and γ' in y are O(T⁻³). At y = z we have u' = u₀ and γ' = γ. The stable center in the original comparison coordinates, before subtracting z, is

    exp(i[φ(u')−φ(u₀)]) [y + αˢ(u',γ',y,0)].

The stable action correction is Λˢ(u',γ',y,0). Consequently their y derivatives at y = z + O(p) are respectively Id + O(T⁻³) and O(T⁻³), also with a phase derivative of the errors. The same bounds apply on a small algebraic neighborhood of y = z with y = O(T⁻²). This is a relabeling of the physical stable sheet. It does not infer any estimate in an independent complex displacement variable from (101) or (151).

## 6. Other ways to check the remaining input

### 6.1 Equal-label factorization

One sufficient test for (S) uses a factorization of the form (37) **only at zero displacement**. For clarity the following are sufficient bounds to verify, not an assertion that all of them were proved by the printed formulas. On the microscopic disk suppose

    Δ = N (M_Y, M_Λ, M_c),
    N − Id = O(T⁻³ log² T),      N₂₁ = o(T⁻³)

in C¹ in γ, with M_c in two real coordinates. Here and below C¹ in γ means the function and its first derivative, uniformly. Suppose M_Λ = −∂σ L + o(q), M_c° = −i ∂ξ(L−L₀) + o(p) in C¹ in γ and the secular input of §4 holds for physical H. Neither a derivative in displacement nor the value of the large radial error in (39) is required.

Indeed subtract the physical energies using the averaged differential along the segment joining the two graphs in (74)–(78). The resulting row has Y coefficient 1 + o(1), Λ coefficient O(T³) and center coefficient O(T⁻³), including the corresponding C¹ phase bounds on the compact real section. This follows from (76) with Y = O(T⁻³ log T), the near-circular labels and the smooth multipole estimates there. Thus the coefficient of M_Y after multiplication by N is 1 + o(1). Elimination gives

    ‖M_Y‖ ≤ const · (T³ q + log²(T) ‖M_c‖),

where the norm is C¹ in γ. The center rows now give H − M_c = o(p) + o(1) ‖M_c‖. Since ⟨H⟩ = O(p) and M_c° = O(p), absorption gives ‖M_c‖ = O(p). Thus H − M_c = o(p) and D − M_Λ = o(q), since T⁻³ log²(T) p = o(q). This proves (S) under the test. For a direct proof by this route the phase bounds on the matrix should be checked using the actual Fourier construction on the real overlap. A C⁰ bound on an unspecified matrix by itself does not imply its C¹ bound.

### 6.2 Schur complement at a true intersection

There is also a test using fixed-displacement derivatives at zeros, with no matrix derivative bound. Write δ = future minus past and use unstable minus stable throughout. If Δ = N M is a smooth invertible matching factorization, at a true intersection

    Dδ M = N⁻¹ Dδ Δ.

This identity holds at a zero because M = 0 there. For the physical difference Dδ Δ the center block is −Id + O(T⁻³) and the Λ row O(T⁻³) by §5. The Y row is O(1) by the energy relation, since the Λ derivative is multiplied by O(T³). Thus for N − Id = O(T⁻³) the center and Λ rows of Dδ M are −Id + o(1) and O(T⁻³). An extra logarithmic factor would also suffice. With this convention the leading center equation has displacement term **−δ**, consistent with the stable end condition in (30). One may negate the entire equation. Keeping a plus sign only on δ while retaining the same near-identity matrix and difference convention causes a sign inconsistency.

Write Cₘ,Lₘ for the center rows and Λ row of M. To use this test one still needs, at the actual zeros, the fixed-δ estimates

    Cₘ,z = T⁻³ K + o(T⁻³),     Cₘ,γ = O(p),
    Lₘ,z = O(p),              |Lₘ,γ| ≥ c₀ q,     c₀ > 0,

with z derivatives real, and a consistent smooth factorization. Differentiating the zero equations gives

    δ_z = −(Cₘ,δ − Cₘ,γ Lₘ,δ/Lₘ,γ)⁻¹ (Cₘ,z − Cₘ,γ Lₘ,z/Lₘ,γ).

The two corrections are O(T⁻¹) and O(E T^(7/2)), respectively. The second is o(T⁻³). This recovers the derivative estimate in (I) at the true intersections under the stated assumptions. The Schur complement does not require a bound on the derivative of the selected phase. This calculation at zeros gives no existence or common-domain result. For both we rely on (VI) under the hypotheses of §4, including the unproved physical estimate (S).

## 7. Requested scope

The arithmetic discrepancy and phase obstruction concern the cited v1 formulas. They do not give a counterexample to the claimed dimension or to existence of oscillatory motions. The reduction from local channel control to the section and flow bounds in §§3–6 of the fixed proof is separate from this issue. Subject to its other stated dynamical inputs, (I) gives the same strict lower bounds. I cannot currently certify the physical nonlinear comparison in §4 at the required exponential accuracy for all the stated masses. Pending verification, please record the numerical dimension claims as conditional. There is no claim of full dimension, an equal-mass result, or a result at small angular momentum.
