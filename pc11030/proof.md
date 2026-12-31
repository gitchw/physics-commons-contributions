# Finite exceptional set for analytic Cauchy data in vacuum Gowdy

## 1. Result

Use the areal foliation of a vacuum T³-Gowdy solution, with area t = exp(−τ), and let x be the coordinate on the quotient circle. Choose a regular slice τ = τ₀. Label normal curves by (x,y,z) there, with y,z the torus coordinates.

**Theorem.** Suppose the four real periodic functions P, Q, P_τ, Q_τ on that slice are real analytic and satisfy the periodic momentum constraint. There is a finite subset F of the x-circle with the following properties.

1. Off F the signed limit of P_τ is locally real analytic. On each compact subarc off F the Hubble-normalized state in the adapted orthonormal frame of Section 8 converges smoothly in space to continuous limiting data with Kasner expansion tensor. The normalized spatial derivatives of the state tend to zero there.
2. All spike-affected normal labels in the sense of [PC] lie in F × T². They have zero volume on the fixed reference slice.

The asymptotic assertions hold toward t = 0, including where that end might be extendible. The application to [PC] concerns a spacelike singular end. No claim of curvature blow-up at velocity one is required.

The local assertion used below is stronger than almost-everywhere convergence. **At every x₀, each sufficiently short open side of x₀ consists entirely of regular points**, with no exceptions on that open side. Rates there need only be uniform on compact subarcs. Compactness then gives finiteness. The proof takes analyticity at a regular time as input. Neither the singular data nor any transversality of their zeros is prescribed.

Ringström [R, §1.3] already gives reduction at a point by inversions and Gowdy-to-Ernst maps. His regular class [R, Definitions 2–4 and Theorem 2] has finitely many nondegenerate spikes and is generic within smooth Gowdy data. Here every analytic datum is allowed, including the degenerate example in Section 9. Analyticity is a restriction and no genericity in unrestricted vacuum data follows. In particular, passing to smooth limits of analytic solutions would need new estimates. See [CC, §3] for the smooth zero-set obstruction.

## 2. Equations and the pointwise input

Use [R, equations (1)–(5)] with

    g = A²(−t² dτ² + dx²) + t [ exp(P)(dy + Q dz)² + exp(−P) dz² ],
    A = exp((τ−λ)/4),     t = exp(−τ).
    U = P_τ,   V = exp(P) Q_τ,   X = t P_x,   Y = t exp(P) Q_x,
    B = exp(2P) Q_τ,     L = U² + V² + X² + Y².
    λ_τ = L,     t λ_x = 2(UX + VY).

The integral of λ_x over the circle must vanish initially. The evolution of the four variables is

    U_τ = t X_x + V² − Y²,       X_τ = t U_x − X,
    V_τ = t Y_x − UV + XY,       Y_τ = t V_x + (U−1)Y − XV.        (1)

In particular B_τ = ∂x(t² exp(2P) Q_x). Write W = (U,V,X,Y).

We use [R, Proposition 1 and §1.3], including the earlier asymptotic-velocity result cited there. For each x₀ there is a finite v ≥ 0 such that, uniformly on |x−x₀| ≤ t,

    |U| → v,       (V,X,Y) → 0.                                  (2)

If v > 0 the eventual sign of U is constant on this cone by continuity. At negative sign the inversion below gives positive sign at x₀. For local auxiliary solutions the same input applies. At a sufficiently late finite time extend smooth wave-map Cauchy data from a slightly enlarged base of the cone to the circle with a smooth cutoff. The wave-map result needs no integral constraint, and characteristic speed t gives equality on the cone. The original Gowdy evolution exists for all later τ as in [R]. Alternatively the characteristic norm of (U ± X,V ± Y) cannot increase at a spatial and sign maximum by (1), since the quadratic terms cancel in its squared norm and the linear term averages opposite signs. Differentiating then gives finite-slab continuation.

Use two local transformations, both with analytic finite-time data whenever the input has such data.

    I:  D₀ = Q² + exp(−2P),     P⋆ = P + log D₀,   Q⋆ = Q / D₀.
    G:  P⋆ = τ − P,    Q⋆_x = −B,     Q⋆_τ = −t² exp(2P) Q_x.       (3)

I is the upper half-plane isometry of [R]. The two equations for Q⋆ in G are compatible by the B equation. In (1) the action of G is exactly

    (U⋆,V⋆,X⋆,Y⋆) = (1−U,−Y,−X,−V),        B⋆ = −Q_x.              (4)

Thus G preserves the equations. I is involutive and G is involutive with the additive constant chosen to restore Q. Work on a lifted interval, with no periodicity asserted for intermediate potentials.

Orient U positively at x₀ if necessary. If v ≥ 1 apply G, reducing the absolute velocity by one by (2) and (4). Repeat and orient once more if needed. This finite process ends with either 0 < v < 1 and positive sign or v = 0. We analyze these two cases and then undo the finite list of maps.

## 3. Analytic estimates and the desired side data

For σ = ±1 put Dσ = ∂τ − σ t ∂x. A characteristic moves a real distance at most exp(−T) after time T. On a complex rectangle about x₀ of real half-width r > exp(−T) use the shrinking half-width

    r(τ) = r − exp(−T) + exp(−τ),

with fixed positive imaginary half-width. Earlier points of each backward characteristic remain in the earlier rectangles. We use suprema there, or on the real cone r = exp(−T) when specified.

Here are details of the analytic continuation argument. Systems below have diagonal real transport and polynomial sources in the unknowns. Along the characteristics the integral equations are contractions on a bounded ball in the sup norm for a sufficiently short time, since the source is Lipschitz on that ball. The iterates are holomorphic in the spatial interior and continuous up to the chosen edges. A uniform bound permits continuation by the same argument. Analytic data at τ₀ give this property on each finite slab for (1). Indeed, on the circle compare the solution at imaginary displacement h with the real one along the same characteristics. Up to a difference of one, Gronwall bounds the difference by its initial supremum times exp(C times the slab length), with C depending only on a real solution bound on the slab. Shrinking the initial strip makes this less than one half. Integrating P_τ and Q_τ recovers the analytic fields. Formula (3) gives local real analyticity at finite times for all subsequent transforms, by analytic composition and integration, or the same finite-slab argument on a cone. The infinite-time estimates below start afresh at a sufficiently late finite T. They require no lower bound on the strip width at T.

We repeatedly use a simple comparison. For a pair of transported fields satisfying

    Dσ fσ = −c fσ + aσ f₋σ + hσ,        c ≥ 0,   |aσ| ≤ d,

the maximum of the two sup norms is bounded by the scalar comparison with growth d−c and forcing max ‖hσ‖. This follows by integrating with factor exp(cτ) and applying Gronwall. It works for complex scalars and matrix norms, and for multiple pairs by taking a common maximum. Bounded holomorphic convergence at an exponential rate on a rectangle gives the same estimates for any fixed number of spatial derivatives on an interior rectangle by Cauchy's formula.

On a sufficiently short open side of x₀ we will obtain

    U → a,     (V,X,Y) → 0,     P − aτ → p,
    Q → q,     B → b,           Q_τ → 0.                            (5)

Convergence in (5) is exponentially fast with every fixed number of x derivatives on compact subarcs, allowing a smaller exponent after absorbing polynomials. We also require that

    a,  E = exp(2p),  q,  b                                         (6)

be real analytic on the open side and belong as one-sided germs at x₀ to a field specified in Section 6. Rates and bounds need not extend to x₀. Splitting into the two sides is crucial.

## 4. Positive reduced speed below one

Write uσ = U + σX and wσ = V + σY. Equation (1) gives

    Dσ uσ = (u₋σ − uσ)/2 + wσ w₋σ,
    Dσ wσ = −wσ/2 + (1/2 − U − σX) w₋σ.                            (7)

Set m = min(v,1−v) > 0. On a late real cone base both |uσ−v| and |wσ| are arbitrarily small by (2). By continuity this holds with a bound ε on a slightly wider complex rectangle as in Section 3. While |uσ−v| ≤ m/2 the second equation gives

    ‖w‖ ≤ ε exp(−m(τ−T)/2).

The first gives ‖u−v‖ ≤ ε + ε²/m. Take ε so this is strictly below m/2. The estimates continue for all time. The fixed rectangles below have real half-width strictly less than r − exp(−T) and imaginary half-width strictly less than the initial one. On a smaller fixed rectangle U_τ decays exponentially by (1) and Cauchy's formula for X_x. Hence U tends holomorphically to a, and P−aτ tends holomorphically to p. Also X = t P_x decays there. We have m/2 ≤ Re U ≤ 1−m/2. Integrating Q_τ = exp(−P)V gives a holomorphic limit q. The equation for B in Section 2 now has an exponentially decaying right side on a smaller rectangle, since t² exp(2P) decays and Q_x is bounded. This gives b. All four functions in (6) are analytic even across x₀ in this case.

## 5. Zero reduced speed, including the endpoint of integer reductions

At v = 0 the damping margin in (7) vanishes. We prove analytic scattering for the matrix current instead. We give quantitative bounds to ensure that the spatial complex neighborhood survives to infinite time.

### 5.1. Small initial current and its scaled derivative

On the real cone of (2) the sup norm of W tends to zero. Moreover

    sup |t ∂x W| → 0                                                (8)

on that cone. In fact (7) is a coupled linear averaging system plus quadratic terms. Differentiate in x. With M₁ the maximum of the four differentiated sup norms and M₀ the corresponding undifferentiated maximum, the differentiated quadratic sources have size at most 2 M₀ M₁. After a time at which M₀ ≤ 1/8 forever on the cone, comparison yields growth at most exp((τ−T₁)/4) times the finite norm at T₁. This proves (8).

At a large T make the constant target normalization

    P ↦ P − P(T,x₀),     Q ↦ exp(P(T,x₀)) [Q − Q(T,x₀)].

It leaves W unchanged. On the base |x−x₀| ≤ exp(−T) the new P and Q are uniformly small, by integration of X/t and exp(−P)Y/t. Define

    M = [ exp(P)       exp(P) Q               ]
        [ exp(P) Q     exp(−P) + exp(P) Q²    ]
    J = M⁻¹ M_τ,           K = t M⁻¹ M_x.

The matrix M is symmetric positive definite on the real axis, of determinant one. In these normalized coordinates

    J = [ U − QB     2QU + Q_τ − Q²B ]
        [ B          −U + QB         ]

and K is the same linear expression in (X,Y) in place of (U,V), using B = exp(P)V and Q_τ = exp(−P)V. Thus J,K and t times their first spatial derivatives are arbitrarily small at T on the cone base by (8) and the product rule. Enlarge slightly to a complex rectangle as in Section 3, keeping each of these four bounds ≤ ε = 10⁻⁴ in the Euclidean operator norm. This uses finite-time analyticity only after T has been chosen.

### 5.2. Uniform bounds on a complex rectangle

Direct differentiation using (1) gives

    J_τ = t K_x,      K_τ = −K + t J_x + [K,J],   [K,J] = KJ − JK.  (9)

For the first identity the 21 entry is the B equation. In the 11 entry the product terms cancel V²−Y². In the 12 entry, differentiating the 2QU and −Q²B terms cancels the products containing Q(V²−Y²), leaving 2(U Q_τ − t² P_x Q_x) + Q_ττ − t² Q_xx = 0. The second identity is obtained by commuting the two derivatives of M.

Write s = τ−T and δ = 1/100. Bootstrap both ‖J‖, ‖K‖ ≤ δ. The pair J + σK is transported with the same linear averaging as uσ and with source σ[K,J]. Its differentiated source is bounded by 4δ times the maximum of ‖∂x(J ± K)‖. Therefore

    t max ‖∂x(J ± K)‖ ≤ 2ε exp(−(1−4δ)s).
    ‖J‖ ≤ ε + 2ε/(1−4δ),
    ‖K‖ ≤ ε exp(−(1−2δ)s) + 2ε s exp(−(1−4δ)s).                    (10)

The last two estimates integrate (9) at fixed spatial argument, using ‖[K,J]‖ ≤ 2δ ‖K‖. Earlier rectangles contain the current one. Since s exp(−(1−4δ)s) ≤ 1/(1−4δ), these strict improvements close the bootstrap. The derivative estimates can first be applied on interior rectangles by differentiating the integral equations, then extended by continuity. Initial data were taken analytic on a neighborhood of the closed base. The current system can be continued by Section 3 and agrees with the original currents on the real domain by uniqueness. There is a holomorphic traceless limit J₀ with

    ‖J−J₀‖ ≤ (2ε/(1−4δ)) exp(−(1−4δ)s).

Reconstruct M by M_τ = MJ. The bounds on J and J₀ give ‖M‖ ≤ C exp(δs). Since

    ∂s [M exp(−sJ₀)] = M (J−J₀) exp(−sJ₀),

there is a holomorphic matrix C₀ of determinant one with

    M = C₀ exp(sJ₀) + O(exp(−(1−7δ)s)).                            (11)

Indeed the derivative is O(exp(−(1−6δ)s)), and undoing the exponential costs at most exp(δs). The same error estimate holds for the first time derivative of (11) by M_τ = MJ. Spatial derivatives follow on smaller rectangles.

### 5.3. Reading the data from the matrix

On the real line put d = tr(J₀²)/2 ≥ 0. Indeed tr(J²)/2 = U²+V². The eigenvalues of J₀ are ±√d, of magnitude ≤ δ. At a real point with d > 0, the skew part of C₀ exp(sJ₀) is a linear combination of exp(±s√d). At d = 0 it is affine in s since J₀² = 0. By symmetry of M and (11) this skew part decays faster than either exponential, so it vanishes identically in s. In particular C₀ and C₀J₀ are symmetric. Also C₀ exp(sJ₀) is positive definite for large s. The least eigenvalue of M on the real axis is at least 1/‖M‖ by det M = 1, larger than the error for large s. By continuity and determinant one the leading matrix is positive definite also at s = 0. Consequently J₀ is self-adjoint for C₀, and when d = 0 it is zero. This rules out a spurious nilpotent case.

If d vanishes identically near x₀, (11) gives (5) directly with a = b = 0, E equal to the square of the 11 entry of C₀ and q the ratio of its 12 and 11 entries. Otherwise, shrink the interval so that d > 0 on both punctured sides. On each side h = √d extends as a real analytic germ across x₀, possibly with different signs of the extension on the two sides, since any zero of a nonnegative nonzero analytic function has even order. Set

    A± = C₀ (Id ± J₀/h)/2,
    C₀ exp(sJ₀) = A+ exp(sh) + A− exp(−sh).

The coefficients are positive semidefinite by self-adjointness and are meromorphic germs. On a sufficiently short side either the 11 entry of A+ is everywhere positive or it vanishes identically. In the latter case its 12 entry also vanishes and the 11 entry of A− is positive. Select A+ in the former case and A− in the latter. Write c and f for the selected 11 and 12 entries, and a for the corresponding signed h. Then

    exp(p) = c exp(−Ta),     q = f/c,     b = (J₀)₂₁.

These give meromorphic germs for (6). On compact subarcs the chosen c and h are bounded away from zero. Dividing (11) and its time derivative by exp(sa) gives exponentially small errors in the first row relative to the selected coefficients, also after spatial differentiation since h is smooth and 1−7δ > δ. Taking the logarithm of the 11 entry and the ratio of 12 to 11 gives the P,Q,U and Q_τ estimates in (5). For positive a, V = exp(−P)B decays. For negative a use V = exp(P)Q_τ. Both X and Y decay by their definitions and |a| ≤ δ. In the identically zero case these estimates follow directly from J₀ = 0 and (11). Undoing the constant target normalization only scales E and b by positive constants and changes q affinely.

## 6. A one-sided nonoscillation lemma

Use real germs on one open side of the designated endpoint x₀. Start with the field of convergent real Laurent germs with finite principal part. Allow a finite tower of extensions, adjoining at each step a primitive of a member of the preceding field, and taking rational expressions. The functions are real analytic on a sufficiently short open side. Every such field is closed under differentiation, and **each element is either identically zero near the endpoint or has no zeros there**.

For the starting field this is the leading Laurent term test. Suppose the assertion holds for a field K and adjoin g with g′ in K. For a polynomial in g with coefficients in K, divide by the highest nonzero coefficient, which is eventually nowhere zero. Differentiating the resulting monic expression gives a polynomial of lower degree in g. Induct on degree. If the derivative vanishes identically, the monic expression is constant. Otherwise it eventually has derivative of one sign and has at most one zero there. Shrink again. This proves the assertion for polynomials, including ones which vanish by an algebraic relation. Inverting nonzero germs and the quotient rule prove the field and differentiation assertions. This proof allows logarithmic primitives and requires no claim of meromorphic continuation after integration.

## 7. Undoing all transformations

Assume (5)–(6) on each open side with the germ property of Section 6. Shorten each side as needed. Thus a, a−1, a+1 and q each have fixed strict sign or are identically zero. All estimates in this section are local on compact subarcs with room for differentiation.

For a > 0 a useful identity is

    R = exp(2P)(Q−q)
      = −∫₀^∞ exp(−2[P(τ+r,x)−P(τ,x)]) B(τ+r,x) dr
      → −b/(2a).                                                   (12)

This follows by integrating Q_τ. On a compact subarc a ≥ α > 0. In the integrand replace the P difference by ar and B by b. The errors, with any fixed number of spatial derivatives, are bounded by a polynomial in r times exp(−2αr) times an exponentially small function of τ by (5). This proves the asserted convergence with derivatives. Also R_τ = 2UR+B tends to zero exponentially. If a ≤ 0 throughout a side then b = 0 by (5). If a ≥ 1 throughout, then q_x = 0 since Q_x = exp(τ−P)Y.

**Undoing G.** By (4) we have

    a⋆ = 1−a,       E⋆ = 1/E,        b⋆ = −q_x,       (q⋆)_x = −b.

It remains to obtain q⋆. When a < 1, Q⋆_τ = −exp(2P−2τ) Q_x decays exponentially with derivatives. When a ≥ 1 use q_x = 0 and (12) to write Q⋆_τ = −t² (R_x − 2P_x R), again exponentially small. In either case integration gives a smooth limit with the stated derivative because Q⋆_x = −B. Hence q⋆ is analytic on the side and is allowed by one primitive extension, including any constant. All of (5) follows using (4).

**Undoing I.** For D₀ in (3) we have the exact formulas

    U⋆ = [(Q²−exp(−2P))U + 2Q Q_τ]/D₀,
    B⋆ = (exp(−2P)−Q²)B + 2QU = Q_τ − Q²B + 2QU.

The pairs (U,V) and (X,Y) are both multiplied by the same matrix

    [ c   l ],     c = (Q²−exp(−2P))/D₀,     l = 2 exp(−P) Q/D₀.
    [ l  −c ]

The following list gives the four new germs in the order (a⋆, E⋆, q⋆, b⋆).

    a > 0, q nowhere zero     (a, E q⁴, 1/q, 2qa − q²b)
    a > 0, q identically 0    (−a, 1/E, −b/(2a), 0)
    a < 0                     (−a, 1/E, 0, 2qa)
    a identically 0           (0, E(q²+1/E)², q/(q²+1/E), 0).

In the first row D₀ tends to q² and c → 1, l → 0. In the second row Q = exp(−2P) R, so D₀ = exp(−2P)(1+exp(−2P) R²) and Q⋆ = R/(1+exp(−2P) R²). This gives the stated limit and Q⋆_τ → 0 by (12). In the third row use D₀ = exp(−2P)(1+exp(2P)Q²) and Q⋆ = exp(2P)Q/(1+exp(2P)Q²). In rows two and three c → −1 and l → 0. In the last row all denominators have positive finite limits and W tends to zero. In every row the expressions just given, (5) and (12) give exponential convergence with spatial derivatives, including for Q⋆_τ by differentiation of the quotient. Thus (5)–(6) persist. Keeping E in the list avoids having to infer analyticity of an arbitrary smooth offset when an intermediate velocity is identically zero.

This completes the finite reconstruction on each side at every x₀. No zero of an intermediate denominator or change of branch can accumulate from either side, by the lemma. No uniform bound on the number of maps as the centre varies was used.

## 8. The full state, spatial derivatives and reference measure

Use the normalization of [U] in areal slicing, with an orbit-adapted frame as in [A, §3]. We give the conversion to avoid identifying area normalization with Hubble normalization. Let N = tA, n = −N⁻¹ ∂τ point toward increasing area, D = 3+L, and H = div(n)/3 = D/(12N). In the spatial orthonormal coframe

    A dx,     exp((−τ+P)/2)(dy+Q dz),      exp((−τ−P)/2) dz,

the expansion tensor (one half the spatial Lie derivative of the metric along n), divided by 3H, is

    1/D  [ L−1       0       0     ]
         [  0      2(1−U)   −2V    ]
         [  0       −2V    2(1+U)  ].

This follows by differentiating the metric at fixed coordinates before projecting. Its trace is one. The limit has diagonal entries

    (a²−1, 2(1−a), 2(1+a)) / (3+a²),                               (13)

whose squares sum to one. The Hubble-normalized shear is three times the displayed tensor minus the identity.

The Hubble-normalized frame directions are

    12t ∂x / D,
    (12/D) exp((−τ−λ−2P)/4) ∂y,
    (12/D) exp((−τ−λ+2P)/4) (∂z−Q ∂y).

By (5), λ = a²τ + λ₀(x) plus an exponentially small remainder with spatial derivatives, obtained by integrating λ_τ = L. On a side we have already allowed shortening so that a−1 and a+1 separately vanish identically or never vanish. If needed apply Section 6 once more after the last map, or directly after the reduced case when no map was needed. Thus the last two exponential factors have rates −(a+1)²/4 and −(a−1)²/4. They either decay locally uniformly with spatial derivatives or have smooth finite limits when the corresponding rate vanishes identically. This step handles the possible Taub directions without assuming all frame coefficients decay.

For clarity, writing eᵢ for the unnormalized orthonormal vectors dual to the coframe above, the spatial brackets divided by H are

    [e₁,e₂]/H = −6X e₂ / D,
    [e₁,e₃]/H = (6X e₃ − 12Y e₂) / D,       [e₂,e₃] = 0.

The normalized spatial commutator variables are linear combinations of these coefficients. Frame rotation in the orbit plane divided by H is proportional to V/D, from the antisymmetric part of the time derivative of the coframe. The only possible spatial components of acceleration and Hubble gradient are obtained from

    H⁻¹ e₁ log N = −3t λ_x / D,
    H⁻¹ e₁ log H = 12t D_x / D² + 3t λ_x / D.

These tend to zero by (5) and the constraints. If the deceleration variable is included, its value −1−n(H)/H² equals 2 + 12 D_τ/D², tending to 2 by (1). All matter variables vanish. This accounts for the frame and connection variables as well as the velocity. Each assertion holds with any fixed number of x derivatives on compact subarcs.

In particular, normalized spatial differentiation of these component fields along the first direction is (12t/D)∂x and the other two directions annihilate them. Thus the normalized spatial derivative terms go to zero on these subarcs. This estimate uses (5) and the equations independently of any measure argument.

For each x₀ take a neighborhood made of its two short sides and its centre. Choose a finite subcover of the circle and let F consist of the finitely many centres. Every point off F has a compact neighborhood inside a regular side. There the state has a continuous limit and convergence is uniform. If two labels tend to that point and τ tends to infinity, their state difference tends to zero, by two uniform errors and continuity of the limit. This excludes an order-one contrast across a shrinking region containing the label, including a permanent contrast. The derivative estimate separately excludes recurring transitions there. Even counting possible frame artifacts in F only enlarges this upper bound.

The shift is zero. The normal labels really are constant (x,y,z), and at τ₀ the induced volume is

    t₀ A(τ₀,x) dx dy dz.

It is smooth and positive. Each x fibre is a two-torus of zero three-volume, so the finite union has reference measure zero. No late-time volume or limiting Jacobian enters the proof.

## 9. A case outside the regular class

Here is a check that transversality has genuinely been removed within the analytic category. Use [KR, equations (5)–(7) and Theorem 1] with their Z = −P, X = Q, k = 1/2, X₀ = sin³ x, φ = ψ = 0. The analytic periodic low-velocity solution has

    P = τ/2 + o(1),      Q = sin³ x + o(t),       U → 1/2,
    V,X,Y → 0.

The first two estimates follow from their ansatz. At each point (2) gives a limit for U, which equals 1/2 by averaging since P/τ → 1/2. The positive-speed argument of Section 4 at every point and a finite cover give uniform derivative limits. Uniqueness and reflection imply P even and Q odd. Apply I then G. After I the parity persists, so B is odd and G has a periodic potential. After G both fields are even, making the momentum integrand odd. This gives genuine constrained analytic periodic Cauchy data at any sufficiently late regular slice. The additive constant of the final potential can be chosen freely.

At 0 and π the seed Q vanishes for all time. There I reverses U, while at each other fixed x it preserves its limit. Hence the final signed slopes are 3/2 on those two fibres and 1/2 elsewhere. Formula (13) gives different unordered expansion spectra, with negative entries −4/21 and −3/13 respectively. These are geometric permanent contrasts on the fixed slicing. Both velocities differ from one, so the curvature blow-up criterion recalled in [R, §1.3] applies at every label.

In fact at x = t^(1/6) ξ near 0 the seed exp(P) Q tends to ξ³ for fixed ξ. The convergence is uniform for bounded ξ since the seed remainders are uniform. Thus the final U tends to

    1 − (1/2)(ξ⁶−1)/(ξ⁶+1),

and the final Y tends to −ξ³/(1+ξ⁶), by the matrix in Section 7 and (4). The normalized spatial connection is of order one on the flank. At the centre Y tends to zero. For a fixed U level strictly between 1/2 and 3/2, continuity and the profile give a crossing. At any such crossing near zero, the formula for U under I forces |exp(P) Q| to stay bounded above and away from zero since the seed V tends uniformly to zero. Hence |sin x|³ is comparable to t^(1/2), giving transverse scale t^(1/6). Reflection and periodicity give a corresponding profile near π, with reversed transverse sign. This comparison concerns a permanent spike.

In [R, Definition 3] the nondegeneracy test is a nonzero derivative of the limiting Q after applying G then I to the final solution, with the reversing constant. This recovers sin³ x, whose derivative vanishes at both centres. With any added constant c in the reversing G, the last I acts on the seed boundary value by q ↦ q/(1+cq) near zero, leaving that derivative zero. Thus the example fails [R, Definition 4]. The example uses established solution-generating methods [RW, CC, KR]. The advance claimed here is the theorem for arbitrary real analytic regular-slice data.

## 10. Scope and sources

The theorem does not treat general smooth Gowdy data, a second slicing, or generic unrestricted vacuum dynamics. The reduction and the one-dimensional zero-set argument are genuine uses of Gowdy symmetry. No statement about infinite recurrence in a single oscillatory spacetime is needed. Reference keys and links are in [README.md](README.md).
