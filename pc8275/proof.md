# Analytic Whitham modulation of small, fixed Stokes trains in finite depth

## 1. Result and scope

This is a restricted validity theorem for [Physics Commons PC-8275](https://openrsi.foundation/openrsi-physics/commons/p/PC-008275/). Work in units with undisturbed depth and gravity one. The bed is y = −1. There is no surface tension. The dimensional problem at any fixed positive depth and gravity follows by scaling length by the depth and time by the square root of depth divided by gravity.

Write d = 1 + η, y = −1 + rd, 0 ≤ r ≤ 1. Write (u,w) for the two velocity components at this height, (V,B) for their traces at r = 1 and v = V + ηₓ B for the horizontal derivative of the surface potential. Angular brackets mean average over a 2π phase θ. We use the following coordinates for *exact* progressive periodic waves.

    U = (k, m, n, p) = (wavenumber, ⟨η⟩, ⟨v⟩, ⟨ηv⟩).

Use the right-going branch near k = 1, m = n = 0 with the first cosine coefficient of η equal to a small positive a and the first sine coefficient zero. Section 3 constructs it and proves local invertibility for every sufficiently small fixed a > 0. Denote its profiles by (η°,u°,w°,v°)(θ,U) and its angular frequency by ω°(U). With s the physical surface slope, define

    Q = d ∫₀¹ u dr
    R = η + (V² − B²)/2 + s V B
    J = η R − η²/2 + d ∫₀¹ (u² − w²)/2 dr
    F(U) = (ω°, ⟨Q°⟩, ⟨R°⟩, ⟨J°⟩),      s° = k ∂θ η° .

**Theorem.** Fix such a wave U* and a positive strip width ρ ≤ 1. Take any real 2π-periodic initial Uᵢ(X), holomorphic and sufficiently close in sup norm to U* on |Im X| < ρ. Require that the spatial averages of kᵢ and nᵢ are 1 and 0 respectively. These are convenient normalizations. Keep Uᵢ fixed as δ decreases. For some T₀ > 0 independent of δ there is an analytic solution

    U_T + ∂X F(U) = 0,      U(X,0) = Uᵢ(X),
    S_X = k,     S_T = −ω°(U),     S(0,0) = 0

on 0 ≤ T ≤ T₀. For every sufficiently small real δ > 0 there are prepared surface and surface-potential data, specified in §5, generating a classical solution of the incompressible irrotational free-boundary Euler equations on the line through time T₀/δ. Put

    X = δx,  T = δt,   θ₀ = S(X,T)/δ,
    (ηᴸ,uᴸ,wᴸ)(x,t,r) = (η°,u°,w°)(θ₀,U(X,T)) .

Then, with the exact velocity evaluated at −1 + r(1+η) and each profile evaluated at its own fractional height,

    sup over 0 ≤ t ≤ T₀/δ of
      [ ‖η − ηᴸ‖_{W^{1,∞}(ℝ)}
        + sup over 0 ≤ r ≤ 1 of ‖(u,w) − (uᴸ,wᴸ)‖_{L∞(ℝ)} ] ≤ C δ .        (1)

This also gives a velocity error of order δ at common physical points of the two domains, by the uniform vertical Lipschitz bound of the leading profiles. All constants may depend on the reference wave and the strip. The wave amplitudes in this neighborhood stay bounded away from zero independently of δ. For instance one can prescribe kᵢ = 1 + b cos X, mᵢ = b sin X, nᵢ = b cos 2X and first cosine amplitude a + b sin 2X, determining pᵢ on the wave family, with b sufficiently small and fixed, b ≠ 0.

The theorem covers a short **fixed** slow interval and specially prepared data. It gives no assertion for arbitrary first-order errors at time zero, arbitrary smooth data, or the entire smooth lifespan of the slow system. No spectral stability assumption occurs. The preparation uses a growing number of correctors. Only the uncorrected Whitham solution is used in (1).

**Relation to prior work.** The wave-parameter description goes back to [Whitham (1967)](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/nonlinear-dispersion-of-water-waves/8CAD635117CBF39CA3822ABE25A02712). [Düll, §3.3](https://arxiv.org/pdf/1612.06242) distinguishes periodic modulation from the shallow-water limit. [Hsiao and Maspero, Theorem 2.3](https://link.springer.com/article/10.1007/s00220-026-05776-1) analyze the small Bloch eigenvalues. [Berti, §3](https://arxiv.org/pdf/2512.22115) also reviews spectrum away from the origin. The proof below allows exponential growth of the linearized flow. Analytic slow evolution and higher corrections have precedents in [Bridges, Kostianko and Schneider](https://arxiv.org/abs/2003.10732) for coupled NLS. See also [Bridges, Kostianko and Zelik](https://arxiv.org/abs/2005.10564) for defocusing NLS and [Düll, Sanei Kashani and Schneider](https://arxiv.org/abs/1604.06035) for a model long-wave problem.

The Euler-specific steps below are a projected div–curl cell with a conservation identity, factorial control and optimal truncation for that cell, and a nonlinear correction on a lifted torus with an exponential time cost. All estimates needed for this comparison are given here.

## 2. Exact identities

For a horizontal derivative D at fixed r, put s = Dη. In the physical strip the derivative at fixed y is D − (rs/d)∂r. Divergence and zero curl, with the bed and surface traces, read

    d Du − rs uᵣ + wᵣ = 0,       d Dw − rs wᵣ − uᵣ = 0,
    w(0) = 0,                     V + s B = v.                        (2)

Write L for the time derivative on surface functions. With D and L commuting and satisfying the product rule, set

    f = Lη + sV − B = Lη + DQ,       h = Lv + DR .

The first equality involving Q follows by integrating divergence. The surface potential ψ satisfies Dψ = v, Lψ = −R by Bernoulli's law with the free additive function fixed. Thus f = h = 0 are the surface equations in derivative variables. The third conservation law is the identity

    v f + η h = L(ηv) + D J.                                          (3)

Indeed v(sV−B) − sR = s(V²−B²)/2 − VB − sη. The derivative of the depth integral in J contributes s(V²−B²)/2 − VB because at fixed y the derivative of (u²−w²)/2 equals −∂y(uw) by (2). These identities hold formally as well, coefficient by coefficient. The primitive surface potential is restored before the actual evolution is solved.

## 3. The projected cell and its inverse

Introduce the two derivatives

    D = k ∂θ + δ ∂X,         L = −ω ∂θ + δ ∂T,

where commutation requires k_T + ω_X = 0. At first treat slow jets as independent parameters. The unknown W consists of η, v, u, w, ω. Impose (2), the three prescribed averages m,n,p and the phase condition from §1. Require

    f minus its mean = 0,
    h with its mean and its first cosine component removed = 0.         (4)

The truncations in (4) are fixed projections, also for non-even profiles. The missing equations will follow from the slow laws.

Here are functional details for applying the analytic implicit function theorem. Use the Fourier sum norm Aʲ with weight exp(σ|l|)(1+|l|)ʲ for one fixed σ > 0, with supremum in r inside the sum for bulk functions. Use η in A², v in A¹, bulk functions continuous in r in A¹ with continuous r derivative in A⁰, and scalar ω. Use A⁰ for the interior equations, A¹ for the traces and projected f, A⁰ for projected h. Products are continuous at the indicated orders by convolution. In DR use the product rule, with s = kηθ + δ η_X. In particular Ds contains a second slow derivative δ²η_XX. To keep only first jets, **adjoin s as an unknown in A¹** and the A¹ equation

    s − kηθ = δ η_X.

Use Ds = k sθ + δ s_X in DR. From now on W includes s. This gives analytic equations of W, U and jets δ W_X, δ W_T in these Banach spaces. No unpriced slow derivative occurs.

At rest (k = 1, η = v = u = w = 0) the interior and trace block in u,w for prescribed v has a bounded inverse. On frequency l the system has wᵣ + il u and −uᵣ + il w prescribed with w(0), u(1) specified. For l ≠ 0 the homogeneous evolution in r has eigenvalues ±|l| with eigenvectors of equal absolute component sizes. Integrate the decaying component forward from 0 and the growing one backward from 1. Each particular integral is bounded by the forcing sup divided by |l|. In the boundary equations the decaying and growing amplitudes have a diagonal part of modulus one after normalization and cross entries of modulus exp(−|l|). The inverse is uniformly bounded. The differential equations then bound the r derivatives. At l = 0 use direct integration. This proves the claimed gain, including inhomogeneous data.

For zero interior and bed forcing, v = b cos(lθ), l ≥ 1, the flat solution has u = b cos(lθ) cosh(lr)/cosh l and w = b sin(lθ) sinh(lr)/cosh l. Thus for η = A cos(lθ) the sine outputs f,h at ω = c = √tanh 1 have matrix

    [ l c    −tanh l ] [ A ]
    [ −l       l c   ] [ b ] .                                      (5)

For sine inputs the cosine matrix has opposite sign. For l ≥ 2 the determinant l(l c² − tanh l) is bounded below by a positive constant times l², since tanh z / z decreases strictly on z > 0. The inverse maps A¹ × A⁰ to A² × A¹, since the first row of the inverse has entries of orders 1/l and 1/l² and the second row has both entries of order 1/l. Interior forcing adds known bounded terms to these right sides.

First prescribe the cosine coefficient a in place of p, treat ω as given and omit also the first sine of h. The means of η,v and the two first harmonics of η are now fixed. Both first harmonics of v follow from f since tanh 1 ≠ 0. Together these mode equations give an isomorphism, including the extra s equation by elimination. The implicit function theorem gives analytic profiles at zero slow jets for (k,m,n,a,ω) near (1,0,0,0,c). Reflection in θ with w,s changing sign forces η,v,u even and w,s odd by uniqueness. The remaining first sine coefficient of h, H, vanishes identically at a = 0 because the flat uniform flow solves the equations for all nearby parameters. At k = 1 and m = n = 0 the value of H/a at a = 0 is ω²/tanh 1 − 1 by (5) with c replaced by ω. Its frequency derivative at c is nonzero. Solve H/a = 0 analytically for ω. The means of f,h vanish by (2) and periodicity, and the first cosine of h by parity.

This constructs true waves. A potential is obtained by integrating the curl-free velocity, allowing a term linear in x for nonzero n. Its time-dependent constant enforces Bernoulli.

On this branch at the reference k,m,n,

    p = a²/(2c) + O(a³),       ∂a p = a/c + O(a²).

Consequently one can replace a by p locally at each sufficiently small a > 0. More explicitly the Schur complement that restores the sine of h and the p constraint in the two free scalars ω,a has determinant up to sign H_ω times the derivative of p along H = 0 at fixed k,m,n. Both factors are nonzero. This proves invertibility on the **full** space for (2),(4) and the constraints, also on inputs without reflection symmetry. The phase condition and the missing cosine in (4) are essential here. Repeated r derivatives are recovered from (2) since the determinant for the two r derivatives is 1 + r²s². There is no uniform inverse asserted at zero amplitude or in a limit where a harmonic resonance is approached.

## 4. A factorial estimate with one derivative per order

Let P be mean subtraction in θ. Adjoin a zero-mean oscillatory potential q in A² by imposing

    k qθ = v − n − P(δ q_X).

Here q belongs to W too. At zero jets this just adds an invertible k∂θ block on zero-mean functions. The inverse just proved gives an analytic map Φ of independent parameters near (U*,0,0) solving the projected equations. With ℱ(W) = (ω,⟨Q⟩,⟨R⟩,⟨J⟩), seek formal series satisfying

    W = Φ(U, δ W_X, δ W_T),
    U = Uᵢ − ∫₀ᵀ ∂X ℱ(W) dτ .                                      (6)

The jets entering Φ only involve components for which the displayed differential expressions use them. The projection P ensures that the q equation is defined for independent jets. The algebraic R,J use the adjoined slope.

We give the convergence argument for a weighted space of coefficients. Write ordinary coefficients Z_{jl} of δʲ Tˡ and let dₓ = ρ − |Im X|. For positive weights α,β use the sum

    ‖Z‖ = Σ_{j,l≥0} αʲ βˡ [ l!/(j+l)! ] sup_X dₓ^{j+l} ‖Z_{jl}(X)‖ .

Take periodic holomorphic coefficients, with values in the indicated Banach spaces. This is a complete space. Bounded multilinear maps extend with the same bound by convolution since

    (j₁+l₁)! (j₂+l₂)! / (l₁! l₂!) ≤ (j₁+j₂+l₁+l₂)! / (l₁+l₂)! .

For example, the inequality follows by multiplying j₁ successive factors starting after l₁ and j₂ factors starting after l₂, then comparing with a single string starting after l₁+l₂. Thus a norm-convergent analytic power series acts locally with bounded Lipschitz constant, using a smaller ball if necessary. For an X derivative at degree N = j+l, Cauchy's formula on a circle of radius dₓ/(N+2) bounds the new weighted supremum by C(N+1) times the old one with one extra power of dₓ. It follows that the operator bounds are

    δ∂X        ≤ C α,           δ∂T        ≤ α/β,
    ∫₀ᵀ ∂X dτ  ≤ C β .

In the middle bound (l+1) cancels against the factorial ratio exactly. The last bound uses the divisor l+1 from integration. In particular there is no extra factorial for the evolution of the means.

Eliminate U in (6) by the second equation. On a sufficiently small closed ball about the constant W* choose β small, then α/β small. The Lipschitz constant of the resulting map is at most C′(β+α+α/β) < 1/2. Its displacement at the center is at most C′‖Uᵢ−U*‖ since all derivatives there vanish. This gives the fixed point and uniqueness in that ball for small initial variation. Equivalently the coefficients can be computed successively. At order j the jets involve only orders below j. At that order each next time coefficient of U is given by integrating the already determined flux coefficient, starting with the prescribed initial series. This makes the preparation a construction from the slow initial data. The j = 0 part gives the stated analytic Whitham system. In a strictly smaller X strip and a small complex T disk the series in T converge for each j with bounds

    sup ‖Z_j(X,T)‖ ≤ C Aʲ j!                                         (7)

for Z = U,W and their fluxes. Indeed at dₓ ≥ d₀ > 0 sum the binomial series with argument |T|/(β d₀) < 1/2. Cauchy estimates give the same form for any fixed finite set of slow derivatives. Fast derivatives are available by shrinking σ. All constructions respect reality.

Now (6) ensures the commuting derivative identity. By (2) and the mean equations, ⟨f⟩ = ⟨h⟩ = 0. By (4) only h = λ cos θ can remain. Averaging (3) gives λ⟨η cos θ⟩ = 0 by the last equation in (6). The leading factor ⟨η cos θ⟩ is bounded away from zero, so λ = 0 as a series. Finally

    Dq = v − n,     D(Lq + R) = Lv − δ n_T + DR = −δ n_T .

On mean-free series the leading operator k₀∂θ is invertible. Therefore Lq + R = ⟨R⟩. Subscripts 0 on series denote order zero in δ.

**Phase precision.** Replace δ by −δ and reflect θ to −θ, changing the signs of w,s,q and keeping η,v,u,ω and U unchanged under reflection. Each fast-slow derivative changes sign under this combined transformation. Equations (2),(4),(6), the gauges and all four flux averages respect it. By uniqueness U and ω have only even powers of δ. In particular the order-one coefficient of the slow phase vanishes. Dropping a general correction of size δ to a slow phase would not justify (1).

## 5. Truncation, preparation and harmonic projection

For a series Z let [Z] be its polynomial through degree N = floor(γ/δ) with γ > 0 sufficiently small, the same for all variables. In the following formulas δ is real. Determine Sᴺ and Mᴺ by

    Sᴺ_X = [k],       Sᴺ_T = −[ω],
    Mᴺ_X = [n],       Mᴺ_T = −[⟨R⟩],

with both constants fixed to zero at (0,0). These equations are exactly compatible, since the *series* flux is truncated. In particular [⟨R⟩] uses multiplication before truncation. The periods in X of Sᴺ − X and Mᴺ follow by integrating (6) over X.

Use a torus with coordinates (α₁,z) of periods 2π and 2π/δ, horizontal derivative D = ∂α₁ + ∂z. Take X = δz, T = δt and evaluate all brackets at

    θ = α₁ + (Sᴺ(X,T) − X)/δ .

Thus the lifted D and ∂t act as the two fast-slow derivatives with [k],[ω]. Define the approximate state

    Y⁰ = (ηᵃ,ψᵃ) = ([η], Mᴺ/δ + [q]) .                                (8)

The theorem's initial data are (8) at t = 0 restricted to α₁ = z = x, with harmonic extension of ψᵃ for the actual velocity. No division by an almost resonant horizontal frequency is needed. In particular δ need not be a reciprocal integer. After composition and division by δ, every fixed positive-order space or time derivative of Sᴺ − X is uniformly bounded. The same holds for Mᴺ. The undifferentiated potential may be large.

Here and below exponential smallness means a bound C exp(−b/δ) for some b > 0 after any stated **fixed finite** number of differentiations. To check truncation errors substitute the degree N polynomials in the formal identities using a complex variable ζ in place of δ, before composing with θ. On |ζ| ≤ 2δ the sums and their required derivatives are uniformly bounded by (7) if 2δ A(N+1) < 1/2, decreasing γ and using smaller strips. Analytic products and differentiated identities have zero coefficients through degree N when moved to one side. The maximum principle after division by ζ^{N+1} gives an error at most C 2^{−N−1} at δ. Apply this to (2), the slope and trace identities, f, and Lq + R − ⟨R⟩. Spatial or time derivatives of the composed errors have the same type of bound by the chain rule. The expressions with the primitives in (8) only use their differentiated values. Hence

    Dψᵃ = [v] + exponentially small error,
    ψᵃ_t + R([W]) and ηᵃ_t + (Dηᵃ)[V] − [B] are exponentially small.

By parity and (7), [U] − U₀ and [ω] − ω₀ are O(δ²) with fixed derivatives. Integrating Sᴺ_T − S_T from equal initial phases shows Sᴺ − S = O(δ²) uniformly, including over all spatial periods. By (7), the evaluated [η],[u],[w] differ from the §1 leading reconstruction in (1) by O(δ) even with one spatial derivative.

**Replacing the bulk fields.** We detail why their generally nonzero div–curl defects do not become a low frequency obstruction. In the rest of the proof D on the torus is fixed. For a graph use ∇ = (D,∂r) and

    A = [ d       −rs          ]
        [ −rs     (1+r²s²)/d  ],             s = Dη .

The extension Hη ψ solves div(A∇Hη ψ) = 0 with top ψ and bottom zero conormal. It minimizes the positive Dirichlet form. Existence and uniqueness follow by completion in the gradient norm for functions of zero top trace, using vertical Poincaré and the extension constant in r for smooth data. This works also when D has a kernel. Define Gη ψ as top conormal. The physical velocity of a potential φ is (Dφ − rs φᵣ/d, φᵣ/d). For (8) first set

    φ̃ = ψᵃ − ∫ᵣ¹ d [w] (r′) dr′ .

Its vertical velocity equals [w]. Its horizontal velocity agrees with [u] up to exponentially small error at the top, and throughout by integrating the curl equation in (2), equivalently ∂r([u]+rs[w]) = D(d[w]) up to that error. Divergence and the bed condition therefore give an exponentially small equation and bed defect for φ̃. The difference from Hηᵃ ψᵃ has zero top trace. Testing its equation by the difference controls its gradient by the two defects in L², using vertical Poincaré and the bottom trace inequality. After horizontal differentiation the only new terms in the form are differentiated coefficients times lower gradients. The same induction works after time differentiation. The conormal's r derivative follows from divergence and the horizontal component's r regularity follows from the gradient relation. Explicitly, for φ the difference, ∂r Dφ = Dφᵣ, and φᵣ is recovered from the second flux and Dφ since A₂₂ is bounded below. These give traces and uniform-in-r estimates by the one-dimensional H¹ inequality. Horizontal Sobolev embedding gives sup bounds. The area factor O(δ^{-1/2}) in L² is absorbed by reducing b.

Thus the harmonic projection changes the indicated velocities by exponentially little. With

    ℰ(Y) = (η_t − Gη ψ, ψ_t + R),       Y = (η,ψ),                     (9)

where henceforth R uses the harmonic velocities, ℰ(Y⁰) is exponentially small. For every fixed order needed below all derivatives of ηᵃ and positive-order derivatives of ψᵃ and all harmonic velocities are bounded in sup norm. At the constant flat reference with zero velocity the coefficient 1 + B_t + V DB is 1. For the leading reference wave its difference from 1 is O(a), by the analytic construction and the fast derivative −ω°∂θ. The same smallness up to continuous dependence on U and an O(δ) error holds on (8). In particular d and this coefficient are ≥ 3/4 upon taking the reference amplitude, neighborhood and δ sufficiently small.

## 6. Linear estimate with a uniform exponential rate

We prove the time comparison, including the frequency dependence needed to correct (8). Use unnormalized horizontal Sobolev norms Hʲ on the lifted torus, in **both** variables. All fixed-order Sobolev embeddings used below are uniform in its long period. For example Fourier Cauchy–Schwarz uses the sum of (1 + l² + δ²m²)^{−2} divided by the area, which stays bounded by integral comparison. Denote by |D| the multiplier |l+δm| and let

    ‖b‖_K² = ‖b‖₂² + ‖ |D|^{1/2} b ‖₂² .

Here the subscript 2 outside H denotes L². Without a superscript ∇ always means (D,∂r). A bounded multiplier with bounded D derivative acts on K, with norm controlled by these two bounds. Indeed use the equivalent difference integral of ‖b(·+τ(1,1))−b‖₂² / τ² over real τ, by Fourier expansion. The multiplier difference is bounded by the minimum of twice the sup and |τ| times the derivative sup.

For smooth background Y use d ≥ 1/2 and uniformly bounded d,s. Write G = Gη. By form comparison with A = I,

    ‖b‖₂² + ⟨G b,b⟩₂ ≍ ‖b‖_K² .                                      (10)

Indeed the minimizing flat extension has symbol cosh(rξ)/cosh ξ with ξ = l + δm and energy ξ tanh ξ. The added L² term controls low and zero frequencies. Angle brackets with subscript 2 mean real L² pairing.

For variations (e,χ) set b = χ − B e. The linear equation ℰ′(Y)(e,χ) = (f₁,f₂) becomes

    e_t + D(V e) = G b + f₁,
    b_t + V Db + a_RT e = f₂ − B f₁,      a_RT = 1 + B_t + V DB .       (11)

This is the standard good unknown and Lannes shape derivative, cf. [Alazard and Baldi (3.2), §5](https://perso.pages.math.cnrs.fr/users/thomas.alazard/AB.pdf). For clarity, varying the harmonic potential at fixed physical height gives a harmonic variation with boundary value χ−Be and unchanged homogeneous bed condition. The derivative of B−sV therefore equals G b plus e times (∂y w − s∂y u) at the surface minus V De, which is G b − D(Ve) in total, by incompressibility. Since R = η + (Dψ)²/2 − (1+s²)B²/2 and B = (Gψ+sDψ)/(1+s²), the variation of R is e + V Dχ − B(variation of Gψ + V De). Inserting χ = b + Be gives (11), including for a background with nonzero residual. The differentiations are justified by the coercive form with smooth coefficients, or by subtracting the two variational equations and passing to the difference quotient.

Consider integer order m₀ and scale λ ≥ 1. For a multi-index I in the two horizontal coordinates write ∂ᴵ for its derivative. Use the sum of energies

    E² = Σ_{|I|≤m₀} λ^{−2|I|} (
          ⟨a_RT ∂ᴵe,∂ᴵe⟩₂ + ‖∂ᴵb‖₂² + ⟨G ∂ᴵb,∂ᴵb⟩₂ ).

Assume a_RT ≥ 1/2, A_t and ∂t a_RT bounded, and for 0 ≤ i ≤ m₀+2 all horizontal derivatives of order i of A,V,B,a_RT bounded in sup by Cᵢ λ^{max(i−2,0)}. The constants Cᵢ here and below need only be finite, independent of λ,δ and the elapsed time.

We record the main commutator estimate with its proof. With φ = Hη b, coercivity, (10) and differentiation of the variational problem give

    ‖∇∂ᴵφ‖₂ ≤ C λ^{|I|} E .

Indeed subtract the lift of ∂ᴵb, test by the resulting zero-top function, and use the lower-order terms (∂ᴶ A)∇∂^{I−J}φ, 0 < J ≤ I, inductively. For p = |I| ≥ 1 put

    ζ = ∂ᴵφ − Hη ∂ᴵb,      P = [∂ᴵ,A]∇φ,
    Cflux = A∇ζ + P .

This flux has zero divergence and zero bottom conormal. P and one more horizontal derivative of P have L² norms bounded by C λᵖ E. In the term with i ≥ 1 derivatives on A, at most p−i+1 horizontal derivatives fall on ∇φ and the coefficient costs at most λ^{i−1} even after an extra derivative on it. Testing for ζ and then for each horizontal derivative of ζ gives the same bound on Cflux and its first horizontal derivatives, since first derivatives of A are uniformly bounded. The r derivative of its second component is −D of the first. Taking the top trace proves

    ‖[∂ᴵ,G] b‖₂ ≤ C λᵖ E .                                             (12)

This avoids charging an extra derivative of b to the commutator. The transport commutators in the first line of (11) are bounded in L² by C λᵖ E by the product rule. In the second line they are bounded in K by the same quantity. For [∂ᴵ,V]Db use the K multiplier estimate above, with i ≥ 1 derivatives on V and cost at most λ^{i−1}. For [∂ᴵ,a_RT]e the missing half derivative of e needs care. A term with i ≥ 1 derivatives on the coefficient has a remaining derivative available on e, so use the full directional H¹ norm of ∂^{I−J}e, bounded by C λ^{p−i+1} E. The same coefficient bound applies. For I = 0 these commutators vanish.

At order zero the mixed terms ⟨a_RT e,G b⟩₂ cancel. The time derivative of the form G at fixed b is bounded by C‖∇φ‖₂² since the variation of its minimizing extension has zero trace at the top. For the transport contribution, V Dφ extends V Db (extend V constantly in r), so

    ⟨G b,V Db⟩₂ = ∫ A∇φ · ∇(V Dφ) .

Integrate D by parts in the term containing D∇φ. Only first derivatives of V and A remain and the result is bounded by C‖∇φ‖₂². The e transport uses integration by parts and bounded first derivatives of V and a_RT. The extra L² term in b is estimated directly. Using these computations on every derivative and (12) proves, for zero initial variation and 0 ≤ t ≤ τ,

    sup E ≤ C(1+τ) exp(Cτ) sup_{[0,τ]} Σ_{|I|≤m₀}
                     λ^{−|I|} (‖∂ᴵ f₁‖₂ + ‖∂ᴵ(f₂−B f₁)‖_K).           (13)

In particular the exponent is uniform even in the high-order scaled estimate. For the source involving B the product rule also bounds the sum by C times the corresponding scaled K sums of both forcings.

**Solvability of (11).** Here all iterated backgrounds and right sides are smooth for each fixed δ. To justify the linear solve, add εΔ to each right side acting on its own unknown, Δ the full horizontal Laplacian, 0 < ε ≤ 1. On the torus at fixed smooth coefficients G maps H^{j+3/2} to Hʲ for integers j ≥ 0. Indeed the gradient of the extension with j+1 horizontal derivatives is controlled by (10) and differentiated coercivity, and divergence gives the vertical derivative of the conormal for the trace at order j. Smooth linear coefficients therefore allow the heat integral equation to be solved in continuous Hᵏ for arbitrarily large integer k. For example interpolate the stated G bounds at j = k−2,k−1 to get Hᵏ to H^{k−3/2}, and use the integrable heat bound C(εt)^{−3/4} for short times. Successive intervals cover the fixed time interval by linearity. Uniqueness there makes these solutions consistent across k.

The energy bound is uniform in ε. For each derivative b′ of b, integrating the extra G term by parts gives the negative forms of the first derivatives of b′ and terms involving [∂ᵢ,G]b′ paired with ∂ᵢ b′. For this particular first commutator one can bound the pairing directly by C‖b′‖_K ‖∂ᵢ b′‖_K. Indeed translation of the minimizing bilinear form differentiates only A, since both variations of lifts have zero top trace after subtraction of the lifts of differentiated data. Equivalently the pairing with a test c is ∫ (∂ᵢ A)∇Hη b′ · ∇Hη c. Absorb by (10) and the negative L² gradient term. For e use the positive lower bound of a_RT and its bounded first derivatives. This gives (13) with possibly larger C independent of ε. At each fixed δ one can use arbitrarily high unscaled orders with constants depending on the smooth coefficients. The equations then bound time derivatives in lower norms. Fourier tail compactness and equicontinuity give a smooth limit solving (11), with (13) by passage to the limit. The zero-source estimate gives uniqueness.

## 7. Nonlinear correction with explicit derivative margins

Here is the smoothing argument. It is included because a linear estimate with a derivative loss alone would leave a nonlinear gap. Denote

    |Z|_{j,l} = max_{0≤i≤l} sup_{0≤t≤τ} ‖∂tⁱ Z‖_{Hʲ},
    τ = T₀/δ .

Use c > 0 such that |ℰ(Y⁰)|_{20,1} ≤ exp(−c/δ) on a fixed preliminary slow interval from §5, decreasing c if needed. Set

    N₀ = exp(c/(240δ)),        N_{j+1} = Nⱼ^{3/2},
    λⱼ = Nⱼ^{2/3} .

These cutoffs are unrelated to the integer N in §5. Let Πⱼ retain frequencies with (1+l²+δ²m²)^{1/2} ≤ Nⱼ. Write Yⱼ for the iterates, Y₀ = Y⁰. At each step solve

    ℰ′(Yⱼ) Hⱼ = −ℰ(Yⱼ),        Hⱼ(0) = 0,         Y_{j+1} = Yⱼ + Πⱼ Hⱼ .       (14)

The induction assertions are

    |ℰ(Yⱼ)|_{20,1} ≤ Nⱼ^{−120},        |Hᵢ|_{8,2} ≤ Nᵢ^{−118} for i < j .

They hold at j = 0. We give details controlling the constants. Below Pδ means a bound C(1+δ^{−1})ᴷ with fixed C,K independent of j and of T₀ below the preliminary time. The constants can increase finitely many times per estimate.

### Coefficient bounds

The previous smoothed increments give, for λ = λⱼ, Z = Yⱼ − Y⁰,

    |Z|_{q,2} ≤ Σ_{i<j} Nᵢ^{max(q−8,0)−118}
              ≤ C N₀^{−10} λ^{max(q−100,0)}                            (15)

for integer q ≥ 0, say through 850. To see the second inequality factor out Nᵢ^{max(q−100,0)} ≤ λ^{max(q−100,0)} and sum the remaining negative powers. Small δ makes the geometric bound uniform. Thus the graph stays nondegenerate. We justify the following consequences including the derivative counts used for (13).

* For each spatial order q through 840, derivatives of A and up to two further time derivatives are bounded in sup by C λ^{max(q−90,0)}. Those of A−A⁰ gain a factor C N₀^{−10}. This follows from (15), two derivatives for embedding, one for s and the product rule for the smooth rational expressions in d,s. In products use Σ max(qᵢ−b,0) ≤ max(Σqᵢ−b,0) for b ≥ 0.
* For φⱼ = Hηⱼ ψⱼ and φ⁰ the approximate state's harmonic extension, the gradient of φⱼ−φ⁰ with up to q horizontal and two time derivatives in bulk L² is bounded by C N₀^{−10} λ^{max(q−80,0)} through q = 830. Subtract the weak equations, using the boundary difference extended constantly in r. The source flux is −(Aⱼ−A⁰)∇φ⁰. In this product take the coefficient difference in horizontal L² uniformly in r (available by (15)) and the reference gradient and its derivatives in sup, by §5. Testing at order q gives the top-extension cost |Z|_{q+1,2} and terms with at least one derivative on Aⱼ times lower differentiated difference gradients. The exponent inequality just given closes the induction, first in time order and then in horizontal order. This argument also proves uniform-in-r estimates for both velocity differences at order q with cost q+1 in the gradient bound. In detail, Dφ has r derivative Dφᵣ and the vertical flux has r derivative minus D of the horizontal flux. Use the vertical H¹ inequality and solve algebraically for φᵣ. The coefficient difference terms use the same bounds. Two more horizontal derivatives give sup estimates.
* In particular V,B,a_RT and A meet the coefficient bounds of §6 both for m₀ = 20 with scale 1 and m₀ = 800 with scale λ. The time derivatives needed for A_t and ∂t a_RT are bounded. Positivity of a_RT follows from §5 and smallness at low order. The residual and its first time derivative have Hᑫ bounds Pδ λ^{max(q−60,0)} through q = 805 by (9) and the preceding estimates. To see the margin, velocity traces use one further horizontal derivative in the gradient estimate, s uses one on η, and the residual has only products of these quantities and first time derivatives. For sup bounds convert to L² using area to the power 1/2. In particular there is no scale cost in the extra derivative needed for the K norm of a forcing at the high endpoint.

We give two more elementary consequences of the same elliptic argument for clarity.

1. At bounded low orders,
   for a smooth increment H with |H|_{32,2} ≤ 1 on a segment of positive depth with the above low bounds, one has

       |ℰ′(Yⱼ) H|_{20,1} ≤ Pδ |H|_{32,2},
       |ℰ(Yⱼ+H)−ℰ(Yⱼ)−ℰ′(Yⱼ)H|_{20,1} ≤ Pδ |H|_{32,2}² .              (16)

   For the second estimate apply Taylor's integral formula. To bound the first and second variation, differentiate the variational equation in the segment parameter once and twice. The first flux source is −A′∇φ, the second −A″∇φ−2A′∇φ′, with top data Hψ and zero respectively. Derivatives of A of variation order i = 1,2 have sup bounds through 24 horizontal derivatives and one time derivative at most C |H|_{32,2}ⁱ by the rational formula. Energy induction through 24 and the same trace argument through 23 bound each velocity variation in H²³ by Pδ |H|_{32,2}ⁱ, including one time derivative. Horizontal products for the two variations of R and Gψ = B−sV now follow by embedding and Leibniz. The linear time derivative in (9) uses up to two time derivatives of H. This proves (16).
2. For the linear solve one can recover time derivatives with room to spare. Here are details to avoid assuming time regularity of a smoothed residual at high orders. Write ℰ(Y) = Y_t − ℒ(Y) and put

       [h]_{q,μ} = Σ_{|I|≤q} μ^{−|I|} ‖∂ᴵ h‖₂

   at each time, using (μ,m₀) = (1,20) or (λ,800). For q+3 ≤ m₀ the operators ℒ′(Yⱼ) and its coefficient time derivative satisfy

       [operator h]_{q,μ} ≤ C μ³ [h]_{q+3,μ} .                          (17)

   Indeed G applied to a top function costs at most two horizontal derivatives at integer orders, by extending that function constantly in r, applying differentiated coercivity up to q+1 and taking the conormal trace. The same proof works for ∂t G at fixed input, using source −A_t∇φ and zero top variation. In these inductions a derivative of order i on the coefficients or their time derivatives costs at most μⁱ. Equivalently each spatial derivative taken before a trace costs μ, and the initial gradient of the constant extension costs μ. The formulas δ(Gψ) = G(χ−Be)−D(Ve) and the variation of R in §6 have only these operators, multiplication and first derivatives. Here δ(Gψ) denotes a variation, independent of the small parameter. The bound μ³ is more than sufficient. This proves (17) also for the time-differentiated coefficients, using the bounds above for V_t,B_t.

### Closing the iteration

Apply (13) at the low order to the source in (14). Its K norm at top order would require an extra half derivative. To avoid this loss, **use order 19 for the low solve** with the scale 1 bounds through order 20 above. The scaled high solve uses order 800 as stated and has the extra derivative by the high residual estimate. The original variation is (e,b+Be), so the same bounds hold for its horizontal L² derivative sums by multiplication. From H_t = ℒ′ H − ℰ(Yⱼ), followed by one more time derivative, (17) then gives

    |Hⱼ|_{8,2} ≤ Pδ exp(Cτ) Nⱼ^{−120},
    |Hⱼ|_{788,2} ≤ Pδ exp(Cτ) λ^{800} .                                (18)

For instance the first time derivative uses at most three derivatives, the second at most six. At order 788 the high loss is at most λ^{788+6} after unweighting, and 8+6 ≤ 19 at low order. The distribution of derivatives in these bounds uses the source and its time derivative, both covered by the induction at low order and by the coefficient bounds at high order.

Choose T₀ positive and small enough that the factors Pδ exp(Cτ) in (18) are at most N₀² for all sufficiently small δ. This is possible since the constants of (13) were uniform on the preliminary interval and δ log Pδ tends to zero. In (16) we can also use Pδ ≤ N₀². Thus (18) gives the required low bound for Hⱼ. The smoothed increment has |Πⱼ Hⱼ|_{32,2} ≤ Nⱼ^{24−118} and preserves the low bounds and positivity on its whole segment. The omitted tail has

    |(1−Πⱼ)Hⱼ|_{32,2} ≤ Nⱼ^{32−788+2} λ^{800}
                        = Nⱼ^{−754+1600/3} .

The new residual is the negative linearized tail plus the nonlinear Taylor remainder of the smoothed increment. By (16) its norm at (20,1) is bounded by

    Nⱼ^{−752+1600/3} + Nⱼ^{2+2(24−118)} ≤ Nⱼ^{−180} = N_{j+1}^{−120}

for small δ. Estimate (16) for the tail's linear part needs only the background. This completes induction. All derivative orders used are finite and the exponential constant c was chosen before the time reduction.

The series of smoothed increments converges in C² in time with values in H³² with norm of its sum at most C N₀^{−94}. Equations (16) and the residual limit give an exact solution of (9) with (8) as initial data. The velocity difference from the harmonic projection of (8) is exponentially small uniformly in r by the gradient difference and trace estimates at low order. Thus there is no appeal to a nonlinear stability theorem for the underlying periodic wave.

## 8. Returning to Euler

Restrict to (α₁,z) = (x,x) modulo the two periods. Ordinary differentiation in x becomes D. The regularity just obtained allows pointwise restriction of the potential and its derivatives. Higher r derivatives as needed follow by solving the elliptic equation for the second r derivative since A₂₂ > 0. In physical variables the restricted potential is harmonic, with zero bed-normal derivative. Its gradient is irrotational and divergence free. Define pressure by

    pressure = −∂t φ at fixed physical position − |grad φ|²/2 − y .

Differentiation gives Euler momentum, the first equation in (9) gives the kinematic condition, and the second gives zero surface pressure by the trace chain rule. This is the classical potential-flow recovery, cf. [Alazard, Burq and Zuily](https://arxiv.org/abs/1212.0632) for a rougher formulation. Periodicity of Sᴺ−X makes the restricted phase exactly Sᴺ(δx,δt)/δ modulo 2π. Combining the estimates of §§5 and 7 proves (1).

The argument pays for possible exponential growth by shrinking the fixed slow time and preparing the data to exponential accuracy. It does not yield a Sobolev stability claim on this scale. In particular an O(δ) frequency error over time T₀/δ can already produce a nonvanishing phase displacement. The reflection and the preparation address different parts of this issue.
