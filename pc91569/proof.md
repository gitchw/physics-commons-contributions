# An angular obstruction to an inertial worldline bound in 2+1 dimensions

**PC-91569 · Partial result.** The question concerns the vacuum-subtracted, minimally coupled metric stress tensor of the massive constructive real quartic theory. All tests below use the same tensor and the line (t,0,0). We obtain a necessary condition on its exact mixed three-point function, a sharp criterion under stronger regularity assumptions, and a calculation of the obstruction for the formal term of order one in the quartic coupling. The exact constructive estimates needed to decide the question are open here.

## 1. What to measure

Use signature (+,−,−), units c = ℏ = 1 and a fixed unit of energy in estimates. In the simplest application take a scalar mass shell m and covariantly normalized states with inner product 2E (2π)² δ²(p−p′) in spatial momenta. Set P = p+p′, Δ = p−p′, s = −Δ² and q = √s for s ≥ 0. The parity-even conserved elastic matrix element, with the vacuum piece removed, is written as

    ⟨p|T^{αβ}(0)|p′⟩
       = [P^α P^β A(s) + (Δ^α Δ^β + η^{αβ} s) D(s)] / 2.              (1)

In this convention A(0) = 1 by the translation charge, and the free minimal pair is (1,−1). The spin-zero decomposition uses symmetry, parity, P·Δ = 0 and conservation. We require ordinary form factors in this application and exclude extra distributions at zero transfer. No improved tensor is substituted.

Here is the main obstruction, first stated for (1). Suppose

* A(q²) = Z + a(q), with a absolutely integrable on [0,∞),
* q [D(q²) + Z] tends to d at infinity,
* both form factors are real, continuous and locally bounded on s ≥ 0.

Use these assumptions on **exact** matrix elements for an implication about a fixed theory. Define

    C(b) = ∫₀^∞ a(q) cos(bq) dq.

If the packets below are admissible, a lower bound for even one nonzero real smooth compactly supported f requires

    C(b) ≥ 0 for all b ≥ 0,          C(0) ≥ d/15.                       (2)

In particular the second test compares an integral over all spacelike transfers with a coefficient at infinity. Strict failure gives unit packets tending to minus infinity for each fixed nonzero f. No ultraviolet expansion of the states in powers of the coupling is used in this implication. Section 2 gives the corresponding test without a mass pole. Section 3 proves necessity even for integrable tails with narrow peaks. Sections 4–5 give the converse on the compressed space under stronger hypotheses, including equality in (2).

For the minimally coupled formal tree plus one-loop kernel in the normalization λφ⁴/4!, a = 0 and d = λ/32. The deficit in (2) is λ/480. Section 6 gives its derivation and an explicit reason it cannot be promoted to an exact counterexample by taking the packet energy large at fixed λ.

## 2. States, restriction and hypotheses

### A dense starting domain

If the renormalized tensor is a joint tempered Wightman field with the scalar, take the span of scalar-field polynomials on the vacuum smeared with Schwartz functions, including finite sums and the vacuum. It is dense by scalar cyclicity in the vacuum representation. The following elementary version of the restriction argument explains the needed field hypothesis.

For two such vectors insert T between the two external products. In Fourier space translation invariance sets the insertion momentum equal to minus the sum of the external variables. Pairing against the external Schwartz tests times the insertion phase is smooth in the insertion point. Every derivative only multiplies by a polynomial in the external variables. Equivalently one can eliminate the conserved total momentum first, since translation invariance gives a delta with no normal derivatives. This yields the line matrix elements for a single mixed insertion. It suffices that those mixed distributions exist, are tempered and descend to the vector domain.

For the operator assertion, also assume the joint Wightman distributions with two tensor insertions. Smear T with f²(t) ρ_ε(x), where ρ is real smooth, compactly supported with integral one and ρ_ε(x) = ε⁻²ρ(x/ε). Applied to a polynomial vector, these operators converge in norm. Indeed in each mixed norm pairing the two T momenta are adjacent in the Wightman ordering. On the spectral support the partial sum ending at the first T is causal, so the spatial magnitude of that momentum is bounded by its absolute energy plus a constant times the sum of the absolute external momenta. The other spatial momentum obeys the same type of bound by total conservation. To use this for distributions, multiply the Fourier test by a smooth cutoff equal to one near the support, zero when the sum of squared insertion spatial momenta exceeds a large constant times one plus the sum of squared external momenta and insertion energies. A smooth cutoff in the ratio has polynomially bounded derivatives. On its support the external tests and the two time transforms give rapid decrease in all variables. The spatial Fourier factors converge to one in this product in Schwartz topology, by uniform derivative bounds, compact convergence and rapid decrease on the tails. Thus all mixed pairings have the same limit as both widths vanish, proving the Cauchy assertion. This gives a symmetric operator on the starting domain. A semibounded form there is closable and has a Friedrichs closure.

This argument is conditional on the mixed distributions. Existence of the basic scalar field alone does not establish them for the metric variation. Nor does density identify an arbitrary larger form domain with the Friedrichs domain. We will prove a maximal-domain statement for the compression in Section 4. For a negative test it suffices that the full form agree on the packet vectors. No full-space core assumption is needed for that direction.

### Packet normalization and mass windows

In two spatial dimensions the invariant shell measure is

    d²p / [2E (2π)²] = (1/4π) dE dθ/(2π).

Write c = 1/(4π). A packet with shell wave function c^(−1/2) u(E,θ) has squared norm ∫ |u|² dE dθ/(2π). For a scalar spectral window, use the positive mass-squared measure ρ_s of the scalar two-point function in this same convention. In the space generated by one smeared scalar on the vacuum the measure is the above shell measure times ρ_s(dμ), μ = p². This follows by disintegrating the positive Lorentz invariant two-point measure over massive orbits. Equivalently it can be taken as the normalization of ρ_s.

Choose a real smooth profile χ supported in a compact interval I inside (0,∞) with ∫ χ² dρ_s = 1. Fix E₀ > √(sup I). Use wave functions

    c^(−1/2) χ(μ) u(E,θ),           E > E₀,                             (3)

initially with finitely many angular harmonics and smooth compact energy support strictly inside this half-line. Their scalar products reduce to the same ones as for a shell. They are actual scalar test vectors under the scalar spectral representation. Extend the displayed Fourier test on positive energies by zero outside its support. Its spatial momenta stay away from zero, so the extension is smooth and compactly supported in momentum space. For an isolated mass atom one may isolate it with χ. A separate elastic sector with (1) needs only direct admissibility of the corresponding packets. The window is in invariant mass, with **no upper bound on energy**.

### A sufficient representation hypothesis on the mixed insertion

Here is a version allowing continuous spectrum. Assume the packet matrix elements of T at the origin have, after including the two χ factors, the following kernel K in the 00 component, in the sense that their value is c times the double integral of the product of the conjugate of u, K and v in the two measures dE dθ/(2π). Write α for the angle difference, r = √(E²−μ), r′ = √(E′²−ν), and set

    L = (r−r′)² + 4rr′ sin²(α/2),       s = L − (E−E′)².
    K(E,E′,α) = (1/2) ∫ [ (E+E′)² A(s) + L D(s)
                           + [2(E²−E′²)−μ+ν] B(s) ] dσ(μ,ν).           (4)

Here σ is a finite positive measure on I × I. The real functions A,D,B can depend measurably on (μ,ν), with signs and weights absorbed in them. Take σ symmetric and A,D symmetric in the two masses, B antisymmetric. For the covariant conserved version the additional tensor in (1) is [P^α Δ^β + Δ^α P^β − η^{αβ}(μ−ν)] B/2 with s B = (μ−ν) A. Contracting with Δ gives P^β [(μ−ν)A−sB]/2 since Δ·P = μ−ν. In the 00 projection the two cross terms contribute P⁰Δ⁰ + Δ⁰P⁰ = 2(E²−E′²). The metric term subtracts μ−ν only once. Only the 00 representation (4) is needed for the bounds. Formula (4) is a hypothesis, not an assertion that a general three-point distribution always has a measure density of this kind. A single equal mass with unit weight and B = 0 recovers (1).

For necessity use the following bounds. The estimates in the proof only sample transfers at large energy with bounded energy difference. Require the profiles to be continuous in s there, bounded on compact s intervals by a σ-integrable envelope, including a neighborhood of s = 0 from either accessible side. On s ≥ 0 write

    A(q²) = Z + a(q),                  q [D(q²)+Z] → d,
    B(q²) → 0,                         ∫∫₀^∞ |a(q)| dq dσ < ∞.           (5)

The limits are almost everywhere in the mass pair. Require |Z|, |d|, |B| and (1+q)|D(q²)+Z| bounded by a σ-integrable envelope for all q ≥ 0. Coefficients Z,d can depend on the masses. In (2) and henceforth for a window use

    C(b) = ∫∫₀^∞ a(q) cos(bq) dq dσ,   d̄ = ∫ d(μ,ν) dσ,   Z̄ = ∫ Z dσ,

with d replaced by d̄ in (2). The one-shell notation drops the bars. On packet supports (4) gives the same time-axis restriction directly by time translation and integration against f². Spatial mollifier factors are bounded and tend to one on compact external momenta. This last statement uses (4) as a momentum-space matrix element with its usual translation phases before mass integration. Alternatively the mixed-distribution argument above defines the restriction first.

## 3. Necessity with only an integrable forward remainder

Write ĝ(v) = ∫ exp(ivt) f(t)² dt, and use the same sign for all Fourier transforms. Set

    K_n(E,E′) = (1/π) ∫₀^π K(E,E′,α) cos(nα) dα,     k_n(E) = K_n(E,E).

The angular convention u = Σ_n u_n(E) exp(inθ) gives

    A_f[u] = c Σ_n ∫∫ u_n(E)* ĝ(E−E′) K_n(E,E′) u_n(E′) dE dE′.        (6)

Fix a real even nonnegative smooth compactly supported h of L² norm one. For example take a normalized bump proportional to exp(−1/(1−x²)) on |x| < 1, zero outside. Center h at R, use a single integer harmonic n(R) ≥ 2, and denote the resulting unit vector by u_R. The constant

    J = ∫∫ h(x) h(y) ĝ(x−y) dx dy = ∫ f² |ĥ|² dt

is strictly positive for every nonzero f by analyticity of ĥ and positivity on an open interval of f². For an explicit fixed choice one can use the same bump for f.

**Theorem 1.** Under the representation, admissibility and envelope assumptions of Section 2, including (3)–(5), the mean over R in [X,2X] of A_f[u_R]/R tends as X → ∞ to

    (2cJ/π) [C(0) − d̄/(4n²−1)]       for fixed n ≥ 2,
    (2cJ/π) C(b)                       for n(R) = max(2, floor(bR)), b > 0.   (7)

For a shell use (1) and the hypotheses of Section 1. The mean is the integral in dR divided by X. It is a device for choosing individual vectors. There is no averaging in space. If a limit is negative, take X tending to infinity and a center in each sufficiently large interval with ratio below half that negative limit. Then (6) tends to minus infinity for these unit vectors. The n = 2 case gives the strongest fixed-index constraint when d̄ > 0. Continuity at b = 0 gives the other constraint even when d̄ ≤ 0.

**Proof.** Put E = R+x and E′ = R+y on the fixed support of h. Uniformly there and for the compact mass interval,

    r = R+x+O(R⁻¹),    r′ = R+y+O(R⁻¹),
    s = s₀ + 4rr′ sin²(α/2),    s₀ = (r−r′)² − (x−y)² = O(R⁻¹).

The terms containing Z in (4) are affine in cos α and thus vanish in every harmonic used here. For negative s use A(s)−Z and D(s)+Z as the remainders. The factor [2(E²−E′²)−μ+ν]/(2R) = 2(x−y)+O(R⁻¹) is bounded on the packet. Thus the B term divided by R is dominated and tends to zero for every fixed α > 0. The D remainder L[D(s)+Z]/(2R) tends to d sin(α/2) for α > 0. It too is dominated, because L = s + (x−y)² and s is bounded below and O(R²) above. Both convergences hold in angular and mass L¹. The Fourier multiplier has modulus at most one, and

    (1/π) ∫₀^π sin(α/2) cos(nα) dα = −2 / [π(4n²−1)].                (8)

It remains to evaluate the A remainder. Its prefactor after division by R is (E+E′)²/(2R) = 2R + O(1). On 0 ≤ α ≤ M/R set u = Rα. Then s → u² and n(R)α tends to zero or bu. By compact domination the limiting contribution, including the angular normalization, is

    (2/π) ∫∫₀^M a(u) cos(bu) du dσ,

where b = 0 for fixed n. On M/R ≤ α ≤ π/2, for M ≥ 1 and large R, q = √s ≥ c₁ Rα and ∂q/∂α = rr′ sin α / q ≥ c₂ R for positive constants c₁,c₂. Thus the absolute contribution is at most a constant times the integrated |a| tail from c₁M.

The backward arc needs care because the angular Jacobian degenerates at π. For π/2 ≤ α ≤ π vary R with x,y,α and the masses fixed. Then q ≥ c₃ R and ∂q/∂R ≥ c₄ > 0 for all large R. Indeed ∂(rr′)/∂R = 2R+O(1) and ∂s₀/∂R = O(R⁻²). Consequently

    X⁻¹ ∫_X^{2X} R |a(q(R))| dR ≤ (2/c₄) ∫_{c₃X}^∞ |a(q)| dq.

Integration over the masses and the backward arc gives a vanishing error. All bounds survive integration with |h(x) h(y) ĝ(x−y)|. Taking X → ∞ and then M → ∞ proves (7). This last estimate avoids a pointwise decay hypothesis on a and justifies the selection of the centers. ∎

## 4. An exact diagonal test and the full compressed form domain

The next result can also be used without (4) or (5). On the Hilbert space of (6), assume the real symmetric kernels K_n obey, uniformly in n,

    |K_n(E,E′)| ≤ C (1+E+E′)^p                                            (9)

for some finite p, are bounded by C(1+E+E′)² for comparable high energies (ratio between 1/2 and 2), and have bounded continuous second partial derivatives there. All these requirements concern E,E′ > E₀. Near bounded energies only (9) is needed. Use the finite angular sums with smooth compact energy support as initial domain. In this section it suffices to assume the kernels are measurable at bounded energies and at disparate energies.

**Theorem 2.** Semiboundedness on this domain for one nonzero f is equivalent to

    inf over n and E of k_n(E) > −∞.                                     (10)

It then holds for all f. If (10) fails there are smooth unit packets diverging downwards for every nonzero f. When it holds, the closure equals the maximal domain of finite expectations obtained by smooth energy cutoffs described below.

**Necessity.** If k_n(R) tends to minus infinity along a sequence, R must go to infinity by (9). On the packets of Section 3 with this index and center, Taylor expansion at (R,R) gives

    A_f[u_R] = c J k_n(R) + O_f,h(1).                                    (11)

In fact symmetry makes the linear term proportional to x+y. Its integral vanishes by (x,y) ↦ (−y,−x), preserving x−y. The bounded Hessian controls the integrated remainder independently of both parameters. This proves necessity without assuming the kernels are bounded operators.

**Sufficiency.** Extend the diagonal to a function w_n on the real line by multiplying k_n by a common smooth cutoff in [0,1] equal to one at large energies, supported where the second derivative bounds hold, and putting it zero below the transition. Then |w_n(E)| ≤ C(1+|E|)² and |w_n″| ≤ C uniformly. First derivatives in the fixed transition interval are bounded by the function and second derivative bounds on a slightly larger interval, by a fixed-step difference quotient. Choose M ≥ 0 with w_n+M ≥ 0 for all n.

Let J₀ extend functions by zero from the energy half-line, and let F be convolution on the real line by f̂/(2π). It is bounded and self-adjoint since f is real. On the initial domain one has the identity

    A_f[u] = (1/2) Σ_n ∫ (w_n(v)+M) |F J₀ u_n(v)|² dv + ⟨u,B_f u⟩,        (12)

where B_f is bounded and self-adjoint. To see this, set z = (E+E′)/2 and δ = E−E′. Symmetry and Taylor's formula yield

    |K_n(E,E′) − w_n(z)| ≤ C (1+|δ|)^(p′)

for a fixed finite p′. On comparable high energies the difference is O(δ²), since the first derivative in the antisymmetric direction vanishes. Pairs outside this region are bounded in energy or have E+E′ controlled by a constant times 1+|δ|. In (6) this error times ĝ has uniformly bounded row and column absolute integrals by rapid decrease.

For the sandwich F w_n F expand w_n(v) at z. The product f̂(E−v) f̂(v−E′) is even in v−z, so the linear term integrates to zero. The constant term gives w_n(z) ĝ(δ)/(2π) by convolution. The error is dominated by a constant times

    ∫ |v−z|² |f̂(E−v) f̂(v−E′)| dv,

which decreases faster than every inverse power of |δ| by convolution of polynomially weighted Schwartz majorants. Schur's test therefore gives uniform operator bounds on both errors, hence also on their angular direct sum. The coefficient in (12) is 2πc = 1/2, and shifting by M costs only a bounded operator. This proves (12) and the lower bound.

**Core and maximality.** Write W_n(v) = √(w_n(v)+M). The domain

    D_f = { u in the compressed Hilbert space | Σ_n ‖W_n F J₀ u_n‖² < ∞ }    (13)

carries a closed semibounded form by (12). Indeed multiplication by W is closed and F J₀ is bounded. This also makes (13) dense because it contains the initial packets. Truncation in n converges in this graph norm. To justify energy truncation choose a smooth compact cutoff ζ equal to one near zero, with ζ_R(E) = ζ(E/R). On the full energy line the kernel of W_n [F,ζ_R] has absolute value bounded by

    C (1+|v|) |ζ_R(E)−ζ_R(v)| |f̂(v−E)|.

For R ≥ 1 and a nonzero difference at least one argument is in a fixed multiple of [−R,R], so |v| ≤ C R+|v−E|. The Lipschitz bound on the difference gives an integrable convolution majorant independent of R and n. These commutators tend strongly to zero, first on compactly supported finite sums by dominated convergence, then on the whole space by uniform boundedness. Hence

    W F J₀ ζ_R u = ζ_R W F J₀ u + o(1)

in norm for u in (13). On a fixed bounded input energy interval W F J₀ is bounded by |W_n(v)| ≤ C(1+|v|) and rapid decrease. Smooth compact functions supported strictly inside the energy half-line thus approximate the truncated vectors, including vectors reaching its lower endpoint. This proves the form-core claim.

The same cutoff forms are defined on all bounded-energy inputs by continuity, including infinite angular sums. For u outside (13), F J₀ ζ_R u → F J₀ u in L². On any bounded output interval W is uniformly bounded, so the positive term in (12) has liminf at least its value on that interval for u. Exhausting the line shows divergence to plus infinity. For u inside (13) the form converges by the core proof. This establishes the claimed maximality for smooth-cutoff expectations and independence of the choice of ζ. The full interacting domain across different spectral profiles and higher field products remains separate. ∎

The Hessian condition has a purpose. Consider the single abstract mode

    K(E,E′) = −(E+E′)² [1−cos(E−E′)].

Its diagonal vanishes and the kernel has quadratic growth. But the second derivative transverse to the diagonal grows quadratically. Choose h as above supported so narrowly that Re ĝ is positive on the support of the energy differences. Formula (6) divided by R² tends to a strictly negative constant by dominated convergence. Thus growth and a lower bound on the diagonal alone cannot imply (10) is sufficient.

## 5. Sharpness including the endpoint

For this section suppose (4) holds on the whole compressed space on its initial packets. Require Z̄ > 0. In addition to (5), assume the real functions in (4) have two continuous s derivatives on the accessible interval, with the following bounds using a common σ-integrable majorant H. All accessible s satisfy s ≥ −(√μ−√ν)² by timelike kinematics. For G equal to A, D or B and j = 0,1,2 require

    (1+max(s,0))^j |G^(j)(s)| ≤ H.
    |a(q)| ≤ H/(1+q)²,    |a′(q)| ≤ H/(1+q)³,    q ≥ 0.
    |D(q²)+Z−d/q| ≤ H/q²,                         q ≥ 1.                  (14)

Here a′ differentiates in q. Enlarge H to dominate |Z| and |d|. For one shell the same estimates suffice on s ≥ 0, and one can take the entire shell E > m. The high-energy proofs do not differentiate r at threshold.

**Theorem 3.** Under these assumptions (2), with d̄ for windows, is necessary and sufficient for a lower bound on this compression. The sufficient direction holds on (13).

First verify (9) and the Hessian condition. Each energy factor in (4) has at most quadratic growth. For comparable large E,E′ of size R,

    s = 2(EE′−rr′) − μ − ν + 4rr′ sin²(α/2).

The first three terms together are bounded, with derivatives of orders j = 1,2 bounded by constants times R^(−j). This follows by writing EE′−rr′ = (E−r)E′ + r(E′−r′) and E−r = μ/(E+r), likewise for the other mass. The angular term has derivatives bounded by constants times itself times R^(−j). Hence |∂^j s| ≤ C(1+max(s,0)) R^(−j) for j = 1,2, including mixed derivatives. The chain rule in (14) shows that a composed form factor has derivatives bounded by C H R^(−j). The prefactors in (4) obey C R^(2−j) bounds. Integration proves uniform boundedness of the Hessians, regardless of the harmonic.

We next obtain a diagonal expansion uniform in every integer n ≥ 2,

    k_n(E) = (2E/π) [ C(n/E) − d̄/(4n²−1) ] + O(1).                      (15)

At equal energy, q² = (r−r′)² + 4rr′ sin²(α/2), and the prefactor of B is (ν−μ)/2. The constant pair Z,−Z contributes nothing for n ≥ 2. In the D remainder q²[D(q²)+Z]/2 = dq/2 + O(H) for all q. Replacing q by 2E sin(α/2) costs O(E⁻¹) by the triangle inequality for spatial momenta. Equation (8) gives its contribution.

For the A remainder one needs more care because the prefactor is 2E². Uniformly on [0,π],

    q ≥ c₅ Eα,    |q−Eα| ≤ C(E⁻¹ + Eα³).

Thus the integrated replacement error is bounded, using (14), by a constant times

    H E² ∫₀^π (E⁻¹ + Eα³) (1+Eα)⁻³ dα = O(H).

The estimate is independent of n. Substitute u = Eα, then extend the u integral to infinity. The cost is bounded by a constant times H E ∫_{πE}^∞ (1+u)⁻² du. This proves (15). For n = 0, ±1 the constant pair gives respectively Z̄ E² and Z̄ E²/2 up to bounded errors, since its leading angular kernel is Z̄ E²(1+cos α). The remaining terms are O(E). These modes are bounded below because Z̄ > 0. Negative n duplicate the positive ones.

Necessity already follows from Theorem 1. For sufficiency, (14) and |1−cos t| ≤ min(2,t²/2) imply |C(b)−C(0)| ≤ C₆ b for b ≥ 0 by splitting at q = 1/b for b > 0. If d̄ ≤ 0, (15) is immediately bounded below. For d̄ > 0 and n = 2 the Lipschitz estimate and (2) give a bounded lower error even at equality. For n ≥ 3, continuity gives C(b) ≥ d̄/35 on some interval [0,b₀] since C(0) ≥ d̄/15. Outside it n > b₀E, so E d̄/(4n²−1) stays bounded at large E and C is nonnegative. This proves (10), and Theorem 2 completes the proof. ∎

The two tests are independent at the level of these kernel hypotheses. For example take one shell, a(q) = ε[1/(1+q²) − 1/(1+4q²)], ε > 0, Z = 1 and D = −1. Then A(0) = 1, d = 0 and C(b) = επ[exp(−b) − exp(−b/2)/2]/2 for b ≥ 0. The cosine integral follows by closing the exponential integral in the upper half-plane at the simple pole. All fixed n ≥ 2 pass the leading test, yet b = 2 gives a violation. This example illustrates why checking only a few angular indices cannot prove a lower bound.

For a check involving different masses, add to a unit tree term the mass pairs (μ,ν) = (1,4),(4,1) of weights 1/2, with A(s) = s/(1+s²), B(s) = (μ−ν)/(1+s²), D(s) = 0 on those pairs. They obey the conservation relation in (4). Their combined C(b) is π exp(−x)(cos x−sin x)/(2√2), x = b/√2, by the two upper half-plane poles of q²/(1+q⁴). At large R and fixed offsets E−R, E′−R, the limit of π K_n(E,E′)/(2R) is this same function when n ≥ 2 and n/R → b. This follows directly from the angular argument of Section 3, since the O(q⁻²) decay now makes the backward-arc error O(R⁻¹) without averaging. The mixed example in the script checks this limit and the interchange symmetry. It is a synthetic kernel.

For an independent finite-momentum check on one of these mass pairs, take p = (3,2,2), p′ = (2,0,0). Then μ = 1, ν = 4, s = 7, A = 7/50 and B = −3/50. The 00 component from the full tensor is [25·7−13·3]/100 = 34/25. Dropping one P⁰Δ⁰ term would give 151/100. This is a tensor identity at finite momentum, separate from the high-energy packets. The script assembles all nine components with rational arithmetic, checks their divergence, compares the projection with (4), and rejects the missing-factor variant. It also tests two moving momenta in both orders with zero and nonzero D.

## 6. The quartic interaction at first order

The calculation here is for a **formal coefficient**, with physical mass m held fixed. It asserts neither convergence nor differentiability of the constructive theory. It uses the metric variation of

    ℒ = (∂φ)²/2 − m²φ²/2 − λφ⁴/4! + counterterms,

with no finite curvature improvement. The minimally coupled flat tensor is ∂^αφ ∂^βφ − η^{αβ}ℒ, including the corresponding mass and vacuum counterterms. The vacuum term is subtracted. With this convention the connected one-to-one tree element is p^α p′^β + p′^α p^β − η^{αβ}(p·p′−m²), giving (1) with A = 1 and D = −1.

At order λ the two-point self-energy is a momentum-independent tadpole. Fixing the pole mass cancels this insertion, and its derivative gives zero wave-function correction. In the tensor the quartic tadpole with two external legs has factor 12/4! = 1/2 multiplying λ times the contraction. It cancels the mass counterterm in the tensor by the same mass prescription. Equivalently Wick order the vertex at this order and adjust the scalar vacuum constant. This statement is specific to first order.

The remaining tensor bubble has two external legs at the quartic vertex and two internal lines to the quadratic insertion. There are 4·3·2 contractions, canceling 4!. With dk denoting d³k/(2π)³, G(k) = k²−m²+i0, its coefficient of λ is

    i ∫ [ k^α(k−Δ)^β − η^{αβ}(k·(k−Δ)−m²)/2 ] dk / [G(k)G(k−Δ)] .       (16)

Symmetrization in α,β is implicit. The factor i comes from −i times the two propagator factors i², with the derivative momenta entering the insertion from opposite directions. This agrees with the canonical integrands in Maynard, Eqs. (19)–(21), prior to expansion in the spacetime dimension. We give the three-dimensional evaluation because the improved four-dimensional result there uses different renormalization.

For a convergent subtraction use the difference of (16) with the same expression at a heavy mass Λ, changing the mass in both numerator and denominators. At spacelike transfer one may work in the frame Δ⁰ = 0 and Wick rotate. The difference falls as fourth inverse power of Euclidean loop momentum and allows shifts. Combine denominators using ∫₀¹ dx/[xU+(1−x)V]² = 1/(UV) and shift k to ℓ+(1−x)Δ. Write z = x(1−x), M² = m²−zΔ². The even numerator is

    ℓ^α ℓ^β − η^{αβ}(ℓ²−M²)/2 − z(Δ^α Δ^β − η^{αβ}Δ²).

The first two terms divided by (ℓ²−M²+i0)² integrate to zero in the mass difference by integrating the derivative of ℓ^β/(ℓ²−M²+i0) in ℓ. In Euclidean variables the subtracted boundary term is O(1/radius). Odd terms vanish. The remaining −i times the scalar squared-propagator integral becomes

    ∫ d³ℓ_E / [(2π)³(ℓ_E²+M²)²] = 1/(8πM),

by radial integration. The heavy term vanishes as Λ → ∞ at every fixed spacelike transfer. This subtraction produces a transverse result, with no polynomial improvement added. The coefficient is ultraviolet finite. In particular the constant multiplying the independent local improvement tensor is fixed to zero, while the nonlocal function below need not vanish at zero transfer.

Thus the formal tree plus one-loop form factors in three dimensions are

    A_tr(s) = 1,     D_tr(q²) = −1 + λ D₁(q),
    D₁(q) = (1/4π) ∫₀¹ z / √(m²+z q²) dx.                               (17)

In particular D₁(0) = 1/(24πm) and q D₁(q) → (1/4π) ∫₀¹ √z dx = 1/32. The difference from the latter limit is O(m²/q²) because 1−(1+t)^(−1/2) ≤ t/2 and ∫₀¹ dx/√z = π. Differentiating the integrand with respect to s gives the symbol bounds of (14) since z/(m²+zs) ≤ C/(1+s). The curvature coupling remains zero.

An independent check works directly at Δ⁰ = 0. In (16) use spatial loop momenta k±Q/2 with |Q| = q, write E₊ and E₋ for √(m²+|k±Q/2|²), and integrate the Euclidean frequency ω first. For the product denominator (ω²+E₊²)(ω²+E₋²), the dω/(2π) integrals with numerators 1 and ω² are 1/[2E₊E₋(E₊+E₋)] and 1/[2(E₊+E₋)], respectively, by partial fractions. This gives

    q²D₁(q)/2 = (1/4) ∫ [1 − (|k|²−q²/4+m²)/(E₊E₋)] d²k / [(2π)²(E₊+E₋)].

After frequency integration this difference converges separately at each mass. For the heavy term scaling k by Λ gives O(q²/Λ) for fixed q. Indeed rationalizing the bracket gives numerator q²(m²+|k|² sin²θ) over E₊E₋(E₊E₋ + |k|²−q²/4+m²), with θ the angle between k and Q. When the mass exceeds q the integrand including 1/(E₊+E₋) is bounded by a constant times q²/(m²+|k|²)^(3/2). This supplies a direct check on the sign and factors in (17).

For any fixed harmonic n ≥ 2 the tree matrix element is identically zero even at unequal energies. Equations (11), (15) and (17) give, at n = 2,

    A_f,tr[u_R] = − λ J R / (960 π²) + O(1).                              (18)

In particular the **coefficient of λ itself** is unbounded below on a subspace annihilated by the tree form, with no changing time width. This is a restriction on possible uniform remainder estimates. If the exact shell exists with (1) on these packets and satisfies a lower bound, then for each fixed λ > 0 it must satisfy

    liminf_{R→∞} (A_f,exact[u_R] − A_f,tr[u_R])/R ≥ λ J/(960 π²).          (19)

The matching uses the exact physical mass and normalization in both kernels. A remainder bounded by C λ² R + o_λ(R) with C independent of small λ would therefore disprove the bound at sufficiently small fixed positive λ. Such a remainder estimate is **not** obtained here. Alternatively, under (5), an exact family with ∫|a| dq = o(λ) and d = λ/32 + o(λ) as λ decreases to zero would fail (2) for all sufficiently small positive couplings. No interchange of the high-energy and small-coupling limits is justified by ordinary fixed-momentum perturbation theory.

### A test of the inference from perturbation theory

At the level of real, conserved elastic kernels one can preserve the entire fixed-transfer asymptotic series and reverse the semiboundedness verdict. Set m = 1 in mass units and λ > 0 small, ε = exp(−1/λ), Z = 1−ε and take

    A_L(q²) = Z + ε / [1+(q/L)²],       D_L(q²) = −Z + λ D₁(q).

These examples share A_L(0) = 1, the same D_L, the same Z and d = λ/32. They obey (14) at each fixed λ, with constants allowed to depend on it. The differences from (17) at fixed transfer are bounded by ε for either component. But C(b) = επL exp(−Lb)/2. For L = 1 condition (2) fails at small λ. For L = λ/(240πε) it holds exactly at the endpoint. Hence Theorem 3 gives opposite outcomes. These are tests of what the kernel assumptions imply, with no claim that either completion is a local quantum field theory or a permissible change of tensor in PC-91569.

## 7. What is missing for PC-91569

The obstruction concerns matrix elements of the specified tensor. Applying the tests requires justification of the renormalized metric insertion on the packet domain in the infinite-volume Minkowski theory. In particular the Wightman axioms for the scalar and covariance of a Euclidean measure under isometries do not by themselves verify (4)–(5) for this insertion. The spectral-window test avoids a particle pole but still requires control of the mixed matrix elements. The exact values of C and d̄ have not been determined. Satisfying (2) on a compression would leave matrix elements between different profiles and higher field products uncontrolled. The original all-state question at fixed strictly positive coupling remains unresolved.
