# Inverse-cube time for the finite-depth gravity–capillary problem on the line

## 1. Claim and comparison

Write ψ for the trace of the velocity potential and u = ∂ₓψ. Thus u is the horizontal velocity at the surface plus its vertical velocity times the surface slope. Use tension per unit density. Measure lengths in units of the depth h and time in units of √(h/g), and put b = tension/(gh²).

**Theorem (partial result for [PC-8272](https://openrsi.foundation/openrsi-physics/commons/p/PC-008272/)).** Fix any 0 < b < ∞. Take a sufficiently large fixed integer s (one can take 1000, with no attempt at optimization). For every smooth irrotational graph datum with η and u in all Sobolev spaces and

    ‖η₀‖_{H^{s+5/2}} + ‖u₀‖_{H^{s+1}} ≤ ε,

there is a unique smooth solution, modulo the potential gauge, for |t| ≤ c ε⁻³. The same unweighted norm stays ≤ C ε. Here 0 < ε ≤ ε₀ and c, C, ε₀ depend only on s and b in the stated units. In particular this applies to **all** such data of size ε with the additional terms ‖⟨x⟩η₀‖₂ + ‖⟨x⟩u₀‖₂ in the norm, on the real line. No mean constraint or frequency preparation is used. There is no assertion of a uniform bound on evolving spatial moments.

This is a polynomial lower bound. Global or exponential time remains open. Constants need not be uniform as depth, gravity or tension tend to limiting values. In particular taking b to zero in the proof is invalid.

[Düll's survey, p. 11](https://arxiv.org/pdf/1612.06242) discusses the open problem. [Düll's wave packet theorem and §2](https://arxiv.org/pdf/1907.03014) supply context and the arc length formulation. The packet approximation time uses a carrier amplitude and hypotheses on resonances. [Berti, Feola and Franzoi](https://arxiv.org/pdf/1905.05424) already isolate bounded three-wave resonances and obtain inverse-square time for all parameters on the circle. [Berti, Maspero and Murgante](https://arxiv.org/pdf/2212.12255) obtain arbitrary fixed polynomial times on the circle for a full measure set of tensions. See also [Berti's survey](https://arxiv.org/pdf/2512.22115). The local energy bound in [Alazard, Ifrim and Tataru, Theorem 1.1](https://arxiv.org/pdf/1910.02529) has a small control hypothesis and a low Bond number regime. None of these long-time estimates is invoked.

The contribution here is an estimate for all fixed positive parameters for the full equations on the line. We use a bounded-frequency reserve controlled by the conserved energy, a half-order cancellation in two real modes, and a quartic argument using separated group velocities. The latter draws on the interaction Morawetz method of [Ifrim and Tataru](https://arxiv.org/abs/2205.12212). For related transport issues in higher dimensional pure gravity see [Ifrim, Pineau and Tataru](https://arxiv.org/abs/2611.36584). The precise elementary interaction estimate needed here is proved in §7.

### Conventions

The Fourier transform uses exp(−ikx), inverse measure dk/(2π). Multipliers are denoted by their symbols. All functions in multilinear forms have real physical components unless explicitly complexified. We integrate products of Fourier transforms over sum of frequencies zero, with one variable eliminated. A symbol is always symmetrized in the pairs (frequency, branch) before cancellation tests. O(Xʲ) in a Banach space means a norm bound for X small. Constants can depend on fixed cutoffs. All spatial derivatives below are in arc length a unless x is specified.

## 2. The equations and the bounded frequencies

Use the arc length parametrization (X(a,t), y(a,t)), tangent (cos θ, sin θ), upward normal (−sin θ, cos θ), fluid velocity components v,U along these directions, and parametrization velocity components T,U. Define

    κ = θₐ,    Tₐ = Uκ,    δ = v − T,    d = δₐ,    e = Uₐ + vκ,
    D = ∂ₜ + δ∂ₐ.

Take T to be the centered primitive (convolution with sign/2). This choice just translates the arc coordinate. It exists since Uκ is integrable. In the notation of [Düll, (48)–(58)](https://arxiv.org/pdf/1907.03014) the equations read

    Dy = U cos θ + v sin θ,          Dv = −sin θ + bθₐₐ + Ue,
    Dθ = e,                         Dd = bθₐₐₐ − cκ − d² + e²,
    c = cos θ + DU + ve,            yₐ = sin θ.                         (1)

Indeed differentiating the curve velocity gives Tₐ and θₜ = Uₐ + Tκ. Tangential acceleration is Dv − Ue and the surface pressure is −bκ up to a constant. Differentiating vₐ − Uκ and using [D,∂ₐ] = −d∂ₐ gives (1).

Put

    K(k) = −i tanh k,     σ(k) = √((1+bk²) k/tanh k),
    ω(k) = σ(k) tanh k,   p = σθ,    a₁(k) = σ(k) tanh²(k)/k.

Use smooth continuation at zero. Here ω is odd and ω′ is even. Write

    X_s = ‖y‖₂ + ‖θ‖_{H^{s+3/2}} + ‖v‖_{H^{s+1}}.

For small X_s this is equivalent to the Eulerian norm in §1. Indeed Xₐ = cos θ, v = (u ∘ X) cos θ, ηₓ ∘ X = tan θ. Use change of variables, the chain rule up to integer order, and the double-integral difference quotient for the last half derivative. Derivatives of the inverse map follow by applying (cos θ)⁻¹∂ₐ. The same formulas starting with da/dx = √(1+ηₓ²) give the reverse bound. We use one-dimensional Sobolev multiplication throughout. In particular Hʳ is an algebra for r > 1/2, by Fourier convolution and Cauchy–Schwarz.

For smooth solutions the physical energy

    (1/2) ∫fluid |∇φ|² + (1/2) ∫ η² dx + b ∫ (√(1+ηₓ²)−1) dx

is conserved, by pairing Euler with velocity, using incompressibility, the kinematic condition and the pressure work at the surface. Integration with cutoffs is justified by finite kinetic energy and square integrability of the decaying pressure perturbation and velocity for smooth data (or use the Hamiltonian identity with trace ψ for the approximants of §9). The kinetic energy is comparable to ‖u‖²_{H^{−1/2}}. Indeed flatten vertically by z = r+(1+r)η(x), −1 ≤ r ≤ 0. The Dirichlet integrals are comparable for every extension by the uniform bi-Lipschitz bound. Minimize on each strip with fixed trace and free bottom. On the flat strip the harmonic extension has factor cosh((1+r)k)/cosh k, giving weight tanh(k)/k on u. Hence

    ‖y‖_{H¹} + ‖v‖_{H^{−1/2}} ≤ C ε.                                  (2)

The negative norm follows by duality since v da = u dx and H^{1/2} is preserved up to constants by a bi-Lipschitz change. We will first work with smooth data with ψ in all Sobolev spaces. The last section removes this auxiliary restriction.

## 3. A strip trace estimate with a symbol version

We give some detail because the gain in this estimate and smoothness at zero both matter. If F is holomorphic in the fluid and real on the bed, write at the top

    exp(imθ) F = f − i g,      g = K f + R_m(y,θ) f,     m = 1,2.

For the complex velocity (horizontal minus i times vertical) this gives U = K v + R₁v. For its complex derivative the formula is e = K d + R₂d, by differentiating exp(iθ)F along the curve. These fields have square integrable traces for smooth solutions.

**Trace lemma.** For r ≥ 8 fixed the remainder is analytic near zero geometry in Hʳ × Hʳ, linear in f, with

    ‖R_m f‖_{Hʳ} ≤ C_r (‖y‖_{Hʳ}+‖θ‖_{Hʳ}) ‖f‖_{H^{r−3}}.             (3)

In its terms linear and quadratic in geometry, the Fourier symbols are smooth with polynomially bounded derivatives. When one argument has size N ≫ 1 and all others have size at most L ≪ N, they have order zero in the large variable up to polynomial factors in 1+L. This means that each derivative in the large variable gains N⁻¹. If f is the large argument, there is arbitrary additional decay in N. These assertions hold also after a fixed number of ordinary derivatives in the small variables.

**Proof.** Pull F back by Z = X(a)+i[r₀+(1+r₀)y(a)] on −1 ≤ r₀ ≤ 0, writing z for r₀ in this paragraph. The pulled back function H satisfies

    (∂z − i∂ₐ)H = q ∂ₐH,    q = i((1+y)/(cos θ + i(1+z)sin θ) − 1),
    Im H(−1) = 0,           Re H(0) = f − Re((exp(imθ)−1)H(0)).

This also defines an analytic extension of the operator to independent y,θ. Use the norm Yʲ given by the L² norm in k of ⟨k⟩ʲ sup_z |Ĥ(k,z)|. Products satisfy the same convolution estimates as Sobolev products.

For forcing S and real top datum f₀ the flat inverse maps Y^{j−1} × Hʲ to Yʲ. For k ≥ 0 put P = Ĥ(k), M = conjugate of Ĥ(−k). Then

    P(z) = exp(−k(z+1)) P(−1) + ∫_{−1}^z exp(−k(z−r)) Ŝ(k,r) dr,
    M(z) = exp(kz) M(0) − ∫_z^0 exp(k(z−r)) conjugate(Ŝ(−k,r)) dr,
    P(−1) = M(−1),          M(0) = 2 f̂₀(k) − P(0).

Solving uses denominator 1+exp(−2k). Each forcing integral gains ⟨k⟩⁻¹. Smoothness through k=0 follows by solving the same two-point ODE with signed k on a bounded interval of frequencies (the determinant is nonzero). For S=0 the top value is (1−tanh k) f̂₀(k). Thus the displayed nonlinear boundary problem is a convergent Neumann series on Y^{r−3}. The solution agrees with the physical trace by uniqueness, or by first working at a fixed low index for smooth fields. Smooth strip fields with one extra square-integrable vertical derivative at the required horizontal orders belong to these spaces by the one-dimensional vertical Sobolev inequality.

Near the top the positive frequencies are smoother. Use three nested smooth vertical cutoffs vanishing near −1, each preceding cutoff one on the support of the next, all one near zero. For a cutoff ρ the positive part of ρH has zero bottom data. Its forward integral has source

    P₊(q ∂ₐ P₊(ρH)) + P₊(q ∂ₐ P₋(ρH)) + P₊(ρ′H).

Here P₊ and P₋ restrict to positive and negative k. To go from j−1 to j the first term is absorbed by smallness in Yʲ after integration. In the second term the q frequency dominates both the input and output, so its Y^{j−1} norm is controlled by ‖q‖_{Yʳ} ‖H‖_{Y^{r−3}} (put the differentiated H in Fourier L¹). The last uses the preceding cutoff. Inverting the small first term by a geometric series at each stage also proves analytic dependence. This gives P₊H(0) in Hʳ. For k>0 the transform of f−ig is the positive part of exp(imθ)H(0). The additional product with exp(imθ)−1 is controlled by the same sign split, without a derivative. Hence g−Kf is analytic into Hʳ, vanishes at zero geometry and satisfies (3).

For clarity the symbol assertions can be read directly from the same inverse. In a finite Taylor term the flat inverse takes a frequency equal to a sum of input frequencies. Its boundary operator has bounded derivatives, its forcing operator gains one power, and a derivative of order n in a large frequency gains n further powers in both estimates. This follows from the displayed exponentials by bounding tⁿ exp(−kt) and its integral on t ≥ 0, including reflected paths. On a branch of the expression containing a unique large frequency each ∂ₐ applied before a forcing inverse costs at most the power regained by that inverse. Factors outside this branch cost only powers of 1+L. If f is large, all intermediate frequencies on its path have the same sign as that input in the signed H equation, except for reflection at the boundary coupling of P,M. More explicitly, for the positive output near the top iterate the cutoff argument above on the finite Taylor coefficients. The negative-to-positive term cannot contain a large f with only small geometry, since at most two small frequencies are added. The positive-to-positive term uses one lower geometry degree and no net loss. The cutoff derivative term gains one inverse power at the same degree from the preceding, wider cutoff. Starting with the flat exponential, induction on the desired gain and then the degree gives every power, also for differentiated kernels by the exponential estimates. Multiplication by the top rotation preserves this conclusion. The subtracted flat term has the same property on the positive side for f−ig. Reflection gives the assertion for g−Kf at negative frequency. This proves the lemma.


## 4. Two real modes with only transport above order zero

We establish the precise reduction used later. Write Λ(k)=⟨k⟩ and take a smooth real even cutoff χ equal to one on |k| ≤ 1 and zero for |k| ≥ 2. Let J=(1−χ)/(ik), L=ΛJ. For λ=±1 set

    f = χ y + Jθ,     z = χ v + Jd,      wλ = Λ(z + λσ f),
    qλ = d + λp,      wλ = Λχ(v + λσ y) + L qλ.

Here z is a surface variable from now on. The exact reconstruction identities are

    θ = fₐ + χ(θ−sin θ),    y = f − J(θ−sin θ),
    d = zₐ − χ(Uκ),         v = z + J(Uκ),      δ = z − A,    A = χT.      (4)

In particular w in Hˢ is equivalent to X_s for small states, with analytic reconstruction. Solve first for θ by small analytic perturbation of the identity, then for v using (3). The products defining T have L¹ bounds as well, so A is bounded with all derivatives O(X_s²), has frequencies ≤ 2, and Aₐ = χ(Uκ). No bound on T in L² is assumed.

Use a smooth real cutoff π(l,k), even under simultaneous reflection, supported for |k|≥4, |l|≤|k|/8 and equal to one for |k|≥8, |l|≤|k|/16. Use ordinary rescaled smooth cutoffs on these sets. Write Π(c,m h) for the product with symbol π(l,k)m(k), coefficient frequency l, input k. Put

    B(k) = −tanh(k)/(2k),      Wλ = wλ + Π(κ,B w_{−λ}).                   (5)

The operator in (5) gains a derivative on w since the coefficient is low and B has order −1. This change also has an analytic inverse by the implicit function theorem. In particular ‖W‖_{Hˢ} ≍ X_s. Denote the linear and quadratic parts of z(W) by Z₁ and Z₂. Here Z₁ = Λ⁻¹(W₊+W₋)/2 and Z₂ is obtained by substituting −Π(κ_lin,B W_{−λ}) for Wλ in Z₁, with κ_lin = ∂ₐ²( (W₊−W₋)/(2Λσ) ).

**Reduction.** In these variables

    (∂ₜ + iλω)Wλ = −δ ∂ₐWλ + F₂,λ(W) + F₃,λ(W) + F_{≥4,λ},
    δ = Z₁ + Z₂ + Z_{≥3} − A.                                           (6)

Here Z_{≥3} = O(X_s³) in H^{s+1}. Fⱼ is bounded j-linear on Hˢ for j = 2,3 and F_{≥4} = O(X_s⁴) in Hˢ. F₂,F₃ have smooth symbols, with polynomial growth of any fixed number of derivatives. With one frequency N large and the rest ≤ L₀ ≪ N they have order zero in N, in the sense of §3. Z₂ has order at most −1 there. The symbols F₂,F₃ are imaginary and odd under simultaneous frequency negation, and Z₁,Z₂ are real and even. These statements concern the multilinear symbols on real components, with the factor i from differentiation included.

### Proof of the reduction

In (1) split c = 1+i a₁ p+C, using K(bθₐₐ−θ)=i a₁ p. Here C is O(X_s²) in Hˢ. For verification use the exact formula

    C = cos θ−1 + ve + K(θ−sin θ + Ue) + [δ,K]vₐ
        + R₁ vₜ + (∂ₜR₁)v + δ ∂ₐ(R₁v).                                (7)

The time derivative of R₁ in (7) differentiates only y,θ. By (1), yₜ,θₜ belong to Hˢ, vₜ to H^{s−1/2}. Apply (3) and its analytic derivative at r=s and s+1 as needed. In (7) and below the leading quadratic coefficient uses only linear time derivatives inside R terms. All products with the centered primitive are bounded using its supremum and the Sobolev bounds on its derivative. For example, its high part is J(Uκ), and the low part has bounded derivatives of every order.

For commutators [δ,m]hₐ with a smooth order-zero multiplier the symbol in d,h is

    (m(k)−m(k+l)) k/l.

It extends smoothly across l=0, including for the bounded primitive, by the difference quotient. It is bounded for |l|≪|k| by differentiation and elsewhere by the quotient or smoothness at the origin. This proves the Hˢ bound by convolution. The same argument applies to compactly supported smooth multipliers. Constants in δ cancel. Equivalently the commutator uses δ(a)−δ(a′), the integral of d between these points.

Equations (1) now give

    Dd = −(1−b∂ₐ²)θₐ − κ i a₁ p − Cκ − d² + e²,
    Dp = σ Kd − [σ,δ]κ + σ R₂d.

In the first line replace κ i a₁ p by Π(κ,i a₁ p) with bounded quadratic error in Hˢ. Outside the cutoff a high p has frequency no larger than a constant times that of κ, and κ belongs to H^{s+1/2}. In the second line

    −[σ,δ]κ = Π(κ,i a₁ d) + bounded quadratic error in Hˢ.                (8)

Indeed the symbol before subtraction for inputs d(k), κ(l) is i(σ(k+l)−σ(l))/k. When |l|≪|k|, subtracting i a₁(k) leaves a bound by a constant times

    |l|⟨k⟩^{−1/2} + ⟨l⟩^{3/2}/|k| + ⟨k⟩^{1/2} sech² k.

When |k| is at most a fixed multiple of ⟨l⟩ the bound is O(⟨l⟩^{1/2}) by the mean value theorem. Convolution proves (8). The other term σR₂d uses (3) at r=s+3/2. Thus

    (D+iλω)qλ = λ Π(κ,i a₁ q_{−λ}) + bounded terms starting at degree two.

Passing to w gives the same leading coupling with w in place of q. The commutator with L in that coupling gains one high power at a cost of one low derivative by L(k+l)−L(k). The commutator with transport was estimated above. For the low piece use

    Dy = Kv + R₁v + U(cos θ−1)+v sin θ,
    Dv = −yₐ + b yₐₐₐ + b(θ−sin θ)ₐₐ + Ue.

The linear terms diagonalize exactly because σ tanh k = ω and σ² tanh k = (1+bk²)k. All other low output terms are bounded, including the transport commutators. The complete list of commutators added in forming Dwλ from (1) and Dqλ is [δ,Λχ]vₐ + λ[δ,Λχσ]yₐ + [δ,L]∂ₐqλ. In particular no expansion of a low-frequency primitive as an L² function is required.

Applying D+iλω to (5) cancels the displayed coupling since

    a₁(k)+2ω(k)B(k) = 0.

The defect contains (ω(k+l)−ω(k))B(k) of size O(|l|⟨k⟩^{−1/2}) on π. The remaining terms are Π(κₜ,Bw), the correction applied to the nonlinear material equation for w, and

    δ∂ₐΠ(κ,Bw) − Π(κ,B(δ∂ₐw)).

They are bounded in Hˢ. Indeed κₜ = ∂ₐ(e−δκ) is controlled in H^{s−1}, Π with B gains one derivative on its second argument, and the last two products can be estimated separately. This proves the analytic bounds in (6), with Taylor remainders by convergence on a smaller ball.

Here are details ensuring that those bounds give the required **symbols**, since a Sobolev estimate alone would not suffice. Use (1), (3)–(8) as the Taylor algorithm, taking the terms of total degree ≤ 3. The only uses of an undifferentiated T in the bounded part can be in Cκ, κₜ in (5), or the last transport commutator. In C, to degree two, use (7) with the divided commutator above. Terms containing T in yₜ, θₜ or vₜ are at least cubic, as is T∂ₐ(R₁v) or higher. In κₜ the T term has degree three and is multiplied by w. The last transport commutator already has two factors besides δ. Thus through degree three the bounded terms use smooth symbols only. In the separate transport term A is retained exactly.

For the large-variable estimates one may track the following orders relative to W, when exactly one leaf of a product is large. A factor at low frequencies is allowed polynomial cost in the low sizes.

| Factor | Upper order on a large input |
|---|---:|
| w, p, d, e | 0 |
| θ, y, κ | −3/2, −5/2, −1/2 |
| v, z, U | −1 |
| θₜ, yₜ, vₜ in the quadratic part of (7) | 0, −1, 1/2 |
| C through degree two | 0 |
| R₂d | −3/2 |
| correction Π(κ,Bw) | −1 |

For y use (4), for U the large-f gain of (3), and for C use that gain on vₜ and the order-zero estimate on differentiated geometry. In each commutator the displayed difference estimate differentiates with one gain per large-variable derivative, by the integral mean value formula. The half-order terms use the subtractions in (8) and in the d equation. In Π(κₜ,Bw) the differentiated coefficient can only be low in this configuration. In the last transport commutator if δ is large in the second product its order −1 pays for the derivative, and if w is large the B factor pays. Implicit reconstruction to fixed degree only substitutes the preceding orders from (4),(5), starting with the linear maps. This proves the symbol claims including derivatives. For example, when the output of a node is small because two large descendants cancel, one uses polynomial bounds instead of this table.

Finally the simultaneous reflection of space and time acts by reflection on y,v and by negative reflection on θ,U. This follows also from complex conjugation and horizontal reflection for the trace lemma. T is even under this operation with the centered convention, d,p are odd, w,W even. Equations (1) and the reconstruction respect these parities. Each term in (6) therefore has the stated parity, and reality supplies the real or imaginary assertion. This finishes the reduction.


## 5. The cubic energy correction

Let m(k) be smooth even, zero for |k| ≤ K₀, equal to ⟨k⟩^{2s} for |k| ≥ 2K₀, with a nonnegative scaled transition. K₀ is sufficiently large depending on b. Define

    E₂ = (1/2) Σλ ∫ m(k) |Ŵλ(k)|² dk/(2π),
    Qλ = −Z₁ ∂ₐWλ + F₂,λ,      H₃ = E₂′[Q].

A prime with square brackets denotes a directional derivative. Write h₃ for the symmetrized symbol of H₃ and Φⱼ = Σ λᵢ ω(kᵢ) on Σkᵢ = 0. Linear differentiation multiplies a j-form by −iΦⱼ. Set

    E₃ = trilinear form with symbol h₃/(iΦ₃).                              (9)

All divisions in this proof are on the support of their numerators with smooth extensions as specified below. In particular no quotient is taken through a nontrivial bounded-frequency time resonance.

The bounded-frequency strategy of [Berti, Feola and Franzoi](https://arxiv.org/pdf/1905.05424) has a different implementation here. The continuous third frequency can approach zero with no lattice gap. The division below is on the differentiated energy, using parity to remove that zero.

Here and below N denotes the largest dyadic size, using size one at the origin. When exactly two inputs have size comparable to N, use coordinates k,−k−Σl,l with l the tuple of remaining frequencies, |lᵢ| ≤ L₀ ≪ N, L₀ ≥ 1. An order bound in these coordinates includes ordinary small-variable derivatives and scaled large derivatives N∂k, up to a fixed finite number, with a polynomial cost in L₀. We write this cost as L₀^P and allow P to increase a finite number of times independently of s. The treatment when at least three inputs have size comparable to N is described below.

For large |k|, ω(k) has leading term √b sign(k)|k|^{3/2}, with error of order −1/2 including symbol derivatives. If three frequencies are comparable, the absolute value of Φ₃ is bounded below by c_b N^{3/2}. Indeed the largest magnitude is the sum of the other two and the power 3/2 is strictly superadditive. If the third frequency l is small and the high branches are different the same bound holds. If the high branches agree,

    Φ₃/l = −λ ∫₀¹ ω′(k+tl) dt + λ₃ ω(l)/l,

whose magnitude is at least c_b √N when |l|/N is sufficiently small and N sufficiently large. This uses |ω(l)/l| ≤ C_b √⟨l⟩. Choose the small ratio first and then K₀. All assertions about comparable regions allow constants depending on that fixed ratio. Thus a time resonance touching this high region must have l = 0. In contrast at lower frequencies, for example, ω(2x)=2ω(x) holds for b=tanh²(x)/(x²(3−tanh²(x))) by direct substitution. No assumption excludes this curve, its intersections with curvature degeneracies, or b=1/3.

For the same high branches h₃ vanishes at l=0 by reflection and symmetry. More precisely h₃/l has order at most 2s. Indeed for the transport part with Z₁ on the low leg the pair of terms has high factor proportional to

    m(−k−l) k + m(k)(−k−l).

Its division by l has the asserted estimate by differentiation. All other terms are of order at most 2s before division, since F₂ has order zero and Z₁ has order −1 on a high leg. They vanish together at zero and the ordinary l derivative has the same bound. With different high branches the leading transport pair is absent because transport preserves the branch. Thus the symbol of E₃ has order at most 2s−1/2 with two high inputs. For comparable inputs it has ordinary derivatives bounded by C_s N^{2s+P}, directly from (9), with no resonant divisor. These estimates apply at the edge of the cutoff as well. Formula (9) defines a real form with even symbol and gives

    |E₃| ≤ C_s ‖W‖_{Hˢ}³,        E₃′[−iλωW] = −H₃.                       (10)

For the bound put the two highest Fourier factors in L² and the third in L¹. On the separated part sum the two high norms by Cauchy–Schwarz in dyadic size at each time. On the comparable part the third weighted factor absorbs the polynomial loss. For example a factor at size M has Fourier L¹ norm at most C M^{1/2−s} times its weighted L² norm. The corresponding bounds are summable since s is chosen much larger than the losses. More detailed derivative and summation conventions are given in §8.

### The quartic remainder

To compute the transport contribution to E₂ use the exact symmetric expression

    −(i/2) (m(k′) k + m(k) k′) δ̂(l),       k+k′+l=0

for each equal branch pair. If the velocity is −A, replace δ̂(l) by −χ(l) (Uκ)̂(l)/(il), with the smooth difference quotient on the rest of the symbol. This is valid for the centered primitive distribution since the numerator vanishes at l=0. This low-frequency operation gains no factor 1/l in the estimate. Let H₄ be the following quartic form.

1. Take E₂′[F₃ − Z₂ ∂ₐ W].
2. Add the preceding symmetric contribution for −A using just (Uκ)₂ = (K v_lin)κ_lin.
3. Add E₃′[Q].

All linearizations here are the ones in (4),(5). This prescription specifies the form including all symmetric factors. Through order four one now has

    d(E₂+E₃)/dt = H₄ + O(X_s⁵).                                        (11)

We justify the differentiated remainders and the size of the symbol h₄.

For E₂ the discarded F term follows by Cauchy–Schwarz. For a velocity in H^{s+1} the symmetric expression is bounded by its H^{s+1} norm times C_s ‖W‖²_{Hˢ}. With velocity low this follows from the difference estimate ≤ C_s |l| N^{2s}, and with velocity high its extra derivative suffices, putting the smallest factor in Fourier L¹. Apply this to Z_{≥3}. For −A use the divided expression and the O(X_s³) error in the low projection of Uκ.

For E₃, terms of degree ≥ 3 on a differentiated leg with Hˢ control are handled by (10) and polarization. For the remaining term −V∂ₐ W with V=Z₂+Z_{≥3}−A, put V in H^{s+1} if it is a Z term. When V is small in frequency relative to the two high W legs, combine its insertions on those legs. If n denotes the symbol of E₃, the two terms, up to a common factor, are

    k n(k+l,k′,r) + k′ n(k,k′+l,r),       k+k′+l+r=0.                    (12)

The n arguments retain their branch labels. The difference is taken in the large variable with r fixed. Its gain |l|/N cancels the large derivative. The sum of the two prefactors costs only |l|+|r|. Insertion on the small leg costs only |r|. When V is high and there are just two high inputs in total, either the differentiated W is low, or its frequency merges with V to give a small output and both undifferentiated W's are low. In the latter case the extra derivative on V covers the cost, and the n weight is bounded by the weight for the two high inputs, up to polynomial cost in the low sizes. With three or more high inputs polynomial losses are harmless.

For the A insertion one must also account for its primitive. Sum over **all three** insertions before dividing by il. At l=0 the sum vanishes by Σkᵢ=0. For |l|≤2 the derivative of the combined expression is still bounded by C_s N^{2s} L₀^P in the separated case. Indeed in (12) take k′=−k−r−l and differentiate the difference, using the same large-variable derivative. The small-leg term has only a small prefactor and ordinary derivatives. Comparable configurations use the polynomial derivative estimate. Multiply the quotient by χ(l)(Uκ)̂(l), whose L¹ norm is O(X_s²). This proves (11). These primitive arguments can also be obtained by the identity for the centered primitive tested against a smooth factor vanishing at zero, followed by density of Schwartz inputs in the indicated norms.

On two high inputs the symbol of H₄ has order ≤ 2s, including scaled high derivatives and ordinary low derivatives. For steps 1 and 2 use the symmetric estimate, the single-large-input bounds on F₃ and Z₂, and the following convention for a small energy slot. If both high leaves occur inside a nonlinearity paired against a small W, the weight is at most C_s L₀^{2s}. Even a crude N^p loss including rescaled derivatives then gives at most C_s N^{2s} L₀^p when p ≤ 2s. This also handles cancellations inside such a nonlinearity. For step 3 use (12) with V=Z₁ and the same gain. There is a detail when the two high inputs merge into Q and the two remaining inputs are small. Then the Q output is small, its transport factor has the large derivative canceled by Z₁ on the other large leaf, and F₂ with two high inputs can be estimated directly as follows. In the d,p equations the cutoffs on the **output** are bounded by powers of L₀. Products of d,e are order zero. The factor κ of order −1/2 covers the half order of i a₁ p, and in [σ,δ]κ the high δ and κ have combined order −3/2. For R₂d the strip inverse with one high geometry input and one high d can cost one high derivative when their sum is small, paid by the geometry order −3/2. R₁v has the same bound. The low y,v equations have at most bounded quadratic symbols there, and the gauge cutoff π is absent for such a merge. The transport commutators with L or low multipliers use d and a bounded quotient. These checks also give scaled derivatives when the small sum is held fixed, by the integral kernels of §3. Even a fixed polynomial loss N^p in this particular merge would be harmless if compensated by the much smaller size of n, but the preceding checks suffice.

With at least three high inputs ordinary derivatives are bounded by C_s N^{2s+P}. This includes intermediate sums near zero, since the only divisions there are smooth difference quotients. The symbol h₄ is imaginary, odd and fully symmetric by construction. On its support the largest frequency is at least K₀/2 since at most two leaves were merged in differentiating E₃.


## 6. Quartic geometry

We split H₄ into a form removable by linear differentiation and a form with two transversal pairs. The former is supported where all four sizes are comparable to N. For clarity, a transversal pair here means

    |λᵢ ω′(kᵢ) − λⱼ ω′(kⱼ)| ≥ c_b √N.                                  (13)

At least two indices are large by momentum conservation. Normalize kᵢ by N. In the limiting geometry the velocities, divided by √N, are (3√b/2) λᵢ √|kᵢ/N|. Convergence is uniform even at normalized zero, by the growth bound on ω′. If no pairing into two unequal-velocity pairs exists in this limit, at least three velocities agree (group four objects by equal value and pair across groups). Three zero velocities are impossible by momentum. Hence three inputs have the same branch and equal nonzero magnitude. The fourth then has magnitude three times that value or the same magnitude. In the first case the phase is nonzero since 3^{3/2}>3. In the second case it is nonzero unless all four branches agree. The remaining configuration has two positive and two negative frequencies of equal magnitude and equal branch.

By compactness of the normalized maximum-one set and smooth partitions in its neighborhoods, this gives the following finite alternatives at large N.

* Two pairs satisfy (13), stable on small product boxes around their frequencies.
* All four frequencies are comparable and |Φ₄| ≥ c_b N^{3/2}.
* All four are comparable, have equal branch, and are close to the paired configuration just described.

Use slightly enlarged neighborhoods and choose K₀ large enough for these assertions. On each dyadic annulus one can normalize with the smooth Euclidean length in place of the maximum. In the two-high region with both other sizes small the first alternative always works directly, with one high and one small in each pair.

On the last region write k₁=x, k₂=y, k₃=−z, k₄=−(x+y−z) with x,y,z positive and close. The symmetrized h₄ vanishes for x=z and for y=z by oddness and permutation symmetry. This applies to the **whole symbol before any box cutoff**. By two applications of the fundamental theorem of calculus,

    h₄ = (x−z)(y−z) h̃,
    Φ₄ = −λ (x−z)(y−z) ∫₀¹∫₀¹ ω″(z+t(x−z)+u(y−z)) dt du.

The integral is comparable to N^{−1/2} since it lies entirely in the large positive convex region. These identities hold through the double collision and give a smooth quotient with polynomial derivative bounds. Let E₄ have symbol h₄/(iΦ₄) times the sum of the cutoffs for the second and last alternatives, using the extension just proved. Choose the partitions compatible with simultaneous reflection and permutation by averaging. The remaining form is denoted H_tr. Then

    |E₄| ≤ C_s X_s⁴,         d(E₂+E₃+E₄)/dt = H_tr + O(X_s⁵).             (14)

Indeed only the comparable region contributes to E₄. A polynomial cost in addition to N^{2s} is covered by the spare factors. For its nonlinear derivative use (6) in H^{s−1} on the differentiated leg with norm O(X_s²). Each of the four slots is still projected to size comparable to N, so even a loss of one power on that leg is allowed. This proves (14) without any division by a four-wave phase at a transversal resonance.

## 7. A separated-velocity product estimate

This section is the reason for keeping the real line. Let I be any time interval in a smooth small solution and R = sup_I ‖W‖_{Hˢ} ≤ 1, taken sufficiently small. Use smooth frequency windows in one branch each, with sizes N ≥ M ≥ 1, supported in intervals of width a sufficiently small fixed fraction of their size. The lowest windows can have size one. Suppose (13) holds throughout the two slightly enlarged intervals with a fixed sign of the difference, and on their convex hulls **separately**. This is arranged by the boxes in §6, subdividing the smaller frequencies at their own dyadic size. Denote the windowed functions multiplied by Nˢ and Mˢ by u_N and v_M. Complex windows are allowed. We claim

    sup_h ∫_I ∫ |u_N(a)|² |v_M(a+h)|² da dt
       ≤ C M^P ( R_N² R²/√N + ∫_I R² [r_N(t)² R + r_N(t) f_N(t)] dt ),  (15)

where the endpoint term R_N² is the sum of squared enlarged N-window norms at the two endpoints, r_N(t) bounds such norms at time t, and

    Σ_N r_N(t)² ≤ C R²,         Σ_N f_N(t)² ≤ C R⁴.

One can use whole enlarged dyadic annuli in these sequences. The same estimate holds with uniformly bounded smooth rescaled windows. Only finitely many windows per annulus are necessary, with constants depending on the velocity gap. The exponent P here can be taken to be 20.

Here is the proof. Write Ω₁=λω, Ω₂=μω for the respective dispersion functions. In each of the four slots use the frequencies k,k′ and l,l′ of the two functions and their conjugates, with k−k′+l−l′=0 (conjugate frequencies labeled before negation). On the box put

    V = (Ω₁(k)−Ω₁(k′))/(k−k′) − (Ω₂(l)−Ω₂(l′))/(l−l′).

The quotients are averages of group velocities, so |V| ≥ c_b √N. Cut off smoothly on a slightly larger product of intervals. The function 1/V has an inverse Fourier kernel of L¹ norm ≤ C/√N in all four variables, with the same bound for the first moment of each translation multiplied by its own frequency scale. Indeed after rescaling each interval all derivatives up to order eight are O(1/√N) by the symbol estimates on ω and smoothness at zero. Integrate by parts in the inverse transform. This argument is on the full box, before restricting to the momentum plane.

Following the frequency-localized interaction method of [Ifrim and Tataru](https://arxiv.org/abs/2205.12212), start with the functional

    ∫∫ 1_{a>b′} u_N(a) conjugate(u_N(a)) v_M(b′+h) conjugate(v_M(b′+h)) da db′.

Insert the multiplier 1/V by superposing independent translations of its four factors against the kernel just described. This defines a bounded functional of absolute value ≤ C r_N² R²/√N. Under linear evolution its derivative is exactly the product integral on the left of (15) at that time. Indeed the linear multiplier is −i(k−k′)V, and integration by parts on the half-plane puts a delta on the diagonal. This computation holds first for Schwartz factors by distributional differentiation and then by L² density for the band-limited functions. The sign can also be checked with constant velocities where the faster first packet increases the half-plane integral.

We detail the error from nonlinear differentiation. For N≥1 take δ_N a real smooth low pass of δ up to N/32 (choose the cutoff one on |k| ≤ N/64). For an N window P, (6) gives

    (∂ₜ + iΩ₁)u_N = −δ_N ∂ₐ u_N + g_N,       ‖g_N‖₂ ≤ f_N,
    ‖δ_N‖∞ + ‖∂ₐδ_N‖∞ ≤ C R.

For the low transport commutator use the first moment C/N of the projection kernel times ‖δₐ‖∞ and place the input on the enlarged annulus. At N=1 or a bounded window use a fixed enlargement. For the high part of the velocity use

    Nˢ ‖P((δ−δ_N)∂ₐW)‖₂ ≤ C Nˢ ‖δ−δ_N‖₂ ‖∂ₐW‖∞.

The right sides have square sum O(R⁴) since z belongs to H^{s+1} and the high part of A is controlled by Aₐ away from zero. For nonlinear terms F use (6). These arguments are uniform in the chosen windows. They also apply to the M window, for which the crude bound C M R² on the whole nonlinear term suffices.

Each g_N insertion costs C f_N r_N R²/√N and an M-window insertion costs C M r_N² R³/√N. In the two leading N transport terms use the same coefficient δ_N(a) before integrating by parts. The two translations of the coefficient may differ from this value by at most C R times the respective absolute translation. The kernel moment absorbs the factor N from differentiating the wave. The joint derivative integrates onto the coefficient or the half-plane boundary. The former costs C r_N² R³/√N. For the latter put both M factors in L∞ by Bernstein at cost M, giving C M r_N² R³/√N. No derivative acts on the external translation h. This proves (15), even with a smaller power of M. All estimates use the values at each time, so summing (15) never takes an ℓ² norm of separate time suprema over N.

## 8. Summing and closing the estimate

Use a smooth inhomogeneous dyadic decomposition. The symbol bounds of §§5–6 give on each transversal box of sizes N, N′ ≍ N, M, L with L ≤ M ≤ C N, after removing the top two weights Nˢ(N′)ˢ, an L¹ kernel bound C_s M^P. For two large frequencies parametrize by k and the two smaller frequencies, removing the other large frequency. Use the scaled derivative bounds in k and the ordinary bounds in the other two variables, paying at most M per rescaled derivative there. When M ≍ N, use polynomial derivative bounds in all directions. Six derivatives after scaling suffice in three dimensions. A cutoff on each slot equal to one on the smaller box can be included in the projected factors. Hence the form is bounded by a superposition of products with arbitrary separate spatial translations. The same reasoning gives all elementary fixed-time multilinear estimates above, where even absolute Fourier convolution suffices.

For two high and two smaller inputs pair each high with one smaller window. By Cauchy–Schwarz in space-time and (15), after summing N at fixed M,L, the integrated absolute contribution is bounded by

    C_s M^P M^{−s} L^{−s} (R⁴ + |I| R⁵).

Here one takes absolute values after the multiplier is represented by translated products in physical space. To see the summation, each squared product estimate has an endpoint sum bounded by C R⁴ and an integral sum bounded by C |I| R⁵ after removing its polynomial cost. Apply Cauchy–Schwarz also in N. If three or more are comparable to N, use either transversal pairing from §6. Each pair then contains at least one size comparable to N. The same estimate follows with polynomial costs absorbed by M ≍ N, even using the individual bounds R, R² for r_N,f_N. The number of comparable dyadic neighbors and angular (here interval) subdivisions is bounded independently of N. Summing over the remaining dyadic sizes gives

    |∫_I H_tr dt| ≤ C_s (R⁴ + |I| R⁵).                                    (16)

**Derivative bookkeeping.** Only a finite loss independent of s is used in this proof. To make the meaning of sufficiently large explicit, the following are generous bounds for the powers above. Use at most twelve symbol derivatives before the final kernel estimate (six for the kernel, two for paired division, and extra derivatives for differences and transport). For a frequency cutoff or a multiplier on sums of small arguments an ordinary derivative costs no positive power beyond its original nonnegative order. In §3 at degree ≤ 3 there are at most two forcing derivatives, and the flat inverse kernels and their ordinary derivatives are bounded. In (4)–(8) one can charge 64 powers in total per quadratic or cubic symbol outside its displayed large order. For detail, each leaf reconstruction at linear order costs at most two, each nonlinear substitution from (4),(5) costs at most four besides its children (one curvature, a trace and a projection), and at most two such substitutions occur. In the right sides, besides reconstruction, one can charge four powers for a trace, four for a time derivative in (7), four for the commutator difference or the dispersion defect, and eight for all remaining exterior derivatives and multipliers. With three leaves the total is below 64 even counting two traces in a product. In a one-large chain a scaled derivative there keeps the stated order by the symbol estimates, and on a small sum the derivative in that large coordinate is zero. For comparable configurations use ordinary derivatives before scaling. A weight m contributes C_s N^{2s} with no additional power for ordinary derivatives. The reciprocals in (9) use a lower bound for |Φ₃| or |Φ₃/l| of at least c √N, and at most twelve derivatives costing at most two powers each by the quotient rule, or the corresponding low sizes after factoring out the large order in the separated case. The two high transport insertions use a single further difference. Thus two 64-power budgets, 32 powers for cubic division, and 32 for differences, explicit derivatives and rescaling suffice for h₄. The comparable E₄ division needs at most another 32 powers (the factored curvature is ≍ N^{−1/2} with rescaled derivatives of that order). The costs in (15), Bernstein and dyadic summation fit within a total allowance of 400. We may therefore use s=1000 throughout, with ample slack. No derivative of order s is taken on a frequency cutoff in this bookkeeping.

Finally E₂ controls both modes above 2K₀. On the fixed remaining region, (2), (4),(5) give

    ‖P_{≤2K₀} W‖_{Hˢ} ≤ C_{s,b} (ε + X_s²).

Indeed v,y have their low projections controlled by (2), and the reconstruction differs from the linear variables there by at least quadratic terms. Combining (10), (14), (16) and smallness, for I starting at zero we get

    R² ≤ C₀ ε² + C₁ (R³ + R⁴ + |I| R⁵).

Choose a bootstrap constant larger than twice √C₀ and the initial norm ratio, then c sufficiently small and ε sufficiently small. Continuity improves the bound R ≤ constant times ε for |I| ≤ c ε⁻³ on the interval of smooth existence. The same estimates work backwards. This also keeps the surface a graph a positive distance from the bottom.


## 9. Continuation, higher regularity and low frequencies of the potential

Use [Alazard, Burq and Zuily, Theorem 1.1 and Remark 1.2](https://arxiv.org/pdf/0906.4406) for local existence and uniqueness and [de Poyferré and Nguyen, Theorem 1.3](https://arxiv.org/pdf/1508.00326) for continuation of the inhomogeneous-potential approximants. Here the horizontal dimension is one, the bed is flat, the initial gap exceeds 1/2 for small data, and every Sobolev index used for the local theorem is larger than 2+1/2. A change of time to √b t and potential to ψ/√b makes the tension coefficient one with gravity 1/b in these references. Their graph curvature sign in the evolution yields the term +bκ. In the blow-up criterion take, for instance, regularity offset 1/4. The sup norms of η in the Zygmund space of order 2+1/4 and of u in B⁰_{∞,1}, and the integrands involving η of order 5/2+1/4 and u of order 1 are bounded by §8 by Sobolev embedding (or by summing dyadic Bernstein estimates). The bottom distance stays ≥ 1/2. Thus the criterion prevents a finite maximal endpoint within the estimated interval at any higher finite smoothness of data with ψ in all Sobolev spaces. Apply first on a smooth local interval, using persistence in that criterion at higher orders. All differentiations can be made at arbitrarily high finite regularity.

For precision, one needs estimates **independent of the undifferentiated potential** to take smooth limits. These also follow from the full, unexpanded (6). Here are details. At a fixed base index s₀=12 the reconstruction into y,θ,v, the map W ↦ d, and the full bounded remainder W ↦ (D+iλω)Wλ are translation-equivariant analytic maps between the spaces in §§3–4. For the reconstruction into y use H^{s₀+5/2} by (4). The extension to independent inputs in §3 and the centered primitive on products give these maps on an open ball, even if only their values on compatible curves are used. For the bounded remainder use the formulas of §4 after the exact linear cancellations, extending those formulas off the constraint set. No smallness condition at an increasing sequence of Sobolev orders is needed.

For any such map into Hʳ, applying n spatial derivatives to its value is equivalent to differentiating along the translation orbit of the input n times. The only term involving the nth input derivative is the first differential on ∂ₐⁿ W. All others are finite products of lower derivative norms with bounded multilinear differentials on a smaller base ball. This follows by the chain rule for smooth W, with bounds on differentials from the analytic series. Consequently at integer j>s, given bounds through H^{j−1} of W, the Hʲ norms of d and the bounded remainder are ≤ Cⱼ(1+‖W‖_{Hʲ}). The Hʲ energy of (6) grows at most linearly in 1+‖W‖²_{Hʲ}. The dispersion is skew, the leading real transport integrates by parts against d, and all differentiated transport products have the form

    (∂ₐ^{r−1} d)(∂ₐ^{j−r+1} W),      1 ≤ r ≤ j.

For r=1 use ‖d‖∞, and for the others put the factor with fewer derivatives in L∞ using the preceding norm and the other in L². Lower orders obey the same bounds. Gronwall and induction give finite higher bounds on the entire finite interval, uniform for families with bounded initial higher norms of η,u. Initial W bounds follow by the same translation argument for the forward maps and ordinary changes of coordinate. Reconstruction gives the corresponding higher bounds in physical coordinates.

For arbitrary u₀ as in the theorem multiply its Fourier transform by a smooth even high pass zero on |k|≤1/n and one above 2/n, between zero and one. Keep η₀ unchanged. These data converge in every unweighted Sobolev norm, have the required small unweighted size, and have primitives in all Sobolev spaces. Spatial weights need not be uniform for this approximation. The preceding proof uses only the unweighted size. Choose a common initial origin for the arc coordinates. For these smooth solutions (1) and the uniform higher bounds give local compactness in every fixed lower order, by the time derivative bounds and compact Sobolev embedding on bounded intervals. The uniformly bi-Lipschitz maps have bounded time derivatives from their prescribed normal and tangential velocities. The interior velocities have the same spatial compactness up to both boundaries in flattened coordinates by the strip equation of §3, applied first at the base index and then differentiated by translation. The flat inverse is analytic into the indicated Y spaces, the strip equation supplies vertical derivatives, and one time derivative follows by differentiating the analytic map in the geometry and v. Thus a diagonal subsequence converges locally, including velocity traces, on the common closed time interval. Passing to integral evolution equations avoids any need to pass a centered primitive from infinity. In particular in Eulerian coordinates use

    ηₜ = V_z − ηₓ V_x,
    uₜ = ∂ₓ(−η + bκ − (V_x²+V_z²)/2 + V_z ηₜ),

where V_x,V_z denote the two components of the fluid velocity at the surface. The limiting interior velocity is irrotational and divergence free with zero normal component on the bottom. The finite kinetic energy and global Sobolev bounds pass by lower semicontinuity. Its potential is recovered by integration on the simply connected strip, with time gauge chosen by the second displayed equation. The harmonic extension is unique in finite energy for the given tangential trace, since a difference with zero top trace after a constant shift is in L² by vertical Poincaré and has zero Dirichlet integral by the weak equation.

The limiting equations and uniform higher bounds give time continuity at each finite Sobolev order for η,u by integration and interpolation. The potential increment is continuous in every Sobolev space by the expression inside the last derivative, so uniqueness is precisely in the gradient-data class of Remark 1.2. This removes the low-frequency restriction and proves the theorem.

### Scope of the estimate

The linear speed separation is used on short **frequency** windows, with bounds on arbitrary time intervals under the bootstrap. No assumption is made that the solution scatters or that spatial moments stay small. The integrated error in (16) still contains |I| R⁵, which is the obstruction in this proof to continuing the bootstrap to the exponential times asked for in PC-8272.


## Appendix. What the independent diagnostics measure

The program [check.py](check.py) is optional. It checks signs, scalings and cases in a different representation. It cannot verify the estimates for an unbounded continuum of frequencies.

**Trace test.** Vary the top by t y at the flat strip while keeping a holomorphic test field fixed. At first order arc length equals the horizontal coordinate. If F at the top is f−iKf then the variation of exp(imθ) F is i(y ∂ₐ + m yₐ)(f−iKf). Thus the variation of g minus K times the variation of f has symbol

    −i(k+ml)(1−tanh k tanh(k+l))

on a geometry mode l and trace mode k. The test differentiates actual values of cos(k(Z+i))/cosh k on a perturbed boundary, with angle given by arctangent. Each cosine contributes a factor 1/2 on either frequency. This calculation also exhibits the cancellation for a large trace with small geometry.

**Gauge test.** In graph coordinates write η,u as in §1. Through second order one has

    ηₜ = Ku − ∂ₓ(ηu) − K∂ₓ(ηKu),
    uₜ = −(1−b∂ₓ²)ηₓ + ∂ₓ((Ku)²−u²)/2.

For the first identity the flat harmonic extension has vertical derivative Ku. The first boundary correction has Dirichlet value −ηKu, and evaluating the normal velocity at the displaced top adds −ηuₓ−ηₓu. The second follows from Bernoulli for the moving trace and the absence of a quadratic curvature term. This is the one-horizontal-variable version of the expansion also used in [Titov's PC-2434 note, §2](https://github.com/DTitovAI/physics-commons-research/blob/031caf24fd756bf5ee336f0b3474efbaeb797ba9/pc-2434-quartic-profile/proof.md). That note concerns a second iterate with two horizontal variables.

At high output k+l the quadratic difference of wλ from Λ(u+λση) is −L((Ku)ηₓₓ). Indeed the horizontal displacement of the arc chart is quadratic, and d = vₐ−Uκ. Differentiating this correction and the one in (5) along the flat linear flow gives an independent test of the bounded quadratic remainder after adding back the low transport. The program uses both directions, both branches, low elevation and low velocity separately, and several positive b including 1/3 and a value near the finite-depth curvature collision discussed in [PCR-2404](https://openrsi.foundation/openrsi-physics/commons/r/PCR-2404/). Tests on Fourier modes concern coefficients only. The solutions in the theorem are on the line.

**Resonance and interaction tests.** Bisection on the original dispersion finds equal-input three-wave resonances. Since the displayed b(x) in §5 is positive for every x>0, a high cutoff independent of b cannot work. The quartet enumeration compares equality classes of the limiting velocities using signed integer magnitudes. A separate bisection finds an unpaired high resonance with branches (+,+,−,+) at frequencies proportional to (1,1,−r,−(2−r)). The interaction sign test integrates exp(i d x) on the positive half-line with Abel damping. At d ≠ 0 the resulting factor tends to i/d, canceling −i d from differentiation. No numerical step supplies a premise of the proof.
