# The kinetic spectral measure of the thermal Fröhlich polaron

Partial result for [PC-90810](https://openrsi.foundation/openrsi-physics/commons/p/PC-090810/). This uses Yue Ma's [PCR-13243, §§1–3](https://github.com/yuema137/physics-commons-tasks/blob/e31ba6e1eee20d9f204146ae709043695eeebf0e/results/pc-090810-polaron-spectrum/polaron-spectrum.md) for the equilibrium measure and positive imaginary-time expansion. The kinetic limit, the real-time error estimates and the all-shell calculation below are the additions. All limits in volume and ultraviolet radius in this proof are in that order. No real-time estimates from PCR-13243 are assumed.

## 1. Result and normalization

Use exactly the Hamiltonian, units, velocity and canonical weights in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/6360). Write ν for the limiting folded probability measure of PCR-13243 at α, β > 0 and σ(η) for its integral against η/(η²+ω²). Define

    e(P) = |P|²/2,     M(dP) = (β/(2π))^(3/2) exp(−β e(P)) d³P,
    c = 2√2 π/(2π)³,   b = 1/(exp(β)−1),   w₊ = 1+b,   w₋ = b,
    v_s(k) = √(c w_s)/|k|,     s = +1 or −1.
    J(P,dQ) = 2π ∑_s v_s(P−Q)² δ(e(Q)−e(P)+s) d³Q,
    (A f)(P) = ∫ J(P,dQ) [f(P)−f(Q)].

The delta means surface integration with radial factor |Q| and solid angle dΩ, zero for target energy ≤ 0. The signs + and − give emission and absorption. Thus J is the Golden Rule kernel with the factor α scaled out. The bare zero-temperature second-order energy shift divided by α is −4πc ∫₀^∞ dk/(1+k²/2) = −1. Detailed balance follows from w₊/w₋ = exp(β). The rates are bounded as shown below, so A is bounded, self-adjoint and nonnegative on L²(M). Dot products and quadratic forms for vector functions sum over the three components. Write p(P)=P.

**Theorem.** For every fixed β > 0 and every λ > 0,

    lim_{α↓0} α σ(αλ) = Bβ(λ) = (β/3) ⟨p, (λ+A)⁻¹ p⟩_M.             (1)

Equivalently, the law of ω/α under ν converges weakly to a mixture of folded Cauchy laws. The mixing measure is the spectral measure of A at p times β/3. A rate r > 0 gives density 2r/[π(r²+u²)] on u ≥ 0. There is no limiting mass at zero. In particular even a possible Drude atom in ν has mass o(1) as α ↓ 0 at fixed β.

With Bβ(0) defined by the right limit, for every fixed l ≥ 0,

    exp(−β) Bβ(l b) → 1/(l+2),                                    (2)
    exp(−β) Bβ(0) = 1/2 + 55/(72β) + O(β⁻²).                       (3)

Consequently the law of ω/(α b) tends to a folded Cauchy of rate 2 when first α ↓ 0 and then β → ∞. The 1/2 in (3) belongs to the full kinetic process. It agrees with the low-temperature prediction discussed in the proposal. We claim no priority for the physical prediction.

**Order of limits.** The left side of (1) has η = αλ. Maxwell averaging is part of the theorem. The intermediate estimates at fixed initial momentum exclude integer initial energies, a Maxwell-null set. It is a statement on the original Gibbs Kubo measure at shrinking frequencies. In (3) λ ↓ 0 follows α ↓ 0. The Task, its Milestone and Beyond (b) take η ↓ 0 at fixed α first. Section 9 specifies the missing small-frequency control. No interchange with the fixed-coupling DC limit is used.

## 2. Equilibrium reduction with an error uniform in real time

Here and in the resolvent construction start with both cutoffs finite. Let d=2π/L, and let ρ and ρ₀ be the interacting and free normalized Gibbs states. For d ≤ 1 and 0 < α ≤ 1,

    1 ≤ Z/Z₀ ≤ 1+Cβ α,       ‖ρ−ρ₀‖₁ ≤ Cβ √α,
    Tr ρ |p|² 1_{|p|>R} ≤ Tr ρ₀ |p|² 1_{|p|>R} + Cβ α.             (4)

Indeed PCR-13243 §§1–2 apply to precisely the symmetric set 0<|k|≤Λ, full thermal trace and |k|⁻¹ vertex here. After cancelling the free oscillator trace and multiplying the electron trace by d³, their empty diagram is d³∑_P exp(−βe(P)), bounded below uniformly. Every nonempty order n has factor αⁿ and bound Cβ^(n+1)/√(n!) at α=1, also with the kinetic exponential weakened from 1/2 to 1/4.

A positive bounded diagonal insertion may be averaged around the time circle by trace cyclicity. For the last bound in (4) its truncated insertion is at most β⁻¹∫|P(u)|² du on each path, absorbed by that weakening. Monotone convergence removes the truncation. This proves the two trace estimates including the free contribution. For the middle one use the free number and momentum basis. Convexity of the exponential on each basis vector and the zero diagonal of the interaction give

    Tr √ρ √ρ₀ ≥ √(Z₀/Z),      ‖ρ−ρ₀‖₁ ≤ 2 ‖√ρ−√ρ₀‖_HS.

This argument uses the interacting state at the outset. No smallness estimate on the real-time evolution is involved in (4).

Use a continuous radial cutoff to replace p by F=p χ_R with 0≤χ_R≤1, equal to 1 up to R and 0 above 2R. The total canonical mass of any self-adjoint observable G is bounded by β Tr ρ G² per component by the logarithmic mean inequality. The multiplier for ησ is η²/(η²+ω²) ≤ 1. Thus Cauchy–Schwarz and (4) make the error vanish as α ↓ 0 and then R → ∞, uniformly in η and the cutoffs. The free discrete Gaussian tails vanish uniformly for d ≤ 1 by comparison on lattice cells.

For bounded F the canonical weight relative to the symmetrized ordinary thermal weight times β is tanh(βω/2)/(βω/2), including value 1 at 0. Its difference from 1 times the above multiplier tends uniformly to zero as η ↓ 0, by splitting at any small fixed frequency. In the ordinary correlation (4) permits replacing the initial state by ρ₀ with error O_{β,R}(√α) in ησ, since the evolved observable has unchanged norm. The Hamiltonian in the evolution stays fully interacting.

It therefore suffices for (1), with η=αλ, to compute the free-state expectation of

    ∫₀^∞ exp(−λ t) F(P₀) · F(P(t/α)) dt                              (5)

times β/3, first for fixed R. Here P₀ is sampled from the free electron Gibbs weights and the initial phonons are thermal. Conditional on P₀, the second factor denotes a momentum measurement after evolution. The real part of the ordinary correlation gives exactly this expression because the initial velocity is diagonal. Section 7 removes R.

## 3. A one-sided resolvent in a doubled phonon space

Purify each thermal oscillator into a pair in the vector

    (1−q²)^(1/2) ∑_{m≥0} q^m |m,m⟩,       q=exp(−β/2).

Subtract the auxiliary phonon number from the physical Hamiltonian. This leaves electron measurements unchanged, since the two evolutions commute. For a physical mode a and copy a' use annihilators (a−q a'†)/√(1−q²) and (a'−q a†)/√(1−q²). They annihilate the displayed vector, obey the canonical commutation relations, and their number difference is unchanged. They give the usual Fock basis for finitely many modes, for example by the unitary two-mode squeezing transformation, or by irreducibility of the invertible finite canonical transformation.

Relabel the second species by opposite momentum. For example, the original creation operator is √(1+b) times a first-species creation plus √b times a second-species annihilation before relabelling. Consequently each creation of either species at k lowers electron momentum by k, with amplitudes √α d^(3/2) v_s(k) in counting measure.

Starting at P₀ and subtracting e(P₀), the generator on this invariant sector is

    H' = D + √α (a†(v)+a(v)),
    P_j = P₀ − ∑_{i≤j} k_i,    h_j = e(P₀) − ∑_{i≤j} s_i,
    D_j = e(P_j)−h_j.                                                 (6)

Here D acts by D_n in sector n, and each mode variable has measure d³ times counting measure including the species sum. P_n is the measured electron momentum. These statements follow by applying the terms to the occupation basis, including multiplicity factors. Self-adjointness follows from the original physical Hamiltonian minus the commuting copy number before restriction. The sector is a total-momentum eigenspace (physical minus copy momentum). Finite transformed number vectors lie in the domain by geometric decay of the oscillator tails. No infinite-volume Hamiltonian construction is needed.

For z=x+iy, y>0, define Ψ=(z−H'/α)⁻¹ Ω at the transformed vacuum. For any bounded nonnegative momentum test G, Fourier Plancherel gives

    ∫₀^∞ exp(−2yt) ⟨G(P(t/α))⟩_{P₀} dt
        = ∫_ℝ ⟨Ψ,G(P_n)Ψ⟩ dx/(2π).                                 (7)

Apply it to exp(−yt) √G exp(−itH'/α) Ω on t≥0. In particular the total on either side for G=1 is 1/(2y). This representation lets us work pointwise at fixed x and almost every P₀, then recover the full integral without a uniform large-x estimate.

## 4. Scalar estimates for the singular vertex

Except for the finite approximations specified below, integration in estimates uses d³k in the continuum and sums over species. Put

    S(B) = ∑_s ∫ v_s(k)² / [B−s+i0−e(P−k)] d³k,   e(P)=B≥0,
    Γ(B) = −Im S(B),        J(P,ℝ³) = 2Γ(e(P)).

Set S(B)=Γ(B)=0 for B<0, used only off shell. The following evaluation also fixes the sign. For Im Z>0, r=|P|, κ=√(−2Z) with Re κ>0,

    ∫ c d³k / [|k|² (Z−e(P−k))] = −(√2/r) arctan(r/κ).               (8)

The value at zero is by continuity. For real κ>0 combine the two positive denominators |k|² and |P−k|²+κ² with ∫₀¹ [u a+(1−u)b]⁻² du=1/(ab), translate k, and use ∫(k²+m²)⁻² d³k=π²/m. The remaining integral ∫₀¹ [(1−u)(κ²+ur²)]^(−1/2) du equals 2 arctan(r/κ)/r. Analytic continuation gives (8) with the branch continued from positive κ.

At Z=B−s+i0, the two squared radii differ by 2 in absolute value. Formula (8) is bounded there uniformly in B. More generally for |Re Z−e(P)|≥1/2 it is uniformly bounded for every Im Z>0 and has continuous boundary values in this region. Indeed for bounded small r use the power series when r/|κ| is small. Otherwise use the logarithms of κ±ir, whose arguments are bounded in the right half-plane. Their moduli have product |κ²+r²|≥1, and when |κ|≤2r both are at most 3r. This gives O((1+log(2+r))/r) at large r. For |κ|>2r the power series suffices. Taking the imaginary part by radial integration gives the rate above, finite even at the threshold of a channel.

For the rest of the resolvent argument fix P₀ with e(P₀) outside the integers, x real and y ≥ 1. All h_j belong to e(P₀)+ℤ, hence stay at least δ>0 from zero. Constants may depend on δ, β, x, y and e(P₀), uniformly for nearby initial momenta. The integer exception is Maxwell null. Set

    Lα = 1+|log α|,      a_j = x−Re S(h_j),
    Y_j = y+Γ(h_j)+t_j,     t_j≥0,
    R_j = [α(a_j+iY_j)−D_j]⁻¹.                                      (9)

The t_j are deterministic, chosen in §5. Always take α so small that α|a_j|≤1/8. Call a step good if |D_j|≤1/4. Step 0 is good. Uniformly in the parent momentum and target h_j, for a given species,

    ∫ v_s(k)² |R_j| d³k ≤ C Lα².                                    (10)

In fact the density at energy u>0 of d³k/|k|² under k ↦ e(P−k) is

    H(r,u) = (2π/r) log((r+√(2u))/|r−√(2u)|),    r=|P|.               (11)

This follows by polar integration about P. At r=0 take the limit. It is bounded by C/√|u−e(P)| by scaling the ratio of the two radii (the equal-radius singularity is logarithmic). For u≥δ/2 it is also bounded by Cδ [1+log⁺(1/|u−e(P)|)] by (11), separating comparable and noncomparable radii.

Thus on any interval of length l≤1 in this latter region its integral is ≤ Cδ l(1+|log l|). On any interval of length l>0 the first bound gives C√l. Split about h_j into the central interval of radius 2α(1+sup |a_j|) and dyadic annuli outside. Up to radius min(δ/2,1) use the logarithmic integral bound for positive h_j and zero mass for negative h_j, then the square-root bound. This proves (10). If parent and child are good, their energies differ by at least 1/2, so the density there is uniformly bounded.

A useful iteration of (10) uses W_j=1+Lα² 1_{step j bad}. With integration over the next mode, including its species,

    ∫ α v² |R_j|² W_j ≤ C W_{j−1} Ymin_j^(−1/2),                      (12)
    ∫_{bad j} α v² |R_j|² W_j ≤ C √α Lα⁴ Ymin_j^(−1/2),

where Ymin_j=y+t_j. Indeed on bad children |R_j|≤min(8,1/(α Ymin_j)), giving the second bound by (10). On good children of a bad parent use |R_j|≤1/(α Ymin_j) once and (10). When both are good integrate the Lorentzian against the bounded density to get C/Ymin_j. These bounds allow arbitrary restrictions of each mode to the UV ball. A fixed final defect |D_j|>ε can likewise be suppressed for any ε>0 by replacing 8 by a constant depending on ε and taking α small. The constants in (12) do not grow with the number of steps.

## 5. Ordered amplitudes and their residual

The reason for adding t_j is to control the entire Fock tail before taking the weak-coupling limit. Fix an integer N≥1 and set

    t_j = 0 for j≤N,      t_j = (j+1)^8 for j>N,
    f₀ = 1/(z−S(h₀)),     f_m = f₀ ∏_{j=1}^m √α v_{s_j}(k_j) R_j,
    Φ_m = √(m!) Sym f_m,                                               (13)

where Sym is the orthogonal permutation average on all mode variables. First use the lattice with the UV cutoff and truncate Φ after sector M>N. For any function f on ordered n-tuples, creation on √(n!) Sym f appends v and then takes √((n+1)!) Sym. Annihilation on √((n+1)!) Sym f gives √(n!) Sym of the **sum** of all n+1 insertions integrated against v. These identities follow by counting permutations. In particular there is no extra factor n+1 on the last insertion.

The creation terms cancel recursively against (9). In sector n<M, the residual (z−H'/α)Φ−Ω equals √(n!) Sym of

    [S(h_n) − i t_n − U_n] f_n  −  ∑_{j=1}^n C_{n,j},                  (14)
    U_n = ∑_s ∫ v_s(k)² R_{n+1} d³k,
    C_{n,j} = α^(−1/2) ∑_s ∫ v_s(k) f_{n+1}(..., (k,s) at j, ...) d³k.

To check the sign for n≥1, multiplying f_n by z−D_n/α gives v(k_n) f_{n−1}/√α + [S(h_n)−i t_n] f_n. At n=0 the first summand is replaced by 1. Here U_n is the last insertion with parent P_n. For the lattice all integrals are lattice sums. In sector M only [S(h_M)−i t_M] f_M remains inside the symmetrization. Sector M+1 contains −a†(v)Φ_M/√α. The norm of the error of the approximate solution is bounded by the norm of the residual divided by y. We now bound (14), including the terms in which an earlier phonon is removed.

### 5.1. Tail and last insertion

At fixed α, Λ, M, the squared norms, residuals and bounded continuous momentum tests of these finite expressions converge to their integrals as L→∞, also along P₀ on the lattice tending to the fixed initial momentum. Each denominator is bounded away from zero. Expanding products gives at most |k|⁻² per independent mode (the two copies of an integrated mode in a square can be taken as separate variables), and the lattice sum with cell weights over 0<|k|<ε is O(ε) by counting lattice shells. After excision, boundaries of the cutoff balls are null. These Riemann arguments also apply to the separate integration variables in squared annihilations. The estimates from here on concern those integrals.

By iterating (12) backwards,

    ∫ |f_n|² W_n ≤ |f₀|² Cⁿ ∏_{i≤n} (y+t_i)^(−1/2) =: T_n.             (15)

The same integral restricted to any prescribed bad step i≤n has the additional factor C√α Lα⁴, increasing the base constant if needed. In particular for fixed N, ∑_n (n+1)^k √(n! T_n) converges for every fixed k, uniformly for small α. This covers symmetrization even with its crude √(n!) bound.

For fixed α and Λ the last two boundary errors tend to zero as M→∞ after L→∞. The creation error is bounded by √((M+1)/α) ‖v 1_{|k|≤Λ}‖₂ √(M! T_M), with the norm including both species. Thus M can be removed **before** Λ. At fixed α, (10) bounds U_n by C Lα² uniformly in Λ. Absolute convergence and (15) allow removal of Λ for the direct term. The same justification for the other terms follows in §5.2.

With the cutoff gone, U_n is given by (8) summed with w_s at Z=h_n−s+α(a_{n+1}+iY_{n+1}) and P=P_n. For a good parent its real energy separation is at least 5/8. Thus U_n is bounded uniformly there, and for fixed n tends to S(h_n) as α→0 and D_n→0. On bad parents (10) and the bad-step version of (15) give a vanishing squared norm even after multiplication by Lα⁴. Concentration at D_n=0 by (12) therefore gives

    ∑_{n≥0} √(n!) ‖(S(h_n)−U_n) f_n‖₂ → 0                            (16)

for each fixed N. At n=0 use D₀=0 directly. Domination for the sum follows from (15), the uniform good-parent bound and boundedness of √α times any fixed logarithmic power. The damping term −i t_n is estimated separately in §6.

### 5.2. All earlier insertions

Fix j≤n, write k for the inserted variable at j, q for the next one at j+1, and P=P_{j−1}. Work first with these two species fixed. Consider

    I(P,q) = ∫ v_s(k)² |R_j R_{j+1}| d³k.

Both denominators here depend on k. Their momenta are P−k and P−k−q. Always I≤C Lα²/α by (10). For a good parent we have the stronger bound

    I(P,q) ≤ C (1+n)^2 Lα²                                              (17)

uniformly in q. On the region where one of the two children is bad bound that denominator by 8 and use (10) on the other, with center P or P−q. Otherwise all three energies are good and at most e(P₀)+n+2. Consecutive ones differ by at least 1/2. Hence both |k| and |q| are at least c₀/(1+n)^(1/2) for a constant c₀>0. In coordinates about the q axis, the volume d³k after azimuthal integration is bounded by

    (2π/|q|) du dw,   u=e(P−k),   w=e(P−k−q).

Indeed w−u is affine with slope −|q| in the axial coordinate of P−k, and u varies with squared transverse radius. The |k|⁻² factor has already been bounded. Integrating the two absolute denominators separately on their good energy intervals costs at most C Lα each. This proves (17), including q=0 where the all-good region is empty.

For clarity take m=n+1, and separate off f_{j−1}. The remaining integrand of an earlier insertion has the factors

    √α v(q) ∫ v_s(k)² R_j R_{j+1} F_tail d³k,
    F_tail = ∏_{i=j+2}^m √α v(k_i) R_i.

Cauchy–Schwarz in k bounds its square by α v(q)² I(P,q) times the integral with weight v_s(k)² |R_j R_{j+1}| and integrand |F_tail|². Integrating the tail variables now costs at most

    C^(m−j−1) (1+Lα²) ∏_{i=j+2}^m (y+t_i)^(−1/2)

by (12), independently of k and q. In the remaining double integral after bounding I, integrate q first against v(q)² |R_{j+1}|, then k against v_s(k)² |R_j|. This costs C Lα⁴ by (10). For the prefix use (15), with its extra bad-step factor when the parent is bad. For j=1 that case is empty. Summing the finite species choices by Cauchy–Schwarz, the result is

    ‖C_{n,j}‖₂² ≤ C^(n+1) (1+n)^2 Lα^12 (α+√α)
                     × ∏_{i≤n+1, i≠j,j+1} (y+t_i)^(−1/2).               (18)

Here α pays for (17), and the bad prefix pays for the 1/α loss in the crude estimate. The same bounds hold with absolute values inside every integral and without UV restriction. For each fixed n this gives an integrable square majorant for removing Λ in (14). Removing the two factors from the full product costs at most a polynomial in n for fixed y. By the choice of t_i,

    ∑_{n≥1} √(n!) ∑_{j≤n} ‖C_{n,j}‖₂ → 0     at fixed N.                (19)

In particular the estimates do not require the bare vertex to be square integrable at infinity. Taking Λ→∞ on the uncorrected final creation error at fixed M would have failed.

## 6. The limit of the approximate vector

Write P_i⋆ for on-shell momenta of energies h_i, with P₀⋆=P₀. At fixed n, each ordered squared amplitude |f_n|² converges as a measure in its momentum variables to

    |f₀|² ∏_{i=1}^n {J_{s_i}(P_{i−1}⋆,dP_i⋆) / [2(y+Γ(h_i)+t_i)]},        (20)

where the product includes the denominator for each step, J_s denotes one channel, k_i=P_{i−1}⋆−P_i⋆, and the species are summed. A negative target gives zero. To see this, discard paths with any |D_i|>ε by (12) and (15), taking ε<min(δ/2,1/4). For each species word change variables from k_i to the successive P_i (Jacobian one), then to u_i=e(P_i) and angles. The vertex factors are continuous and bounded on these sets since consecutive energies are separated. Radial factors are √(2u_i). Each α|R_i|² du_i converges to π δ_{h_i}/Y_i by the Cauchy integral. This proves (20) for bounded continuous tests. Negative targets cannot occur inside the retained sets.

Distinct permutations of a fixed tuple give mutually singular limiting measures. In the original order suppose the other order first differs at i and uses the original mode j>i. Conditional on all earlier directions through j−1, the other order would require

    e(P_{i−1}⋆ − P_{j−1}⋆ + P_j⋆) = h_{i−1} − s_j.

The displacement P_{i−1}⋆ − P_{j−1}⋆ is nonzero almost surely because directions at positive radii have densities, including when the two energies coincide. The equality then cuts a surface-null set on the sphere of P_j⋆. All radii are nonzero by the initial energy exclusion. Thus the other order's shell constraints have measure zero under (20). This also covers repeated signs. Mixed inner products vanish, including with bounded momentum weights. Indeed disjoint compact sets carrying all but arbitrarily small mass of the two limiting measures can be enclosed in disjoint open sets. Weak convergence and Cauchy–Schwarz on one open set and its complement give the assertion.

As a result √(n!) Sym in (13) has exactly the diagonal limit (20) in norm squared and for any bounded continuous test of P_n. This follows by expanding its square into n! equal diagonal contributions divided by n! and the vanishing cross terms. Write Γmax = sup_{B≥0} Γ(B)<∞. For y>max(1,Γmax), (20) has mass bounded by

    |f₀|² (Γmax/y)^n.

For fixed N first take α ↓ 0 using (15) to dominate all sector sums, including factors t_n. It follows that the squared norm of the damping residual in the limit is at most

    |f₀|² ∑_{n>N} (n+1)^16 (Γmax/y)^n,

which tends to zero as N→∞. This order avoids using the crude factorial symmetrization bound for the final removal of damping. The tested mass in sectors n>N is likewise negligible, and in sectors n≤N the extra damping is absent.

Combining (14)–(19) and the resolvent bound gives, pointwise for x and generic P₀, for bounded continuous G,

    lim_{α↓0} lim_{Λ→∞} lim_{L→∞} ⟨Ψ,G(P_n)Ψ⟩
      = |z−S(h₀)|⁻² ∑_{n≥0} ∫ G(P_n⋆) ∏_{i=1}^n
                              {J(P_{i−1}⋆,dP_i⋆) / [2(y+Γ(h_i))]}.        (21)

In (21) and for the auxiliary free-state calculation one may take successive upper and lower limits throughout. No existence of the innermost exact limits for this auxiliary state is required. More explicitly, for fixed M,N apply

    |⟨Ψ,GΨ⟩−⟨Φ,GΦ⟩| ≤ ‖G‖ E (2/y+E),   E=‖(z−H'/α)Φ−Ω‖/y.

Take the volume bounds along any P₀(L) approaching P₀, then M→∞ at fixed Λ on the bounding expressions, then Λ→∞, then α ↓ 0 at fixed N, and finally N→∞. The residual bounds give zero final error, and the tested approximants have the displayed limit. This explains the limit notation also when (21) is applied to lattice samples.

## 7. From the resolvent to Kubo

Take y>max(1,Γmax) first and λ=2y. In (21) the only x-dependence remaining is the initial factor. Integration of |z−S(h₀)|⁻² against dx/(2π) gives 1/(λ+2Γ(h₀)). Thus the integrated right side of (21) is

    ∑_{n≥0} ∫ G(P_n⋆) [∏_{i=1}^n J(P_{i−1}⋆,dP_i⋆)]
                         / [∏_{i=0}^n (λ+2Γ(h_i))]
      = ((λ+A)⁻¹ G)(P₀).                                               (22)

This is the convergent jump expansion, including every gain term. Indeed iterate the equation (λ+2Γ)u=G+Ju, whose iteration contracts bounded functions by at most 2Γmax/(λ+2Γmax). For G=1 the result is 1/λ, exactly the total in (7).

Here is the integration justification. For 0≤G≤1 multiply (7) by any bounded continuous nonnegative weight of P₀ and average with free discrete Maxwell weights. Represent this as a continuum integral by using the lattice value on each half-open cell of side d with density equal to its probability divided by d³. These densities converge pointwise to the Maxwell density and have uniformly integrable Gaussian bounds. Apply Fatou successively in the prescribed limits to the nonnegative integrands in P₀,x, using (21) for the final lower bound. Sequences realizing lower limits can be used at each step, or one may use the explicit bounding functions of §6 after the volume limit.

In detail, at fixed α,Λ and N, the lower bound after volume convergence is the positive part of the continuum tested approximant minus its error for every M. It is measurable, so take M→∞ there. After Λ→∞ use the analogous measurable bound at fixed N, then after α ↓ 0 send N→∞. This works along arbitrary sequences of the outer parameters and avoids measurability issues for uncountable pointwise inferior limits. Outside the measurable region where the small-α bounds apply one can always use zero as a lower bound. For each fixed x and nonexceptional initial momentum the bounds eventually apply, irrespective of N. Apply the same argument to 1−G. Equality of the totals proves convergence without an x-tail hypothesis. Linear combinations cover (5).

Now remove the velocity cutoff in L²(M) by boundedness of (λ+A)⁻¹, using §2 on the Kubo side. PCR-13243 §3 gives the actual inner limits for σ at each α and probe, so (1) holds for all sufficiently large λ.

To extend it take any subsequential weak limit of the rescaled probabilities on the compactification [0,∞]. The test λ/(λ²+u²), zero at infinity, has integral Bβ(λ) for large λ. By spectral calculus the proposed mixture has the same integrals, since integration against a folded Cauchy of rate r gives 1/(λ+r), also at r=0 with the point mass convention. Both transforms are analytic for Re λ>0 by partial fractions and local boundedness. Uniqueness follows by pushing forward under u↦u² and using Stieltjes uniqueness on the finite half-line. Equivalently the functions 1/(s+u²) for s>0 generate a dense subalgebra after closure and adjoining constants, by partial fractions, difference quotients and Stone–Weierstrass. The mixture has mass β⟨p,p⟩/3=1, leaving none at infinity. This proves weak convergence and (1) for every λ>0. Section 8 excludes weight at r=0.

## 8. The full kinetic process at low temperature

Put Hβ(l)=b Bβ(lb). Work in the invariant angular sector F(P)=P̂ f(E), where E=e(P) and P̂=P/|P|. The source is f(E)=√(2E), with radial Maxwell probability mβ(dE)=(2/√π) β^(3/2) √E exp(−βE) dE. In A/b the upward rate, downward rate from the next level, and mean cosine on this edge are

    a(E) = 2 asinh(√E)/√E,
    d(E+1) = exp(β) a(E) √(E/(E+1)),
    ρ(E) = coth u − 1/u,        u=2 asinh(√E).                          (23)

Use continuous endpoints, with d=0 below threshold. Indeed the angular integral (11) gives the rate including 2πc and ratio (√(E+1)+√E)/(√(E+1)−√E). Integrating the cosine with weight 1/(r²+r'²−2rr' cos θ) gives (r²+r'²)/(2rr')−1/u with r'=√(2E+2). The first term equals coth u. This is the same conditional cosine in both directions. The angular sector is invariant by rotation symmetry and axial averaging.

Detailed balance pairs the two directions. The quadratic form of A/b is

    ∫ mβ(dE) a(E) [g(E)² + g(E+1)² − 2ρ(E) g(E)g(E+1)].                (24)

Use real functions. Since 0≤ρ<1, it dominates multiplication by a(E)(1−ρ(E))≥c₁/(1+√E) with c₁>0. For the last estimate use continuity and positivity at finite E and u(1−ρ)=1−2u/(exp(2u)−1)→1. Thus for T=l+A/b,

    Q_l(f) = sup_g [2⟨f,g⟩−⟨g,Tg⟩] ≤ C ∫ f(E)²(1+√E) mβ(dE).

For l>0 it is the inverse quadratic form, and for l=0 it is its monotone limit by taking the supremum. In particular Hβ(l)=(β/3) Q_l(f) is finite down to l=0. This excludes any spectral weight of p at zero for A, proving the no-atom assertions of §1 by weak convergence and the closed-set inequality. Cauchy–Schwarz for the inverse form shows that replacing f by f₀(E)=√(2E) 1_{E<1} changes Hβ(l) by at most a polynomial in β times exp(−β/2) for β≥1. This follows by applying the last bound separately to f and its discarded part.

For this restricted source the following two scalar denominators bracket Q_l(f₀). The smaller denominator gives the upper bound.

    D_low(E) = l + a(E) [1−ρ(E)²],
    D_high(E) = l + a(E) [1−ρ(E)² d(E+1)/(d(E+1)+l+a(E+1))],
    ∫ f₀²/D_high dmβ ≤ Q_l(f₀) ≤ ∫ f₀²/D_low dmβ.                       (25)

Here the integrals are over 0<E<1. For the upper bound keep only edges starting below 1 and the l term there, minimizing over the next value by completing the square. All discarded edge forms are nonnegative. For the lower bound restrict trial functions to E<2. The edge starting in [1,2) then contributes its full diagonal loss. Eliminating the upper value by minimizing this two-variable form, with mβ(E)a(E)=mβ(E+1)d(E+1) for the densities, gives D_high. The minimizing upper value is ρ d/(d+l+a(E+1)) times the lower one, so these tests are square integrable. The two-sided comparison accounts for every omitted higher excursion, with no truncation assumption.

Both denominators are bounded below on [0,1] uniformly for l≥0. Their difference is O_l(exp(−β)) uniformly because ρ(E)²≤C E and d(E+1)≥c₂ exp(β) √E. This includes arbitrarily small E where emission can be very slow. Taylor expansion gives

    a(E)=2(1−E/6+O(E²)),     ρ(E)²=4E/9+O(E²),
    D_low(E) = l+2−(11/9)E+O(E²).

The weight (β/3) 2E mβ(dE) is a probability with mean 5/(2β) and second moment 35/(4β²). Taylor expansion of the reciprocal in (25), with bounded remainder on [0,1], therefore yields

    Hβ(l) = 1/(l+2) + 55/[18(l+2)² β] + O_l(β⁻²).

Multiply by exp(−β)/b=1−exp(−β) to obtain (2)–(3). Taking the tests l/(l²+u²) for l>0 and using the uniqueness argument of §7 now proves the stated rate-2 spectral limit.

## 9. What remains at fixed coupling

Write Fα(u)=ν([0,αu]) at fixed β. The theorem gives

    lim_{u↓0} lim_{α↓0} Fα(u)/u = 2 Bβ(0)/π.

Indeed the limiting probability has distribution function equal to the mixture of (2/π) arctan(u/r), and the inverse first moment of the rates is finite by §8. In fact convergence of the distribution functions to the continuous limiting distribution F is uniform on the entire half-line. To see this use a finite grid of continuity points including a point with small remaining tail, then bound intermediate values by monotonicity. Integration against a decreasing function of variation one consequently gives the simultaneous estimate

    sup_{η>0} |η σ(η) − (η/α) Bβ(η/α)| ≤ sup_{u≥0} |Fα(u)−F(u)| → 0.

This includes probes η much smaller than α, where both normalized responses vanish in the limit. Dividing the error by η/α in that region would require a rate. A sufficient missing estimate for Beyond (b) would be

    lim_{δ↓0} limsup_{α↓0} sup_{0<u≤δ} |Fα(u)/u − 2 Bβ(0)/π| = 0.        (26)

Indeed integrate Fα(u) against 2λu/(λ²+u²)² to obtain α σ(αλ), by Tonelli including atoms. The part above δ is at most λ/(λ²+δ²). The integral with Fα(u)=u on the whole half-line is π/2. Thus taking λ ↓ 0 **first** at each small α and then α ↓ 0 would squeeze both DC values to Bβ(0). Equation (26) is not proved.

The distinction persists even among atomless probabilities. In the scaled variable let μ be the kinetic limit law and replace it by (1−ε)μ plus mass ε uniform on [0,ε²]. All fixed positive probe limits as ε ↓ 0 agree with μ, yet the added term alone gives π/(2ε) at DC. Conversely pushing every point of μ up by ε gives zero DC and the same weak limit. These are tests of the inference only, with no claim that these measures come from the Hamiltonian. Neither the no-atom limit nor (3) decides the fixed-coupling DC question.
