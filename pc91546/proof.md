# Resolvent spreading at every dynamical delocalization energy

**Physics Commons PC-91546 · partial result on milestone 4**

## 1. Model and conclusions

Take the full operator on the plane in [PC-91546](https://openrsi.foundation/openrsi-physics/commons/p/PC-091546/).

    H = (−i∇ − A)² + λ ∑ⱼ ωⱼ u(· − j),      j ∈ ℤ².

Impose all assumptions of [G], Section 2 and Corollary 2.3. In particular, u is C², supported in the open disk of radius √2/2, nonnegative, bounded below by a positive constant on a square about zero, with ‖∑ⱼ u(· − j)‖∞ = 1. The independent identically distributed amplitudes have an even bounded density supported on [−M,M] and positive a.e. there, with ν([0,s]) ≥ a min{s,M}^ζ for s > 0, a,ζ > 0. For each such choice and fixed λ > 0 take any B sufficiently large for [G], (2.9) and Corollary 2.3 with n = 1. Constants below can depend on the fixed data, B, the energy under consideration and the displayed exponents. There is no uniformity assertion as B tends to infinity.

Use the transport definition [G], (2.12)–(2.19). Write DL for the open region with local lower transport exponent β(E) = 0, DD for its complement, and D for DD intersected with the actual first spectral band [G], (2.11). Thus D is a nonempty compact set strictly inside that band. Write E₋ = min D, E₊ = max D. Both are dynamical mobility edges, possibly equal.

Let χᵧ denote the unit square at y ∈ ℤ², R(z) = (H − z)⁻¹ and ‖·‖₂ the Hilbert–Schmidt norm. For p > 0 define the following length, in units of the lattice spacing.

    wₓ(E,η) = ‖χₓ R(E+iη) χ₀‖₂² / ‖R(E+iη) χ₀‖₂²,
    ξₚ(E) = ( sup_{0<η≤1} 𝔼 ∑ₓ ⟨x⟩ᵖ wₓ(E,η) )^(1/p).              (1)

Here ⟨x⟩ = (1+|x|²)^(1/2). Here the subscript x runs over all lattice cells. For each realization, w is the spatial probability distribution of the squared Green response from a unit cell at resolution η. The denominator removes the overall resonant amplitude before disorder averaging. The supremum tests all small broadenings at the same real energy. Neither a critical energy nor a distance to DD occurs in this definition. It measures a spatial moment and makes no assumption of exponential decay.

**Theorem.** The lengths (1) are locally bounded on DL for every p > 0. Fix any E★ ∈ D.

1. For p > 4, ξₚ(E★) = ∞. For every 0 < ν < 1/2 − 2/p there are c,r > 0 such that

       ξₚ(E) ≥ c |E − E★|^(−ν)      whenever 0 < |E − E★| < r.       (2)

   In particular ξ₁₀(E) ≥ c |E − E★|^(−1/4). This applies unconditionally from the localized side of either outer mobility edge. If there is a single critical energy it applies on both sides of that energy.

2. For p > 4 and every smooth nonnegative compactly supported spectral cutoff g equal to one near E★, the time-averaged moment of [G], (2.12)–(2.13), satisfies

       liminf_{T→∞} log⁺ 𝓜(p,g,T) / (p log T) ≥ 1/2 − 2/p.          (3)

   Consequently β(p,E★) ≥ 1/2 − 2/p and β(E★) ≥ 1/2. This improves the bound β(E★) ≥ 1/4 in [G], Section 3, Property RDD. No statement about the second transport moment or an exact diffusion law follows here.

3. There is also a constraint on the size of D. For a bounded open interval J meeting D and a smooth nonnegative compactly supported cutoff g equal to one on J, put αₚ(g) = liminf_{T→∞} log⁺ 𝓜(p,g,T) / log T. For every p > 0,

       dim_H(D ∩ J) ≤ 2 − p/2 + αₚ(g).                              (3a)

   Thus positive Lebesgue measure of D ∩ J, in particular an interval there, would force αₚ(g) ≥ p/2 − 1. This is a conditional test for milestone 1. No upper estimate proved here makes the dimension bound strictly less than one in general.

The length and transport claims use two orientations of the same complex-energy estimate. Sections 2–5 prove the lower bounds. Section 6 verifies finiteness on DL, an essential part of the length claim.

### Magnetic field orientation

We use curl A = B as in the problem. The symmetric potential in [G], (2.2), is A_G = (B/2)(x₂,−x₁), so take A = −A_G. The following transfer justifies using the cited results with this orientation. A change of gauge at fixed orientation only conjugates by a multiplication phase.

Let C be complex conjugation. Since the potential is real, H_{−A} = C H_A C. On the finite squares take the conjugate magnetic boundary conditions when reversing the field. Spectral distances, eigenvalue counts, the real-energy norm in (4), and the moduli of eigenfunctions are unchanged sample by sample. Thus the finite-volume probability estimates, the local density of states and the eigenfunction bounds transfer. For the transport definition we need one more step.

For a real cutoff g put U_A(t) = exp(−itH_A) g(H_A). Then C U_{−A}(t) C = U_A(−t) = U_A(t)*. For unit cells this gives

    𝔼 ‖χₓ U_{−A}(t) χ₀‖₂²
       = 𝔼 ‖χ₀ U_A(t) χₓ‖₂²
       = 𝔼 ‖χ_{−x} U_A(t) χ₀‖₂².

The first equality uses the adjoint, the second uses magnetic covariance and invariance of the disorder law under lattice translation by −x. Multiplying by ⟨x⟩ᵖ and summing gives equality for the expected cell-weighted moments. On the cell centered at x the continuous weight ⟨X⟩ᵖ is comparable to ⟨x⟩ᵖ by constants depending only on p. The same comparison survives time averaging and gives equal logarithmic exponents, hence the same DL and DD. This suffices to transfer the real-energy criterion of [G] and the applicability of [K].

At nonreal z one has C R_{−A}(z) C = R_A(z̄) = R_A(z)*. Thus a comparison at the same z exchanges input and output. We make no claim of equality of oriented blocks or of the sample-normalized response under field reversal. All complex-energy estimates below are performed directly in the fixed orientation of the problem.

## 2. A pole-free disk with a bad box at its center

Use Λₗ for a square of side l at the origin and identify sets with their multiplication projections when convenient. Use precisely the magnetic periodic finite operators H_L of [G], (5.1)–(5.2), at center zero. Their potentials sum the sites in Λ_{L−δᵤ}, where supp u lies in Λ_{δᵤ}. Admissible lengths are multiples of

    L_B = ceil(√(B/(4π))) √(4π/B).

One can restrict to multiples of 6 L_B throughout. In particular L need not be integral. Put R_L(z) = (H_L − z)⁻¹, S = Λ_{L/3} and Γ = Λ_{L−d−1} ∖ Λ_{L−d−3}, with compatibility margin d = 2δᵤ as in [G], Sections 4–5. The belt lies outside Λ_{4L/5} for large L. Only the interior agreement of H_L and H on the same random sample will enter the comparison. Norms without subscript are operator norms.

For θ = 3, the contrapositive of the bootstrap criterion [G], (4.8) and the paragraph following it, gives some b > 0 with

    ℙ{ ‖Γ R_L(E★) S‖ > L^(−3) } ≥ b                               (4)

for every sufficiently large admissible L. Indeed a success probability above 1−b at just one such length would put E★ in DL. A pole at that fixed energy has probability zero by [G], Theorem 5.1.

Fix 2/3 < q < 1 and set h = a₀ L^(−2/q). The same theorem on a fixed bounded neighborhood of E★ gives

    ℙ{ dist(E★,spec H_L) ≤ 32h } ≤ C (64h)^q L² ≤ b/2

by choosing the fixed a₀ > 0 small enough. Thus with probability at least b/2 we have a bad box as in (4) and no pole within 32h. On this event

    F(w) = Γ R_L(E★+hw) S

is analytic on a neighborhood of |w| ≤ 16, with ‖F‖ ≤ (16h)⁻¹ ≤ C L³ there and ‖F(0)‖ > L^(−3). All estimates apply separately at each scale. No intersection of random events over scales is required.

## 3. Propagation to segments

For each straight segment of length one contained in |w| ≤ 3, on at least half its length we have

    ‖F(w)‖ > L^(−64)                                                (5)

for all sufficiently large L on the event just described. Here and below length on the segment is ordinary arclength.

To see this, take a scalar matrix element f of F on unit vectors with |f(0)| > L^(−3). If the set with ‖F(w)‖ ≤ L^(−64) had length at least 1/2, choose n = ceil(8 log₂ L) ordered points on that closed set, at arclength quantiles j/(n−1), j = 0,…,n−1, including its extremes. The distance of points i,j is at least |i−j|/[2(n−1)]. By Lagrange interpolation at zero the sum of the absolute coefficients is at most

    ∑_{j=0}^{n−1} [6(n−1)]^(n−1) / [j! (n−1−j)!]
      = [12(n−1)]^(n−1) / (n−1)! ≤ (12e)^(n−1) ≤ 128^(n−1).

The Cauchy formula for the remainder on |w| = 16 bounds it by C L³ (3/13)^n. Indeed the integrand is f(w)/w multiplied by the product of (−wⱼ)/(w−wⱼ) over the nodes. A node at zero already gives a contradiction. Hence

    |f(0)| ≤ L^(−64) 128^(n−1) + C L³ (3/13)^n
            ≤ L^(−8) + C L^(−13),

which contradicts the choice of f for large L. The argument is deterministic, so the selected matrix element need not be measurable in the disorder.

We use the segments

    V(u) = {u+it : 1 ≤ t ≤ 2},            |u| ≤ 1,
    H(v) = {t+iv : 0 ≤ t ≤ 1},           1/2 ≤ v ≤ 2.

For any fixed such segment J, put z = E★+hw. Integrating (5) with respect to w and disorder gives

    ∫_J ℙ{ ‖Γ R_L(z) S‖ > L^(−64) } |dw| ≥ b/4.                    (6)

The imaginary part on these segments lies between h/2 and 2h. In particular (6) never evaluates a whole-plane boundary value on the real axis.

## 4. Transfer to the plane by nested cutoffs

Fix 0 < ε < 1. Choose an integer k with kε > 67. There exist k pairs of deterministic sets Uⱼ,Vⱼ inside Λ_{4L/5}, separated within each pair by at least cₖ L, for which

    ‖Γ R_L(z) S‖ > L^(−64)
       implies   maxⱼ ‖Vⱼ R(z) Uⱼ‖ > L^(1−ε).                       (7)

This is a comparison for each sample and each z on either segment.

Here are the geometry and proof. Take Uⱼ = Λ_{rⱼ L}, j = 0,…,k, where rⱼ = 1/3 + j/(3k). Thus U₀ = S and Uₖ has side 2L/3. For j < k put Δ = 1/(3k). Choose a smooth multiplier φⱼ equal to one on Λ_{(rⱼ+Δ/3)L} and supported in Λ_{(rⱼ+2Δ/3)L}. Its derivatives of orders one and two are bounded by Cₖ/L and Cₖ/L². Take

    Vⱼ = Λ_{(rⱼ+5Δ/6)L} ∖ Λ_{(rⱼ+Δ/6)L}.

This leaves room for an interior estimate on the support of the derivatives. Let f be supported in Uⱼ and ψ = R(z) f on the plane, with f extended by zero. By compatibility, φⱼ ψ belongs to the domain of H_L and

    (H_L − z) φⱼ ψ = f + [H,φⱼ] ψ.

This follows by the local H² regularity of ψ and compact interior support. In particular the possible omission of random bumps near the torus seam never enters. Writing D_A = −i∇−A, the commutator is −2i∇φⱼ · D_A − Δ_lap φⱼ, where Δ_lap is the Laplacian. On Vⱼ the equation for ψ is homogeneous, so

    ‖[H,φⱼ] ψ‖ ≤ (Cₖ/L) ‖Vⱼ ψ‖.

Indeed take a smooth real cutoff ρ supported in Vⱼ equal to one on the derivative supports and with bounded gradient. Testing the homogeneous equation against ρ²ψ and taking real parts yields

    ‖D_A(ρψ)‖² = ∫ (Re z − λV_ω) |ρψ|² + ∫ |∇ρ|² |ψ|².

The bound is uniform at small imaginary part. Apply Γ R_L(z) to the cutoff equation. Since Γφⱼ = 0 and the commutator is supported in U_{j+1}, this gives

    ‖Γ R_L(z) Uⱼ‖ ≤ (Cₖ/L) ‖Γ R_L(z) U_{j+1}‖ ‖Vⱼ R(z) Uⱼ‖.

If all k plane blocks were at most L^(1−ε), iteration and ‖R_L(z)‖ ≤ 2/h would give Cₖ' L^(3−kε) < L^(−64) for large L. This proves (7). The constant can be large because k is fixed before L increases.

Let A_L be the lattice annulus c L ≤ |x| ≤ 3L with c > 0 sufficiently small depending only on k. Cover each Uⱼ and Vⱼ by intersecting unit cells. For large L all output minus input indices belong to A_L, and the input cover has at most C L² cells. The squared operator norm of a block is at most the sum of squared Hilbert–Schmidt norms over the covering cell pairs, by orthogonality of the cells. Taking expectations, magnetic covariance translates each input to zero. By (6)–(7),

    Cₖ L² ∫_J ∑_{x∈A_L} 𝔼 ‖χₓ R(E★+hw) χ₀‖₂² |dw|
        ≥ ∫_J 𝔼 ∑_{j<k} ‖Vⱼ R(E★+hw) Uⱼ‖² |dw|
        ≥ (b/4) L^(2−2ε).

In particular

    ∫_J ∑_{x∈A_L} 𝔼 ‖χₓ R(E★+hw) χ₀‖₂² |dw| ≥ C L^(−2ε).           (8)

Only the input-cell count costs L². The output sum is retained. For the transport application, (8) also holds with R(z)g(H) in place of R(z). In fact ‖R(z)(1−g(H))‖ ≤ C_g by the spectral theorem, since g equals one near E★. On the event on the right of (7) the largest filtered block is at least L^(1−ε)/2 for large L. Repeat the cell argument with these blocks. This avoids estimating a small difference of two integrated lower bounds.

## 5. Two consequences of (8)

We record deterministic bounds, uniform for real parts in a compact set and 0 < η = Im z ≤ 1.

    c₀ ≤ ‖R(z) χ₀‖₂ ≤ C₀ / η.                                       (9)

For the lower bound apply R(z) to a fixed smooth unit vector f supported inside the origin cell, using 1 ≤ ‖(H−z̄)f‖ ‖R(z)f‖. For the upper bound choose K > λM+1 and P = H+K ≥ 1. Then ‖P⁻¹ χ₀‖₂ is uniformly finite. For example, for the free magnetic operator H_B the squared norm is

    ‖(H_B+K)⁻¹ χ₀‖₂² = (B/2π) ∑_{n≥1} ((2n−1)B+K)^(−2).

In Landau gauge Fourier transformation in the invariant coordinate gives one-dimensional translated oscillators. At each level, integration of the squared normalized oscillator over momentum with measure dk/(2π), translating the center by k/B up to sign, gives B/(2π) at each position. The bounded-perturbation resolvent identity gives the asserted estimate for P. Finally R(z)χ₀ = [1+(K+z)R(z)]P⁻¹χ₀. In particular the probabilities in (1) sum to one. The same arguments hold at any lattice cell by magnetic translation.

**Vertical segments.** For |E−E★| ≤ h take u = (E−E★)/h in V(u). On this segment the denominator in (1) is at most C h^(−2). The supremum in (1) dominates the average over 1 ≤ t ≤ 2 at η = th. Thus (8) gives

    ξₚ(E)^p ≥ C L^(p−2ε) h² = C' L^(p−2ε−4/q).                      (10)

At E = E★ we may let L increase without bound. For 0 < δ = |E−E★| small take the largest admissible length below or equal to (a₀/δ)^(q/2). Then h ≥ δ and L is comparable to δ^(−q/2). Hence whenever the exponent is positive,

    ξₚ(E) ≥ C δ^(−[q/2 − qε/p − 2/p]).

Choosing fixed q sufficiently close to one and then fixed ε sufficiently small proves (2). For example p = 10, q = 24/25 and ε = 1/4 give exponent 32/125 > 1/4. No limiting estimate at q = 1 is used.

**Horizontal segments.** With the time weight exp(−t/T) of [G], let η = 1/(2T). Choose the largest admissible L ≤ (a₀/η)^(q/2). For every sufficiently large T we have η/h ∈ [1/2,1] and L comparable to T^(q/2), because admissible lengths have bounded gaps. Use H(η/h).

For the time moment 𝓜 defined in [G], the one-sided Fourier transform of exp(−ηt) exp(−itH) on t ≥ 0 is −i R(s+iη) with the positive Fourier sign. Plancherel gives

    𝓜(p,g,T) = (2πT)⁻¹ ∫_ℝ 𝔼 ‖⟨X⟩^(p/2) R(s+iη) g(H) χ₀‖₂² ds.

The position operator here uses continuous coordinates. First truncate its weight from above, apply Hilbert–Schmidt valued Plancherel (g(H)χ₀ is Hilbert–Schmidt by the proof of (9)), then use monotone convergence. Restrict s to [E★,E★+h] and the outputs to the cells in A_L. The weight squared is at least C L^p there. Using filtered (8) and ds = h dt for the segment parameter gives

    𝓜(p,g,T) ≥ C T⁻¹ h L^(p−2ε) ≥ C' T^(qp/2−qε−2).

Both the time normalization and spectral integration contribute an inverse power of T. The estimate holds for every sufficiently large T. Take the lower logarithmic exponent before sending q up to one and ε down to zero. This proves (3). Every neighborhood in [G], (2.16), admits such a g supported inside it, so the local lower bounds follow as well.

### A covering argument for (3a)

Write m_T(S) for the positive measure obtained by restricting the Plancherel integral, including the prefactor, to s ∈ S. Its total mass is 𝓜(p,g,T). Fix q,ε as above and put A = qp/2 − qε. For each e ∈ D ∩ J the preceding horizontal proof gives

    m_T([e,e+1/T]) ≥ c(e) T^(A−2)     for all T ≥ T₀(e),

since h ≤ 2η = 1/T for sufficiently large T at that energy. The proof of this estimate works for all p > 0, including when the power is negative. We avoid assuming that the scale threshold is uniform in e.

For each positive integer n take the subset where the last bound holds with constant 1/n for every real T ≥ n. These sets cover D ∩ J. In one such subset take a maximal collection of points at mutual distances greater than 1/T, at a given T ≥ n. Boundedness guarantees a finite collection. The corresponding right intervals are disjoint, so the count is at most n T^(2−A) 𝓜(p,g,T). Intervals of radius 1/T centered at the selected points cover the subset.

For any b > αₚ(g) there are arbitrarily large T with 𝓜(p,g,T) ≤ T^b. For any dimension parameter s > 2−A+b, s > 0, these covers have s-cost at most n 2^s T^(2−A+b−s), tending to zero on that sequence. Nonemptiness of at least one subset implies 2−A+b ≥ 0 by the count bound. Countable stability of Hausdorff dimension, followed by b decreasing to αₚ(g), q increasing to one and ε decreasing to zero, proves (3a). If αₚ(g) is infinite the bound is immediate.

## 6. Why the length is finite in DL

This step matters when the single-site translates leave uncovered regions. We use complete localization and a local density of states estimate. We impose no covering assumption.

Work near any E₀ ∈ DL. Choose a bounded open interval I with closure in DL and a smooth compactly supported cutoff f in I, 0 ≤ f ≤ 1, equal to one on a smaller neighborhood of E₀. Let E range in a compact neighborhood inside that smaller one and 0 < η ≤ 1.

**The local spectral contribution.** By [G], Section 3, Properties RDL and SUDEC, and Sections 4–5, the complete-localization results of [K] apply, including pure point spectrum in I. We need the expectation estimate [K], Corollary 2, (3.10), with the eigenfunction version (3.5). Take Tᵧ = ⟨X−y⟩². For eigenvalues e in I let

    Wₑ(y) = sup { ‖χᵧ φ‖ / ‖Tᵧ⁻¹ φ‖ : 0 ≠ φ ∈ ker(H−e) },
    A(x,y) = sup_{e in I} Wₑ(x) Wₑ(y),

with empty suprema zero. These are bounded by deterministic constants since Tᵧ is bounded on the unit cell around y. Every eigenvalue in I has positive weight in the spectral measure of [K], (2.3), so its essential supremum controls the displayed supremum. For a fixed 0 < γ < 1 we have

    𝔼 A(x,y) ≤ C exp(−|x−y|^γ).                                     (11)

Write (φₙ,eₙ) for an orthonormal eigenbasis in I counting multiplicities, and define

    mₙ(y) = ‖χᵧ φₙ‖²,     bₙ(y) = ‖Tᵧ⁻¹ φₙ‖²,
    μᵧ(J) = tr(Tᵧ⁻¹ 1_J(H) Tᵧ⁻¹) = ∑_{eₙ∈J} bₙ(y)    for J ⊂ I.

By the bound on P⁻¹χₓ from Section 5, the trace of 1_I(H) localized to any unit cell is uniformly bounded. Summing with the cell suprema of ⟨X−y⟩⁻⁴ gives μᵧ(I) ≤ C. Moreover

    𝔼 μᵧ(J) ≤ C |J|                                                  (12)

for subintervals of I. Indeed the expected unit-cell trace is the integrated density of states increment by [H], (2.10) and covariance. This measure has locally bounded density by [C], Theorem 1.2 and (1.6). Its hypotheses hold for the present u and the bounded iid variables λωⱼ, whose concentration function is at most ‖ρ‖∞ |J|/λ with ρ the original density. The integrated density of states exists for this ergodic model [H], (2.10). The same summable weights give (12). In particular, for fixed E, an atom at E has probability zero. Splitting at distance one and integrating the singular weight gives

    Yᵧ = ∑ₙ bₙ(y) |eₙ−E|^(−1/4),      𝔼 Yᵧ² ≤ C.

Indeed Yᵧ² ≤ μᵧ(I) ∫_I |t−E|^(−1/2) dμᵧ(t) by Cauchy–Schwarz. This bound is uniform in y and E in the indicated set.

By the rank-one expansion, triangle inequality and subadditivity of the fourth root,

    ‖χₓ R(E+iη) f(H) χ₀‖₂^(1/4)
        ≤ ∑ₙ (mₙ(x) mₙ(0))^(1/8) |eₙ−E|^(−1/4).                      (13)

For fixed η the expansion before taking the root is absolutely summable in Hilbert–Schmidt norm by the local trace bounds and Cauchy–Schwarz. To sum the right side of (13), insert 1 = ∑ᵧ mₙ(y) separately for each n. Since bₙ(x) ≤ 1 and mₙ(x) ≤ W_{eₙ}(x)² bₙ(x),

    mₙ(y) (mₙ(x) mₙ(0))^(1/8)
        ≤ C bₙ(y) A(x,y)^(1/4) A(0,y)^(1/4).

In this step the two factors A use a total of one half power of W_{eₙ}(y), leaving a bounded power 3/2. Taking expectations in (13) and applying Hölder with exponents 4,4,2 now yields

    𝔼 ‖χₓ R(E+iη) f(H) χ₀‖₂^(1/4)
        ≤ C ∑ᵧ (𝔼 A(x,y))^(1/4) (𝔼 A(0,y))^(1/4) (𝔼 Yᵧ²)^(1/2)
        ≤ C' exp(−c |x|^γ).                                         (14)

The last convolution is bounded by splitting according to whether |y| or |x−y| is at least |x|/2. All nonnegative sums can first be truncated. After inserting the cell weights, the bounds use only basis-independent A and Yᵧ.

**The complementary contribution.** We give details to keep the spatial estimate uniform as η decreases. Put z = E+iη. For P = H+K ≥ 1 from Section 5, the even scalar function

    a_z(s) = (1−f(s²−K)) / (s²−K−z)

has derivatives of order j bounded by Cⱼ⟨s⟩^(−2−j), uniformly for the stated E,η, since the numerator vanishes in a fixed neighborhood of the possible real pole. Hence a_z(√P) = R(z)(1−f(H)).

The wave operators cos(t√P) propagate supports by at most |t|. To recall the energy proof, write P = D_A² + U with U = K+λV_ω ≥ 1. For a solution v of v_tt + Pv = 0, the density |v_t|² + |D_A v|² + U|v|² has time derivative equal to the divergence of 2 Re(conj(v_t)(∇−iA)v). The magnitude of the flux is bounded by the density. Integrating over a ball shrinking with speed one gives nonincreasing energy there. Balls disjoint from the initial support therefore remain empty as they shrink. This computation holds first for smooth compactly supported data by local integration by parts (or smooth approximations to the moving ball), then for the cosine on L² by density with arbitrarily small support enlargement. Time reversal handles negative t.

Let ρ be a smooth even function equal to one on [−1,1] and zero outside [−2,2]. In Fourier inversion for a_z insert ρ(t/R) with R ≥ 1, calling the resulting function a_{z,R}. The cosine representation then has propagation at most 2R. The discarded part satisfies, for every N,

    sup_s |s² (a_z(s) − a_{z,R}(s))| ≤ C_N R^(−N).

Indeed the Fourier transform of a_z and its first two derivatives in the Fourier variable decay faster than any power for |t| ≥ 1. For j = 0,1,2, take arbitrarily many s-derivatives of s^j a_z(s) until the derivative is integrable with uniform norm and use the Fourier derivative identity away from t = 0, in distributions if necessary. Two integrations by parts on the discarded Fourier tail give the displayed estimate. With R = |x|/4 for large |x| the truncated operator vanishes between the two cells. Multiplying the remainder by P and using ‖P⁻¹χ₀‖₂ ≤ C gives

    ‖χₓ R(z)(1−f(H)) χ₀‖₂ ≤ C_N ⟨x⟩^(−N).                          (15)

For bounded x this follows directly from boundedness of s²a_z(s).

Finally, (9) and 0 ≤ wₓ ≤ 1 give wₓ ≤ C ‖χₓ R(z) χ₀‖₂^(1/4). Equations (14)–(15) give summable expected weights after multiplication by any fixed power of ⟨x⟩, uniformly in η and locally in E. This proves finiteness and local boundedness in (1). Together with (10) it identifies the infinite-length set for p > 4 within the first band exactly as D.

## 7. Scope and relation to the Hall transition

Use [H], (2.15), with P_E = 1_{(−∞,E]}(H).

    σ_H(E) = −2πi 𝔼 tr(χ₀ P_E [[P_E,X₁],[P_E,X₂]] χ₀).

By [H], Theorem 2.4 and the gap continuation in Section 6 (in particular (6.8)), this is constant on each localized component, zero below the spectrum, and of absolute value one in the first gap. In this formula field reversal sends P_E to C P_E C and fixes the position operators. The expected trace is conjugated, while the prefactor −2πi is fixed. The Hall value is real on DL, so it changes sign. Connectivity gives σ_H = 0 below E₋ and |σ_H| = 1 between E₊ and the bottom of the second band. These are existing consequences. If E₋ = E₊, the desired Hall assertion follows. In that case spectral localization on a countable cover of the two localized parts leaves at most a singleton for a continuous spectral measure, which must give it mass zero.

This argument does not show E₋ = E₊, exclude intervals in D, or prove pure point spectrum across D. It leaves milestones 1–3 open. Equation (2) concerns the normalized resolvent radius (1). There is no identification with an inverse exponential decay rate, the Fermi-projection length of [H], or a numerical critical exponent. In particular, a divergence estimate for (1) at a mobility edge does not by itself establish a Hall jump at that particular edge.

**Comparison.** [H], Corollary 2.3 and (2.35)–(2.37), give divergence of a neighborhood-based Fermi-projection quantity somewhere in a band and characterize localization. [A], Section 4.b, (4.8)–(4.9), gives polynomial Green function bounds at boundaries of continuous spectrum for lattice systems. Here no continuous component is assumed. [D], Theorem 2.2, treats point impurities. The additional steps here are the segment estimate on the scale of a finite-box pole exclusion, repeated interior comparison to a whole-plane block, and the two consequences (2) and (3) for the bounded-bump Hamiltonian.

## References

- [G] F. Germinet, A. Klein and J. H. Schenker, [Dynamical delocalization in random Landau Hamiltonians](https://annals.math.princeton.edu/wp-content/uploads/annals-v166-n1-p06.pdf), Annals of Mathematics 166 (2007), 215–244. All equation numbers above use the published version. The [preprint](https://arxiv.org/abs/math-ph/0412070) numbers the Wegner theorem differently.
- [H] F. Germinet, A. Klein and J. H. Schenker, [Quantization of the Hall conductance and delocalization in ergodic Landau Hamiltonians](https://arxiv.org/abs/0812.0392), v3.
- [K] F. Germinet and A. Klein, [New characterizations of the region of complete localization for random Schrödinger operators](https://arxiv.org/abs/math-ph/0503017), v2, Section 2 and Corollary 2.
- [C] J. M. Combes, P. D. Hislop and F. Klopp, [An optimal Wegner estimate and its application to the global continuity of the integrated density of states for random Schrödinger operators](https://arxiv.org/abs/math-ph/0605029), v2, Theorem 1.2.
- [A] M. Aizenman, J. H. Schenker, R. M. Friedrich and D. Hundertmark, [Finite-Volume Fractional-Moment Criteria for Anderson Localization](https://arxiv.org/abs/math-ph/9910022), v3, Section 4.b.
- [D] T. C. Dorlas, N. Macris and J. V. Pulé, [Characterization of the Spectrum of the Landau Hamiltonian with Delta Impurities](https://arxiv.org/abs/math-ph/9904035), Theorem 2.2.
