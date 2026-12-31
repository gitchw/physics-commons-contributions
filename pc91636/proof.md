# A sharp local comparison for the first two clamped plate eigenvalues

## Statement

Let Ω be a nonempty bounded open convex set in the plane. Use the eigenvalues Γⱼ in increasing order **with multiplicity** of the form ∫ Δu Δv on H²₀(Ω), relative to ∫ uv. Here H²₀ is the H² closure of smooth compactly supported functions. Put

    R = Γ₂ / Γ₁,      Ravg = (Γ₂ + Γ₃) / (2 Γ₁),      R★ = R(B)

for the unit disk B. The physical frequency ratio is √R. A dilation by s multiplies all Γⱼ by s⁻⁴.

Center at the area centroid and scale the mean radial function to one. Write the resulting boundary as r = 1 + h(θ), put M = max |h| and L² = ⟨h²⟩, with ⟨·⟩ denoting angular average. Thus ⟨h⟩ = 0.

**Theorem 1.** In the class above,

    lim inf      (1 − R/R★) / L²     = 4G  ∈ (6.3471321, 6.3471323),
    lim inf      (1 − Ravg/R★) / L²  = −4C₂ ∈ (0.22504, 0.22508).

Take the infimum over all normalized convex shapes with 0 < M < ε, then let ε decrease to zero. G and C₂ are defined in §§1 and 6. In particular every sufficiently close nondisk satisfies the strict comparison, even for the average of the two members of the second cluster. For the frequency ratio the sharp first lower limit becomes 2G, using 1 − √(R/R★) as numerator.

Closeness here is Hausdorff closeness to a disk, modulo similarities. Indeed, Hausdorff distance δ between a convex closure and the closed unit disk gives inclusions between concentric disks of radii 1 ± δ by supporting lines. The centroid then tends to zero by integration and the radial mean tends to one. The converse follows directly from the radial bounds. No uniform control of curvature, or even a smooth boundary, is assumed.

**Theorem 2.** Take any diameter of length D and let s be the supremum of chord lengths perpendicular to it. If D/s ≥ 9, then R < 4.224 < R★. The supremum of R over the planar convex class is attained.

**Theorem 3.** Every noncircular ellipse satisfies R < R★ and every rectangle satisfies R < 4.32. An inscribed ellipse also gives the sufficient condition (20) on a general convex Ω.

These are partial results. They leave the global comparison on other intermediate shapes open. Sections 8–10 can be read independently of the local argument, using only the disk data from §1 and the standard approximation in §7.

## 1. Disk data and scalar certification

We use the separated solutions from Dai, Sun and Zhang [1, Lemma 2.3]. With Jₙ and Iₙ the ordinary and modified Bessel functions of the first kind, put

    Wₙ(x) = Jₙ(x) Iₙ′(x) − Jₙ′(x) Iₙ(x).
    a = first positive zero of W₀,      b = first positive zero of W₁.
    Kₙ(x) = x Iₙ′(x) / Iₙ(x),           G = K₁(b) − K₀(a).
    λ₀ = a⁴,        λ₁ = b⁴.

In the verifier Kₙ(x) = n + x² iₙ₊₁(x)/[2(n+1)iₙ(x)]. The subscript m on λ denotes angular order, distinct from the ordered index on Γ. Up to wave number 4.62 only a and b occur, in orders 0 and 1 respectively. Here are details of the root isolation used in this paper.

* Divide Jₙ and Iₙ by (x/2)ⁿ/n! and write the normalized functions as jₙ and iₙ. Their series have initial term 1 and term ratio ±x²/[4k(n+k)] at step k, negative for jₙ. The usual derivative recurrences follow by differentiation. The sign of Wₙ for x > 0 is the sign of Pₙ = jₙ iₙ₊₁ + iₙ jₙ₊₁.
* The companion check.py uses rational intervals. After 24 steps the absolute tail is bounded by the absolute last term times q/(1−q), with q the largest possible next absolute ratio. The check covers [0,4.62] by 256 equal closed intervals and gives j₂ > 0 throughout. Positivity propagates to higher orders by (xⁿJₙ)′ = xⁿJₙ₋₁. Also j₁(3.2) > 0, j₁(4.62) < 0 and j₀(4.62) < 0. Since jₙ′ is a negative multiple of x jₙ₊₁, J₁ and J₀ each change sign just once on this positive interval.
* Now (x Wₙ)′ = 2x Jₙ Iₙ, with x Wₙ tending to zero at zero. Thus the sign changes of W₀ and W₁ certified below isolate the only positive zeros there. The other orders have none.

        3.19622061658 < a < 3.19622061659
        4.61089987904 < b < 4.61089987905
        4.33107569 < R★ = (b/a)⁴ < 4.33107570
        2.08112366 < √R★ = (b/a)² < 2.08112367

For m = 0,1 use Y = 1 or Y = √2 cos θ, √2 sin θ, respectively, so each Y has mean square 1. Let T = Fₘ(r)Y be the corresponding real disk mode, analytically continued past the circle and normalized by Fₘ″(1) = 1. Explicitly, for x = a or b as appropriate,

    Fₘ(r) = [Iₘ(xr)/Iₘ(x) − Jₘ(xr)/Jₘ(x)] / (2x²).
    T = ∂ᵣT = 0,     ΔT = Y,     ∂ᵣΔT = Kₘ(x)Y     at r = 1.

The denominator Jₘ(x) is nonzero by ODE uniqueness at a root of Wₘ. We write T₀ for the radial mode and T₁,T₂ for the two first angular modes, using index i = 1,2 for the latter. Their squared masses within each cluster are

    Nₘ = ∫_B T² = 2π/(4λₘ).

Indeed (Δ²−λₘ)(r∂ᵣT) = 4λₘT. Testing against T and integrating by parts gives the boundary integral ∫ Y² dθ = 2π.

## 2. A uniform first-order approximation of the projection error

The main point is to control errors on the **L² scale of h**. Merely expanding each eigenvalue with an error of lower order than the squared H^(1/2) norm of h would not suffice for high angular frequencies.

We first work with smooth convex domains and constants independent of higher boundary derivatives. Section 7 passes the bounds to all convex sets. Use η = √M and σ = √(Lη). At a boundary point the tangent line has distance at least 1−M from the origin. In radial coordinates that distance is r²/√(r²+(r′)²). Consequently

    ‖h′‖∞ ≤ Cη,       L ≥ c M^(5/4),       L ≤ M ≤ η,
    σ² = Lη = o(L),    ησ ≤ C M^(1/8) L,    Mσ² = o(L²).             (1)

The lower bound on L follows on an arc of length at least c√M about a maximum of |h|. All small-order bounds below are uniform as M decreases to zero.

### A map and two lifts

Write d = 1−r. Use Φ(x) = x + X(x) from B to Ω, where in a collar of the unit circle X is the radial unit vector multiplied by the signed angular convolution

    ∫ ρ(t) h(θ − d·t) dt.

Here ρ is a fixed smooth nonnegative compactly supported function of integral one. Multiply by a smooth radial cutoff equal to one near the circle and zero for r ≤ 1/2. We use the estimates

    ‖X‖∞ + ‖d DX‖∞ ≤ CM,       ‖DX‖∞ + ‖d D²X‖∞ ≤ Cη,
    ‖X‖₂ ≤ CL,                ‖DX‖₂ + ‖d D²X‖₂ ≤ Cσ.               (2)

For the sup bounds, differentiating the scaled convolution kernel once costs at most C/d. For the Lipschitz bounds, one derivative can instead be put on h, with a bounded factor t for the d derivative. For the last bound the angular frequency k has multiplier given by the Fourier transform of ρ at kd. A derivative of order j ≤ 2 costs at most C(1+|k|)ʲ(1+|k|d)⁻⁴, including derivatives of the cutoff and radial direction. Squaring and integrating in d, with weight d² for j = 2, costs at most C(1+|k|) for j = 1,2. Summing uses Cauchy–Schwarz and ‖h′‖₂ ≤ Cη. This proves (2). In particular Φ is a diffeomorphism for small M by radial monotonicity.

Write Uv = v ∘ Φ⁻¹. On H²₀(B), U is an isomorphism onto H²₀(Ω) with uniform bounds. In fact comparing the value, gradient and Hessian of Uv at Φ(x) with those of v at x gives combined L² error ≤ Cη ‖v‖_{H²}. The Hessian chain rule uses |D²X| |∇v| ≤ Cη |∇v|/d and the one-dimensional Hardy inequality on rays in the collar, since ∇v vanishes at the circle. The Hardy bound follows by integration by parts of the weight d⁻² and Cauchy–Schwarz, first for smooth functions. The Jacobian is 1 + O(η).

For a physical function f let J f denote its list (f, ∇f, D²f), differentiated **before** composition with Φ. Below all comparisons of such lists use the sum of their L² norms on B. For a fixed smooth clamped disk mode T define g_T = T − UT on Ω and P_T = X·∇T on B. Then

    ‖P_T‖_{H²} ≤ Cσ,       ‖(J g_T) ∘ Φ − J P_T‖₂ ≤ Cησ.          (3)

Indeed ∇T = O(d). With A = DΦ the physical gradient of g_T at Φ(x) is
∇T(x+X) − A⁻ᵀ∇T(x). Subtraction of ∇P_T leaves terms of sizes O(|X|² + d|DX|²). Their first derivatives are bounded by

    C (|X|² + |X||DX| + |DX|² + d|DX||D²X|).

This follows by Taylor expansion with integral remainder and differentiating the inverse matrix. Use (2), and multiply the differentiated gradient by A⁻¹ to recover the physical Hessian. Taylor expansion of the value gives the same estimate.

We need a smaller lift if W is smooth and vanishes to third order at the circle, meaning W and its first two derivatives vanish there. In this case W + X·∇W belongs to H²₀(B), and

    Q_W = W − U(W + X·∇W),         ‖Q_W‖_{H²(Ω)} ≤ C M σ.         (4)

To see the gain, its gradient at Φ(x) is

    ∇W(x+X) − ∇W(x) − D²W(x)X + (Id − A⁻ᵀ)D²W(x)X.

Since D²W(x) = O(d), differentiation costs at most

    C (|X|² + |X||DX| + d|DX|² + d|X||D²X|).

Each term has L² norm at most CMσ by (2), including d|DX|² by ‖d DX‖∞ ≤ CM. The value and gradient obey the same bound. This proves (4) without needing any curvature estimate.

### Projection and linear problem

Use the symmetric bilinear form

    Aₘ,D(f,v) = ∫_D (Δf Δv − λₘ f v),       Aₘ,D(f) = Aₘ,D(f,f).

The unshifted clamped form on H²₀ has discrete spectrum by compactness, with ‖Δv‖₂ controlling ‖v‖_{H²} uniformly here by zero extension, integration by parts and Poincaré on a containing disk. By inclusion and scaling the clusters of Ω about λ₀ and λ₁ have dimensions 1 and 2, eigenvalues within O(M) of their centers and gaps bounded below from the rest of the spectrum. Denote the respective L² projections by Πₘ. For each T in its indicated cluster set

    z = Πₘ T,           e = T − z          on Ω.

Thus e and T have the same boundary values and gradients. For clamped tests v,

    Aₘ,Ω(e,v) = −(f,v)_Ω,       f = (Δ²−λₘ)z in the cluster,
    ‖f‖₂ ≤ CM.                                                       (5)

Here Δ² on z means the operator of the clamped form. Formula (5) uses the entire solution T against clamped tests.

First ‖e‖_{H²(Ω)} ≤ Cσ. Indeed e − g_T is clamped. Off the cluster its equation has right hand side −Aₘ,Ω(g_T,·), of dual norm O(σ) by (3). On the cluster its projection equals −Πₘ g_T, also O(σ) in H². The uniform inverse estimate off the cluster follows in the clamped eigenbasis from boundedness of Γⱼ/|Γⱼ−λₘ| there. This argument also applies to the disk.

Let E = E_T be the unique function satisfying

    E − P_T ∈ H²₀(B),      E perpendicular in L² to the disk cluster,
    Aₘ,B(E,v) = 0 for all clamped v perpendicular to that cluster.     (6)

These conditions give boundary value zero and radial derivative hY. Existence, uniqueness and ‖E‖_{H²} ≤ Cσ follow by the same inverse estimate. The choice of extension of h has no effect on E. We claim the uniform approximation

    ‖(J e) ∘ Φ − J E‖₂ ≤ Cησ = o(L).                                  (7)

For details, set v₀ = U⁻¹(e − g_T) + P_T. Its H² norm is O(σ) and its list J v₀ approximates (J e) ∘ Φ to Cησ by the clamped map estimate and (3). Its disk cluster projection is O(ησ). In fact (e,T′)_Ω = (e,e′)_Ω = O(σ²) for each other or identical mode T′ in the same cluster, with e′ its projection error. Transferring the integral to B costs O(ησ), since T′ is smooth. Here σ ≤ η.

For clamped v orthogonal to the disk cluster,

    |Aₘ,B(v₀,v)| ≤ |(f,Uv)_Ω| + Cησ ‖v‖_{H²}.

The functions z for this cluster form a basis with bounded inverse Gram matrix, since their L² distances to T are O(σ) and the Gram matrix of the T's tends to Nₘ Id. Thus f has coefficients O(M) in this basis. For every such z,

    |(z,Uv)_Ω| ≤ C(σ+η) ‖v‖₂

by orthogonality on B and change of variables. Since M ≤ σ for small M by (1) up to a constant, the right hand side of the preceding form estimate is bounded by Cησ ‖v‖_{H²}. Now v₀−E is clamped, and the inverse estimate plus the projection bound proves (7).

## 3. Lower-order estimates and the cluster trace

Write E₀,e₀ for the radial mode errors and Eᵢ,eᵢ for the other two. Choose smooth real multipliers gᵢ on a fixed neighborhood of the closed disk equal to Yᵢ near the circle and zero near the origin, using a common radial cutoff. In particular S = (g₁²+g₂²)/2 equals 1 throughout a fixed collar. Put

    tᵢ = Eᵢ − gᵢ E₀     on B,          uᵢ = eᵢ − gᵢ e₀     on Ω.

We will use the bounds

    ‖E₀‖_{H¹(B)} + ‖E₀‖_{H²(K)} + ∑ᵢ ‖tᵢ‖_{H²(B)} ≤ C_K L           (8)

for any fixed compact interior subdisk K. Here is a proof.

For E₀, modes of angular order n ≥ 1 are independent in (6). For a single Fourier coefficient hₙ the construction of P_T in (2)–(3) gives the H² bound C√(1+n) |hₙ| for that mode of E₀, using the per-frequency integral in (2) and the disk inverse. There is no constant mode. For angular order n the H¹ norm is bounded by C/n times the H² norm, since the rotation generator ∂θ maps H² to H¹ boundedly. Orthogonality (or rotation invariance of the derivative tensor norms) gives the H¹ estimate. Also A₀,B(E₀,v) = 0 for **all** clamped tests, as the cluster is radial. For the interior estimate test with χ⁴E₀, where χ is a smooth interior cutoff equal to one on a neighborhood of K. Expanding the Laplacian and absorbing the mixed terms gives ∫ χ⁴ |ΔE₀|² ≤ C ‖E₀‖²_{H¹}. Applying the identity ‖D²v‖₂ = ‖Δv‖₂ to a further cutoff gives the claimed bound.

Each tᵢ is clamped because the radial derivatives agree. For clamped v perpendicular to the angular cluster, A₁,B(tᵢ,v) = −A₁,B(gᵢE₀,v). To estimate A₁,B(gᵢE₀,v), subtract A₀,B(E₀,gᵢv) = 0. With

    B_g v = 2∇g·∇v + (Δg)v,

the derivative terms left are ∫ (B_g E₀) Δv − ∫ ΔE₀ B_g v. The second integral can be integrated once by parts, since B_g v has zero trace. Together with the mass terms this costs at most CL ‖v‖_{H²}. The cluster projection of tᵢ is O(L) by (6) and the H¹ estimate for E₀. This proves (8).

By (7), (8) and the product rule, all e have H¹ norm O(L), e₀ has interior H² norm O(L), and

    ‖(J uᵢ) ∘ Φ − J tᵢ‖₂ = o(L),         ‖uᵢ‖_{H²(Ω)} ≤ CL.           (9)

The change in each smooth multiplier or its derivatives is O(M), which costs at most CMσ.

For two modes T,T′ of the same cluster, exact orthogonal projection gives

    Aₘ,Ω(z,z′) = Aₘ,Ω(e,e′) − Aₘ,Ω(T,T′),
    (z,z′)_Ω = Nₘ δ_{TT′} + O(L²).                                    (10)

The first identity holds because Aₘ,Ω(T,z′) = Aₘ,Ω(T′,z) = 0. For the second, subtract (e,e′)_Ω and use the quadratic vanishing of T at the circle to bound the mass on the intervening shell. Integrating the smooth energy density over that signed shell gives

    Aₘ,Ω(T,T′) = ∫[0,2π] [ h + (Kₘ(x)+1/2)h² ] YY′ dθ + O(ML²).         (11)

Here x is a or b. The disk integral vanishes, the radial Jacobian contributes 1/2 and ∂ᵣΔT = Kₘ(x)Y.

The form matrix in (10) is O(L+σ²) = O(L). Its trace after multiplication by the inverse mass matrix gives the sum of the shifts Γⱼ−λₘ in the cluster. Replacing the inverse by Id/Nₘ costs O(L³) in that trace. In particular Γ₁−λ₀ = O(σ²), because ⟨h⟩ = 0, so the f in (5) for the radial cluster is O(σ²) in L². In the second cluster the leading relative-shift matrix is

    −4 ⟨ h YᵢYⱼ ⟩ = −4 [ Re h₂    −Im h₂ ]
                          [−Im h₂    −Re h₂ ],                       (12)

where hₖ = ⟨h exp(−ikθ)⟩. Errors in the symmetric mass-normalized matrix are O(σ²). Its average shift has no linear term and its lesser shift is −4|h₂| + O(σ²).

## 4. Cancellation of the large boundary energies

Write avgᵢ for the average over i = 1,2. We show

    avgᵢ{A₁,Ω(eᵢ)} − A₀,Ω(e₀)
      = avgᵢ{A₁,B(Eᵢ)} − A₀,B(E₀) + o(L²).                       (13)

One cannot just square (7), since the unscaled H² norms may greatly exceed L. The following argument isolates every term containing two derivatives of the radial error.

In either domain write w = e₀ or E₀ and vᵢ = uᵢ or tᵢ, respectively. Thus the angular errors are gᵢw+vᵢ. In their averaged energy difference, the mass terms, the squares of B_{gᵢ}w + Δvᵢ and all products involving only w, ∇w and J vᵢ agree between domains to o(L²) by (7)–(9), the Jacobian bound and Cauchy–Schwarz. The outstanding terms are the integrals of

    (S−1)(Δw)²,       2Δw avgᵢ{gᵢ B_{gᵢ}w},       2 avgᵢ{gᵢ Δw Δvᵢ}.

For the first, S−1 is supported away from the boundary in both domains, so the interior part of (8) applies. The factor multiplying 2Δw in the second equals

    ∇S·∇w + avgᵢ{gᵢ Δgᵢ} w.

The gradient of S is supported in the interior. For the multiple of w integrate Δw by parts once. The boundary term vanishes on B and is O(ML²) on Ω, since w = T₀ = O(h²) and ∇w = ∇T₀ = O(|h|) on the displaced boundary, with bounded arclength density. The remaining integrals again agree to o(L²).

For the third, suppress i and write

    ∫ g Δw Δv = A₀,D(w,gv) + λ₀ ∫ wgv − ∫ Δw B_g v,                 (14)

where D is the domain of integration. In the last term integrate once by parts. On B the boundary term vanishes as v is clamped. On Ω the traces of v and its gradient are those of W = Tᵢ − gᵢT₀. This function vanishes to third order at the circle by the normalization of the modes. Thus B_g v = O(h²) on the boundary, giving O(ML²) again. The resulting bulk terms are controlled by the H¹ list of w and H² list of v.

Finally the form term in (14) vanishes on B by (6) and the absence of the constant mode of h. On Ω, v − Q_W is clamped by (4), so

    |A₀,Ω(w,g(v − Q_W))| ≤ C σ² (L + Mσ),
    |A₀,Ω(w,g Q_W)| ≤ C σ · Mσ.

The first uses (5) and the improved radial shift after (11). Both are o(L²) by (1). This completes (13). In fact the error in (13) is O(M^(1/8)L²). The list errors in (7) and (9) are O(M^(1/8)L), paired after integration by parts with O(L). Jacobian errors cost O(ηL²) and Mσ² ≤ C M^(1/4)L² by (1). In particular the cancellation did not use higher regularity estimates for eigenfunctions on the moving boundaries.

## 5. Fourier evaluation on the disk

Let dₙ(x) denote the boundary Laplacian per unit radial derivative for (6) in output angular order n, where x is the wave number of the cluster of order m. For n ≠ m, the solution of order n with zero value and derivative one at r = 1 is obtained by normalizing

    Iₙ(xr)Jₙ(x) − Jₙ(xr)Iₙ(x).

Consequently

    dₙ(x) = 2x Jₙ(x) Iₙ(x) / Wₙ(x)
          = 4(n+1) jₙ(x) iₙ(x) / Pₙ(x).                               (15)

For the resonant order n = m use (r∂ᵣ + 1)Fₘ instead. Its radial derivative at 1 is 1, its value is zero and its inner product with Fₘ in measure r dr is zero by parts. The forcing is a multiple of Fₘ, as required by (6). Commuting Δ with r∂ᵣ gives

    dₘ(x) = Kₘ(x) + 3.                                                  (16)

For a Fourier polynomial h, integration by parts in Aₘ,B(E) leaves just the integral of ΔE times hY on the circle. The bulk term pairs a cluster function with E and vanishes. General smooth h follows by approximation in H¹ of the circle and continuity of (6). Thus the radial energy divided by 2π is the sum of d_{|k|}(a)|hₖ|². Multiplication by √2 cos θ and √2 sin θ shifts the indices by ±1, and the two mixed terms cancel on averaging. Define for integers p ≥ 1

    Cₚ = [d_{p−1}(b)+d_{p+1}(b)]/2 − dₚ(a) − G.                        (17)

Combining (10), (11) and (13) with the mass formula of §1 gives

    Ravg / R★ − 1 = 4 ∑_{k ≠ 0} C_{|k|} |hₖ|² + o(L²).                 (18)

Indeed the difference of the normalized averaged shell terms contributes −4G L², since the average of the two Yᵢ² is one. Both the radial and averaged relative shifts are O(σ²), so expanding the quotient only adds O(σ⁴) = o(L²). This is why the normalization and shell terms matter.

## 6. Strict sign, infinite tail and splitting

For p = 2 the resonance in (16) is essential. Rational interval evaluation in check.py gives

    C₂ = [K₁(b)+3+d₃(b)]/2 − d₂(a) − G ∈ (−0.05627,−0.05626).
    4G ∈ (6.3471321,6.3471323).

We now prove Cₚ < −G for every p ≥ 3 and Cₚ → −G. In order n ≥ 2 denote by μₙ the first clamped disk eigenvalue in that sector. It exceeds b⁴ by §1. For x = a,b, dₙ(x) is the minimum radial energy with potential −x⁴ per unit angular squared norm, for value zero and derivative one. The difference of any competitor from the solution in (15) is clamped, with positive definite quadratic form there. At x = 0 the minimizer is

    q(r) = (r^(n+2) − rⁿ)/2,
    Δ(qYₙ) = 2(n+1) rⁿ Yₙ,         Qₙ = ∫₀¹ q² r dr = 1/[4(n+1)(n+2)(n+3)].

Its energy is 2(n+1). Testing with q, and conversely expanding about q, gives

    x⁴ Qₙ ≤ 2(n+1) − dₙ(x) ≤ x⁴ Qₙ / (1 − x⁴/μₙ).                   (19)

Indeed the clamped correction of radial L² norm u costs at least (μₙ−x⁴)u² − 2x⁴√Qₙ u beyond the trial value, by biharmonicity of q. This proves (19) by completing the square. The upper bound tends to zero since μₙ ≥ n⁴ by the angular gradient bound and ∫|∇v|² ≤ ‖v‖₂ ‖Δv‖₂.

The linear sequence 2(n+1) cancels in (17). The loss in the average at b is at least b⁴ Q_{p−1}/2. The loss at a is at most a⁴ Qₚ/(1−1/R★). The former is larger because Q_{p−1} > Qₚ and R★/2 > 1/(1−1/R★). This proves both assertions on the tail. In particular the quadratic form in (18) is continuous on angular L².

The centroid condition gives ⟨(1+h)³ exp(iθ)⟩ = 0, hence |h₁| = O(L²). Its contribution to (18) is negligible. Parseval now gives the asserted lower bound −4C₂ on the averaged deficit divided by L². For the actual second eigenvalue consider any sequence along which the normalized deficit is bounded above. By (12) and the radial shift estimate,

    1 − R/R★ = 4|h₂| + O(σ²).

It follows that |h₂| = O(L²+σ²) = o(L). Thus the entire squared norm, up to o(L²), is in |k| ≥ 3. Applying R ≤ Ravg and (18) proves the lower bound 4G for the actual ratio. This sequence argument allows the two second-cluster eigenvalues to split or coincide.

## 7. Sharpness and closure

For the average take h = t cos(2θ) with t tending to zero. The centroid is fixed by symmetry and convexity holds for small t. Formula (18) gives the stated lower limit. For the ordered second eigenvalue take

    h = cos(pθ)/(2p²),      p = 3,4,5,…

These shapes are convex since r² + 2(r′)² − r r″ > 0, using r ≥ 1−1/(2p²) and |r″| ≤ 1/2. Their centroid is the origin. The projections of T₁,T₂ are independent for large p by §2 and transform as the ordinary two-dimensional rotation through 2π/p. The cluster is invariant under this rotation. It has no real invariant line, so distinct real eigenvalues in it are impossible. Hence Γ₂ = Γ₃ and (18) gives the deficit coefficient −4Cₚ tending to 4G. Finally

    1 − √(R/R★) = (1 − R/R★) / (1 + √(R/R★)),

and R tends to R★ by inclusion and scaling, proving the frequency statement.

All estimates used for the smooth domains have uniform constants for small M. For clarity, arbitrary convex closures with interior admit smooth strictly convex approximants in Hausdorff distance. Convolve the support function on the circle with smooth positive approximate identities and add a positive constant tending to zero. The convolution is a support function by averaging rotated bodies. Its second derivative plus itself is nonnegative, by the supporting-point inequality for the sum of the values at θ ± t compared with twice the value at θ times cos t. Adding the constant makes this strictly positive, so the curve with normal component the resulting support function and tangential component its derivative is smooth and strictly convex.

For a fixed limit containing an origin-centered disk of radius r₀, a Hausdorff error δ gives inclusions by dilates of factors 1 ± δ/r₀ about that origin, by support functions. This proves spectral convergence by the min-max principle and scaling. The centroid converges by integration, and after recentering the same inclusions give uniform radial convergence, hence convergence after mean-radius normalization. Thus the uniform estimates (12) for the lesser shift and (18) pass to the limit, the latter by the bounded coefficients in §6. Equivalently one can approximate each nondisk in a sequence with errors arbitrarily small compared with its positive L² and apply the smooth lower limits. This completes Theorem 1.

## 8. Elongated domains and attainment

Place a diameter on [0,D] on the horizontal axis in the closure. All sections have abscissa in [0,D]. A longest vertical segment in the closure has length s by compactness and approximation from the interior. Write it at abscissa x₀ with endpoints y₋ ≤ 0 ≤ y₊, since the full diameter is present. For 0 < t < 1 the convex hull contains the rectangle

    [t x₀, t x₀ + (1−t)D] × [t y₋,t y₊].

Indeed these are convex combinations of the diameter and the vertical segment. The open rectangle lies in Ω.

For the lower bound use ∫ (Δu)² = ∫ |D²u|² ≥ ∫ uᵧᵧ² and slice vertically, first on compactly supported smooth tests and then by closure. The clamped beam eigenvalue on an interval of length s is κ⁴/s⁴ with κ the first positive solution of cos κ cosh κ = 1. This follows by solving the fourth-order ODE with zero value and slope, using the two left-clamped solutions cosh − cos and sinh − sin at the scaled argument and taking the determinant at the right end. On (0,π/2) the product decreases from 1 since tan exceeds tanh. On [π/2,3π/2] it is nonpositive. Thus κ > 4.7 and Γ₁ ≥ κ⁴/s⁴.

For the upper bound let P(x) = x²(1−x)², Q(x) = (2x−1)P(x) on [0,1]. The ratios of squared first and second derivative norms to squared mass norms are respectively (12,504) for P and (44,3960) for Q by integration. Use P vertically and the span of P,Q horizontally, scaled to the rectangle, extending by zero. Values and first derivatives vanish on the edges. The mass and energy matrices are diagonal by reflection, with the larger quotient from Q horizontally. Hence for l = (1−t)D/s,

    R ≤ [3960/l⁴ + 1056/(lt)² + 504/t⁴] / κ⁴.

The cross term is 2·44·12. Set t = 7/9. For D/s ≥ 9, l ≥ 2 and even substituting 4.7 for κ gives a bound below 4.224. This proves the strict comparison independently of Theorem 1.

Finally normalize a maximizing sequence by fixing the diameter segment [0,1]. The supremum is at least R★, so eventually s > 1/9 by the bound just proved. The closures lie in a fixed compact disk and admit a Hausdorff convergent subsequence, for example by uniform boundedness and equicontinuity of the support functions. The uniform limit is a support function, as seen by taking subsequential limits of supporting points in each direction. The limit contains a rectangle of positive area by the construction with fixed t and convergence along a subsequence of the segment endpoints. Its interior is a convex domain and the spectral convergence in §7 gives attainment there. In particular a violation, if one exists, has a maximizing representative separated from disks and from collapse to a segment.

## 9. An inscribed ellipse test and all ellipses

Suppose Ω contains an ellipse of semiaxes A ≥ B₀ > 0. Let s be the maximum chord length of Ω parallel to the short axis, with any choice of axis for a circle. Set

    u = (B₀/A)²,     τ = π A B₀ / |Ω|,       F(u) = (5u² + 2u + 1)/8.

The following is a sufficient geometric test for the strict comparison,

    F(u) < max { uτ², (4.7/a)⁴ (B₀/s)⁴ }.                            (20)

In fact the left side divided by the maximum is an upper bound for R/R★.

For Γ₂ use the two trial functions T₀ and the cosine mode T₁ from §1, pulled onto the ellipse by scaling the first coordinate by A and the second by B₀. They are clamped by affine transport and remain in H²₀(Ω) by zero extension. Reflection in the short axis makes the two mass and energy cross terms zero. Their quotients are

    a⁴ (3u² + 2u + 3)/(8 B₀⁴),          b⁴ F(u)/B₀⁴.

To see this, extend the disk modes by zero in H² and use Plancherel. In the transformed energy the radial Fourier weight |ξ|⁴ acquires the factor (u cos²φ + sin²φ)²/B₀⁴, where φ is the angle of ξ. The radial mode has angle-independent Fourier transform. The cosine mode has angular factor cos φ, by rotating the integration variable through φ and using the oddness of the sine term. Thus take the angular average of the new factor with weights 1 and 2 cos²φ. The averages of cos²φ, cos⁴φ and cos⁶φ are 1/2, 3/8 and 5/16, giving the displayed values. The first quotient is less than the second since 3u² + 2u + 3 ≤ 3(5u²+2u+1) and R★ > 3.

For Γ₁ the planar clamped Rayleigh inequality [3, (2.30)] gives the lower bound a⁴π²/|Ω|² = a⁴ uτ²/B₀⁴. Smooth convex approximation as in §7 suffices here. Independently the slicing argument of §8 gives Γ₁ ≥ κ⁴/s⁴. This proves (20) and the stated bound.

For Ω equal to the ellipse, τ = 1 and s = 2B₀. When 1/5 < u < 1 we have F(u) − u = (5u−1)(u−1)/8 < 0. When 0 < u ≤ 1/5, F(u) ≤ 1/5 < (4.7/a)⁴/16 since a < 3.2. This proves strict comparison for every noncircular ellipse. A disk gives equality.

## 10. All rectangles

Scale the short side to one and the long side to 1/√u for 0 < u ≤ 1. The trials in §8 on the whole rectangle give

    Γ₂ ≤ 3960u² + 1056u + 504.

For completeness we prove a coarse square bound. The reduction to a beam under tension is related to the rectangle estimate recalled in [4, Lemma 3.2]. We use only rational sums and the elementary bound π > 3.14 here.

Set c = 379/50. For every clamped f on (0,1),

    ∫ (|f″|² + 2π²|f′|²) ≥ cπ⁴ ∫ |f|².                                (21)

Indeed, use normalized sine coefficients aₙ. The derivative series converges absolutely since ∑ n⁴|aₙ|² is finite. Zero endpoint slopes imply ∑_{odd n} n aₙ = 0. In the difference of the two sides of (21) divided by π⁴ the weights are n⁴+2n²−c, positive except at n = 1. By weighted Cauchy–Schwarz the first coefficient is controlled because

    (c−3) ∑_{odd n≥3} n²/(n⁴+2n²−c)
       ≤ (c−3) [∑_{odd 3≤n≤31} n²/(n⁴+2n²−c) + 1/62] < 1.

The tail uses n²/(n⁴+2n²−c) ≤ 1/n² and half the integral of x⁻² from 31 to infinity.

On the unit square, the double sine expansion yields

    ∫ |vₓᵧ|² ≥ π² ∫ (|vₓ|²+|vᵧ|²) − π⁴ ∫ |v|²

because (j²−1)(k²−1) ≥ 0. These identities follow first for smooth compactly supported v by Parseval and then by closure. Combining with (21) on both sets of slices gives Γ₁(square) ≥ 2(c−1)π⁴ > 1279.

Pull the rectangle back to that square, with long direction x. The numerator after cancellation of the constant Jacobian is the integral of

    u² |vₓₓ|² + 2u |vₓᵧ|² + |vᵧᵧ|².

Since u ≥ u², this dominates u² times the square energy plus (1−u²) times the vertical beam energy. By §8 the latter beam constant exceeds 4.7⁴ > 487. Therefore

    Γ₁ ≥ 1279u² + 487(1−u²),        R < 4.32 < R★.

Indeed 4.32 times the lower bound minus the upper bound on Γ₂ is a decreasing quadratic on [0,1], positive even at 1. The argument uses the clamped slope conditions in (21) and does not replace the plate eigenvalues by squared membrane eigenvalues.

## Sources and scope

1. G. Dai, Y. Sun and Y. Zhang, [Counterexamples to the vibrating clamped plate eigenvalue ratio conjecture, v2](https://arxiv.org/pdf/2611.17606v2), §2.2 for the ball modes and p. 33 for Open question 2. Their construction uses internal constraints followed by perforations. The local convex estimate above concerns changes of the outer boundary.
2. [Physics Commons PC-91636](https://openrsi.foundation/openrsi-physics/commons/p/PC-091636/) and [proposal #15988](https://github.com/OpenRSI-Foundation/physics-commons/issues/15988) for the formulation and verification standard.
3. M. S. Ashbaugh, [Isoperimetric and Universal Inequalities for Eigenvalues](https://arxiv.org/pdf/math/0008087), equation (2.30) and the planar result discussed on pp. 14–15. We invoke the established first-eigenvalue inequality only in §9.
4. D. Buoso and P. Freitas, [Extremal eigenvalues of the Dirichlet biharmonic operator on rectangles](https://arxiv.org/pdf/1908.06483), Lemmas 3.1–3.2 for context on known first-eigenvalue bounds. The weaker square bound used here is derived in §10.

The disk root brackets, scalar signs, polynomial integrals and negative controls are reproducible with check.py. The estimates for general domains and the passage to a nonsmooth boundary are mathematical arguments subject to review.
