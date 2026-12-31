# Local stability with common copies and changing supports

## 1. Result and relation to earlier work

Fix 1/2 < α < 1 and put p = 2α. Write

    F(A) = Σ σⱼ(A)ᵖ,      ⟨A,B⟩ = Tr(A†B),      ‖A‖² = ⟨A,A⟩.

Here † denotes the adjoint. Use the Hilbert–Schmidt inner product, linear in the second slot, including in the tensor product. On the unit sphere, minimizing the entropy in [PC-91640](https://openrsi.foundation/openrsi-physics/commons/p/PC-091640/) is equivalent to minimizing F.

Let Xᵢ be unit local minima in arbitrary complex linear subspaces Vᵢ of finite rectangular matrices, set qᵢ = F(Xᵢ), and put P = X₁ ⊗ X₂. A left copy of X in its space V is a matrix A ∈ V with

    X†A = 0,       A†A = X†X.

A right copy satisfies AX† = 0 and AA† = XX†. Write L and R for the complex spans of the respective copies (zero for an empty set). Every copy has norm one and gives a constant-value normalized line through X.

In singular coordinates let Δ_X H be the block from the right kernel of X to its left kernel. Put

    T_X = V ∩ X⊥,        T⁰_X = {H ∈ T_X : Δ_X H = 0}.

On T⁰_X define b_X by the expansion for real t

    F((X+tH)/√(1+t²‖H‖²)) = F(X) + (p/2)b_X(H)t² + o(t²).          (1)

Section 2 verifies this and gives a formula. The zero set of this real quadratic form may contain directions with no quadratic growth, even if their values are strictly increasing.

**Theorem.** Suppose for one factor, say the second, all H ∈ T⁰_X₂ with b_X₂(H) = 0 belong to L₂. Alternatively suppose they all belong to R₂. Then P is a local minimum in the full tensor product. The first factor can be any local minimum, including a singular minimum with arbitrarily flat directions.

In the left case put D = ℂX₂ ⊕ L₂ and E = V₂ ∩ D⊥. Every nearby unit Z can be written uniquely by orthogonal projection as

    Z = (Z₀ + W) / √(1+‖W‖²),   Z₀ ∈ V₁ ⊗ D,   ‖Z₀‖ = 1,   W ∈ V₁ ⊗ E.

For some c > 0 throughout a neighborhood,

    F(Z) ≥ F(Z₀) + c ‖W‖² ≥ q₁q₂ + c ‖W‖².                        (2)

There is a sharp limiting coefficient in this estimate (§4). Section 5 gives a quantitative bound within V₁ ⊗ D and characterizes **all** nearby equality points. In particular entangled equality points are allowed. Transposing both spaces proves the right case, with row and column roles exchanged.

**Prior results.** [Yang and Gour](https://arxiv.org/pdf/2612.06433v1), Theorems 11 and 15, prove stability for invertible representatives or for two minima with quadratic growth. [Soga, submission #16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156), [fixed materials](https://github.com/gawakkyu0603-bit/physics/tree/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640), proves stability when no side has copies in both factors, and also when both spaces preserve the same side of the support (main proof and rectangular appendix, respectively). We use the moving-base estimate and mixed equality analysis appearing there and include derivations for clarity. We claim no novelty for those facts, the no-common-copy conclusion or its projectively strict corollary.

The addition is a criterion with **common copies, no fixed-support hypothesis on either space, and a condition on only one factor**. We expand at an entire subspace of joint inputs. Their first variation vanishes exactly in the complement even when their ranks change. The mixed kernel at P may be nontrivial. The example in §6 has varying supports on both sides of both factors, common copies, and an additional non-copy flat direction in the unrestricted factor. Neither sufficient condition of #16156 applies. Conversely that submission's rectangular theorem permits additional flat directions in both factors. The results are complementary.

## 2. Curvature along a moving sequence

In singular coordinates J(A) replaces each singular value s by s^(p−1), including zero, keeping the singular vectors. Write

    Dₚ(A,H) = F(A+H) − F(A) − p Re⟨J(A),H⟩.

The derivative follows by applying the trace derivative for f(x) = |x|ᵖ to the Hermitian dilation

    Â = [ 0  A  ] ,      F(A) = Tr f(Â) / 2.
        [ A† 0  ]

Indeed the formula for polynomials follows by cyclicity of trace. On compact spectral intervals approximate f′ uniformly by polynomials and integrate, giving uniform convergence of functions and derivatives on bounded matrix sets. Thus stationarity at a factor gives ⟨J(X),H⟩ = 0 on T_X by testing H and iH. Square zero padding preserves all the matrix spaces isometrically and may be used for these calculations.

In singular coordinates X = diag(sᵢ), let H = (Y+Y†)/2, K = (Y−Y†)/(2i). For s,t > 0 put

    m(s,t) = (s^(p−1) − t^(p−1))/(s−t),    m(s,s) = (p−1)s^(p−2),
    a(s,t) = (s^(p−1) + t^(p−1))/(s+t),
    g = (a+m)/2,     e = (a−m)/2.

With just one argument positive, say s, put m = a = g = s^(p−2), e = 0. Set all four weights at (0,0) to zero. Define

    Q_X(Y) = Σᵢⱼ [m(sᵢ,sⱼ)|Hᵢⱼ|² + a(sᵢ,sⱼ)|Kᵢⱼ|²]
           = G_X(Y) − Re C_X(Y),
    G_X(Y) = Σᵢⱼ g(sᵢ,sⱼ)|Yᵢⱼ|²,      C_X(Y) = Σᵢⱼ e(sᵢ,sⱼ) Yᵢⱼ Yⱼᵢ,
    b_X(Y) = Q_X(Y) − F(X) ‖Y‖²  for unit X.

These are the coefficients of Yang and Gour, §II.B and §IV.B. The following moving-base bound is also in #16156, proof §1 and lower.md. We give a direct proof by comparing the two moving eigenspaces.

If Aₙ → X, εₙ ↓ 0 and Yₙ → Y, then

    liminf Dₚ(Aₙ, εₙYₙ)/εₙ² ≥ (p/2) Q_X(Y)      if Δ_X Y = 0,       (3)

and the quotient tends to +∞ otherwise. For fixed Aₙ = X and Yₙ = Y with Δ_X Y = 0, equality holds as a limit.

Indeed let f(x) = |x|ᵖ. For each n use eigenpairs (λᵢ,uᵢ) of the dilation of Aₙ and (νⱼ,vⱼ) of the dilation of Aₙ+εₙYₙ. Write d(b,a) = f(b)−f(a)−f′(a)(b−a). Expanding traces gives

    2 Dₚ(Aₙ,εₙYₙ) = Σᵢⱼ d(νⱼ,λᵢ) |⟨uᵢ,vⱼ⟩|²,
    (νⱼ−λᵢ) ⟨uᵢ,vⱼ⟩ = εₙ ⟨uᵢ,Ŷₙ vⱼ⟩,

where Ŷₙ is the Hermitian dilation of Yₙ. Pass to converging eigenbases along a subsequence realizing the lower limit. The coefficient d(b,a)/(b−a)² extends continuously at equal nonzero arguments by f″(a)/2. It diverges at (0,0) off the diagonal, since on the interval between a and b the second derivative is at least p(p−1) max(|a|,|b|)^(p−2) almost everywhere and f′ is absolutely continuous there. At exactly equal eigenvalues the corresponding matrix element of Ŷₙ vanishes.

If the kernel-to-kernel compression of Ŷ is nonzero, some such limiting matrix element with both eigenvalues tending to zero is nonzero. This is exactly the case Δ_X Y ≠ 0. Otherwise discard the nonnegative terms with both eigenvalues tending to zero. For each remaining pair of limiting eigenspaces the sum of squared entries is the squared Hilbert–Schmidt norm of the corresponding compression, independent of the two bases. Swapping the eigenspaces preserves that norm by Hermiticity. Thus one can replace the coefficient by its symmetrization

    [f′(b)−f′(a)] / [2(b−a)].

In the plus and minus basis of the dilation of diagonal X the diagonal blocks of Ŷ are H and −H, and the off-diagonal blocks are −iK and iK. The symmetrized coefficients are pm/2 for equal signs and pa/2 for opposite signs, including the single-zero case. Counting both copies and dividing by two gives (3).

For the fixed ray the discarded terms are o(εₙ²). Indeed if S is the positive block of X, the Schur complement after eliminating S+εₙY₁₁ is −εₙ² Y₂₁(S+εₙY₁₁)⁻¹Y₁₂. Setting that complement to zero changes the matrix by O(εₙ²) and gives rank equal to rank X. Hence all small singular values are O(εₙ²) and d(ν,0) = |ν|ᵖ = O(εₙ^(2p)). This is where p > 1 matters.

For any unit local minimum X in V, stationarity and fixed-ray equality now imply b_X ≥ 0 on

    T⁰_X = {Y ∈ V ∩ X⊥ : Δ_X Y = 0}.

Indeed divide F(X+tY) by (1+t²‖Y‖²)^(p/2). The coefficient of t² is (p/2)b_X(Y). Testing all phases in this complex space gives

    D_X(Y) := G_X(Y) − F(X)‖Y‖² ≥ |C_X(Y)|.                       (4)

Here D_X is a Hermitian quadratic form, distinct from the two-argument remainder Dₚ. Its null space is a complex subspace. Equation (1) follows from the fixed-ray equality.

## 3. The mixed kernel used below

We recall the equality argument of Soga, #16156, main proof §2, retaining the whole linear subspace of possible slices. Put M = T_X₁ ⊗ T_X₂. We need the following statement for Y ∈ M with Δ_P Y = 0.

    b_P(Y) ≥ 0, with equality precisely on (L₁ ⊗ L₂) ⊕ (R₁ ⊗ R₂).    (5)

Use singular coordinates in each factor, and denote the positive blocks by S and T. We use the scalar comparison of [Yang and Gour, Lemma 6](https://arxiv.org/pdf/2612.06433v1). For s,u,t,v > 0 it says

    m(st,uv) ≥ g(s,u)g(t,v) − e(s,u)e(t,v),
    a(st,uv) > g(s,u)g(t,v) + e(s,u)e(t,v).                         (6)

For completeness, set β = p−1 and write (s,u) = h(exp x, exp(−x)), (t,v) = k(exp y, exp(−y)). After removing the homogeneous factors the two weights m,a are M(x) = sinh(βx)/sinh x and A(x) = cosh(βx)/cosh x with continuous values at zero. The two gaps in (6), divided by (hk)^(p−2), are respectively

    sinh²(x−y) [M(x−y)−M(x+y)] / [sinh(2x) sinh(2y)],
    cosh(x−y) [A(x)A(y)−M(x)M(y)] / [2 cosh(x+y)].

These identities follow by the addition formulas (take limits at zero). For x > 0, tanh(βx) > β tanh x by strict concavity, so (log M)′ = β coth(βx) − coth x < 0. Evenness of M gives the first sign, and 0 < M < A gives the second. If st > 0 and uv = 0, both comparisons reduce to

    (st)^(p−2) ≥ g(s,u)g(t,v).

Equality holds precisely when u = v = 0, since for s > 0,

    g(s,u) = s^(p−2) [1−(u/s)ᵖ]/[1−(u/s)²] < s^(p−2)   for u > 0

with ratio p/2 at u = s. The reversed case is identical.

Let Y ∈ M with Δ_P Y = 0. Then Y belongs to T⁰_X₁ ⊗ T⁰_X₂. Indeed taking the first factor's kernel block with all indices in the second factor unrestricted already selects entries of the product kernel block. This gives (Δ_X₁ ⊗ I)Y = 0 and likewise for the second factor. Intersect the two kernels in M, for example by choosing bases adapted to each kernel.

Use orthonormal complex bases in these two restricted tangent spaces. Write Gᵢ,Dᵢ as the Hermitian matrices of (4) and Zᵢ as the symmetric matrix of C_Xᵢ. For a tensor coefficient vector y,

    |yᵀ (Z₁ ⊗ Z₂) y| ≤ y† (D₁ ⊗ D₂) y.                             (7)

Here Dᵢ = Gᵢ−qᵢ I. To see (7), first use Dᵢ+εI as the metric. After whitening each metric the symmetric matrix for the bilinear form has operator norm at most one. Indeed the diagonal bound |B(x,x)| ≤ ‖x‖² implies |B(u,v)| ≤ 1 for unit u,v by subtracting its evaluations at u+v and u−v and dividing by four. The tensor of contractions is a contraction. Undo the changes of variables and let ε decrease to zero. This is the semidefinite comparison of Yang and Gour, Lemma 7.

Pair entries with their transposes in Q_P. On the Hermitian and skew parts the comparison weights on the right of (6) give exactly the two forms G₁ ⊗ G₂ and −Re(Z₁ ⊗ Z₂) evaluated as in (7). Pairs entirely in the product kernel vanish. Thus

    b_P(Y) = y† (G₁ ⊗ G₂) y − Re[yᵀ(Z₁ ⊗ Z₂)y] − q₁q₂‖y‖² + R(Y)
           ≥ y† (q₁ I ⊗ D₂ + q₂ D₁ ⊗ I) y + R(Y) ≥ 0,             (8)

where R is the sum of the two comparison gaps times the squared moduli of the entries of H and K, respectively. In particular it has no negative terms.

Suppose there is equality at zero. Then y ∈ ker D₁ ⊗ ker D₂ and R(Y) = 0. On the positive-positive product block K vanishes by strictness in (6), so that block is Hermitian. The bilinear term in (7) is zero. In entry coordinates it is the sum of e(s,u)e(t,v) times an entry and its transpose multiplied together. Only the positive-positive block contributes, with strictly positive weights since 0 < m < a there. Hence it is a sum of absolute squares with positive weights on that block, which must vanish as well. On the remaining pairs the single-zero equality condition above permits only the following blocks (each side is taken relative to its own factor).

    (kernel rows, support columns) ⊗ (kernel rows, support columns)
    (support rows, kernel columns) ⊗ (support rows, kernel columns).

These are pure block conditions in both factors. Contracting on an individual entry of the other factor isolates one such block and leaves a vector in ker Dᵢ. We identify these slices next.

For a nonzero pure kernel-row slice B in ker D_X, put R₀ = X†X on its positive support. Then B†B is supported there and

    Tr[R₀^(p/2−1) B†B] = F(X) ‖B‖².

The normalized matrix X+tB has column Gram matrix on that support equal to

    (R₀+t² B†B)/(1+t²‖B‖²).

Along this line segment the trace of the p/2 power has zero initial derivative by the displayed identity. Here the line parameter is t²‖B‖²/(1+t²‖B‖²). The trace power is strictly concave on positive definite matrices. In an eigenbasis its second derivative along any nonzero Hermitian direction is a sum of absolute squares with strictly negative coefficients, the divided differences of the strictly decreasing derivative of x^(p/2) (at equal arguments use the negative value of the second derivative). This trace formula follows also by the eigenbasis overlap calculation of §2 on a positive interval. Thus a nonconstant segment would strictly decrease F for small t, impossible. It follows that B†B = ‖B‖² X†X. Conversely each left copy gives such a slice in ker D_X by (4), and the adjoint argument gives the right copies.

Consequently the whole pure kernel-row part of ker D_X is L, and its pure kernel-column part is R. The slicing argument puts Y in (5) by intersecting the two factor conditions on each block. Conversely all vectors of (5) have zero curvature by the identity in (8) because the gaps vanish there, the D terms vanish, and (7) applies. This proves the kernel characterization.

## 4. Exact first variation along the whole copy subspace

We prove the left case. Set A₀ = X₂, complete this by an orthonormal basis A₁,…,A_d of L₂ and use D and E as in §1. Then

    Aᵢ†Aⱼ = δᵢⱼ X₂†X₂,         ⟨J(Aᵢ),B⟩ = 0   (B ∈ E).          (9)

The first identity follows by complex polarization of the Gram identity on L₂ proved in §3, and by the defining orthogonality to X₂. For the second identity, every unit point of D near X₂ has the same value and is itself a local minimum. On D's unit sphere J acts by a fixed right multiplier, the power (p−2)/2 of X₂†X₂ on its support and zero on its kernel. Apply stationarity against B to normalized A₀+tAᵢ and to A₀, then subtract after rescaling. This proves (9) even when Aᵢ is far from X₂.

First consider a unit Z₀ = Σᵢ Uᵢ ⊗ Aᵢ in V₁ ⊗ D near P. Here U₀ → X₁ and Uᵢ → 0 for i > 0. Its column Gram matrix is

    Z₀†Z₀ = G ⊗ (X₂†X₂),       G = Σᵢ Uᵢ†Uᵢ,       Tr G = 1.

Average the column Gram matrices of U₀ + Σᵢ₌₁ᵈ εᵢ Uᵢ over independent uniform signs. Their mean is G. Each signed sum is near X₁ and nonzero for sufficiently close Z₀. Normalizing each Gram matrix to trace one and weighting by its original trace times the sign probability expresses G as a convex combination. Trace-power concavity gives Tr G^(p/2) ≥ q₁, hence F(Z₀) ≥ q₁q₂. Moreover, with the power of G again zero on its kernel,

    J(Z₀) = Σᵢ (Uᵢ G^((p−2)/2)) ⊗ J(Aᵢ).

The identity follows directly from the spectral decomposition of the product Gram matrix. By (9) the derivative at Z₀ vanishes on all of V₁ ⊗ E. This step requires no orthogonality of the output ranges of E to those of D.

Next, b_P is strictly positive on nonzero Y ∈ V₁ ⊗ E with Δ_P Y = 0. Indeed write Y = X₁ ⊗ H + Yₘ by projecting the first factor onto X₁ and its orthogonal complement. Slicing the second kernel block gives Δ_X₂ H = 0. The first summand therefore has zero product kernel block, as does the mixed remainder Yₘ ∈ T_X₁ ⊗ E. We have

    b_P(Y) = q₁ b_X₂(H) + b_P(Yₘ).                                  (10)

For clarity, the two quadratic forms G_P and C_P on X₁ ⊗ H reduce to q₁ times the corresponding factor forms by homogeneity of their weights of degree p−2. In a cross term against a simple mixed tensor A ⊗ B, the first pair of indices must be diagonal in the positive support of X₁. The first sum then contains Σ sᵢ^(p−1) Aᵢᵢ or its conjugate, zero by stationarity for A ∈ T_X₁. The norm cross term vanishes by orthogonality. This proves (10) by linearity of the polarized forms. Its first term is strictly positive if H ≠ 0 by hypothesis. The second is strictly positive if Yₘ ≠ 0 by (5), since E is orthogonal to L₂ and the hypothesis forces R₂ = 0. Indeed every right copy has b_X₂ = 0 by its constant normalized line and is orthogonal to the entire left-copy block.

Finally write any nearby unit input by orthogonal projection as

    (Z₀+W) / √(1+‖W‖²),       W ∈ V₁ ⊗ E,

with Z₀ unit as above and W → 0. For nonzero W the first variation in this direction at Z₀ is zero. In particular the exact normalized increase divided by ‖W‖² is

    [ Dₚ(Z₀,W)/‖W‖² − F(Z₀) ((1+‖W‖²)^(p/2)−1)/‖W‖² ] / (1+‖W‖²)^(p/2).

By (3), compactness of the unit directions and (10), the lower limit of the increase over F(Z₀), divided by ‖W‖², is strictly positive (possibly infinite). Indeed a finite limiting quotient along a convergent direction Y requires Δ_P Y = 0 and is at least (p/2)b_P(Y), since F(Z₀) → q₁q₂. When the complement is zero the first step alone suffices. This proves (2). Transposing both matrix spaces proves the right case. If a factor has complex dimension two then the existence of even one copy makes its span the whole complex tangent space. With no copy the no-common-copy result of Soga applies. Thus either input dimension at most two suffices (dimension one is immediate). In fact, when a two-dimensional factor is spanned by the base and a copy, the elementary averaging step alone proves the conclusion.

More precisely, for nonzero E the lower limit of [F(Z)−F(Z₀)]/‖W‖² in (2) over W ≠ 0 as Z → P is

    (p/2) min { b_P(Y) : Y ∈ V₁ ⊗ E, ‖Y‖ = 1, Δ_P Y = 0 }.          (11)

An empty minimum gives +∞. The lower bound was just proved. For a finite minimum use a minimizing direction, Z₀ = P and W = tY in the fixed-ray formula of §2. The direction is orthogonal to P and stationarity follows from (9). This gives the reverse inequality.

## 5. Quantitative control and all nearby equality points

Write Uᵢ and G as in §4. For 0 ≤ i,j ≤ d define

    Cᵢⱼ = Uᵢ†Uⱼ − ⟨Uᵢ,Uⱼ⟩ G.

There is k > 0 independent of the nearby point such that

    F(Z₀) − q₁q₂ ≥ k Σᵢⱼ ‖Cᵢⱼ‖².                                   (12)

Moreover, under the theorem's left hypothesis, F(Z) = q₁q₂ near P **if and only if** W = 0, every Cᵢⱼ vanishes, and F(U₀/‖U₀‖) = q₁. In particular the Gram matrix of every nonzero vector in the span of the Uᵢ, once normalized, is then G.

To prove this, take finitely many unit vectors h in ℂ^(d+1) with positive weights a_h such that Σ a_h h h† = I, the projectors span all Hermitian matrices over the reals and every h has h₀ ≠ 0. Take the union of orthonormal bases including the standard basis and bases containing (eᵢ+eⱼ)/√2 and (eᵢ+i eⱼ)/√2 for each pair i < j. Give each basis weight equal to the reciprocal of the number of bases. A common generic unitary rotation avoids all the finitely many zero-coordinate conditions and preserves spanning. Such finite families are also used for conditional tests in Soga's rectangular appendix §4. Here they act on the copy coordinates without any inverse output matrix.

Put U(h) = Σ hᵢ Uᵢ, n_h = ‖U(h)‖² and G_h = U(h)†U(h)/n_h. The n_h tend to |h₀|² and are at most one by Cauchy–Schwarz. Each U(h) normalized is close to X₁ up to a phase. We have Σ a_h n_h = 1 and Σ a_h n_h G_h = G. On density matrices the function

    B ↦ Tr B^α + [α(1−α)/2] ‖B‖²

is concave. The scalar function is concave on [0,1] by its second derivative and continuity. For the trace version, take diagonal entries in an eigenbasis of the mean, apply scalar concavity and then apply it again to the spectral mixtures giving each diagonal entry. Hence

    F(Z₀)/q₂ − q₁
       ≥ Σ a_h n_h (Tr G_h^α − q₁)
           + [α(1−α)/2] Σ a_h n_h ‖G_h − G‖².                      (13)

The first sum is nonnegative. In the second, n_h‖G_h−G‖² ≥ ‖Σ conj(hᵢ) hⱼ Cᵢⱼ‖². The map from the array C to these finitely many evaluations is injective since the projectors span (their complex span contains every matrix). In finite dimensions its squared weighted norm dominates a positive constant times Σ ‖Cᵢⱼ‖². This proves (12).

Equality in (2) at the minimum now forces W = 0 and C = 0. Then G is the normalized Gram matrix of U₀, which is nonzero near P, and F(Z₀) = q₂ F(U₀/‖U₀‖). This proves both directions of the characterization. The right case uses transposed matrices throughout.

## 6. A pair beyond both preceding support tests

Let Eᵢⱼ denote a matrix unit in four-by-three matrices. All spans are complex. Fix a > b > 0 with a²+b² = 1. Use

    X₁ = (E₁₁ + E₂₂)/√2,      A₁ = (E₃₁ + E₄₂)/√2,      Y = (E₄₁ + E₁₃)/√2,
    X₂ = aE₁₁ + bE₂₂,         A₂ = aE₃₁ + bE₄₂,         B = (E₁₃ + E₄₃)/√2,
    C = E₃₂,                  V₁ = span(X₁,A₁,Y),       V₂ = span(X₂,A₂,B,C).

Here Aᵢ labels one copy per factor. Each listed basis is orthonormal. Neither space has all column ranges in ran Xᵢ, since Aᵢ has orthogonal range. Neither space has all adjoint ranges in ran Xᵢ†, since Y and B use column three. Moreover both admit rank-three matrices arbitrarily close to their rank-two bases, so both fail the fixed-support tests even after deleting unused coordinates. Neither minimum has quadratic growth, and A₁ ⊗ A₂ is a flat mixed direction.

**Second minimum.** Here T⁰_X₂ = span(A₂,C) since Δ_X₂ B ≠ 0. The regular formula of §2 gives

    b_X₂(uA₂+vC) = |v|² (b^(p−2) − q₂) =: |v|² γ,       γ > 0.

Indeed q₂ is the weighted average of a^(p−2) and b^(p−2) with weights a²,b². The normalized points in span(X₂,A₂) all have the same column Gram matrix and their derivatives along span(B,C) vanish. B is in column three and C pairs a different row with column two. Project a nearby unit point onto the first span and write it as (U+tH)/√(1+t²) with U unit in that span, H unit in span(B,C), and t ≥ 0. Along any sequence with t > 0 tending to zero and U → X₂, take a convergent subsequence of H. By (3) the lower limit of the normalized increase divided by t² is infinite if the limiting B coefficient is nonzero and at least (p/2)γ otherwise. This proves local minimality and the hypothesis of the theorem. The third column of X₂+tB has a component in row four, giving rank three.

**First minimum, with another flat direction.** Use the representative X₁+zA₁+tY for z,t complex near zero. After multiplication by √2 its columns are

    e₁+z e₃+t e₄,     e₂+z e₄,     t e₁.

Set r² = |z|²+|t|² and h = |t| r. Denote the trace-normalized Gram eigenvalues in decreasing order by λ₁,λ₂,λ₃. The two large ones tend to 1/2. The squared moduli of the three-row minors sum to

    |t z|² + |t|⁴ + |t z²|².

Indeed the last column forces row one, leaving the two-row minors of the lower three rows of the first two columns. Thus by the Gram determinant formula and trace normalization, λ₃ is between two positive constant multiples of h². This also proves rank three when t ≠ 0.

The upper two-by-two Gram block before trace normalization differs from (1+|z|²)I by O(h) in norm (the off-diagonal magnitude is |t z|). The coupling to the third column has norm |t|, and the last diagonal is |t|². For either large eigenvalue before normalization, the last coordinate can be eliminated with a denominator bounded away from zero. The resulting correction to the two-by-two block is O(|t|²). Dividing by the trace 2(1+r²) gives λ₁,λ₂ = 1/2 + O(h). Since the sum of their deviations is −λ₃, Taylor expansion at 1/2 yields

    λ₁^α + λ₂^α + λ₃^α − 2^(1−α) = λ₃^α + O(h²).

This is positive for sufficiently small h > 0 since 2α < 2, and vanishes at t = 0. Along z = 0 the growth is of order |t|^(4α), with 4α > 2. Therefore b_X₁(Y) = 0 although Y has a nonzero support-row to kernel-column block and cannot lie in the left-copy span. This factor does not meet the left hypothesis.

**No separate stack.** In either space let H be Y or B, respectively. If the space split as two nonzero summands with U†V = 0 across summands, they would be orthogonal for the Hilbert–Schmidt product and for the form pairing their third columns. This latter form is a positive multiple of the rank-one projection onto H in the given basis. Thus H belongs to one summand. The matrices Xᵢ†H and Aᵢ†H are linearly independent (they are proportional to E₁₃ and respectively E₂₁ or E₂₃ in three-by-three matrices). In the first space the other summand must therefore vanish. In the second, C†B = 0, so the other summand would have to be the line of C. This is impossible because A₂†C ≠ 0.

**Sharp coefficient.** In this example E = span(B,C). A direction in V₁ ⊗ E with zero product kernel block must have zero B coefficient by applying I ⊗ Δ_X₂. It is then U ⊗ C. The entry of Y in row one and column three gives a nonzero product kernel block when tensored with C, whereas X₁ ⊗ C and A₁ ⊗ C have only kernel rows and support columns. Hence U belongs to span(X₁,A₁). For unit U in this span, U†U = X₁†X₁ and the weights on the surviving entries give Q_P(U ⊗ C) = q₁ b^(p−2). Consequently (11) equals (p/2)q₁γ, strictly positive and finite.

This proves stability for the pair with genuine changes in both supports, non-product equality points and a further flat direction. For instance the normalized P+t A₁ ⊗ A₂ has Schmidt rank two for t ≠ 0 and stays at the minimum.

## 7. Scope

Combining this result with #16156, any counterexample needs common copies on a side and in **each** factor a regular zero-curvature direction outside the span of copies on that side. It must evade both common fixed-support tests. The present argument does not decide that remaining case. No conclusion at the endpoints or about global additivity is intended.
