# Strong additivity for qutrit channels that transpose the coherences

This is a partial result for [Physics Commons PC-91635](https://openrsi.foundation/openrsi-physics/commons/p/PC-091635/). All spaces are finite dimensional. Entropies use natural logarithms and the continuous convention at zero. Sections 1–4 give the channel argument and its limitations. Section 5 and the [variational appendix](reduction.md) establish the block inequality it uses. Reference labels refer to the [bibliography](README.md#references).

## 1. The channel and the result

Use indices 1, 2, 3. Take a nonnegative column-stochastic matrix T and complex numbers cᵢⱼ with cⱼᵢ = conjugate(cᵢⱼ) for i ≠ j. Assume

    |cᵢⱼ|² ≤ Tᵢⱼ Tⱼᵢ.

Define Φ by

    Φ(X)ᵢᵢ = Σⱼ Tᵢⱼ Xⱼⱼ
    Φ(X)ᵢⱼ = cᵢⱼ Xⱼᵢ                         (i ≠ j).

In input-output order, its Choi matrix splits into three scalars Tᵢᵢ and three two-dimensional blocks on the ordered pairs (j,i),(i,j) with diagonals Tᵢⱼ,Tⱼᵢ and upper entry cᵢⱼ. The conditions are exactly complete positivity and trace preservation for this form. This is the DUC convention of [SN, Definition 6.3]. Conjugating X by a diagonal unitary U conjugates Φ(X) by U†. Hence a unit vector with squared coordinates p has output spectrum equal to that of A(p) below, irrespective of its phases.

Write r = Tp and define trace-one matrices A and R by

    A(p)ᵢᵢ = R(p)ᵢᵢ = rᵢ
    A(p)ᵢⱼ = cᵢⱼ √(pᵢ pⱼ)                   (i ≠ j)
    R(p)ᵢⱼ = −|cᵢⱼ| √(pᵢ pⱼ)                 (i ≠ j).

Changing c to −|c| preserves the Choi conditions. Thus R is itself an output. Let m(Φ) denote minimum output entropy. By concavity and compactness, m(Φ) = min over the closed probability triangle of S(A(p)).

**Theorem.** For any channel Ψ and any normalized input vector written as a sum of |j⟩ ⊗ xⱼ with pⱼ = ‖xⱼ‖², put uⱼ = xⱼ/√pⱼ whenever pⱼ > 0. For its joint output σ,

    S(σ) ≥ S(R(p)) + Σⱼ pⱼ S(Ψ(|uⱼ⟩⟨uⱼ|)).                    (1)

Consequently Φ is strongly additive, meaning m(Φ ⊗ Ψ) = m(Φ) + m(Ψ) for every Ψ, in each of the following cases.

* **Cycle condition.** c₁₂ c₂₃ c₃₁ is real and nonpositive, including a missing edge.
* **Column condition.** For a column k of T, the two polynomials below are nonnegative on the probability triangle, with a = T[:,k].

      Q(p) = (Σᵢ aᵢ²)(Σᵢ pᵢ)² − Σᵢ rᵢ² − 2 Σ_{i<j} |cᵢⱼ|² pᵢ pⱼ
      D(p) = r₁ r₂ r₃ − Σ_{i<j} r_l |cᵢⱼ|² pᵢ pⱼ
             − 2 |c₁₂ c₂₃ c₃₁| p₁ p₂ p₃ − a₁ a₂ a₃ (Σᵢ pᵢ)³       (2)

  In the sum, l is the remaining index. In this case m(Φ) is exactly the Shannon entropy H(a). Nonnegative monomial coefficients suffice. If a contains a zero, D is automatically nonnegative.

The second case allows any complex phases. It covers **every T with zero diagonal** and the full-rank examples in Section 3. Input and output basis changes preserve the conclusion. The partner need not share any symmetry or have a prescribed number of Kraus operators.

### Proof of (1)

Choose an isometry for Ψ and write Yⱼ for the coefficient matrix of the image of xⱼ, with output along rows and environment along columns. Rectangular matrices are allowed. Then Ψ(|xᵢ⟩⟨xⱼ|) = YᵢYⱼ† and tr(YⱼYⱼ†) = pⱼ.

For each unordered pair {i,j}, choose 0 ≤ bᵢⱼ ≤ Tᵢⱼ and 0 ≤ bⱼᵢ ≤ Tⱼᵢ with bᵢⱼ bⱼᵢ = |cᵢⱼ|². For positive Tᵢⱼ Tⱼᵢ, multiply both T entries by |cᵢⱼ|/√(Tᵢⱼ Tⱼᵢ). Otherwise set both b entries to zero. Put bᵢᵢ = 0.

Construct a block matrix Z with three rows, three columns indexed by pairs and three private columns, one for each row. A pair column {i,j} with i < j has just two permitted entries

    row i       exp(√(−1) arg cᵢⱼ) √bᵢⱼ Yⱼ
    row j                       √bⱼᵢ Yᵢ.

A zero coefficient permits any phase. Private column i has only the row-i entry Wᵢ, the horizontal concatenation over j of √(Tᵢⱼ − bᵢⱼ) Yⱼ. Direct multiplication gives

    (ZZ†)ᵢᵢ = Σⱼ Tᵢⱼ YⱼYⱼ†
    (ZZ†)ᵢⱼ = cᵢⱼ YⱼYᵢ†                      (i ≠ j).

Thus ZZ† = σ, including its off-diagonal blocks. The signed scalar matrix L of Section 5 replaces each nonzero block by its Hilbert–Schmidt norm and gives opposite signs to the two entries of each pair column. Its Gram matrix LLᵀ is exactly R(p). Write S[B] = S(BB†/tr(BB†)) for a nonzero matrix B. Omit all zero-weight terms. Section 5 gives

    S(σ) ≥ S(R(p)) + Σ_{i≠j} bᵢⱼ pⱼ S[Yⱼ] + Σᵢ ‖Wᵢ‖₂² S[Wᵢ].

By concavity, the last sum is at least Σᵢⱼ (Tᵢⱼ − bᵢⱼ) pⱼ S[Yⱼ]. Column stochasticity now gives (1). No orthogonality of the xⱼ was assumed.

### From (1) to strong additivity

In the cycle case one can conjugate A(p) to R(p) by a diagonal unitary. Fix the phases along a spanning tree of the nonzero edges. A third edge has the required sign because the oriented cyclic product is unchanged. A forest has no compatibility condition. Thus S(R(p)) ≥ m(Φ) everywhere.

For the column case recall the elementary comparison for trace-one positive matrices X,Y of equal size

    S(X) − S(Y) = ∫₀^∞ log(det(tI + X)/det(tI + Y)) dt.         (3)

This follows by integrating each log(t + eigenvalue) to a finite cutoff. The constant and linear trace terms cancel at infinity. A zero eigenvalue gives only an integrable log at zero. For size three the coefficients of t³ and t² are both one. The other two coefficients are (1 − tr X²)/2 and det X. With X = R(p), Y = diag(a) their differences are Q(p)/2 and D(p), respectively. This proves S(R(p)) ≥ H(a). Input |k⟩ attains H(a). Applying (1) with a trivial partner proves m(Φ) = H(a).

In either case (1) bounds all pure inputs below by m(Φ) + m(Ψ). Concavity extends the bound to mixed inputs. A product of single-channel minimizers gives equality. This concludes the theorem subject to Section 5.

## 2. All zero-diagonal transition tables

Assume Tᵢᵢ = 0 throughout. Write M for the largest squared Euclidean norm of a column. Take a column a attaining M. Then a₁a₂a₃ = 0 and D(p) = det R(p) ≥ 0 on the simplex.

For distinct i,j and the remaining index l,

    T[:,i] · T[:,j] + |cᵢⱼ|² ≤ Tₗᵢ Tₗⱼ + Tⱼᵢ Tᵢⱼ ≤ M.

The last bound is Cauchy–Schwarz between the two columns after putting their respective two nontrivial slots in the indicated order. This gives all mixed coefficients of Q. The pure squares follow from the choice of M. Thus (2) applies with no cycle constraint. In particular m(Φ) = minⱼ H(T[:,j]), including deterministic columns. This argument does not assert that a signed compression preserves an arbitrary cyclic phase.

## 3. Full-rank outputs and a sharp example

Take T with diagonal b and all other entries a, where 2a + b = 1 and 0 ≤ b ≤ a. Put d = a − b. Suppose |cᵢⱼ| ≤ d. Then both inequalities (2) hold for every column. Indeed, taking all magnitudes equal to d makes

    R(p) = aI − d vvᵀ,       vᵢ = √pᵢ,

with spectrum (a,a,b). Decreasing any magnitude can only decrease the purity and increase the determinant, as seen directly from (2). Hence m(Φ) = H(a,a,b) for all phases, with strong additivity.

In particular, for 0 ≤ d ≤ 1/2 this includes the transpose-depolarizing map

    W(X) = (1+d) tr(X) I/3 − d Xᵀ.                              (4)

Here a = (1+d)/3, b = (1−2d)/3, cᵢⱼ = −d. The signed lower bound in (1) equals m(W) for every p. For 1/8 < d < 1/2 the following facts hold simultaneously.

* Every pure output is positive definite. The two-dimensional Choi blocks have eigenvalues a ± d. Together with the three b entries this gives Choi rank nine, hence nine Kraus operators are necessary.
* The partial transpose of the Choi matrix restricts on the span of |ii⟩ to a matrix with diagonal b and off-diagonals −d. Its constant eigenvector has eigenvalue b − 2d < 0. This rules out an entanglement-breaking representation, since separable matrices remain positive on partial transpose.
* No choice of input and output unitaries turns (4) into the Schur form in [Wu, (4.1)]. On every off-diagonal matrix unit Eᵢⱼ its transformed output is −d U Eⱼᵢ U† for one fixed unitary U, whereas the Schur form would require a multiple of Eᵢⱼ. For fixed j its nonzero image would have to have two distinct column spaces as i varies.

At d = 1/4 the spectrum is (5/12,5/12,1/6). Even reversing all three signs to cᵢⱼ = +1/4 gives a covered channel, now with **positive** cyclic product. The same Choi rank holds and the partial transpose has a principal minor (1/6)² − (1/4)² = −5/144. Every output still has smallest eigenvalue at least b, since the absolute values of the off-diagonals of A agree with those of R and the quadratic form on a vector is bounded below by that of R on its componentwise moduli. These examples go beyond the two rank conditions in [ZW]. None is a violation of additivity.

## 4. A genuine limitation of the comparison

Set all Tᵢⱼ = 1/3 and all cᵢⱼ = +1/3 for i ≠ j. The Choi test passes. Write p₀ = (1/3,1/3,1/3). At each p, A(p) has purity at most that of R(p₀), because Σ_{i<j} pᵢpⱼ ≤ 1/3. But

    det(3A(p)) = 1 − Σ_{i<j} pᵢpⱼ + 2p₁p₂p₃ ≥ 2/3
    det(3R(p₀)) = 16/27.

The strict comparison in (3) gives S(A(p)) > S(R(p₀)) for every p. By compactness even m(Φ) exceeds S(R(p₀)). Thus the scalar term of (1) alone cannot always supply m(Φ). A failed comparison gives no channel counterexample. General channels, and even the full DUC class, remain undecided by this argument.

## 5. Entropy compression with three extra columns

Let Z have the block support used above. In the array below a dot denotes zero. Each letter denotes a freely varying matrix, with compatible dimensions.

    A  B  .  U  .  .
    C  .  D  .  V  .
    .  E  F  .  .  W

Pad blocks by zero rows and columns to a common square order, consistently within each block row and block column. This changes no nonzero singular values. For ‖Z‖₂ = 1 we prove

    S[Z] ≥ S[L] + Σₑ ‖Zₑ‖₂² S[Zₑ],                              (5)

where e runs over the nine positions and L is the signed matrix in Section 1. The six-position version is [ZW, Lemma S3]. Dropping the new columns would lose the diagonal terms from the channel. We give both required extensions. The [appendix](reduction.md) treats the variational step.

### 5.1 From a linear cost to prescribed norms

Use φ(x) = x log x, g(X) = tr φ(X), G(B) = g(BB†). For nonnegative masses sₑ let L(s) be signed as above with entries of magnitude √sₑ and put

    R = L(s)L(s)ᵀ,       F(s) = g(R) − Σₑ φ(sₑ).

The R in this section need not have unit trace. Among all scalar matrices with these moduli, L maximizes G. The diagonal of the Gram matrix and all off-diagonal moduli are fixed, since each row pair shares exactly one column. The negative signs minimize its determinant by the cyclic term. Equation (3), which also holds for the difference of −g at any common trace, proves the assertion.

The next subsection proves that F is concave. It is continuous and homogeneous of degree one. At any strictly positive s there is a supporting linear upper bound γ·q for F(q), exact at s. Indeed, apply the tangent bound and use homogeneity to cancel the constant. Thus for any scalar tuple z on the array,

    G(array(z)) − Σₑ G(zₑ) − Σₑ γₑ |zₑ|² ≤ 0.

The [scalar reduction](reduction.md) gives the same inequality for matrix blocks with squared Hilbert–Schmidt norms in the cost. Take sₑ = ‖Zₑ‖₂². Use G(Zₑ) = φ(sₑ) − sₑ S[Zₑ] to obtain (5). A limit of normalized tuples with all masses positive handles the boundary.

### 5.2 Concavity with the private columns

We extend the column estimate of [ZW, Section S2.3, (S10)–(S16)]. The private columns have variable weights, so their radial derivatives must enter the estimate. Work first with positive masses along any affine line. R is positive definite due to the three private columns. Use real symmetric matrices for variations of R. Write

    R = Σⱼ wⱼ vⱼ vⱼᵀ,     ‖vⱼ‖ = 1,     wⱼ′ = wⱼ tⱼ,

where j runs through **all six columns**. For pair column j on coordinates i,k, choose a perpendicular unit vector nⱼ in that plane and set

    vⱼ′ = ηⱼ nⱼ/2,      uⱼ = 2 |vⱼᵢ vⱼₖ|,      κⱼ = −(log R)ᵢₖ.

For private columns the vⱼ are fixed. We have κⱼ > 0 by the positive off-diagonal entries of (R + tI)⁻¹ for t ≥ 0, seen by cofactors, and the integral formula for log.

Let ℒ denote the derivative of log at R and Ω its inverse. In an orthonormal eigenbasis they multiply entry i,k by 1/m and m respectively, where m is the logarithmic mean of the two eigenvalues, continuously extended on the diagonal. They preserve the real symmetric and skew-symmetric subspaces. For H real symmetric the needed bound is

    Σ_all wⱼ(vⱼᵀHvⱼ)² + Σ_pairs wⱼ uⱼ/(uⱼ+κⱼ) (nⱼᵀHvⱼ)²
        ≤ tr H Ω(H).                                           (6)

To verify it, on real skew-symmetric matrices use the inner product ⟨X,Y⟩ = tr(XᵀY)/2. Vary each upper off-diagonal entry Rᵢₖ by the phase exp(i t Bᵢₖ/Rᵢₖ) for a skew-symmetric B, imposing Hermitian symmetry below. This stays positive near zero and cannot increase g by the determinant comparison. The second derivative at zero gives

    ⟨B,ℒ(B)⟩ ≤ Σ_{i<k} κⱼ Bᵢₖ²/|Rᵢₖ|,

with j the corresponding pair. Inverting positive operators gives Ω ≥ diag(|Rᵢₖ|/κⱼ) on this space. Put Z₀ = RH − HR and 𝒯(X) = RX + XR. Comparing entries in the eigenbasis, the logarithmic mean m ≥ √(xy) gives

    tr(RH²) − tr(H Ω(H)) ≤ ⟨Z₀,(𝒯+2Ω)⁻¹ Z₀⟩,

since (x+y−2m)(x+y+2m) ≤ (x−y)².

For each column write hⱼ = Hvⱼ − (vⱼᵀHvⱼ)vⱼ. On the orthogonal complement of vⱼ take Bⱼ equal to the identity for private columns, and for pairs change its eigenvalue along nⱼ to κⱼ/(uⱼ+κⱼ). Define Pⱼ h = vⱼhᵀ − hvⱼᵀ. For the stated inner products Pⱼ†X = −Xvⱼ and

    Z₀ = Σ_all wⱼ Pⱼ hⱼ
    Σ_all wⱼ Pⱼ Bⱼ⁻¹ Pⱼ† = 𝒯 + 2 diag(|Rᵢₖ|/κⱼ) ≤ 𝒯 + 2Ω.

Indeed the identities give 𝒯 using all columns. Each additional projection contributes wⱼuⱼ/κⱼ = 2|Rᵢₖ|/κⱼ on its single skew coordinate. Pair the first equality with (𝒯+2Ω)⁻¹Z₀ and apply weighted Cauchy–Schwarz using the second line. The inverse quadratic form is bounded by Σ_all wⱼ hⱼᵀ Bⱼ hⱼ. Subtracting from tr(RH²) proves (6).

Finally differentiating along the line gives

    F″ = tr(R′ ℒ(R′)) − Σ_all wⱼ tⱼ² − Σ_pairs wⱼ (1+κⱼ/uⱼ) ηⱼ².

Indeed a pair with masses x,y contributes x′²/x + y′²/y = w(t²+η²), and (√(xy))″ = −wη²/(2u). A private mass contributes w t² and no second derivative of R. With H = ℒ(R′),

    tr(R′H) = Σ_all wⱼ tⱼ vⱼᵀHvⱼ + Σ_pairs wⱼ ηⱼ nⱼᵀHvⱼ.

Weighted Cauchy–Schwarz and (6) bound its square by the sum of the two nonnegative costs in F″ times tr(R′H). This last trace is nonnegative, so F″ ≤ 0, also when the trace is zero. Continuity extends concavity to all nonnegative masses. This completes the proof together with the appendix.
