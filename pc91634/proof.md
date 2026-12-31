# A local obstruction to small complex border rank for AME(11,3)

## 1. Statement

Let ψ be a unit vector on eleven qutrits. Write ρ_U for its reduced density operator on U. For any set T of seven sites, let C be the remaining four. Consider the family F(T) consisting of

- the 21 five-element subsets of T, and
- the seven sets C ∪ {i} with i in T.

Define the mean relative excess purity

    Δ(T) = (1/28) ∑_{U in F(T)} [243 Tr(ρ_U²) − 1].

Each term is nonnegative and vanishes exactly at the maximally mixed marginal.

**Theorem.** For every fixed T, the following statements hold.

1. Suppose Δ(T) ≤ 1/4,000,000. Write S_i = T ∖ {i}. For each i in T choose any 274-dimensional space L_i on S_i containing the range of ρ_{S_i}. The intersection of all seven lifted spaces L_i ⊗ ℂ³_i has dimension at most 273.
2. Under the same purity condition, the complex border rank of ψ as a tensor on the seven individual sites of T and the **single** 81-dimensional factor C is at least 275. Equivalently, border rank at most 274 in that grouping forces Δ(T) > 1/4,000,000.

In particular any AME(11,3) would meet this rank lower bound for **every** T, hence also for the eleven separate sites. If the eleven-factor border rank is at most 274, even the mean relative excess purity over all 462 cuts exceeds 1/4,000,000. Indeed the 330 families F(T) cover every five-set exactly 20 times, with 15 internal occurrences and five occurrences of the second kind.

Here border rank at most r means membership in the norm closure of sums of r complex simple tensors, with arbitrary coefficients. The result imposes no restriction on local bases or symmetries. It leaves existence at larger rank open.

The starting point is [Ware's seven-site argument](https://github.com/wareshubham/AME-11-3/blob/6b73df9f0d627a64b1eb7cebf3f09e341532adc0/proofs/product-border-rank-261.md), which gives 261. Here we bound the mutual overlaps of the **enlarged** six-site projections. Entropy of their rank-31 differences from the physical projections rules out the last dimension in the argument. The error estimates allow imperfect marginals.

## 2. How much overlap is necessary?

Use the ordinary trace, natural logarithms and the unnormalized Hilbert–Schmidt norm ‖·‖₂ throughout. All projectors are self-adjoint. They need not commute. Assume the bound on Δ(T) and, for a contradiction, that the intersection in part 1 contains a space of dimension r = 274. Denote the projector onto such a space by W. Let M_i be the projector onto L_i and R_i its lift by the identity on i.

Put N = 3⁷ = 2187. Since W ≤ R_i, the sum of the seven R_i equals 7I on the range of W. On its orthogonal complement the sum has trace 7(3r − r) = 14r. Cauchy–Schwarz on the eigenvalues there gives

    Tr[(∑ R_i)²] ≥ 49r + (14r)²/(N − r).                          (1)

For distinct i,j write B_ij = Tr_j M_i on the five common sites. Contraction of the two missing indices gives

    Tr(R_i R_j) = Tr(B_ij B_ji) ≤ [Tr(B_ij²) + Tr(B_ji²)]/2.

Indeed one may first trace over i, where R_i is the identity on that factor, and then over j. Both B matrices have trace r. Define

    H_ij = (B_ij − I)/2,      E_ij = Tr(H_ij − H_ij²).

In particular Tr H_ij = 31/2 and Tr(B_ij²) = 367 − 4E_ij. H_ij need not be positive. Write ⟨·⟩ for the average over the 42 ordered pairs i ≠ j. Expanding the left side of (1) gives

    49r + (14r)²/(N − r) ≤ 21r + 42(367 − 4⟨E⟩),
    ⟨E⟩ ≤ 2275/7652.                                                (2)

## 3. Physical support and marginal errors

Write e_U = ‖243ρ_U − I‖₂ for a five-set. Direct expansion gives e_U² = 243[243 Tr(ρ_U²) − 1]. Thus

    ∑_{U in F(T)} e_U² ≤ 28 · 243 / 4,000,000 < (1/21)².             (3)

Use e_i for the error on C ∪ {i} and e_ij for that on T ∖ {i,j}. The Schmidt decomposition across S_i and its complement implies that the projector P_i onto the range of ρ_{S_i} has rank 243. In fact each eigenvalue of the scaled complementary marginal differs from one by less than 1/21. Hence

    Z_i = 243ρ_{S_i} − P_i,    Z_i = P_i Z_i P_i,    ‖Z_i‖₂ = e_i,
    243ρ_{S_i} ≥ (20/21) P_i.

Set A_ij = Tr_j P_i and Y_ij = A_ij − I. Tracing the last inequality and using the upper bound (22/21)I on the scaled common marginal shows A_ij ≤ (11/10)I. Also Tr Y_ij = 0.

For any Hermitian matrix V on the common sites, compression by P_i gives

    ‖P_i (V ⊗ I_j) P_i‖₂² ≤ Tr[P_i (V² ⊗ I_j)]
                            = Tr(A_ij V²) ≤ (11/10) ‖V‖₂².

The first inequality discards the nonnegative squared norm of the block from P_i to its orthogonal complement. Pairing against Z_i and taking the supremum over ‖V‖₂ = 1 yields ‖Tr_j Z_i‖₂ ≤ √(11/10) e_i. As Y_ij is the common scaled marginal minus I and minus Tr_j Z_i,

    ‖Y_ij‖₂² ≤ (e_ij + √(11/10) e_i)² ≤ (43/10)(e_ij² + e_i²/3).

Each internal five-set occurs twice, and each e_i occurs six times with weight 1/3. By (3),

    g² := ⟨‖Y‖₂²⟩ ≤ (43/10)(2/42)(28 · 243 / 4,000,000)
                    = 3483/10,000,000.                              (4)

## 4. A lower bound from six reductions of one projector

Since L_i contains the physical range, D_i = M_i − P_i is a rank-31 projector. Put

    X_ij = (Tr_j D_i)/2,      H_ij = X_ij + Y_ij/2,      t = 31/2.

Then X_ij ≥ 0, Tr X_ij = t and X_ij/t is the j-deleted marginal of D_i/31. Write h(X) = −Tr(X log X) with zero contribution at zero. For von Neumann entropy S,

    S(X_ij/t) = log t + h(X_ij)/t.

For each i the six deletions cover each of the six sites of S_i exactly five times. By the quantum Shearer inequality, their entropies sum to at least 5 S(D_i/31) = 5 log 31. See [Berta, Sutter and Walter, Corollary III.1 and Proposition III.2](https://arxiv.org/pdf/1909.02383). Equivalently, expand each deletion entropy in the same site order by the chain rule. Each conditional entropy can only decrease when all earlier sites are included in the conditioning, by strong subadditivity. Each resulting term occurs exactly five times.

Averaging over i yields

    ⟨h(X)⟩ ≥ (31/12) log(64/31) > 93/50.                            (5)

The strict inequality follows from log(64/31) > 2(u + u³/3) > 18/25 for u = 33/95, by the series for log((1+u)/(1−u)).

## 5. An upper bound using the half-integer trace

Let d(x) be the distance from x to the nearer of 0 and 1. For 0 ≤ x ≤ 1 we use

    f(x) := −x log x + (24/5)d(x) − 11x(1−x) ≤ 1/1200.              (6)

Here is an elementary check. For x ≤ 1/128 the function is bounded by x(−log x − 31/5 + 11/128), whose maximum over positive x is exp(−36/5 + 11/128) < 1/1200. For the last comparison the exponential series at 36/5 − 11/128 through degree 13 already exceeds 1200. From 1/128 to 1/22 the derivative of f is decreasing and starts negative since 7 log 2 − 36/5 + 22/128 < 0. On each of [1/22,1/2] and [1/2,1] the second derivative 22 − 1/x is nonnegative in the interior, so only the endpoints matter. At 1/2 the value is (log 2)/2 − 7/20 < 0, and at 1 it is zero. We used log 2 < 7/10, which follows by summing the first four terms of exp(7/10).

Fix a pair and suppress subscripts. Diagonalize X with eigenvalues x_a and let y_a be the diagonal entries of Y in that basis. The inequality M_i ≤ I implies B ≤ 3I, hence H ≤ I and y_a ≤ 2(1 − x_a). For x_a > 1 this gives the separate estimate

    f(x_a) + 11 x_a y_a ≤ −x_a log x_a + (x_a−1)(24/5 − 11x_a) ≤ 0. (7)

Use f as defined in (6) also above one. This step accounts for imperfect physical marginals. No simultaneous diagonalization of X and Y is needed.

Let X₀ retain just the eigenvalues of X at most one, replacing the others by zero. Rounding each eigenvalue of X to the nearer of 0 and 1 gives an integer sum. Since Tr X = 31/2,

    ∑ d(x_a) ≥ 1/2.

Combining (6) and (7) gives

    h(X) + 12/5 − 11 Tr(X − X²) + 11 Tr[(X − X₀)Y] ≤ 243/1200.

Use Tr Y = 0 in the identity

    Tr(X − X²) = E + Tr(XY) + ‖Y‖₂²/4.

The contribution from eigenvalues above one cancels, giving

    h(X) ≤ 11[E + Tr(X₀ Y) + ‖Y‖₂²/4] + 243/1200 − 12/5.           (8)

For s = Tr X₀ ≤ t, the squared norm of X₀ − (s/243)I is at most s − s²/243 ≤ t − t²/243 = 14105/972. Subtracting that scalar part does not change the pairing with Y. By Cauchy–Schwarz and (4),

    ⟨Tr(X₀ Y)⟩ ≤ √(14105/972) g ≤ √(121303/24000000) < 711/10000.

Consequently (2), (4) and (8) imply

    ⟨h(X)⟩ ≤ 11[2275/7652 + 711/10000 + 3483/40000000]
               + 243/1200 − 12/5
            < 93/50.

This contradicts (5), proving part 1. Only the normalized rank-31 projector and its reductions enter the entropy inequality.

## 6. Passing to arbitrary border decompositions

Fix T. Suppose ψ is the limit of sums of at most 274 products across the seven single sites and the grouped factor C. Pad each list to 274 terms with zero coefficients. We may perturb the seven single-site factors so that the 274 restricted products on T, and also on each S_i, are linearly independent in their respective lists. For each one of these eight lists, full column rank holds on a dense open set of the joint factor parameters. A suitable maximal minor is a nonzero polynomial, as witnessed for that list by distinct computational basis strings. The finite intersection is dense. Choose the perturbation separately at each step to change the approximating vector by less than the reciprocal of the step index. This uses continuity for each finite sum and permits unbounded coefficients along the sequence.

The restricted product spans on S_i contain the ranges of the corresponding flattenings. Their lifts all contain the 274-dimensional product span on T. Take a simultaneous convergent subsequence of the eight orthogonal projectors, possible by compactness in fixed dimensions. Ranks stay 274 by continuity of trace and idempotence. Inclusion of the T span in every lift passes to the limit by the projector multiplication identities. So does the identity that each six-site projector fixes the corresponding flattening matrix. The range of that matrix equals the range of the six-site marginal, since the latter is the matrix times its adjoint. This produces precisely the spaces forbidden by part 1.

Grouping four factors together sends an eleven-factor product to a product in this grouping and preserves convergence. This proves part 2 and the stated consequences. No construction or exclusion at higher rank follows from the argument.
