# Sharp 26-outcome bounds for two classes of three-qubit measurements

## 1. Statements and prior input

Work on ℂ⁸ with exact probabilities and no exceptional set. The superscript ᴴ denotes conjugate transpose. A family of positive semidefinite Hermitian forms Aⱼ is **separating** if equality of all xᴴ Aⱼ x and yᴴ Aⱼ y implies y = λx with |λ| = 1, including the case of zero signals. For a POVM the sum is I, so this condition is equivalent to distinguishing all unit vectors modulo phase. For a general family with S = ∑ Aⱼ positive definite, pass to S^(−1/2) Aⱼ S^(−1/2). This is an invertible change of variables. In particular a nonproportional collision x,y becomes a collision of the unit vectors S^(1/2)x and S^(1/2)y divided by their common norm. If S is singular the family misses a nonzero vector and normalization on ℂ⁸ is impossible.

We use the [official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091336/) and [proposal, including its normalization convention](https://github.com/OpenRSI-Foundation/physics-commons/issues/11386). The following upper bounds are prior work.

* **Y.** Use the 26 columns aⱼ from [Huai-Ming Yu, Theorem 1 and Appendix](https://github.com/hmyuuu/OP/blob/95babb686446b780ccc500875c71e22f29051207/problems/pc-091336-three-qubit-26-outcome-tomography/proof.md), reproduced in [yu_frame.json](yu_frame.json) as a list of vectors with integer real and imaginary components. Write Aⱼ = aⱼaⱼᴴ/2⁶⁸. The common scale has no effect after normalization. Yu proves separation by a positive quadratic certificate. [Submission #13539](https://github.com/OpenRSI-Foundation/physics-commons/issues/13539), Theorem A, gives the unrestricted lower bound of 25 since d = 8 is even, α(6) = 2 and every rank-one POVM has at least one rank-one effect. That theorem is used only for context. In particular, the failure of Yu's fixed quadratic certificate on deletion, discussed in his §5, does not imply a collision.
* **K.** Use Jihun Kim's [v2 proof candidate](https://doi.org/10.5281/zenodo.22860179), equations (1)–(2), Theorem 1 and §§7.2–8. With i denoting the imaginary unit, the entries of r(t) in increasing index order are

```text
1 + it + it^5 − it^13,    t^2 + (i/2)t^3 − it^11,
t^4 + it^5 − it^9,        t^6 − it^7,
t^8 + it^9 + it^13,       t^10 + (i/2)t^11,
t^12 + it^13,             t^14.
```

  Take q(t) = 2 conjugate(r(t)), so the intensity is 4|r(t)ᵀx|². The parameters (b,c,s,m,γ) = (0,1,1/2,−1,1) obey 0 < s < 1, m < 0, γ > 0 and c > b²/s. Kim's triangular basis change is invertible, so his sufficiency proof applies to any 26 distinct positive real nodes. We call the nodes 1,…,26 the **fixed K frame**. We use his curve and gaps, and cite his sufficiency result. The lower bounds below have their own proof.

**Theorem 1 (finite designs).** For Y and the fixed K frame, each of the 26 single deletions destroys separation. Each of the 325 replacements of two effects by their sum destroys separation as well. These failures persist on an open neighborhood of each frame. In particular, for either normalized POVM every strict deterministic coarse-graining fails, even when the merged effects may have higher rank.

**Theorem 2 (operator span).** In the real span of the 26 Y effects, all nonzero positive rank-one matrices lie on the 26 generating rays. Every family of at most 25 positive rank-one matrices in this span fails to separate. The same impossibility holds in every sufficiently nearby real 26-plane in Herm(8). The result transfers under any fixed invertible congruence, in particular to the normalized span. The minimum is 26 for separating rank-one forms in the original span and for rank-one POVMs in the normalized span. We do not require the original span to contain the identity.

**Theorem 3 (sampling).** Let 0 < t₁ < … < t₂₅. Either one of the following conditions suffices for failure of separation by K.

1. t₁ ≥ 32.
2. tⱼ ≥ 6j for every j from 1 through 25.

Thus 26 is sharp in either sampling regime, with the same conditions extended to 26 nodes. Fewer nodes in the regime can be padded at the upper end. Nonzero rescalings of individual vectors are harmless. The lower bound includes ordered interval measurements as in §6.

These results address restricted routes to 25. They leave the unrestricted minimum at 25 or 26. In particular the 25-node theorem does not cover the entire five-parameter family.

## 2. Exact local lifting

For a pair z = (x,y) use real coordinates (Re x, Im x, Re y, Im y), in four blocks of size eight. Write

    F_A(z)ⱼ = (xᴴ Aⱼ x − yᴴ Aⱼ y)/2.

For K we will also use the vector F_K of coefficients of (|r(t)ᵀx|² − |r(t)ᵀy|²)/2. Its coordinates are indexed by the increasing list

    E = {0,…,28} ∖ {1,5,13} = (d₀,…,d₂₅).

Direct multiplication gives zeros at the three gaps for every pair. The intensity difference at q(t) equals eight times the polynomial with coefficients F_K. All norms below are Euclidean on vectors, with the Frobenius norm denoted by a subscript F on matrices. It bounds the induced Euclidean operator norm.

For a homogeneous quadratic vector F on ℝ³², write J = DF(z). The identity

    F(z + Wv) = F(z) + JWv + F(Wv)

is exact. In the finite checks we solve F = c with m = 25 or 26 output coordinates. The verifier establishes

    ‖z‖ < 16,      ‖x ∧ y‖ > 1/4,
    ‖F(z) − c‖∞ < 2^(−100),
    ‖W‖F < 2^30,   ‖JW − I_m‖F < 1/4.

Here the complex wedge norm squared is ‖x‖²‖y‖² − |xᴴy|². In both applications ‖F(v)‖ ≤ 256‖v‖². Indeed each scaled Y effect has norm below 2, a merged one below 4. For K, each 16-by-16 real coefficient matrix of |rᵀx|² has Frobenius norm at most 32, checked in the code. Taking half the difference and then the norm over at most 26 outputs gives the stated slack bound.

On the closed ball ‖v‖ ≤ ρ = 2^(−80), the continuous map

    v ↦ c − F(z) + (I_m − JW)v − F(Wv)

has norm at most 6·2^(−100) + ρ/4 + 256·2^60 ρ² < ρ. Brouwer's fixed point theorem yields a solution z + Wv. Its displacement is at most 2^(−50), so the change in wedge norm is bounded by 32·2^(−50) + 2^(−100) < 1/4. The two signals are nonproportional. This argument needs no assumption about the convergence of a numerical search.

## 3. Applying the finite certificates

### Yu

A record (i,j,Z) in [yu.json](yu.json) uses **zero-based** indices with i ≤ j. On the diagonal remove i. Off the diagonal replace effect i by Aᵢ + Aⱼ and remove j. The point z = Z / 2^120 meets §2 for the resulting F_A and target zero. The rank-one formula in the code uses Re(aᴴx) and Im(aᴴx) directly. All 25 simultaneous equations are imposed.

The array has a symmetry T(u,v) = (−conjugate(v), conjugate(u)) on ℂ⁴ ⊕ ℂ⁴. T is antiunitary, T² = −I, and aⱼ₊₁₃ = Taⱼ on the first half. Thus T exchanges the halves at the level of intensities. Applying T to both signals transfers a collision to the partner deletion or merger. The 182 records cover 13 deletion representatives and 169 merger representatives. The verifier checks the exact union of their orbits.

### Kim

Let V have rows (t^d) for d in E and t = 1,…,26. Put Lᵢ = V⁻¹eᵢ. These columns are computed over the rationals and checked by evaluation. For deletion i take u = Lᵢ. For merging i and j take u = Lᵢ − Lⱼ. Divide u by its first entry of maximal absolute value, retaining that entry's sign, to get c. The 351 records in [kim.json](kim.json) use the same indexing and scale as above, now with F_K = c. Consequently the differences of the original intensities are supported on the deleted index, or on the two merged indices with opposite values. This supplies the required collisions.

### Stability and interpretation

The inequalities in the ball argument are strict. With fixed z,W they remain valid for sufficiently small changes in the equations, allowing a small increase of the quadratic bound. This directly proves persistence for Y. For K, perturbations of an arbitrary 26-vector frame need not be polynomial. Instead take the vector of all 26 half-intensity differences at the perturbed vectors and apply the **fixed** matrix V⁻¹/4. At the reference frame this equals F_K. The same fixed target c still enforces the desired measurement equalities. There are finitely many cases, so the neighborhoods can be intersected.

Any separating frame here still spans after one deletion. Otherwise take a nonzero u perpendicular to the survivors, with nonzero deleted reading, and an independent v perpendicular to the deleted vector. The full frame cannot distinguish u+v and u−v. Consequently the surviving effects can be normalized again. Merging preserves the sum and commutes with normalization. Every strict partition of the original outcomes merges some pair and cannot distinguish the corresponding colliding states. In contrast, observing 25 of 26 probabilities with the original normalization and known unit input recovers the missing probability by subtraction. The deletion theorem concerns a new 25-outcome design.

## 4. Why signed recombination in the Yu span cannot help

For B = ∑ cⱼ Aⱼ with real coefficients, apply the second exterior power, in the standard increasing pair basis. Expansion by two-by-two minors gives

    ∧²B = 2^(−136) ∑_{i<j} cᵢ cⱼ (aᵢ ∧ aⱼ)(aᵢ ∧ aⱼ)ᴴ.

This identity also holds for negative coefficients by direct expansion. Each of the 325 outer products is flattened in row-major order. The [selected 325 columns](columns.json) of the resulting 325-by-784 array have full rank. To verify this, substitute 256 for the imaginary unit in the Gaussian integer entries modulo 65537, since 256² ≡ −1. Conjugation is applied **before** substitution, using −256 in the second factor. Elimination finds 325 unit pivots. A zero Gaussian integer determinant could not have a nonzero image. Thus the matrices are independent even over ℂ.

For rank at most one, every two-by-two minor of B vanishes. Hence cᵢcⱼ = 0 for every pair. This proves both the independence of the Aⱼ (apply to B = 0) and the rank-one assertion. Any 25 rank-one choices use at most 25 generating rays, with possible repetitions, so the deletion result applies. This is stronger than ruling out the deletion of each labeled vector.

For completeness consider small changes of the entire real 26-plane W₀ = span{Aⱼ}. Nearby planes W have bases Bⱼ(W) obtained by orthogonally projecting Aⱼ onto W with the real trace inner product. Use a projective chart near [Aᵢ] in which the coefficient of Bᵢ is 1. The map

    (W, u) ↦ ∧²(Bᵢ(W) + ∑_{j≠i} uⱼ Bⱼ(W))

has injective derivative in u at (W₀,0), since the 25 partial derivatives there are the independent outer products with index i above, with their common scale. Choose 25 real linear functionals giving an invertible square derivative. The implicit function theorem for these 25 components gives at most one rank-one ray in that chart near [Aᵢ] for W close to W₀. Every positive rank-one ray must be in one of these neighborhoods for W sufficiently close. Otherwise trace-one representatives have a subsequence converging to a trace-one rank-one matrix in W₀ outside the neighborhoods, contradicting the classification.

If 25 or fewer rank-one effects in such a W separated, remove repetitions and rescale each remaining effect to the trace of its corresponding Aⱼ. They are close to different original effects. Pad to 25 using unused Aⱼ if needed, even if these padding effects are outside W. The padded list would separate, contradicting the persistence of the corresponding deletion failure in §3. This proves Theorem 2. Invertible congruence induces a homeomorphism on the space of planes, preserves ranks, and simply changes variables in separation.

## 5. A whole box of attainable difference polynomials

For k > 0 define the positive rational numbers

    aₖ = 32^(−dₖ) ∏_{1≤l≤25, l≠k} (dₗ / |dₗ − dₖ|).

Set a₀ = 0. We prove that **every** coefficient vector c with

    c₀ = 1,    0 ≤ (−1)^k cₖ ≤ aₖ    (1 ≤ k ≤ 25)

is F_K(z) for some z. The signs refer to positions in E, not to degree parity.

Take the center b with b₀ = 1 and bₖ = (−1)^k aₖ/2 for k > 0. Let τₖ = aₖ/2 for all k. In [box.json](box.json) the vector and the 32-by-26 matrix, both divided by 2^60, give z and W. Put J = DF_K(z) and write F_K(Wu)ₗ = ∑ᵢⱼ Tₗᵢⱼ uᵢuⱼ using symmetric matrices in i,j. Define gᵢⱼ = ∑ₗ Tₗᵢⱼ². The verifier establishes

    ‖F_K(z) − b‖₂ < 10^(−6),      ‖JW − I‖F < 10^(−6),
    ∑ τᵢ < 1/7,
    A = ∑ᵢⱼ τᵢ τⱼ √gᵢⱼ       < 0.006,
    B = 2∑ᵢ τᵢ √(∑ⱼ gᵢⱼ)     < 0.37,
    K = √(∑ᵢⱼ gᵢⱼ)           < 6.2.

For δ = c − b, we have |δᵢ| ≤ τᵢ. On ‖u‖₂ ≤ ρ = 1/20 the quadratic part F_K(W(δ+u)) has norm at most A + Bρ + Kρ². For the constant term use the triangle inequality over i,j. For the cross term fix i and bound the linear map in u by its Frobenius norm, then sum over i. For the last term use Cauchy–Schwarz on the flattened entries uᵢuⱼ. To solve F_K(z+W(δ+u)) = c, take a fixed point of

    u ↦ b − F_K(z) + (I − JW)(δ+u) − F_K(W(δ+u)).

Its norm is below 0.000002 + 0.006 + 0.37ρ + 6.2ρ² < ρ. Brouwer gives the claim, including all box boundaries.

## 6. Why every allowed sampling list hits the box

A nonzero linear combination of m distinct nonnegative integer powers has at most m−1 distinct positive roots. Divide out the smallest power and use Rolle's theorem inductively on the derivative. Thus every generalized Vandermonde matrix with increasing distinct positive nodes and increasing distinct exponents is nonsingular. Its determinant is positive. Indeed its sign is constant on the connected ordered domain. At nodes 1,s,…,s^(m−1) with s > 1 its transpose is an ordinary Vandermonde matrix on increasing values s raised to the exponents.

For any 25 ordered positive nodes let P(t) = ∑ₖ cₖ t^(dₖ) vanish there with c₀ = 1. The signed maximal minors of the 25-by-26 evaluation matrix give this unique null vector after division by the first minor. In particular its signs alternate in the order of E.

**Monotonicity.** Increasing any one node while keeping its position strictly decreases each |cₖ| for k > 0. To see this, move the i-th node from a to b > a, writing Pₐ and Pᵦ for the two polynomials. Their difference has zero constant term and vanishes at the other 24 nodes. It is nonzero, since Pₐ cannot vanish at a 26th distinct positive point. Hence its 25 possible coefficients at positive exponents alternate by the same minor argument. For any polynomial of this kind with m−1 prescribed distinct positive nodes and m possible powers, its sign alternates across those nodes. This follows by appending an evaluation row to the node matrix and moving that row into sorted order. At b, Pₐ(b) has sign (−1)^i since Pₐ starts positive and i nodes precede b. There are i−1 common nodes below b. Hence Pₐ − Pᵦ starts negative for small positive t. Its coefficient signs beginning at d₁ are therefore exactly those of Pₐ at the positive exponents. This proves the strict decrease in absolute values. For coordinatewise increases move the largest node first and work downwards.

If t₁ ≥ 32, compare with nodes 32,32+ε,…,32+24ε for sufficiently small ε > 0. As ε tends to zero, replace the rows by successive forward differences divided by the matching powers of ε. They converge to derivative rows of orders 0 through 24 at 32. These give the same nullspace as the first 25 powers of the operator t d/dt evaluated at 32, by triangular change of rows with nonzero diagonal. Thus the limit matrix has entries dₖ^j 32^(dₖ) for 0 ≤ j ≤ 24, using dₖ^0 = 1. Its first complementary minor is nonzero by the ordinary Vandermonde formula, so normalized null vectors converge. The ratios of the absolute minors to the first are precisely aₖ for k > 0. This proves the first bound without assuming any minimum separation.

If tⱼ ≥ 6j, compare with 6,12,…,150. At 1,…,25 the polynomial with constant term one is given by L₂₅ divided by its constant coefficient (zero-based indexing in §3). Scaling the nodes by 6 divides coefficient k by 6^(dₖ). The verifier checks all 25 absolute ratios against aₖ in rational arithmetic. This gives the second bound.

In either case §5 realizes P as a difference of squared moduli up to the common factor. Its constant coefficient is 1, so the two signals cannot be related by a global phase. The measured values coincide at every node. If the measurements span, proportional signals with identical intensities are necessarily phase equivalent, so normalization gives two distinct pure states. This proves Theorem 3.

**Ordered bins.** One can replace each node by a nonzero finite positive measure on a compact interval of positive nodes, integrating q(t)q(t)ᴴ. Assume the intervals are strictly ordered and pairwise disjoint, and their left endpoints meet either condition of Theorem 3. There is a nonzero polynomial supported in E annihilated by all 25 integrals, by linear algebra. In each interval the polynomial has a zero, since otherwise it would have a strict constant sign there. These 25 distinct roots force the constant coefficient to be nonzero by the root count. After rescaling it to one, the same box argument yields a collision. These integrated measurements may have higher rank.

## 7. What the computation verifies

Run [check.py](check.py) as described in the [README](README.md). All numerical inequalities use integers and rational arithmetic. The files store approximate centers on dyadic grids, not claims of exact equality at those centers. In §2 the checker computes an approximate right inverse by fixed-point pivoting at scale 2^80. No rounding assumptions enter the proof because it checks the defect and norm on the resulting integers with their exact denominators. Euler's identity Jz = 2F(z) supplies the residual. In §5, if Mₖ is the real coefficient matrix for |2r(t)ᵀx|², the quadratic matrix for F_K is diag(Mₖ,−Mₖ)/8. Multiplying on both sides by W gives T. The code bounds square roots by rounding integer numerator roots upwards over a common denominator.

The two original frame arrays are checked against SHA-256 digests of their compact JSON lists. Direct Gaussian integer intensities are checked on 136 basis and pair-sum inputs (diagonal inputs use twice a basis vector) and a general pair. The code also evaluates the original squared moduli on all 533 centers with a residual allowance propagated from the coefficient bounds. As a separate sampling check it multiplies 25 prescribed factors by a cubic and enforces the three gaps on six lists. Those tests include a confluent limit and the list 1,…,25 outside the box. The negative controls cover a changed deletion, a dependent pair, a singular Jacobian, the wrong polynomial target, a damaged box inverse and an explicit conjugate collision for real vectors. The verifier checks neither prior upper-bound proof nor the topology in Yu's unrestricted lower bound. The mathematical deductions from these finite inequalities, in particular the two applications of Brouwer, the local plane argument and the sampling comparisons, are given above.
