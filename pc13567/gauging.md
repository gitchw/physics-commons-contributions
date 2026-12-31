# A finite coefficient from the proposed gauging

[Main theorem](proof.md) · [sources](README.md#sources)

## Scope

Jiang [J, Table 1, (11)–(15), §4 and (23)] supplies a three-node index and proposes gauging the emergent SU(2) with one more chiral doublet. Jiang [M, (176)–(178) and the following paragraph] gives a candidate Macdonald series and reports a check through q²⁰ at fixed t/q. The sign used in our theorem is already predicted there. Here we specify a direct independent calculation at t = q from the gauge letters. The finite polynomial calculation is exact for the prescription below. Relating it to a Schur trace requires physical assumptions.

## Charge identification

Use the R,V,H of [J, Table 1] only in this calculation. The new gauge Cartan fugacity is ξ for H, with fundamental weights ±1. Assume the emergent symmetry can be gauged as proposed, the anomaly data of the first sector are those of the table, and the final superconformal R symmetry uses no accidental currents. Let the final N = 1 charge be R★ = R + αV on the original sector, and let the added scalar doublet have R★ charge d. Define F by charge V on the first sector and −5 on the doublet. The latter value makes F free of the mixed gauge anomaly. In the table normalization, traces over Weyl fermions give

    Tr R = Tr V = 0,      Tr RH² = −10/3,      Tr VH² = 10.

For a doublet, the sum of H² is 2 and the Dynkin index is 1/2, so divide the mixed traces by four. The new vector contributes 2 to the mixed gauge anomaly and 3 to Tr R★. The requested a₄,c₄ and [J, (5)] give

    3 + 2(d−1) = Tr R★ = 16(a₄−c₄) = 5/3,
    2 + (−10/3 + 10α)/4 + (d−1)/2 = 0.

Thus d = 1/3 and α = −1/3. These charges are necessary for consistency with the target. The flow remains an assumption. The cubic trace is 125/27 (including both sectors and all vectors), reproducing the two target anomalies by (5).

To avoid notation collisions let I₃ be the final SU(2) R Cartan and r the final abelian R charge as in [J, before (14)]. Assume enhancement with R★ = (4I₃−2r)/3 and I₃+r proportional to F, the only surviving non-R generator in this ansatz. Tr I₃ = 0, so Tr(I₃+r) = −(3/2)Tr R★ = −5/2. Since Tr F = −10, I₃+r = F/4. Matching the two trace exponents in [J, (11), (15)] now prescribes a factor

    (pq)^(R★/2) [t/(pq)^(2/3)]^(F/4)

for a scalar, in addition to its gauge monomial. Equivalently use σ = t^(1/4)(pq)^(−1/3) in the first sector and the scalar fugacity (pq)t^(−5/4) for the extra doublet.

## A specialization with a removable projection boundary

For an actual Schur index, t = q removes the p dependence [M, (8)]. We only need the slice

    q = t = u⁸,   p = u²,   σ = u^(−4/3).

The first-sector degrees 5R−4V/3 are as follows. The last column counts twice H, so h in this column means ξ^(h/2). z,y,x label the left, center and right nodes in [J].

| Field | Degree | z,y,x highest weights | Twice H |
|---|---:|---|---:|
| J | 6 | 2,0,0 | 0 |
| Q | 2 | 1,1,1 | 0 |
| X | 1 | 1,1,0 | −1 |
| Y | 2 | 0,1,1 | 1 |
| L+ | 6 | 1,0,0 | −1 |
| L− | 0 | 1,0,0 | 3 |
| C+ | 9 | 0,1,0 | −2 |
| C− | 7 | 0,1,0 | 2 |
| R+ | 7 | 0,0,1 | 1 |
| R− | 1 | 0,0,1 | −3 |
| M | 8 | 0,0,0 | 2 |
| N | 6 | 0,0,0 | −2 |
| extra doublet | 0 | 0,0,0 | ±2 |

For each monomial m of a scalar representation at degree e, [J, (13)] contributes

    ∏_{i,j≥0} (1−u^(10−e+2i+8j)/m) / (1−u^(e+2i+8j)m).

After extracting normalized SU(2) Haar measure, each node v = x,y,z,ξ contributes

    ∏_{s∈{2,8}} ∏_{k≥1} ∏_{m∈{1,v²,v^(−2)}} (1−u^(sk)m).

This also follows by cancelling the interior of the two gamma products for the opposite roots in [J, (12)] and keeping the two Pochhammer products from κ. Haar projects a symmetric Laurent polynomial by taking the constant term after multiplication by 1−v².

The two exceptional lowest denominator pairs are those of L− and the extra doublet. **Define** the projection by temporarily multiplying their lowest monomials by independent parameters A and B, expanding both at zero, projecting the four groups and then setting A = B = 1. This avoids evaluating an integrand with poles on the circle. Equivalently first continue the first sector through its removable boundary, then gauge. The following argument makes the prescription finite.

Write χₖ(v) = vᵏ + v^(k−2) + … + v^(−k). The two lowest factors expand as

    Σ_{k≥0} Aᵏ ξ^(3k/2) χₖ(z),        Σ_{l≥0} Bˡ χₗ(ξ).

At degree n the positive-degree remainder has z powers of absolute value at most n and twice-H powers of absolute value at most 3n, by the table including inverse letters and the vectors. Haar in z forces k ≤ n by character orthogonality. The resulting twice-H powers have absolute value at most 6n and are even. To check integrality, each first-sector monomial has the sum of its x, z and twice-H exponents even, including L−. The x and z projections require even x and z powers. Thus the outer projection is an ordinary Laurent constant term. One may use the full symmetric Haar factor (2−ξ²−ξ^(−2))/2 before setting A = 1. This forces l ≤ 3n by orthogonality after Weyl symmetrization. At A = 1 the code checks Weyl symmetry of the remaining Laurent polynomial at every order and uses the equivalent one-sided factor. No infinite tower at fixed degree has been discarded.

In particular these operations define a regular continuation coefficient by coefficient from independent regulators of modulus below one. One could regulate the entire two chiral fugacities including the inverse letters instead. At each order all other factors then only introduce Laurent polynomials in the regulators, regular near (1,1), and give the same value there. For an analytic germ at small u, on any fixed compact annulus about 1 for both regulators the positive-degree products are absolutely summable in Laurent coefficient norm for sufficiently small |u|. The finite projections cost at most a polynomial in n times an exponential in n from the bounds on k,l and the regulator powers. Shrinking |u| accordingly gives normal convergence. This is a statement about the extended integral. The physical fugacities of the two lowest doublets obey A²B = 1 before specialization, so there is no common strictly interior chamber for the two unregulated factors. Identifying the projected continuation with the physical gauging is an explicit input.

## Calculation and cross-check

Run `python -B check.py` here. Both implementations keep all degrees 0 through 20, inclusive. No positive letter above degree 20 can feed down. The result for this specialization is

    G(u) = 1 + u¹⁶ + 2u²⁰ + O(u²¹).

- [gauge.py](gauge.py) multiplies the torus factors directly. It stores signed Laurent exponents in base 256. Before the zero-mode projections their absolute values are bounded by 60. It eliminates x and then y once no future factor uses that variable. For the z monomial z^a the one-sided Haar projection against χₖ gives [a = k] − [a = −k−2]. The outer projection uses the analogous sum over l.
- [characters.py](characters.py) specializes the weights separately. It computes the logarithmic derivative (multiplied by u) of the **unprojected positive-degree product**, expands the power maps on SU(2) characters, and reconstructs coefficients by Newton recursion. For a defining doublet at the k-th power, the character is χₖ−χₖ₋₂ with χ₋₁ = 0. For the adjoint it is χ₂ₖ−χ₂ₖ₋₂+1. Tensor products use the full Clebsch–Gordan interval. An x or y highest weight larger than the degree still available cannot reach a singlet, since each remaining positive-degree term has highest weight at most its degree in either factor. After summing the L− tower, the code compares all remaining ξ coefficients with the first implementation. Pairing with the final doublet tower amounts to summing all irrep multiplicities.

The computation uses neither a doublet character as input nor an assumed absence of odd Schur states. If this slice through degree 20 represents the target Schur trace, its coefficient at q^(5/2) is 2. With the hypotheses of the [theorem](proof.md), the equality case then fixes the full conformal algebra. No all-orders p independence of the proposed gauge prescription has been proved here.
