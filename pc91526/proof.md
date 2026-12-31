# The four-qubit Pauli fourth moment on every stabilizer triple

## 1. Claim and prior work

Write F(v) for the sum of fourth powers of the 256 Hermitian Pauli expectations of a unit vector v. The identity occurs once. Let A be the computational basis ket |0000⟩ and B the uniform unit vector in dimension 16. Put

    8c³ + 4c² + 2c + 3 = 0,   z = c + i√(1−c²),
    φ = (B + zA)/√(2+c/2),   f = F(φ).

The cubic has positive derivative everywhere and one real root. Let S be the Clifford images of the rays of φ and its complex conjugate. Use the projective distance D(u,v) = √(1−|u†v|²) on unit representatives. It equals the operator norm of the difference of the ray projectors by diagonalization in their span. Thus it satisfies the triangle inequality. Write R₃ for the rays of complex stabilizer rank at most three, the union of spans of at most three pure stabilizer rays. Distance to this finite union of compact projective spaces is attained.

**Theorem.** The minimum on R₃ is f, attained exactly on S. More precisely the following statements hold.

1. In every complex span of three independent stabilizer rays, each unit vector either has F > 269/125 = 2.152 or lies at D < 41/1000 from a member of S **in that same span**.
2. For any s in S, unit w orthogonal to s and 0 ≤ t ≤ 1/22,

       F((s+tw)/√(1+t²)) ≥ f + t²/[4(1+t²)⁴].

3. Every pure state with F ≤ f at distance at most 1/10000 from R₃ belongs to S. At a stationary point of F on the full projective space the same conclusion holds out to distance 1/240.

Consequently any lower global minimum must occur at rank at least four and distance strictly greater than 1/240 from R₃. The theorem leaves that region open. Since −ln(F/16) decreases with F, the minimum gives the claimed restricted entropy maximum.

The [official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091526/) asks for an unrestricted result. [Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15290) already proves the sharp bound in the plane of A and B and excludes product cuts. Ye's [spike calculation](https://github.com/LingyeNBird/multi-qubit-mub-nonexistence/blob/bde9be01ab70ebb2662b9b2477e9519d92b81bd2/README.md) gives the cubic candidate. The [companion numerical remark](https://github.com/LingyeNBird/multi-qubit-mub-nonexistence/blob/bde9be01ab70ebb2662b9b2477e9519d92b81bd2/paper/main.tex) reports positive Hessian eigenvalues, with minimum about 5.96. Ye's [unrestricted bound](https://github.com/LingyeNBird/four-qubit-contextuality-magic/tree/22fd6b2e082f7ecae27741afb08da5d39360cc77) and [E28](https://openquantumproblems.com/p/E28) give context for the gap.

[Qian, PCR-15563](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15563/) settles rank at most two and proves a bound with coefficient 1/12 for t ≤ 1/50. We use the spike spectrum, symmetry argument and quadratic estimate Q ≥ 29/10 from the [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/48e75df17c2499f63a829d6d89e3be473412a735/problems/quantum-information/PC-091526-spike-rigidity/submission/solution.md). Section 2 independently certifies this input. The new ingredients are the control of higher terms, the complete triple reduction and continuous certificate, and the transfer to neighborhoods of all triples. The proof is computer-assisted. The finite tests are specified below and implemented in [verify.py](verify.py).

## 2. Local data and an independent curvature certificate

It suffices to work at v = φ, since Clifford transformations and conjugation permute Hermitian Paulis up to signs. In this section w is unit and w†v = 0. For each P put

    x = v†Pv,   p = 2 Re(w†Pv),   y = w†Pw.

Unless a sum is marked “all”, omit the identity. With E = f−1 and s = 2/(4+c), the absolute nonidentity x's are 1−s, 2s−1, s Im(z)/2 with multiplicities 30, 105, 120. Indeed pure shifts and pure modulations contribute the first group. When both binary labels are nonzero, even dot product selects the real interference and odd dot product the imaginary interference. These are the spectrum counts in the cited plane calculation. Rational interval substitution gives

    0.19 < |x| < 0.38,    1.150520 < E < 1.150521,    ∑ x⁶ < 0.116.

The linear term in F vanishes. On the plane of A and B this follows from Li's minimum. For an explicit check, write the coefficients as α,β with |α|²+|β|² = 2 before normalization, and put h = Re(α conjugate(β)), j = (|α|²−|β|²)/2. The same Pauli groups give Li's formula

    F = 1 + [15((2+h+2j)⁴+(2+h−2j)⁴) + 105h⁴ + 120(1−h²−j²)²]/(4+h)⁴.

This is even in j. At j = 0 its h derivative is 480(8h³+4h²+2h+3)/(4+h)⁵, zero at h = c. On the orthogonal complement of the plane, averaging over the invertible binary linear permutations gives zero since they are transitive on the fifteen nonzero coordinates and fix v.

The coefficient of t² in the unnormalized excess is

    Q = 6∑ x²p² + 4∑ x³y − 4E ≥ 29/10.

Here is a full-matrix verification of the inequality, so the proof does not depend on the correctness of any external program. At a general unit r replace v by r in x and p, allow any unit w, and form

    J(r,w) = 6∑all x²p² + 4∑all x³y − 4F(r) + 16|r†w|².

On the desired tangent space J(v,w) = Q. Take a = −787371537, b = 616478761, L = 10⁹. The cubic has opposite signs at a/L ± 1/(4L). Squaring at the endpoints bounds Im(z) within 1/L of b/L. Put R = LB + (a+ib)A and N = R†R. Then r = R/√N satisfies ‖r−v‖ < 10⁻⁸ by the triangle inequality for normalization, since ‖B+zA‖ > 1.

The verifier checks that 100 N⁴ times the real matrix of J(r,w)−2.91 on unit w is positive definite. Constants in a quadratic form multiply ‖w‖². In real and imaginary coordinates let h(U) denote the real column for U and Pᵣ the real action of P. Set g = R†PR for each P. The integer matrix is

    1600 N³ [h(R)h(R)ᵀ + h(iR)h(iR)ᵀ]
    + 100 N ∑all [24 g² h(PR)h(PR)ᵀ + 4 g³ Pᵣ]
    − (400 ∑all g⁴ + 291 N⁴) I.

All 32 leading principal minors are positive by fraction-free elimination. At each step the new trailing entries are (pivot times entry minus the corresponding column-row product) divided by the previous pivot, initially 1. The determinant identity for a Schur complement gives the successive leading minors as pivots. The code checks every division.

For δ = ‖r−v‖ the changes in x and p are at most 2δ each. Using |x|, |y| ≤ 1 and |p| ≤ 2 gives a change of J at most [256(6·24 + 4·6 + 4·8) + 32]δ < 0.01. This proves the quoted Q bound.

## 3. Controlling the higher terms

We first record a transition estimate valid for any orthogonal unit v,w. For Pauli labels P,R write χ(P,R) for their commutation sign. Pauli expansion of the projector of v gives

    |w†Pv|² = (1/16) ∑_{all R} χ(P,R) x_R y_R,
    ∑all |w†Pv|⁴ = ∑all x²y².

The second line uses orthogonality of the sign characters. For a nonidentity label, multiplication by any anticommuting label pairs the two signs. Pauli Parseval applied to the projectors and vw†+wv† also gives

    ∑ p² = 32,    ∑ y² = 15,    ∑ xy = −1,    ∑ py = 0.

At the spike put S₂ = ∑ x²p² and T₂ = ∑ x²y² < 2.17. The imaginary counterparts q = 2 Im(w†Pv) also have ∑ q² = 32. As (p²+q²)² = 16|w†Pv|⁴, Cauchy gives

    ∑ p⁴ ≤ 16(1+T₂) − 32²/255 < 47.

Centering x³ at 0.08x gives ∑(x³−0.08x)² < 0.116−0.16·1.15+0.096 = 0.028. Hence ∑ x³y ≥ −0.08−√(15·0.028) > −0.8. In particular

    Q ≥ max(2.9, 6 S₂ − 4(1.151+0.8)).

For the cubic coefficient C₃, subtract 0.09 inside the second sum using ∑ py = 0. Then

    |C₃| = |4∑ xp³ + 12∑ (x²−0.09)py|
         ≤ 4√(47 S₂) + 12·0.055√480.

For S₂ ≤ 1.8 this is less than 52. Above 1.8, the lower estimate for Q using 6 S₂ minus the constant, less t times this cubic bound, increases with S₂ for 0 ≤ t ≤ 1/22. At 1.8 the linear lower estimate for Q already exceeds 2.9. Thus Q+tC₃ ≥ 2.9−52t throughout.

Expand the excess

    ∑ (x+tp+t²y)⁴ − (1+t²)⁴ E.

The nonidentity convention cancels the entire contribution of I. Keep (tp+t²y)⁴ and 6t⁴x²y² as nonnegative terms. The possible losses at orders 4, 5, 6 and 8 are bounded respectively by

    12√(47·2.17) + 6E < 129,
    12·0.38√480 < 100,
    4·0.38·15 + 4E < 28,
    E < 2.

These use Cauchy on ∑ xp²y and ∑ xpy², with ∑ y⁴ ≤ 15. After division by t² the lower polynomial 2.9−52t−129t²−100t³−28t⁴−2t⁶ exceeds 1/4 at 1/22 and decreases up to that endpoint. Division by (1+t²)⁴ proves part 2, including equality at t = 0.

## 4. A finite cover of all triples

We give the enumeration details because the search over subspaces must be exhaustive. Use four-bit indices, addition by XOR, and Paulis of the form i raised to the dot-product parity times XᵃZᵇ. This agrees with the tensor Paulis up to signs.

**Stabilizer rays.** A stabilizer ray has four independent commuting signed Pauli generators. Their binary labels form a four-dimensional isotropic subspace. If its projection to shifts has image U of dimension k, the zero-shift labels have modulation space U perpendicular, by commutation and dimension. Their signs constrain the support to a single coset b+U. The remaining generators translate by a basis of U and force equal magnitudes throughout. In binary coordinates t on the coset the phases, after removing a global phase, are powers of i with exponents

    ∑ lᵢ tᵢ + 2∑_{i<j} qᵢⱼ tᵢ tⱼ   modulo 4,

where each lᵢ is in {0,1,2,3} and qᵢⱼ in {0,1}. Indeed applying the selected translations in a fixed order gives a constant fourth-root phase at each step times a sign linear in earlier bits. Conversely, an affine change of basis, single-bit phase gates and controlled signs implement every listed phase pattern on a uniform affine space. These gates are Clifford by conjugation on X and Z. Hadamards on k bits produce the uniform support from a basis ket. This also proves Clifford transitivity and gives the needed reduction of pairs without a classification assumption.

The function `subspaces` extends each binary space by every vector outside it, keeping one basis order per sorted set. In `stabilizers`, the minimum point of each coset fixes b. The counts by dimension are given by the numbers 1,15,35,15,1 of binary subspaces multiplied respectively by 2^(4−k)·4^k·2^(k(k−1)/2). This gives 36,720 distinct rays. We encode a zero entry by 4 and a supported entry by a phase exponent 0 through 3. The base-five key removes the phase at the first supported entry. For arithmetic we multiply each phase vector by (1+i)^(4−k), giving Gaussian integer vectors of norm 4.

**Ordered pair.** If a triple has a nonorthogonal pair, choose one with smallest positive squared overlap, allowing ties. Map the first ray to A. By an invertible linear change of bits and diagonal Clifford gates fixing A, the second becomes uniform on the first k free bits with the others zero. This is case Nk, with squared overlap 2^(−k), k = 1 through 4. If the whole triple is orthogonal, take any first two rays. The second support now misses zero. A linear basis change maps its translation space to the low k bits and a coset representative to the next bit. Remove phases on the low bits as before. These are cases Ok for k = 0 through 3. The third ray ranges over the entire list subject only to the two remaining overlaps being zero or at least the chosen positive value in Nk, and both zero in Ok.

**Equivalences.** The following operations suffice, without assuming they give a full stabilizer of the pair. In `gates` i and j are bit masks. A controlled XOR from i to j fixes the two rays if the source is a fixed zero bit or the target is a free bit. Phase gates on fixed bits and controlled signs with a fixed bit also preserve the pair, with one adjustment. If the higher mask j is fixed to one on the second ray, multiply the controlled sign by Z on the lower mask i. This cancels the varying sign. In Nk the Walsh transform on the free bits exchanges the pair. Complex conjugation fixes the pair as rays in either case. All preserve F and map S to itself.

For each allowed third ray, compute its images and match their normalized keys. Propagating minimum indices along these maps leaves one representative per connected component, since all the maps are permutations of a finite set. A zero Gram determinant means dependence. Every dependent span is contained in an independent stabilizer triple by extending with computational basis vectors. The certificate thus only needs the positive determinants.

| Case | Eligible third rays | Components | Independent representatives | Charts |
|---|---:|---:|---:|---:|
| N4 | 36720 | 37 | 36 | 108 |
| N3 | 11120 | 33 | 32 | 96 |
| N2 | 5232 | 25 | 23 | 69 |
| N1 | 6432 | 9 | 6 | 18 |
| O0 | 6426 | 6 | 6 | 18 |
| O1 | 4182 | 18 | 18 | 54 |
| O2 | 3654 | 28 | 28 | 84 |
| O3 | 3318 | 17 | 17 | 51 |

These are cover counts. We make no assertion that all 166 spans are inequivalent.

## 5. Certifying each complex plane

Choose a coefficient of largest modulus, divide by it and cyclically order the other two. This gives three charts per span. If the resulting ordered vectors are a,b,c′, set

    W = (a,b,ib,c′,ic′),    h = (1,r,s,u,v),    V = ∑ hⱼ Wⱼ.

The domain r²+s² ≤ 1 and u²+v² ≤ 1 lies in [−1,1]⁴. Independence ensures V is nonzero. To force the high branch of part 1 we require strict positivity of

    H(h) = 1000 ∑all (V†PV)⁴ − 2152 (V†V)⁴.

The function `polynomial` first forms the homogeneous polynomial in five real coordinates. It combines the real parts of Wᵢ†PWⱼ by monomial exponents, squares each quadratic by convolution, then uses the sum of outer products of quartic coefficient vectors to obtain H. The first Pauli is I. Setting h₀ = 1 leaves 495 possible monomials. A second construction by tensor products checks a test input in every chart.

### Bernstein bounds and subdivision

Use degree eight separately in each real variable. On [−1,1] the coefficient at index j for the monomial x^k is

    T[k,j]/280 = ∑ᵢ (−1)^(k−i) choose(j,i) choose(8−j,k−i) / choose(8,k).

Here choose is the binomial coefficient with out-of-range values zero. To see the formula, expand x^k as the mean product of k distinct entries of eight independent signs of mean x. Condition on j positive signs. The probabilities of j are the Bernstein basis at (x+1)/2. Thus the coefficients have modulus at most one and the common denominator 280 suffices.

In `initial` apply this transform down each axis, flooring each quotient. Signed transforms can amplify an earlier rounding error. The final entrywise error is bounded by 1+9+81+729 = 820, since each line has nine entries. Subtract 820 before subdivision. Positive minimum now certifies strict positivity by the partition of unity.

Bisect one coordinate at a time in cyclic order. On the left half the new coefficient j is the average of the old coefficients i with weights choose(j,i)/2^j. On the right reverse both indices. This follows by thinning j successes with probability 1/2 in the binomial basis. The two matrices in `LR` store numerators over 256. They are nonnegative, so flooring after each split preserves every lower bound. The auxiliary audit verifies the transform and both subdivision identities by interpolation at nine distinct points.

At depth 4m, each of the four intervals is [l,l+2]/2^m for an integer l, initially −1. Children replace l by 2l and 2l+2 on the split coordinate. If the minimum squared radius of either coefficient pair exceeds one, discard the box. Ties stay covered.

### The low branch

Some spans have extra stabilizer rays. In N4 and N3 we intersect the full list with the span by the orthogonal projector, using the Gram adjugate and an exact zero residual. Among these rays choose any pair B′, A′ of unit representatives with overlap of modulus 1/4. Rephase A′ so B′†A′ = 1/4. The pair reduction above identifies them with B,A up to a common phase and a Clifford. Both choices of sign give a member of S in this span by taking B′ + (c ± i√(1−c²))A′. For testing the boxes use the nearby ray

    U = B′ + (−787 ± 616i) A′/1000.

The phase coefficient changes by less than 1/1000, as checked from the root interval. The true unnormalized vector has norm greater than one. Projecting it perpendicular to U shows D from the true spike is less than 1/1000. In the implementation the vector U is multiplied by 4000. The phase correction is exact since a Gaussian integer of modulus four lies on an axis.

For each candidate test the quadratic form

    hᵀ M h = 9984 ‖U‖² ‖V‖² − 10000 |U†V|².

A negative value gives D(V,U) < 1/25 after normalizing. Retain only matrices with nonnegative diagonal entries in the four variable positions. This ensures convexity separately in each coordinate. Strict negativity for the **same** matrix at all sixteen vertices proves strict negativity throughout by successive linear interpolation. Thus the accepted box has D < 41/1000 from an exact spike. One independent N3 representative uses this test even though its starting triple has no pair of overlap modulus 1/4. No low-branch search is needed in the remaining six cases, where all boxes clear the high test or lie outside the domain.

The recursion tests caps at complete rounds from depth 20 through 32. An unresolved box at depth 32 raises an error. The complete run has 79,447 positive leaves, 3,132 outside leaves and 16,621 cap leaves. These exhaustive alternatives prove part 1. In particular every independent triple span containing no member of S has F > 2.152 everywhere.

### Arithmetic bounds

The verifier uses Python integers and fractions, signed 64-bit arrays and binary64 storage for exact small integers. No eigenvalue tolerance or floating sign tolerance enters the certificate.

* Ray entries, unnormalized Walsh transforms and Gram products are Gaussian integers. The Gram entries have modulus at most 16, adjugate entries at most 512, and all the projection tests use integers well below 2⁵³. For the large auxiliary vector R in Section 2 only permutations, signs and multiplication by i act on its complex entries before conversion to Python integers. Its large inner products and elimination use unbounded integers.
* The sum of absolute quadratic coefficients is at most 25·16 = 400. Even (256·1000+2152)·400⁴ is below 2⁶³. For the transform the code additionally checks the coefficient absolute sum plus 10000 is below the safe division limit for multiplication by 280. At any intermediate step the exact absolute sum along a still-untransformed line is bounded by the original total, since each transformed weight has modulus at most one. Before the last step the added line error is at most 9(1+9+81).
* The initial lower tensor has absolute entries below 2⁴⁵, checked before conversion. Subdivision produces floored averages of integers, so this range persists. Every weighted partial sum is bounded by 256 times the previous maximum absolute entry, below 2⁵³. Binary64 addition and multiplication on these integers and scaling by 1/256 are exact.
* For the scaled U, ‖U‖² < 26 million and |U†Wⱼ|² ≤ 16 ‖U‖². The integral matrix M fits in signed 64 bits. The code checks 25·256² times its maximum absolute entry against 2⁶³ before vertex evaluation. This covers coordinates after clearing all dyadic denominators.

## 6. A neighborhood of the entire rank-three set

Part 1 and the local bound already prove the asserted minimum on R₃, since t = D/√(1−D²) and the radius in part 2 is D = 1/√485. Every member of S has rank at most two. We now prove part 3.

Take any unit v with F(v) ≤ f, and let u be a closest ray in R₃. In the claimed distance range we may write u = (v+tw)/√(1+t²) with w unit orthogonal to v and t ≥ 0 after a phase choice. The case t = 0 is immediate. The transition identity of Section 3 and Cauchy give

    ∑ p⁴ ≤ 16 √(F(v) F(w)) ≤ 16 √(16f),

where F(w) ≤ 16 follows by Parseval and individual magnitudes at most one. Thus the nonidentity vectors x,p,y have fourth norms at most a = 1.036, b = 3.12 and d = 1.97, respectively. Expand F(u)−F(v), omitting I as in Section 3. Dropping the nonpositive normalization correction and bounding each mixed coefficient by Hölder gives

    F(u) − F(v) ≤ (a+bt+dt²)⁴ − a⁴.

If v is stationary on the full projective space, 4∑ x³p vanishes. The bound then decreases by 4a³bt. Since t = D/√(1−D²) for D = D(u,v), the two distance limits 1/10000 and 1/240 imply t ≤ 1/9999 and t ≤ 1/239, respectively. The corresponding upper polynomials have nonnegative coefficients and are less than 0.0014 at those larger arguments. Therefore F(u) < 2.150521 + 0.0014 < 2.152. The low branch of part 1 and the triangle inequality put v within D < 41/1000 + 1/240 < 1/√485 of S. Part 2 forces v itself to be a spike ray.

The global minimizer exists by compactness and is stationary. None of the arguments certifies the complement of the stated neighborhoods.

## 7. Reproduction

Run the two commands in [README.md](README.md). The [output](check_output.txt) includes the per-case counts, the curvature test and negative controls. The proof relies on the full run of `verify.py`. The optional [audit](audit.py) checks Clifford closure of the list, polynomial basis identities and direct fourth moments on samples. Its floating-point sample minimum is a diagnostic only.
