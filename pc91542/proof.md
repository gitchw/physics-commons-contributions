# A bound on how fast a chiral gap can grow under repeated finite gauging

**Partial result for Physics Commons PC-91542.** All dimensions below use the central charge of one side, c = c_L = c_R. We count every spin.

## 1. Result

Let a parent theory satisfy conditions 1–5 of [PC-91542](https://openrsi.foundation/openrsi-physics/commons/p/PC-091542/). Suppose there is a nonzero Virasoro primary of weight (d,0), with d a positive integer. The same conclusions hold with the sides exchanged. We use d only for the chiral conformal weight, so a surviving (d,0) state has scaling dimension d. An internal symmetry here is a unitary field automorphism preserving the vacuum and both stress tensors separately. Write H_N for the harmonic sum through N.

**Theorem.** There is a non-vacuum chiral Virasoro primary fixed by every internal symmetry, of weight at most the indicated bound.

| Parent input | Sufficient c | Bound |
|---|---:|---:|
| d = 1 | c ≥ 10 | 4 |
| d = 2 | c ≥ 44 | 4 |
| d = 3 | c ≥ 100 | 6 |
| d = 3 with at least two independent such primaries | c > 98 | 4 |
| d = 4 | c ≥ 87 | 8 |
| Any d ≥ 2 | c ≥ 8192 d^(5/2) H_(2d) | 2d |

The given d need not be the first weight. No bound on the multiplicity, group order or size of the remaining spectrum is assumed, except for the explicit multiplicity hypothesis in one row and the finiteness in condition 1. The thresholds are sufficient. We make no claim of optimality.

For an ordinary finite gauging that exists as an admissible full theory, the invariant untwisted subspace embeds with both Virasoro actions unchanged (see [Ji and Tian, §2](https://arxiv.org/pdf/2611.23231)). Thus **each bound applies to the all-spin gap after gauging**. Discrete torsion does not change the identity-sector projection. More generally the one-step conclusion only needs an isometric embedding of the fixed subspace intertwining both Virasoro actions and identifying the vacua. The theorem gives a state already in the invariant subspace. No assumption about the heaviness of the other sectors is needed.

**Tower consequence.** Consider r successive such gaugings, all of admissible theories, with a starting chiral primary of weight at most D, where D ≥ 2 is integral. The symmetry at a later step may mix previously twisted and untwisted states. Put

    C(D) = 8192 D^(5/2) H_(2D).

For r ≥ 1 and c ≥ C(2^(r-1) D), the final theory has a chiral primary of weight at most 2^r D. Indeed, the theorem gives the next input at every step, including the d = 1 case. Central charge is unchanged. Consequently no family with bounded D and bounded r solves YES. Even for variable depth, if the final gap is g then

    2^r D ≥ min(g, 2 K(c)),    K(c) = max { m ≥ 2 integral : C(m) ≤ c },

when K(c) exists. If the threshold fails, 2^(r-1) D exceeds K(c). Otherwise use the gap bound. Here K(c) has order (c/log c)^(2/5), by the integral bounds on harmonic sums. In particular with D fixed, reaching a gap at least a fixed positive power of c requires depth at least a positive constant times log c. For the first two gaugings of any weight-one parent the small-weight rows already give bounds 4 and 8 at c ≥ 100.

This excludes a construction strategy for the unbounded-gap question. The problem does not assume a bounded-weight chiral primary or an origin in a tower of this form. We prove neither a uniform bound over the entire class nor the existence of a theory with gap five.

## 2. Two positive expansions and one polynomial

We give the argument on the left. Only the sphere part of the axioms and the Hilbert-space hypotheses enter. Torus covariance remains an assumption on admissible theories throughout. The right vacuum weight of a chiral state makes every positive right mode vanish. The right translation of such a primary has zero norm by the Virasoro relations, hence is zero. Its field is holomorphic by condition 4. In products acting on the vacuum, the right Virasoro Ward identities keep the states at right weight zero. All left weights there are integers by locality. In particular chiral four-point functions are meromorphic on the sphere, with only the OPE poles. The convergent expansions in condition 4, nonnegative weights and covariance at infinity suffice for this assertion. We need no rationality hypothesis on the CFT.

Let p be the dimension of the chiral primary space at weight d. Choose an orthonormal basis u_i of Hermitian fields in radial quantization. Indeed the adjoint in condition 4 gives the real structure on primaries (the Ward identities preserve primarity under reflection). On the fixed real subspace the two-point pairing is real symmetric by locality at integer weight, and positive by the Hilbert metric. Internal symmetries act orthogonally in this basis. Use normalized insertions at infinity and define

    F(z) = z^(2d) / p²  Σ_ij ⟨u_i(∞) u_i(1) u_j(z) u_j(0)⟩,
    B(x) = x^(2d) / p²  Σ_ij ⟨u_i(∞) u_j(1) u_j(x) u_i(0)⟩.

At x = 1-z, covariance under the holomorphic map w ↦ 1-w gives F(z) = (z/x)^(2d) B(x). All four fields have the same integer weight. Write B(x) = Σ b_n x^n. Here b_n is the sum, divided by p², of the squared norms of the level-n coefficients in x^(2d) u_j(x)u_i(0)|0⟩. This follows by inserting the orthogonal projection at weight n and using the radial adjoint. Thus b_n ≥ 0 and b_0 = 1/p. Likewise the z^n coefficient in F is the squared norm of the weight-n coefficient of the single contracted pair

    z^(2d) p^(-1) Σ_i u_i(z) u_i(0)|0⟩.

The vector coefficients of this contracted pair are fixed by every internal symmetry. If there is no non-vacuum invariant chiral primary through weight N, every invariant chiral state through N is a vacuum descendant. To see this, take the first weight with a nonzero invariant component orthogonal to the vacuum module. The Virasoro adjoints preserve the orthogonal splitting, and all positive modes then annihilate that component. This would give an invariant primary. This argument uses finite-dimensional weight spaces and does not assume that the full Hilbert space is an algebraic direct sum.

Interchanging the first two equal insertions by w ↦ w/(w-1) leaves F invariant, including its prefactor. F is regular at zero and has poles of order at most 2d at 1 and infinity. Equivalently F(1-x) is a Laurent polynomial invariant under x ↦ 1/x. Thus

    F(z) = P(t) = Σ_{j=0}^{2d} A_j t^j,    t = z²/(1-z) = (1-x)²/x.

Indeed symmetric Laurent polynomials are polynomials in x+1/x = t+2. For 0 ≤ j ≤ 2d we obtain the crossed identity

    A_j = [x^(2d-j)] (1+x)(1-x)^(2d-2j-1) B(x).                 (1)

To check it, take u = 1/t = x/(1-x)². Then u^(2d)P(1/u) = (1-x)^(-2d) B(x). Extract the coefficient of u^(2d-j) by a formal residue with du/u = (1+x)/(1-x) dx/x.

For d ≥ 2, A_d is b_d plus twice the sum of all b_n for 0 ≤ n < d, and A_(d-1) = b_(d+1) - b_(d-1). In particular the following quantity is strictly positive, regardless of p.

    d = 1              A_2 = 1/p
    even d ≥ 2         A_d
    odd d ≥ 3          A_(d-1) + A_d                            (2)

The negative b_(d-1) has been absorbed by the positive term in A_d. This use of the crossed norms is important when the t coefficients of the direct channel have alternating signs.

## 3. Exact small weights

Write f_n for the direct coefficient from projecting the contracted pair onto the vacuum module, and a_j for its coefficient in t. Under the absence of invariant primaries through 2j we have A_j = a_j. For example the level-two and level-four Ward calculations give

    f_2 = f_3 = 2d²/c,
    a_2 = f_4 - f_2 = d² (10d²+4d-4-c) / [c(5c+22)].            (3)

At level four the Gram matrix has rows (5c,3c) and (3c,c(c+8)/2) in the basis L_(-4), L_(-2)² on the vacuum. The overlap vector is (3d,d(d+2)). Projecting with the inverse Gram matrix proves (3). This gives the d = 1 and d = 2 rows by (2).

For d = 3 with p ≥ 2 it suffices to consider the case with no chiral primary at weights 1 and 2, by the preceding rows. For an ordered pair u_j,u_i the projection onto the vacuum family has the same coefficients as for the contracted pair times δ_ij, by the Ward identities. Consequently b_2 = f_2/p and b_4 ≥ f_4/p. Equation (1) gives

    A_2 = b_4 - b_2 ≥ a_2/p.

If no invariant primary occurs through four then A_2 = a_2. But a_2 = 9(98-c)/[c(5c+22)] < 0 for c > 98, and a_2 < a_2/p. This proves the multiplicity refinement. The strict inequality fails when p = 1.

Here are the other two tests. Each row lists the coefficients of the numerator and denominator of the vacuum expression, in ascending powers of c.

    d=3, a_2 + a_3
    (-56856, 192162, 8829, -108)
    (0, -1496, 2498, 953, 70)

    d=4, a_4
    (-1540992, 110671552, 50074608, -1788824, 20736, -80)
    (0, -206448, -12820, 706096, 274897, 31025, 1050)

After substituting c = 100+y and c = 87+y respectively every numerator coefficient is negative and every denominator coefficient positive. This contradicts (2) if only the vacuum module survives through level 6 or 8, respectively.

For reproducibility, the exact procedure to derive and certify these two rational functions is as follows. At each level n use vacuum words indexed by weakly decreasing partitions with parts m ≥ 2. Each vacuum word is the product of the corresponding negative modes acting on the vacuum. These words span by the Virasoro commutator and the vanishing vacuum translation. The finite checks below establish independence at the levels and charges used here. The overlaps are obtained by multiplying n-m+(m-1)d and decreasing n by m at each successive part. This is the primary Ward identity for the pair at z and 0. Contract this vector with itself using the inverse Gram matrix to get f_n. Remove t^j successively starting at j = 1, using its leading term z^(2j).

In [verify.py](verify.py) the identity test is polynomial interpolation with a degree bound. A Gram entry in row of length l and column of length k has degree at most (l+k)/2 in c, since a central term consumes two modes. Thus each determinant and every cofactor has degree at most the sum of the word lengths in that basis. For levels 2 through 8 the verifier also interpolates each determinant at consecutive c starting at 10, using one more node than its degree bound. In each case the polynomial in c-10 has strictly positive coefficients, so projection is well-defined throughout the stated ranges. The even Taylor coefficients alone determine the a_j by triangular elimination. Multiplying through by the product of the even-level determinants through 6 or 8 gives degree bounds 12 and 29 for both parts of the computed fraction. Cross multiplication with the displayed polynomials gives degrees at most 16 and 35. The verifier checks 17 and 36 distinct values with positive Gram pivots. These finite tests certify identities, including for nonintegral c. The signs at the thresholds are checked by exact binomial shifts.

## 4. A uniform vacuum-module estimate

To iterate the argument quantitatively we need control when d itself varies. This section proves the estimate using the Virasoro relations. All mode sums act between finite levels of the left vacuum module.

Put w_m = (m³-m)/12 and B_m = L_m/√w_m for m ≥ 2. These mode symbols are distinct from the function B(x). Define S = Σ B_m† B_m. On vacuum level n ≥ 2 we claim

    S ≥ (c - 12 n²) I.                                         (4)

On this space S has no kernel. A vector killed by all L_m for m ≥ 2 is orthogonal to every vacuum word with parts at least two. Such words span by commuting L_(-1) to the right. To prove (4), take a vector v at this level and put

    U = Σ_m ||B_m v||²,    Q = Σ_{k,m} ||B_k B_m v||².

Commute B_k through B_m† in the expansion of ||S v||². The diagonal commutator gives cU and a nonnegative term from L_0. The remaining normally ordered sum is Σ_{k,m} ⟨B_m B_k v, B_k B_m v⟩, equal to

    Q - (1/2) Σ_{k,m} ||[B_k,B_m] v||²,

by polarization and interchange of k,m. The subtracted term is at most 4 n² U. Indeed for k > m ≥ 2 the squared coefficient of B_(k+m) in the commutator is

    (k-m)² w_(k+m)/(w_k w_m) ≤ (4/3)(k+m)² / w_m.

Use w_k ≥ k³/16 and (1-r)²(1+r) ≤ 1 for r = m/k. For each k+m ≤ n sum over m using Σ_(m≥2) 1/w_m = 3, by partial fractions.

The off-diagonal commutators pair into twice the real part for k > m. For k-m ≥ 2 these are inner products of B_k v with B_(k-m) B_m v times

    D_km = (k+m) √( w_(k-m)/(w_k w_m) ).

Here D_km² ≤ k²/w_m since w_(k-m)/w_k ≤ (1-m/k)³ and (1+r)²(1-r)³ ≤ 1. Applying 2ab ≤ a²+b² with the coefficient on B_k v costs at most 3n² U + Q. The sum of the second squares is bounded by Q because (k-m,m) are distinct pairs. For k=m+1 the coefficient of L_1 is (2m+1)/√(w_m w_(m+1)) ≤ 5, as follows by squaring for m ≥ 2. The norm of L_1 acting from weight l in this module is at most √(l(l-1)) for l ≥ 1. This follows by induction from [L_1,L_(-1)] = 2L_0 and the adjoint relation, starting at the vacuum. Thus the adjacent pairs cost at most 10n U ≤ 5n² U using 2ab ≤ a²+b². Together these bounds give

    ||S v||² ≥ (c - 12n²) U.

Apply this to each eigenvector of S and use its strictly positive eigenvalue to obtain (4).

## 5. Radial coefficients with a controlled remainder

Use the vacuum projection of the symmetric pair

    V(r) = Proj_vac (2r)^(2d) p^(-1) Σ_i u_i(r) u_i(-r)|0⟩
         = Σ_(n even) v_n r^n,        v_0 = |0⟩.

Odd levels vanish by locality. Set R_n = ||v_n||² and use zero for negative indices. By taking the other pair at -1 and 1 and using the radial adjoint, the normalized vacuum contribution equals Σ R_n r^n. In detail, one can pair two series with positive radii a,b < 1, invert the bra pair to ±1/b and scale all positions by b. The resulting cross ratio is z = 4r/(1+r)² with r = ab. The normalization divides by the two pairwise two-point functions. The vacuum module and its orthogonal complement are preserved by the global generators, so this is the same projected channel as in §3. Equivalently, under the no-invariant-primary hypothesis through N, both normalized expansions agree with F through that order without any change of channel.

The Ward identity commutes L_m past the two fields and through the projection. For m positive and n even this gives

    L_m v_n = (n-m+2md) v_(n-m)        if m is even,
    L_m v_n = L_(-1) v_(n-m-1)         if m is odd.              (5)

For even m the derivative term is r^(m+1) d/dr on the unnormalized pair. For odd m it is r^(m+1) times the derivative of both positions under a common translation, and the two weight terms cancel.

Let N = 2d with d ≥ 2. For 2 ≤ n ≤ N even, projection onto L_(-n)|0⟩ gives

    R_n = M_n/c + E_n,   M_n = (2nd)²/w_n ≤ 64 d²/n,   E_n ≥ 0.

Define Y = max n R_n over these even n and L = 640 d² H_N. We show

    c n E_n ≤ L Y,    Y ≤ 128 d²/c    when c ≥ 2L.             (6)

Use (4) on v_n. From the contributing modes m ≥ 2 the term m=n on the right is M_n. For even m < n, n-m+2md ≤ 3md. For m odd, the norm of L_(-1) on level l is at most √(l(l+1)) by the same induction as before, and L_(-1)|0⟩ vanishes. Thus every remaining nonzero squared norm divided by w_m is at most

    (144 d²/m) R_(n-m-δ),    δ = 0 for even m and 1 for odd m,

using w_m ≥ m³/16. The index n-m-δ is at least 2 for such terms and at least (n-m)/2. Multiply the estimate by n and use

    Σ_(m=1 to n-1) n/[m(n-m)] = 2H_(n-1).

This costs at most 576 d² H_N Y in addition to 12 N² Y from (4). Hence the first inequality of (6), since 576+48 ≤ 640. Taking the maximum gives cY ≤ 64d²+LY and proves the second.

## 6. Sign at general weight

With y = r² we have t = 16y/(1-y)². A residue substitution as in (1) gives, for 1 ≤ j ≤ d,

    a_j = 16^(-j) Σ_(m=1 to j) (-1)^(j-m) (m/j) binom(2j,j-m) R_(2m).    (7)

Indeed the extraction factor on Σ R_(2m) y^m is (1+y)(1-y)^(2j-1) for the coefficient of y^j. The single-mode part M_(2m)/c gives exactly

    (-1)^(j-1) D_j,      D_j = 12 d² / [c j(2j+1) binom(2j,j)].          (8)

For a derivation, set s = √t/2 = 2r/(1-r²). The generating series of the single-mode terms is

    (24 d²/c) [ √(1+s²) asinh(s)/s - 1 ].

This follows by expanding asinh(s) = 2 atanh(r) at zero. If W = √(1+s²) asinh(s)/s, then 2t(1+t/4) dW/dt = 1+t/4-W. Its constant is 1, its linear coefficient is 1/12 and each subsequent coefficient is the previous one times -(j-1)/(2(2j+1)), giving (8).

By (6), E_(2m) ≤ 64 d² L/(m c²). Substitution in (7) and summing the half row of binomial coefficients bounds the absolute error by

    32 d² L / (j 4^j c²).

Divide by D_j. Using binom(2j,j) ≤ 4^j/√(2j+1), proved by induction, the relative error is at most

    (8/3) √(2j+1) L/c  <  1/2       for c ≥ 8192 d^(5/2) H_(2d).

The threshold implies c ≥ 2L, and 2j+1 ≤ (5/2)d for d ≥ 2 gives the strict bound. The binomial inequality follows since the squared ratio at successive j of binom(2j,j)√(2j+1)/4^j is (2j+1)(2j+3)/(2j+2)² < 1. For even d we now have a_d < 0. For odd d ≥ 3,

    a_(d-1) + a_d ≤ -D_(d-1)/2 + 3D_d/2 < 0,

since D_(d-1)/D_d = 2(2d+1)/(d-1) > 4. If the invariant primary were absent through weight 2d, we would have A_j = a_j for j ≤ d. Both signs contradict (2). This proves the last row of the theorem.

## 7. Relation to prior results

- [Ji and Tian, §2 and §7](https://arxiv.org/pdf/2611.23231) give the full orbifold setting, lattice constructions and the free-current obstruction. [Yu, PC-13568 #14288, §7 at the submitted commit](https://github.com/hmyuuu/OP/blob/50f3097d8105fa66e485d4b8688fc80b39282e8e/problems/pc-013568-largest-virasoro-primary-spectral-gap-compact-unitary-2d-cfts/proof.md) already gives the d = 1 row for arbitrary current parents. We use that row as a check and for iteration.
- The d = 2 obstruction is also consistent with the Matsuo–Yamauchi weight-two trace formula recorded in [Hashikawa, Proposition 3.8](https://msp.org/pjm/2016/284-1/pjm-v284-n1-p05-s.pdf). We claim no priority for the low-weight design method.
- [Tuite and Van, §§4–5](https://arxiv.org/pdf/1401.5229) study exceptional algebras via quadratic Casimirs and the condition through weight 2d+2. [Höhn, §§6–8](https://hexagonmath.org/pdf/2612.04061v1) develops exact identities and kissing-number bounds using projections of these Casimirs. Our contracted pairs and vacuum Gram calculations use this established structure. Equation (1) keeps the crossed coefficients as nonnegative squared norms. The new application is a uniform bound through 2d with explicit dependence on d and c, the resulting depth restriction and the low-weight refinements at d = 3,4.
- [Keller and Maloney, §§7.3–7.4](https://hexagonmath.org/pdf/2611.00909v1) discuss specific obstructions to larger gaps and the possibility of successive gaugings. Our result allows the symmetry to change at each step. It does not rely on existence or automorphism claims for their examples. Both cited Hexagon papers are treated as preprints.
