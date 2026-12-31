# A sharp leading cost for the two-program construction in PC-91639

## 1. Result and scope

[Yaolong Shen, #16178](https://github.com/OpenRSI-Foundation/physics-commons/issues/16178) already answers the question negatively. The [fixed proof](https://github.com/Brandon3555-ops/pc91639-qubit-orders/blob/aaecb6f2c191c2bfa1faf6ce416bd5e7ac9d1eed/proof.md) gives n(15 ceil(√(10n)) − 9) forward calls. We study the cost of this method. All asymptotics below concern a single qubit, all n! orders and deterministic exact channels.

Write c = π/√(2 ln 2). Let K be the smallest positive integer with cos(π/(K+2))^n ≥ 1/2.

**Theorem.**

1. In the original unrestricted PC-91639 model, m(n) ≤ n(9K−4). Using the joint inversion upper bound [10] improves this to

       m(n) ≤ 5c n^(3/2) + n ln n + O(n (ln n)^(1/3)).

2. In the modular class defined below, the minimum worst-case number of forward calls is

       (5c + o(1)) n^(3/2).

   For all sufficiently large n it is at least 5c n^(3/2) − 13n. Allowing different program sizes for different labels, arbitrary nontrivial phase angles and a growing number of amplification rounds does not reduce the leading term. For families with at least two rounds for all sufficiently large n, the limit inferior of the cost divided by n^(3/2) is at least 9π/√(2 ln 5) > 5c.

The second statement is a converse for a specified circuit design. **No lower bound of this order is claimed for general PC-91639 circuits.** The finite n(9K−4) upper bound and the converse do not require the external multi-copy inversion theorem. Matching the lower coefficient does.

### The modular class

For a tuple U of gates, let B_σ = U_{σ(n)} ⋯ U_{σ(1)} and W be the direct sum of B_σ over the order register. We require the following interfaces, which can be checked on the circuits in [construction.md](construction.md).

1. Two pure program states p and q each factor into one state per label, p_i(U_i) or q_i(U_i), plus a fixed flag. The label memories may have arbitrary unequal finite dimensions, with the same local space for the two states of any one label. The state vectors represent rays. The input preparation produces p. The output has to finish on the q line with the exact W channel on the data. Write J_p x = p ⊗ x, P = J_p J_p†, and analogously for q and Q.
2. A known unitary processor L has block J_q† L J_p = β(U) W. Its compression in each order factors as a fixed nonzero flag factor η, |η| ≤ 1, times the ordered product of

       A_i(U_i) = (⟨q_i(U_i)| ⊗ I) T_i (|p_i(U_i)⟩ ⊗ I),

   where each T_i is a fixed contraction on the local memory and qubit. For example this holds when each local processor visits its own program once, in controlled order. The individual A_i need not be assumed scalar multiples of the gates. We allow the common scalar β to depend on the gates.
3. After L, use r amplification rounds. In the output frame each round applies a phase on Q followed by a phase on LPL†. A phase on a projector E means I + (ω−1)E with a fixed unit complex number ω ≠ 1. One implements the second phase by L†, a phase on P, then L. The number of rounds and all phases may depend on n. Standard reflections are the choice ω = −1, up to overall signs.
4. Preparation and the phases on Q and P are separate exact operations. The sequence must implement these channels with arbitrary interventions on their exposed wires, including fresh test states, under the same worst-case query cap. In particular the sequence of returned systems on independent test inputs has the product of the prescribed output states. This permits catalysts and private memory shared across operations, measurements and classical feedback. It excludes implementations that work only on the particular intermediate states of one uninterrupted computation. It imposes no particular way of synthesizing a phase, and charges actual forward calls.

The last requirement matters to the proof. A lower bound obtained by simply counting the inverse slots of a chosen implementation would not exclude cheaper implementations of the same reflections. Here the lower bound is witnessed by an experiment at their interfaces.

### Upper bounds and the saving over #16178

See the [source list](README.md) for numbered references. The [construction](construction.md) derives the common cosine amplitude used by Shen [11], in symmetric-power coordinates. We use the smaller degree K−1 first, the larger degree K last, and allow the output program q to remain. In a blank-to-blank implementation the final output unpreparation costs queries. Since q is common to every order, it can be discarded. The resulting direct and inverse counts per label are 3K−2 and 2K−1 respectively. Reusing one catalyst gives 9K−4 calls in total. Even holding K fixed, this changes the cost compared to 15K−9 for the blank-to-blank implementation with separate four-call inverses.

Each reversed program preparation has all its inputs available at the beginning of that layer. Applying [10] to these two layers separately gives the improved upper coefficient 5c. The full memory extensions of the preparations and the phases work on arbitrary inputs. Consequently this upper bound is attained within the class above in the sense of the leading term. Indeed expanding the blank reflections of [11] as phases around prepared lines, then omitting the last unpreparation, gives these interfaces with the program lengths in the other order.

## 2. Degrees measured by actual forward calls

It suffices to test SU(2) gates. Write one as a unit quaternion in four real coordinates. A degree below is the least **total** degree of a complex polynomial representing the specified function on the product of the n unit three-spheres.

**Degree facts.** For nonzero polynomial functions f,h, deg(fh) = deg f + deg h. To verify this, reduce powers of the fourth coordinate in each group using its sphere equation until each fourth coordinate has exponent at most one. The representative is unique. With the first three coordinates in each open ball, evaluate independently at the two possible signs of each fourth coordinate. This recovers all coefficients of the multilinear expression in the fourth coordinates, so a zero function has zero reduced polynomial. Reduction never increases degree. For the top homogeneous part of a product the same reduction uses the homogeneous equations Σ x_j² = 0 in each group, dropping the constants of the sphere equations. Their joint quotient is a domain. Indeed adjoin one new group at a time over the preceding domain, pass to its fraction field, and use irreducibility of the rank-four quadratic there (a product of two linear forms has rank at most two). Monic reduction in the new fourth variable gives an injection into that field-coefficient quotient. Thus the two nonzero top parts have nonzero product. Complex conjugation on real coordinates preserves degree. In particular all units are constant.

**Query test.** Any fixed outcome probability, or entry of the output density matrix on a fixed input, after at most M forward calls has degree at most 2M. Each query contributes at most two linear factors on unnormalized density matrices. Known instruments are linear and summing histories does not increase degree. This also covers integrated outcomes, since bounded-degree restrictions form a finite-dimensional space whose coefficients can be recovered by evaluation at finitely many points. The probabilities used here are unconditional.

**Polynomial representatives.** We explain why it suffices to work with polynomial vectors even though only channels are promised. Take n ≥ 2. Zero rounds would implement a continuum of distinct unitary channels with one finite program and a fixed processor. Indeed two nonproportional desired unitaries W and W′ would require ⟨p,p′⟩ I = ⟨q,q′⟩ W†W′ after choosing output phases. Their input programs would be orthogonal. Varying one gate rules this out. Also β cannot vanish at any tuple, since at zero overlap the initial image is orthogonal to Q and both kinds of phases keep it there.

The preparation implies that each local input projector is polynomial by partial trace. Each local memory has dimension at least two. With dimension one that gate could affect its compressed factor only by a phase, incompatible with arbitrary nonproportional choices of that gate. Thus the joint program space, including the flag, has dimension D ≥ 4. A phase on the output program line acts there by R = I + (ω−1)|q⟩⟨q|. By testing this module on fixed inputs and using linearity, the channel coefficients R_{ik} conjugate(R_{jl}) are polynomial. Summing over j = l recovers R_{ik} times conjugate(D−1+ω), a nonzero fixed factor. This gives the output program projector, then all its local projectors by partial trace. Fixing the other labels makes each local projector polynomial in its single gate.

A rank-one orthogonal projector with polynomial entries on one such sphere has a normalized polynomial vector spanning its range. Here are the algebra details. The complex coordinate ring, by the linear change to the four matrix entries of SU(2), is

    A = ℂ[a,b,c,d] / (ad−bc−1).

It is a unique factorization domain. The element a is prime since setting it to zero gives a Laurent polynomial ring in b and a polynomial variable d. After inverting a one has the Laurent polynomial ring in a with b,c free. Apply Nagata's criterion [13], with factorization into irreducibles following also from degree additivity. Take a nonzero column of the projector and divide out the gcd of its entries to obtain a primitive polynomial column v. All columns are proportional to v over the fraction field since the minors vanish. Their multipliers are in A by primitivity, so the projector is v w for a polynomial row w. Self-adjointness implies w = h v† over the fraction field, hence again h is polynomial by primitivity. The trace identity h(v†v) = 1 forces v†v to be a positive constant by degree additivity. Normalizing proves the assertion.

Choose these lifts for both programs. By degree additivity the maximal degree of the entries of each local projector is twice the maximal entry degree of its lift (use a diagonal entry). Hence the degrees used below are intrinsic to the rays. Write u_i and v_i for the maximum entry degrees of p_i and q_i, and set S = Σ_i u_i, T = Σ_i v_i. Changing the lifts can only alter the common phase of the compressed block.

**A joint query witness.** Test the preparation in a basis coordinate realizing degree S, obtained by choosing a maximal-degree coordinate in each input program and a nonzero flag coordinate. The success probability has degree 2S. For each nontrivial input phase supply that same coordinate as a fresh basis input and test for its return. If b is the squared modulus of the program coordinate, the return probability is

    |1 + (ω−1)b|² = 1 − |ω−1|² b(1−b).

For S > 0 its degree is exactly 4S. For S = 0 choose the program vector itself to get probability one. The output phases give 4T in exactly the same way. These experiments use the standalone interfaces, with no conditioning on success. The probability of all successes is the product by the interface requirement. Its degree is exactly 2S + 4r(S+T), even if a catalyst has been retained. Thus

    M ≥ S + 2r(S+T).                                               (4)

## 3. What can the compressed amplitude be?

Let b = |β(U)|. For unit x put s = L J_p x and choose the phase of t = J_q W x so that ⟨t,s⟩ = b. The projections of s onto Q and t onto LPL† are respectively bt and bs. Both types of phase therefore preserve their two-dimensional span (or its one-dimensional limit). In the generally nonorthogonal ordered pair s,t the successive phase updates of the coefficients use only b and the phases. More explicitly, a Q phase sends s to s + (ω−1)bt and t to ωt. A phase on LPL† sends t to t + (ω−1)bs and s to ωs. The final overlap with t is a polynomial in b vanishing at zero. For exact success its squared modulus must equal one, which has only finitely many real roots. The case b = 1 also fits by continuity. On the connected space SU(2)^n, b is continuous and hence constant. With polynomial lifts β itself is polynomial, by taking the normalized trace against W. Since β times its conjugate is a nonzero constant, the degree facts make β constant as well.

All A_i are invertible. Fix all gates to identity except gate i. Taking an order with i first, and comparing with the all-identity case, gives A_i(I)⁻¹ A_i(U) = U. Taking i last gives A_i(U) A_i(I)⁻¹ = U. Therefore A_i(I) commutes with SU(2), so

    A_i(U) = α_i U,        b = |η| ∏_i |α_i|.                      (5)

This is where the freedom to place a label at either end is used.

### Single-label bound

For normalized polynomial programs p,q of maximal entry degrees u,v and any contraction T₀ with block αU, define

    k = min(max(u,v), min(u,v)+1).

Then

    |α| ≤ cos(π/(k+2)).                                           (6)

This estimate uses the actual degrees, with no covariance, parity or particular preparation assumed. The connection with optimal unitary learning [12] is the neighboring-spin matrix. We give the amplitude proof for two arbitrary polynomial vectors.

Use D_s and d_s = s+1 as in [construction.md, Section 2](construction.md). Every degree-u polynomial on SU(2) lies in the span of the entries of D_s for s ≤ u. The four quaternion coordinates are complex linear combinations of fundamental entries. Their monomials are entries of tensor powers, which decompose by the product rule in that section. Write

    p(U) = Σ_{s,a,b} √d_s D_s(U)_{ab} f^s_{ab},
    q(U) = Σ_{t,c,d} √d_t D_t(U)_{cd} h^t_{cd}.

Define x_s² = Σ_{a,b} ‖f^s_{ab}‖², y_t² = Σ_{c,d} ‖h^t_{cd}‖², taking nonnegative roots. Both sequences have Euclidean norm one by Haar orthogonality.

Compute α by integrating half the trace of U† times the compressed operator. The pair of sectors s,t contributes zero unless |s−t| = 1, since the integral pairs D_s with D_t ⊗ D₁. For an adjacent pair let C embed the s sector isometrically into t tensor the qubit, intertwining these representations. Suppress superscripts on f,h. Orthogonality gives

    ∫ D_s(U)_{ab} conjugate(D_t(U)_{cd} U_{ij}) dU
      = conjugate(C_{ci,a}) C_{dj,b} / d_s.

Indeed the s block of D_t ⊗ D₁ is C D_s C† and the other block is orthogonal. The sector contribution is therefore

    (1/2) √(d_t/d_s) Σ_{a,d} ⟨Y_{ad}, T₀ X_{ad}⟩,
    X_{ad} = Σ_{b,j} C_{dj,b} f_{ab} ⊗ |j⟩,
    Y_{ad} = Σ_{c,i} C_{ci,a} h_{cd} ⊗ |i⟩.

The sum of squared X norms is x_s² by C†C = I. The sum of squared Y norms is (d_s/d_t)y_t² since tracing CC† over the qubit gives a scalar matrix on the t sector by invariance, of trace d_s. Cauchy–Schwarz and contractivity bound the absolute contribution by x_s y_t/2.

Only indices 0,…,k can participate because an index above the opposite cutoff plus one has no neighbor. Truncate or zero-pad both vectors to these indices. Their norms are at most one. The sum bound is the bilinear form of half the adjacency matrix of the path 0,…,k. Its eigenvectors have entries sin((j+1)lπ/(k+2)) for l = 1,…,k+1, with eigenvalues cos(lπ/(k+2)), by the two zero boundary values. Its norm proves (6). For k ≥ 1 the sine programs with degrees k−1,k realize equality. In particular k = 0 cannot occur in a successful circuit.

## 4. Optimizing lengths and rounds

A phase on Q leaves the absolute overlap with t unchanged. A phase on LPL† changes the angle to the line of t by at most 2 arcsin b. Indeed the absolute overlap of t with its phase-shifted version is |1+(ω−1)b²| ≥ 1−2b². For b ≤ 1/√2 take arccos, and for larger b use the trivial angle bound π/2. The angle between unit lines is arccos of the absolute inner product. Its triangle inequality follows by decomposing two unit vectors along the third and bounding the inner product of their perpendicular parts by Cauchy–Schwarz. Starting at angle π/2−arcsin b and ending at zero now requires

    b ≥ s_r = sin(π/(4r+2)).                                      (7)

For k_i from (6), each u_i ≥ k_i−1 and u_i+v_i ≥ 2k_i−1. With H = Σ_i k_i, equations (4)–(7) imply

    M ≥ (4r+1)H − (2r+1)n,
    ∏_i cos(π/(k_i+2)) ≥ s_r.                                     (8)

These bounds allow integer allocations without a uniform cutoff. At fixed H the product is largest for lengths differing by at most one. Indeed g(x) = ln cos(π/(x+2)) is increasing and strictly concave for x ≥ 1, since its derivative π tan(π/(x+2))/(x+2)² is positive and decreasing. Moving one unit from a larger length to a smaller one whenever the gap is at least two increases the product. For the sine construction at r = 1 this also gives the exact smallest H that clears the amplitude threshold. Use the two neighboring lengths and attenuate to 1/2 as in the construction. The catalytic upper cost for this allocation is 9H−4n. In detail, use the local contraction of construction.md with K set individually to k_i. All program states are still in label order, the target block is multiplied by the product in (8), and only the known flag angle changes. Summing the local budgets proves the count.

For n = 4096, r = 1 the minimum H is 691,293. With C_j = cos(π/(j+2)), the two adjacent balanced allocations satisfy

    C_168^931 C_169^3165 > 1/2 > C_168^932 C_169^3164.

These strict inequalities are certified by [check.py](check.py) with integer powers. It brackets π by the alternating series in 16 arctan(1/5) − 4 arctan(1/239) (the tangent addition formula gives π), then rounds the degree-six lower and degree-four upper Taylor bounds for cosine outwards. Thus the construction costs 6,205,253 calls compared with 12,435,456 from the formula in [11]. This optimizes the threshold sum H under (8). The finite query minimum may be lower than this construction cost.

For the asymptotics, put A_r = −ln s_r. Integrating tan x ≥ x gives −ln cos x ≥ x²/2. Convexity of the reciprocal square yields

    A_r ≥ (π²/2) Σ_i 1/(k_i+2)² ≥ (π²/2) n³/(H+2n)²,
    M ≥ (4r+1) π n^(3/2)/√(2A_r) − (10r+3)n.                      (9)

At r = 1 this is 5c n^(3/2) − 13n. To compare rounds uniformly, (8) and k_i ≥ 1 give M ≥ 2rn. Any sequence with bounded M/n^(3/2) thus has r = O(√n). The chord bound for sine gives A_r ≤ ln(2r+1). The subtracted term in (9), relative to its positive term, is then O(√(ln n/n)) uniformly. For r ≥ 2 the leading coefficient is at least

    (4r+1) π / √(2 ln(2r+1)) ≥ 9π / √(2 ln 5) > 5c.

The middle inequality follows by differentiation for real r ≥ 2. The strict comparison is equivalent to 81 ln 2 > 25 ln 5, which follows from 2^81 > 5^25. Applying this argument along any subsequence with bounded normalized cost excludes even intermittent improvements by larger r. Together with the joint inversion construction, this proves the theorem.

## 5. Limits of the comparison

The proof does not require the character construction to be the only way to compress one gate. It bounds every finite implementation satisfying the interfaces in Section 1. A circuit with entangled programs across labels, a collective nonfactored block, or phases implemented only on reachable intermediate states need not satisfy those interfaces. In particular the joint test in (4) would need a new justification in a circuit without those interfaces. Whether a more general solution beats n^(3/2) remains open here.
