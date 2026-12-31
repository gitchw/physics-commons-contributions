# Construction supporting the upper bounds

This companion to the [cost theorem](proof.md) credits [Yaolong Shen, #16178](https://github.com/OpenRSI-Foundation/physics-commons/issues/16178) with the prior subquadratic answer, including the cosine block and one amplification round. We spell out the shared argument to check the reversed choice of input and output degrees and the saving from leaving the final program in place. The new cost analysis appears below and in the main proof.

## 1. Statement

For n ≥ 1 define

    K = min { k ≥ 1 integer | cos(π/(k+2))^n ≥ 1/2 }.
    a = cos(π/(K+2)).
    c = π / √(2 ln 2).

**Upper bound.** There is a deterministic exact ordinary circuit for PC-91639 with n(9K − 4) forward calls. Its label sequence is fixed in advance. In particular

    m(n) ≤ n(9K − 4) = 9c n^(3/2) + O(n).

Thus the answer to the quadratic lower-bound question is **no**. Section 7 gives a smaller leading upper bound using a separate multi-copy inversion theorem. The leading coefficient in Section 7 is optimal within the modular class in the main proof. Its optimality for unrestricted ordering is unknown.

Write U = (U₁,…,Uₙ). The data space is the tensor product of the n!-dimensional order register and a single qubit. For an order σ, define

    B_σ = U_{σ(n)} ⋯ U_{σ(1)},
    W   = Σ_σ |σ⟩⟨σ| ⊗ B_σ.

We first work with SU(2). Each physical U(2) gate can be written as a scalar phase times an SU(2) representative. The circuit has a fixed number of unconditional calls to each label. Hence replacing representatives by physical gates only multiplies the total isometry by a common phase. Each desired block also picks up the same phase as every other desired block, since it uses every label once. These phases cancel in the respective channels. The circuit never has to determine them.

The construction first obtains a matrix element equal to aU for one unknown U, between two program states built with K−1 and K calls. A known operation combines these matrix elements into a single block a^n W. Two reflections turn that block into the exact output. The programs used for the reflections depend on the gates, so the accounting includes both their preparation and their reversal.

## 2. Finite program spaces and their preparation

Use normalized Haar measure on G = SU(2). Functions on G are coordinates for finite-dimensional vectors throughout. No continuous register, sampling operation or estimate of U is needed.

Let D_r(g) be the action of g on the symmetric subspace of r qubits in the normalized weight basis, with D₀ = 1. Write d_r = r+1 and χ_r = tr D_r. Define

    e_{r,b,j}(g) = √d_r · conjugate(D_r(g)_{b,j}),     0 ≤ b,j ≤ r.
    E_m = span { e_{r,b,j} | 0 ≤ r ≤ m, r ≡ m (mod 2) }.

These functions are orthonormal in L²(G). Here are the relevant representation facts and justifications.

* The diagonal subgroup has distinct weights r, r−2, …, −r. An operator commuting with D_r is diagonal in these weight lines. The infinitesimal action of the real plane rotation connects every pair of consecutive lines, with nonzero coefficient of magnitude √((j+1)(r−j)) from j to j+1, by summing single-bit flips. All diagonal entries must agree. This proves irreducibility since a proper invariant subspace would give a nonscalar orthogonal projection. Different r have different dimensions.
* Averaging D_r(g) X D_s(g)† gives an intertwiner. It vanishes for unequal r,s by irreducibility and is tr(X) I/d_r for equal r,s by the scalar property and trace. Matrix units X give the stated orthonormality and, in particular, orthonormality of the characters.
* For eigenvalues exp(±it) of g, χ_r(g) is the real sum of exp(i(r−2j)t) over j = 0,…,r. Hence χ₁χ_r = χ_{r+1} + χ_{r−1} with χ_{−1}=0. In particular D₁ ⊗ D_r is equivalent to D_{r+1} ⊕ D_{r−1}, omitting a negative index. Indeed a finite unitary representation splits into irreducibles by taking invariant orthogonal complements, and the same averaging argument gives each multiplicity by taking a character inner product. The same decomposition holds for conjugate representations. The entries of g are signed conjugates of other entries of g by its SU(2) form.

Put θ = π/(K+2) and w_r = 2 sin((r+1)θ)/√(K+2) for 0 ≤ r ≤ K, with zero boundary values w_{−1} and w_{K+1}. Then

    (w_{r−1} + w_{r+1})/2 = a w_r.

The sum of squares on the full path is 2 by the finite sine sum (sum cos(2jθ) for j = 1,…,K+1 to get −1). Each parity contributes 1. To see this, multiply the recurrence by w_r and sum on each parity separately. The two left sides equal the same half sum over edges, and a > 0.

For m = K−1 or K define a unit vector p_m(U) in E_m by

    p_m(U)(g) = Σ_{r ≤ m, r ≡ m mod 2} w_r χ_r(g†U).
    ⟨e_{r,b,j}, p_m(U)⟩ = w_r D_r(U)_{b,j} / √d_r.

The second line follows by expanding the trace. It also proves normalization by unitarity and the parity sums.

**Preparation.** Coherently prepare r with amplitudes w_r on the indicated parity. In sector r prepare a maximally entangled state of a symmetric r-qubit register and a reference of dimension d_r, with equal coefficients on matching weight indices. Put the remaining m−r query qubits in singlet pairs. Apply U to each of the m qubits of the query register, once each, regardless of r. Every singlet is unchanged because U has determinant one. Decode the symmetric weight and the fixed singlets by known unitaries, retaining r and both weight indices. This produces precisely the displayed coefficients. In particular no slot is skipped on any branch.

Use a common finite memory for the two programs, with orthogonal encodings of E_{K−1} and E_K, and include any scratch space in that memory. The initial and final known isometries in each preparation can be extended to unitaries by filling orthonormal bases. Thus the preparation has a full unitary implementation A_m(U) with one middle layer of m unconditional U calls and clean scratch on its intended input. Its adjoint on the entire memory uses a layer of m copies of U† between known unitaries. Section 6 implements these adjoints with forward calls, including on inputs outside the prepared line.

## 3. A fixed processor with a scalar block

For a two-component function f in E_{K−1} ⊗ ℂ² define

    (Mf)(g) = g f(g).

This lands in E_K ⊗ ℂ² by the product decomposition above. Pointwise unitarity proves M†M = I. All its matrix elements are fixed integrals of known functions. For example the entry between program basis functions e and e′ and bit indices j and b is the integral of conjugate(e′(g)) g_{b,j} e(g). These numbers can even be computed algebraically. Write the top row of g as (z,y) and the second row as (−conjugate(y), conjugate(z)). Haar measure is uniform on the unit sphere in ℂ² by rotation invariance. Thus the two phases are independent uniform angles and |z|² is uniform on [0,1] (normalize two independent complex Gaussians, whose squared magnitudes are independent exponentials). In the finite polynomial expansion, unbalanced powers of either variable and its conjugate integrate to zero. The integral of |z|^(2b) |y|^(2j) is b! j!/(b+j+1)!. An explicit unitary on the direct sum in input, output order is

    T = [ 0    M†       ]
        [ M    I − MM†  ].

It is self-adjoint and squares to I. Extend by the identity on extra space. Its input-to-output matrix element on the two programs is exactly

    (⟨p_K(U)| ⊗ I) T (|p_{K−1}(U)⟩ ⊗ I) = a U.             (1)

Indeed the left side is the integral of g times the product of the two real program functions. Substitute g = Uh. The characters at h† equal those at h. The result is U times an integral of h weighted by a class function. Conjugation invariance makes that integral scalar. Taking half the trace gives its scalar as

    (1/2) Σ_{r of parity K} Σ_{s of parity K−1} w_r w_s ∫ χ_r χ₁ χ_s
      = (1/2) Σ_{r of parity K} w_r (w_{r−1} + w_{r+1})
      = a.

All sums here run within 0,…,K. This is an operator identity for every U. In particular it gives the phase of the amplitude as well as its magnitude.

## 4. All orders and one exact amplification step

Make one program memory per label, in fixed label order. Include a flag qubit and define

    p = |0⟩ ⊗ p_{K−1}(U₁) ⊗ ⋯ ⊗ p_{K−1}(Uₙ),
    q = |0⟩ ⊗ p_K(U₁)     ⊗ ⋯ ⊗ p_K(Uₙ).
    J_p x = p ⊗ x,     J_q x = q ⊗ x,
    P = J_p J_p†,      Q = J_q J_q†.

Here x can be any data vector. Let T_i be T on program i and the target. Conditional on σ, apply T_{σ(1)} through T_{σ(n)} in that chronological order. Also rotate the flag by a fixed real unitary whose top left entry is 1/(2a^n), possible by the choice of K. Call the resulting unitary L. The finite direct sum over σ is a known operation with zero queries. Its adjoint is known too.

In the matrix element between the two program products, each memory occurs in just one processor, so it can be contracted there. The target factors retain their order. Equation (1) gives a^n B_σ before the flag factor for each σ. Consequently

    J_q† L J_p = W/2.                                             (2)

Both program products are independent of σ. No part of this argument measures the order or selects a black-box label in superposition.

Starting with J_p x, apply, in chronological order,

    L,   I − 2Q,   L†,   2P − I,   L.                            (3)

For s = J_p x and t = J_q W x, equation (2) and its adjoint give QLs = t/2 and PL†t = s/2. After the first three operations the state is s − L†t. Its projection onto P is s/2, so the fourth operation yields L†t. The final operation gives exactly t. This is a two-subspace form of oblivious amplitude amplification [6]. There is no probability of a failure outcome.

For each of P and Q the reflection is implemented by reversing the corresponding full program preparation, flipping a known phase using the joint zero test on the flag and **all** program and preparation registers, then preparing forward again. Choose the indicated sign for each reflection. The test is coherent and acts trivially on the data. The separate inverse catalysts of Section 6 are spectators of this test. Reflecting each label separately would generally give a different operator.

The final state factors as q ⊗ Wx, together with the returned catalysts. Tracing out these systems therefore takes every operator

    |σ⟩⟨τ| ⊗ X    to    |σ⟩⟨τ| ⊗ B_σ X B_τ†,

including σ ≠ τ. Tensoring the circuit identities with the identity on a reference gives the same conclusion with arbitrary reference entanglement.

## 5. Forward budget

For each label initialize one inverse catalyst at a cost of one call. The update below costs three forward calls per inverse use. The same catalyst works for both reflections.

| Operation | Forward calls per label |
| --- | ---: |
| Prepare the input program | K−1 |
| Initialize inverse catalyst | 1 |
| Reverse and restore the output program for Q | 3K + K |
| Reverse and restore the input program for P | 3(K−1) + (K−1) |
| Known processors, flag and phase tests | 0 |
| Total | 9K−4 |

Each row can visit labels in a fixed order, serializing every parallel layer. In particular, the problem permits every call in this implementation even with no feedback. The finite memory and known gates can be large. The bound concerns queries alone.

Equivalently K = ceil(π/arccos(2^(−1/n))) − 2. Since cos x = 1 − x²/2 + O(x⁴) at zero and 2^(−1/n) = 1 − (ln 2)/n + O(n^(−2)), we get K = c√n + O(1). This proves the upper bound and m(n)/n² → 0. One may always take the smaller of this budget and the conventional common-word construction for small n.

**Finite separation.** For n = 4096 the cutoff is 169. With z = (22/7)/171 and y = (314/100)/170, rational arithmetic gives

    2(1 − z²/2)^4096 > 1,
    2(1 − y²/2 + y⁴/24)^4096 < 1.

The inequalities follow by integer powering as reproduced in check.py. Since 3.14 < π < 22/7 and the alternating cosine series bounds apply, these certify the threshold and the failure at 168. The circuit uses 4096 · 1517 = 6,213,632 calls. Every word covering all permutations has length at least n(n+1)/2 = 8,390,656. Indeed greedily extend a prefix by the remaining symbol whose next occurrence is latest, always using the earliest embedding of the prefix. Every remaining symbol must still occur, or a permutation extending the prefix is missing. Each extension therefore costs at least the number of remaining symbols. This comparison illustrates why a coverage requirement would exclude valid qubit circuits.

## 6. A forward-only realization of the inverse layer

For completeness we give the algebra for the known catalytic cost [7], using the Pauli construction of [8, Appendix B] in a form that makes reuse explicit. All operators in this section act for a **single** fixed label. Write V = U†, let σ_j run over I,X,Y,Z for j = 0,1,2,3, and put U_j = σ_j U σ_j, V_j = σ_j V σ_j. The SU(2) identity U + V = tr(U) I and Pauli averaging give

    U_j + V_j = U + V,     Σ_j U_j = Σ_j V_j = 2(U+V).

Use a four-valued index. D = diag(U₀,U₁,U₂,U₃) costs one ordinary call by conjugating it by known index-controlled Paulis. Let H = J/2 − I for the 4 by 4 all-ones matrix J, and R = diag(−1,1,1,1). Both are known unitaries. Write a four-entry column of operators for the isometry acting on an arbitrary input qubit. Applying D then H to a uniform index gives

    v = (V, V₁, V₂, V₃)ᵀ / 2.

There is a fixed decoding C with Cv x = |c_V⟩ ⊗ x. Indeed expand V = Σ_l c_l σ_l and set F_{jl} = ±1/2 with the sign determined by σ_j σ_l σ_j = ±σ_l. This real symmetric Hadamard matrix is orthogonal by the Pauli sign table. Applying F to the index gives entries c_l σ_l x. Applying the known indexed Pauli removes σ_l and leaves the normalized coefficient vector |c_V⟩. This prepares the catalyst with one forward call on any fixed initial qubit. Conversely C† encodes it with any fresh input into v.

Define S by routing around one D. Introduce a flag initially zero. Exchange the basis vector |0,0⟩ (flag, index) with the unit vector

    (|1,1⟩ + |1,2⟩ + |1,3⟩)/√3,

fixing the orthogonal complement. Flip the flag, apply D independent of the flag, then undo the exchange. On columns (A,B₁,B₂,B₃)ᵀ for which U_i B_i = B is independent of i = 1,2,3, the flag is again zero and the new column is

    (√3 B, U₁ A/√3, U₂ A/√3, U₃ A/√3)ᵀ.

Indeed the original three entries now occupy the uniform flag-one line after D, and the old first entry has spread over the other three flag-zero slots. This specifies a physical unitary even off the indicated subspace.

Starting from v apply S, H, D, R, H, S, H in that order. To verify the update, suppress a common denominator 2√3 and use subscript i for each of the last three rows.

| After | First row | Row i, i = 1,2,3 |
| --- | --- | --- |
| S | 3I | U_i V |
| H | V² − I | I + V_i V |
| D | V − U | U_i + V |
| R | U − V | U_i + V |
| H | 3V | V_i |
| S | √3 I | √3 U_i V |
| H | √3 V² | √3 V_i V |

For example H subtracts each row from half the sum of rows. After the first S that half sum is 2I + V². The first and second S use U_i V_i = I, so both flags clear. The final four-entry column, restoring the denominator, is vV. Decoding by C leaves the same catalyst and outputs Vx. The two S operations and the middle D use exactly three forward calls. Linearity proves the update also for an entangled qubit, and allows reuse on every subsequent inverse slot.

## 7. Matching the modular lower coefficient by joint inversion

The preceding proof stands on its own. A sharper upper constant follows by importing the upper bound of Chen [10, Eq. (1) and Appendix C]. Write Q_inv(r) for the cost of simultaneously applying (U†) raised to the r-fold tensor power, with Q_inv(0) = 0. The preprint gives fixed-order forward circuits with

    Q_inv(r) ≤ r + ln r + (9π² ln r)^(1/3) + O(ln ln r)    as r → ∞.

All r inputs of each reversed preparation layer in Section 2 are available together. We can use the result once for r = K and separately for r = K−1 per label. Each use is unconditional and the exact channel acts on the entire r-qubit input including its correlations. No controlled version of the inversion circuit is necessary. This replaces the catalyst and all its updates, yielding

    m(n) ≤ n [3K − 2 + Q_inv(K) + Q_inv(K−1)]
         ≤ 5c n^(3/2) + n ln n + O(n (ln n)^(1/3)).

The known four-call optimum for one exact inverse [7,9] and the three-call marginal cost with a retained catalyst under sequential delivery [7,10] concern different input availability. They impose no lower constant here. The improvement in this section uses the cited multi-copy theorem as an external result. It is unnecessary for the negative answer to PC-91639.
