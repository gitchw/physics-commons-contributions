# A constant comparison for quantum state redistribution with feedback

**Physics Commons PC-91593 · Partial result.** All logarithms are binary. We use the pure target and the squared fidelity of the averaged output. Section 1 states the source conditions and result. Sections 2–5 prove the finite-block comparison. Section 6 gives a single-letter formula. Section 7 evaluates classical and entangled sources on which feedback strictly helps at every rate below threshold. References are in Section 8.

## 1. Source conditions and theorem

Write Y = BC for Bob's *final* space. The original state is any pure extension by A of the following marginal. Use orthogonal direct sums R = ⊕ₓ Rₓ and Y = ⊕ᵧ Yᵧ, of dimensions dₓ and Dᵧ per summand. Write π for the normalized identity on the indicated space. We require two decompositions, in the same R sectors.

```text
ρ_RB = Σ_{x,b} a(x,b) π_Rₓ ⊗ |b⟩⟨b|,                 (1)
ρ_RY = Σ_{x,y,j} p(x,y,j) P_xyj / k_xyj.               (2)
```

Here b ranges over one orthonormal basis of the initial B. Within Rₓ ⊗ Yᵧ the P_xyj are mutually orthogonal projections of positive ranks k_xyj, with

```text
Tr_Y(P_xyj / k_xyj) = π_Rₓ,     Tr_R(P_xyj / k_xyj) = π_Yᵧ.   (3)
```

The laws a,p come from the same source, so tracing C in (2) gives (1). In particular their x marginals agree. We may complete the projections in each rectangle with the nonzero complementary projection of weight zero. Subtraction in (3) verifies this convention, including rectangles of zero probability. Put

```text
z = (y,j),        h(j|x,y) = k_xyj / (dₓ Dᵧ).
```

Thus h is a probability law for each x,y. Alphabets with varying ranges can be padded with forbidden symbols of probability zero. Only allowed indices are used. The letters b and y are separate. In particular y need not preserve b. The splitting Y = ⊕ᵧ Yᵧ can be chosen jointly on BC.

**Theorem.** For every such source, every number of copies n ≥ 1 and every integer m ≥ 0 of worst-case forward classical bits,

```text
f_NS(n,m) / (4 − 2/M) ≤ f_EA(n,m) ≤ f_NS(n,m),   M = 2^m.    (4)
```

Here and below the second argument of f denotes a *bit count*. Both sides have free classical feedback. Hence the exponents in the question agree at every r ≥ 0 with m = floor(nr). Their common value is

```text
min_θ  D(θ_XB || a) + D(θ_XYJ || p)
       + [ I_θ(X:Y | B) + D(θ_J|XY || h | θ_XY) − r ]₊.      (5)
```

The minimum is over joint laws of the classical labels X,B,Y,J with finite displayed divergences. B and Y in (5) denote labels even when the physical space Y is quantum. The last divergence is the average over x,y of the divergence of the conditional laws. The positive part is max(0,·).

All product-basis classical ρ_RBC satisfy the hypotheses by using one-dimensional sectors and y = (output b, c). For a quantum example take x,b binary with a strictly positive nonproduct law a, let Rₓ and C be qubits and Y_b = |b⟩ ⊗ C. In each (x,b) use the four Bell projections with arbitrary conditional probabilities, for instance (7,1,1,1)/10 for x = b and (4,3,2,1)/10 otherwise. Each normalized projection has both partial traces π. In the first case its mixture has Bell overlap 7/10, larger than the product-state maximum 1/2 (by Cauchy–Schwarz), so the marginal contains entanglement. The spectrum need not be flat. More generally (3) allows higher-rank subspaces. There is no restriction on the choice of purification by A.

**Overlap with earlier work.** [Soga, #16266] gives the stronger factor M/(2M−1) on the product-diagonal subclass, including an arbitrary common reference basis and an arbitrary output basis on BC. We claim no advance on that comparison or on its orthogonal-label second-order result. Entanglement across R versus BC in the example above excludes any such product diagonalization, even allowing a joint change of basis on BC. Our extension uses local flatness of subspace projectors, a matrix contraction estimate and a coherent quantum operation within each selected port. The index itself can be classical. Section 7.1 uses the classical intersection to evaluate the feedback exponent for a source of [SW]. Section 7.2 adds an entangled family and proves strict feedback advantage throughout its subthreshold interval.

## 2. A scalar optimization at the actual message budget

First work with one source of arbitrary dimensions. Put M = 2^m. Optimize over stochastic q(y|b) and nonnegative t(z|x,b) satisfying

```text
Σ_z t(z|x,b) ≤ 1,      t(y,j|x,b) ≤ M q(y|b) h(j|x,y).         (6)
```

Define

```text
S(x,z) = Σ_b a(x,b) t(z|x,b),
G(M)   = max_{q,t} Σ_{x,z} √(p(x,z) S(x,z)).                  (7)
```

A maximum exists by compactness. We prove

```text
G(M)² / (2 − 1/M) ≤ f_EA ≤ f_NS ≤ 2 G(M)².                           (8)
```

One should not interpret t as a measured trajectory of the source. Its square roots will specify coherent maps. The cap in (6) pays for the ranks of the quantum projections as well as the classical label.

### A scalar lemma

Let L be a complex contraction from columns b to rows z in Euclidean norm. Let nonnegative caps c_zb satisfy

```text
Σ_b |L_zb|² / c_zb ≤ 1   for each z.                          (9)
```

A zero cap requires a zero entry, with that term omitted. For nonnegative u_z,v_b let

```text
F = max Σ_z u_z √s_z,      s_z = Σ_b v_b² t_zb,
    0 ≤ t_zb ≤ c_zb,        Σ_z t_zb ≤ 1 for each b.
```

Then |uᵀ L v| ≤ √2 F.

**Proof.** Remove zero-weight rows and columns, and rows supported on no remaining column. These operations preserve the scalar objective and pairing and can only relax the norm bounds. The empty case is immediate. At a maximizing t all s_z are positive. Otherwise mixing in an allocation positive on every reachable row gains order √ε on a missing row and loses at most order ε elsewhere.

Put w_z = u_z/√s_z. The first-order inequality along every feasible segment says t also maximizes Σ_z w_z s_z, whose value there is F. For each column fill in decreasing order of w until the unit capacity or all caps are exhausted. This solves the linear problem by exchange. Taking λ_b equal to the cutoff weight (zero if all caps fit) gives

```text
F = H + K,
H = Σ_b v_b² λ_b,         K = Σ_{z,b} v_b² c_zb (w_z − λ_b)₊,
Σ_z u_z²/w_z = F.                                             (10)
```

Indeed each column has upper bound λ_b + Σ_z c_zb (w_z − λ_b)₊ before multiplying by v_b², attained by the fill rule, also with ties.

Split the pairing entrywise with multipliers g_zb = min(1, λ_b/w_z) and 1 − g_zb. For the g term transfer factors to the outside vectors u_z/√w_z and v_b√λ_b. The residual multiplier on L is

```text
min(w_z,λ_b) / √(w_z λ_b).
```

This is an inner product of normalized indicators of [0,w_z] and [0,λ_b] in L², taking the zero vector when λ_b = 0. Multiplication by this matrix entrywise preserves the contraction bound. Indeed embed each column basis vector with its indicator, apply L tensored with the identity, then project with the row indicators. This term is at most √(F H) in modulus.

For the remaining term use (9) within each row, then Cauchy–Schwarz across rows. Its modulus is at most

```text
Σ_z u_z √(Σ_b v_b² c_zb (1 − g_zb)²)
 ≤ √F √(Σ_{z,b} w_z v_b² c_zb (1 − g_zb)²)
 ≤ √(F K),
```

since w_z (1 − g_zb)² ≤ (w_z − λ_b)₊. Adding gives √2 F by (10). This proof permits interference and arbitrary complex phases in L.

The constant √2 in this scalar lemma cannot be reduced uniformly. With a single row, take u = 1, v = (√N,1), caps (1/N,N) and L = (1,√N)/√(N+1) for N > 1. Both norm constraints hold with equality, F² = 2 and |Lv|²/F² = 2N/(N+1). This only tests the scalar lemma. It gives no separation between protocol classes.

## 3. Canonical purifications and the NS bound

Use an input register U on Alice's side, a direct sum of copies of a dₓ-dimensional space indexed by (x,b). The input purification is

```text
|in⟩ = Σ_{x,b} √a(x,b) |Φₓ⟩_{Rₓ,U_xb} |b⟩_B ,
```

where Φₓ is the normalized maximally entangled vector in fixed matching bases. Use a target Alice register V = ⊕_{x,z} V_xz with dim V_xz = k_xyj. Purify P_xyj/k_xyj using an orthonormal basis of its range and the matching basis in V_xz, with coefficients 1/√k_xyj. Denote this vector by φ_xz. By (3) it is

```text
|φ_xz⟩ = (I ⊗ W_xz)|Φₓ⟩,      W_xz : ℂ^{dₓ} → V_xz ⊗ Yᵧ
|out⟩  = Σ_{x,z} √p(x,z) |φ_xz⟩,
```

where W_xz is an isometry. Equivalently, tracing V_xz from the unnormalized vectorization of W_xz gives dₓ P_xyj / k_xyj on the input copy and Yᵧ. We order vectorizations input first, so this uses the same basis as Φₓ. In particular Tr_V W_xz W_xz† = (dₓ/Dᵧ) I_Yᵧ.

These representations just change Alice's local coordinates, separately at input and output. Schmidt bases give isometries between the occupied purifying supports. Extend each direction to a channel by sending unused subspaces to a fixed state. For output conversion the support branch preserves the entire tested overlap and extra branches add nonnegative terms. Applying this in both directions shows equality of optimal fidelities with the physical problem. In particular the reduction does not give either party access to R.

Take an arbitrary allowed NS protocol in these coordinates with averaged channel Λ from UB to VY. We use [GBT, Theorem 6.1, in particular Lemma 6.2 and Proposition 3.4]. With unnormalized Choi operators J there is a channel N from B to Y such that

```text
Tr_V J(Λ) ≤ M I_U ⊗ J(N).                                    (11)
```

This is the forward-message domination bound for finite adaptive protocols, including staggered NS box uses. Replacing each paid bit by an independent guess costs a factor two in CP order and leaves no forward signalling after all replacements. One counts at most m paid bits on each path, with unused positions padded under the bit protocol convention. No additional signal can be sent by the choice of message length or timing.

A contraction T from UB to VY realizes the square root of the protocol fidelity as its absolute overlap and obeys (11) with J(Λ) replaced by |T⟩⟩⟨⟨T|. Indeed take a unit linear combination of Kraus operators aligning their overlaps with the pure target. Complete the coefficients to a unitary on Kraus indices. Then T is one Kraus operator and the modulus squared of its overlap is the sum of all original squared moduli. The zero case is immediate.

For fixed x define the matrix

```text
L^x_zb = ⟨φ_xz| (I_R ⊗ T) (|Φₓ⟩_{Rₓ,U_xb} |b⟩_B).
```

It is a contraction by orthonormality on both sides. The total amplitude is Σ_{x,z,b} √p(x,z) L^x_zb √a(x,b), since distinct x live in orthogonal reference spaces. Let q(y|b) = Tr[Π_Yᵧ N(|b⟩⟨b|)] where Π is the sector projection. The key row estimate is

```text
Σ_b |L^x_zb|² / q(y|b) ≤ M k_xyj / (dₓ Dᵧ).                   (12)
```

To see it, fix x,z and abbreviate d = dₓ, D = Dᵧ, k = k_xyj. Split W_xz into k matrices W_i from the d-dimensional space to Yᵧ by taking components in V_xz. Similarly T_ib is the component of T with input U_xb and |b⟩, output basis i of V_xz and Yᵧ. Thus

```text
d L^x_zb = Σ_i Tr(W_i† T_ib),    Σ_i W_i W_i† = (d/D) I_Yᵧ.
```

For arbitrary complex α_b test (11) for T on each of the k vectors

```text
v_i = Σ_b conjugate(α_b) Σ_l |x,b,l⟩_U |b⟩_B ⊗ W_i|l⟩_Y .
```

On the left keep only output component i from the trace over V. On the right I_U removes cross terms between different b and different l. Summing over i gives

```text
Σ_i |Σ_b α_b Tr(W_i† T_ib)|² ≤ M (d/D) Σ_b |α_b|² q(y|b).
```

Cauchy–Schwarz in i bounds d² |Σ_b α_b L^x_zb|² by k times this right side. Duality of weighted Euclidean norms gives (12), including forced zeros at zero q.

Now apply the scalar lemma separately for each x with u_z = √p(x,z), v_b = √a(x,b) and c_zb = M q(y|b) h(j|x,y). The same q works for all x. The choices of t for different x are independent for fixed q. Summing and squaring proves the upper bound in (8).

## 4. A weighted measurement on quantum ports

Fix feasible q,t in (6). The input has matching b controls. Bob keeps his original b coherent and, controlled on b, prepares M identical pure pairs Ω_b on E and a port of type Y, with E a copy of Y. In bases adapted to the y sectors put

```text
σ_b = ⊕ᵧ q(y|b) π_Yᵧ,
|Ω_b⟩ = Σ_{y,l} √(q(y|b)/Dᵧ) |y,l⟩_E |y,l⟩_Y .
```

Bob teleports all E halves to Alice. This uses free classical feedback and preshared entanglement independent of the source. In particular these pairs are prepared by local operations during the protocol, with no initial source-dependent assistance. Corrected teleportation is the identity channel on the teleported subsystem, including its correlations with the controls.

Alice works coherently controlled on x,b. Fix such a pair for the next calculations, denote her d = dₓ input by H, write σ = σ_b, and set

```text
μ_z = q(y|b) k_xyj / (d Dᵧ),    t_z = t(z|x,b),
g_z = t_z / (M μ_z) if μ_z > 0, and 0 otherwise.
```

Thus 0 ≤ g_z ≤ 1 and t_z = M μ_z g_z. Write k = k_xyj when z is fixed. Use the coefficients of the normalized target vector φ_xz in Section 3 to define a map B_z from H ⊗ E to V_xz, zero outside Eᵧ, by

```text
(B_z)_{a,rl} = √k ⟨r,a,l|φ_xz⟩,                             (13)
```

where r,a,l index Rₓ,V_xz,Yᵧ in that order. These coefficients are not conjugated. Since the purifying vectors for a given z have equal weights, B_z B_z† is the identity on V_xz. Its initial projection F_z = B_z† B_z is the transpose of P_xyj on H ⊗ E. For fixed x the F_z are pairwise orthogonal. Flatness gives

```text
Tr_E[(I_H ⊗ σ) F_z] = μ_z I_H .
```

Place F_z on H and E_i, tensored with identities on all other E registers, and call it F_iz. Use the analogous placement B_iz, which consumes H and E_i and leaves the other E registers. On H and all M halves define

```text
D = Σ_{i=1}^M Σ_z g_z F_iz,          A_iz = √g_z B_iz D^(−1/2).
```

The inverse is zero on the kernel. For a fixed i the maps A_iz are stacked coherently into orthogonal V_xz output spaces, yielding one A_i. Across different x the corresponding V spaces are orthogonal as well. Keep Alice's b label. Since Σ_i A_i† A_i = D^(−1/2) D D^(−1/2) is the support projection of D in each controlled block, this defines a valid instrument after a complementary Kraus term is added. A private failure space can be appended for this completion, with a fixed local output on failure. Assign the extra term index 1. The index i is measured and sent in exactly m classical bits. There is no message for z, x, b or a success flag. Bob routes the i-th port to his designated output and teleports all unused ports and his old b control to Alice.

### Per-index estimate

For each i,z with g_z > 0 project every unused pair back onto Ω_b, which Alice can do locally after the return. Let α_iz be the amplitude against φ_xz after A_iz and this projection, starting with Φₓ and the M pairs, without any a(x,b) weight. Define the density operator on H and the E halves

```text
τ_iz = (F_z / k)_{H E_i} ⊗ σ^{⊗(M−1)}_{E_except_i}.
```

Then

```text
α_iz = √(g_z μ_z) Tr[τ_iz D^(−1/2)].
```

Indeed contraction with each unused pair inserts the diagonal weights of σ on its E index. On the selected pair and input the common amplitude is √(q(y|b)/(d Dᵧ)). The target bra and (13) give the matrix B_z† B_z / √k inside the trace. Combining these factors yields the displayed expression. This computation tests an amplitude, without replacing the coherent target by a mixture of its sectors.

The support of τ_iz lies in the support of D since D ≥ g_z F_iz. The same-port contribution to Tr(τ_iz D) is g_z by orthogonality. For another port the partial trace identity above gives Σ_w g_w μ_w = Σ_w t_w/M, irrespective of correlations with H. Thus

```text
Tr(τ_iz D) = g_z + (1−1/M) Σ_w t_w ≤ 2−1/M =: κ.
```

Apply scalar Jensen to the positive eigenvalues of D with weights from τ_iz for the convex function λ ↦ λ^(−1/2). It follows that α_iz is real nonnegative and

```text
α_iz ≥ √(t_z / (M κ)).
```

The same bound holds with both sides zero for g_z = 0. Commutativity of projections belonging to different ports was never assumed.

## 5. Erasing the old label and averaging all outcomes

The projection of the unused pairs is one contraction controlled on b, with b retained and no extra record on that component. Alice now has both copies of b. Reduce their diagonal span isometrically to one label. For each V_xz separately Alice applies the bra on b with coefficients

```text
√(a(x,b) t(z|x,b) / S(x,z))
```

when S(x,z) > 0, and the zero bra otherwise. The norm is at most one in each orthogonal output sector. Complete all contractions to channels. The tested component of index i has overlap with the full pure target at least

```text
Σ_{x,z,b : S(x,z)>0} √p(x,z) √a(x,b)
    · √(a(x,b) t(z|x,b) / S(x,z)) · √(t(z|x,b)/(M κ))
= Σ_{x,z} √(p(x,z) S(x,z)) / √(M κ).
```

This uses the amplitude bound separately for each x,b,z. Distinct sectors remain orthogonal and the selected component has no residual label recording which input b contributed. Alice's operations are controlled on her own registers, never on R. Each i is a distinct classical outcome, so its squared unnormalized overlap adds to the averaged fidelity. Summing over M indices cancels the factor 1/M. All complementary Kraus terms contribute nonnegative overlaps. No success conditioning or extra forward bits are used, including at M = 1. The protocol is finite for every block, though the auxiliary spaces can be very large. Maximizing proves (8).

The decompositions (1)–(3) tensorize by taking product sectors and product projections, even if different products share an eigenvalue. Applying (8) **once to the entire block** gives (4). Consequently the difference of normalized negative log fidelities is between zero and 2/n. The scalar value is positive by using full-support q and sufficiently small positive allocations on the target support. This proves equality also at zero rate and at the threshold.

## 6. Evaluation by types

Use (7) on n copies, M = 2^floor(nr), with arbitrary block kernels. Write G_n for this optimum. We include details because squaring the amplitude, allowing label changes, and sorting the spectral indices j each affect the formula.

Simultaneously permuting all n positions in q and t preserves feasibility. Averaging the pair over permutations does not decrease the objective by concavity of the square root. For invariant kernels q is constant per output string within a conditional type given the input string, and similarly for t. For a joint type θ of (x,b,y,j) write

```text
N₁ = |type class of y given b|,    N₂ = |type class of (y,j) given (x,b)|,
ℓ  = Σ_{x,y,j} θ(x,y,j) log(1/h(j|x,y)).
```

Here these classes are for fixed conditioning strings of their indicated types. Then q per string is at most 1/N₁. The mass t can assign to the indicated conditional type for each (x,b) string pair is at most

```text
L_θ = min(1, N₂ M 2^(−nℓ) / N₁).                              (14)
```

Conversely for any single such θ take q uniform on the indicated conditional type of y for every b string of its type, arbitrary stochastic elsewhere. Use t uniform with total mass L_θ on the indicated conditional type of (y,j) for each (x,b) pair of its type, zero elsewhere. This is feasible, since its y projections meet that very q type.

Group the terms defining S by joint type. For a fixed θ the resulting subdistribution on (x,y,j) strings has mass at most

```text
a^n[type θ_XB] L_θ
```

and lies in type θ_XYJ. Cauchy–Schwarz bounds its contribution to the amplitude by

```text
B_θ = √(p^n[type θ_XYJ] a^n[type θ_XB] L_θ).
```

The single-type construction attains this value since both measures on that output type are uniform by permutation symmetry. Thus max B_θ ≤ G_n ≤ Σ B_θ, using subadditivity of the square root for the upper bound. Types of zero source or target probability contribute zero.

There are at most (n+1) to the power of the joint alphabet size types. A conditional type count has log equal to n times its conditional entropy up to O(log(n+1)), uniformly for these fixed alphabets. This follows by writing the count as a product of multinomial coefficients and comparing log(k!) with the integral of log t on [1,k], with 0! = 1. Multiplying an ordinary count by a single sequence probability likewise gives log type probability −n times the divergence up to O(log(n+1)). In (14) the normalized negative log therefore contributes the positive part of

```text
H_θ(Y|B) − H_θ(Y,J|X,B) + ℓ − r
= I_θ(X:Y|B) + ℓ − H_θ(J|X,Y,B) − r
```

up to O(log(n+1)/n), including the floor. The other factors of B_θ² give the two divergences in (5). This yields the minimum over all joint laws in the limit. Indeed the finite-support constraints define a closed face, the expression is continuous there, and rounding probabilities on that face to counts of total n approximates every law.

Finally replace θ by θ_XBY θ_J|XY. This preserves both displayed marginals in the divergences, I(X:Y|B) and ℓ, and can only increase H(J|X,Y,B). Now ℓ − H(J|X,Y) is the conditional divergence in (5). Conversely this replacement realizes that entropy for any consistent pair of marginals. This proves (5) using (8). In the classical case h = 1 on the sole j. The NS exponent there is already covered by [GBT, Theorems 5.1 and B.6]. The new scope of the comparison and evaluation here is the quantum class (1)–(3).

## 7. Strict feedback advantage below threshold

### 7.1 The erased-letter source

Consider the *erased* example of [SW, Appendix A.2, (A.7)–(A.12)]. Their transferred A and retained C are interchanged relative to this problem. Let x be two independent uniform letters from an alphabet of size d = 125. Independently choose i = 1 with probability p₁ = 4/5, otherwise i = 0 with p₀ = 1/5. The classical R label is x. Bob initially has (i, prefix of x of length i). The transferred register holds i and a blank for i = 0 or the second letter for i = 1. Alice keeps a purifying record (x,i). The coherent pure state has amplitudes √pᵢ/d. After a local relabelling Bob's target is (k, prefix of x of length 2k), with k distributed as i. In (5) the old and new labels i,k are free to couple. Use L = log d and write D_bin for binary relative entropy.

**Exact feedback exponent.** For both models it equals

```text
min_{0 ≤ v ≤ 1} D_bin(v || p₁) + [v L − r]₊
= max_{0 ≤ s ≤ 1} { −log Z_s − s r },    Z_s = p₀ + p₁ d^(−s).   (15)
```

Indeed for any admissible θ write u = Pr(i=1), v = Pr(k=1). The output divergence is at least D_bin(v || p₁) by the chain rule. Let U be the prefix of length i, so B = (i,U). Because B is fixed by X,i on this support, the input divergence is

```text
D_bin(u || p₁) + 2L − H_θ(X|i)
= D_bin(u || p₁) + (2−u)L − H_θ(X|B) + [uL − H_θ(U|i)].
```

The bracket is nonnegative, since the prefix is empty at i = 0 and takes at most d values at i = 1. It vanishes for a conditionally uniform prefix. Drop the bracket for a lower bound. Adding I_θ(X:Y|B) then replaces H_θ(X|B) by H_θ(X|B,Y), which is at most E_θ[2−max(i,2k)] L by the known prefixes. Thus the input divergence plus the information is at least E_θ[(2k−i)₊] L ≥ vL. Nonnegativity of the input divergence now gives the desired lower bound even with the positive part. The minimizer can be taken with v ≤ p₁, since larger v cannot improve either term. For such v couple i,k independently of uniform x with u = p₁, k ≤ i and Pr(k=1) = v. With uniform x independent of i,k the prefix is conditionally uniform and the unknown suffix is uniform given the observed prefixes. The input divergence vanishes, the output divergence is D_bin(v || p₁), and the information is vL. This proves the minimum.

For the equality with the maximum, putting v_s = p₁ d^(−s)/Z_s gives

```text
D_bin(v || p₁) + s v L = D_bin(v || v_s) − log Z_s .
```

Choose s = 1 for r ≤ v₁ L, s = 0 for r ≥ p₁ L, and otherwise solve v_s L = r. In each case v = v_s attains the bound with the positive part. In particular the zero-rate base is Z₁ = 129/625.

**Strict one-way loss throughout 0 ≤ r < p₁ L.** Here compare with the auxiliary model EA→ having no feedback. We use the one-way converse [SW, (3.2), (3.6)] with new choices of its four weights. A classical budget of m bits without feedback can be simulated by a single quantum message of dimension 2^ceil(m/2) with shared entanglement, by sending the padded transcript with dense coding. Bob can defer his operations until the transcript arrives. Thus a squared weighted norm upper bound U_s at order parameter 0 < s < 1 gives

```text
E_EA→(r) ≥ −log U_s − s r.                                    (16)
```

For transparency, take label masses w_i on each input side and t_k on each output side, uniform within each label on its respective support. In the matrix of [SW, (A.8)] each nonzero entry has magnitude √(pᵢ pₖ)/d². The column (x,i),(x,k) determines the row, so distinct rows are orthogonal. A compatible row has d^(2−max(i,2k)) entries. Divide the squared entries by the four weights

```text
(w_i/d²)^(1−s) (t_k/d²)^s (w_i/d^i)^s (t_k/d^(2k))^(1−s).
```

This gives squared row norms

```text
(pᵢ pₖ / (w_i t_k)) d^(−max(i,2k) + s i + (1−s) 2k).           (17)
```

For 0 < s < 1 set a = min(s/2, 1−s), c = s−a, both positive. Choose

```text
w_i = pᵢ d^(−a i)/Z_a,      t_k = pₖ d^(−c k)/Z_c.
```

After dividing (17) by Z_a Z_c the four values in row-major order are 1, d^(c−2s), d^(a+s−1), 1. All are at most one. Hence take U_s = Z_a Z_c. Moreover

```text
Z_s − Z_a Z_c = p₀ p₁ (1−d^(−a))(1−d^(−c)) > 0.
```

Whenever the maximizer in (15) is interior, (16) at that s strictly exceeds (15). For an optimizer at s = 1 instead use s = 2/3 in (16). Then U_s = (9/25)² = 81/625 < 129/625 = Z₁, and subtracting 2r/3 costs at most r. This covers the entire range below p₁ L. The choice s = 2/3 and the source are from [SW]. The common feedback formula, comparison with it for every interior maximizing order and resulting full interval are the application here. This separates EA→ from EA with feedback, while (4) equates the two exponents asked about.

### 7.2 An entangled version with two different projection ranks

The full interval phenomenon persists outside the product-diagonal subclass. Use the same d, p₀, p₁, x and flag preparation as in Section 7.1. Add a reference qubit R₀ and a transferred qubit C₀. Conditional on x and flag k the marginal on R₀ C₀ is P_xk / K_k, where

```text
K₀ = 3,   P_x0 = I − |β_x⟩⟨β_x|,      K₁ = 1,   P_x1 = |γ_x⟩⟨γ_x|.
```

Here β_x and γ_x are arbitrary maximally entangled two-qubit vectors, allowed to depend on x. The full marginal is block diagonal in the original classical x and output flag with prefix, with weights pₖ/d² at each x,k. Alice retains a purification as in Section 3. The original B still contains just the input flag and prefix. Tracing out the transferred registers gives (1) with π on each R₀, because both normalized projections satisfy (3). In (2) use the output flag and prefix as y, C₀ as its quantum sector, and assign all conditional weight to the indicated projection. The complementary spectral label has zero target probability. A local projection onto a fixed x and compatible k = 1 leaves a Bell state across R versus BC. Hence the marginal cannot be product-diagonal across this cut.

Write

```text
c_k = log(4/K_k),    L′ = L + c₁ − c₀ = log 375,
Z(t) = p₀ + p₁ 2^(−t).
```

**Claim.** With feedback both exponents are

```text
min_{0 ≤ v ≤ 1} D_bin(v || p₁) + [c₀ + v L′ − r]₊
= max_{0 ≤ s ≤ 1} { −log Z(s L′) + s(c₀ − r) }.                 (18)
```

They are strictly smaller than the forward-only EA exponent at every 0 ≤ r < c₀ + p₁ L′.

For (18), the new conditional divergence in (5) is exactly (1−v)c₀ + v c₁ because J is forced on each supported x,y. The prefix lower bound and attaining coupling in Section 7.1 are unchanged. Apply the same binary tilt identity with L′ and r−c₀, allowing a negative shifted rate in this algebraic expression only. The optimizer is s = 1 for r−c₀ ≤ L′ p₁ 2^(−L′)/Z(L′), and is interior between this region and threshold.

For the one-way comparison, work in the purifying support bases of Section 3. Alice initially has the extra qubit purifying π on R₀, and finally a K_k-dimensional purification of the conditional projector. In [SW, (2.7)] the scalar matrix entry for fixed x,i,k in Section 7.1 becomes a two-row block

```text
H_{l,(r₀,a)} = conjugate(⟨r₀,a,l|φ_xk⟩) / √2
```

times that scalar, where φ_xk purifies P_xk / K_k and l indexes C₀. This follows by contracting the normalized input Bell vector on R₀ with the target bra. The local support basis changes are allowed since they are isometries on the occupied input and output spaces on Alice's side. The two rows obey H H† = I/4 by the C₀ marginal. Different old rows still have disjoint column support. Split the old weights uniformly on the new indices. The additional denominator in the squared matrix entries is

```text
2^(−(1−s)) K_k^(−s) 2^(−(1−s)).
```

Thus (17) is multiplied by (K_k/4)^s = 2^(−s c_k), including for different choices of the vectors at different x. Set

```text
a = min(s L′ / 2, (1−s)L),    c = s L′ − a,
w_i = pᵢ 2^(−a i)/Z(a),       t_k = pₖ 2^(−c k)/Z(c).
```

For 0 < s < 1 both exponents a,c are positive. Divide the four squared row norms by U_s = 2^(−s c₀) Z(a) Z(c). The resulting values are 1, 2^(−s L−a), 2^(a−(1−s)L), 1. Hence (16) applies. For an interior optimizer of (18), Z(a) Z(c) < Z(s L′) by the same strictly positive product difference as in Section 7.1. This proves the strict gap there.

For an optimizer at 1, use s = 2/3 in (16). Here a = L/3 and c ≥ L/3. In particular

```text
2^(c₀/3) Z(a) Z(c) ≤ (4/3) (9/25)² < 1/5 < Z(L′).
```

Thus U_{2/3} < 2^(−c₀) Z(L′), and the rate term in (16) costs at most r. This completes the comparison, including r = 0. Neither strict comparison is a gap between the two feedback models.

## 8. Scope and references

The proof uses classical control of the initial B basis and (3) in both the projected converse and the port construction. The proof gives no conclusion for general coherent side information without these decompositions. In particular we do not claim equality of finite-block fidelities, a universal solution, or an EA versus NS separation.

- [Physics Commons PC-91593](https://openrsi.foundation/openrsi-physics/commons/p/PC-091593/) and [Xiaotian Li's proposal #15778](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778) specify the problem and resources.
- **GBT.** Ian George, Mario Berta and Marco Tomamichel, [Rényi quantum conditional mutual information](https://arxiv.org/abs/2612.34883), [paper](https://arxiv.org/pdf/2612.34883). See Definitions 5.1–5.2, Lemma 3.3, Proposition 3.4, Theorems 5.1 and 6.1, Lemmas 6.2 and A.1, Proposition A.3, Corollary A.4, Proposition A.5 and Theorem B.6. The NS exponent, the splitting rounding theorem, the merging and splitting comparisons, and a different feedback separation are prior results.
- **SW.** Vishal Singh and Mark M. Wilde, [The strong converse exponent of quantum state redistribution](https://hexagonmath.org/2612.04963v1), [paper](https://hexagonmath.org/pdf/2612.04963v1). See Theorem 3.1, the one-way model in Section 2.1, and Appendix A. In particular their Corollary A.1 treats flat marginal spectra in the one-way task. Our sector conditions do not require the four global spectra there to be flat.
- **Soga.** Yohtaro Soga, [Physics Commons issue #16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266), [one-shot proof](https://github.com/gawakkyu0603-bit/physics/blob/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91593/half.md) and [second-order proof](https://github.com/gawakkyu0603-bit/physics/blob/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91593/window.md). This contemporaneous submission motivated reconsidering selection after the initial comparison was derived. Its coherent list protocol concerns product-diagonal marginals.
- **PBT background.** Michał Studziński, Sergii Strelchuk, Marek Mozrzymas and Michał Horodecki, [Port-based teleportation in arbitrary dimension](https://arxiv.org/abs/1612.09260). [Section 2.3](https://arxiv.org/pdf/1612.09260) describes the standard square-root measurement with entangled ports. Sections 4–5 give the required weighted construction and its overlap estimate directly.
