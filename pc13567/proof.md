# A central-charge bound and rigidity at the frozen value

[Physics Commons PC-13567](https://openrsi.foundation/openrsi-physics/commons/p/PC-013567/) · partial result · [sources](README.md#sources) · [gauge calculation](gauging.md)

## 1. Statement and inputs

Write c for the **two-dimensional** central charge, h for conformal weight, R for the SU(2) R-spin of a Schur state and r for its abelian charge. Use the vacuum-normalized supertrace I(q) with no Casimir factor. The following criterion concerns a conformal vertex superalgebra V with the Schur structures specified below.

**Theorem.** If V contains any nonzero even state of weight 5/2, then

    c ≤ −25/2,    equivalently    c₄ ≥ 25/24   for c = −12 c₄.

At equality V is isomorphic as a conformal vertex superalgebra to the bosonic Feigin–Tipunin doublet A(4). In particular, at the central charge of PC-13567 the following are equivalent under these hypotheses.

1. Some even state of weight 5/2 exists.
2. The coefficient of q^(5/2) in I is positive.
3. V is A(4).

The positive coefficient must be exactly 2. With no such state it is nonpositive. In particular W(4), whose weights are integral, is excluded in the positive case. This implication uses no assumption that the supertrace counts all states without cancellations. The identification does not classify extra filtrations on the same conformal algebra.

Here are the precise inputs. They can be taken as hypotheses on V, eliminating any dependence of the theorem on the construction of a quantum field theory.

- V has finite-dimensional spaces in nonnegative half-integer weights, just the vacuum at zero, a conformal vector T with real c < 0 and the usual globally conformally invariant vacuum correlators. The even fields used below are mutually local with integral OPE powers. Write D = L(−1) and `V(a,z) = Σ a_(n) z^(−n−1)`.
- Use the orthogonal Schur R decomposition, preserved by the global conformal generators, with 0 ≤ R ≤ h. Even states have h−R integral. The filtration by R is good. Products of states of charges R₁,R₂ have R ≤ R₁+R₂, improved to R ≤ R₁+R₂−1 for every pole. There is a conformal antilinear automorphism ρ preserving R with ρ² = (−1)^(2R). For an even nonzero quasiprimary A of definite R the two-point coefficient B(A,ρA) has strict sign (−1)^(h−R). Here B(a,b) is the coefficient of z^(−2h) in ⟨a(z)b(0)⟩ at equal weights. In particular, we do not use a positive ordinary Virasoro form.
- In the even sector through weight 4, states with R ≤ 1 are spanned by the vacuum, T with R = 1 and its translation descendants. There are no even states with R = h at h = 3/2, 2, 5/2. These are explicit low-spectrum assumptions. In four-dimensional terms we use an interacting sector with one stress tensor, no free or higher-spin sector, no flavor currents and the indicated absence of Higgs chiral operators. We require the actual absence of these operators, so the proof does not infer absence of nilpotent operators just from a reduced moduli space being a point.

For the four-dimensional dictionary see Beem et al. [B], especially (4.23), and Arabi Ardehali–Beem–Lemos–Rastelli [G], §§2.1–2.3, §3.1 and Table 1. In their conventions h = R+j₁+j₂ and r = j₂−j₁, so even parity gives the indicated integrality. Translations and their global conjugates do not change R. The low-R condition is stated with descendants included. No restriction on additional R = 2 quasiprimaries at weights 3 and 4 is made. We do not impose C₂-cofiniteness, a minimal generating set, an abelian charge for the weight-5/2 field, or monotonicity along any flow.

Deb–Meneghelli–Rastelli [D, §4.7] proposed the candidates, wrote the doublet OPE and characters, and used conjectural RG monotonicity to favor A(4). Jiang [J, M] proposed the gauging and the index. The new steps here are the positive sum rule forcing the bound and the proof that at equality even a larger ambient algebra with unseen fields is impossible.

## 2. Pole data before crossing

The even spaces at 1/2, 1 and 3/2 vanish, and the even weight-two space is spanned by T. Thus an even state X of weight H = 5/2 is Virasoro primary and has R = 3/2. Put Y = −ρX and rescale X by a positive real factor to get B(X,Y) = 1. This is possible by the sign rule since H−R = 1. Then ρY = X and B(Y,X) = −1 by locality. T is fixed by ρ.

Define

    Λ = :TT: − (3/10) D²T,       N = B(Λ,Λ) = c(5c+22)/10,
    a = 2H/c = 5/c,              C = H(H+1/5) = 27/4.

Λ is quasiprimary of R ≤ 2. The only possible R = 1 state here is D²T, which is not quasiprimary. Thus a nonzero Λ has R = 2 and positive norm, as in [G, (3.5)–(3.7)]. For completeness, in the basis L(−4)1, L(−2)²1 the vacuum Virasoro pairing at level four has entries 5c, 3c, c(8+c)/2 in the upper triangle. Λ has coordinates (−3/5,1). The pairing of these two basis vectors against `X_(0)Y` is (3H,H(H+2)) by the Ward identity. Indeed,

    [L(m), X_(n)] = ((H−1)(m+1)−n) X_(m+n).

Hence ⟨Λ(∞)X(1)Y(0)⟩ = C ≠ 0. In particular Λ cannot vanish, and the degenerate endpoint c = −22/5 is impossible. We now have c < −22/5 and N > 0.

The complete possible singular part is

    X(z)Y(0) ∼ 1/z⁵ + aT/z³ + (a DT/2 + Q)/z²
               + (3a D²T/20 + (C/N)Λ + DQ/2 + W)/z,                 (1)
    X(z)X(0) ∼ P/z² + DP/(2z).                                      (2)

The residual quasiprimaries P,Q,W have respective weights 3,3,4. Here W denotes a field. To see completeness, pair the weight-two pole with T using B(T,T) = c/2. The fourth-order pole is absent by weight. Subtract the global descendants of the lower poles to obtain quasiprimaries. Explicitly L(1) on `X_(1)Y` and `X_(0)Y` gives `2X_(2)Y` and `3X_(1)Y`. Using L(1)DᵏA = k(2h+k−1)D^(k−1)A for a quasiprimary fixes all three derivative coefficients in (1). The Λ projection follows from C above, so B(W,Λ) = 0. For identical even fields skew symmetry kills the fifth and third poles and fixes the simple pole in (2). These arguments allow arbitrary multiplicities in the residual spaces.

All three residuals have R ≤ 2 by goodness and the same bound for the subtractions. They have integer R by parity. There are no R ≤ 1 quasiprimaries at those weights, hence every nonzero residual has R = 2. Skew symmetry and conjugation give

    ρP = Y_(1)Y,       ρQ = −Q,       ρW = W.

In detail `Y_(1)X = X_(1)Y − D X_(2)Y` and
`Y_(0)X = −X_(0)Y + D X_(1)Y − D²X_(2)Y/2`. The omitted derivatives of the identity vanish. Thus define nonnegative real numbers

    b = −B(P,ρP),       s = B(Q,Q),       w = B(W,W).

Each vanishes exactly when its field vanishes. In particular the weight-three self-channel P has not been discarded on the basis of a possible r assignment.

## 3. A positive sum rule

Consider the meromorphic vacuum correlator

    F(z) = ⟨Y(∞) X(1) X(z) Y(0)⟩,     A(∞) = lim v^(2h) A(v).

The rational-function interpretation of products of local fields suffices. Interchange the two even X insertions and dilate to get F(z) = z^(−5) F(1/z). There is no sign from the interchange. The only possible finite poles are at 0 and 1, and inversion gives F(∞) = −1 from the fifth-order pole at zero. Write

    F(z) = −1 + Σ_{i=1}^5 Aᵢ z^(−i) + b/(z−1)² − 3b/(2(z−1)).          (3)

Here are the sign and descendant details. For a quasiprimary U of integer weight k with projection U₀ in the XY OPE at that weight, the three-point function gives

    ⟨Y(∞) X(1) U(t)⟩ = (−1)^(k+1) B(U,U₀) (1−t)^(−k)

when the other terms are descendants or orthogonal to U. This follows by starting with ⟨U(v)X(x)Y(y)⟩, whose denominator is (v−x)^k (v−y)^k (x−y)^(5−k), and taking y to infinity. The identity term gives −1. For the XX pole, ⟨Y(∞)P(t)Y(0)⟩ = −B(P,ρP)t^(−3) by the same denominator with P first and the two Y fields last. Its first derivative divided by two gives the simple pole in (3). The XY coefficients from (1) are

    A₅ = −1,       A₄ = 0,       A₃ = −aH,
    A₂ = −aH + s,
    A₁ = −(9/10)aH − C²/N + (3/2)s − w.                            (4)

In particular D²T contributes 6 times the T three-point coefficient and DQ contributes 3 times the Q coefficient. The z^(−2) and z^(−1) coefficients at infinity in (3) are A₂−b/2 and A₁−3b/2. They must equal A₃ and A₄. Therefore

    s = b/2,
    w + 3b/4 = −(9/10)aH − C²/N
             = −225(2c+25) / (8c(5c+22)).                           (5)

Both terms on the left are nonnegative. Since c < −22/5, (5) proves the stated bound. At c = −25/2 it gives b = w = s = 0. This argument uses the relative signs of the two residual channels. Positivity in just one channel would not suffice.

## 4. Saturation leaves no room for extra fields

At equality (1)–(2) reduce to precisely the known doublet poles [D, (86)], with the Y self-poles also zero by conjugation. Write `Xᵢ = X_(i)` and likewise for Y in this section. In state notation the nonzero coefficients are

    X₄Y = 1,   X₂Y = −2T/5,   X₁Y = −DT/5,
    X₀Y = −D²T/10 + (2/15):TT:.                                     (6)

The absence of self-poles implies [X₀,X₁] = 0. Acting on Y, the Ward commutator above gives

    X₀ X₁ Y = −(3/10)D²X,
    X₁ X₀ Y = −(7/15)D²X + (2/3)L(−2)X.

Indeed X₀T = 3DX/2, X₁T = 5X/2, X₁D²T = 11D²X/2 and
X₁:TT: = 5L(−2)X + 5D²X/8, the last identity following by commuting X₁ through L(−2)². Consequently

    L(−2)X = D²X/4,      L(−2)Y = D²Y/4.                             (7)

The second relation follows either by conjugation or by exchanging X,Y in (6) and reversing the mixed sign. These are exact state identities. We have not set a zero-norm vector to zero in an indefinite module.

**Lowest-weight obstruction.** Consider an untwisted module of the algebra generated by (6) with a lowest conformal weight d > 0, an ordinary L(0) eigenvector v at d and the same conformal vector. We only need modules with diagonal L(0) and a discrete, bounded-below spectrum. Since Yᵢ shifts weight by 3/2−i, Yᵢv = Xᵢv = 0 for i ≥ 2. L(n)v = 0 for n > 0. In the field version of (7) for Y, extract the coefficient of z^(−4) on v. Normal ordering gives

    :T(z)Y(z): v = Σ_{n≤−2} z^(−n−2) L(n)Y(z)v
                    + Y(z) Σ_{n≥−1} z^(−n−2) L(n)v.

The first sum has no such coefficient. The second gives Y₂L(−1)v + dY₁v = (2+d)Y₁v. The derivative side gives (6/4)Y₁v. Hence (d+1/2)Y₁v = 0. On the other hand, the mode commutator from (6) requires

    [X₂,Y₁]v = ((X₀Y)_(3) + 2(X₁Y)_(2) + (X₂Y)_(1))v
              = [−6d/10 + (2/15)(d²+2d) + 4d/5 − 2d/5]v
              = d(2d+1)v/15.                                         (8)

Here `(:TT:)_(3)` gives d²+2d from L(0)² and L(1)L(−1). The left side is zero, while the last expression cannot vanish for d > 0. This also explains why neither d = 0 nor d = −1/2 can be excluded by this test.

Let U be the conformal subalgebra generated by T,X,Y in V. If U were proper, the vector space V/U would be a nonzero **U-module**, with lowest weight strictly positive because the vacuum is unique. Its fields are untwisted, including in any odd sector, by locality in V. This contradicts (7)–(8). No semisimplicity is required. A related use of a lowest weight in a quotient occurs in the nilpotency-two classification [P, §6.1]. Its weight-3/2 crossing analysis [P, §4] concerns different fields. Here (7) and (8) furnish the obstruction at weight 5/2 without an assumed nilpotency relation.

For clarity, matching singular products also determines the generated algebra here. Use the standard A(4) of Feigin–Tipunin [F, §2.1, (2.18)–(2.19)]. At p = 4 the lattice norm p/2 = 2 is even, the generators have H = 5/2 and the powers are integral. Normalize the mixed leading term to 1. Its generating pair and conformal vector have (6) [D, (86)] and its spectrum has a single vacuum [D, (83)–(88)]. Form the subalgebra of U × A(4) generated by the three paired generators and the paired vacuum. Its weight zero is one-dimensional. To see this, span by iterated generator modes on the vacuum and move any nonnegative mode to the right until it kills the vacuum. Every commutator term has strictly smaller sum of generator weights, counting T as 2 and X,Y as 5/2. Indeed the singular products are scalars, derivatives of one generator or :TT: of cost 4 in place of cost 5. Expand the normal-product modes in ordered pairs of T modes, a finite operation on each fixed state by truncation. Induction on the cost, and moving a rightmost nonnegative mode in the unchanged-cost term, leaves only negative modes. Every nonempty such word has positive weight.

The two projections are surjective and their kernels are graded ideals missing weight zero. Any nonzero kernel would itself supply a module forbidden by (7)–(8), which hold componentwise. Both projections are isomorphisms. This proves V ≅ A(4) without assuming that the subalgebra generated inside a simple algebra is itself simple.

## 5. Consequences for PC-13567

A positive signed coefficient forces an even state. Conversely at saturation the generated algebra has only even fields and precisely the known pair at 5/2. The normalized character of [D, (82)–(85)] or [M, (166), (178)] therefore gives the **exact** Schur series under the theorem's hypotheses and positivity of that one coefficient,

    I(q) = Σ_{n≥0} (n+1) q^(n²+3n/2) (1−q^(n+1)) / ∏_{m≥1}(1−q^m).

In [D] the modular character has the additional factor q^(25/48). The triplet is the integral-weight part in the stated decomposition. Its presence in the literature as a candidate does not force the physical coefficient to be positive. The anomaly exponent is subleading in the doublet expansion [M, (168)]. Neither that asymptotic test nor the conjectured RG ordering of nilpotency indices enters (5)–(8).

**A second one-coefficient test.** Under the same hypotheses at equality, a positive coefficient of t^(5/2) in a physical Hall–Littlewood trace also suffices. Indeed [M, (7)–(9)] selects j₁ = 0 in the Schur space, so the surviving exponent R+r equals h. A positive coefficient supplies an even state as before, now with R = 3/2, j₂ = 1 and r = 1. Conjugation supplies its partner with r = −1. These exhaust the two states at that weight. By [G, Table 1] they are the Schur components of the D multiplet with labels (R of the superprimary, j₁, j₂) = (1,0,1/2) and its conjugate. In particular the Hall–Littlewood coefficient must be 1. This applies conditionally to Jiang's (177). Our gauge test below uses only the Schur slice.

The [finite calculation](gauging.md) supplies the needed coefficient for a precise prescription for Jiang's proposed gauging. If it computes the Schur specialization of a four-dimensional fixed point satisfying the hypotheses, the theorem identifies its entire algebra and exact index. This does not establish the enhancement, the flow, the Q = 1 charge lattice or the existence of a unitary four-dimensional realization. Nor is it an unconditional all-orders identity between a gauge integral and a character. For other putative realizations lacking a positive coefficient the theorem does not decide the algebra.
