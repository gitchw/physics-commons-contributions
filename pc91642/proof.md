# Ellipse rigidity from monodromy of the complexified boundary

## 1. Result and conventions

Assume the conditions of [PC-91642](https://openrsi.foundation/openrsi-physics/commons/p/PC-091642/). The bounded simply connected patch D has vorticity one in the plane with zero exterior vorticity, no background flow, centroid zero and a smooth (C∞) Jordan boundary Γ. One nonzero real polynomial vanishes on **all** of Γ. The induced velocity relative to rotation at angular velocity Ω has zero normal component everywhere on Γ.

Put z = x + iy and w = x − iy and complexify, treating z and w as independent. Take the irreducible complex curve carrying Γ, with compact normalization X. Let n be the degree of z on X and G the permutation group on its n sheets obtained by following loops off the branch values. We explain these choices below.

**Theorem.** D is an ellipse, including the disk, if G acts transitively on ordered tuples of min(4,n) distinct sheets. In particular full symmetric monodromy suffices. There is no genus restriction. Two refinements hold.

* If the lift L of Γ does not separate X, double transitivity alone suffices for n ≥ 2.
* If L separates X, let H be the side locally over the interior under z, and let k count poles of z in H with multiplicities. The cases k = 0 and k = n−1 require no permutation hypothesis. In the remaining cases triple transitivity suffices unless all poles are shared by z and w, their respective orders agree, and every limiting slope w/z has modulus one.

The statement leaves lower-symmetry covers open in general. For example a connected cover can have an invariant partition of its sheets into blocks. The hypotheses concern the minimal curve of the oval. Extra polynomial factors and their multiplicities do not count.

The proof uses the following observations. When the oval does not separate, a closed path crossing it once produces a trace identity for two Cauchy integrals. When it separates, residues express an interior germ as a sum over selected sheets with a rational correction. The two selections for z and w can be strongly correlated. Their marginal second moments already constrain the poles. A third moment rules out the remaining equal-modulus configuration.

## 2. From the whole boundary to two holomorphic germs

Locally write Γ as a smooth graph in rotated real coordinates. Use a generic horizontal projection transverse to the vertical fibers on the graph. The roots in the other coordinate have convergent Puiseux expansions on each side of any exceptional abscissa. Indeed, discard repeated factors, choose the axes to avoid vertical components and take a punctured disk avoiding other exceptional values. On a cyclic cover killing the local permutation the roots are single-valued, with at most polynomial growth by the polynomial root bound. They are meromorphic at the puncture. The graph follows one root on each real half-interval since the roots are distinct there. Boundedness and the Taylor estimates of all orders exclude negative and fractional exponents. The two analytic series agree by smoothness. This argument also works at a crossing with another component. See [Lebl, §6.7](https://math.libretexts.org/Bookshelves/Analysis/Tasty_Bits_of_Several_Complex_Variables_%28Lebl%29/06%3A_Complex_Analytic_Varieties/6.07%3A_Irreducibility_Local_Parametrization_and_Puiseux_Theorem) for the local parametrization background.

Thus Γ is real analytic. One complex irreducible factor contains an arc and hence the whole connected curve by analytic continuation. Uniqueness follows since distinct irreducible plane curves have finite intersection. Reflection (z,w) ↦ (conjugate w, conjugate z) preserves this factor's zero set and lifts to an antiholomorphic involution σ on X. Both coordinate maps have the same degree n. The local analytic graph selects a nonsingular branch, giving an embedded fixed oval L in X. Both coordinates are unramified along L since the tangent is regular and w is conjugate to z there. Locally w = S(z), the Schwarz function. Compactness gives a collar of this oval. Singularities of the plane model on other branches are harmless.

For n = 1, w is a Möbius function of z. Its relation on Γ is a complex linear combination of |z|², z, conjugate z and 1. A nonzero real or imaginary part cuts out a circle or a line if it contains a Jordan curve, and only the circle is possible. Take n ≥ 2 henceforth.

Write h∗(u) = conjugate of h(conjugate u). Theorem 2.2 of [Gómez-Serrano, Park, Shi and Yao](https://arxiv.org/html/1908.01722) applies to the simply connected C¹ patch with the boundary stream function constant in the rotating frame. Indeed the velocity is the perpendicular gradient of the logarithmic potential and the stated normal condition gives exactly this constancy by tangential differentiation. Thus for a non-disk we may take

    0 < Ω < 1/2,      λ = 1 − 2Ω,      0 < λ < 1.

A centered disk satisfies the original condition for every Ω. The smoothness assumption is on the interface. No smoothness across the jump of vorticity is used.

Orient Γ counterclockwise and define

    C(u) = (1/π) ∫_D 1/(u−v) dA(v),
    I(u) = (1/(2πi)) ∮_Γ conjugate(v) dv/(v−u),     f = I inside D.

C is continuous by local integrability and translation continuity of the kernel on bounded sets. Cauchy–Pompeiu gives I = −C outside and I = conjugate(u) − C inside. In the collar the inside germ is the outside germ plus S, by moving the contour past the simple pole. In particular f extends across Γ. The complex velocity is i times conjugate(C)/2. Equivalently twice the tangential differential of the logarithmic potential is Re(C dz). Consequently Re(f dz) = λ Re(w dz) along Γ. On L the conjugate of f(z) dz is f∗(w) dw. Both expressions have holomorphic continuations to the collar in X, giving

    f(z) dz + f∗(w) dw = λ d(zw).                                  (1)

This also checks the normalization for the noncircular centered ellipse z = A(t + Q/t) on |t| = 1, with A > 0 and 0 < Q < 1. Here f(z) = Qz since w − Qz = A(1−Q²)/t extends to the exterior and decays at infinity. Substitution gives λ = (1+Q²)/2, so Ω = ab/(a+b)² for semiaxes A(1±Q). See [Hmidi, §§4.3–4.4](https://arxiv.org/html/2609.07895v1) for the finite Laurent result and the conjecture.

### A convention on simultaneous continuations

At a generic point p of X label the w-values over z(p) by w₁,…,wₙ and the z-values over w(p) by z₁,…,zₙ. Label 1 refers to p in both lists. Delete the finite exceptional set where either base value encounters a branch value, a pole of any sheet or a coincidence of distinct sheet values. We may enlarge this set by finitely many points. The remaining surface is path connected.

Loops on this surface act simultaneously on the two lists. The projections of the resulting finite group onto the two permutation groups are the respective **full point stabilizers**. Indeed a loop downstairs fixing the distinguished sheet lifts to a closed loop on X. The lift can be perturbed off any extra finite set without changing its permutation. The w-cover is conjugate to the z-cover by σ. Therefore a uniform simultaneous permutation has each marginal uniform on the corresponding stabilizer. We never need independently chosen permutations. Transport to another generic base point just relabels these actions.

## 3. A nonseparating oval

Here assume double transitivity. The following jump argument uses the continuation principle for Cauchy integrals of algebraic germs, cf. [Pakovich, Roytvarf and Yomdin](https://arxiv.org/abs/math/0312353) for context. We give the argument because the relative sign matters.

Choose a generic base point in the collar off L, off the two projected contours in their respective coordinates. Since the complement of L is connected, a loop based there can cross L once from the local z-interior side to the exterior side. Join the endpoints of a short transverse crossing through the complement. Avoid the exceptional points and arrange transverse projected crossings. Repeat the loop r times so both permutations become trivial.

Along the projected z-loop, each crossing of Γ out of D adds the current Schwarz branch to the continuation of I relative to the local integral, and each inward crossing subtracts it. This follows from the jump in §2. Follow each added branch to the endpoint. Its label is the lift of the projected path that passed through L during that crossing. Since the distinguished lift ends at label 1, uniqueness of lifts means a crossing contributes to that label exactly when the chosen path on X crosses L. Thus the change in f is a sum of wⱼ with integer coefficients adding to zero, since the projected loop is closed. Any branch correction already at the base point returns unchanged. The coefficient at label 1 is r since that lift is precisely the chosen path on X. On the w-side the reflected contour bounds the conjugate domain, and the distinguished lift crosses from its exterior side to its interior side. This reversal follows from σ fixing L and exchanging local sides. The change in f∗ is a sum of zⱼ with total coefficient zero and coefficient −r at label 1.

Subtract (1) before continuation from (1) afterwards. Continue the resulting algebraic identity around all simultaneous permutations and average. Each nondistinguished coefficient on the first side averages to −r/(n−1), and on the second to r/(n−1). With W(u) the mean of all w-values over u, a rational function by the polynomial equation, the identity becomes

    (w − W(z)) dz = (z − W∗(w)) dw.                               (2)

If w has no pole over finite z, W is polynomial. Integrating (2) on L gives 2i area(D) = −2i area(D), impossible.

At any finite a supporting a pole of w choose a point maximizing the ratio μ of pole order of w to zero order of z−a over that fiber. Write s = z−a. There w has leading term c s^(−μ) with c nonzero on a sector, and W(z) = O(|s|^(−μ)). Since dw/dz has leading term −μ c s^(−μ−1), (2) gives W∗(w) = a + O(|s|). Thus all such a are identical and W(∞) is conjugate to a. Translate to coordinates s and v = w − conjugate(a). Equation (2) persists with mean B(s) = W(s+a) − conjugate(a), a polynomial in 1/s with zero constant term.

If μ < 1 then B vanishes identically, so v/s is constant by (2), impossible on a Jordan curve. If μ > 1, comparison at each fastest branch gives

    coefficient of s^(−μ) in B = (1+μ)c.

Indeed B∗(v) = O(1/v) = o(|s|) there. This requires integral μ and the same c on all fastest sheets. Their contribution to the mean is only ℓ c/n for ℓ ≤ n fastest sheets, impossible. For μ = 1 write B = b/s. Then c−b = −c+conjugate(b), so c = Re(b) on every fastest sheet. The mean gives b = ℓ c/n, forcing ℓ = n. All zeros of s then cancel poles of v with equal orders. Reflection gives the converse cancellation at the poles of s. Thus sv is constant on X, giving a circle. This proves the nonseparating assertion.

## 4. A separating oval and the two extreme sheet counts

Now L bounds H on its local z-interior side. Denote the other open side by K. Reflection exchanges H and K. The argument principle for z−u on H shows that there are k+1 preimages in H for u in D and k for u exterior, counting multiplicities. Thus 0 ≤ k ≤ n−1. No interior point of a side can map to Γ if its image would then meet a region with zero sheet count, by openness.

Apply residues on H to w dz/(z−u) for generic u. Moving poles contribute the sum of w over the preimages in H. The negative of the sum of the fixed-pole residues is rational in u, say R(u), by local Laurent expansion. Finite poles of R can only be z-values of w-poles in H. In particular

    I(u) = sum of w over H above u − R(u).                         (3)

For exterior u, R(u) is the indicated sum plus C(u), where C(u) = M/u + O(1/u²), M = area(D)/π > 0. For interior u near Γ the selection contains the distinguished sheet and k others. The germ of f∗ has the reflected description with K, the distinguished sheet and k others, and correction R∗. These formulas continue algebraically, retaining the distinguished labels and the sizes of the selections. Membership in H or K describes only the initial selections.

### k = 0

The map z on H is bijective onto D. Formula (3) gives C = R outside and f(z) = w − R(z) as a germ on X. Thus

    R(z) dz + R∗(w) dw = (1−λ) d(zw).                              (4)

Each finite pole a of R comes from a w-pole over a. At that point the residue of R(z) dz is the local degree of z times the residue of R at a. The other term has residue −M times the pole order of w. Hence every such residue at a is positive. The same holds for R∗. There is at least one finite pole by the expansion at infinity. All preimages of a must be w-poles, since otherwise the left side would have positive residue. Conversely each w-pole lies over a finite pole of R, since a simultaneous pole would give two negative residues. A w-pole over a regular finite point of R is excluded by its uncanceled residue −hM for pole order h.

To see that there is only one a, use pole orders as well. At any such point write e for the zero order of z−a and h for the pole order of w. If a is nonzero, d(zw) has pole order h+1. The term R∗(w) dw has just a simple pole, and 1−λ is nonzero. Thus the pole order d of R at a satisfies e(d−1) = h. But z on H has degree one over D, so the w-pole in H has e = 1, and the pole order of R there is exactly h by (3) and regularity of f. This is a contradiction. All finite poles are therefore at zero. The residue there is M, so e = h throughout its fiber. Reflection gives the same cancellation at z-poles. Hence zw is constant.

### k = n−1

The map z on K is bijective onto the exterior including infinity. Formula (3) gives a rational f, the full trace minus R, regular on the closed interior by the holomorphic germ in §2. On K we have w = f(z) + C(z) by the collar jump and continuation. In particular the finite poles of f correspond exactly to w-poles in K. By reflection the z-poles in H lie over finite w-poles of f∗ or over w = ∞. The coordinate w is unramified and injective on H. Let P in K be its side's unique z-pole, which is simple.

If f has polynomial growth of degree d ≥ 2 at infinity, w has pole order d at P. In (1), f∗(w) dw then has order d(d+1)+1 as a pole, exceeding d+2 for both other terms. This is impossible.

At a z-pole in H of order h with finite w = b, f∗ has pole order h at b since w is a local coordinate there. If f grows linearly, f(z) dz has pole order 2h+1, exceeding the bounds h and h+1 for the other terms. Thus in the linear case there are no finite poles of f. Integrating (1) on Γ now gives a real conic with nonzero |z|² coefficient λ. A real conic containing a Jordan curve must be an ellipse by diagonalizing its quadratic part.

It remains to treat f tending to a finite c at infinity. At P we have w → c and there are no simultaneous poles, since the unique w-pole in H is σ(P) where z is finite. At every z-pole in H, (1) at pole order h+1 forces c = λb. There is at least one such pole since n ≥ 2. Injectivity of w on H gives just one, and b is the only finite pole of f∗. If c differs from b, f∗ is regular at c and (1) at P forces c = λc, hence c = b = 0, a contradiction. Thus c = b, and c = λb gives c = b = 0.

Write h for the pole order of f at zero. At P, w vanishes to order e ≥ 1, so d(zw) is regular and f(z) dz has at most a simple pole. The pole order of f∗(w) dw is e(h−1)+1, forcing h = 1. Hence f(u) = A/u with A nonzero. Residues at P give A = e conjugate(A), so e = 1 and A is real. Equation (1) reads (A − λzw) d(zw) = 0 after multiplication by zw. Again zw is constant.

## 5. Mixed sheet counts and the variance identity

Take 1 ≤ k ≤ n−2, so n ≥ 3, and write m = n−1. Assume triple transitivity for now. Let T(u) be the sum of the w-values over u. Averaging (1) using the selections in (3) gives

    F(z) dz + F∗(w) dw = (λ − c) d(zw),
    c = 1 − k/m,       F = (k/m) T − R.                            (5)

Indeed the mean selected sum is w + (k/m)(T−w). Subtracting the mean identity from each continued identity yields opposite centered subset sums, multiplied respectively by dz and dw.

For a list B of m complex numbers define

    V(B) = Σ |Bⱼ − mean(B)|² = (1/m) Σ_{j<l} |Bⱼ − Bₗ|².

For a uniform stabilizer element the probability of including a given other label is k/m and of including an ordered distinct pair is k(k−1)/(m(m−1)). Expanding the expected squared norm of the centered sum gives k(m−k) V(B)/(m(m−1)). The prefactor is positive. Equality of the two expected squared norms implies

    V((wⱼ)_{j≠1}) |dz|² = V((zⱼ)_{j≠1}) |dw|².                    (6)

This identity holds at every generic p, with its own distinguished labels. We compare coefficients on open sectors approaching exceptional points, in any common local parameter. Thus (6) requires neither differentiating an absolute value nor extending one holomorphically. Counts of local sheets always include ramification multiplicities.

### 5.1. Shared poles have equal orders

If there is a shared pole, let ρ be the largest ratio of w-pole order to z-pole order there or at any other shared pole. Reflection pairs ratios with reciprocals. If ρ > 1, take a maximizing point. Along it w grows like a nonzero constant times z^ρ. All w-values over large z are O(|z|^ρ). As |dw/dz| has size comparable to |z|^(ρ−1), (6) bounds every difference between two other z-values over w by O(|z|) = O(|w|^(1/ρ)).

The maximizing point has w-pole order at least two. So among the other z-values there remains one of size comparable to |w|^(1/ρ). The reflected pole also furnishes a value of size comparable to |w|^ρ among them. This is impossible. Thus the orders agree at every shared pole.

### 5.2. A pole over a finite value

Suppose w has a pole over finite z = a. Among such points over a maximize the ratio μ of w-pole order to zero order of s = z−a. Then w has size comparable to |s|^(−μ), all w-values over z are O(|s|^(−μ)), and |dw/dz| has size comparable to |s|^(−μ−1). By (6) every difference of two other z-values above w is O(|s|).

If there is any shared pole, all the other n−1 labels must therefore diverge, with a common nonzero leading slope z/w. This leaves a single finite label, of w-pole order one at the selected point.

Let e be the zero order of z−a at this point. The n−1 divergent z-values differ by O(|w|^(−e)). Their mean is meromorphic at w-infinity, being the sum of the full trace and the negative of the single finite branch, divided by n−1. Its polynomial part is Bw+b for B nonzero. The expansion may also contain inverse powers of w. At every shared pole the function z−Bw−b thus vanishes to order at least the w-pole order. Its only poles are the two unshared simple poles, one of each coordinate. The zero count gives n−1 ≤ 2, hence n = 3.

There are two cases. If e = 1, the unique w-pole above a is simple and its principal part as a function of z is A/(z−a) with A nonzero. The trace T has exactly this finite principal part, and R has it if the point lies in H and zero otherwise, by taking the fixed residue in (3). Thus F has a unique finite pole with nonzero residue d since 0 < k/m < 1. At the unshared w-pole the residue of (5) gives d − conjugate(d) = 0. At a shared pole of common order h it gives −h(d + conjugate(d)) = 0. This is impossible.

For e ≥ 2 the contact of the two divergent values gives a further constraint. Set y = z−Bw−b here, using y as a meromorphic function. Its zeros account for exactly two orders, both at shared poles. Reflection exchanges H and K and preserves shared pole orders, so these are two distinct simple poles of w. The inverse branches there have expansions y = A/w + O(1/w²) with the same A, which is nonzero since the zeros are simple. The meromorphic differential y dw has equal residues −A at these two poles. At the unshared w-pole, z = a + O(1/w²), so y dw has zero residue. At the unshared z-pole, w−conjugate(a) has order e ≥ 2 and y has a simple pole, so y dw is regular. The residue theorem now gives −2A = 0, another contradiction.

### 5.3. No shared poles

All z-values at w-infinity are now finite. At any such value a, §5.2 shows that after removing one label with that limit, the other n−1 labels have the same limit. With n ≥ 3 this forces a single limit a. Indeed if two distinct limits occur, apply the observation at a value occurring at least twice. Three or more limits are already excluded.

Write s = z−a. Since the sum of the pole orders of w is n, and s has n zeros counted with multiplicity, the largest ratio μ from §5.2 is at least one. Equality implies matching orders everywhere and no other zeros of s. Reflection then gives (z−a)(w−conjugate(a)) constant. Suppose μ = p/q > 1 in lowest terms.

List the leading coefficients Cⱼ of all w-values at scale s^(−μ), using zero for slower growth. Normalize by dividing w by the maximum coefficient modulus so max |Cⱼ| = 1. This rescaling preserves (6), both sides acquiring the same factor. Use this scaled w in the next calculation. Let Dⱼ be the leading coefficients of the inverse s-values at scale w^(−1/μ), again zero for faster decay. At a maximizing point with orders ql and pl, in a local parameter t one can take s = t^(ql), w asymptotic to C t^(−pl). It contributes ql coefficients of modulus |C| and pl inverse coefficients of modulus |C|^(1/μ). The latter are equally distributed among p rotated values since p and q are coprime. Hence with U = Σ |Cⱼ|²,

    Σ Dⱼ = 0,      Σ |Dⱼ|² ≥ μ U,      U ≥ q.

Choose a distinguished branch of coefficient modulus one. Its inverse coefficient also has modulus one. In (6) divide by |s|^(−2μ) |ds|² and pass to the limit. The left side is at most U−1. The right side is μ² times the inverse variance with that label deleted, hence at least μ²(μ U − 1 − 1/m). This is strictly larger than U−1. Indeed their difference is bounded below by

    (μ³−1)q − μ²(1+1/m) + 1 = μ²(p−1−1/m) − (q−1) > 0

because p ≥ q+1 and m ≥ 2. Thus the case of no shared poles is settled.

## 6. All poles shared

By §§5.1–5.3 it remains to treat the case where all poles are shared, with equal orders for z and w. The sides H and K are exchanged and the pole counts are equal. Thus n = 2k ≥ 4. Let a₁,…,aₙ be the nonzero limiting slopes w/z at z-infinity, repeated according to pole orders. The inverse slopes are 1/aⱼ with the same multiplicities. Reflection pairs slopes by a ↦ 1/conjugate(a).

For each distinguished label i, divide (6) by |z dz|² and pass to its pole. The inverse list loses one copy of 1/aᵢ. We obtain

    V((aⱼ)_{j≠i}) = |aᵢ|⁴ V((1/aⱼ)_{j≠i}).                       (7)

Choose i with largest modulus. In the pairwise expression for V each difference squared on the left is multiplied on the right by |aᵢ|⁴/|aⱼaₗ|² ≥ 1. If the remaining slopes are not all equal, every one participates in a nonzero difference, so all moduli coincide. If they are all equal and the distinguished modulus is larger, the largest and smallest moduli have multiplicities 1 and n−1, contrary to reflection. Thus all slopes have modulus one. This proves the last refinement in §1 up to the exceptional configuration.

### 6.1. The trace equation

T and R have no finite poles and have growth at most linear by (3) at infinity. If λ differs from c, integrating (5) on Γ gives a real quadratic equation with nonzero |z|² coefficient, hence an ellipse. Otherwise the real part of a polynomial primitive of F is constant on Γ and hence throughout D by the maximum principle. Thus F = 0.

Write S₁ = Σ aⱼ. Reflection preserves each slope now and pairs the poles across the two sides, so each slope occurs an even number of times. The coefficient of z in R is S₁/2 by (3) at exterior infinity. Since F = 0 and k/m differs from 1/2, we have S₁ = 0. In particular the linear coefficients of both corrections R and R∗ vanish.

### 6.2. A third moment excludes resonance

Here use the fourfold transitivity in §1. Fix a distinguished slope aᵢ. Approach its pole along a sector and use the unaveraged continuation (1), equivalently (1) with the two mean terms subtracted using (5). Divide by aᵢ z dz. For subsets I and J of size k among the m remaining labels in the direct and inverse lists, respectively, the limiting centered sums satisfy

    Σ_{j in I} (aⱼ/aᵢ + 1/m) + Σ_{j in J} (aᵢ/aⱼ + 1/m) = 0.       (8)

Indeed the mean of either uncentered list is −1/m by S₁ = 0 and unit modulus. Labels within repeated limiting slopes can be matched in any order. Choose a path to the sector, precompose it by uniform simultaneous loop permutations, and use the same path and sector throughout. Each stabilizer acts triply transitively on its remaining m labels, so both subset marginals have the inclusion probabilities of uniform k-subsets up to triples. No joint uniformity is asserted.

For j different from i set xⱼ = Re(aⱼ/aᵢ) + 1/m. These real numbers sum to zero, and both lists in (8) have the same real parts. The third moments of their subset sums agree and must therefore vanish since the sums are opposite. Expanding a cube gives

    E[(Σ_{j in I} xⱼ)³] = k(m−k)(m−2k) / [m(m−1)(m−2)] · Σ xⱼ³.

Indeed the sums of xⱼ² xₗ over ordered distinct pairs and xⱼ xₗ xᵣ over ordered distinct triples are respectively −Σ xⱼ³ and 2Σ xⱼ³. The factor is nonzero since m = 2k−1. Thus Σ xⱼ³ = 0 for every i.

For n = 4, even multiplicities and S₁ = 0 give two opposite slopes, each twice. The three numbers are 4/3, −2/3, −2/3, contradicting the cube sum. For n ≥ 6 put rᵢⱼ = Re(aⱼ/aᵢ), Sₗ = Σ aⱼ^l. Summing over **all** ordered pairs and expanding real parts gives

    Σ rᵢⱼ = 0,     Σ rᵢⱼ² = (n² + |S₂|²)/2,     Σ rᵢⱼ³ = |S₃|²/4.

The last formula uses S₁ = 0. Remove the diagonal and expand to get

    Σ_{i≠j} (rᵢⱼ + 1/m)³ ≥ −n + 3(n²/2 − n)/m − 2n/m²
                           = n²(n−5)/(2m²) > 0.

This contradicts the zero cube sums and finishes the proof.

## 7. Scope beyond rational parametrizations

**Corollary.** For each total degree d ≥ 2 there is a nonempty Zariski open set of polynomial coefficients on which any smooth Jordan oval satisfying the patch assumptions must be an ellipse. In particular for d ≥ 3 the following open set admits no such rotating oval.

Require that the coefficient of w^d be nonzero, that the leading homogeneous form have d distinct projective zeros, and that the discriminant in w have degree d(d−1) in z with simple roots. These conditions are polynomial nonvanishings in the coefficients. To see nonemptiness over the complex numbers take

    w^d − d w − z^d = 0.

The critical points in w have w^(d−1) = 1 and the critical values of z satisfy z^d = −(d−1)w. This gives d(d−1) distinct values. The real coefficient space in x,y is Zariski dense after the invertible complex linear coordinate change, so the open set also applies to real polynomials. Centering a given oval by translation preserves the conditions.

Here are details justifying this discriminant test. After division by a constant the polynomial is monic in w. Distinct slopes at infinity give smooth points there, all unramified over z-infinity, as seen in the coordinates 1/z and w/z. At a simple discriminant zero exactly one pair of sheets coalesces, with simple ramification and smooth total curve. Indeed, group the roots locally according to their limiting values. These clusters give analytic monic factors by contour integrals of power sums. The discriminant is the product of their discriminants times a unit. A cluster of size s contributes order at least s−1, since after recentering, its roots are O(|z−z₀|^(1/s)) and its discriminant is the product of squared differences. Thus there is only one cluster of size two. Completing the square yields a squared local coordinate equal to a function with a simple zero. All other finite points are smooth by the implicit function theorem.

The projective plane curve is consequently smooth and irreducible, since two positive-degree components would intersect by Bézout. Its connected covering has transitive monodromy generated by transpositions, one from each branch value. Such a group is symmetric since the graph of the generating transpositions is connected. The theorem applies with n = d. An irreducible curve of degree greater than two cannot share an arc with a conic.

**Example.** In the family

    w⁴ + 6z²w² + z⁴ + c(z+w) − 8 = 0,

take c = 1. On the real plane this is x⁴ + y⁴ + x/4 = 1, a smooth compact oval surrounding the origin by strict convexity, coercivity and the fact that the only critical point is below the level. Translate its centroid to zero. The four slopes at infinity are distinct. The discriminant has degree at most 12 by the quartic formula, and the accompanying exact check gives degree 12 and gcd degree zero with its derivative modulo 101. The check independently evaluates the resultant as the determinant of multiplication by the quartic derivative modulo the monic quartic at 13 distinct arguments. Since there is no degree drop, the discriminant is square-free in characteristic zero. The preceding argument gives full symmetric monodromy and the Riemann–Hurwitz count 2g−2 = −8+12, so g = 3. This oval cannot rotate as in the question. No rational parametrization could cover it, since that would give a nonconstant map from the sphere to a genus-three curve. A finite Laurent exterior map would in particular produce such a parametrization.

For c = 0, the discriminant test fails even in characteristic zero. A generic fiber then has the invariant pairing w ↔ −w, and when z⁴ = −1 the equation reduces to (w² + 3z²)² = 0 with two simultaneous double roots. This is a control for the scope of the test. No conclusion on rotation of that oval is drawn here.
