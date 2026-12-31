# Bounded escaping components with no postsingular escape

## Statement and prior results

For an entire map f let S be the closure in the plane of the critical and finite asymptotic values. Put

    I = {z : |fⁿ(z)| → ∞},       P = closure of ⋃_{n≥0} fⁿ(S).

Write E′ for the set of accumulation points of E in the plane and iterate the prime for further derivatives. We take closures, derivatives of sets and orbit limit sets in the plane. Positive integer superscripts on maps indicate iteration. Plain-text formulas use underscores for indices and carets for powers or iterates. Define ω(z) as the set of finite limits along subsequences of the orbit with times tending to infinity.

**Theorem.** Given any real sequence h(N) tending to positive infinity, there exists an infinite-order transcendental entire map f with the following properties.

1. It has exactly three critical values and no finite asymptotic values. Two critical values converge under iteration to an attracting fixed point. The third, v, has an unbounded orbit with bounded subsequences.
2. The closed set P is countable and disjoint from I. Its second derivative P″ is an unbounded closed discrete set of repelling fixed points, and P‴ is empty.
3. For all sufficiently large N both quantities below are at most h(N).

       max { |fᵐ(s)| : s ∈ S, 0 ≤ m ≤ N }
       # { m : 0 ≤ m ≤ N and |fᵐ(v)| > 110 }

4. There is an embedding of the product of the binary Cantor space and [0,100] into the plane. Each interval fiber with both endpoints removed is a whole bounded connected component of I. Each endpoint e has an unbounded orbit and

       ω(e) = closure of {fᵐ(v) : m ≥ 0}.

**Sharpness.** For every transcendental entire map in class B with P disjoint from I, the existence of even one bounded component of I forces P″ to be unbounded. Thus three is the smallest possible number of successive planar derived sets needed to reach the empty set under these conditions. There is no minimality claim for the number of singular values.

The answer to [PC-14994][PC] was already negative in [Uyar's class B paper][UB] and in [his four-value paper, Theorem A][U]. The latter has an escaping critical value. [Physics Commons #16253][I95] gives three critical values and whole open arcs, again with an escaping critical value. We use its [fixed proof][A], denoted by A below. The earlier [#14696][I93] and [#16153][I92] treat finite-order examples outside B. See also [Martí-Pete, Rempe and Waterman, Question 1.15][MRW] and [Bergweiler and Rempe, Questions 7.67–7.69][BR].

Our change is to force the critical orbit to return, with long stays at each intermediate height. A return to a low strip would interrupt escape if the escaping orbit followed the critical orbit in a bounded part of that strip. We use the same strips far out in their horizontal direction. The growth estimate in §6 works through arbitrarily many such returns. Sections 1, 2, 5 and 9 give the obstruction, the schedule, the exact accumulation sets and the connection to the missing endpoints. In particular S is finite and hence closed and bounded. These are counterexamples in the Speiser class, a subclass of B. We detail the changes to the earlier analytic construction and component argument.

## 1. A necessary second derivative

Suppose f is in class B, P ∩ I = ∅ and I has a bounded connected component. By [Rempe, Theorem 1.1][R], bounded P would imply that every component of I is unbounded. Its hypotheses apply in that case because f is transcendental entire and S is bounded. Thus P is unbounded.

Suppose P″ is bounded. We will obtain orbit segments with starting points yᵢ in a compact annulus and terminal moduli tending to infinity, all lying outside a disk containing P″. Both P and P′ are forward invariant. For P use continuity, and for P′ also use the discreteness of the fibers of a nonconstant entire map, so distinct points converging to a finite limit have a subsequence with distinct images.

Choose R larger than all moduli in S and P″. If some point of P has unbounded orbit, take such an orbit and increase R to exceed the finite lower limit of its moduli, using P ∩ I = ∅. There are excursions above R reaching arbitrarily high moduli, with returns below R. Discard any initial excursion starting outside the disk. Select disjoint excursions reaching successively larger maxima, and take the first point of each selected excursion as yᵢ. In the other case all individual P-orbits are bounded. The forward images of S still attain arbitrarily large moduli by the definition of P. On finite orbits from S to such targets take yᵢ immediately after the last visit to the closed disk of radius R.

In both cases

    R < |yᵢ| ≤ max_{|z|≤R} |f(z)|,       |f^t(yᵢ)| > R   (0 ≤ t ≤ mᵢ),
    |f^mᵢ(yᵢ)| → ∞.

The starts can be taken distinct. In the first case a repeated orbit point would make its orbit eventually periodic. In the second a finite list would give a common bound. Necessarily mᵢ tends to infinity, by compactness for any fixed finite number of iterates.

Pass to a limit y of these starts. Its orbit stays in P′ at moduli at least R. Since y does not escape, infinitely many iterates belong to some compact annulus there. The annulus meets P′ in only finitely many points, since it misses P″. Two of these iterates coincide. Thus y eventually lands on a finite cycle C₀. Each point of this cycle is isolated in P′ since its modulus exceeds every modulus in P″.

Choose a bounded open neighborhood U of C₀ whose closure meets P′ only in C₀. Choose a smaller open neighborhood V of C₀ with closure in U and f(V) contained in U. At the fixed time when y lands on C₀ the nearby orbits lie in V for all large i. Before or at the high target they must leave V. The first exit after that time lies in the compact set closure(U) ∖ V, which misses P′. Its intersection with P is finite. In the first case the selected excursions are disjoint in time on a single orbit with no repeated points, so these exits must be distinct. In the second case the finitely many possible exits have bounded forward orbits, giving a common bound on the targets. This is impossible in either case. This proves the sharpness assertion.

## 2. The sequence of auxiliary strips

Number time from zero. Form a sequence a₀,a₁,… of nonnegative integers by concatenating stages k = 1,2,… . Stage k consists of

    L(k) copies of 0, then k copies each of 1, 2, …, k in that order.

Choose L(k) ≥ k so that from the first positive entry of this stage onward, for *every* later N (including that index),

    h(N) ≥ max { 120(k+1)+1,  Σ_{r=1}^k r² }.

This is possible recursively without monotonicity of h. Write nⱼ for the first index at which a reaches j+1. Then

    a₀ = 0,     a_(t+1) ≤ a_t + 1,     a_t ≤ t,
    a_(nⱼ) = j+1,      nⱼ ≥ j+1,      a_t ≥ j+1 − (nⱼ−t)   (0 ≤ t ≤ nⱼ).

In particular a step back to zero may be arbitrarily large. For any fixed i, sufficiently late occurrences of i are followed either by many more copies of i or by a transition to i+1 with a long stay there. A reset from i to 0 at the top of a stage happens at most once. We will use this distinction to analyze the closure of the critical orbit.

## 3. Realization and geometry

We use the one-amplitude realization in [A §1][A], based on [Uyar §§7–10][U]. We specify the exact external input. For a strip (d,H,s) set

    t = s(z−d−iH),       |Im t| < π/2,         core defined by |Im t| < 1.3.

Here and below i in complex coordinates denotes the imaginary unit. Let C = 10⁵⁷. For a locally finite horizontal tiling with heights going to both infinities, s ≥ 1, adjacent scale ratios in both directions at most 10⁴ and

    Σ (s⁻² + |d|/s) ≤ 10⁶,

there exist an entire g and a homeomorphism φ of the plane such that

    |φ(z)−z| ≤ 0.01,        g(φ(z)) = cosh(C cosh t) on the cores,       (1)
    φ is holomorphic on the cores,      g(φ(z)) ∈ [−1,1] on the seams.

The critical values are exactly −1, 1, cosh C, and there are no finite asymptotic values.

**Dependence on the realization theorem.** Uyar's Lemma 3.1 requires both amplitudes. We use the extension in A, whose justification can be summarized as follows. Take B = 10⁴⁸ in Uyar (3.2), so 4·10²⁰/B < 1/(13·10¹²)². The formulas for the folded map before straightening and the distortion majorant in Uyar (7.4)–(7.6), (8.2) depend only on neighboring strip data. For any finite run of strips we may introduce amplitude C cosh 100 on one distant strip, outside that run and its neighbors. On the run the formulas with common amplitude C are unchanged. Thus the local estimates hold and the global integral bound follows by exhaustion by disks, with the uniform bound of Uyar §8. The nonconstant locally Lipschitz folded map satisfies Uyar (8.1), with locally bounded majorant, so Lemma 9.1 gives (1). For the critical values, local failure of injectivity survives a homeomorphic change of variable. Uyar §10.1 excludes branching away from the seam extrema and the relevant central value in the local formulas. Centers realize cosh C and the two interior extrema in (7.7) realize ±1. For an asymptotic curve, pull its tail back by φ. If the limiting value is off [−1,1] the tail stays in one strip by the seam formula. Otherwise it stays between two consecutive center lines, on which the model is at least cosh C. On that full strip or pair of strips make the same distant modification as above. The modified straightening would give a finite asymptotic value in the two-amplitude case, contrary to Uyar's lemma. This use of local agreement concerns the maps before straightening only.

We retain [A §2][A]'s geometry, with offsets computed using the whole scheduled prefix. Set

    b_j = 4096·2^j,       E_s(x) = exp(C exp(sx))    (x ≥ 0),
    G₀ = id,             G_(t+1) = E_(b_(a_t)) ∘ G_t.
    d₀ = 100,            N_j = least integer N ≥ 0 with 2^N > d_j,
    q_j = b_j·2^(N_j),   R_j = G_(nⱼ) ∘ E_(q_j),     d_(j+1) = R_j(d_j).   (2)

Every E used has value and derivative at least 10⁴ on this half-line, since its derivative is sC exp(sx) E_s(x). All scales are finite at each finite index. The recursion uses just h and the schedule, independently of the later parameter selection.

Put the central strip at (0,1,1). Above its upper boundary ℓ₀ = 1+π/2, use

    ℓ_(j+1) = ℓ_j + 26π + 2π/b_j,
    H_j = ℓ_j + 20π + π/b_j,      Y_j = ℓ_j + 26π + 3π/(2b_j).

In block j place 20b_j strips of scale b_j with zero offset, a central region of height 2π/b_j, then 6b_j more zero-offset strips of scale b_j. The final one, centered at Y_j, is the auxiliary strip. In the central region start with s = b_j. Fill each outer quarter with a zero-offset strip of scale 2s, replace s by 2s and repeat in the remaining half. After N_j subdivisions fill the remainder with the two visit strips

    V_(j,ε) = (d_j, H_j + επ/(2q_j), q_j),       ε ∈ {−1,1}.

Reflect the blocks about Im z = 1 below the central strip. Each block is finite and has height at least 26π. Adjacent ratios are at most 4096. The sum of 1/s in the central region is 2/b_j by total height, so its cost is at most 2/b_j² + 2d_j/q_j. The whole cost is at most 1 + 2 Σ 30/b_j < 2. This verifies every tiling hypothesis above.

From the heights and 3 < π < 4 we have

    j+10 < H_j < Y_j−10,     70(j+1) < Y_j < 120(j+1),     71 < Y₀ < 109,
    Y_j−H_j = 6π + π/(2b_j) < 25.

The disks D_j of radius 1 about iY_j are closed and pairwise disjoint. Use the bands W_j given by |Im z−H_j| < 3.

## 4. The parameter and the inverse on auxiliary strips

For v in D₀ let λ = v/cosh C and f_v = λg. Then 70 < |v| < 110 and |λ| < 0.01. For |φ(z)| ≤ 0.1 the point z lies in the central core with |z| ≤ 0.11. Since

    0 < Re cosh(z−i) ≤ cosh(0.11) cos(0.89) < 0.7,
    |cosh(x+iy)|² = sinh² x + cos² y,

(1) bounds |f_v| on this closed disk by 110 cosh(0.7C)/cosh C < 0.001. In particular ±λ converge under iteration to the same attracting fixed point. Indeed the smaller disk of radius 0.01 is invariant and Cauchy's estimate there with radius 0.05 gives derivative at most 0.02. Images of all seams under φ avoid the escaping set. By connectedness of the image under Im ∘ φ⁻¹, any connected set of escaping points meeting φ(V_(j,ε)) stays in that same strip image, which is contained in W_j.

Use the shifted lift of [A §3][A] on Ω = {w : |w| > 1} ∖ (−∞,0]. Take principal complex logarithms and square roots unless specified. Set

    U_v(w) = log(cosh C) + Log w − Log v + Log(1+√(1−(λ/w)²)).

The radicand lies within 0.01 of 1 and the input to the last logarithm has real part greater than 1 and modulus less than 3. Exponentiation and evaluation at v give

    λ cosh U_v(w) = w,                  U_v(v) = C,
    C + log|w| − 6 < Re U_v(w) < C + log|w|,      |Im U_v(w)| < 8.     (3)

Here C−1 < log(cosh C) < C, 4 < log|v| < 5 and 5π/2 < 8. For Re u > 0 and p² = u−1 put

    T(u,p) = Log(u + p √(u+1)).

The two numbers u ± p √(u+1) are reciprocal. Their real parts have equal sign and sum to 2 Re u, so they are positive. Hence t = T(u,p) satisfies cosh t = u, sinh t = p √(u+1), |Im t| < π/2. If Re u > 1, both square roots have absolute real part greater than absolute imaginary part. Thus Re t has the sign of Re p. Moreover

    Re u ≥ 0.9 and |Im u| ≤ 0.1   imply   |Im t| < 1.1.               (4)

Otherwise cos(Im t) ≤ 1/2 forces cosh(Re t) ≥ 1.8 and |sinh(Re t) sin(Im t)| > 1/2.

Define

    u = (U_v(w)+6πi)/C,     θ = T(u,√(u−1)),     B_j^v(w) = φ(iY_j + θ/b_j).

The shift makes Im u positive by (3), avoids the branch point at v and disappears under the outer cosh. By (4) these branches use only cores, are holomorphic on Ω, depend continuously on v, and satisfy

    f_v ∘ B_j^v = id,     |Im B_j^v − Y_j| < 0.011,     B_j^v(Ω) ⊂ Ω.     (5)

We need the enlarged set of allowed transitions

    B_j^v(D_l) ⊂ D_j       for every 0 ≤ l ≤ j+1.                    (6)

Indeed |w| ≤ 120(j+2)+1 there, giving |u| ≤ 1+(log|w|+30)/C ≤ 2+j by (3). As |Re θ| ≤ sinh |Re θ| ≤ |u|, we have |θ| ≤ 4+j. The displacement from iY_j is at most 0.01+(4+j)/b_j < 1.

We will use a common contraction bound δ = 1/20. On the half-plane Im w ≥ 3 every B_j^v is δ-Lipschitz. On a unit circle about such a point the imaginary part after subtracting iY_j has modulus below 0.011. Its first Fourier coefficient has modulus half the absolute derivative at the center, by the Taylor series of the holomorphic function. Thus the derivative has modulus at most 0.022 and one may integrate on segments.

Write Ψ_t^v for the composition B_(a₀)^v ∘ ⋯ ∘ B_(a_(t−1))^v, including the empty identity. For each t the set of parameters

    { v ∈ D₀ : v ∈ Ψ_t^v(D_(a_t)) }

is nonempty by Brouwer's theorem applied to v ↦ Ψ_t^v(w) for any fixed w in the indicated disk. It is compact by projection of a closed subset of the two compact disks, and the sets are nested by (6). Fix v in the intersection and omit v from the notation on the maps. Cancellation gives

    w_t = f^t(v) ∈ D_(a_t),        Ψ_t(w_t) = v,       w_t = B_(a_t)(w_(t+1)).   (7)

This is the fixed-parameter argument of Uyar §4 applied with repetitions and resets. By (1), S = {−λ,λ,v} and there are no finite asymptotic values. On z = φ(x+i) with x real tending to infinity, |z| ≤ x+2 and |f(z)| = |λ| cosh(C cosh x). Thus f is transcendental of infinite order.

## 5. The closed postsingular set

The orbit (7) returns to D₀ infinitely often and reaches every D_j. All its entries are distinct, since it is unbounded. During the positive part of stage k at most Σ_{r=1}^k r² entries so far are outside D₀, and all moduli so far are at most 120(k+1)+1. These bounds persist through the zeros of the next stage. Since |w| < 110 on D₀ and the other two critical orbits stay in the small disk, §2 proves both estimates in part 3 of the theorem.

For each j, let p_j be the unique fixed point of B_j in D_j, using (6) and contraction. Then f(p_j) = p_j and |f′(p_j)| ≥ 20 by (5). Write K for the closure of the orbit of v. We claim

    K′ = ω(v) = ⋃_{j≥0} ( {p_j} ∪ { B_j^r(p_(j+1)) : r = 1,2,… } ).      (8)

The orbit points are distinct, so each subsequential limit at increasing times belongs to K′. Conversely every neighborhood of any member of K′ contains infinitely many orbit points by density, giving such a subsequence. A convergent subsequence at increasing times must, after passing to a subsequence, lie in one D_j, since the disks go to infinity. The stage numbers tend to infinity. Let r be the remaining length of the current run of j, counting the current symbol. If r tends to infinity, the first r−1 inverse steps in the repeated run give distance at most 2δ^(r−1) to p_j by (7). Otherwise pass to a constant r. The next run is then of j+1 for a length tending to infinity, so the limit is B_j^r(p_(j+1)). Both alternatives occur for each j and each finite r by taking suitable positions in arbitrarily late stages. This proves (8).

For fixed j the displayed points with finite r lie in D_j, reach p_(j+1) for the first time at step r and converge as r increases to p_j. The last assertion follows by applying B_j once into D_j and then contracting there. Therefore

    K″ = {p_j : j ≥ 0},                 K‴ = ∅.

The two small orbits have closures with at most one accumulation point in total by §4, so P″ = K″ and P‴ = ∅. Every point added to the orbit in (8) is eventually fixed. The orbit itself does not escape. This proves countability and P ∩ I = ∅, including every finite accumulation point. It also explains the long stays in §2. For a sequence of climbs 0,1,…,k without such stays, a limit at the starting zeros would have its t-th iterate in D_t for every fixed t by continuity and would escape.

## 6. Growth through a scheduled prefix

We adapt [A §4][A] and [Uyar §5][U]. The length of a prefix can far exceed the height index of its last strip. In particular a bound with an error term depending on the total prefix length at its *first* step would be insufficient.

For w in Ω suppose C cosh ξ = U(w)+iκ with κ equal to 0 or 6π, and put ρ = |Re ξ|/s for s ≥ 4096. Then

    |w| ≤ E_s(ρ),            |w| ≥ E_s(ρ−1) if ρ ≥ 2.               (9)

Indeed log|w| ≤ Re U(w) ≤ C exp(sρ). Conversely C sinh(sρ) ≤ C + log|w| + 30 by (3). For sρ ≥ 8192 we have sinh(sρ) ≥ exp(sρ)/3, so log|w| ≥ C exp(sρ)/7 ≥ C exp(s(ρ−1)).

For y = B_(a_t)(w), take ξ equal to the corresponding θ in the cosh formula and scale s = b_(a_t). By (1), (4) and a_t ≤ t,

    ρ ≤ |y|+1,             |y| ≤ ρ + 120(t+1) + 2.

For every w in Ω these comparisons give

    |Ψ_t(w)| + 100 ≤ x       ⇒   |w| + 100 ≤ G_t(x),                  (10)
    |Ψ_t(w)| ≥ x + 500, x ≥ 110
                             ⇒   |w| ≥ G_t(x) + 500(t+1).            (11)

In (11) all iterates from Ψ_t(w) to w inclusive have modulus at least x. For t = 0 these statements are immediate. To pass from t to t+1, apply the induction hypothesis to y above, since Ψ_(t+1)(w) = Ψ_t(y). For (10), ρ ≤ G_t(x)−99, so (9) and the derivative lower bound of 10⁴ yield the result. For (11),

    ρ−1 ≥ G_t(x) + 380(t+1) − 3.

Thus (9) applies on the lower side and the surplus multiplied by 10⁴ exceeds 500(t+2). All earlier iterates are covered by induction. The only bound needed on the visited level was a_t ≤ t, so these estimates hold also at each reset and for any number of repeated steps.

Fix a visit j and abbreviate n = nⱼ. We have

    w ∈ W_(j+1), |Re w| ≤ 20    ⇒   |Ψ_n(w)| ≤ 1000,                (12)
    w ∈ Ω, |w| ≥ R_j(1)         ⇒   |Ψ_n(w)| > 1000.                (13)

For (12), a larger value would imply |w| ≥ G_n(200)+500(n+1) by (11), whereas |w| ≤ 23+120(j+2) and n ≥ j+1. For (13), the opposite inequality on the output would give |w|+100 ≤ G_n(1100) by (10), impossible by (2).

## 7. Inverses from one visit to the next

Follow [Uyar Lemma 6.1][U] and [A §5][A] with the newly selected return time n = nⱼ. In the half-plane Π given by Im w > 1 put

    u(w) = U(Ψ_n(w))/C,           M(w) = u(w)−1.

The identity fⁿ(λ cosh(Cu(w))) = w gives injectivity and nonvanishing derivative. By (3) and (7), M has its unique simple zero at ζ = w_n in D_(j+1). This uses a_n = j+1 and places ζ strictly above W_(j+1), even though the critical orbit later comes back down. By (3) and (13), Re M(w) > 0 on Π for |w| ≥ R_j(1).

Take a holomorphic square root b of the nonvanishing quotient M(w)/(w−ζ) on Π, after removal at ζ. With the principal cuts the roots

    p(w) = b(w) √(w−ζ),           p̃(w) = i b(w) √(ζ−w)

agree above the horizontal line through ζ and are opposite below. Choose T₀ greater than Im ζ and R_j(1). Choose the sign of b to make Re p(iT₀) negative. On the union of Im w ≥ T₀ with the part of Π where Re w ≥ R_j(1), p is continuous, since |Re ζ| ≤ 1. Its real part cannot vanish there because Re M > 0. The union is connected. Apply the same argument on the left with p̃. It follows on W_(j+1) that

    Re w ≥ R_j(1)    ⇒   Re p < 0,      Re w ≤ −R_j(1)    ⇒   Re p > 0.    (14)

The branch p is holomorphic throughout this band. For each sign ε form

    θ₀ = T(u(w),p(w)),
    Z_(j,ε)(w) = φ(d_j + i(H_j + επ/(2q_j)) + θ₀/q_j).

Indeed Ψ_n(w) belongs to Ω, so (3) gives Re u ≥ 1−6/C and |Im u| ≤ 8/C. By (4) the maps Z are holomorphic with disjoint images in the corresponding φ(V_(j,ε)). For z = Z_(j,ε)(w),

    f(z) = Ψ_n(w),        f^(n+1)(z) = w,
    |Im z − H_j| ≤ 0.01 + (π/2+1.1)/q_j < 0.011.                       (15)

On the closed subband |Im w − H_(j+1)| ≤ 1 both maps are δ-Lipschitz by the unit-circle estimate of §4. Write x = Re z, X = Re w and r = |x−d_j|. Then

    |X| + 100 ≤ R_j(r+2),                                             (16)
    r ≥ 5   ⇒   |X| ≥ R_j(r−3)+100,           X(x−d_j) < 0,
                |f^k(z)| ≥ E_(q_j)(r−3)       for 1 ≤ k ≤ n,             (17)
    |X| ≤ 20   ⇒   |f(z)| ≤ 1000.                                      (18)

In fact ρ = |Re θ₀|/q_j differs from r by at most 0.01. Apply (9) to U(Ψ_n(w)) = C cosh θ₀ and use expansion to obtain |Ψ_n(w)|+100 ≤ E_(q_j)(r+2), then use (10). If r ≥ 5 then ρ−1 ≥ r−3+1.99, so |Ψ_n(w)| ≥ E_(q_j)(r−3)+500. By (11) the intermediate iterates have the asserted bound and |w| ≥ R_j(r−3)+500(n+1). Subtracting 120(j+2)+3 still leaves more than 100 in surplus. In particular |X| ≥ R_j(1), so Re u > 1 and (14) gives the sign of Re θ₀. The displacement at most 0.01 cannot change that sign in x−d_j when r ≥ 5. Equation (18) follows from (12) and (15).

## 8. Whole components

Here is the contracting comparison of [A §§6–7][A] with variable visit lengths. The persistent open conditions are from [Uyar Proposition 2.1][U]. Write τ₀ = 0 and τ_(j+1) = τ_j + nⱼ + 1. Define decreasing homeomorphisms F_j from [0,d_j] onto [0,d_(j+1)] by

    F_j(s) = R_j(d_j−s)               for 0 ≤ s ≤ d_j−1,
           = (d_j−s) R_j(1)           for d_j−1 ≤ s ≤ d_j.

The linear part reaches zero, which the exponential part alone cannot do. Both pieces expand distances by at least 10⁴ and the same holds across their join by addition.

For a sign sequence σ and s in [0,100], use Z_j = Z_(j,σ_j) and define

    s₀ = s,       s_(j+1) = F_j(s_j),        c_j = s_j + iH_j.

We have |Z_j(c_(j+1))−c_j| ≤ 13. To see this put a = d_j−s_j and use (16)–(17) with X = s_(j+1). If r ≥ 5 then X > R_j(1), x < d_j, and X = R_j(a). Hence r−3 ≤ a ≤ r+2. Otherwise X ≤ R_j(7), so a ≤ 7 and |x−s_j| ≤ r+a ≤ 12. Use (15) for the imaginary error.

The successive finite pullbacks Z_j ∘ ⋯ ∘ Z_(m−1)(c_m), starting with c_j, differ by at most 13δ^(m−j) when increasing m to m+1. All inputs stay in the closed subbands of half-width one. We obtain limits z_j continuous in σ and s by uniform convergence at each fixed j. They satisfy

    z_j = Z_j(z_(j+1)),       |z_j−c_j| ≤ 13/(1−δ) < 14,
    f^(τ_j)(z₀) = z_j,        z_j ∈ φ(V_(j,σ_j)).                       (19)

The last membership follows by applying the inverse at the next limit, which is inside the open band. Define Φ(σ,s) = z₀. Distinct codes require distinct strip images at some common visit time. With the code fixed, two different real parameters would separate by a factor at least (10⁴)^j after j ideal steps, while equality of z₀ would keep this separation below 28. Thus Φ is a continuous injection from a compact space and hence an embedding.

For 0 < s < 100, the distance of s_j from the nearer endpoint is at least (10⁴)^j min(s,100−s), by expansion and the endpoint interchange. The visit heights tend to infinity, r tends to infinity by (19), and (17) controls **all** intermediate iterates, however long the block. The open fiber therefore escapes. At either endpoint, s_(j+1) = 0 infinitely often. Then |Re z_(j+1)| < 14 and (18) bounds |f(z_j)| by 1000, while visit heights still tend to infinity. Thus both endpoints are missing from I.

Let Q be the connected component of I containing a point of one open fiber. Each Q_j = f^(τ_j)(Q) is connected and lies in I. By the seam separation in §4 it lies in φ(V_(j,σ_j)), hence in W_j. Throughout Q_j,

    y = Z_j(f^(nⱼ+1)(y)).                                            (20)

Indeed the equality locus is relatively closed by continuity, since the forward targets lie in W_(j+1). By (15) it equals Q_j ∩ Z_j(W_(j+1)), relatively open by the open mapping theorem. The locus contains the reference visit, so connectedness suffices.

For u in Q let x_j = Re f^(τ_j)(u). Consider the two open conditions

    interior     10 < x_j < d_j−10,
    exterior     x_j < −10   or   x_j > d_j+10.

Both persist at the next visit by (16)–(17) and (20). In the interior, 10 < r < d_j−10 gives 10 < x_(j+1) ≤ d_(j+1)−100. If x_j < −10 then r > d_j+10 gives x_(j+1) ≥ d_(j+1)+100. If x_j > d_j+10 then x_(j+1) < −10. For each individual u, escape and (18) imply |x_j| > 20 eventually. At such consecutive late visits, failure of both conditions at j implies |x_j−d_j| ≤ 10, hence |x_(j+1)| ≤ R_j(12)−100 ≤ d_(j+1)−100. One condition then holds at j+1. Thus the two unions over time are disjoint relatively open sets covering Q. The interior union contains the reference point by (19), so connectedness excludes the exterior union. For every u in Q we have

    −10 ≤ x_j ≤ d_j+10    for all j.                                 (21)

Project x_m onto [0,d_m] and choose a parameter s^(m) whose ideal orbit reaches that projection, by surjectivity of the F_j. At time τ_m the actual visit of u differs from this ideal point at height H_m by at most 11, using (15), (20) and (21). Pulling back by (20) and comparing with (19) gives

    |u − Φ(σ,s^(m))| ≤ (11+14)δ^m.

Compactness puts u in the closed fiber. The endpoints do not escape, and the entire remaining open arc is connected in I. This proves equality with Q. In particular, (21) at j = 0 puts every one of these components in a common bounded rectangle. No assertion of relative openness in I or of bounded components of the closure of I is involved.

## 9. What the two endpoints accumulate on

Fix either endpoint e of any fiber. At visits where s_j = 0, (19) gives r ≥ d_j−14. By (17) the minimum intermediate modulus tends to infinity along these blocks. At the alternating visits s_j = d_j, the next ideal coordinate is zero. With n = nⱼ the terminal distance satisfies

    |z_(j+1)−w_n| ≤ 14 + |H_(j+1)−Y_(j+1)| + 1 ≤ 40.

Both targets and all their successive auxiliary pullbacks lie in Im w ≥ 3. The same suffix of inverse branches takes these targets to the two orbits at intermediate times. By (5), (7), (15) and the contraction of §4,

    |f^(τ_j+1+t)(e) − w_t| ≤ 40δ^(n−t)       for 0 ≤ t ≤ n.            (22)

For each fixed t this tends to zero along these visits. Since ω(e) is closed in the plane, it contains K. Conversely, along a subsequence with a finite limit the visit points themselves and the blocks starting at ideal zero are excluded by the preceding bounds. In the remaining blocks, if n−t stayed bounded on a further subsequence then a_t ≥ j+1−(n−t) would tend to infinity. Equations (7) and (22) would force unbounded moduli tending to infinity. Hence n−t tends to infinity and (22) puts the finite limit in K. This proves ω(e) = K and completes the theorem.

## Sources

The external mathematical inputs are the strip realization specified in §3 and the bounded-postsingular-set theorem in §1. The remaining citations identify prior results and methods. No formal verification of this extension is claimed.

[PC]: https://openrsi.foundation/openrsi-physics/commons/p/PC-014994/
[UB]: https://aliuyar.dev/math/eremenko-conjecture-class-b/
[U]: https://raw.githubusercontent.com/aliuyar1234/eremenko-conjecture-speiser-class-lean4/ffa856bf4a77c21364f1707c046e33aa8310eac3/PAPER.pdf
[A]: https://github.com/gitchw/physics-commons-contributions/blob/d1f1bd9f352723eb83ae8e7a3b81ffb5d29256f3/pc14995/proof.md
[I95]: https://github.com/OpenRSI-Foundation/physics-commons/issues/16253
[I93]: https://github.com/OpenRSI-Foundation/physics-commons/issues/14696
[I92]: https://github.com/OpenRSI-Foundation/physics-commons/issues/16153
[R]: https://arxiv.org/pdf/math/0610453v2
[BR]: https://link.springer.com/article/10.1365/s13291-025-00300-1
[MRW]: https://arxiv.org/pdf/2108.10256v5
