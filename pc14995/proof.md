# Three critical values and a Cantor family of bounded escaping components

## The result

For an entire function f write I(f) for the points z of the complex plane with |fⁿ(z)| tending to infinity. Write CV(f) for the set of critical values and AV(f) for the set of finite limits of f along continuous curves tending to infinity.

**Theorem.** There exist a transcendental entire function f of infinite order, nonzero complex numbers λ and v, and a topological embedding

    Φ : {−1,1}^ℕ₀ × [0,100] → ℂ

with the following properties.

1. CV(f) = {−λ, λ, v} has cardinality three, AV(f) is empty, and v is the only escaping critical value.
2. For every sequence σ, the set Φ({σ} × (0,100)) is a **whole connected component of I(f)**. All these components lie in one bounded rectangle.
3. Both endpoints of every arc have unbounded orbits with bounded subsequences.

Thus one function in the Speiser class has continuum many bounded escaping components. Each is an open arc in the sense of being homeomorphic to an open interval. It is not relatively open in I(f), since codes differing arbitrarily late give points on other components arbitrarily close to each of its points. No minimality assertion about the number three is intended.

**Scope and credit.** [PC-14995](https://openrsi.foundation/openrsi-physics/commons/p/PC-014995/) asks whether a bounded component can occur. [Ali Uyar, Theorem A, December 28, 2026][U] already answers yes with four critical values and no finite asymptotic values. We use his strip realization argument, critical-orbit selection, inverse sign change and persistent open conditions. Section numbers prefixed by U refer to that fixed paper. We give the details needed to change the amplitude, geometry and dynamics. In particular the hypothesis about both amplitudes in U Lemma 3.1 requires attention.

[PC-14993, #14696][I93] gives a Cantor family of arcs in distinct bounded components at finite orders above three. [PC-14992, #16153][I92] identifies whole open arcs at finite orders above two. See the [first pinned argument][P93] and the [second pinned argument, §§6–8][P92]. We use the idea of coding many components and testing both ends. Here the analytic construction is different. We obtain complete arcs from uniform contraction on horizontal bands and expanding real interval maps. These results coexist with the [finite-order theorem in class B][RRRS] and [Rempe's bounded-postsingular-set theorem][R]. Our function has infinite order and an escaping critical value.

## 1. A consequence of the strip realization proof

A strip has data (d,h,s), with d,h real and s ≥ 1. Write

    t = s(z − d − ih),      strip: |Im t| < π/2,      core: |Im t| < 1.3.
    B = 10^48,              C = 10^9 B.

Use a locally finite horizontal tiling of the plane by such strips, with common boundary lines called seams. The heights tend to both infinities. Suppose the ratio of adjacent scales in either order is at most 10⁴ and

    Σ_strips (1/s² + |d|/s) ≤ 10⁶.                                (1)

**Realization with one amplitude.** There are a homeomorphism φ of the plane and an entire g such that

    |φ(z) − z| ≤ 0.01 everywhere,
    g(φ(z)) = cosh(C cosh t) on every core, with φ holomorphic there,
    g(φ(z)) ∈ [−1,1] on every seam,
    CV(g) = {−1,1,cosh C},       AV(g) = ∅.                         (2)

Here is a derivation from [U §§7–10][U]. It uses the construction before straightening, so a change of a distant strip never requires two normalized holomorphic functions to agree.

* In U (3.2) take a = C and A = C cosh 100. The numerical condition holds since 1 + 3π < 13 and 4·10²⁰/B < 1/(13·10¹²)². Use the formulas of U §7 with every amplitude equal to C. The seam grid starts at horizontal coordinate zero and uses just the two adjacent strips. The rounding, the half-cell formulas U (7.4)–(7.6) and the majorant U (8.2) on each side are local in these data. Denote the resulting map by F and the sum of the majorants by W.
* On any prescribed finite block of consecutive strips, these formulas, including those at the seams, are unchanged if one strip outside the block and its neighbors is assigned amplitude A. The modified tiling meets the two-amplitude hypotheses of U Lemma 3.1. Thus the agreement, local Lipschitz property, core and seam formulas of U §7 and the local distortion estimates of U §8 hold on every compact set here. For the integral, each fixed disk has exactly the same W there as one such modified tiling. Hence its integral is at most c² with c = 1/(10¹²(1+3π)). Exhausting the plane gives this bound globally. In particular U (8.1) holds, with W locally bounded and W(1−|μ|²) ≥ 1 where the Beltrami coefficient μ is nonzero, almost everywhere. F is nonconstant on the cores. U Lemma 9.1 now gives F = g ∘ φ with the first three properties in (2).
* Local injectivity is invariant under homeomorphic reparametrization. The local argument of U §10.1 works with the list {−1,1,cosh C}. In more detail, away from these values each incident closed half cell has an injective coordinate change followed locally by a conformal map. At a seam, grid nodes and midpoints have values ±1, so at a remaining join there is a short common segment in all incident pieces, horizontal on a seam and vertical on an internal wall. The points of this segment have singleton fibers in a fixed small neighborhood, by injectivity on each piece. This excludes local degree greater than one for g. Inside a core use the formula directly. The center t = 0 realizes cosh C by evenness, and the two interior extrema at parameters 2 and 3 in U (7.7) realize ±1 since the integer m in that formula is at least four. Arbitrarily close pairs about either extremum have identical images.
* For a value outside [−1,1], use a bounded neighborhood avoiding that segment. Any connected subset of its preimage under F stays in a single strip. For a value on the segment take a small neighborhood in |w| < 2. The center lines have F ≥ cosh C, so any connected subset of its preimage stays between two adjacent center lines. In either case the entire relevant strip or pair of strips agrees with the pre-straightening map of a two-amplitude tiling obtained by changing one distant strip. If an asymptotic curve existed for g, its pullback by φ would tend to infinity and its tail would stay in that strip or pair. Applying the modified tiling's homeomorphism to this tail would give the same finite asymptotic value for the modified entire function, contrary to U Lemma 3.1. This proves (2).

For cross-checking the separation between local bounds and the list of values, see Uyar's pinned [Realization][UR], [Critical][UC] and [Asymptotic][UA] sources. We rely on the analytic results in [U][U] and make no formal-verification claim for (2) or for this paper.

## 2. The tiling and the trapping disk

For integers j ≥ 0 set

    b_j = 4096·2^j,        E_s(x) = exp(C exp(sx))   for x ≥ 0,
    L_0 = id,              L_(j+1) = E_(b_j) ∘ L_j,
    d_0 = 100.

Once d_j is known choose the least nonnegative integer N_j with 2^(N_j) > d_j. Define

    q_j = b_j·2^(N_j),     R_j = L_(j+1) ∘ E_(q_j),
    d_(j+1) = R_j(d_j).                                            (3)

All E_s used here have value and derivative at least 10⁴ on the nonnegative axis. In particular d_j ≥ 100. The real numbers in (3) specify a sequence by finite recursion at each stage.

Put the central strip at (0,1,1), and set ℓ₀ = 1 + π/2. Above it use blocks with

    ℓ_(j+1) = ℓ_j + 26π + 2π/b_j,
    H_j = ℓ_j + 20π + π/b_j,       Y_j = ℓ_j + 26π + 3π/(2b_j).

Block j starts at ℓ_j, with 20b_j ordinary strips of scale b_j, a region of height 2π/b_j centered at H_j, and 6b_j more ordinary strips of scale b_j. Ordinary strips have d = 0. The last ordinary strip has center Y_j and is called the auxiliary strip. In particular the zeroth auxiliary strip is **above** the central strip.

In the middle region, starting with s = b_j and height 2π/s, put one ordinary strip of scale 2s in each outer quarter. Continue in the middle half with s doubled. After N_j steps fill the remaining region with the two visit strips

    V_(j,ε) = (d_j, H_j + επ/(2q_j), q_j),     ε ∈ {−1,1}.

Below the central strip use the reflection of the upper tiling about Im z = 1, retaining horizontal offsets. Each block has positive height at least 26π and only finitely many strips. Adjacent scale ratios are at most 4096. In the middle region Σ 1/s = 2/b_j and all scales are at least b_j. Its cost in (1) is at most 2/b_j² + 2d_j/q_j ≤ 2/b_j² + 2/b_j. The other rows cost 26/b_j per block. Including the reflection and central strip gives at most 1 + 2 Σ 30/b_j < 2. Hence (2) applies.

The following deliberately loose height estimates follow by summing the geometric series in 1/b_j, using 3 < π < 4.

    j + 10 < H_j < Y_j − 10,      70(j+1) < Y_j < 120(j+1),
    70 < Y_0 − 1 < Y_0 + 1 < 110.                                 (4)

Let D_j be the closed disk of radius 1 about iY_j. For v ∈ D₀ set

    λ = v/cosh C,                 f_v = λg.

Thus 70 < |v| < 110 and |λ| < 0.1. The disk |z| ≤ 0.1 is forward invariant. In fact for |φ(z)| ≤ 0.1 one has |z| ≤ 0.11, inside the central core. With t = z − i,

    0 < Re cosh t ≤ cosh(0.11) cos(0.89) < 0.7,
    |f_v(φ(z))| ≤ 110 cosh(0.7 C)/cosh C < 0.1.

We used |cosh(x+iy)|² = sinh² x + cos² y. In particular all images under φ of seams avoid I(f_v). Every connected subset of I(f_v) meeting φ(V_(j,ε)) stays in this same image, by applying Im ∘ φ⁻¹. Both such images are contained in

    ℋ_j = {z : |Im z − H_j| < 3}.

The shift of the central strip is important. Centering it at zero with this common amplitude would send φ(0) to v.

## 3. A regular auxiliary branch and one escaping critical value

Use the slit domain Ω = {w : |w| > 1} ∖ (−∞,0]. Write Log and √ for principal branches except where a sign is specified. Define, as in U §4,

    U_v(w) = log(cosh C) + Log w − Log v + Log(1 + √(1 − (λ/w)²)).

The last radicand has distance less than 0.01 from 1 and the argument of the last logarithm has real part greater than 1 and modulus less than 3. Exponentiating gives

    λ cosh U_v(w) = w,                U_v(v) = C,
    C + log|w| − 6 < Re U_v(w) < C + log|w|,       |Im U_v(w)| < 8.    (5)

Indeed C − 1 < log(cosh C) < C, 4 < log|v| < 5, and the imaginary parts are bounded in sum by 5π/2 < 8.

For Re u > 0 and p² = u − 1 write

    T(u,p) = Log(u + p √(u+1)).

The two numbers u ± p √(u+1) are reciprocal with sum 2u. A nonzero number and its reciprocal have real parts of the same sign, so both real parts are positive. Thus t = T(u,p) satisfies cosh t = u, sinh t = p √(u+1) and |Im t| < π/2. If Re u > 1, then Re t has the sign of Re p, since the real parts of the two square roots dominate their imaginary parts in absolute value and √(u+1) has positive real part. We also use

    Re u ≥ 0.9,  |Im u| ≤ 0.1    ⇒    |Im t| < 1.1.                 (6)

Otherwise cos(Im t) ≤ 1/2 forces cosh(Re t) ≥ 1.8 and |sinh(Re t)| > 1. Then |Im u| = |sinh(Re t) sin(Im t)| > 1/2, a contradiction.

The unshifted inner inverse would branch at w = v. For all auxiliary steps use instead

    u = (U_v(w) + 6πi)/C,       θ_v(w) = T(u, √(u−1)),
    B_k^v(w) = φ(iY_k + θ_v(w)/b_k).

By (5), Im u is strictly positive. This choice is holomorphic on Ω, continuous also in v, and (6) puts the argument of φ inside the auxiliary core. The three added periods disappear under cosh. Thus

    f_v(B_k^v(w)) = w,      |Im B_k^v(w) − Y_k| < 0.011,      B_k^v(Ω) ⊂ Ω.

For w ∈ D_(k+1), (4)–(5) imply

    |u| ≤ 1 + (log|w| + 30)/C ≤ 2 + k.

Indeed |w| ≤ 120(k+2)+1. Since |Re θ_v| ≤ sinh |Re θ_v| ≤ |u|, we get |θ_v| ≤ 4+k. Hence B_k^v(D_(k+1)) lies in D_k since (4+k)/b_k + 0.01 ≤ 4/4096 + 0.01 < 1.

Write Ψ_n^v = B_0^v ∘ ⋯ ∘ B_(n−1)^v with Ψ_0^v the identity. For any fixed w ∈ D_n the continuous map v ↦ Ψ_n^v(w) sends the closed disk D₀ into itself and has a fixed point by Brouwer's theorem. The sets

    {v ∈ D₀ : v ∈ Ψ_n^v(D_n)}

are therefore nonempty, compact by projection from D₀ × D_n and nested by the disk inclusions. Choose v in their intersection and henceforth drop the parameter, writing f, U, B_k and Ψ_n. Cancellation of inverse branches yields

    w_n = fⁿ(v) ∈ D_n,                  Ψ_n(w_n) = v.               (7)

Thus v escapes. By (2) the critical values of f are exactly −λ, λ and v. The first two stay in the trapping disk. Nonzero scaling preserves absence of finite asymptotic values. Along z = φ(x+i) for real x → +∞ we have |z| ≤ x+2 and |f(z)| = |λ| cosh(C cosh x). Therefore f is transcendental of infinite order.

## 4. Growth estimates in a block

We give the estimates in the actual plane of iteration. In either type of strip let s be its scale and suppose

    C cosh t = U(w) + iκ,      κ ∈ {0,6π},     ρ = |Re t|/s,
    w ∈ Ω,                    s ≥ 4096.

Then

    |w| ≤ E_s(ρ),       and if ρ ≥ 2 then |w| ≥ E_s(ρ−1).           (8)

For the upper bound use log|w| < Re U(w) ≤ C exp(sρ). For the lower bound put a = sρ ≥ 8192. By (5),

    C sinh a ≤ C |cosh t| ≤ C + log|w| + 30.

As sinh a ≥ exp(a)/3, this gives log|w| ≥ C exp(a)/7 ≥ C exp(a−s).

For y = B_k(w), with ρ from its auxiliary inverse, the displacement bound and (4), (6) give

    ρ ≤ |y| + 1,                   |y| ≤ ρ + 120(k+1) + 2.         (9)

For any n ≥ 0 and w ∈ Ω we claim

    |Ψ_n(w)| + 100 ≤ x       ⇒  |w| + 100 ≤ L_n(x),                (10)
    |Ψ_n(w)| ≥ x + 500, x ≥ 110
                              ⇒  |w| ≥ L_n(x) + 500(n+1).          (11)

In (11) every iterate from Ψ_n(w) through w has modulus at least x. Both assertions hold at n = 0. For n = k+1 apply induction to y = B_k(w), since Ψ_(k+1)(w) = Ψ_k(y). In (10) this gives ρ ≤ L_k(x)−99. Apply (8) and the derivative bound in §2. In (11) it gives

    ρ − 1 ≥ L_k(x) + 380(k+1) − 3.

Thus (8) applies on the lower side. Multiplication of the surplus by at least 10⁴ gives more than 500(k+2), and the preceding iterates satisfy the induction bound.

Let n = j+1. Two consequences are

    w ∈ ℋ_(j+1), |Re w| ≤ 20        ⇒  |Ψ_n(w)| ≤ 1000,             (12)
    w ∈ Ω, |w| ≥ R_j(1)             ⇒  |Ψ_n(w)| > 1000.             (13)

For (12) a larger value would give |w| ≥ L_n(200)+500(n+1) by (11), whereas |w| ≤ 23+120(j+2). For (13) a value at most 1000 would give |w|+100 ≤ L_n(1100) by (10), while R_j(1) = L_n(E_(q_j)(1)) > L_n(1100).

## 5. Two contracting visit inverses

Continue with n = j+1. We return to the **unshifted** lift at the visit. On the half-plane Π = {Im w > 1} let

    u(w) = U(Ψ_n(w))/C,            M(w) = u(w) − 1.

This is well-defined since all auxiliary inverses map Ω into Ω. The identity

    fⁿ(λ cosh(C u(w))) = w

makes M injective with nonzero derivative. By (5) and (7), M has a simple zero at ζ = w_n, the only one. This point lies above ℋ_(j+1) by (4). By (5), (13) and log 1000 > 6, Re M(w) > 0 for w ∈ Π with |w| ≥ R_j(1).

Here is the sign choice, following U Lemma 6.1. The nonvanishing holomorphic quotient M(w)/(w−ζ), extended at ζ, has a holomorphic square root a on Π. Set

    p(w) = a(w) √(w−ζ),              p̃(w) = i a(w) √(ζ−w).

With the respective principal-root cuts these agree above the horizontal line through ζ and are opposite below it. In particular p is holomorphic on ℋ_(j+1). Choose T₀ larger than both Im ζ and R_j(1), and choose the sign of a to make Re p(iT₀) negative. On the union of {Im w ≥ T₀} and the right part {w ∈ Π : Re w ≥ R_j(1)}, p is continuous and its real part cannot vanish. This connected union misses the cut since |Re ζ| ≤ 1. The same argument for p̃ on the upper and left parts gives Re p̃ < 0 there. Consequently on ℋ_(j+1),

    X = Re w ≥ R_j(1)   ⇒  Re p(w) < 0,
    X ≤ −R_j(1)         ⇒  Re p(w) > 0.                             (14)

For either sign ε put, on ℋ_(j+1),

    t = T(u(w),p(w)),
    Z_(j,ε)(w) = φ(d_j + i(H_j + επ/(2q_j)) + t/q_j).

By (5)–(6) these are holomorphic maps into φ(V_(j,ε)). For z = Z_(j,ε)(w) the core formula and λ cosh U(Ψ_n(w)) = Ψ_n(w) give

    f(z) = Ψ_n(w),     f^(j+2)(z) = w,
    |Im z − H_j| ≤ 0.01 + (π/2+1.1)/q_j < 0.011.                   (15)

In particular the two ranges are disjoint. Throughout the closed subband |Im w − H_(j+1)| ≤ 1 each Z is Lipschitz with constant 1/20. Indeed take the circle of radius one around such a point. The first Fourier coefficient of the imaginary part of Z − iH_j on that circle has modulus |Z′(w)|/2, by its holomorphic Taylor expansion. By (15) this gives |Z′(w)| ≤ 0.022. Integrate on segments in the convex subband.

Write x = Re z and r = |x−d_j|. We need the following bounds for all w in the band, uniformly in the sign.

    |X| + 100 ≤ R_j(r+2).                                         (16)
    If r ≥ 5 then
        |X| ≥ R_j(r−3) + 100,        X(x−d_j) < 0,
        |f^k(z)| ≥ E_(q_j)(r−3)    for 1 ≤ k ≤ j+1.               (17)
    If |X| ≤ 20 then |f(z)| ≤ 1000.                               (18)

Indeed |ρ−r| ≤ 0.01 for ρ = |Re t|/q_j. By (8) and expansion, |Ψ_n(w)|+100 ≤ E_(q_j)(r+2). Use (10). If r ≥ 5, then ρ ≥ 4.99 and ρ−1 ≥ r−3+1.99. Thus |Ψ_n(w)| ≥ E_(q_j)(r−3)+500 by (8). Apply (11) with its threshold set to E_(q_j)(r−3). Subtracting the possible imaginary contribution 120(j+2)+3 from the lower bound for |w| still leaves more than 100 in surplus. We have |X| ≥ R_j(1), hence Re M > 0. The sign of x−d_j is that of Re t by the displacement estimate and r ≥ 5. Now (14) and the sign rule for T prove (17). Finally (18) follows from (12) and (15).

## 6. A real interval map that includes the endpoints

The estimates at large distances alone leave room near a fold. For each j use the following auxiliary map from [0,d_j] onto [0,d_(j+1)].

    P_j(s) = R_j(d_j−s)                  if 0 ≤ s ≤ d_j − 1,
           = (d_j−s) R_j(1)             if d_j − 1 ≤ s ≤ d_j.         (19)

In (19) the join is one unit to the left of d_j. This is a strictly decreasing homeomorphism interchanging left and right endpoints. It expands all distances by a factor at least 10⁴, including across the join by addition. The linear piece fills the gap that the positive value R_j(0) would otherwise leave. We do not assert that the real parts follow (19) exactly.

Fix an arbitrary sequence σ of signs and abbreviate Z_j = Z_(j,σ_j). Start s₀ = s ∈ [0,100], put s_(j+1) = P_j(s_j) and c_j = s_j + iH_j. We claim the one-step estimate

    |Z_j(c_(j+1)) − c_j| ≤ 13.                                     (20)

Write X = s_(j+1), x = Re Z_j(c_(j+1)), r = |x−d_j| and a = d_j−s_j. If r ≥ 5 then (17) gives X > R_j(1) and x < d_j, so X = R_j(a). By (16)–(17), r−3 ≤ a ≤ r+2. If r < 5 then X ≤ R_j(7) by (16), so a ≤ 7 even on the linear piece. Hence |x−s_j| ≤ r+a ≤ 12 in this case. In both cases (15) proves (20).

For m ≥ j let

    z_(j,m) = (Z_j ∘ ⋯ ∘ Z_(m−1))(c_m),        z_(j,j) = c_j.

All inputs stay in the closed subbands of half-width one. By (20) and contraction,

    |z_(j,m+1) − z_(j,m)| ≤ 13 (1/20)^(m−j).

Consequently the limits z_j = z_j(σ,s) exist uniformly in both parameters at each fixed j, and

    |z_j − c_j| ≤ 13·20/19 < 14,              z_j = Z_j(z_(j+1)).
    |Im z_j − H_j| < 0.011,                  z_j ∈ φ(V_(j,σ_j)).    (21)

The membership and strict imaginary bound follow from the inverse identity after taking the limit, since the next limit is inside the open band. The limit maps are continuous in the product topology, as each finite pullback depends continuously on s and on finitely many signs.

Put τ₀ = 0, τ_(j+1) = τ_j + j+2. By (15), f^(τ_j)(z₀) = z_j. Define Φ(σ,s) = z₀. Different codes give different points, since a differing sign requires a visit in disjoint strip images at the same time. For a fixed code, two different starting parameters separate under (19) by at least (10⁴)^j times their initial distance, whereas equal starting points would keep that separation below 28 by (21). Thus Φ is a continuous injection from a compact space into the plane, hence an embedding.

**Escape and both ends.** The distance of s_j from the nearer endpoint is at least (10⁴)^j min(s,100−s), by expansion and interchange of the endpoints. For 0 < s < 100 the visits tend to infinity in height. Their distances r from the fold tend to infinity by (21), and every intermediate iterate tends to infinity by (17). This proves escape at every time. At s = 0 or 100 the ideal visits alternate between the left and right endpoints. At infinitely many visits j+1 we have s_(j+1) = 0 and |Re z_(j+1)| < 14, so |f(z_j)| ≤ 1000 by (18). The visits themselves still have unbounded heights. This proves the two endpoint assertions.

## 7. Exhaustion of the connected component

Fix 0 < s < 100 and let Q be the component of Φ(σ,s) in I(f). Put Q_j = f^(τ_j)(Q). Each Q_j is connected, consists of escaping points, and meets φ(V_(j,σ_j)) by (21). The seam barriers of §2 imply Q_j ⊂ φ(V_(j,σ_j)) ⊂ ℋ_j.

On Q_j the identity

    y = Z_j(f^(j+2)(y))                                             (22)

holds everywhere. Indeed its locus is relatively closed by continuity since the target lies in ℋ_(j+1). It equals Q_j ∩ Z_j(ℋ_(j+1)) since f^(j+2) ∘ Z_j is the identity by (15). This intersection is relatively open by the open mapping theorem. It contains z_j. Connectedness gives (22), even if no paths through points of Q are known.

For any u ∈ Q write x_j = Re f^(τ_j)(u). At a visit consider the two open conditions

    interior:      10 < x_j < d_j−10,
    exterior:      x_j < −10  or  x_j > d_j+10.

Each persists at the next visit, as in U Proposition 2.1. To see this use (22) and set r = |x_j−d_j|.

* In the interior, 10 < r < d_j−10. Equations (16)–(17) give 10 < x_(j+1) ≤ d_(j+1)−100.
* If x_j < −10 then r > d_j+10 and x_(j+1) ≥ d_(j+1)+100 by (17).
* If x_j > d_j+10 then x_(j+1) < −10 by (17).

For each u we have |x_j| > 20 eventually, by (18) and escape. Choose consecutive visits j and j+1 beyond that point. If neither condition holds at j, then |x_j−d_j| ≤ 10. Equation (16) gives |x_(j+1)| ≤ R_j(12)−100 ≤ d_(j+1)−100. Thus one of the conditions holds at j+1. This argument is pointwise.

The two unions over all visits are disjoint relatively open sets covering Q, by persistence. The reference orbit enters the interior by (21) and expansion. Connectedness rules out the entire exterior union. Consequently

    −10 ≤ x_j ≤ d_j+10             for every u ∈ Q and every j.    (23)

It remains to exclude additional points even within these bounds. For u ∈ Q and any terminal index m, project x_m to the nearest point of [0,d_m], calling the result a_m. Choose s^(m) ∈ [0,100] whose ideal orbit reaches a_m at step m. This is possible by (19). The terminal point f^(τ_m)(u) differs from a_m + iH_m by at most 11, by (23) and the height estimate (15) applied via (22). Both it and the ideal terminal point lie in the closed subband of half-width one. Pulling back with (22) and the contraction estimate, then adding the tail in (21), gives

    |u − Φ(σ,s^(m))| ≤ (11+14)(1/20)^m.

The compact image of {σ} × [0,100] therefore contains u. Its two endpoints do not escape. Conversely its open arc is connected, consists of escaping points and contains the reference point. Hence Q equals precisely this open arc. At j = 0, (23) confines all the components constructed here to [−10,110] × (H₀−3,H₀+3) in real and imaginary coordinates.

This proves the theorem for connected components in the plane. A path in I(f) through one of these points stays on its arc. The compact closure of each arc adds two nonescaping points, and the argument makes no assertion of boundedness for components of the closure of I(f).

## Sources and scope of verification

The [Bergweiler–Rempe survey, Question 7.68][BR] ([arXiv version](https://arxiv.org/abs/2507.11370)) uses the universal formulation, which this construction disproves. The positive answer to the existential formulation predates this work. [Uyar's fixed theorem statements][A] concern his four-value example. The proof here uses [his paper][U] as an external mathematical reference, in particular the local folding and straightening results specified in §1. The accompanying [checks](check.py) test bounds and logic on finite inputs. No computational step substitutes for those analytic results.

[U]: https://raw.githubusercontent.com/aliuyar1234/eremenko-conjecture-speiser-class-lean4/ffa856bf4a77c21364f1707c046e33aa8310eac3/PAPER.pdf
[UR]: https://raw.githubusercontent.com/aliuyar1234/eremenko-conjecture-speiser-class-lean4/5c3ad8ebbc91dc517a8ba91244b1467d1df21418/Speiser/Realization.lean
[UC]: https://raw.githubusercontent.com/aliuyar1234/eremenko-conjecture-speiser-class-lean4/5c3ad8ebbc91dc517a8ba91244b1467d1df21418/Speiser/Critical.lean
[UA]: https://raw.githubusercontent.com/aliuyar1234/eremenko-conjecture-speiser-class-lean4/5c3ad8ebbc91dc517a8ba91244b1467d1df21418/Speiser/Asymptotic.lean
[I92]: https://github.com/OpenRSI-Foundation/physics-commons/issues/16153
[I93]: https://github.com/OpenRSI-Foundation/physics-commons/issues/14696
[P92]: https://github.com/gitchw/physics-commons-contributions/blob/5b1d7afbf4fbb09d2de49abcba2cddcb58643401/pc14992/proof.md
[P93]: https://github.com/gitchw/physics-commons-contributions/blob/a6f18dd069a0524dda4461b0740f00c2a6b87a3e/pc14993/proof.md
[RRRS]: https://arxiv.org/abs/0704.3213
[R]: https://arxiv.org/abs/math/0610453
[BR]: https://link.springer.com/article/10.1365/s13291-025-00300-1
[A]: https://github.com/aliuyar1234/eremenko-conjecture-speiser-class-lean4/blob/5c3ad8ebbc91dc517a8ba91244b1467d1df21418/Audit.lean
