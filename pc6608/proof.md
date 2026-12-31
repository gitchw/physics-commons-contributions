# A sign-variation bound at separated scales for the classical Liénard equation

## 1. Results

Use the original real system

    dx/dt = y − F(x),      dy/dt = −x,
    F(x) = Σ a_l x^l,      1 ≤ l ≤ d,      a_d = 1,      d odd.

Let V denote the number of changes of sign in an ordered list after zeros are deleted. We count geometrically distinct periodic orbits, always excluding the equilibrium. The bounds below include every such orbit, so in the stated regions all of them are isolated.

### One coefficient going to infinity

Fix odd integers 3 ≤ k < d, a finite M > 0 and a sign σ. In

    F(x) = x^d + σ B x^k + Σ a_l x^l,      1 ≤ l < d, l ≠ k,

for all sufficiently large B > 0, uniformly for every choice |`a_l`| ≤ M, the number N satisfies

    N ≤ V(a_1, a_3, …, a_(k−2), σ) + 1{σ < 0}.                 (1)

The upper bound is sharp for every prescribed pattern of odd signs and zeros below k, allowing the coefficients to vary with B. If the remaining coefficients are arbitrary fixed real numbers, the eventual **exact** count is

    N = 1{there is a nonzero odd coefficient below k
           and the first such coefficient has sign −σ} + 1{σ < 0}.  (2)

Here “first” means lowest degree. All orbits in (2) are hyperbolic. The formula includes arbitrary fixed coefficients above k as well as below it. For instance, with d = 7 and k = 5 the uniform family with σ = −1 can have three cycles. Any single fixed choice of the other coefficients gives at most two eventually. The distinction between uniform and pointwise statements is essential.

### Several scales

Here is the general theorem, which also permits unbounded coefficients in the remaining positions. Choose any list of odd degrees

    3 ≤ k_0 < k_1 < … < k_s = d,       s ≥ 1.

Write `A_i` = |`a_(k_i)`| > 0 and `σ_i` = sign(`a_(k_i)`), so `A_s` = `σ_s` = 1. Define the radii and heights by

    L   = max(1, |a_1|),
    R_0 = (L / A_0)^(1/(k_0−1)),        H_0 = L R_0,
    R_i = (A_(i−1) / A_i)^(1/(k_i−k_(i−1))),    1 ≤ i ≤ s,
    H_i = A_i R_i^(k_i) = A_(i−1) R_i^(k_(i−1)).

In particular `H_0 = A_0 R_0^(k_0)`. Write `b_(i,l) = a_l R_i^l / H_i`. Fix any K > 0.

**Theorem.** There is a δ in (0,1), depending only on the degree list and K, such that the following conditions suffice.

1. `R_(i−1)` / `R_i` ≤ δ for 1 ≤ i ≤ s.
2. |`b_(0,2)`| ≤ K and |`b_(0,l)`| ≤ δ for 3 ≤ l < `k_0`.
3. In every open interval `k_(i−1)` < l < `k_i`, odd l satisfy |`b_(i,l)`| ≤ δ. For even l there is one sign `e_i` per interval such that −δ ≤ `e_i` `b_(i,l)` ≤ K. These signs can differ between intervals.

Then, putting

    V_0 = V(a_1, a_3, …, a_(k_0)),
    V_out = V(σ_0, σ_1, …, σ_s),

we have

    V_out ≤ N ≤ V_0 + V_out ≤ V(a_1, a_3, …, a_d) ≤ (d−1)/2.       (3)

Each change of sign between successive selected degrees contributes exactly one hyperbolic outer orbit. It attracts if the higher coefficient is positive and repels otherwise. More precisely, the outer orbits are the ones with max|x| above √(`R_0` `R_1`). Each lies in the interval for max|x| bounded below by √(`R_(i−1)` `R_i`) and above by √(`R_i` `R_(i+1)`), with the last upper endpoint taken as infinity. No orbit lies on a dividing boundary. For `k_0` = 3 equality N = `V_0` + `V_out` always holds and every cycle is hyperbolic.

For consecutive selected powers 3,5,…,d this gives the **exact number of cycles from the signs of the odd coefficients**. Each intervening even coefficient is free up to K times the geometric mean of the neighboring magnitudes, using L in place of |`a_1`| at degree two. Indeed when there is just one even power in a gap its sign is unrestricted. There is no smallness assumption on K or bound on the linear coefficient. For `k_0` > 3 the upper count in (3) is attainable for every sign pattern through `k_0` and of the selected coefficients. These assertions are asymptotic in the separation, with no numerical value of δ asserted.

For a concrete example, take T > 0 and use the polynomial

    F(x) = x + c_2 T^6 x² − T^12 x³ + c_4 T^11 x⁴ + T^10 x⁵
             + c_6 T^8 x⁶ − T^6 x⁷ + c_8 T^3 x⁸ + x⁹.               (4)

For all sufficiently large T there are exactly four hyperbolic cycles, uniformly for |`c_l`| ≤ K, including mixed signs and coefficients varying with T. The radii are T^(−6), T, T², T³. The scaled equations may retain nonzero even terms on every scale.

## 2. Half-orbits and a bound uniform in their shape

A periodic trajectory is a simple closed curve by uniqueness, oriented clockwise. It meets each open half of the y-axis once. Indeed the integral of x over a period vanishes, so it crosses the axis. Every crossing at y > 0 goes right and every crossing at y < 0 goes left. Crossings of a simple closed curve along the axis alternate, and the origin cannot be on the orbit. Thus there are just two crossings and the curve surrounds the origin. On the right, y decreases and x has just one maximum since at every critical point of x we have x″ = −x < 0. Apply the same argument after central reflection on the left. Hence one fixed point on the positive section counts one curve.

We will sometimes replace F by −F, using (x,y,t) ↦ (x,−y,−t). This changes stability and preserves curves up to reflection. For any positive scales R,H set X = x/R, Y = y/H and τ = Ht/R. The scaled system is

    X′ = Y − P(X),       Y′ = −ε X,       P(X) = F(RX)/H,       ε = (R/H)². (5)

Here the prime on a trajectory denotes τ differentiation. A right half-orbit starts at (0,b), ends at (0,−a) with a,b > 0, and reaches X = u > 0. For a left half-orbit use central reflection, which replaces P(X) by −P(−X) and interchanges a and b for the two halves of a cycle. With the extrema taken over [0,u],

    max P ≤ b ≤ max P + √ε u,       −min P ≤ a ≤ −min P + √ε u.       (6)

On the outgoing branch Y ≥ P(X), and on the incoming branch Y ≤ P(X). To prove the upper bound on b, while Y > max P one has

    d[(Y − max P)²]/dX = −2ε X (Y − max P)/(Y − P(X)) ≥ −2ε X.

Integrate up to the first equality Y = max P, which occurs no later than the turn. The incoming bound follows by time reversal with Y and P negated. The same proof applies to any such completed half-orbit without needing a full cycle.

## 3. A single large scale

We give details of the limiting argument used at each large scale. Suppose ε tends to zero and the two half-plane profiles `P_+` = P and `P_−`(X) = −P(−X) converge in C¹ on every compact positive half-interval including zero to

    f_±(X) = X^q + η X^p ± E(X),       1 ≤ p < q odd,     η = ±1,     (7)

where E is a sum of even powers strictly between p and q, all its nonzero coefficients of the same sign. The zero polynomial is allowed. We count orbits whose largest horizontal amplitude stays bounded above and bounded away from zero in these coordinates.

Pass to a subsequence on which the two positive amplitudes converge to u,v and the intercept magnitudes to b,a. Bounds (6) give compactness and the exact limiting equations

    b = max_[0,u] f_+ = −min_[0,v] f_−,
    a = −min_[0,u] f_+ = max_[0,v] f_−.                             (8)

Both u and v are positive. Otherwise a = b = 0 and the other profile would vanish on a nontrivial interval. For η = +1 both profiles are positive near zero, and at least one is positive everywhere on X > 0. Thus both maxima would be positive, whereas one of the quantities −min f in (8) is zero. This rules out the scale.

For η = −1 each limiting profile f has exactly one positive critical point h, a strict minimum, and exactly one positive root z > h. In fact both f and f′ have one sign change in their nonzero coefficients, start negative and finish positive. Descartes' rule also gives simplicity. Write `D_±` = −`f_±`(`h_±`) > 0. Now the two quantities −min f in (8) are strictly positive, so u > `z_+` and v > `z_−`. It follows that

    a = D_+,     b = D_−,     f_+(u) = D_−,     f_−(v) = D_+.          (9)

These values are unique. Equation (9) localizes candidates but by itself does not prove uniqueness.

### Existence and uniqueness at a change of sign

Choose any compact nondegenerate positive interval I around `D_−` and another J around `D_+`, with the indicated values in their interiors. For all sufficiently late members of the sequence the right half-map sends I into the interior of J, and the reflected left half-map sends J into the interior of I. Here and below the maps take **magnitudes** of intercepts.

To see this for either profile f, let the incoming section value b vary in a fixed interval [l,U] with l > 0. Use P for the approximating profile on this side. Choose z < w < W with f(w) < l/4 and f(W) > U+1. The trajectory reaches w going out, with Y ≥ l/2. Indeed on [0,w] we have P ≤ l/3 eventually, so as long as Y ≥ l/2 the speed X′ is at least l/6 and the total drop in Y is at most 6ε w²/l. A first drop to l/2 is impossible. It must turn before W since Y ≤ U and while X ≥ w the rate of decrease of Y is at least ε w. It then returns to zero. In detail, after turning, X decreases strictly while positive. A positive limiting X would force Y to tend to minus infinity. If X tends to zero, crossing h on the way in gives Y ≤ P(h) < −D/2, where D = −f(h), forcing finite arrival. There is no finite escape in this bounded X strip since Y′ is bounded. Both endpoints are transverse. By (6) and w > z the output converges uniformly to D. This proves the two inclusions and gives a fixed point of the continuous full map I → int I.

We show that every such fixed point is attracting. On **each** of these half-orbits, uniformly in the starting interval, we have

    liminf ε ∫ P′(X(τ)) dτ > 0.                                    (10)

Here P′ denotes the derivative of the profile. On [w,W], P′ is eventually bounded below by a positive constant c. On the incoming branch at w, Y ≤ P(w) < l/3, so Y loses at least l/6 while X ≥ w. This gives a contribution at least c l/(6W) to the scaled integral. For any sufficiently small fixed ρ > 0, on [h+ρ,w] the integrand is eventually nonnegative. In [h−ρ,h+ρ] the scaled time ε Δτ is at most (U+D+1)/(h−ρ) by (6) and monotonicity of Y. The supremum of |P′| there can be made arbitrarily small by first choosing ρ and then taking sufficiently late members. On [0,h−ρ] the outgoing time is bounded by the preceding speed estimate. On return Y ≤ P(h) there, and min over [0,h−ρ] of P(X)−P(h) is bounded below by a positive constant for fixed ρ. Thus on this last interval the potentially negative contribution tends to zero. This proves (10).

The planar multiplier formula gives exp(−∮ P′ dτ) < 1, since the derivative on the reflected half is the original derivative evaluated at the reflected argument. The return map is smooth by transversality. Its displacement changes from positive to negative at every fixed point in I, so there is only one. Indeed the fixed set is compact in int I and each point is isolated, and two consecutive downward crossings are impossible. In particular each fixed point counts once regardless of the period. Any other sequence of cycles of comparable amplitude must eventually have b in I by (9), which rules out a second such cycle. This proof of the single-scale assertion permits small additional folds near X = 0 in the approximating profiles.

## 4. No omitted scales

We argue along arbitrary sequences satisfying the theorem's inequalities with δ tending to zero. Passing to subsequences is allowed throughout. Fix all discrete signs, including zero signs, and take limits of the bounded normalized coefficients. All statements about eventual counts will follow by contradiction along such sequences. The radii need not tend individually to zero or infinity.

Use the monomials

    B_(−1)(r) = L r,     B_i(r) = A_i r^(k_i),      r > 0.

With `k_(−1)` = 1, the ratio `B_i`/`B_(i−1)` is (r/`R_i`)^(`k_i`−`k_(i−1)`). Thus they dominate in order, changing at the stated radii. An intermediate term of degree l in a gap (p,q) with crossing radius `R_i` is bounded in absolute value by C times the geometric interpolation of its two neighbors,

    |a_l| r^l ≤ C B_(i−1)(r)^((q−l)/(q−p)) B_i(r)^((l−p)/(q−p)),   (11)

where C = max(1,K). This follows by equality of the neighbors at `R_i` and homogeneity. The same bound covers the initial gap (1,`k_0`) with the artificial coefficient L. Hence at `R_i` every term outside the two adjacent degrees and their open gap is negligible after division by `H_i`. This gives coefficientwise convergence and therefore C¹ convergence on compact sets.

For i ≥ 1 we have `H_i`/`R_i` → ∞, since `H_0`/`R_0` = L ≥ 1 and

    (H_i/R_i)/(H_(i−1)/R_(i−1)) = (R_i/R_(i−1))^(k_(i−1)−1).

After orienting by `σ_i` (negating F and reversing time when necessary), (7) holds with q = `k_i`, p = `k_(i−1)` and η = `σ_i` `σ_(i−1)`. The permitted negative errors of size δ in the even coefficients disappear. Section 3 gives precisely the outer contributions asserted.

For completeness take **any** sequence of periodic orbits and r = max|x| on each. Extract limits in [0,∞] of r/`R_i`. At most one limit is finite and positive. If one such limit occurs with i ≥ 1, Section 3 applies. If r is far above `R_0` and comparable to none of the radii, a single `B_i`, i ≥ 0, dominates at r by ratios tending to infinity. In that case `B_i`(r)/r → ∞. By (11), after scaling by r and `B_i`(r) and orienting by `σ_i`, both profiles converge to X^(`k_i`). The larger amplitude is exactly one. Equations (8), which only used (6), are impossible for these positive profiles. This also excludes escape beyond `R_s`. In particular the geometric means separating the scales cannot carry cycles.

It remains to count orbits with r/`R_0` bounded, including those with r/`R_0` → 0. Coordinates at `R_0` for the remainder of the proof are oriented by `σ_0`.

## 5. The innermost scale

Put k = `k_0`. If L → ∞, the profiles at `R_0` fit (7) with p = 1, q = k, η = `σ_0` sign(`a_1`) and E a multiple of X². There are no further cycles with r/`R_0` → 0. In a fixed small neighborhood in X the scaled profile has derivative of one strict sign since its linear coefficient is ±1 and the other coefficients are bounded. The divergence criterion excludes cycles in that vertical strip. Thus this regime gives exactly one inner orbit if the two signs differ and none otherwise, within `V_0`.

Otherwise pass to a subsequence with L bounded and convergent. Scale **both** coordinates by `R_0`, with time unchanged after orientation. The primitive now converges to

    P∞(X) = c X + b X² + λ X^k,       λ = lim L ≥ 1,
    c = lim σ_0 a_1,                  b = lim σ_0 a_2 R_0.

Every bounded-amplitude sequence of orbits in these coordinates stays in a common compact set by (6) with ε = 1.

### Nonzero limiting amplitude

If c ≥ 0 there is no nonconstant bounded complete trajectory of the limiting equation. Indeed

    W = X² exp(−2bY)/2 + ∫_0^Y t exp(−2bt) dt,
    dW/dt = −exp(−2bY) X² (c + λ X^(k−1)).

The positive definite W is nonincreasing, and on a compact complete trajectory the backward limit set must lie in X = 0 by constancy of W on that set. Its only invariant subset is the origin. Since W ≥ 0 and W(0,0) = 0 this forces the trajectory to be constant. A sequence of bounded cycles of amplitude bounded away from zero would yield a nonzero bounded complete trajectory by taking a limit from points of largest |X| and using continuous dependence on every finite time interval. This is impossible.

If c < 0 the origin is a hyperbolic source. The limiting equation has exactly one periodic orbit, hyperbolic attracting. For uniqueness and hyperbolicity we use Cao, Chen and Tang, Theorem 1.1 of [arXiv:2610.30417v2](https://arxiv.org/pdf/2610.30417v2), with g(X) = X on the whole line and their constant K = 0. Their hypotheses (2) hold for these smooth data, and on each open half-line

    (P∞′(X)/X)′ = −c/X² + λ k(k−2) X^(k−3) > 0.

This is the only specialized uniqueness theorem used here. For existence, let ψ(0) = 0, ψ′(X) = (1+X²)^(−k). The proper function (X²+Y²)/2 − Yψ(X) has derivative

    −X P∞(X) + Xψ(X) − ψ′(X)(Y−P∞(X)/2)² + ψ′(X) P∞(X)²/4.

This is strictly negative outside a compact set since ψ is bounded and the last term is bounded. A large regular sublevel traps forward orbits. Remove a small outward-pointing neighborhood of the source and apply Poincaré–Bendixson. Such a neighborhood, also outward-pointing for all sufficiently close systems, is obtained from a positive definite quadratic Lyapunov function for the time-reversed linearization. No nearby periodic orbit can enter it, since the quadratic function strictly increases throughout the punctured neighborhood.

Any sequence of bounded periodic orbits of the perturbed systems thus has limiting trajectories separated from the source. A forward limit set of any such limiting trajectory is the unique attracting cycle by Poincaré–Bendixson. A short transverse interval about that cycle has a return map taking the interval strictly inside itself with derivative bounded in absolute value by a constant below one, also for nearby systems. The limiting trajectory meets the interior of the interval in finite forward time, so the approximating orbits do too. A contraction has only its fixed point as a periodic point. This excludes additional bounded cycles and proves persistence of exactly one. Since the endpoint signs differ, `V_0` ≥ 1.

These arguments also exclude shrinking cycles when c > 0 or c < 0 by local strict divergence. Only c = 0 requires a count near the origin.

### Shrinking cycles and signs

Write the actual primitive in these coordinates as P(X) = Σ `p_l` X^l with `p_l` = `σ_0` `a_l` `R_0`^(l−1). Here `p_1` → 0, `p_k` = L ≥ 1, and all coefficients stay bounded. We give the local argument because the number of free lower coefficients may grow with d.

Use X = r cos θ, Y = −r sin θ and take the return from θ = 0 to 2π. For sufficiently small r and |`p_1`| the angular speed is positive. The scalar equation is

    dr/dθ = −cos θ P(r cos θ) / (1 + sin θ P(r cos θ)/r).           (12)

The quotient in the denominator extends analytically to r = 0. Solutions from a sufficiently small interval exist throughout one turn and depend analytically on initial radius and coefficients. This follows also from the uniform bound |dr/dθ| ≤ C r and the analytic ODE theorem. We may include in a common compact parameter box all primitives obtained by deleting individual odd terms, and by varying them continuously between zero and their given coefficients. With only even terms the return is the identity by reversibility under (X,Y,t) ↦ (−X,Y,−t). In fact a trajectory from one intersection with X = 0 to the next is completed by its reversed reflection. Positive angular speed gives the full turn.

Starting with the even terms, add odd terms in descending order. Write D(r) for final radius minus initial radius. Adding the term `p_l` X^l for odd l ≥ 3 changes the displacement by

    −p_l r^l U_l(r),             U_l(0) = ∫_0^(2π) cos^(l+1) θ dθ > 0.

Indeed before and after the addition the radial equation starts at order two. Its right side changes first at order l by −`p_l` r^l cos^(l+1) θ. The solution coefficients below l agree, and the order-l difference is the integral of this forcing because the linear term is absent. Analytic division by `p_l` is valid also at `p_l` = 0 by integrating the parameter derivative. Adding the linear term last changes the displacement by −`p_1` r `U_1`(r). Its factor at zero is positive for small |`p_1`| since the linearized one-turn multiplier is

    exp(∫_0^(2π) −p_1 cos² θ / (1 + p_1 sin θ cos θ) dθ)
      = 1 − π p_1 + O(p_1²).

The factors are analytic in r and the parameters. Absorb the terms above k into `U_k` by adding Σ_(l>k, l odd) (`p_l`/`p_k`) r^(l−k) `U_l` to it. This leaves its positive value at zero unchanged. We obtain the exact formula

    −D(r) = Σ_(l≤k, l odd) p_l r^l U_l(r).                         (13)

For clarity, suppose a sum has basis functions r^j `U_j`(r) with strictly increasing nonnegative integer exponents and analytic units positive at zero. Its number of sufficiently small positive zeros, with multiplicities, is at most the variation of its nonzero coefficients, on a common interval when the units vary analytically over a compact parameter set as here. To prove this, omit zero coefficients, divide by the first basis function, then differentiate. Each remaining basis function becomes r^(j−j_first−1) times a unit positive at zero. The same operation is possible at every later step on a uniform interval by compactness, positivity of the leading constants, and the finitely many possible sublists. Induct on list length. Rolle's theorem costs at most one zero. If the first two coefficients have the same sign, the divided function initially has that sign and its derivative also has that sign. Before any first zero the derivative must then vanish once extra, so the cost is zero. This proves the assertion including multiple zeros.

The signs in (13) are the original odd signs through k up to simultaneous reversal. Every shrinking orbit lies inside the polar neighborhood by (6), and gives one zero there by the section geometry. This proves the `V_0` bound when c = 0. For k = 3 the count is exact. If `p_1` ≥ 0 there is no positive zero nearby. For `p_1` < 0 tending to zero, −D is negative near zero and positive at a fixed sufficiently small radius by (13) and uniform positivity of the cubic unit. The unique intervening zero is simple by the multiplicity bound.

### Uniformity and sharpness

To make the quantifiers explicit, if no positive δ sufficed, take violating polynomials for δ tending to zero and make the subsequence choices above. Section 3 constructs all required outer cycles for every sufficiently late member. Any extra orbit above the first dividing boundary would have a further subsequence in one of the excluded gaps or in a uniqueness interval of Section 3. For the orbits below that boundary, unbounded r/`R_0` is excluded by Section 4. Thus their scaled amplitudes are uniformly bounded along the sequence, or selecting one with growing amplitude would contradict that exclusion. In the case c = 0 they even tend uniformly to zero by the complete-trajectory argument. The inner bounds and, for `k_0` = 3, existence assertions therefore apply simultaneously. This contradiction proves (3), including the assertions at the boundaries. The last two inequalities there follow by deleting entries from a sign list and by counting its length.

For sharpness choose separated radii `R_1`,…,`R_s`, for example `R_i` = T^i, and determine magnitudes backwards from `A_s` = 1 by `A_(i−1)` = `A_i` `R_i`^(`k_i`−`k_(i−1)`). Use the prescribed selected signs. Set `a_1` = 0 initially, so L = 1, `R_0` = `A_0`^(−1/(k−1)). Set all unselected coefficients initially to zero. For large T the separation is strict. Choose any allowed even coefficients with slack, or keep them zero. In the inner equation −D is positive at a sufficiently small positive sample radius, because its first nonzero odd term has degree k with positive coefficient after orientation. Now insert the desired nonzero odd terms below k in descending order. Each can be made small enough to keep every previous sample sign and obey the strict constraints (keep |`a_1`| < 1). At some still smaller positive radius the sign equals the newly inserted oriented sign by the leading term calculation in (13). This produces at least `V_0` distinct zeros between samples, all inside the inner region by taking the first sample small. The local bound with multiplicities implies simplicity, and Section 3 supplies the `V_out` other cycles. This works at every sufficiently large separation in this construction. In (1) all the inserted coefficients can additionally be kept within any fixed positive M by making the choices after B is fixed.

## 6. Deductions and limits

Take `k_0` = k and `k_1` = d. For (1),

    R_0 = (L/B)^(1/(k−1)),        R_1 = B^(1/(d−k)).

For bounded remaining coefficients the initial normalized nonlinear terms below k are O(`R_0`^(l−1)) and the intermediate terms at `R_1` are O(`R_1`^(l−d)), uniformly. Thus the theorem applies. For fixed coefficients with `a_1` ≠ 0 the nonzero-c cases of Section 5 give (2). If `a_1` = 0 and the first nonzero odd degree below k is h, combine its unit in (13) with all strictly intermediate odd terms below k by adding

    Σ_(h<l<k, l odd) (a_l/a_h) R_0^(l−h) r^(l−h) U_l(r).

This unit stays uniformly positive near zero, with uniformly bounded derivatives, since the coefficients are fixed and `R_0` → 0. There remain just the terms of degree h and k. The same two-term sign argument used for the cubic gives a single simple zero exactly for opposite signs. If there is no h, only the unit at k remains. This proves (2).

The theorem permits arbitrary preassigned values for all the other coefficients in the one-coefficient limit, and simultaneous unbounded variation under the stated scale conditions. It leaves open the original question for general coefficients. In particular (3) cannot hold on the entire space. De Maesschalck and Huzak, Theorem 1, give examples with at least d−2 hyperbolic cycles for d ≥ 6. For odd d a constant shift of y, time reversal with reflection if needed, and common scaling of x and y put such a polynomial into the monic convention used here. The separation and profile conditions are substantive.

## 7. An explicit finite test with no unknown threshold

Here is a quantitative version for a narrower region. It uses only the elementary half-orbit argument in Sections 2 and 3, including the planar multiplier formula. In particular it does not need the inner uniqueness theorem.

Let d = 2n+1 ≥ 3 and set t = 2^(−d−6), Q = t^(−12). In this section index **all** odd coefficients by j = 0,…,n, and define

    C_j = |a_(2j+1)| > 0,       S_j = √(C_(j−1)/C_j)    for j = 1,…,n.

Assume

    C_0 ≥ Q,             S_(j+1) ≥ Q S_j       (1 ≤ j < n),
    |a_(2j)| ≤ √(C_(j−1) C_j)/Q                (1 ≤ j ≤ n).        (14)

Then `N = V(a_1, a_3, …, a_d)`. All cycles are hyperbolic. There is exactly one in each window `S_j`/2 ≤ max|x| ≤ 2 `S_j` with opposite neighboring signs, and none elsewhere. The sign of the higher odd coefficient determines stability as in Section 1.

For instance d = 9, Q = 2^180 and the following **finite** polynomial has exactly four hyperbolic cycles for every |`u_i`| ≤ 1,

    Q^20 x + u_2 Q^18 x² − Q^18 x³ + u_4 Q^15 x⁴ + Q^14 x⁵
           + u_6 Q^10 x⁶ − Q^8 x⁷ + u_8 Q^3 x⁸ + x⁹.               (15)

Its radii are Q, Q², Q³, Q⁴. The signs of the even terms can be chosen independently. This test sacrifices size of the region for explicit constants.

### Outside the windows

At amplitude r outside all windows take the largest odd monomial magnitude H = `C_i` r^(2i+1). The odd magnitudes increase and then decrease by the order of the `S_j`. The ratios of either immediate neighbor to H are at most 1/4, and if both exist their product is at most Q^(−2). Each successive ratio away from the peak is at most 1/4. Thus all other odd magnitudes together are bounded by H times (1/4 + 1/Q)·4/3. Each even magnitude is at most H/Q by (14). With R = r in (5) and orientation chosen for the dominant term, both profiles are within 3/8 of X^(2i+1) on [0,1], since

    (1/4 + 1/Q)·4/3 + d/Q < 3/8,       r/H ≤ 1/C_0 ≤ 1/Q.

The side of amplitude one has positive maximum at least 5/8. On the other side the matching intercept is at most 3/8 + 1/Q by (6), a contradiction.

### Inside one window

Take R = `S_j` and H equal to the common magnitude of the two neighboring odd monomials there. Orient by the higher sign. Write p = 2j−1, and η for the product of the neighboring signs. Both profiles are within e = t^8 in value and first derivative of

    f(X) = X^p (X² + η),         0 ≤ X ≤ 2.

Indeed all other odd coefficients after scaling have magnitude at most Q^(−2) and the even ones at most 1/Q. The bound d² 2^d / Q ≤ e covers the sum in either norm. Also √ε = R/H ≤ 1/Q. We use d ≤ 1/t and t ≤ 1/512 below.

A cycle in this window has one side reaching at least 1/2, both amplitudes at most two. For η = +1 the maximum on that side is at least 2^(−p) − e, whereas the matching intercept from the other side is at most e + 2/Q. This excludes the cycle.

For η = −1 put h = √(p/(p+2)), D = −f(h). Then

    1/2 + t³ < h < 1,        48t ≤ (3/4) 2^(−p) ≤ D ≤ 1.

The side reaching 1/2 forces an output of at least 48t − e by (6). If the other side only reached X ≤ 1 its input would be at most e + 2/Q. Thus it reaches beyond one, and repeating the argument gives the same for the first side. Consequently both intercepts belong to [D−e, D+e+2/Q] inside I = [D/2,2D].

For each half starting in I put l = D/2. Use the speed argument of Section 3 with w = 1 and W = 2. Here w is the root of f itself, which suffices since w > h and the required strict speed bounds still hold. Indeed P ≤ e < l/3 on [0,1], 6ε/l < l/2, P(2) > 2D+1, and P(h) < −D/2. Each half-map is defined throughout I and maps it into its interior by (6). A full fixed point exists and any such orbit has amplitude between one and two in these coordinates.

It remains to check the strict multiplier estimate at these finite values. On [1,2] we have f′ ≥ 2 and P′ ≥ 1. Between the two visits to 1, Y drops by at least l/2 − e ≥ l/3. The contribution to ε ∫ P′ dτ is at least l/6 ≥ 4t. On [0,1] use |P′| ≤ 3/t. The possible losses are bounded as follows.

* On the outgoing branch the time is at most 6/l, giving loss at most 18ε/(t l) ≤ t^22.
* On return take ρ = t³. For h−ρ ≤ X ≤ h,

      −f′(X) = (p+2) X^(p−1) (h+X)(h−X) ≥ t (h−X).

  Thus for 0 ≤ X ≤ h−ρ, P(X) − P(h) ≥ t ρ²/2 − 2e ≥ t^7/4. There Y ≤ P(h), so the time is at most 4/t^7 and the loss at most 12 t^16.
* On the remaining incoming interval [h−ρ,1], the negative part of P′ is at most 2dρ+e ≤ 3t² by the same factorization and positivity of f′ beyond h. The scaled time is at most (3D+e+2/Q)/(h−ρ) ≤ 8. The loss is at most 24t².

Since t^22 + 12 t^16 + 24 t² < 4t, the integral is positive on each half. Section 3's fixed point argument now gives exactly one cycle. This proves the finite test (14) and the count for (15).


## 8. Checks on the scope of the statement

* Exact equality with the number of sign changes cannot be used without hypotheses. For F(x) = x⁷ − x⁵ + x³ + x there are two changes, but F′(x) = 1 + x²(7x⁴ − 5x² + 3) is strictly positive since the quadratic in x² has negative discriminant. Strictly negative divergence excludes every cycle.
* The common sign in a wide outer gap does real work. Taking f(X) = X⁷ − 10X⁶ + 10X⁴ − X³ gives signs −,+,−,+ for both f and f′ at 1/20, 1/2, 2, 20 respectively. This defeats the single-minimum step. It makes no assertion about the number of cycles of that oscillator.
* The explicit inequalities in (14) are sufficient only. Failure of a test is not a bound or a cycle count. The source comparison and references are in [README.md](README.md).
