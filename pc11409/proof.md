# Local counts of attracting exponential maps

## 1. Statement

Let E_c(z) = exp(z) + c and A_j(c) = E_c^j(c), starting at A_0(c) = c. Let B be the set where the family of holomorphic functions A_j is not normal. For a bounded subset X of the c-plane let

- C_n(X) count the **distinct hyperbolic components of exact period n** that meet X, with no restriction on the attracting multiplier,
- P_n(X, μ) count the **distinct parameters** in X with an attracting cycle of exact period n and multiplier μ, where 0 < |μ| < 1.

There is no quotient by translations. The component count includes even a component meeting X only at parameters with multipliers very close to the unit circle.

Write F(x) = exp(x) − 1, L(x) = log(1+x) for x ≥ 0. Subscripts on F and L denote iterates, with subscript zero denoting the identity. Put

    T(a) = lim_{j→∞} L_j(|A_j(a)|).                                        (1)

**Theorem.** This limit exists and is upper semicontinuous. The counts are finite. For any nonempty bounded open U, the following inequalities hold for either sequence Q_n.

    Q_n = L_{n−2}(C_n(U))    or    Q_n = L_{n−1}(P_n(U, μ)),    n ≥ 2

    sup_U T  ≤  liminf Q_n  ≤  limsup Q_n  ≤  max_{closure U} T.            (2)

The bound on the right holds also for counts on any nonempty compact K with max_K T. For P_n the upper bound is uniform over the punctured unit disk and the lower bound is uniform for δ ≤ |μ| < 1 for each fixed 0 < δ < 1. In particular, at **every** a, both limits

    lim_{r↓0} liminf_{n→∞} Q_n(D(a,r))
    lim_{r↓0} limsup_{n→∞} Q_n(D(a,r))

equal T(a), where Q_n(D) means the corresponding expression with U = D. The two extrema in (2) need not be assumed equal for arbitrary U.

**Parameter rays.** At an interior point of a parameter ray with potential t in the normalization of Förster–Schleicher, the two local limits are t. This identification is made only for t strictly above the minimum potential of the address.

**Exact limit on fixed disks.** For any real x, any r > 0 and any integer k, on U = D(x + 2πik,r) both Q_n converge to T(x+r). This value is positive precisely when x+r > −1. There is no need to shrink these disks.

**Simultaneous lower bound.** Fix 0 < δ < 1. If U meets B then sup_U T > 0. For each 0 < t < sup_U T and all sufficiently large n there are at least F_{n−2}(t) different period-n components, **each** containing in U at least F_{n−1}(t) parameters for **each** prescribed μ with δ ≤ |μ| < 1. The same components work simultaneously for these μ. Thus the extra exponential in P_n already occurs inside individual components. If U misses B and is a disk, both counts vanish eventually.

The conclusion strengthens hyperbolic approximation in every neighborhood meeting the bifurcation locus. It does not exclude nonhyperbolic stable components. We do not use the recent claims of global density.

## 2. Inputs and growth estimates

We use the following classical results, with links in the [references](README.md#references).

1. Every attracting cycle attracts the orbit of the sole finite singular value. Hence there is at most one. This is the exponential case of the attracting basin theorem, also stated in Devaney–Fagella–Jarque §1 for λ exp(z). Translation z ↦ z − c conjugates E_c to exp(c) exp(z), sends c to 0 and preserves multipliers. Here λ = exp(c) never vanishes. An attracting cycle persists locally and its exact period is locally constant.
2. Rempe–Schleicher, *Bifurcations*, §2.1 and the proof of Corollary 1.4 and Theorem 1.1, use precisely the family E_c and normality above. Every escaping parameter belongs to B. Every attracting parameter is in a hyperbolic component of the complement of B and the multiplier maps each such component as a universal cover onto the punctured unit disk (Eremenko–Lyubich, Theorem 12). Consequently the actual cycle sum

       S_W(c) = z_0 + ... + z_{n−1},      z_{j+1} = E_c(z_j) cyclically,    (3)

   maps W biholomorphically onto H = {s : Re s < 0}. Indeed, it is holomorphic by local continuation and independent of the initial label. The chain rule gives exp(S_W) = μ. Two lifts to H differ by a constant in 2πi times the integers, and the universal covering coordinate is a biholomorphism. Write Ψ_W for the inverse of this particular sum. We need no identification with a preferred combinatorial lift.
3. Section 5 uses the real Pfaffian bound of Gabrielov–Vorobjov, Theorem 3.4. All coordinates and degrees are specified there.

Here and below D(a,r) is an open disk. For |c| ≤ R, take b = R + 3. Then

    |E_c(z)| + b ≤ exp(|z|) + R + b ≤ F(|z| + b).                          (4)

Hence L_j(|A_j(c)| + b) decreases to a nonnegative upper semicontinuous limit on this disk. Its difference from the unshifted sequence tends to zero since L is increasing and subadditive, and L_j(b) ↓ 0. This proves (1) independently of b. If T(a) > 0 then |A_j(a)| ≥ F_j(T(a)) − b and Re A_j(a) → +∞ by the next iterate. In particular a belongs to B.

For 0 < x < y the ratio F_j(y)/F_j(x) eventually exceeds any fixed power of j. Indeed the gap grows at least by a factor exp(F_j(x)) at the next step, and the next ratio is at least the exponential of the gap. Both sequences tend to infinity. In particular for fixed p > 0, as j → ∞,

    exp(O(j²)) (1 + F_j(x))^{O(j^p)} < F_j(y).                             (5)

Take one logarithm and use the ratio estimate at j−1. We use O with constants independent of the growing index. One useful consequence for a_j = A_j(a), T(a) > 0, is

    sum_{j=0}^{l−1} (1 + |a_j|) = o(|a_l|).                                (6)

Choose T(a) < u < F(T(a)). All sufficiently late |a_j| are at most F_j(u) by (1). Compare l F_{l−1}(u) with F_{l−1}(F(T(a))) − b.

### Positive escape speed is present in every active disk

Take a bounded disk V meeting B with |c| ≤ R there. For X large set x_j = F_j(X). On unit disks around x_{j+1}, the principal logarithms w ↦ Log(w−c) map into the unit disks about x_j with Lipschitz constant at most 1/2. Indeed w−c differs from exp(x_j) by at most R+2. Pulling back x_N successively and taking N → ∞ gives holomorphic h_j(c) with |h_j−x_j| ≤ 1 and E_c(h_j) = h_{j+1}. Convergence at a fixed level follows by the geometric contraction. Choose X so h_0(c) ≠ c throughout V.

Every A_k with k ≥ 1 omits c. If all also avoided h_0(c), then (A_k−c)/(h_0−c) would omit 0 and 1. Montel's theorem would give normality on V, preserved under the inverse affine changes depending holomorphically on c. Hence A_k(a) = h_0(a) for some a in V. Since |A_{k+j}(a)| differs from x_j by at most 1, subadditivity gives T(a) = L_k(X) > 0. This proof needs no density assertion about a particular class of parameter ray addresses.

### Isolating an escaping parameter

Suppose a_j = A_j(a) escapes. Fix m so large that for j ≥ m, |a_{j+1}−a| > 200. For |c−a| ≤ 1 the inverse

    I_{j,c}(w) = a_j + Log(1 + (w−a_{j+1}−(c−a))/(a_{j+1}−a))             (7)

on |w−a_{j+1}| ≤ 12 maps into |z−a_j| < 1 and has derivative modulus below 1/2. Log here is principal. Pulling back a_N gives holomorphic limits h_j(c) near a with h_j(a) = a_j and E_c(h_j) = h_{j+1}. These limits are unique among orbits staying within 1 of a_j for all j ≥ m. Indeed the inverse at each step has to be (7), since the other choices differ by nonzero multiples of 2πi. Contraction from arbitrary later levels then gives uniqueness.

The zero at a of

    H_a(c) = A_m(c) − h_m(c)                                               (8)

is isolated. An identity would force locally uniform escape of A_j on a disk around a, impossible since a belongs to B. Choose a closed disk D centered at a, of positive radius less than 1, with no other zeros, shrinking it as needed. In particular if c ∈ D and |A_j(c)−a_j| ≤ 1 for every j ≥ m, then c = a. No derivative or simplicity of the zero in (8) is presumed.

## 3. Producing many components and many lifts in each

Fix a ∈ U with T(a) > 0, take m and D as in §2 with D inside U, and increase m if needed so Re a_j > 20 for j ≥ m, choosing D after m. Let

    l = n−2,       M = |a_l|,       q = 2πk ∈ [M,2M],   k an integer.
    Ω = {s ∈ H : |s| < exp(M), Im s < M/4}.

For every such q and large n we will find a component W of exact period n with Ψ_W(Ω) inside D. Estimates in this section are uniform over q, s ∈ Ω and c ∈ D.

### A logarithm near the last turn

Use a trial first point z_0 = c+h and a trial penultimate point z_l = w. Write

    d = s − iq,       w = iq + Log d + η,        |h|, |η| ≤ 1.              (9)

Here Im d < −3M/4, so the principal logarithm is single valued. We have 3M/4 ≤ |d| ≤ exp(M)+2M, M/2 ≤ Im w ≤ 3M and |w| ≤ 4M for large n. Starting at w, pull back l−m steps to get u_j for m ≤ j < l. For u_{l−1} take the branch of log(w−c) with imaginary part nearest Im a_{l−1} at reference argument π/2. In other words add 2πi times a fixed integer to the principal logarithm so that π/2 plus that multiple of 2π differs from Im a_{l−1} by at most π. The argument of w−c stays in (0,π). Its modulus is between M/3 and 5M, whereas |a_l−a|/M tends to 1. Thus |u_{l−1}−a_{l−1}| < 12. The remaining inverse steps use (7). In particular u_m tends uniformly to h_m(c), by the contraction over l−1−m steps.

Define

    P = sum_{j=0}^{m−1} E_c^j(c+h),       Q = sum_{j=m}^{l−1} u_j,
    S = P + Q + w,                         z_{l+1} = s − S.

P is bounded independently of n and |Q| = o(M) by (6). Also Re(P+Q) is bounded below independently of n since the u_j have positive real parts.

### Closing the orbit

The two equations E_c(w) = s−S and E_c(s−S) = c+h are satisfied at a fixed point of the following map in (h,η).

    h_new = exp(s−S)
    η_new = Log(1 − (Log d + η + P + Q + c)/d).                             (10)

Indeed exp(w) = d exp(η) since exp(iq) = 1. The right sides are uniformly o(1) on the closed unit bidisk. For the first use Re s < 0 and Re w ≥ log|d|−1. For the second use |P| + |Q| + |c| + 1 = o(M) and the uniform decay of (log|d| + π)/|d| for |d| ≥ 3M/4. In particular the last logarithm is near zero. Cauchy's derivative estimate gives a contraction on the closed half bidisk in the maximum norm for large n. Its fixed point is unique there and depends holomorphically on (c,s) by iteration. The estimates are valid on a neighborhood of D in the c variable.

It remains to solve the single matching equation

    E_c^m(c+h(c,s)) − u_m(c,w(c,s)) = 0.                                   (11)

The left side converges to H_a(c) uniformly on D. Rouché's theorem gives a zero inside D and none on its boundary for every s in Ω, for all large n. This gives a cyclic orbit of n steps with sum s and multiplier exp(s). The last point has real part tending uniformly to −∞ by (10) and the bound on Re w. All other real parts are bounded below. Thus that point occurs exactly once, so the period is exactly n.

### One component for the entire region

Fix q and choose a solution at s = −1. Let W be its component. The set of s in Ω for which Ψ_W(s) is a solution of (11) in D is nonempty and relatively closed by continuity and the absence of boundary zeros. It is relatively open as well. At a solution, continue the labelled cycle at nearby Ψ_W(s) using the implicit function theorem, since exp(s) ≠ 1. The same logarithm branches survive locally. More explicitly, the continued h and η remain in the half bidisk, each inverse step retains its integer by continuity, and the equation for exp(η) selects the same small logarithm in (10). The sum is s by (3). Uniqueness of the fixed point in (10) therefore forces (11). As Ω is connected, Ψ_W(Ω) is contained in D.

At s = −1, Im w = q − π/2 + o(1) uniformly. All earlier entries have modulus o(M) by (6) and the last entry has imaginary part −q + o(M). Thus w is the only entry with imaginary part above M/2 and distinguishes the integer k. Equal W would give equal parameters by (3) and equal cycles by uniqueness of the attractor. The W just produced are therefore distinct.

There are at least M/10 choices of q for large n. For δ ≤ |μ| < 1 the values s = log|μ| + i(arg μ + 2πp) with imaginary parts between −exp(M)/2 and −1 include at least exp(M)/20 lifts in Ω for all large n. They give distinct parameters in each W. For any 0 < t < T(a), the bound M ≥ F_l(T(a))−b and the growth comparison in §2 give

    M/10 ≥ F_{n−2}(t),          exp(M)/20 ≥ F_{n−1}(t).

Choosing a with T(a) > t proves the simultaneous lower bound.

## 4. Bounding a periodic orbit by singular escape

Fix a nonempty compact K and let τ = max_K T. For a parameter in K with an attracting n-cycle, rotate the labels so that Re z_{n−1} is minimal. Then Re z_{n−1} < 0 and |z_0−c| < 1. For every u > τ and all sufficiently large n, uniformly for these cycles,

    max_{0≤j≤n−2}|z_j| ≤ F_{n−2}(u),       max_{0≤j≤n−1}|z_j| ≤ F_{n−1}(u). (12)

Otherwise pass to a sequence with n tending to infinity, c tending to a ∈ K, and one of these bounds failing. If the minimum real parts are bounded below by −B_0 along a subsequence, all real parts there are at most n B_0 because their sum is negative. Hence all moduli are at most exp(n B_0) + max_K |c|, too small for failure. Thus the minimum tends to −∞ and z_0−c tends to zero. Each fixed z_j tends to A_j(a). For b as in (4), choose a fixed m with L_m(|A_m(a)| + b) < u. The strict inequality persists for z_m. Applying (4) repeatedly gives |z_j| + b ≤ F_j(u) for m ≤ j < n. The bounded prefix causes no difficulty. This proves (12).

There is no compactness assumption on the locations of the cycles as n varies. For fixed n there is a finite bound on the whole cycle by (4) from |z_0| ≤ max_K |c| + 1.

## 5. A bound in imaginary strips

For numbers B_j ≥ 1, count components admitting a labelling of an attracting cycle of exact period n with |Im z_j| ≤ B_j at some parameter. Alternatively count parameters admitting such a cycle with a specified multiplier 0 < |μ| < 1. In **either** count an upper bound is

    exp(O(n²)) product_{0≤j<n} (1+B_j).                                    (13)

The absolute constant is independent of the B_j and of μ. The count here can range over the entire c-plane.

To see this, cover each imaginary interval by O(1+B_j) open intervals of radius π with centers πk_j for integers k_j. For one product of intervals use global real variables x_j, v_j and both coordinates of c, with

    z_j = x_j + i(πk_j + 2 arctan v_j),
    exp(z_j) = (−1)^{k_j} exp(x_j) (1−v_j² + 2iv_j)/(1+v_j²).              (14)

For fixed integers these formulas use a common real Pfaffian chain of length 3n. For each j take in order exp(x_j), r_j = 1/(1+v_j²), arctan v_j. The derivatives in their own variables are exp(x_j), −2v_j r_j² and r_j. These are triangular polynomial differential equations of degree at most 3 on all of real space.

Impose the real and imaginary parts of E_c(z_j) = z_{j+1} cyclically, the strict inequality sum x_j < 0 and |z_j−z_0|² > 0 for 1 ≤ j < n. For the second count add the real and imaginary equations

    product_{0≤j<n} (z_j−c) = μ,                                           (15)

which follow from cyclicity and the chain rule. These are conjunctions of equations and strict inequalities in 2n+2 variables with O(n) functions, chain degree at most 3 and polynomial degree at most max(4,n) in variables and chain entries. There are no poles or deleted domains. The bound in Gabrielov–Vorobjov, Theorem 3.4, for N variables, chain length r, degrees α, β and s functions is

    s^N 2^{r(r−1)/2} [O(Nβ + min(N,r)α)]^{N+r}.

It gives at most exp(O(n²)) connected components per chart, by the zeroth Betti number. Equivalently one may first impose strict box bounds on every variable, since any finite sample of represented components is retained in a sufficiently large box and the same bound applies.

The parameter projection of each connected piece lies in just one hyperbolic component. With (15) imposed it is a single point, since the possible sums in (3) form a discrete set there. Multiple labellings and chart overlaps only increase this upper bound. Multiplication by the number of charts proves (13). In particular all bounded-set counts are finite by §4, and (12), (13) and (5) directly give the upper bound for P_n in (2), by taking τ < u < y and comparing with F_{n−1}(y).

## 6. Removing the last strip factor for components

Fix τ < u < v and put

    A = F_{n−2}(u),       B₁ = F_{n−2}(v).

For large n, (12) bounds the first n−1 entries by A, and n A = o(B₁). If |z_{n−1}| ≤ B₁ the bound (13) already suffices. We show why a final entry of modulus much larger than A contributes many lifts in the *same* component. We retain the rotation of §4 for the starting cycle only.

### Continuation lemma

Take c ∈ K, W of period n, R = |z_{n−1}| > B₁ and s_0 = S_W(c). For all sufficiently large n, for every s ∈ H with |s−s_0| ≤ R/16, at Ψ_W(s) the cycle has a labelling satisfying

    |z'_j| ≤ 2A  (0 ≤ j ≤ n−2),        |z'_{n−1}| ≤ 2R.                    (16)

This is a uniform assertion, including starting points arbitrarily close to the neutral boundary.

**Proof.** Assume a failing sequence with n → ∞. Pass to a subsequence with c → a ∈ K. Choose 0 < w < L(v). With b fixed for K as in (4), applying (4) backwards gives for each 0 ≤ j ≤ n−1,

    |z_j| + b ≥ F_j(w),

since R > F_{n−2}(v) > F_{n−1}(w). Thus Re z_j = log|z_{j+1}−c| tends to +∞ uniformly as j grows with j ≤ n−2. For fixed j the z_j stay bounded by the initial bound of §4. The sum of real parts through n−2 therefore tends to +∞. As Re s_0 < 0, Re z_{n−1} tends to −∞. It follows that z_0−c → 0 and z_j → a_j = A_j(a) for each fixed j. In particular |a_j| + b ≥ F_j(w), so a escapes.

Choose m large enough for (7)–(8) at a and so that for all the starting cycles |z_{j+1}−c| > 200 when m ≤ j ≤ n−2. Let D be the isolating disk in §2, with radius less than 1/4. Starting at s_0 follow the segment to s using Ψ_W, continuing the labelled attracting cycle. This is possible along the whole segment by (3) and local continuation of the exact-period cycle. Write s' for the point moving along the segment and c' and z'_j for the corresponding parameter and orbit entries. Initially c lies inside D for large n. Stop at the first contact with any of the following boundaries, or at the endpoint if there is no contact.

    c' ∈ ∂D,       |z'_j−z_j| = 1 for some m ≤ j ≤ n−2,
    |z'_{n−1}−z_{n−1}| = R/4.                                               (17)

To bound the moving prefix without presuming the sign of Re z'_{n−1}, add the temporary stopping condition Re z'_{n−1} = 0. Up to this additional stop |z'_0−c'| ≤ 1, so the fixed prefix is bounded by forward iteration. The sum constraint Re s' < 0 then gives Re z'_{n−1} → −∞ uniformly up to the stop, since subtracting 1 per tail entry still leaves the tail sum tending to +∞. The additional stop is impossible.

By the sum constraint the final difference is now at most R/16 + n + O(1) < R/8. Taking the logarithm in the preceding step gives

    z'_{n−2}−z_{n−2} = Log(1 + (z'_{n−1}−z_{n−1}−(c'−c))/(z_{n−1}−c)).

The fraction has modulus less than 1/5 for large n. Continuity from the start fixes the branch, and the difference has modulus less than 1/2. Each earlier difference down to m has modulus below 1/2 as well, using |z_{j+1}−c| > 200 and |c'−c| < 1. Thus none of the cycle boundaries in (17) can be reached.

If there were a sequence of contacts with ∂D, pass to c' → a' on ∂D. Since z'_0−c' → 0, at each fixed j ≥ m we get |A_j(a')−a_j| ≤ 1. The isolation assertion after (8) forces a' = a, a contradiction. We can therefore go to the endpoint, with prefix bounded, tail differences at most 1 and last difference below R/4. Since A → ∞, this proves (16) and rules out the failing sequence. ∎

### Counting by the size of the last entry

Group the remaining witnesses by D_0 ≤ R < 2D_0, with D_0 = 2^k B₁ for k ≥ 0. There are O(1+A) possible groups since R ≤ exp(A) + max_K |c|. Within one group, |s_0| ≤ R + (n−1)A ≤ 3D_0. Choose a real level

    x = −j D_0/100,   j ∈ {1,...,301},   |x−Re s_0| ≤ D_0/100.

There are at least D_0/1000 integers p with |2πp−Im s_0| ≤ D_0/100 for large n. Every s = x + 2πip so obtained lies in H at distance less than R/16 from s_0. Thus each represented W supplies at least D_0/1000 distinct parameters with the **same** multiplier exp(x), satisfying (16). They may leave K. This is why (13) was proved for unrestricted parameter locations.

For each of the 301 possible multipliers, (13) with bounds 2A on the first n−1 entries and 4D_0 on the last bounds the total number of these parameters by

    exp(O(n²)) (1+2A)^{n−1} (1+4D_0).

Different W cannot supply the same parameter. After division by D_0/1000 and summation over levels and groups, this contribution is at most exp(O(n²)) (1+2A)^n. The small final entries contribute at most exp(O(n²)) (1+A)^{n−1} (1+B₁). Multiple witnesses for a component do not reduce an upper bound. For every y > v both contributions together are less than F_{n−2}(y) eventually by (5). Letting y decrease to τ with τ < u < v < y proves the upper bound for C_n.

## 7. Consequences and limits

Monotonicity under restriction from the closure gives the right side of (2). Section 3 gives the left side if sup_U T > 0, and otherwise nonnegativity suffices. Upper semicontinuity and inclusion of the center give the two local limits. A disk disjoint from B belongs to one stable component, so it has at most one attracting period. For a disk meeting B use the moving targets in §2, then §3. This proves the theorem.

### Reading the potential from the counts

Use Förster–Schleicher, Theorems 3.7 and 2.6(2c), only here. For an exponentially bounded address σ and potential t > t_σ, their parameter a = G_σ(t) satisfies g_σ^a(t) = 0. In particular this dynamic ray point is defined even with the domain restriction for escaping parameters. Their map on the translated coordinate is z ↦ exp(z+a), and their real model is F. The j-th image of 0 in that coordinate is A_j(a)−a. Taking real parts in their orbit asymptotic (2) with index j+1 gives Re A_j(a) = F_j(t) + o(1), since the address term is imaginary and L_{j+1}(t) tends to 0. Thus

    log(1+|A_{j+1}(a)|) = Re A_j(a) + o(1) = F_j(t) + o(1).              (18)

The first equality follows by comparing |A_{j+1}(a)| to exp(Re A_j(a)) with error at most |a|. Applying the 1-Lipschitz map L_j gives T(a) = t by (1). This argument uses no extension to the endpoint t = t_σ.

### Proof for the fixed disks

Let b = x+r. If c belongs to the closed disk, then Re c ≤ b. Induction gives Re A_j(c) ≤ A_j(b) because Re exp(z) ≤ exp(Re z). Thus

    |A_{j+1}(c)| ≤ exp(A_j(b)) + |c| ≤ |A_{j+1}(b)| + |b| + |c|.          (19)

Subadditivity in (1) gives T(c) ≤ T(b). Translation by 2πik adds this constant to every A_j and preserves T by the same argument in both directions.

For real y ≤ −1, [y,0] maps into itself, so T(y) = 0. For real y > −1 we have A_{j+1}(y) ≥ A_j(y) + 1 + y. On every compact subinterval of (−1,∞) this ensures at least uniform linear growth. For sufficiently late j there,

    0 ≤ L(A_{j+1}(y)) − A_j(y)
      = log(1 + (1+y) exp(−A_j(y))) ≤ (1+y) exp(−A_j(y)).                  (20)

The right side is uniformly summable. As L_j is 1-Lipschitz on the nonnegative axis, L_j(A_j(y)) then converges locally uniformly to T(y). It increases from some strictly positive term onwards. Hence T is positive and continuous on this real interval. If b > −1, approach b + 2πik from inside the disk along its horizontal diameter to get sup_U T ≥ T(b). If b ≤ −1 then (19) suffices. This proves the fixed-disk assertion by (2).

For example, at a = −1 the singular orbit increases toward the parabolic fixed point 0 and T(a) = 0. At a = 0 it starts 0, 1, e, ... and T(a) > 0 by comparison from the second entry with F_j(1). A zero value in the local limit does not imply a uniform bound on counts in a fixed active disk. Shrinking the disk comes **after** taking the large-period bounds. The theorem counts no neutral cycles and says nothing about area fractions or the existence of stable components without attractors.
