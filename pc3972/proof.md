# PC-3972 | What a jump would require, and which jumps the invariants allow

Consider exactly the smooth odd Kiselev–Šverák (KS) datum in the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003972/), with the two small parameters fixed. Write D for the disk centered at (0,1) of radius one, H for its open right half, A = |H| = π/2, and f₀ for the restriction of the initial vorticity to H. Coordinates are (x,y) = (x₁,x₂) throughout, except where a centered coordinate is explicitly introduced. In particular y = 0 is the height of the lower stagnation point.

We require the strip width δ to be sufficiently small by absolute constants, and ε sufficiently small as in KS §4. These are smallness conditions in the stated hierarchy. There is no limit in these parameters, no condition on the slope at the axis, and no requirement of strict positivity in the strip. The estimates apply to a single datum for all rates below. References in brackets are linked in the [bibliography](README.md#sources).

## Results

1. **Two large circulating regions.** At every finite time and for every weak-star cluster point, in each half all but an area at most Cδm is covered by a nested family of simple closed regular streamlines circling the same small core. Here m = ∫_H (1 − f₀) ≤ 2δ. The two families circulate in opposite senses. This concerns instantaneous streamlines. Under full-time convergence the limit is stationary, so these become its particle paths. We do not count possible extra cells inside the cores.
2. **A dynamical test for a jump.** Suppose the requested full-time convergence holds. An approximate one-sided trace a > 0 at even one interior point of the diameter forces the following for every compact interval J in (0,2) and every B > 0. For all sufficiently large real t,

       |{y in J : there is no x in (0, exp(−Bt)] with ω(x,y,t) = 1}| ≤ exp(−Bt).     (1)

   The other level, zero, lies on the axis. Even without convergence, (1) holds for B = 1 for sufficiently small δ. For arbitrary B the conclusion also holds under the divergent corner integral condition in §3, without a trace hypothesis. Failure of (1) at arbitrarily late times for one J,B precludes relaxation to such a jump. No converse is asserted.
3. **Sharp ambiguity of stationary candidates.** For every a in [0,1] there is an odd stationary disk field with precisely the initial energy and precisely the initial vorticity distribution in each half. Its restriction to H extends continuously to the closed half with value a everywhere on its boundary. Thus the diameter jump can be any value 2a in [0,2], including zero, even with *equality* of all half-domain Casimirs. These are comparison fields, not asserted orbit limits.
4. **If mixing is maximal subject to the half-domain constraints**, the exact allowed jump interval is [0,2c★], with a data-dependent 0 < c★ < A⁻¹∫_H f₀ given in §6. This additional selection criterion still allows both outcomes. The same c★ bounds the right essential infimum of every actual cluster point, without a mixing hypothesis. Section 6 also gives the stationary trace choices for each possible cluster law separately.

Full-time convergence and selection of a trace by the given evolution remain open here.

## 1. Limits, conservation and an energy gap

For f on H use ψ = Gf with −Δψ = f and zero Dirichlet data on H. Odd reflection gives exactly the zero-boundary Poisson solution on D with odd right-hand side, by testing against the odd part of each test function. This avoids any smooth-boundary assumption on the corners of H. We use u = (−ψ_y,ψ_x), the KS direction with positive vorticity on the right (our ψ has the opposite sign to their Δ-inverse). Put

    E(f) = (1/2) ∫_H f Gf = (1/2) ∫_H |∇Gf|²,
    E₀ = E(f₀),    τ = G1,    d = E(1) − E₀,    μ = 1 − m/A.

The full kinetic energy is twice this half energy. By odd symmetry and uniqueness the diameter stays invariant. The area-preserving flow keeps the law of f on H and 0 ≤ f ≤ 1. Energy conservation follows also by pairing the transport equation with ψ, since u·∇ψ = 0 and G is self-adjoint. Angular impulse about the center vanishes by oddness. Smooth oddness and the exterior unit plateau give 0 < m < A.

The away-from-(0,0) tests give exactly the ordinary weak-star topology on this bounded orbit. Cut off a general L¹ test in a ball of radius r about the point. The pairing error is bounded uniformly by the L¹ mass there, which tends to zero. Equivalently a limit on the dense test subspace extends by the same bound. The bounded ball is weak-star sequentially compact since L¹ is separable. Oddness, the bounds, the mean and every inequality

    ∫_H Φ(f) ≤ ∫_H Φ(f₀)       (Φ continuous convex on [0,1])

pass to each cluster point, the last by weak lower semicontinuity. Disk Sobolev estimates for two derivatives in Lᵖ (2 < p < ∞) and compact embedding give C¹ convergence of potentials along any weak-star convergent sequence, by uniqueness. Thus the energy also passes to the limit. In the full-time case the derivative of ∫_D ω φ for each smooth compactly supported φ tends to ∫_D ω∞ u∞·∇φ. A convergent scalar function cannot have a nonzero limiting derivative, so the field is stationary. Along a subsequence this derivative argument fails.

For any f with these bounds and energy, let g = 1 − f. Positivity gives 0 ≤ Gg ≤ τ, hence

    (1/2)∫_H τg ≤ d = ∫_H τg − E(g) ≤ ∫_H τg.

With g = 1 − f₀ the last term is at most δm/2 by comparison with x(1 − x)/2, which has the same Laplacian as τ and nonnegative boundary values. Also E(1)/A ≥ 1/128 by comparing with the torsion (R² − radius²)/4 on an inscribed disk of radius R = 1/2 and integrating there. Therefore d > 0 and, for δ < 1/64,

    E(μ) = μ² E(1) < E₀,                                        (2)

since (1 − μ²)E(1) ≥ m E(1)/A. The opposite strict gap to the maximum at fixed law is proved in §5.

## 2. Localization and closed streamlines

We first check the geometry of τ. Write z = y − 1 in this paragraph. Symmetry and the maximum principle applied to the harmonic derivative τ_z in z > 0 give τ_z < 0 there. The derivative vanishes on the straight sides and is negative on the open upper circular arc by Hopf's lemma. Likewise τ_z > 0 below. Along z = 0 one has τ_xx < 0. Indeed τ = −x²/2 + h on H, where h is harmonic on the entire disk with boundary values cos(θ)|cos(θ)|/2. This follows by odd reflection of the particular solution −x|x|/2. The only Fourier modes of h are rⁿ cos(nθ), n = 2k+1, with coefficients

    (2/π)∫₀^{π/2} cos²(θ) cos(nθ) dθ = −4(−1)ᵏ / [π n(n²−4)].

On the positive horizontal radius the second derivative of the harmonic part is alternating from n = 3 onward, with decreasing magnitudes 4(n−1)xⁿ⁻²/[π(n²−4)]. Thus 0 ≤ h_xx ≤ 8/(5π) < 1. There is a unique critical point P, the positive interior maximum. Its Hessian is negative definite by symmetry and Hopf applied to τ_z on z = 0 (or by the strictly positive alternating sum there at P). On the smooth boundary pieces ∇τ never vanishes.

For use at either corner recall the KS kernel estimate [KS, Lemma 3.1], also [Z, Lemma 2.1]. At the bottom put

    K(X,Y) = (4/π) XY/(X²+Y²)²,    Ω_f(x,y) = ∫_{H ∩ {X≥x,Y≥y}} K f.

Near the corner, −u₁/x = Ω_f + O(1) for 0 < y ≤ x and u₂/y = Ω_f + O(1) for 0 < x ≤ y. The constants are absolute for these fixed sectors and norm ≤ 1. The estimate is spatial for bounded odd vorticity. One can also pass from smooth odd approximations bounded by one using C¹ convergence of potentials and the truncated integrals at each interior point. Reflection in y = 1 gives the same nonvanishing conclusion at the top since it reflects the potential.

Choose a small fixed R. The integral of K on the angular sector π/6 to π/3 between radii 3R and 1/2 grows like log(1/R). This sector lies in the integration region for both coordinates ≤ R. Removing g costs at most C m/R² there. Choose R first and δ next, so Ω_f dominates the sector errors. This excludes critical points in the corner boxes. Off the boxes and any fixed neighborhood of P, C¹ closeness to τ excludes them as well. Indeed the disk gradient kernel is bounded by C/|p−q| by the disk image formula, and splitting at distance √m gives ‖∇Gg‖∞ ≤ C√m. The same controls the potential by its boundary value.

In a small fixed ball about P improve the gradient error to C√d. Split g into the part supported in a larger concentric interior ball and the rest. The first has mass O(d) since τ is bounded below there. Use the same gradient estimate. The potential of the rest is nonnegative harmonic on the larger ball and has L¹ norm at most ∫_H Gg = ∫_H τg ≤ 2d. Interior harmonic estimates bound its gradient on the smaller ball by Cd.

Consequently every interior critical point lies in a closed ball of radius C₁√d around P, using nondegeneracy. For ρ = |p−P| small, Taylor's inequalities give

    cρ² − C√d ρ ≤ ψ(P) − ψ(p) ≤ Cρ² + C√d ρ.

Thus for a fixed sufficiently large L and next a larger C₂, the positive level h = ψ(P) − Ld has

    closed ball(P,C₁√d) ⊂ {ψ > h} ⊂ {ψ ≥ h} ⊂ ball(P,C₂√d).

For the last inclusion outside the Taylor neighborhood use uniform closeness and the strict maximum of τ. All choices hold for sufficiently small δ. For each 0 < s ≤ h every component of {ψ > s} has an interior maximum, so must meet the same connected inner ball contained in that set. There is just one component. Its compact regular boundary is a finite union of C¹ circles. A hole is impossible by the minimum principle for −Δψ ≥ 0 and regularity of the level (a hole would have values below s next to its boundary). Each level is therefore one simple closed curve. The tangential speed is nonzero, with opposite circulation on reflection. Since ψ is C¹ and the smooth disk gives a log-Lipschitz velocity even for bounded vorticity (see §3), a stationary particle on one of these loops follows it periodically. The omitted set in each half has area O(d) = O(δm), proving result 1.

## 3. A test that uses the whole time tail

Let f be the right half of the full-time limit. Write I = ∫_H K f, possibly infinite. We first prove that a positive approximate trace forces I = ∞. Our trace convention at a point p on the open diameter is that the average of |f − a| in H ∩ ball(p,r) tends to zero. In particular this covers a continuous one-sided extension and the one-sided approximate limit of a bounded function.

### Propagation around the half-disk

By §2 the low levels of ψ = Gf are connected regular curves. Stationarity implies

    f = F(ψ)  almost everywhere on {0 < ψ < h},    0 ≤ F ≤ 1.     (3)

Here is a local justification for bounded f. Where ψ_x ≠ 0 take coordinates (s,y) = (ψ,y). In the weak transport identity the Jacobian cancels u₂ = ψ_x up to a fixed sign. Testing on a coordinate rectangle gives zero distributional y-derivative at fixed s. The tests pulled back are C¹ and are allowed by approximation. The other chart works with x in place of y. On overlaps the resulting measurable functions of s agree almost everywhere on the projected overlap. A countable cover by rectangles, discarding the null sets for all overlaps, and connectedness of each level give (3).

Near p the coordinate change up to the diameter is bi-Lipschitz by Hopf's lemma, with s = 0 on the edge. The image of a small half-ball contains a rectangle 0 < s < cr, |y − p₂| < cr. Thus a trace at p implies

    (1/r)∫₀ʳ |F(s) − a| ds → 0.

The reverse comparison with containing rectangles propagates the same approximate trace to every point on both smooth boundary pieces of H (use tangential coordinates on the arc).

If I were finite, the KS estimate and the uniform lower bound of §2 would give c y ≤ ψ_x(x,y) ≤ C y for 0 < x ≤ y sufficiently small. Here C may depend on I. This triangle lies in H and in the low-level region. As ψ(0,y) = 0, changing x to s = ψ(x,y) gives

    I ≥ c ∫₀^r y⁻⁵ ∫₀^{c y²} s F(s) ds dy.

Indeed K ≥ c x/y³ there and x ≥ s/(Cy). By Tonelli, finiteness implies ∫₀^b F(s) ds/s < ∞ for some b > 0, since the inner y integral after exchanging order is comparable to s⁻² near zero. This implies a zero mean trace as r decreases to zero. Hence any positive trace implies I = ∞. This reasoning also precludes a positive average of F along arbitrarily small scales when I is finite.

### From fixed tests to fast separation of backward trajectories

Assume I = ∞. Given B > 0 set M = 4B + 4. By monotone convergence choose 0 < r < min J / 4 so small that the integral of K f on {X ≥ r,Y ≥ r} exceeds M plus both KS errors plus one. Decrease r further if needed for the sector estimates. The weight restricted to this *fixed* quadrant is an allowed L¹ test away from the point. Full convergence and nonnegativity imply that for all sufficiently late times in the square 0 < x,y ≤ r inside H,

    u₂ ≥ M y  if x ≤ y,       u₁ ≤ −M x  if y ≤ x.              (4)

In particular the diagonal is strictly crossed toward x > y in backward time. No shrinking test is passed through a weak limit.

The moving wedge in [KS, §4, (4.1)–(4.14)] provides a positive continuous inner side ℓ(T) starting at ε¹⁰, with ℓ(T) ≤ exp(−c exp(λT)) for constants c,λ > 0 at large T. On its vertical side x = ℓ(T), y ≤ ℓ(T) in the disk, the vorticity equals one by continuity. More explicitly the inner side moves with the **maximum** horizontal velocity on its slice and the outer side with the minimum, so no particle enters between them across the vertical sides. The diagonal is outgoing. The KS logarithmic ratio bound keeps the sides apart and gives the indicated decay. This uses the original right-hand sign, unit bound, thin strip, wedge between ε¹⁰ and ε and the KS smallness hierarchy, all present here. It needs no new initial plateau.

For each large final time t choose T with ℓ(T) = w = exp(−Bt). Continuity and the upper bound allow a first crossing with T = O(log t), and T tends to infinity by positivity on compact time intervals. Thus (4) applies throughout [T,t].

All backward trajectories from [0,w] × J are strictly inside the small square at time t − L₀, allowing the axis itself on its left edge, for a constant L₀ independent of t. To see this, first follow the axis. There u₂ is positive on the open diameter, uniformly bounded below on [r/4,max J] at late times by C¹ convergence of the potentials and Hopf's lemma for the limit. Backward motion is downward, so a fixed L₀ places the axis heights below r/3. For a uniform comparison of trajectories use the disk log-Lipschitz estimate, which follows by splitting the disk kernel difference at twice the separation ρ. The near part is O(ρ) using the first derivative bound, and the far part is O(ρ log(2/ρ)) using the second derivative bound C/distance² from the same image formula. Integrating this modulus over L₀ gives separation at most C w^{exp(−C L₀)} from the trajectory starting on the axis at the same height. Hence at t − L₀ the required rectangle has entered x,y < r/2. Positivity of the coordinates in H follows from invariance. This fixed interval is used only for entry, never to transfer the claimed exponent.

### Area estimate on the final horizontal slices

Let S consist of the final points of [0,w] × J whose backward trajectories over [T,t − L₀] have x,y strictly below r throughout and have x(T) < w. It is relatively open by continuous dependence on a compact time interval and contains the axis segment. On the axis (4) for u₂ extends by continuity. For t large the final rectangle is inside the disk because J is compact in (0,2). For any such trajectory y(T) ≤ w. Indeed, while x ≤ y, backward y decreases at least exponentially at rate M. If it stays there then

    y(T) ≤ r exp(−M(t − L₀ − T)) < w.

If it enters or starts in x ≥ y, it stays there in backward time within the box and ends with y(T) ≤ x(T). The same argument applies with non-strict box and endpoint inequalities to the relative closure of S. Area preservation now gives |S| ≤ w².

At any relative boundary point of S in the rectangle, x(T) = w. To check this, a trajectory in the closure cannot touch y = r, starting below r/2 in backward time, since at y = r one has x ≤ y and strictly decreasing backward y. At x = r the backward x derivative is strictly positive, so contact while remaining in the closed box is possible only at T, excluded by x(T) ≤ w < r. The only remaining failure of strict membership is x(T) = w. As y(T) ≤ w, the moving wedge side then gives vorticity one at the final point.

If a horizontal slice lacks level one on (0,w], the entire slice belongs to S by connectedness from the axis. The bad heights form a measurable set by continuity on the compact rectangle and zero axis values. Fubini gives length at most |S|/w ≤ w. This proves (1). In particular on each such J of positive length the local Lᵖ norm of ∂ₓω, in any fixed neighborhood of the axis segment, grows faster than every exponential for p > 1 under the hypothesis. Indeed its p-th power is at least (|J| − w)w^{1−p} for finite p by Hölder on each good slice.

The area argument builds on [Z, §3]. Theorem 1.1 there chooses data for the desired exponential rate and works on a short segment. Section 4 there obtains faster rates under additional information about the moving barriers. Here the divergent integral of a full limit supplies (4) for arbitrary M for the *same* datum. Backward entry followed by measuring area on the final rectangle permits arbitrary fixed interior intervals. A single subsequence with a jump gives no such time window. Conversely (1) concerns sets that can have vanishing area, so does not imply a jump.

### What holds without convergence

There is also an unconditional version and a constraint on the cluster set. In the small bottom box the inequalities in (4) hold at every time with M = 8, choosing δ sufficiently small as in §2. The axis-speed bound for any compact height interval holds uniformly in time by compactness. Otherwise take a sequence of fields and heights with speeds tending to zero. Pass to a weak-star limit of the fields and a limit height. The limit field has positive mass and is nonnegative on H, contradicting Hopf and C¹ convergence. This argument uses no stationarity. Thus (1) follows at least for B = 1, by the very same proof.

More generally let C₀ be a common absolute sector error bound. Put k_r(t) = Ω_{ω(t)}(r,r), using the right restriction. If (1) fails at times t_n → ∞ for some B,J then for every sufficiently small **fixed** r,

    limsup_n (1/t_n) ∫₀^{t_n} k_r(t) dt ≤ B + C₀.                (4a)

Indeed the proof needs only the strict signs, already uniform, and the estimate y(T) < w for a trajectory remaining in x ≤ y. It suffices that

    ∫_T^{t − L₀} [k_r(s) − C₀] ds ≥ Bt,

by integration along this trajectory and r < 1. Here L₀ can depend on r,J and T on B,t. Failure forces the opposite inequality. The integrand is bounded for fixed r and the discarded lengths are O(log t) and O(1), proving (4a).

In particular take the empirical probabilities of the actual fields over [0,t_n] on the compact metrizable weak-star unit ball. Such probabilities have weakly converging subsequences. Each limit is supported on the cluster set since every closed distance neighborhood of that compact set contains the orbit tail and therefore has limiting probability one. Each truncated functional is continuous, so (4a) and monotone convergence along r decreasing to zero give expected I at most B + C₀. Almost every field for that probability has finite I. This describes time statistics of possible limits, with no stationarity assumption on individual cluster points. The same unbounded sequence of failures must be used for every fixed cutoff in (4a).

## 4. A variational prescription in order of stream function

The following proof allows a nonmonotone prescription. It also treats atoms, including positive area at vorticity zero. All laws and ranks in §§4–6 use normalized measure dx dy / A on H. Write v↑ on (0,1) for the increasing quantile of v (the generalized inverse of its distribution function). Let q be *any* measurable function on (0,1) with values in [0,1] and positive integral. Define

    L_q(v) = A ∫₀¹ q(s) v↑(s) ds,
    V(q) = max over v in H¹₀(H) of [ L_q(v) − (1/2)∫_H |∇v|² ].

Then V(q) is the energy of some stationary vorticity with law q, ordered according to q along increasing stream-function ranks. If q is continuous on [0,1], this vorticity extends continuously to the closed half with boundary value q(0).

**Attainment.** Quantiles preserve norms with the normalization above. They contract differences in L¹, by integrating the symmetric differences of superlevel sets over thresholds (on the rank interval these sets are nested at each threshold). They also preserve order, so bounded perturbations change the quantile by at most the same uniform bound. Thus L_q is 1-Lipschitz for physical L¹ distance. Poincaré gives coercivity of the negative objective and a uniform gradient bound on maximizing sequences with objective ≥ 0. Compactness in L² and weak lower semicontinuity of the squared gradient give a maximizer ψ. Its value is positive by testing a small positive multiple of a function positive in H. Comparing maximizing potentials and using Cauchy–Schwarz gives

    |V(q) − V(q̃)| ≤ C ‖q − q̃‖₂.                                  (5)

**Source and ties.** At the maximizer, comparison with ψ ± t b for smooth compactly supported b and use of the L¹ bound give |∫ ∇ψ·∇b| ≤ ∫ |b|. For b ≥ 0, monotonicity of L_q under pointwise increase gives ∫ ∇ψ·∇b ≥ 0 by the positive perturbation. Thus −Δψ = f with 0 ≤ f ≤ 1, and f is nonzero since V(q) > 0. By odd extension and the maximum principle ψ is C¹ on the closed half and positive inside.

For a smooth compactly supported function j on (0,∞), the map s ↦ s + t j(s) is strictly increasing for small |t| and fixes zero. It commutes with quantiles and the corresponding variation of ψ is admissible. Differentiation of the objective yields

    ∫_H f j(ψ) = A ∫₀¹ q(s) j(ψ↑(s)) ds.                         (6)

This is equality of finite measures on (0,∞). Both have no mass at zero. On each positive-area level of ψ, f vanishes almost everywhere. Indeed a Sobolev function has zero gradient almost everywhere on a level (by absolute continuity on almost every coordinate line), first applied to ψ and then to its weak first derivatives, which have local Sobolev regularity. Thus its Hessian vanishes almost everywhere there. By (6) and q ≥ 0, q vanishes almost everywhere on the entire rank interval of each such tie.

Define C_ψ(s) = |{ψ ≤ s}|/A in this section, and let F(s) = q(C_ψ(s)) at untied levels, setting F = 0 at tied levels. Use a Borel representative and assign endpoint values arbitrarily if necessary. Then q = F(ψ↑) almost everywhere. Indeed, outside the countably many tie intervals and their endpoints, C_ψ(ψ↑(s)) = s almost everywhere.

**Recovering the pointwise relation.** Equation (6) alone only gives conditional averages. To see the full Euler equation, let v_t = ψ + t b for any smooth compactly supported b and write Δ_t = (v_t↑ − ψ↑)/t. Then |Δ_t| ≤ ‖b‖∞. For continuous k on a compact interval containing the ranges, Taylor expansion of a primitive with uniformly continuous derivative and equality of laws give

    A ∫₀¹ k(ψ↑) Δ_t → ∫_H k(ψ) b.

Approximate F by continuous functions in L¹ of the law of ψ. The uniform bound on Δ_t proves the same identity for k = F. Its left side is precisely the difference quotient for L_q. Optimality for both signs gives f = F(ψ) almost everywhere. The law of f is therefore the law of q, and testing with ψ gives V(q) = E(f). For continuous q choose F(s) = q(C_ψ(s)) throughout [0,max ψ]. It is continuous since the only jumps of C_ψ span intervals on which q vanishes identically, including their endpoints by continuity. In particular C_ψ(0) = 0 and F(0) = q(0).

Finally extend F oddly across zero, assigning zero there for the signed relation. For the odd disk extensions W,Ψ we have W = F_odd(Ψ) almost everywhere. A Lipschitz primitive of F_odd composed with Ψ has rotated gradient W u by the Sobolev chain rule (the exceptional values of the primitive's derivative have zero gradient weight by coarea). Thus W u is the rotation of a gradient and has zero distributional divergence. This verifies the stationary transport equation across the diameter, including a jump. The disk velocity is tangent at the rim by zero Dirichlet data.

## 5. Holding energy and law fixed while prescribing the trace

Write Q = f₀↑. Its support as a law is all of [0,1]. Indeed f₀ approaches zero at the axis and equals one on an open set, and each intervening open value interval has open nonempty preimage by connectedness. Hence Q extends continuously from rank zero to one with Q(0) = 0, Q(1) = 1. Atoms give flat intervals, which cause no problem.

For a nondecreasing q, V(q) is the **maximum energy at law q**. For any b with that law, ∫_H b v ≤ L_q(v) by the rearrangement inequality (layer cake for bounded nonnegative functions, then translation and truncation). Taking v = Gb gives E(b) ≤ V(q), and §4 attains equality. In fact

    V(Q(1 − ·)) ≤ E(μ) < E₀ < V(Q).                              (7)

For the first inequality an oppositely ordered pair has nonpositive covariance, by integrating the product of differences over two ranks. Thus the reversed objective is at most the constant-μ objective, maximized at μτ. The second inequality is (2). For the third, f₀ has an inversion relative to Gf₀. An interior region near the diameter has f₀ < 1/2 and Gf₀ bounded below by a positive number. A region near the rim outside the strip has f₀ = 1 and smaller Gf₀. Swapping equal small areas improves the pairing with Gf₀ strictly, so L_Q(Gf₀) > ∫_H f₀ Gf₀. Here and below nonatomic area permits equal-measure matching, or one may simply translate equal small disks in this swap.

Fix a and choose b in [0,1] with Q(b) = a. For 0 < η,θ < 1 construct a continuous map R of [0,1] onto itself, with its input regarded as elapsed time. Travel from b down to 0, up to 1, then down to 0. The time spent per unit distance at height z on the three passes is

    first      η 1_{z<b},
    second     θ (1 − η 1_{z<b}),
    third      (1 − θ)(1 − η 1_{z<b}).

The first pass only visits [0,b] and is absent for b = 0. These are piecewise linear traversals, and the densities add to one, so R preserves Lebesgue measure exactly. Set q = Q ∘ R. It is continuous with q(0) = a and has exactly the law of f₀. For fixed η it depends continuously on θ in L² by the piecewise linear formula. As (η,θ) tends to (0,1), the middle pass tends to the identity almost everywhere in input time. As (η,θ) tends to (0,0), the final pass tends to rank reversal almost everywhere. Bounded convergence applies to q in each case, also at b = 0 and b = 1.

For small ρ > 0 take η = ρ and vary θ from ρ to 1 − ρ. By (5) and (7), the objective values at these endpoints straddle E₀. Some intermediate θ gives V(q) = E₀. Section 4 proves result 3, including continuous one-sided representatives. No continuity or uniqueness of the maximizing *fields* along this path is required.

Burton [B, Theorem 4.1] already obtains prescribed intermediate energies at a given nonnegative rearrangement law on smooth domains, with a two-branch profile positive near the lower end in the simply connected setting. His theorem assumes C² boundary components, unlike H. Our additional condition is the freely prescribed trace at the same energy and law, including a continuous odd field when a = 0. Rank-dependent elliptic equations also occur in [CFR, (1.1)]. We do not invoke their uniqueness theorem for our nonmonotone ranks or our corner domain.

## 6. Exact range under maximal mixing within each half

Use increasing quantiles p,q of laws on [0,1]. Say p ≼ q if they have equal means and

    P_p(s) ≥ P_q(s) for 0 ≤ s ≤ 1,     P_q(s) = ∫₀ˢ q(v) dv.

This says p is at least as mixed as q. It is equivalent to smaller integrals of all continuous convex functions. For example the integral of (t − q)₊ is the maximum of st − P_q(s) over s. Conversely P_q(s) is the maximum of st minus that integral over 0 ≤ t ≤ 1, using a supporting slope. Piecewise linear approximation gives the convex-function formulation. By §1 every cluster law p satisfies p ≼ Q.

Write M(q) = V(q) for increasing q. If p ≼ q with different laws, then **M(p) < M(q)**. Take a maximizing f at p, ψ = Gf. Integration against the nondecreasing ψ↑ gives ∫ p ψ↑ ≤ ∫ q ψ↑ by integration by parts. Align a field b of law q with ψ in increasing order, subdividing each positive-area tie by uniform rank (for example by the continuous cumulative distribution of x within that tie). Then ∫_H bψ ≥ ∫_H fψ. Consequently

    E(b) = E(f) + ∫_H (b − f)ψ + E(b − f) > E(f),

since G is positive definite and different laws imply different fields. This argument also shows that any maximizer of a given law equals its aligned rearrangement almost everywhere. Its right-hand boundary trace in the essential sense is the essential infimum of its law. Indeed ψ is positive inside and continuous up to the zero boundary, and the maximum possible rank for ψ ≤ s tends to zero as s decreases to zero. The statement concerns the interior essential limit, regardless of assigned boundary values.

Call f maximally mixed **within the halves** at E₀ if its law p satisfies p ≼ Q, E(f) = E₀, and no different law r ≼ p can still attain E₀. Here fields on H extend oddly, and competing fields need not be steady. This is the mixing order in [DD] applied separately to the conserved half laws. We make no assertion about allowing exchange between the halves.

Such maximal mixing is equivalent to M(p) = E₀. Sufficiency follows from strict order. For necessity, if M(p) > E₀, blend a maximizer with the uniform μ until its energy first reaches E₀, possible by (2). The law of this nontrivial blend is strictly more mixed by Jensen and strict variance decrease. This proves the equivalence. In particular these half-constrained minimal states are stationary by alignment. For clarity, an aligned maximizer vanishes on any positive-area ψ level by the Sobolev argument of §4, hence its quantile is zero almost everywhere on the tied rank interval. It is a function of ψ almost everywhere, and the same rotated-gradient argument applies.

For 0 ≤ c ≤ μ define Q_c by the convex primitive

    P_{Q_c}(s) = max{cs, P_Q(s)}.

This replaces an initial interval of Q by its average c, with the conventions Q₀ = Q and Q_μ = μ. For 0 < c < μ the mean of Q on [0,s] tends to zero at s = 0 and reaches μ at 1. Once positive it is strictly increasing here, since Q starts at zero and is continuous, nondecreasing and nonconstant up to any rank with positive average. Thus the initial flattened interval has positive length, and the essential infimum is c. Among laws p ≼ Q with essential infimum at least c, Q_c is the least mixed, by the two lower bounds on P_p. The primitives vary uniformly continuously with c, so the slopes converge at every differentiability point of the limiting primitive, by the bounding secant slopes. Bounded convergence gives L² continuity. Distinct c give distinct ordered laws.

By (5), (7) and strict order there is a unique c★ in (0,μ) such that

    M(Q_{c★}) = E₀.                                               (8)

No cluster law can have essential infimum larger than c★, since its maximum energy would be too small. This bounds a trace only for fields whose trace equals the essential infimum, in particular the maximally mixed ones. The upper endpoint is attained by §4 with q = Q_{c★}.

For 0 ≤ c < c★ keep Q_c on (0,s) and replace its tail (s,1) by the tail average. These increasing laws are more mixed than Q_c and vary continuously in L² from μ to Q_c as s goes from 0 to 1. For every s > 0 their essential infimum is c, including when c = 0. Some interior s has maximum energy E₀ by (2), (5) and (8). Section 4 then gives a maximally mixed stationary field with trace c, proving result 4.

### Even if the law of a cluster point is specified

Let p be any increasing quantile with p ≼ Q. If M(p) < E₀ it cannot be a cluster law. For M(p) = E₀, the only possible right trace is its essential infimum, as proved above. In this equality case any actual cluster point of that law is stationary even if obtained only along a subsequence.

If M(p) > E₀, the possible right approximate trace values among stationary comparisons with law p and energy E₀ are exactly the closed support of that law. Necessity follows directly from the definition of approximate trace. For sufficiency take any such value a. It is a one-sided limit of the monotone quantile p at some rank b, allowing endpoints. Indeed one can approach a by values at continuity points of p and extract a monotone sequence of ranks. For a left limit use the path in §5 starting at b. For a right limit reflect the output ranks of the path starting at 1 − b by z ↦ 1 − z. The first traversal now leaves b to the right. At the extreme ranks use the available direction.

Apply §5 with p in place of Q. The two endpoint energies still straddle E₀ by (2) and the assumed strict gap, in reverse order for reflected paths. L² continuity along the path and at the two limiting orientations follows by approximating p by continuous functions in L², since composition with any of the measure-preserving maps preserves the approximation error. The prescribed q now has right limit a at zero. In §4, ranks of small positive ψ approach zero uniformly in the essential sense, so the stationary comparison has this same one-sided trace. No continuity in the interior is required for this extension.

The four statements address different logical questions. In particular a cluster point with the original law would entail strong L² convergence along that sequence by equality of norms. Neither the existence of the fields of §5 nor maximal mixing in §6 proves such convergence, or any convergence, of the KS evolution.
