# A half derivative forces uniform projection on closed hyperbolic surfaces

## 1. Statements and scope

Write m for area divided by total area on a closed connected surface M of curvature −1, L for Liouville probability on its unit tangent bundle SM, π for the footpoint map, and gᵗ for the unit speed geodesic flow. Identify unit tangent and cotangent bundles by the metric. Use the usual L² Sobolev spaces Hˢ. Subscripts in the displayed formulas use either lowered characters or an underscore. In particular H¹⁄² means H of order 1/2. On this surface an equivalent norm squared is

    ‖f‖₂² + ∫∫ |f(x) − f(y)|² / d(x,y)³ dm(x) dm(y).                 (1)

**Theorem A.** If μ is any gᵗ-invariant probability and π∗μ = ρ m with ρ in H¹⁄²(M), then ρ = 1 almost everywhere and μ = L. Here π∗ denotes pushforward. No regularity of the angular conditional measures is assumed.

**Corollary B (PC-14047).** For any sequence of L²(dV)-normalized Laplace eigenfunctions with eigenvalues tending to infinity on M, **each** weak subsequential limit of |uⱼ|² dV is either m or fails to have an H¹⁄² density. Whenever the limit is m the corresponding phase limits are all L. In particular the following conditions on the sequence are equivalent.

1. Every weak position limit has an H¹⁄² density, with no common bound required.
2. The integrals of every continuous f against |uⱼ|² dV converge to ∫ f dm.
3. For each fixed Borel region B with m(∂B) = 0 the masses converge to m(B).
4. All semiclassical limits are L.

The sequence may be complex and chosen arbitrarily in multiple eigenspaces. Neither arithmetic structure nor simultaneous eigenvectors for other operators enter. A fixed region can have a very irregular null boundary. There is no assertion about regions moving with j.

**Theorem C (scope of the threshold).** On each such surface, for each 0 ≤ s < 1/2 there is a geodesic-flow invariant probability with nonuniform Hˢ projection density. One can make the measure invariant under velocity reversal. These are classical examples. There is no claim that they are semiclassical measures of eigenfunctions.

The new implication is from finite half-order regularity of the whole projected measure to constancy. [Han, Theorem 1.1](https://arxiv.org/html/2611.18817v1) already gives the phase conclusion from uniform projection and treats the surface equivalence of position and phase equidistribution. We invoke it **after** proving constancy. Theorem C illustrates the threshold using established Gibbs and projection methods. Neither theorem supplies the regularity in condition 1 for all quantum limits. Singular limits and rough densities are still at issue, as are dimensions ≥ 3.

## 2. An exact variance identity

First suppose M is oriented. Write J for rotation by π/2 and Uₜh = h ∘ gᵗ. Identify functions on M with their lifts. For smooth real f set

    F_f(x,v) = dfₓ(Jv),       A_T f = ∫₀ᵀ Uₜ F_f dt,
    D_f(t) = ‖f‖₂² − ⟨f,Uₜ f⟩ = ½ ‖Uₜ f − f‖₂².

The inner products here are for L. With V the positive angular derivative and X the geodesic generator, the normal Jacobi field from unit variation of the initial angle has length sinh t. Its direction is J applied to the transported unit tangent. Thus for t > 0,

    V(Uₜ f) = sinh(t) Uₜ F_f,       V F_f = −X f.
    ⟨F_f,Uₜ F_f⟩ = ⟨X f,Uₜ f⟩ / sinh(t) = D_f′(t) / sinh(t).       (2)

The second line uses integration by parts first in V and then in X. The flows of both vector fields preserve L. By stationarity the second moment of A_T f is twice the integral of (T−t) times (2) from 0 to T. Integrating by parts, using D_f(t) = O(t²) at zero, gives

    ‖A_T f‖₂² / T = 2 ∫₀ᵀ D_f(t) W_T(t) dt,
    W_T(t) = 1/(T sinh t) + (1−t/T) cosh(t)/sinh²(t).             (3)

Both terms are nonnegative. For 0 < t < T, the first is bounded by cosh(t)/sinh²(t) since tanh t ≤ t. Put w(t) = cosh(t)/sinh²(t). Then

    Q(f) = 2 ∫₀^∞ D_f(t) w(t) dt ≤ C_M ‖f‖²_{H¹⁄²}.              (4)

Indeed for 0 < t < r below the injectivity radius, polar area about x is sinh(t) dt dθ. Integrating the squared difference against w(t) dt dθ therefore has kernel comparable to d(x,y)⁻³ there. Above r use D_f ≤ 2‖f‖₂² and integrability of w. This also proves that Q(f) = 0 implies f constant almost everywhere, by considering pairs at distance less than r in overlapping balls. There is no cancellation in (4).

For example, the comparison with (1) uses w(t)/sinh(t) = cosh(t)/sinh³(t), whose ratio to t⁻³ tends to one.

By (3)–(4) the operators A_T / √T extend from smooth functions to H¹⁄² with uniformly bounded norms into L²(L). At each fixed T the extension agrees in distributions with time integration of the distributional derivative F_f, since pullback by the flow and integration on a compact time interval act continuously on distributions. For smooth f, dominated convergence in (3), extending the weight by zero above T, gives the limiting variance Q(f). The same identity at fixed T extends by density using (4), so the limiting variance holds for every real H¹⁄² input.

### Gaussian limit at the endpoint

For smooth f, F_f is real, smooth and centered by angular integration. The smooth-observable CLT of [Björklund and Gorodnik, Theorem 1.1, (1.6) and §1.2.1](https://arxiv.org/pdf/1706.09167) applies. In detail, SM is Γ\G for G = PSL(2,ℝ), L is Haar probability and gᵗ acts by the diagonal subgroup represented by diag(exp(t/2),exp(−t/2)). The group is simple with finite center and the compact quotient has spectral gap on the orthogonal complement of constants. For the latter, almost invariant unit vectors there would converge along a subsequence after averaging by a fixed smooth group probability of compact support. This averaging is compact by its smooth kernel on the compact quotient, and changes such vectors by o(1). The limit would be an invariant unit vector orthogonal to constants, which is impossible. With one simple factor this gives the required strong gap.

The Cartan action in §1.2.1 therefore satisfies the mixing hypotheses. Time intervals form a Følner family for ℝ with its usual distance, comparable on this subgroup to the restricted group distance (the symmetric-space displacement is |t| and the one-parameter arc gives an upper bound). Use dt as Haar measure there. Inversion or translation of the intervals leaves the law unchanged by stationarity. The variance in (1.6) is Q(f) by (2)–(4). Equivalently, one can integrate (2) over positive and negative times, since D_f′ is bounded and the covariance is even.

Consequently, for **every real f in H¹⁄²**,

    A_T f / √T  converges in law under L to  N(0,Q(f)).             (5)

For the extension, approximate f by smooth real fₙ in H¹⁄². Against any bounded 1-Lipschitz test the change of the left side in expectation is bounded uniformly in T by C_M ‖fₙ−f‖_{H¹⁄²}. Also √Q is a continuous seminorm by (4). Pass first to large T for fₙ and then to large n. This argument never applies a smooth CLT directly to a distribution.

## 3. The angular identity

Keep the orientation for now. Let μ have the hypotheses of Theorem A. Replace it for the next two sections by ν, the average of μ and its velocity reversal. This preserves the projection and invariance, since reversal conjugates gᵗ to g⁻ᵗ. Regard measures as scalar distributions relative to L. The zeroth angular mode of ν is ρ and all odd modes vanish.

Let H have Fourier multiplier −i sign(k) on angular mode k, with sign(0) = 0. It acts continuously on smooth functions and on distributions. With Y = [X,V] and η± = (X ± iY)/2, η₊ raises angular mode by one and η₋ lowers it by one. See [Han, §2.1](https://arxiv.org/html/2611.18817v1) and the Pestov–Uhlmann identity in [Monard, §4](https://arxiv.org/pdf/1311.6167). We spell out the signs. Invariance says

    η₊ν_{k−1} + η₋ν_{k+1} = 0.

In XHν the two multipliers coincide for |k| ≥ 2, so these modes vanish. The zero mode vanishes by parity. Mode 1 is −iη₋ν₂ = iη₊ρ and mode −1 is iη₊ν_{−2} = −iη₋ρ. Their sum is −Yρ = F_ρ. Thus in distributions

    XHν = F_ρ,           (U_T − I) Hν = A_T ρ.                       (6)

The second identity follows by differentiating UₜHν. Its right side is an L² function by §2. One cannot simply regard Hν as an integrable transfer function. We next prove the needed estimate for the difference.

## 4. A uniform tail bound for a distributional difference

**Lemma.** Suppose ν is a positive probability on SM whose projection is absolutely continuous with respect to m. If (U_T − I)Hν is represented by an L² function b_T, then

    L{|b_T| > a} ≤ C/a   for every a > 0,                             (7)

with an absolute constant independent of T and ν. No uniformity in T is needed for the convergence of the smoothings below.

**Proof.** On Γ\G let R_h mean pullback by right translation by h, so R_h R_l = R_{hl}. These operators preserve L and act isometrically on finite measures in total variation. Write R_θ for the fiber rotation given by the compact subgroup K. The Hilbert transform is the principal value integral of R_θ with kernel

    q(θ) = −cot(θ/2)/(2π),        −π < θ < π.

Here the kernel is integrated against dθ. The sign corresponds to R_θ acting on functions by adding θ to the angular argument. For smooth h,

    L{|Hh| > a} ≤ C₀ ‖h‖₁ / a.                                       (8)

This is the circle weak (1,1) bound integrated over the base. To recall the estimate, on each circle take maximal dyadic arcs where the mean of |h| exceeds a. If the whole circle qualifies the bound is immediate. The selected arcs have total normalized length at most ‖h‖₁/a. Replacing h by its average on them gives a good part bounded by 2a with L¹ norm at most ‖h‖₁. Use the L² multiplier bound on it. Each remaining piece has mean zero on its arc I. Off the concentric triple arc, subtract the kernel at the center. The derivative bound C/dist(θ,0)² gives an L¹ bound there by C times the L¹ norm of the piece, since the integral of |I|/dist² off the triple arc is bounded. Summing these estimates and including the triple arcs proves (8).

Choose a nonnegative smooth bump p on the Lie algebra of G with compact support and integral 1 for a fixed Lebesgue measure. Define

    S_ε(p) = ∫ p(Z) R_{exp(εZ)} dZ.

For small ε this operator smooths distributions by group convolution, preserves positivity and mass, and converges strongly to the identity on L¹ and L². These facts follow from the local exponential chart, smooth transitive action with discrete stabilizers, and strong continuity of translations. For a fixed group element h, conjugating by R_h replaces p by the pushforward density under Ad_h since conjugation commutes with exp. All such fixed bumps are admissible.

We claim for every fixed bump of this kind that

    ‖[S_ε(p),H]ν‖₁ → 0.                                              (9)

To prove this write p_θ for the density obtained by conjugating the smoothing by R_θ. Then

    [S_ε(p), R_θ]ν = S_ε(p−p_θ) R_θ ν,
    ‖[S_ε(p), R_θ]ν‖₁ ≤ ‖p−p_θ‖₁ ≤ C_p |θ|.

Here the first inequality follows by averaging translated measures. The second follows by smooth dependence in L¹ on the compact rotation group. The part |θ| < δ of the commutator integral is thus bounded by C′_p δ in L¹, uniformly in ε. In particular the integral represents the distributional commutator, by taking a symmetric cutoff and passing to the limit.

On |θ| ≥ δ approximate p_θ in L¹ uniformly by a step function taking values p_{θⱼ} on finitely many intervals Iⱼ. The total L¹ error is at most the approximation error times the integral of |q| on this set. Each resulting term is

    S_ε(p−p_{θⱼ}) λⱼ,      λⱼ = ∫_{Iⱼ} q(θ) R_θ ν dθ.

Crucially λⱼ has an L¹ density. Indeed a set of L-measure zero has angular length zero over m-almost every x, hence over almost every x for the projection of ν. Averaging the rotations of each such fiber against the integrable kernel restricted to Iⱼ gives zero mass to this set, by Fubini. The two smoothings of λⱼ therefore converge to the same density in L¹. For fixed δ let ε tend to zero with the partition held fixed, then refine the step approximation and finally send δ to zero. This proves (9).

Apply S = S_ε(p) to the difference defining b_T. With S′ = U_{−T} S U_T another admissible smoothing for **fixed T**, (9) gives

    S b_T = U_T H(S′ν) − H(Sν) + o_{L¹}(1).

Each smoothed input is a smooth probability density. By (8), invariance of L and the union bound the first two terms together have tails bounded by 4C₀/a at level a. Since S b_T tends to b_T in L², the difference of these two terms converges in measure to b_T. Taking a smaller threshold and then increasing it to a proves (7). Only the weak type constant survives this limit. This completes the lemma.

## 5. Rigidity and the quantum conclusion

Apply (7) to (6). For every η > 0,

    L{|A_T ρ| / √T > η} ≤ C / (η √T) → 0.

Thus (5) has to be a point mass, so Q(ρ) = 0. By (4) and connectedness ρ is constant, and its integral is 1. Returning to the original μ, its projection is now uniform. The geodesic flow is ergodic for L on closed hyperbolic surfaces, as also recalled immediately after Theorem 1.1 in the next reference. [Han, Theorem 1.1](https://arxiv.org/html/2611.18817v1) yields μ = L even without reversal symmetry. For a nonorientable surface lift μ by uniformly averaging over the two preimages on the orientation double cover. This commutes with the geodesic flow. The lifted density is the pullback of ρ relative to normalized area and is in H¹⁄² by local isometry and compactness. The oriented result pushes down to give Theorem A.

For the quantum statement, write λⱼ for the positive-Laplacian eigenvalue and take the semiclassical parameter λⱼ^(−1/2), omitting any zero eigenvalues. Along any subsequence giving a weak position limit, extract a further subsequence giving a semiclassical measure. On a closed manifold this is an invariant probability on the unit shell, and its projection is the original position limit. This is the standard compactness and propagation argument in [Nonnenmacher, §3](https://arxiv.org/pdf/2606.12098). In brief, positivity and elliptic localization give a positive measure supported on the unit shell with mass one. Testing the eigenvalue equation by commutators gives geodesic invariance. Multiplication by a smooth base test, cut off in momentum near that shell, gives the asserted projection, and uniform approximation extends this to continuous tests. These steps use only the eigenvalue equation and normalization of each individual vector.

Theorem A therefore gives the dichotomy and 1 ⇒ 4. Conversely 4 ⇒ 2 by subsequence extraction and projection, and 2 ⇒ 1 since the uniform density is smooth. The implication 2 ⇒ 3 is the continuity-set part of the Portmanteau theorem. For 3 ⇒ 2, partition the range of a continuous real function into intervals of arbitrarily small mesh with endpoints outside the countable set of levels of positive m-mass, starting and ending strictly outside the range. The preimages have null boundary. Apply 3 to that fixed finite partition and then send the mesh to zero. Real and imaginary parts suffice. This proves Corollary B.

**A spectral test using only the original eigenfunctions.** Let (eₖ) be a real orthonormal eigenbasis in L²(m), e₀ = 1, with eigenvalues τₖ in nondecreasing order. For N ≥ 1 put

    cₖ(j) = ∫ eₖ |uⱼ|² dV,       E_N(j) = Σ_{k=1}^N (1+τₖ)^(1/2) |cₖ(j)|².

On a given surface, condition 2 is equivalent to

    sup_N limsup_{j→∞} E_N(j) < ∞.                                   (10)

Necessity is immediate, with each inner limit zero. Conversely, for any position limit all its partial sums have the same finite upper bound. The spectral characterization of H¹⁄² on a closed manifold gives an H¹⁄² function with those coefficients, including constant coefficient 1. It represents the measure, since the eigenfunction expansions of smooth tests converge uniformly by elliptic regularity and Sobolev embedding. Use condition 1. In particular along any subsequence converging to a nonuniform position limit the iterated limit, first j along that subsequence and then N, is infinite. The order of the two operations matters. No control of the full H¹⁄² norm of the individual intensities is postulated.

## 6. What happens below one half

This section concerns invariant measures only. We include the argument to distinguish a regularity threshold for the dynamical method from a proposed counterexample to QUE. The method for fractional regularity is related to [Ledrappier–Lindenstrauss](https://math.huji.ac.il/~elon/Publications/led.pdf) and [Järvenpää–Järvenpää–Leikas, abstract](https://www.researchgate.net/publication/226028483_Nonregularity_of_Projections_of_Measures_Invariant_Under_Geodesic_Flow). We give the estimate used here directly.

### 6.1. Transverse growth of a non-Liouville Gibbs state

Fix 0 ≤ s < 1/2 and choose 0 < δ < 1/2 − s. Choose one oriented periodic orbit and its reverse in SM, for instance from the axis of a nontrivial orientation-preserving deck transformation. They are disjoint, since a geodesic returning with opposite velocity would retrace itself, forcing zero velocity halfway by uniqueness. Take a smooth potential P between 0 and δ, equal to δ on the first orbit and 0 on the second.

By [Paulin–Pollicott–Schapira, §§3.6–3.8, Definition 3.15 and Proposition 3.16](https://arxiv.org/pdf/1211.6242), there is an invariant Gibbs probability γ whose two-sided dynamical balls of large equal times T and fixed small radius r have mass comparable, uniformly in their center z, to

    exp( ∫_{−T}^T P(gᵗz) dt − 2T c ).

These balls are projections of balls defined upstairs by keeping the two footpoints within r throughout the interval. The compact quotient makes the Gibbs measure finite. Here c is the weighted critical exponent and 1 ≤ c ≤ 1+δ. Indeed the unweighted orbit count up to distance R grows comparably to exp R by tiling the hyperbolic plane by bounded fundamental domains and comparing disk areas. The weights for displacement d lie between 1 and exp(δd), giving the two bounds by comparison of the Poincaré series. In particular the critical exponent is finite as required. The ratio of the masses at the chosen periodic vector and its reverse grows comparably to exp(2δT). Liouville probability gives equal masses by reversal, so γ ≠ L. Its projection cannot be uniform by Han's theorem, using the orientation cover if necessary.

In any relatively compact flow box with transverse coordinates z in a planar disk and time coordinate t, invariance gives dγ = dβ(z) dt locally. This follows by disintegrating in z and using translation invariance on subintervals of the time coordinate. We claim that on compactly contained smaller disks

    β(B(z,h)) ≤ C h^α,       α = 2(1−δ).                              (11)

For small h choose T = log(c₀/h) with c₀ > 0 sufficiently small. The differential of gᵗ in the Sasaki metric is bounded by C exp |t| by the curvature −1 Jacobi equation. In a common lift the footpoints of the orbits starting at (z,0) and (z′,0) with |z′−z| ≤ h thus stay within r/2 for |t| ≤ T. Shifting the second initial point by an additional flow time |u| < b moves each footpoint by at most b. Choose b positive, fixed, below r/2 and inside the box. The dynamical ball contains the whole cylinder B(z,h) × (−b,b). Its mass is at most C exp(−2T(1−δ)), which proves (11) after division by 2b. The fixed length of this time interval is essential.

### 6.2. Local Fourier estimate

Use small Klein disk charts with coordinates (x,y) centered at a chosen base point. In these coordinates hyperbolic geodesics are straight chords. In a sector with fixed sign of horizontal velocity and with absolute slope bounded above and bounded away from zero, label each chord by (a,b) with y = a+bx. These labels are smooth transverse coordinates. The hyperbolic length element on this chord is

    dt = √(1+b²−a²) |dx| / (1−x²−y²).

Indeed the numerator squared in the Klein metric is
(1−x²−y²)(1+b²)+(x+by)² = 1+b²−a². We can restrict the label measure in a flow box by a nonnegative smooth compactly supported label cutoff and include this square root in it. Call the resulting finite measure σ. It still satisfies (11).

Up to a smooth positive spatial factor, the projected contribution inside a smaller base disk is the restriction of the distribution

    R(φ) = ∫∫ φ(x,a+bx) dx dσ(a,b).

To see that these pieces suffice, cover the direction circle at the center by finitely many smaller sectors, rotating axes separately in each chart. Take a smooth partition in the direction of the Euclidean chord (constant along it), and shrink the base disk so all selected chords through it stay inside the corresponding boxes over the disk. The intercept cutoffs can equal one there. Thus the cutoffs sum to one on the fibers above that disk before the length factors are inserted. Conversion between coordinate area and m also uses a smooth positive factor.

For a bounded x interval, the Fourier transform in y at frequency η is σ̂(η,xη), using the exponential with negative sign. At |η| ≤ 1 this is bounded. For |η| > 1 the change of variables ξ = (η,xη) has absolute Jacobian |η| and |ξ| is comparable to |η|. Hence

    ∫_{|x|≤C} ∫_{|η|>1} |η|^(2s) |σ̂(η,xη)|² dη dx
        ≤ C′ ∫_{|ξ|>1} |ξ|^(2s−1) |σ̂(ξ)|² dξ < ∞.                    (12)

For clarity, on a disk of frequencies of radius R ≥ 1 the unweighted integral of |σ̂|² is at most C R^(2−α). Majorize the disk by a constant times a Gaussian. Fourier inversion of the Gaussian gives a bound by

    C R² ∫∫ exp(−c′R²|z−z′|²) dσ(z) dσ(z′).

The h = 1/R ball and successive doubled radii, using (11), give the estimate. The dyadic terms in (12) are therefore O(R^(1+2s−α)), summable because 1+2s < α. This proves local L² in x with Hˢ in y by Plancherel. Swapping x and y changes the labels to (−a/b,1/b) and the measure by the smooth weight 1/|b| before pushforward. This coordinate change is bi-Lipschitz on each compact sector under consideration, so (11) persists. We obtain the other partial Sobolev bound too. After multiplication by smooth compact spatial cutoffs both hold on the whole plane, since smooth multiplication preserves each partial norm. The sum of the two Fourier weights controls (1+|ξ|²)^s. A finite cover gives an Hˢ projection density on M.

Finally average γ with its reversal if desired. The base distribution is unchanged. This proves Theorem C. The geometric series in (12) gives no endpoint bound. Theorem A in fact excludes an H¹⁄² density for each of these examples.

## 7. Verification boundary

The argument uses the smooth Cartan CLT, classical semiclassical compactness and propagation, Han's uniform-projection theorem, and the Gibbs measure theorem as cited. The elementary calculations in [check.py](check.py) test signs, normalizations, the kernel, the Klein coordinates and the exponent range. None of those finite tests establishes an analytic limiting theorem or tests an actual high-energy sequence. This is a partial solution of [PC-14047](https://openrsi.foundation/openrsi-physics/commons/p/PC-014047/).
