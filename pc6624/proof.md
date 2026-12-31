# When a stable leaf would have to contract too slowly

A partial answer to [Physics Commons PC-6624](https://openrsi.foundation/openrsi-physics/commons/p/PC-006624/)

## 1. Result

Let f be a nonempty finite composition of maps (x,y) ↦ (Pⱼ(x) − bⱼ y,x) as in the question. Put d = ∏ deg Pⱼ and δ = |∏ bⱼ| = |det Df|. Write K⁺, K⁻ for the two bounded-orbit sets, J = ∂K⁺ ∩ ∂K⁻ and J* for the closure of the saddle periodic points. All derivatives, lines and determinants below are complex. Use the escape functions

    G⁺(z) = lim d^(−n) log⁺ ‖fⁿ(z)‖,
    G⁻(z) = lim d^(−n) log⁺ ‖f^(−n)(z)‖.

Quasi-contraction means that the injective entire uniformizations of the stable manifolds of saddle periodic points p, centered at p and scaled so G⁻ composed with the chart has maximum 1 on the closed unit disk, form a normal family with compact-open subsequential convergence in ℂ². Quasi-expansion is the analogous condition for unstable manifolds and G⁺. Quasi-hyperbolicity means both conditions.

**Theorem.** Fix any compact family F of coefficient tuples of the indicated form, with a fixed ordered list of polynomial degrees, nonzero leading coefficients and nonzero bⱼ. There exists a number β = β(F) satisfying

    1/d² < β < 1

such that each of the following is sufficient for J = J* for a member f of F.

1. The map is quasi-contracting and δ ≤ β.
2. The map is quasi-hyperbolic and every saddle p of least period n has stable multiplier μₛ(p) satisfying |μₛ(p)| ≤ βⁿ.

The hypotheses require **no uniform quasi-contraction or quasi-expansion constants across F**. In particular the first conclusion holds at δ = 1/d², and around every map on that coefficient hypersurface it holds throughout a neighborhood for the quasi-contracting members. Indeed, take a small closed coefficient ball and then use continuity of δ. The number β is existential. For an individual map this gives the explicit sufficient thresholds δ ≤ 1/d² in the first criterion and |μₛ(p)| ≤ (1/d²)ⁿ in the second. The latter condition is equivalent at that explicit threshold to |μᵤ(p)| ≥ (δ d²)ⁿ for every saddle.

The second conclusion includes a test for conservative maps, δ = 1. The first conclusion concerns dissipation. Both tests can also be applied in reverse time, with the roles of stable and unstable exchanged. In fact conjugating f⁻¹ by (x,y) ↦ (y,x) reverses the factor order and replaces each (Pⱼ,bⱼ) by (Pⱼ/bⱼ,1/bⱼ). The Julia intersection and saddle closure transform by the same conjugacy. For example, quasi-expansion and δ ≥ d² suffice. No assertion is made for arbitrary quasi-hyperbolic maps or for all Hénon maps.

**What changes from prior work.** GP Theorem 5.1 already gives equality from quasi-contraction plus stable unbridgedness. GP Theorem 4.3 obtains unbridgedness from quasi-hyperbolicity and δ < 1/d². Their Corollaries 5.8 and 5.9 give equality under that strict Jacobian bound with, respectively, quasi-hyperbolicity or a dominated splitting on J*. GP also mention quasi-contraction alone informally in the introduction. Their numbered bridge theorem assumes both directions. We make no priority claim for the idea of a one-sided argument under the old strict bound. The present argument proves a stronger obstruction to a bridge at and beyond the endpoint. It uses only the stable normal family for the first criterion, rules out the sharp scalar equality profile, and obtains a uniform margin on compact coefficient families. For the second criterion the unstable charts are needed only on a minimal set, where we close a near return. No domination on J or J* is imposed. The theorem is a sufficient criterion and does not assert existence of a particular new parameter exhibiting tangencies.

## 2. Inputs and notation for charts

We use the following results with their indicated scopes. Links refer to the numbered preprint versions.

- [GP, Guerini and Peters, v2](https://arxiv.org/pdf/1706.00220v2), Theorem 2.4, Propositions 2.6–2.7, Corollary 2.8, Corollary 3.4, Theorem 3.5 and the canonical-family construction following it. Apply quasi-expansion to the inverse map. Through every x in J* there is a nonsingular immersed stable leaf in J⁺ = ∂K⁺, with an injective entire uniformization φₓ centered at x and normalized by the unit-disk maximum above. These canonical charts, including their rotations, have compact closure P in the compact-open topology. They map equivariantly by

      f ∘ φₓ(z) = φ_{f x}(aₓ z),       0 < a₀ ≤ |aₓ| ≤ a₁ < 1.        (1)

  The constants here may depend on f. Different choices of rotations change only phases. Every ψ in P centered at x factors as φₓ ∘ Q for a nonconstant polynomial Q fixing zero of uniformly bounded degree. This follows by using the canonical family itself in GP Corollary 3.4. All its limits retain the unit maximum and are nonconstant. These are one-directional facts. For the leaf construction see also [Bedford, Guerini and Smillie, v2](https://arxiv.org/pdf/1601.06268v2), Theorem 1 and §1.
- [GP, §4 and Theorem 5.1](https://arxiv.org/pdf/1706.00220v2). If every component of {G⁻ ∘ ψ < R} is bounded in ℂ for every ψ in P and every R > 0, then J = J*. We call a failure of this boundedness a bridge. By polynomial properness a bridge for ψ gives one for the injective φₓ. Section 8 gives a separate short verification of the reduction, including for δ = 1.
- [CD, Cantat and Dujardin, v1](https://arxiv.org/pdf/2411.10339v1), §2.1 and Corollary 2.8 (Proposition 2.2 and Theorem 2.7), applied to f⁻¹. On a small embedded holomorphic disk where G⁻ has both a zero and a positive value, the **relative boundary** of the zeros cannot be precisely a smooth real arc. Such a disk is a transversal in their sense. The arc would give the non-Cantor alternative of Proposition 2.2, making f⁻¹ unstably linear, contrary to Theorem 2.7. For dissipative f even CD Lemma 2.4(3) contradicts this since |det Df⁻¹| > 1. We use this result only for maps of dynamical degree d > 1, including limits inside F.

We use continuity, plurisubharmonicity, vanishing exactly on K⁺ or K⁻, and pluriharmonicity off the respective zero set for G⁺ and G⁻. See [Berger and Dujardin, §2](https://arxiv.org/pdf/1409.4449v1). In particular G⁻ ∘ f = G⁻/d. The square mean used below is a second normalization. The chart bounds in (1) refer to the original maximum normalization.

## 3. A strict radial estimate

Write D for the open unit disk. Let u be nonnegative and continuous on D, subharmonic and harmonic on {u > 0}. Suppose each circle centered at zero of radius in (0,1) meets {u = 0}. Set

    H(r) = mean over θ of u(r exp(iθ))²,       h(t) = H(exp t),  t < 0.

**Scalar inequality.** H(r)/r is nondecreasing. If this ratio is a positive constant on an open interval of radii, the zero set in that annulus is a single radial slit.

Here are the regularity details for the energy computation. Work on the log cylinder with v(t,θ) = u(exp(t+iθ)). For ε > 0 the function (v−ε)₊² has distributional Laplacian 2 · 1_{v>ε} |∇v|², using the harmonic function on {v>0} and the continuously differentiable squared positive part. The formula is local, since the truncation is identically zero near each zero of v. Testing against a nonnegative smooth cutoff equal to one on a compact subcylinder gives uniformly bounded integrals of the right hand side there. The gradients of (v−ε)₊ therefore converge in local L² to the gradient on {v>0} extended by zero, by monotone convergence of their squared norms and the nested truncations. The functions converge locally uniformly. Thus v is locally in W¹,² and Δ(v²) = 2|∇v|² distributionally.

Use the normalized angular L² norm and inner product. On integrating in θ, h is locally W²,¹ and

    h′ = 2⟨v,v_t⟩,              h″ = 2(‖v_t‖² + ‖v_θ‖²).

For almost every t the continuous angular trace is in W¹,². Cut the circle at a zero. The Dirichlet interval inequality on length 2π gives ‖v_θ‖² ≥ ‖v‖²/4, with equality only in the first sine mode (or zero), by the Fourier sine expansion. Consequently

    h″ − h′ = 2‖v_t − v/2‖² + 2(‖v_θ‖² − ‖v‖²/4) ≥ 0.            (2)

Now h′−h is nondecreasing. Subharmonicity of u² gives h′ ≥ 0, and h tends to 0 at −∞ by continuity and the circle zeros. For t₀ < t we have h′(t)−h(t) ≥ −h(t₀), hence h′−h ≥ 0. Equivalently exp(−t)h(t) is nondecreasing. On a positive equality interval, h′ = h, hence both terms on the right of (2) vanish. The first gives v = exp(t/2) A(θ) on the interval, first weakly and then everywhere by continuity. Cutting at a zero θ₀, the second gives A(θ) = C sin((θ−θ₀)/2) for θ₀ ≤ θ ≤ θ₀+2π, C > 0. This proves the slit assertion. In particular one cannot simply apply a strict scalar theorem at order one half.

If u = G⁻ ∘ ψ for a holomorphic map ψ into ℂ² and H is positive on the interval, such equality is impossible. The map is nonconstant since there are zeros and positive values. Along the slit choose a point where ψ′ is nonzero, possible because the critical points are discrete. Shrink to an embedded disk there. Its intrinsic zero boundary is a smooth arc and it contains points off K⁻. This violates CD as stated in §2. This argument allows a folded, noninjective ψ.

## 4. A margin independent of chart constants

Let s = 1/d². We claim there is a **single c in (s,1)** for F such that

    H(c) < s                                                     (3)

whenever ψ is holomorphic on a neighborhood of the closed disk, ψ(D) ⊂ K⁺ for some f in F, u = G⁻ ∘ ψ has a zero on each circle of radius in (0,1), and H(1) = 1. This claim does not require quasi-contraction.

For clarity, two uniform escape facts follow directly from the prescribed factorization. In the max norm, choose R large enough for every tuple. In the forward cone |x| ≥ |y|, |x| ≥ R, each factor sends the point strictly inside that cone with new norm at least twice the old and with log norm equal to (deg Pⱼ) log |x| + O(1). This follows by the leading-term bound uniformly over F. For the inverse factors (x,y) ↦ (y,(Pⱼ(y)−x)/bⱼ), exchange x and y. Hence on the large backward cone the estimate for the full inverse is d log ‖z‖ + O(1). Telescoping gives G⁻(z) = log ‖z‖ + O(1) there, uniformly. A point in K⁺ outside the large bidisk must lie in that backward cone. Thus the subsets of K⁺ where G⁻ is bounded by a fixed constant are uniformly bounded in norm.

Also G⁻ is jointly continuous in the tuple and the point. On a given compact set of initial points, before first entry into the large backward cone the inverse orbit is uniformly bounded. Indeed, if its next point is outside the bidisk in the forward cone, applying f shows the next norm is smaller than that of the preceding point. At first entry the norm is bounded by one more application of the inverses on a fixed bounded set. Telescoping after entry therefore gives uniform error O(d^(−n)) in the nth defining approximation, also if entry is later than n or never occurs. This proves the asserted continuity without a stability assumption.

If (3) fails, take cⱼ decreasing to s from above and charts with Hⱼ(cⱼ) ≥ s. The Poisson majorant of uⱼ² gives a bound (1+r)/(1−r) on disks of radius r < 1. The escape bound now gives a locally bounded family of holomorphic maps on D. Pass to a convergent subsequence of tuples and locally uniformly convergent maps. The limit u = G⁻ ∘ ψ retains every circle zero, and H(s) ≥ s by locally uniform convergence. Each Hⱼ(r) ≤ r by §3 and continuity at 1. Thus H(r) ≤ r for r < 1, and monotonicity forces H(r) = r for s ≤ r < 1. This is the excluded equality case on an interior annulus. No boundary convergence of the charts was used.

Fix such a c and put β = (s+c)/2.

## 5. A bridge forces circle zeros over a minimal set

Suppose f is quasi-contracting and there is a bridge. Take an unbounded connected component U of {G⁻ ∘ φₓ < R} in an injective chart. Let Aₙ be the product of the n consecutive scales in (1) along the orbit of x. Then Aₙ U is unbounded and connected, contains points tending to zero (use one fixed point of U), and on it

    G⁻ ∘ φ_{fⁿ x} < R/dⁿ.

For **every** y in the forward limit set ω(x), choose a subsequence with fⁿ x → y and φ_{fⁿ x} → ψ = φᵧ ∘ Q as in §2. For a fixed r > 0 the compact set {|Q| = r} meets Aₙ U for all sufficiently large indices in this subsequence. Indeed |Q| takes values below r near zero and is proper, so takes values above r on the same connected set. Passing to a limit of intersection points gives a zero of G⁻ ∘ φᵧ on |z| = r. The argument works for each r and is unaffected by rotating the chart. Passing only a circle zero through an unspecified limit chart, without accounting for Q, would not justify this step.

Choose a nonempty compact invariant minimal set M inside ω(x), by nested compactness and the minimal-set principle. Every forward orbit in M is dense there. For every y in M the injective stable chart now has circle zeros at all radii.

**Uniform tangent bounds on M.** For the original maximum-normalized canonical charts there are constants 0 < m ≤ L such that

    m ≤ ‖φᵧ′(0)‖ ≤ L     for y in M.                             (4)

We give the argument since the derivatives can degenerate in limits off M. Take the largest order k at zero among members of P centered in M, meaning the first nonzero Taylor degree after the constant. This maximum is finite by compactness and nonconstancy. The centers admitting order k form a closed nonempty subset of M. It is forward invariant by (1), taking limits of the charts and of the scales in the compact annulus a₀ ≤ |a| ≤ a₁. Thus every point of M admits order k. The order-k vector coefficients of these order-k maps have norms bounded away from zero by compactness and maximality.

Write each such map as φᵧ ∘ Q. Then Q has order k, with its degree uniformly bounded by §2. Its coefficients are uniformly bounded as well (compare GP Lemma 3.6). Indeed a small disk |z| < ρ works simultaneously for all ψ in P to give G⁻ ∘ ψ < 1 by compactness at zero. Choose |w| = 1 with G⁻(φᵧ(w)) = 1. Then Q−w has no root in that disk. Factoring Q(z)−w = −w ∏(1−z/rⱼ), with |rⱼ| ≥ ρ, bounds the coefficients. Since the order-k vector coefficient is φᵧ′(0) times the order-k coefficient of Q, this proves the lower bound. The upper bound follows from normality and Cauchy's estimate.

The tangent lines Eₛ(y) = ℂ φᵧ′(0) vary continuously on M. For a sequence of centers, any limit chart has nonzero derivative by (4) and factors through the canonical chart at the limit, so all subsequential tangent limits agree. The lines are invariant by (1). When quasi-expansion holds, the same argument for f⁻¹ on the same minimal set gives continuous unstable lines Eᵤ and uniform expansion there. This last argument needs no circle zeros in the unstable charts.

## 6. From a radial margin to an obstruction in the derivative

For y in M, rescale φᵧ to Φᵧ(z) = φᵧ(Rᵧ z), Rᵧ > 0, so the square mean Hᵧ of G⁻ ∘ Φᵧ has Hᵧ(1) = 1. In the original chart the square mean at 1 is at most 1 and positive, since its maximum there is 1. The ratio inequality at all radii (apply §3 on larger disks) gives unbounded growth and strict increase once positive. Thus Rᵧ exists uniquely and Rᵧ ≥ 1. The original square means at 1 have a positive infimum by compactness of P and the retained maximum. Consequently the Rᵧ are bounded above for this f, by the same ratio inequality. The tangent bounds (4) therefore persist with adjusted constants.

For these new charts the scales Bᵧ = aᵧ Rᵧ/R_{f y} satisfy

    f ∘ Φᵧ(z) = Φ_{f y}(Bᵧ z),        H_{f y}(|Bᵧ|) = d^(−2) Hᵧ(1) = s.

By (3) we have |Bᵧ| > c. Differentiating on the invariant line gives the exact identity

    ‖Dfⁿ|Eₛ(y)‖ = (∏_{j=0}^{n−1} |B_{fʲ y}|) ‖Φ_{fⁿ y}′(0)‖ / ‖Φᵧ′(0)‖.

In particular, with C ≥ 1 depending on f and M,

    C⁻¹ cⁿ ≤ ‖Dfⁿ|Eₛ(y)‖ ≤ C a₁ⁿ       (y in M, n ≥ 1).            (5)

For the upper bound use the original charts and (1), (4). This separates two facts that need different normalizations. The contracting line cannot contract faster than the lower rate in (5).

In orthonormal complex frames with first vector in Eₛ the derivative is upper triangular. Products of the first diagonal entries in modulus are the norms in (5). Products of the second have modulus δⁿ divided by these norms, hence are at most C(δ/c)ⁿ. All one-step off-diagonal entries are bounded by some L₀ on M. Put q = max(a₁,δ/c). Expanding the entry above the diagonal of an n-step product as a sum of n terms gives a bound n L₀ C² q^(n−1), since the diagonal bounds apply to every subsegment. Therefore

    limsup as n → ∞ of (sup over y in M of ‖Dfⁿ(y)‖)^(1/n) ≤ q.    (6)

If δ < c, then q < 1. Some N has ‖Dfᴺ‖ < 1 throughout M. A sufficiently small ball about each y in M is mapped into the same-radius ball around fᴺy with a uniform contraction factor, by continuity and compactness. Iterating and including the finitely many intermediate images gives a neighborhood of y in K⁺, impossible on J* ⊂ ∂K⁺. A bridge thus requires δ ≥ c. Since β < c, this proves assertion 1 by GP Theorem 5.1 (or §8). More generally it forces the upper rate in (6) to be at most δ/c since now δ/c ≥ 1.

## 7. A bridge in the two-sided case forces a slow saddle

Assume also quasi-expansion. By (4) for inverse time and its scale bound, Dfⁿ expands Eᵤ uniformly exponentially on M. Hence Eₛ and Eᵤ are distinct everywhere by (5), with angle bounded from zero by continuity. M is a compact hyperbolic set. We need a nearby periodic saddle in the ambient space, with an upper multiplier bound. We do not assume M is locally maximal or contains periodic points.

By (6) and β < c ≤ δ, choose an integer m large enough that g = fᵐ satisfies everywhere on M

    ‖Dg|Eₛ‖ < 1/4,       ‖Dg|Eᵤ‖ > 4,       ‖Dg‖ < (δ/β)ᵐ.

The last strict bound persists on a neighborhood V of M. Here is a direct closing argument to specify exactly the estimate preserved. Take a segment x₀,…,x_{N−1} of a g-orbit in M with g x_{N−1} arbitrarily close to x₀, available by compactness by taking two close iterates and starting at the earlier one. Index cyclically. At xᵢ use the frame Tᵢ of unit vectors along Eₛ, Eᵤ, with uniformly bounded norm and inverse. In these coordinates, with the max norm for (z,w), write

    Fᵢ(v) = T_{i+1}⁻¹ (g(xᵢ + Tᵢ v) − x_{i+1})
          = (Aᵢ z, Dᵢ w) + eᵢ(v),       |Aᵢ| < 1/4, |Dᵢ| > 4.

In the last step choose the unit vectors at the actual endpoint g x_{N−1} close to the initial frame vectors, possible by continuity of the lines. Use those endpoint vectors to obtain the diagonal coefficients and include the small frame mismatch in e. Thus for any sufficiently small common radius r > 0, taking the return sufficiently close makes ‖eᵢ(0)‖ < r/4 and ‖Deᵢ‖ < 1/8 on the closed r-balls, all inside V in physical coordinates. This follows from uniform continuity of Dg near M and the frame bounds, independently of N.

On cyclic sequences in these balls update the two coordinates simultaneously by

    z′_{i+1} = Aᵢ zᵢ + eᵢ¹(vᵢ),          w′ᵢ = (w_{i+1} − eᵢ²(vᵢ))/Dᵢ.

This maps the product into itself and is a contraction in the sup norm, with Lipschitz constant at most max(1/4+1/8,(1+1/8)/4). Its fixed point is a g-periodic orbit in V. Each derivative in these frames sends the cone |z| ≤ |w| strictly inside itself away from zero. The first output coordinate has modulus at most (1/4+1/8)|w| and the second at least (4−1/8)|w|, giving expansion by more than 2. Its inverse does likewise on |w| ≤ |z|. Indeed, if the output belongs to this second cone, a nonzero input must already satisfy |w| < |z| by the strict first cone inclusion, and the output first coordinate has modulus at most (1/4+1/8)|z|. Repeating the cyclic product and using the spectral radius formula gives an eigenvalue outside and one inside the unit circle.

Thus we have a saddle p for f. If n is its least period, n divides mN and the expanding eigenvalue of Dgᴺ there has modulus |μᵤ(p)|^(mN/n). In the original Euclidean norm the bound on V gives

    |μᵤ(p)|^(mN/n) < (δ/β)^(mN),
    |μₛ(p)|^(1/n) = δ / |μᵤ(p)|^(1/n) > β.

This contradicts the hypothesis of assertion 2. The multiplier test is over all saddle periods. Checking a finite list cannot establish it.

## 8. Independent check of the last implication

Here is a second route from absence of bridges to J = J*, useful because the two-sided test did not assume δ < 1. Use density of a saddle stable manifold W in ∂K⁺ (Berger–Dujardin §2) and the intrinsic inclusion ∂ᵂ(W ∩ K⁻) ⊂ J*, which is [CD §2.1, (2.1)–(2.2)](https://arxiv.org/pdf/2411.10339v1) for the inverse, using their statement for disks in a saddle manifold.

If there are no bridges, the components containing zero of {G⁻ ∘ ψ < 1} for ψ in P have uniformly bounded radii. Otherwise a sequence converges to ψ∞ while these components reach arbitrarily far. For any fixed large radius, truncate a path in such a component from zero at its first hit of that radius. Local uniform convergence puts the entire truncated path in {G⁻ ∘ ψ∞ < 2} for sufficiently late indices. Its component at zero is then unbounded, a contradiction.

For x in J choose xⱼ in W tending to x, and tⱼ > G⁻(xⱼ) positive tending to zero. Work in the intrinsic plane of W. The component Uⱼ of {G⁻|W < tⱼ} containing xⱼ is bounded in that plane by absence of bridges. Its boundary has value tⱼ. It contains a zero, since otherwise the positive harmonic function would attain a smaller minimum inside. It contains a point yⱼ of the intrinsic zero boundary as well, because it is connected and contains positive values near its boundary. Hence yⱼ belongs to J*. The canonical leaf through yⱼ is W by the GP property that intersecting canonical leaves coincide. In its chart centered at yⱼ, Uⱼ contains both zero and a parameter ζⱼ for xⱼ.

Take integers kⱼ → ∞ sufficiently slowly that d^(kⱼ) tⱼ < 1 for all sufficiently large j. Under f^(−kⱼ) the chart parameter expands by a factor of modulus at least a₁^(−kⱼ), by (1). The image of Uⱼ in the new parameter plane lies in the component at zero of {G⁻ ∘ φ_{f^(−kⱼ)yⱼ} < 1}. The uniform radius bound forces ζⱼ → 0. Equicontinuity of the original centered charts gives ‖xⱼ−yⱼ‖ → 0, so x belongs to the closed set J*. The reverse inclusion is part of the problem. This proof uses neither K⁻ = ∂K⁻ nor an identification of the support of a slice with the full ambient Julia intersection.
