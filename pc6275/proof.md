# PC-6275 | When an embedded page can pinch

## 1. Results and conventions

Fix a closed contact three-manifold (M, λ), all Reeb orbits including iterates nondegenerate, and a smooth dλ-compatible J on ξ = ker λ. Write R for the Reeb field, Φ for its flow and π for projection along R. Use the metric λ² + dλ(π·, Jπ·). We consider the equation of Abbas, Cieliebak and Hofer [ACH, (1.1)] in the notation of the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006275/).

    β = u*λ,   α = β ∘ j = da + γ,   dγ = d(γ ∘ j) = 0,
    π du ∘ j = J π du.

The domain is a connected closed Riemann surface S of positive genus with a nonempty finite set of punctures removed. The harmonic form extends over S. The map (a,u) is proper and has finite energy. As in [ACH, §1.3], a page here means that u embeds the punctured surface onto the interior of a smooth open-book page with binding B. We consider positive pages, one simple positive end on each distinct component of B, with the Reeb orientations as boundary orientations. No particular local contact model is required. We do **not** assume that other pages solve the equation. In particular, transversality on this one page does not by itself enter the proof as a global section hypothesis.

The class y of the page is its integral intersection class in H¹(M ∖ B, ℤ), equivalently the oriented fibration class. Distinguish two properties.

- (C) Every closed orbit outside B meets the page.
- (G) Every trajectory outside B meets it in both forward and backward time.

A page of a Reeb-adapted book with the global section property satisfies both. In statements for a family, λ and J stay fixed and genus, puncture count and energy are bounded. All norms of one-forms on surfaces are conformal L² norms unless otherwise indicated. Put G = ‖γ‖₂, with parentheses reserved for property (G).

**Theorem A (restriction on each neck).** Take embedded conformal cylinders [0,L] × ℝ/ℤ in the punctured domains, with L tending to infinity and simple essential nonperipheral cores. Set

    γ = h ds + k dt,    j∂s = ∂t,    P = ∮γ,    Q = ∮γ ∘ j = −∫₀¹ h dt.

If the cylinder averages of h² stay bounded, then on a subsequence there is a **simple nonbinding closed orbit disjoint from the corresponding pages**, freely homotopic in the binding complement, up to orientation, to the core for every sufficiently large index. Here and below a subsequence fixes B. Consequently under (C),

    (1/L) ∫ h² ds dt → ∞,     G²/L → ∞.                          (1)

This holds on every further long subcylinder. Even |Q| must tend to infinity if log(1 + ‖γ‖₂,cylinder) = o(L). There is no hypothesis on P in the first assertion. In particular bounded G precludes essential pinching under (C).

**Theorem B (comparison and compactness).** Two such solution pages with the same oriented binding and class have identical or disjoint interiors. This assertion needs neither (C) nor (G). In a given class containing a solution with (G), all the solution pages have uniformly bounded G and satisfy (G). For a family of pages with (G) the following are equivalent.

1. The pairs (B,y) take finitely many values.
2. G is bounded.
3. G and the conformal periods and co-periods on pinching loops are bounded.

Under these conditions the Doicu–Fuchs [DF] building conclusion applies. In fact the original punctured conformal surfaces remain in a compact part of moduli. This leaves open bubbling or breaking at unstable pieces. For H¹(M, ℝ) = 0 finiteness in item 1 is automatic. The same implication holds without any restriction on H¹ for a fixed oriented book class. No smooth path of solutions, maximal asymptotic approach or Fredholm index is prescribed.

**Theorem C (limits visible without the full bounds).** Every sequence of the long collars in A admits, on selected interior regions, either a smooth pointed limit on a cylinder over a simple disjoint nonbinding orbit or, after magnification, a plane following one Reeb trajectory. The latter alternative always occurs under (C). For pages satisfying (C) with G → ∞, every weak limit of the probabilities

    u_*(γ ∘ j ∧ γ) / G²

is invariant under the Reeb flow. These are local and measure conclusions. They do not give a compactification with matching at both ends of an uncontrolled neck.

In the bounded case the actual limit objects and convergence topology are those of [DF, Definitions 14 and 18]. Within a level the inserted nodal cylinder follows a finite Reeb segment with height displacement. Between levels it follows the breaking orbit with a phase shift. The coefficients come from the limiting conformal periods and co-periods in the conventions of [DF].

The new inputs are the obstruction in the binding complement, the two-page flux comparison, and the estimates below. [Ab, Theorem 3.2] handles a specific smooth family with a local model. [vBE, Lemmas 4.1, 4.3 and Theorem 4.4] uses a family of nicely embedded curves and the earlier compactness claim of [vBC]. We do not invoke that claim. [DF, §4] explains the difficulty with the period argument. Its Proposition 40 concerns abstract harmonic forms. [DFC, Appendix C] treats cylinders in the standard sphere. Neither example tests the essential loop of an embedded open-book fiber in the nondegenerate setting. Reference keys and links appear in the [source list](README.md#sources).

## 2. Energy and topology used throughout

Since u is an immersion, the complex linear map π du has rank two everywhere. Rank zero would force du into one real dimension. Thus u*dλ is positive and R is positively transverse. In any conformal coordinates as above,

    βs = −a_t − k,   βt = a_s + h,   Δa = |πu_t|² = |πu_s|².

Subscripts on β denote components. We use [DF, (1.3)], the sum of ∫u*dλ and the supremum of ∫φ′(a)|da|² for smooth increasing φ into [0,1]. For positive pages both terms equal the total binding action A. Indeed Stokes on the compact page gives the first identity. Properness and positive ends make the sublevels compact. At a regular value b the outward flux ∫_{a=b}|da| along the level is ∫_{a≤b}u*dλ, increasing to A. Coarea and approximation by increasing steps give the second identity. In particular

    ∫_{a ∈ I}|da|² ≤ A length(I)                                      (2)

for every interval. The alternative energy in [ACH] equals A by Stokes and the positive end asymptotics, so boundedness is equivalent here. On an exhausting end circle the λ integral tends to its orbit action and the absolute λ integrals stay bounded [DF, Proposition 9]. A bound on A permits only finitely many bindings. Indeed a nonsingular flow on a compact manifold has a positive lower period bound by flow boxes. Any sequence of bounded periods has a convergent subsequence of periods and base points. Nondegeneracy isolates the resulting periodic orbit, including at a multiple period, by a return section and the implicit function theorem.

Write X = M ∖ B. The infinite cyclic cover of the open book is a product of the fiber with a line, obtained by unrolling its mapping torus. Thus the page subgroup is exactly ker y in π₁(X), and conjugation by the deck generator acts by monodromy. A nonperipheral essential simple loop in the page cannot contract in X or be homotoped into a punctured binding tube. Indeed on a boundary torus the kernel is generated by the boundary of the fiber, since the meridian has degree one. A free homotopy lifts to the cyclic cover, where a peripheral loop stays peripheral under every deck translate. A simple essential loop on an orientable surface is not a proper power. For instance, in the cyclic cover of the surface associated to a proposed root, it lifts to an embedded essential circle in an open annulus, which has degree ±1. Here one may use the complete hyperbolic metric of the punctured surface, of negative Euler characteristic, and its disk universal cover. The kernel of an integral homomorphism is closed under taking roots, so the same primitivity holds in X.

On any closed orbit in X the evaluation of y counts positive crossings, hence vanishes exactly when the orbit misses the page. A loop on the page evaluates to zero. This distinction between a peripheral loop, a disjoint orbit and an orbit that crosses the page is essential to the argument.

## 3. A slice estimate independent of the harmonic form

We first show that on any unit flat cylinder the integral of |da| is bounded solely in terms of the energy. Choose a median m of a there. Truncate a − m to [−b,b], for b ≥ 1, and call the result v. By (2), ∫|dv|² ≤ 2Ab. The fixed-domain Sobolev–Poincaré inequality gives ‖v‖₄ ≤ C‖dv‖₂. To pass from a mean to a zero median, on at least half the domain v has sign opposite to its mean or is zero, which bounds the mean by a constant times the deviation norm. Therefore

    area{|a − m| ≥ b} ≤ C A² / b².

On the shell b ≤ |a−m| < 2b, Cauchy–Schwarz and (2) give ∫|da| ≤ C A^(3/2) / √b. Sum over dyadic b and use (2) once on the central set. The same estimate holds on a fixed disk. This is a conformal chart estimate with Euclidean area and Euclidean gradient. It does not use a bound on du or on γ.

Suppose the average in A stays bounded. Discard a remainder of length less than one and average over the full unit cylinders. By the preceding estimate, Cauchy–Schwarz for h, and ∫|πu_t|² ≤ A, there is a circle on which

    ∫₀¹ (|a_s| + |h| + L |πu_t|²) dt ≤ C.

In particular on this circle c(t) = u(s,t), the primitive b(t) = ∫₀ᵗ λ(c′) has bounded absolute value, and ∫|πc′| → 0. The derivative of Φ_{−b(t)}c(t) is dΦ_{−b(t)} πc′. On bounded time intervals the flow differentials are bounded. Consequently c(t) is uniformly close to Φ_{b(t)}c(0). Pass to a subsequence with c(0) → q and b(1) → T. Then Φ_T q = q.

If q belongs to B, the entire circle is in a punctured binding tube, excluded in §2. If q is outside B, the bounded piece of its orbit in question stays a positive distance from B. The loop c is uniformly close to the closed loop

    t ↦ Φ_{b(t) + t(T − b(1))} q.

Join them by short geodesics in X. Linear interpolation of the time functions homotopes the latter loop to t ↦ Φ_{Tt}q. Thus T cannot vanish, the orbit cannot be multiply covered, and it must miss the page by §2. This proves the first assertion, including for varying page classes. Passing to a bounded subsequence of the averages would contradict (C), proving (1).

For the strengthened statement, h − ik is holomorphic in s + it and periodic. Its constant coefficient is −Q − iP. A mode of frequency m ≠ 0 grows or decays as exp(2πms). By orthogonality and integration of its square, the fraction of its squared norm on [L/4,3L/4] is at most exp(−π|m| L) for L ≥ 1. For example the exact ratio is 1/(exp(π|m| L) + exp(−π|m| L)). The sum of all nonconstant modes therefore tends to zero in L² on this middle half under the subexponential hypothesis. If Q had a bounded subsequence, h would have bounded mean square there, regardless of P. Apply (1) on the middle half. In particular a separating essential pinch under (C), for which both ordinary periods vanish, would require at least exponential growth of the collar norm.

## 4. Comparing two pages without a path of solutions

Let F and H be solution pages with the same B and y. Decorations such as α_F refer to forms on the embedded interiors. We prove the comparison assertion of B. The puncture check below is needed because the intersection need not be compact in X.

### 4.1. Flux at the binding

Use a common transverse disk coordinate z at a simple binding orbit and phase t ∈ ℝ/ℤ of period T. We recall the nondegenerate end formula of Hofer, Wysocki and Zehnder as stated in [HMS, Theorem 2.14], also see [Si, Theorem 2.2] for asymptotic representatives. Its use is local on a positive half-cylinder. On a punctured disk γ = dH₀ for a smooth harmonic primitive across the puncture. With A₀ = a + H₀ the lifted map is an ordinary holomorphic end for the fixed cylindrical structure. It has finite Hofer energy there. Indeed for any admissible test φ the density d(φ(A₀)β) is nonnegative, and its integral on a truncation is bounded by the absolute β integrals of the two boundary circles, bounded by [DF, Proposition 9]. The orbit is simple by the page hypothesis, nondegenerate by assumption, and the end has strictly positive transverse density. Thus the nontrivial branch of the formula applies.

In positive conformal coordinates (s,τ), after phase alignment, the formula gives

    A₀ = Ts + const + o(1),    t = τ + o(1),
    z = exp(∫ b(s) ds) (e(τ) + o(1)),   b → μ < 0.

Errors here tend to zero with first derivatives, and e is a nonvanishing asymptotic eigenfunction. Use a common unitary frame for the contact plane along the orbit. A change of transverse frame multiplies the leading vector by the corresponding linear map, with higher order terms absorbed in the error. In this frame the equation is

    e′ = D(t)e + μ J₀ e,

where D generates the linearized Reeb flow in period-one time, and J₀ is positive quarter-turn. The rays of e give the limiting page direction. For r = |z|, the derivative matrix of (log r,t) with respect to (s,τ) tends uniformly to the matrix with rows (μ, (log |e|)′) and (0,1). The page end is a graph of an angle over (r,t) for small r, also clear from the smooth page collar. Invert this matrix to get the following tangential limit on a physical r-circle.

    α(∂t at fixed r) = ∂t A₀ at fixed r → −(T/μ)(log |e|)′.           (3)

Moreover ∮α = 0 there exactly, since the end primitive is single valued.

The two limiting rays have equal winding. Their graphs on the small torus are longitudes in the same kernel of y, each with phase degree one. If the eigenvalues differ, the difference of arguments has derivative μ_H − μ_F at each equality modulo 2π. A periodic difference of degree zero cannot cross a value exclusively in one sense. If the eigenvalues agree, ODE uniqueness forces any equality of rays to persist, with a constant positive ratio. Thus the limiting rays either never agree or agree everywhere. In the second case the tangential limits (3) agree, including when the leading amplitudes differ.

### 4.2. An intersection distribution of one sign

Choose open-book maps p_F and p_H to ℝ/ℤ having the respective pages as zero fibers, cooriented positively by R. Their restrictions p_H|F and p_F|H lift to real functions l_F and l_H because y vanishes on both pages. Let

    n_F = ceil(−l_F),    n_H = ceil(l_H).

These locally bounded integer functions are locally constant off the intersection. On each page form the distribution d(n α), tested on compactly supported smooth functions ψ by −∫n dψ ∧ α. Since α is closed, its support is on the intersection. Compare them in X by restricting the same test function to each page, and put

    D₀ = d(n_H α_H) − d(n_F α_F)

with these pushforwards understood. The embeddings are proper into X.

In a Reeb flow box at an intersection, use F as base. The second page is a graph of time f over F. Since the flow preserves λ,

    β_H = β_F + df,    j_H = j(f),
    j(v) = (π du_F)⁻¹ (dΦ_v)⁻¹ J(Φ_v u_F) dΦ_v π du_F.

The time derivative of f drops out of the projection. Here j(0) = j_F. Both integer functions in the common chart equal 1_{f>0} up to separate additive constants, also at f = 0 with the displayed ceiling convention. Indeed the phase of H at a point of F near a crossing has sign −sign f relative to its local integer, and conversely for F at H.

Replace the indicator by a smooth increasing step H_ε(f) from zero to one on 0 < f < ε with derivative bounded by C/ε. Since the value at zero is preserved, the distributions converge by dominated convergence even in the presence of tangencies. The two test functions differ by O(|f|), so using a common value ψ on F in the difference costs at most C∫_{0<f<ε}|df|, tending to zero on the compact chart under consideration. The same estimate disposes of the term β_F ∘ (j(f) − j(0)). The remaining expression for D₀(ψ) is the limit of

    ∫ ψ H_ε′(f) df ∧ (df ∘ j(f)) ≤ 0                              (4)

for ψ ≥ 0, in the positive orientation of F. It is strictly negative for a test positive near a regular zero of f, by using f as one coordinate. A partition of unity gives the sign on X. In particular there can be no hidden positive contribution from a singular zero.

### 4.3. The total flux vanishes

Take nonnegative compactly supported cutoffs χ_δ in X, equal to one away from the binding tubes and for r ≥ 2δ, zero for r ≤ δ, monotone in between. In the case of distinct limiting rays there is no intersection near that binding component. Each integer function is then constant on the end and ∮α = 0. In the case of identical limiting rays the angles θ_F and θ_H of the two pages over (r,t) have a single small real difference. At a common (r,t) the integer functions are both 1_{θ_H>θ_F} up to additive constants. Here the normal angle is oriented by dλ. Indeed increasing the disk angle is the positive coorientation of each page near its positively oriented boundary, since the oriented page basis (outward normal, positive phase) followed by the positive angle has the ambient orientation (positive phase, increasing radius, positive angle). The small arc between the two angles meets no further sheet. The constants are fixed on the connected end, by the local lifts of the phases near zero. The constant parts integrate to zero on each circle. Thus the absolute remaining contribution to D₀(χ_δ) is bounded by

    sup_{δ≤r≤2δ} ∫₀¹ |(α_H)_t − (α_F)_t| dt

on that end, which tends to zero by (3). This argument needs no count of the intersection arcs at a puncture. Since D₀ is nonpositive, a strictly negative test on any interior chart would contradict D₀(χ_δ) → 0. There are no regular crossings.

Finally in each flow box the closed forms give

    d(df ∘ j(f) + f η) = 0,   η = β_F ∘ ∫₀¹ j′(vf) dv.

With the coefficients evaluated on the given smooth f, this is a linear scalar elliptic equation, after choosing the sign of the principal part. Indeed the principal quadratic form is −ζ ∧ (ζ ∘ j(f)) divided by a positive area form. Coefficients are smooth and ellipticity is uniform on smaller boxes. If f has zeros and nonzeros arbitrarily close, take a ball in a sign region tangent to the zero set at an interior point of the box, using a nonzero point close to a zero and its distance to the zero set. Change sign so the solution is positive in the ball. Replacing the zeroth coefficient c by min(c,0) makes it a supersolution with nonpositive zeroth coefficient. The Hopf boundary lemma [Hopf] forces a nonzero derivative at the contact point, already excluded. Thus intersection implies local coincidence. Properness and connectedness give identical interiors or disjoint interiors, as claimed.

## 5. From comparison to a bound on the harmonic part

### 5.1. The fixed section has bounded return time

Let F have (G). Replace each binding circle by the torus of oriented normal rays. The smooth flow lifts to this compact space, acting on the boundary by the linearized flow on rays. The closure of F lifts to a smooth surface with boundary. The projected inward ray at the end is e/|e| from §4.1. In period-one phase time the angular velocity of a transported ray relative to this boundary graph at a crossing is −μ > 0 by the eigenfunction equation. Thus the lifted surface is transverse right up to its boundary.

Here is why the lifted boundary trajectories must hit the graph. Measure angles in turns relative to that graph. Write U for the increasing real lift of the one-period return on rays using the actual path of the linear flow in this moving frame. It commutes with integer translations. A ray starting at zero initially moves positively and cannot cross an integer downwards, so U(0) > 0. A fixed point of U would give a positive multiplier for the symplectic linearized return, different from one by nondegeneracy. The return would be positive hyperbolic. The contracting eigenray would also have a fixed lift. Indeed its displacement is an integer, and the image of a ray between a fixed lift and its translate stays strictly between them. A fixed lifted ray never crosses the boundary graph, since every crossing is positive and its net displacement is zero.

In the positive hyperbolic case the local return diffeomorphism on a transverse disk has a stable arc tangent to that contracting eigenline by the stable manifold theorem [SM]. Its hypotheses apply locally since the return map is smooth with multipliers on either side of one. To use the surface formulation on the plane, extend its germ by its linear part outside a small disk, multiplying the quadratic remainder by a rescaled smooth cutoff. The derivative of the added term is uniformly small, giving a global diffeomorphism by the contraction principle after factoring out the linear part. Along a forward tail of either branch the return points approach the origin with the corresponding limiting ray, since the multiplier is positive. Smooth dependence for one turn gives convergence in the blow-up to the entire periodic path of that ray. It is compact and disjoint from the boundary graph, so the actual tail misses F, contrary to (G). This rules out a fixed point. Hence min(U(x) − x) > 0 by periodicity. All boundary trajectories cross the lifted page in bounded forward time. For every interior trajectory a positive-time crossing exists by (G). Transversality makes each such crossing persist for nearby initial points, also at the boundary of the blow-up. A finite subcover bounds the time to a positive hit on the whole space by a number D. In particular the first return time T_F on F is bounded above by D. This proof uses no rotation normal form for λ.

### 5.2. A single graph between returns

For H distinct in the same class, §4 puts H in X ∖ F. The map

    (x,v) ↦ Φ_v(x),     x ∈ F,   0 < v < T_F(x)

parametrizes this complement diffeomorphically. Hits in both time directions and transversality give the previous hit and local smoothness of the return time. No hits accumulate in a finite time interval because the orbit avoids B there and F is closed in X. Projection of H to F in these coordinates is a local diffeomorphism preserving the dλ area forms. It is proper. Over a compact subset K of F the relevant points lie in the compact flow image of K × [0,D] inside X. H is closed there and misses both faces on F. Thus the projection is a finite covering onto the connected F. The areas are equal by §2, so its degree is one. Each orbit segment between consecutive F hits therefore meets H exactly once. In particular H has (G).

Consequently H is the time-f graph over F with 0 < f < D. For H = F use f = 0. In this identification the pulled-back conformal structure j_H obeys the formula in §4.2. Relative to j_F it is uniformly quasiconformal, with constants depending only on the fixed data and F. Indeed π du_F identifies j_F complex linearly with J in complex dimension one, and dΦ_v on ξ and its inverse are uniformly bounded for |v| ≤ D. Thus the energy density of any one-form for j_H is comparable to its energy density for j_F. No bound on df is needed.

### 5.3. Period estimate including the ends

Pull γ_H back to F and denote it by η. Harmonicity gives closedness of η and η ∘ j_H. The identity β_H = −(da_H + η) ∘ j_H and integration by parts yield

    ‖γ_H‖₂² = ∫ η ∧ β_H = ∫ η ∧ β_F.                               (5)

For the first equality, work on H in its own conformal end coordinates. The cross term integrates to zero because η ∘ j_H is closed, a_H is at most linear in the positive cylindrical coordinate and η decays exponentially there by smooth extension in a disk. For the second equality subtract df, using dη = 0 and boundedness of f. All such integrals are over the punctured surface. For any single H, β_H is bounded in its cylindrical coordinates, so the first product is integrable. The next estimate also proves absolute integrability of the last product.

In a fixed end [0,∞) × ℝ/ℤ of F write

    V(s) = ∫_{[s,∞) × ℝ/ℤ} η ∘ j_H ∧ η.

Both closed forms have zero periods around this end, since a proper diffeomorphism of the interiors takes ends to ends. Write η = dw. On a slice the absolute integral of w(η ∘ j_H) is bounded by C∫₀¹|η|²dt in the fixed flat metric. Subtract the mean of w, apply the circle Poincaré inequality and use uniform comparability. Along a sequence at infinity the bound tends to zero because V(0) is finite. Stokes, with these terminal slices, gives

    0 ≤ V(s) ≤ C(−V′(s)),    V(s) ≤ V(0) exp(−s/C).

The constants are uniform in H. The fixed β_F is bounded in the flat cylinders by §4.1 and smooth on the compact core. Cauchy–Schwarz on successive unit bands now bounds the absolute integral of η ∧ β_F by C‖γ_H‖₂ times a convergent geometric series, plus the same type of bound on the compact part. Equation (5) gives the uniform bound, including the case η = 0. This is where control of the singular angular term of the fixed page is needed.

### 5.4. The converse and the use of compactness

For finitely many (B,y) with (G), choose one solution representative per pair. Section 5.3 gives item 2 of B. Conversely suppose first only (C) and bounded G. There are no long essential nonperipheral annuli by A. The original punctured domains are stable since g ≥ 1 and there is a puncture. The collar description and Deligne–Mumford compactness [DF, §2.1] exclude any original nodal degeneration. Circles that become essential only after inserting extra marks for bubbling are null or peripheral on the original surfaces, so both harmonic periods around them vanish, even after multiplication by the n-th collar modulus, however large. In particular the required pinching bounds hold.

Pass to a fixed topological type and binding, using §2. The fixed target and J satisfy the nondegeneracy and compatibility requirements of [DF]. The topological type gives A1, and the energy and harmonic bounds give A2 there. Thus [DF, Theorem 2] gives the stratified broken building convergence of its Definition 18. This step uses the published compactness theorem. We do not infer a uniform estimate on a twisted cylinder solely from bounded ordinary periods.

By Definition 18(5) the M maps, on a common compact surface with boundary after insertion of the neck cylinders, converge uniformly. They represent the original relative page classes in H₂(M,B,ℤ), since they are obtained by reparametrization with the boundary circles mapped to B. Equivalently one can truncate just inside the boundary in fixed disjoint tubes of B and use the deformation retraction of those tubes onto B. Uniformly close maps are homotopic as maps of pairs by short geodesics for an auxiliary metric making B totally geodesic. Hence their relative classes and intersection classes eventually agree. If infinitely many pairs occurred, applying this to a subsequence of pairwise distinct pairs gives a contradiction. This proves item 2 implies item 1 even under (C). Item 3 implies item 2 directly.

Finally, two intersection classes for the same oriented B agree on all meridians. Their difference descends to H¹(M, ℤ), since filling the meridians kills precisely their normal closure on fundamental groups. If H¹(M, ℝ) vanishes this difference is zero. This proves the stated corollary.

There is a further finiteness test when H¹(M, ℝ) is nonzero. For each possible binding B suppose the images of a finite set of nonbinding closed Reeb orbits positively span

    H₁(M, ℝ) / span{[B_i]}.

Here positive span means that their nonnegative cone is the entire quotient. Then the pairs are finite for these pages as well. To see this fix B, a reference class y₀ and unitary frames at the orbits B_i. Put d = y − y₀, viewed on M. On the i-th small torus a page longitude winds w_i times in the frame, so d([B_i]) = w_i⁰ − w_i, using the meridian of degree +1. By the eigenfunction ODE in §4.1 the angular velocity of e is bounded above by ‖D(t)‖ because μ < 0. Hence w_i is bounded above. Since ∑[B_i] = 0, the lower bounds on all d([B_i]) also give upper bounds. On each of the indicated nonbinding orbits c we have d([c]) ≥ −y₀([c]) by positivity of crossings. If the differences were unbounded, normalize them in real cohomology and take a unit limit. It would annihilate the binding and be nonnegative on a positive spanning set of the quotient, impossible. The integral lattice is discrete, proving finiteness. We make no claim that this spanning condition is automatic.

## 6. What is visible on an uncontrolled neck

### 6.1. Pointed smooth limits

Take any sequence of collars in A. In the middle half one can find subcylinders of lengths tending to infinity with ∫u*dλ tending to zero. For example split it into about √L equal pieces and choose a least-area piece. The same construction works inside any further long subcollar.

We give the local compactness argument used on these pieces. In fixed flat disks on which the perturbations have bounded coefficients on slightly larger disks, all their derivatives on smaller disks are bounded by harmonicity. If transverse area tends to zero, the gradients of (a,u) stay bounded on smaller disks. Otherwise maximize the gradient times the distance to the disk boundary and dilate about that point by the inverse gradient. On disks of radii tending to infinity the new gradient is bounded by two and is one at the center. The pulled-back harmonic forms tend smoothly to zero locally. Translate a at the center. Smooth local subsequential convergence follows from ordinary interior elliptic estimates. More explicitly, on sufficiently small disks the gradient bound keeps the images in fixed coordinate charts up to the height translations. Add a local primitive of γ, normalized at the center, to a. For this usual holomorphic map v, differentiating v_t = J̃(v)v_s gives a Laplace equation with smooth coefficients quadratic in first derivatives, since J̃² = −1. Interior W²,ᵖ estimates for p > 2, Sobolev embedding and bootstrapping give all higher bounds. The horizontal area of the limit is zero. Its height is harmonic with bounded derivative on the plane, hence affine. Estimate (2) passes to relatively compact subsets in open height strips, by smooth convergence and exhaustion, and is translation invariant. A nonconstant affine function gives infinite gradient energy on a strip of positive width. Thus the height is constant, and the equation with zero perturbation forces a constant map, contradicting the central gradient. This argument also applies on expanding disks with locally bounded harmonic data.

Pass to the middle half of the chosen small-area pieces. There are two cases after extraction.

- If the supremum of |γ| there stays bounded, translate the cylinder centers to zero, subtract the central heights, and use the preceding estimates. The same estimates at arbitrary points a unit distance inside give a global gradient bound on the infinite cylinder limit, since otherwise the disk contradiction applies to moving points. A bounded harmonic form on the full flat cylinder is constant by lifting its coefficients to the plane. The zero transverse area makes a harmonic with bounded gradient, hence affine and periodic in t. We obtain

      γ∞ = −Q ds + P dt,    a∞ = b s,
      u∞(s,t) = Φ_{−Ps + (b−Q)t}(q).

  The constants P and Q here are limits of the ordinary periods, by convergence on a circle. The central circles converge to t ↦ Φ_{(b−Q)t}q. The topological argument of §3 shows that b−Q is nonzero, the orbit is simple, outside B and disjoint from each sufficiently late page. In particular this case cannot occur under (C).

- If the supremum tends to infinity, choose a flat disk of radius 1/4 centered at a point of large norm there. Maximize |γ| times distance to its disk boundary. At the maximizing point let m be the norm. Pull back by translation and dilation by 1/m. The new disks have radii tending to infinity on which |γ| ≤ 2, with norm one at the origin. Harmonic estimates and Liouville give a constant limiting one-form of norm one. Apply the preceding disk argument to obtain a smooth whole-plane limit after translating height. By applying the same disk bound at moving points its gradient is bounded. Again the height is constant by (2). Rotating the plane so the limiting form is dx and centering the height yields

      γ∞ = dx,    a∞ = 0,    u∞(x,y) = Φ_y(q).

  This describes the map with the perturbation kept at unit size. The trajectory need not be claimed nonperiodic. In particular the Hausdorff limit of the images of the closed collars, whenever taken along this subsequence, contains the closure of the entire trajectory. For any fixed time this follows from pointed convergence, and the limit set is closed.

The zero-area observation that the image lies on a single Reeb trajectory is also [Oh, Lemma 8.2]. Here the limiting maps meet its equations because π du vanishes and d(β ∘ j) = 0 passes to smooth limits. The proof above derives the affine parameters using the original height energy. The new restriction on the cylindrical case comes from §2. Local convergence on a plane does not identify a unique trajectory along a whole neck.

### 6.2. A probability carried by the harmonic energy

Here assume (C) and G → ∞. We detail the estimate on the full surface, including all thin regions. Use the thick and thin decomposition of [DF, §2.1] with the original punctures. After passing to fixed type and a Deligne–Mumford subsequence the thin regions consist of boundedly many cusps and finite collars. Write L_i for the lengths of the long collars in flat coordinates of circumference one. The remaining compact parts, including fixed-width seams, have uniformly bounded covers by conformal disks with a larger concentric chart available. To see this, take the thin cutoff below the universal threshold and away from limiting positive geodesic lengths divided by two. Off the degenerating collars and standard cusps the injectivity radii are bounded below. Hyperbolic disks there have a fixed conformal model, and a maximal separated net has bounded size by the area bound. The first or last unit near a seam may also be covered from the collar side using a slightly smaller thin cutoff and charts of fixed size. Equivalently the standard collar metric about a geodesic of length ℓ is dρ² + ℓ² cosh²ρ dt². Along a flat unit with ds = dρ/(ℓ cosh ρ) next to a fixed thin boundary the circumference stays bounded below, since |d(1/(ℓ cosh ρ))/ds| ≤ 1. The cusp has the same bound in its flat coordinate.

The disk estimate in §3 bounds ∫|da| in each fixed chart. The harmonic mean-value estimate bounds sup|γ| on a smaller disk by a constant times its L² norm on the larger disk. On each finite long cylinder use unit bands with bounded overlap of their enlargements and the same estimates. Cauchy–Schwarz in the sum costs a factor at most C√(1 + ∑L_i). On a cusp the harmonic form extends over the puncture. Its constant and growing Fourier modes vanish by finite L² norm. The norm on the band [k,k+1] is at most exp(−2πk) times its norm on the whole cusp by orthogonality. Thus the cusp sum costs only a fixed constant. In these estimates the product of lengths of two one-forms times area is conformally invariant. We conclude

    ∫ |da| |γ| ≤ C G √(1 + ∑L_i) = o(G²).                            (6)

The last step uses (1) for every long finite collar and bounded topology. It also holds if there is no long collar.

For any smooth real function w on M, integrate d(w ∘ u) ∧ γ. This integral vanishes by Stokes, since w is bounded and γ extends over the punctures. Split du into Rβ and π du. The transverse term has absolute integral ≤ ‖dw‖∞ √(2A) G. Since β = −(da + γ) ∘ j, (6) gives

    |∫ (Rw ∘ u) γ ∘ j ∧ γ| ≤ ‖dw‖∞ √(2A) G + ‖Rw‖∞ ∫ |da| |γ| = o(G²).

Therefore any weak limiting probability ν satisfies ∫ Rw dν = 0. Testing w ∘ Φ_v and differentiating in v proves flow invariance. Weak subsequential limits exist since M is compact. The subsequence choices in (6) can be made inside any weakly convergent subsequence. Earlier constructions of invariant measures and invariant sets from ordinary holomorphic curves include [Pr] and [CGP]. Here the normalization is by harmonic energy and the neck error is controlled by (1).

## 7. Remaining question

Bounded genus alone has not been shown here to give finitely many intersection classes in general. For global sections, B reduces possible failure exactly to infinitely many classes at bounded topology and action. For an individual embedded fiber that misses some closed orbit, A leaves the possibility of a neck around such an orbit. The comparison theorem still holds, but the bounded flight-time graph argument needs a global section. Neither the existence of a counterexample in these remaining regimes nor the full matching data for arbitrary unbounded perturbations is established.
