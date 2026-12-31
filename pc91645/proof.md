# Periodic multipliers of planar outer billiards

**Partial result for [PC-91645](https://openrsi.foundation/openrsi-physics/commons/p/PC-091645/).** All tables are compact, strictly convex planar bodies with C² boundary of everywhere positive curvature. Use the topology of the support function. Put

```
Sʳ = {h in Cʳ(R / 2πZ) with h + h″ > 0},   2 ≤ r ≤ ∞,
```

where r is an integer or infinity. Use the usual seminorms in the smooth case. A positive hyperbolic orbit has return trace greater than 2. An elliptic orbit has trace strictly between −2 and 2. Both have no multiplier +1. Only least periods are used unless an iterate is explicitly specified.

## Results

**Theorem A (local, deterministic).** Every ellipse has an S⁵ neighborhood in which every nonellipse has both a positive hyperbolic orbit and an elliptic orbit of the same least period. There is no symmetry hypothesis and no fixed upper bound on the period is assumed.

The following quantitative form also treats C² tables. After an orientation-preserving affine change, suppose the support is

```
h = 1 + f + e,       f ≠ 0,       f̂(m) = 0 for |m| ≤ 2,
δ = ‖f‖C⁵,           M = max over m ≥ 3 of m⁴ |f̂(m)|,
q any maximizer,     ‖e‖C² ≤ c M / q².
```

For absolute constants c > 0 and δ₀ > 0, if δ ≤ δ₀, both orbits exist with least period q. The error e can have arbitrary Fourier support and only needs two continuous derivatives. Fourier coefficients use normalized angular measure. Cʳ norms use the maximum of the sup norms through order r.

**A second, purely C² range.** There is an absolute b₀ > 0 such that for any q ≥ 3 and any phase φ the same pair of orbits of least period q exists if, in affine coordinates,

```
h(t) = 1 + (b/q²) cos(qt+φ) + e(t),
0 < |b| ≤ b₀,     ‖e‖C² ≤ b₀ |b|,     q ‖e‖C¹ ≤ b₀.
```

The curvature-radius oscillation of the main mode has amplitude |b|(1−1/q²). It need not tend to zero as q grows. This range requires no C⁵ bound on any part of the table.

**Theorem B (global, generic).** For a residual subset of each Sʳ, including S², the following hold simultaneously.

1. Within and across distinct primitive orbits all contacts are distinct. Each orbit is counted once up to cyclic shift, for one fixed orientation.
2. The return traces of every finite list of distinct primitive orbits are algebraically independent over the rationals. In particular no multiplier of any periodic orbit is a root of unity.
3. For every reduced 0 < p/q < 1/2 there is a positive hyperbolic orbit of least period q winding p times in the direction of travel.

There is also a measure statement at **every** C² base table. Add a random real Fourier series with independent coefficients (constant, cosines and sines) uniform on symmetric intervals of positive half-widths decaying faster than every power. Almost surely the same conclusions hold whenever the perturbed table lies in S². The intervals may all be made small enough to preserve strict positive curvature. For lists of total length ≤ N, Lebesgue almost every perturbation in the trigonometric polynomials of degree ⌈(3N−1)/2⌉ suffices, within S².

Thus the existence requested by PC-91645 even holds on a C²-open dense set, by persistence of a positive hyperbolic triangle. Theorem B proves Conjecture 5.15 of [Baracco et al., §5.3](https://arxiv.org/html/2612.25586v1#S5.SS3) and, using their Proposition 5.11 in the smooth case, also implies Conjecture 5.16 on separation of the two attractors for all sufficiently weak dissipation. Neither theorem rules out a nongeneric C² counterexample to Conjecture 5.14 outside the deterministic range.

## 1. Orbit equations and the sign of the trace

We compute with the body on the **left**, hence with the inverse of the map in the question. The least periods agree. Write n(a) = (cos a, sin a), τ(a) = n′(a), X(a) = h(a)n(a) + h′(a)τ(a). Then X′ = (h+h″)τ. This parametrization uses the outward normal and the inverse Gauss map. Conversely the stated positivity gives a strictly convex curve, C² in arclength since its unit tangent is τ and da/ds = 1/(h+h″). Indeed each scalar product with a fixed normal has a unique maximum at the corresponding angle by the formula for X′.

A step sends X(a) − sτ(a) to X(a) + sτ(a), s > 0. The two coordinate maps from (a,s) have the same nonzero Jacobian determinant (−s), so the step preserves area. Thus the trace of the inverse return equals the forward trace, and det(return − I) = 2 − trace. In particular trace −2 is allowed by PC-91645, though it implies degeneracy for the doubled period.

For a cyclic list of normal angles lift them with dᵢ = aᵢ₊₁ − aᵢ in (0,π) and a_q = a₀ + 2πp. Consecutive supports intersect at a vertex. On line i, the tangent coordinates of the next and previous vertices, based at hᵢ n(aᵢ), are Rᵢ and −Bᵢ where

```
hᵢ = h(aᵢ),    Rᵢ = (hᵢ₊₁ − hᵢ cos dᵢ) / sin dᵢ,
                Bᵢ = (hᵢ₋₁ − hᵢ cos dᵢ₋₁) / sin dᵢ₋₁.
```

Strict support gives −Bᵢ < h′(aᵢ) < Rᵢ by evaluating each neighboring support inequality at X(aᵢ). Conversely successive contacts of an actual orbit have these gaps, since the signed sine must be positive by the forward intersection inequality. No gap can equal 0 or π. Hence q ≥ 3. An orbit is exactly a configuration satisfying

```
2h′(aᵢ) = Rᵢ − Bᵢ,       sᵢ = (Rᵢ + Bᵢ)/2 > 0.                 (1)
```

Use the signed area action G, including for winding polygons. Bo Chen gives the area reduction at a fixed rational rotation in [PC-12481, #8856, §§1–2](https://github.com/bochencs/pc12481-outer-billiard-coexisting-rational-curves/blob/831b69975e86dc60e15e8da0ef5696f36ea647f6/PROOF.md). We give the formulas needed for uniform estimates and the multiplier signs.

```
G = Σᵢ L(hᵢ,hᵢ₊₁,dᵢ),
L(x,y,d) = (x+y)² tan(d/2)/4 − (x−y)² cot(d/2)/4
         = [2xy − (x²+y²) cos d] / (2 sin d).
```

With heights fixed, L_d = (hᵢ² + Rᵢ²)/2 = (hᵢ₊₁² + Bᵢ₊₁²)/2. The height derivative of G at i is Rᵢ+Bᵢ. Consequently

```
G_{aᵢ} = (Rᵢ+Bᵢ) [h′(aᵢ) − (Rᵢ−Bᵢ)/2].
```

At a critical point the Hessian H in the q angle variables has diagonal cᵢ and neighbor entries −bᵢ between i and i+1, with

```
bᵢ = sᵢ sᵢ₊₁ / sin dᵢ > 0,     cᵢ = 2sᵢ (hᵢ+h″(aᵢ)) − sᵢ² (cot dᵢ₋₁ + cot dᵢ).       (2)
```

Indeed ∂Rᵢ/∂aᵢ₊₁ = (h′(aᵢ₊₁)+Bᵢ₊₁)/sin dᵢ = sᵢ₊₁/sin dᵢ. For the diagonal, ∂Rᵢ/∂aᵢ = −hᵢ + sᵢ cot dᵢ and ∂Bᵢ/∂aᵢ = hᵢ − sᵢ cot dᵢ₋₁. Equations (1) linearize to

```
−bᵢ₋₁ vᵢ₋₁ + cᵢ vᵢ − bᵢ vᵢ₊₁ = 0.
```

This recurrence propagates the actual derivative in consecutive-angle coordinates. The intersection of two consecutive tangents is a local coordinate map with invertible differential, since the two line equations have independent normals and their angle derivatives at the vertex have absolute values sᵢ and sᵢ₊₁. The next contact solves (1) locally by bᵢ > 0. After q steps the coordinate changes agree by periodicity.

Let H(z) use the boundary condition vᵢ₊q = z vᵢ for nonzero complex z. Only the two oriented full cycles contribute unmatched powers of z in the determinant expansion, each with coefficient −∏ bᵢ. For an eigenvalue z of the return, H(z) has a kernel and z + 1/z equals the trace. Thus

```
det H(z) = det H + (2 − z − 1/z) ∏ bᵢ,
trace − 2 = det H / ∏ bᵢ,        trace + 2 = det H(−1) / ∏ bᵢ.          (3)
```

The first identity holds for every z ≠ 0. These formulas include q = 3. They distinguish a positive definite H from an index-one H with positive definite antiperiodic Hessian.

## 2. A reduction uniform in the denominator

For each q ≥ 3 choose p = (q−1)/2 for q odd, q/2−1 for 4 dividing q, and q/2−2 otherwise. In the last case q/2 is odd and ≥ 3. In all cases p is positive and coprime to q. Put

```
α = 2πp/q,    λ = π(q−2p) in {π,2π,4π},     π/3 ≤ α = π − λ/q < π,
aᵢ = t + iα + uᵢ,       mean u = 0,      (Du)ᵢ = q(uᵢ₊₁ − uᵢ).
```

Use normalized averages and norms on q entries. Set F(t,u;h) = G/q². It is the **mean** of

```
A_q(w) (x+y)²/4 − B_q(w) (x−y)²/4,
A_q(w) = cot((λ−w)/(2q))/q,    B_q(w) = tan((λ−w)/(2q))/q,
w = (Du)ᵢ,    x = h(aᵢ),       y = h(aᵢ₊₁).
```

For |w| ≤ 1/2 all gaps lie in (0,π). The coefficients and their derivatives through order four are uniformly bounded. Indeed (λ−w)/(2q) lies in (0,π/2) uniformly away from π/2 and the apparent singularity of A_q at 1/q = 0 is removable. Both A_q(0) and κ_q = A_q″(0) have uniform positive lower bounds by the limit 2/(λ−w), compactness and strict positivity for finite q.

Here and below constants in O(·) and C are independent of q,t. Let g = h−1, η = ‖g‖C². For sufficiently small η the following statements hold.

- There is a unique solution u(t) in a fixed small ball ‖Du‖∞ ≤ ρ of the zero-mean stationarity equation F_u = 0. It is C¹, with ‖Du‖∞ ≤ C ‖g‖C¹ and ‖Du′‖∞ ≤ Cη. Primes here are t derivatives.
- The second variation at this solution in zero-mean directions v is bounded below by a fixed positive multiple of mean |Dv|². The same bound holds for the second variation with **antiperiodic** variations v_q = −v₀, with the last edge using that sign.
- W_h(t) = F(t,u(t);h) is C² and 2π/q-periodic. At a critical point of W_h, the full equations (1) hold. A strictly positive W_h″ gives trace > 2 and a strictly negative W_h″ gives −2 < trace < 2.

**Uniform estimates.** On the zero-mean space use ‖v‖★ = ‖Dv‖∞. For a functional ℓ use the norm sup |ℓ(v)| over mean |Dv| ≤ 1. This choice of two norms is important. We have ‖v‖∞ ≤ mean |Dv| by summing differences. For antiperiodic variations, summing over q consecutive steps between vᵢ and −vᵢ gives the same bound. At g = 0, u = 0 the transverse Hessian is

```
J(v,y) = κ_q mean [(Dv)(Dy)].
```

It is uniformly invertible from the star norm to the indicated functional norm. In fact Dy ranges over all zero-mean arrays. Testing against q/2 times the difference of the coordinate vectors at a maximum and minimum of Dv bounds the functional norm from below by κ_q ‖Dv‖∞/2.

The edge formula gives ‖F_u(t,0)‖ ≤ C ‖g‖C¹ (the constant linear difference term sums to zero). On ‖Du‖∞ ≤ ρ it gives

```
|(F_uu − J)(v,y)| ≤ C(ρ + η) mean [(‖v‖∞ + |Dv|)(‖y‖∞ + |Dy|)].
```

Indeed each differential of an endpoint contributes h′ times its variation, a second contributes h″ times the product, and the coefficient arguments vary by Dv. At g = 0 only the term with A_q″ remains. The bound applies also to the twisted quadratic form because the last endpoint variations merely change sign. It proves both a small operator error in the chosen norms and coercivity by Cauchy–Schwarz. First fix ρ small, then η small. The map u ↦ u − J⁻¹ F_u is a contraction of the ball into itself with constant at most 1/2. This proves the size and uniqueness claims. The implicit function theorem and F_uu u′ = −F_ut give the derivative bound since a t derivative hits an endpoint and ‖F_ut‖ ≤ Cη.

Shifting t by α cyclically permutes the solution by uniqueness. Since the angle functions are 2π-periodic and p,q are coprime, W_h has period 2π/q. The t direction complements the zero-mean space. At stationarity the Hessian in these coordinates has Schur complement W_h″, obtained by differentiating W_h′ = F_t. Its other block is positive definite. At a full critical point the antiperiodic form is H(−1)/q², since only the mixed term on the closing edge changes sign. Equation (3) proves the trace assertions. Winding p and coprimality force least period q, since any repetition would divide both p and q.

## 3. Choosing a resonance without a genericity assumption

First take h = 1+f as in Theorem A. Write P_q f(t) = mean over i of f(t+iα). Since f is real and the low modes vanish, Fourier summation gives

```
‖f‖C² ≤ C M,      (‖f‖C³)² ≤ C δ M.
```

For the first estimate sum 2M times the series of m⁻². For the second, bound the derivative of f″ by a first difference with step √(M/δ) and a Taylor error bounded by the step times ‖f⁽⁴⁾‖∞. Also M ≤ δ by integration by parts. The maximum exists since m⁴ |f̂(m)| → 0, and M > 0 by Fourier uniqueness.

**Remainder estimate.** With W = W_{1+f}, define

```
E = W − A_q(0) − 2 A_q(0) P_q f.
```

For every q in Section 2, using the same M, we have

```
‖E⁽⁴⁾‖∞ ≤ C δ M,     ‖E″‖∞ ≤ C δ M/q²,     ‖E′‖∞ ≤ C δ M/q³.        (4)
```

To see the first estimate put X = (t,u(t)), V = (1,u′), U = (0,u″). In this paragraph superscripts on F denote full differentials in (t,u) at X. For any zero-mean y, Y = (0,y), stationarity and its derivatives give

```
F⁽¹⁾[Y] = 0,      F⁽²⁾[V,Y] = 0,
F⁽²⁾[U,Y] = −F⁽³⁾[V,V,Y].
```

The differentiability follows from the finite-dimensional implicit function theorem. Now ‖Du‖∞ and ‖Du′‖∞ are O(M). The last right-hand side is bounded by C ‖f‖C³ mean |Dy|. In fact each term differentiating h at least once has such a factor and the term differentiating only a gap carries two Du′ factors. Uniform invertibility gives ‖Du″‖∞ ≤ C ‖f‖C³. Differentiate W twice and then twice more, using the three identities above.

```
W″ = F⁽²⁾[V,V],      W‴ = F⁽³⁾[V,V,V],
W⁽⁴⁾ = F⁽⁴⁾[V,V,V,V] − 3 F⁽²⁾[U,U].
```

The last quadratic term is O(δ M). To expand the fourth differential take a straight step along V in each edge. Derivatives of w contribute Du′ and endpoint derivatives of order j ≥ 1 contribute f⁽ʲ⁾(aᵢ)(1+uᵢ′)ʲ or its neighbor. If all four derivatives hit w the bound is O(M⁴). If at least one hits w and at least one hits a height the bound is O(Mδ). If both heights are differentiated the orders split as 1+3 or 2+2 and give O(Mδ) again. The only remaining terms put four derivatives on one height. Replacing the other height by 1, w by 0, and the velocity by 1 costs O(Mδ). Replacing f⁽⁴⁾(aᵢ) by f⁽⁴⁾(t+iα) costs at most δ ‖u‖∞. The surviving linear term after averaging is exactly 2 A_q(0) P_q f⁽⁴⁾. This proves the first inequality. Every positive-order derivative in (4) has zero mean on the period 2π/q. Repeated integration from a zero of each derivative proves the other two. In particular, no uncontrolled constant depending on the resonant denominator enters (4).

**Rough perturbations.** Adding e with ε = ‖e‖C² sufficiently small changes W″ by at most Cε, uniformly in q. Indeed at the same u the forcing F_u changes by O(ε) in the functional norm. Contraction gives a change O(ε) in u in the star norm. At the two resulting configurations all second differential coefficients differ by O(ε), since the unperturbed h has bounded C³ norm and the new jet differs from that smooth jet at the same argument by at most ε. This comparison needs no derivative of e″. The linear equation for u′ in Section 2 now gives a change O(ε) in u′. Apply the formula for W″. Periodicity bounds the change in W′ by 2πCε/q.

**Two simple critical points.** Fix the maximizing q and set θ = qt + arg f̂(q), K = 4 A_q(0)|f̂(q)|. The first harmonic of 2A_q(0) P_q f is K cos θ. In its t derivatives of order one and two the remaining harmonics are bounded, respectively, by

```
K q   Σ_{k≥2} k⁻³ ≤ K q /4,
K q²  Σ_{k≥2} k⁻² ≤ 3 K q²/4.
```

These follow from |f̂(kq)| ≤ |f̂(q)|/k⁴ and the integral bound after the term k = 2. By (4) and the rough perturbation estimate the additional errors divided by K q and K q² are at most C(δ+c), since K q² = 4 A_q(0) M/q². Choose the absolute thresholds so these ratios are below 1/20.

On each arc of angular radius π/6 around θ = 0 or π the second derivative has the sign of −cos θ, since √3/2 > 3/4 + 1/20. The first derivative has opposite signs at the endpoints by 1/2 > 1/4 + 1/20. Thus there is a strict nondegenerate maximum and a strict nondegenerate minimum. Section 2 gives one elliptic and one positive hyperbolic orbit.

Finally normalize a nearby ellipse to a disk. Orientation-preserving affine maps preserve tangent midpoints and conjugate the return derivatives. To remove modes 0,1,2 of the deviation from 1, vary a further symmetric linear map I+S and translation b near identity and zero. The support becomes

```
|(I+S)n| h(arg((I+S)n)) + b·n.
```

At the disk its differential in (S,b) is n·Sn + b·n, an isomorphism onto the five real low modes. Applying the implicit function theorem to those five coefficients gives the normalization for all sufficiently C⁵-close supports. The coefficient map is C¹, for example by differentiating the integral against each of the five smooth modes. The transformed support stays close in C⁵ by continuity of composition. A zero residual means precisely that the original body is an ellipse in this neighborhood (a nearby ellipse also admits such a normalizing symmetric map by taking its positive definite inverse shape factor). For a nonellipse take e = 0. This proves the first range of Theorem A.

**The purely C² range.** For g = h−1 write ω(r) for the modulus of continuity of g″ on the circle, ζ = ‖g‖C¹ and η = ‖g‖C². Section 2 also gives

    ‖W_h″ − 2 A_q(0) P_q g″‖∞ ≤ C [η² + ω(Cζ)].                         (5)

Indeed, use W_h″ = F⁽²⁾[V,V]. Terms with two gap derivatives carry two Du′ factors. Those with a gap derivative and a height derivative have a Du′ factor and a g′ factor. Two first derivatives of heights are likewise O(η²). In the remaining terms one height takes both derivatives. Replacing the other height and velocities by 1 and w by 0 costs O(η²). Evaluating g″ on the unshifted grid instead costs at most ω(Cζ), by the sharper bound on u itself.

For the second range, η ≤ (1+b₀)|b|, qζ ≤ |b|+b₀ and ω(Cζ) ≤ |b| q Cζ + 2b₀|b|. Also P_q preserves the chosen cosine and ‖P_q e″‖∞ ≤ b₀|b|. Consequently W_h″ differs from −2 A_q(0) b cos(qt+φ) by at most C b₀|b|. Integration over a period gives an error at most 2π C b₀|b|/q in the first derivative relative to −2 A_q(0)(b/q) sin(qt+φ). Taking b₀ small enough, the same two arcs give strict extrema of opposite second-derivative signs. This completes Theorem A.

## 4. Eliminating repeated contacts at C² regularity

We prove Theorem B directly in finite-dimensional families. Fix h₀ in S², a length budget N ≥ 3, and let h = h₀ + P with P a real trigonometric polynomial of degree ≤ m = ⌈(3N−1)/2⌉. The same proof works for any C² function h₀ provided we restrict h to S². Write d = 2m+1 for the parameter dimension.

For any l ≤ N distinct angles the values, first derivatives and second derivatives of P at those angles are independent linear coordinates, completable locally by d−3l more linear coordinates. To verify rank, complexify, multiply by exp(ima) and use polynomials in z = exp(ia) of degree ≤ 2m. Vanishing through order two is divisibility by the product of the l factors (z−zⱼ)³, of degree 3l. Rank is therefore 3l, also over the reals. Local completions can be chosen smooth in the angles by choosing an invertible minor.

Take a list of distinct primitive orbits of total length ≤ N, retaining their cyclic order and marking the coincidences among all contact angles. There are finitely many combinatorial patterns. For one pattern write θ₁,…,θ_l for its distinct angles and xⱼ = h(θⱼ). For a visit to j with predecessor k and successor r, (1) reads

```
2 h′(θⱼ) = C(j,k) + C(j,r),
C(j,k) = [x_k − xⱼ cos(θ_k−θⱼ)] / sin(θ_k−θⱼ).                   (6)
```

The sine is negative for predecessors and positive for successors. If j is visited twice, its predecessors must be different, since the same preceding line would give the same intersection point and hence the same pointed orbit. The same holds for successors by invertibility. A predecessor cannot be a successor at the same contact because of the signs. Thus the two pairs of neighbors are disjoint.

For each j keep one equation (6) and use it to specify the first derivative. A repeated visit imposes at least one more independent scalar equation, the difference of the two right sides at that contact. It is linear in the heights and has nonzero coefficient at the first predecessor. Solve for that height, disregarding any other extra equations. The perturbations realizing this pattern are contained in the image of a C¹ map with parameters

```
l angles,   l−1 remaining heights,   l second derivatives of P,
d−3l complementary coordinates.
```

Indeed recover P and P′ at each θⱼ by subtracting h₀ and h₀′ from the prescribed data. Both subtractions are C¹ in the angles. **Only the second derivatives of P are used as coordinates**, so this map never differentiates h₀″. The parameter count is d−1. Its projection to polynomial coefficients has Lebesgue measure zero, by local Lipschitz continuity and a countable cover by compact coordinate boxes. This rules out repetitions within a primitive orbit and coincidences across distinct orbits. The count uses primitive orbits, since an iterate repeating the very same pointed orbit would give no additional equation.

## 5. Multipliers on the remaining configurations

With no repetitions, the preceding parametrization has dimension d, using all l heights. A first jet here consists of the value and first derivative, and a second jet includes the second derivative as well. Fix the angles, heights and complementary coordinates. Vary the l free second derivatives of P. For every orbit the numbers bᵢ,sᵢ of (2) stay fixed and positive on the admissible data. By (2)–(3) its return trace is a polynomial in its own block of these free variables. Its top-degree term is

```
[(∏ 2sᵢ) / (∏ bᵢ)]  ∏ P″(aᵢ).
```

In particular it is nonconstant. Distinct orbits use disjoint blocks. Substitution of these polynomials into any nonzero rational polynomial in the traces leaves a nonzero polynomial. For example, the highest power in the first trace has strictly highest degree in the first block, and one then argues successively in the other blocks. Fixing the lower jets and requiring admissibility cannot enlarge the polynomial zero set. The zero set is null by elementary induction in the number of variables using the univariate root bound and Fubini.

Fubini again shows that the exceptional subset of the d-dimensional parameter charts is null. The data are Borel since h₀″ is continuous. The chart map to perturbation coefficients is C¹ as in Section 4 and locally Lipschitz maps in equal dimensions preserve null sets. Taking countable unions over charts and nonzero rational polynomials proves the finite-dimensional assertion. In particular a root of unity as a multiplier would make the trace algebraic, an excluded event. Nondegeneracy therefore holds also for all iterates.

Here are the category and probability details. For each fixed list of lengths, constrain the successive gaps to [1/j, π−1/j] and the distances between every pair of distinct orbit **vertices** in the list to be at least 1/j, counting each time slot once. These closed conditions on cyclic angle tuples on a compact torus ensure primitivity and distinctness. Require (1) and either a specified contact equality or a specified polynomial trace relation. Projection to the table is relatively closed in Sʳ by compactness and continuity of (1)–(3). All bad lists are covered as j varies over positive integers. Each such closed set has empty interior because the finite-dimensional null-set result allows arbitrarily small polynomial perturbations, also in any prescribed smooth neighborhood. This gives the residual claim. These same closed sets ensure measurability for the random series. Condition on frequencies above m, then use absolute continuity of the first d coefficients. The tail converges in every Cʳ norm by the decay assumption. A countable union over N proves the almost-sure statement.

## 6. Producing positive hyperbolic orbits

For each reduced 0 < p/q < 1/2 minimize G with gaps in [0,π], sum 2πp and starting angle on the circle. At a zero gap the edge extends with value zero, because

```
L(h(a),h(a+d),d) = [h(a)² − h′(a)²] d/2 + o(d).
```

As d tends to π the positive width h(a)+h(a+π) forces uniform divergence to +∞. Compactness and the equal-gap competitor give a minimizer with no gap π. If a zero gap precedes a positive gap, move the common middle angle slightly forward, keeping its two neighbors fixed. The right derivative of the short edge plus the derivative of the following edge is

```
(hᵢ² − h′(aᵢ)²)/2 + h′(aᵢ) Rᵢ − (hᵢ² + Rᵢ²)/2
= −(Rᵢ − h′(aᵢ))²/2 < 0.
```

This contradicts minimality. Thus all gaps are interior and (1) holds. The period is primitive by coprimality. At this minimum H is positive semidefinite. On the set from Sections 4–5, (3) excludes singularity, so H is positive definite and the return trace is greater than 2. This proves Theorem B. In particular for q = 3 the orbit persists in S² by the implicit function theorem on the gradient of G. The finite-dimensional equations and their angle derivatives depend continuously on the table in S².

An ellipse has no such orbit. On a disk the map restricts on each exterior concentric circle to a rotation, so a periodic point has tangential multiplier +1. Affine conjugacy gives the same result for ellipses. The general converse for a single arbitrary C² table remains open here.

## 7. Checks on the limits of the claim

For an isolated yet degenerate orbit consider h(a) = 1 + (1−cos(4a))²/256. It has positive curvature radius since |h″| ≤ 96/256. At the four axial contacts the values and first two derivatives equal the disk data. The axis-aligned square therefore has trace 2. Locally the transverse Hessian at this square is the positive disk Hessian on zero-mean arrays. By fourfold symmetry u = 0 solves the projected equations for all nearby phases and by the implicit function theorem it is the unique nearby solution. The remaining equation is h′(t) = 0, isolated at t = 0. This noncircular fourfold-symmetric table is a nonellipse. The example only concerns this particular orbit.

To see the importance of the least period, take

```
g(a) = cos a (1+cos a)/2 = (1+2 cos a+cos(2a))/4,
F(a) = (1−cos(4a)) g(a)/16,     h(a) = 1 + t F(a),     |t| ≤ 1/2.
```

The Fourier expression bounds |g|, |g′| and |g″| by 1, 1 and 3/2 respectively. The product rule gives |F| ≤ 1/8 and |F″| ≤ 1 + 1/2 + 3/16. In particular h+h″ ≥ 3/32. At the angles 0, π/2, π, 3π/2 both F and F′ vanish and F″ equals g, with values 1,0,0,0. The same square remains, now with radii 1+t,1,1,1. In (2) each bᵢ equals one and only the first diagonal entry changes, by 2t. Its cofactor is the determinant of the three-by-three tridiagonal matrix with diagonal 2 and adjacent entries −1, namely 4. The disk Hessian is singular, so (3) gives trace 2+8t. For t = −1/2 this is −2, so the primitive orbit passes the requested test despite being nonhyperbolic and failing the test at twice the period.

As a negative control, replacing g by ((1+cos a)/2)² gives 1/4 at both side axes. For t = −1/2 the four radii then become 1/2,7/8,1,7/8 and the trace is −19/8. That variant does not give the claimed resonance. The verifier derives both sets of radii by differentiating the support polynomials in cos a.
