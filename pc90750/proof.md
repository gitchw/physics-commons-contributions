# A pressure and orientational jump for three-component Lebwohl–Lasher directors in dimensions at least 30

## 1. Statement and comparison

Use the free boxes of [PC-90750](https://openrsi.foundation/openrsi-physics/commons/p/PC-090750/) in dimension d. The spins are uniform unit vectors in three real dimensions before interaction, and the interaction in the exponent is β P₂(s·t) per unordered nearest-neighbour bond, with P₂(u) = (3u²−1)/2. Write ψ for the limiting log partition function per site. Let Q(s) = ssᵀ − Id/3 and let λ⋆ be the supremum of the largest eigenvalue of E Q₀ over translation-invariant Gibbs states, as in the problem.

**Theorem.** For every integer d ≥ 30 there is a βₜ in (0,∞) with

    ψ′(βₜ+) − ψ′(βₜ−) ≥ 3d · 0.003,
    λ⋆(β) ≤ 0.128   for 0 ≤ β < βₜ,
    λ⋆(β) ≥ 0.150   for β > βₜ.

This addresses a range of Beyond (b) and gives the analogue of Beyond (a) in that range. Dimensions 3–29 remain unresolved here. There is no claim of uniqueness of singularities or of exact isotropy below βₜ.

[Biskup and Chayes](https://arxiv.org/pdf/math/0207242), Section 2.3 and Theorem 2.6, establish the qualitative high-dimensional result. We use their tensor normalization and the idea of removing the zero Fourier mode. [Kuang, PCR-9099](https://openrsi.foundation/openrsi-physics/commons/r/PCR-9099/), [fixed manuscript](https://github.com/fykuang02/open-problem/blob/386087aaff67bfdc9f9c00e258f3c895348abee5/problems/PC-90750/README.md), proves an energy jump greater than 3d · 0.0007 for d ≥ 192. We retain its conditional trial family, including its two field values, and its use of relative entropy. We replace the two-sublattice **upper** estimate with a directed entropy estimate using exponential Gaussian domination. Its adjustable parameter controls energy jointly with order. We also give a graph version of the single-site field comparison, select the maximal order at each coupling, and evaluate a polynomial lower bound for the trials that retains the full leading covariance contraction. All required estimates are derived below.

## 2. Fields and the order selected by a torus

Use the space of real symmetric traceless 3-by-3 matrices with Frobenius product A·B = tr(AB). Then |Q|² = 2/3 and P₂(s·t) = 3Q(s)·Q(t)/2. Put J = 3dβ. Write p(J,A) for the limiting pressure with exponent

    J/(2d) ∑_{bonds xy} Qₓ·Qᵧ + ∑ₓ A·Qₓ,

and p(J) = p(J,0) = ψ(J/(3d)). The pressure exists by box tiling. Indeed, removing interfaces of blocks of side b changes log Z per site by O(1/b), with a vanishing leftover fraction as the outer box grows. Periodic and free boxes differ by O(1/L) per site at side L. These estimates hold locally uniformly in the parameters. Pressures are convex and locally Lipschitz by boundedness.

Fix a unit axis u, write U = Q(u), B = 3U/2 and

    F(A) = log ∫ exp(A·Q) dσ,      G(x) = F(xB) = log ∫₀¹ exp(xP₂(t)) dt.

For every finite graph with nonnegative scalar bond couplings the partition function is maximized, among uniform fields of fixed norm, at A = xB with x = √(2/3) |A|. To see this, expand the bond exponentials in powers of (s·t)² after removing their constant factors. Expand the field factors in powers of sᵀAs. These expansions converge absolutely. At each vertex, integrate the spin coordinates by the Gaussian pairing formula divided by the positive radial moment of the same degree. This formula follows by differentiating exp(|v|²/2) for a standard normal and separating radius and direction. Each dot product identifies two coordinate indices. The pairings join all index lines into closed cycles, since each insertion of A also has two ends. A cycle with k insertions contributes tr(Aᵏ), with value 3 when k = 0. All remaining weights are nonnegative.

For fixed tr(A²), the largest absolute tr(A³) is attained at xB. Indeed, at a nonzero extremum under the trace and norm constraints the eigenvalues solve one quadratic by Lagrange multipliers, hence two are equal. Choose the sign giving positive cubic trace. The characteristic identity

    A³ = tr(A²) A/2 + tr(A³) Id/3

then gives |tr(Aᵏ)| ≤ tr((xB)ᵏ) by induction, starting at k = 0,1,2. The zero matrix is immediate. This proves the comparison term by term, including the one-site inequality F(A) ≤ G(x).

Take J > 0 fixed. At each positive t where f(t) = p(J,tB) is differentiable, the field gradient of p at tB exists and is f′(t) U. In fact the differentiable majorant f(√(2/3)|A|) touches p(J,A) there, so its gradient is the only possible field subgradient. On even tori the spatial average M of Q thus converges in probability to m = f′(t) U. For each coordinate, the exponential Markov inequality with a small positive or negative field increment gives exponential decay of either fixed deviation, by differentiability and convergence of pressures. Boundedness gives convergence in mean square too.

First take a subsequential local limit of even tori at such t, then take a further subsequential limit along differentiability points t decreasing to zero. Compactness gives both limits. They preserve the finite-set conditional equations by continuity and locality, and preserve translation and lattice symmetries. In the final state,

    m = E Q₀ = r U,     r = f′(0+) ∈ [0,1],
    e = (1/2) E Q₀·H₋ ∈ ∂p(J),     H₋ = (1/d) ∑ⱼ Q_{−eⱼ}.                 (1)

Here eⱼ are coordinate unit vectors. The slope assertion follows by passing the finite-torus tangent inequality in J through both limits. The nonnegative sign follows from convexity and the zero torus expectation at zero field.

This state realizes λ⋆ = 2r/3. For any translation-invariant Gibbs state at zero field, tilt a finite box by tB keeping its exterior fixed. Jensen's inequality bounds the log partition-function increment from below by the conditional expectation of the added field. Average over the exterior and divide by volume. Boundary errors vanish, giving f(t)−f(0) ≥ t B·E Q₀. The same argument applies to every axis by rotation. Taking the right derivative bounds the largest eigenvalue by 2r/3, attained in (1). At J = 0 the only Gibbs law is the product law.

## 3. A directed information estimate

### 3.1 Exponential domination

Write P for nearest-neighbour averaging and D = Id − P on a torus of even side L ≥ 4. The site inner product below is a sum. For every tensor field v with zero spatial sum, in any uniform field,

    E exp(⟨v,Q⟩) ≤ exp(⟨v,D⁻¹v⟩/(2J)).                                 (2)

The inverse is on zero-sum fields. Here is a proof to fix the constant and the exponential form. Up to a constant, the interaction is −J ⟨Q,DQ⟩/2 because |Q| is fixed. Replace Q by Q−a in this quadratic form alone. The resulting partition function is maximal for constant a. Indeed it is invariant under constant shifts of a and tends to zero on the zero-mean subspace as |a| grows, by connectedness and bounded spins. Choose a maximizer with the fewest bonds on which a differs. If a bond differs, bisect across it and the opposite parallel bond plane. Across the cut, each factor is the positive semidefinite kernel

    exp(−J |y−z|²/(4d)),     y = Qₓ−aₓ,   z = Qᵧ−aᵧ.

Positivity follows by factoring out the two squared norms and expanding the positive dot-product exponential in tensor powers. The product kernel is positive semidefinite as well. Reflect one half onto the other to identify boundary coordinates. The integral is the kernel pairing of the two half measures, with interior bonds and the uniform field included in each. Cauchy–Schwarz bounds its square by the product of the two integrals formed by reflecting each half against itself. Both reflected fields must therefore maximize. Reflect the half with fewer internal differing bonds. Crossing differences disappear and interior differences at most double those of the chosen half, contradicting minimality. This proves maximality at zero. Expanding the shift with a = D⁻¹v/J proves (2).

On the Fourier cube with normalized Lebesgue measure write

    P(k) = (1/d) ∑ⱼ cos kⱼ,       R(k) = (1/d) ∑ⱼ exp(−i kⱼ),
    2K₀ = ∫ |R(k)|²/(1−P(k)) dk.

At fixed differentiable t in Section 2 apply (2) to b·(H₋−M) for a constant tensor b. The Fourier sum omits zero. Its limit is the integral above, since near zero the summand is bounded by C|k|⁻² and the normalized sum there within radius ε is O(ε^{d−2}) by counting grid shells. For d ≥ 3 this vanishes with ε. Replace M by its deterministic limit using boundedness and concentration. Passing also to t ↓ 0 gives, in (1),

    E exp(b·(H₋−m)) ≤ exp(K₀ |b|²/J).                                    (3)

Thus we take the field limit only after handling the torus zero mode.

### 3.2 Entropy and energy

Let K ≥ K₀. For every real h and x ≥ 0 we claim

    p(J) ≤ J [(1−h)e + h r²/3 + h² K(1−r²)/6] − xr + G(x),             (4)
    r²/3 ≤ e ≤ r²/3 + 2K(1−r²)/3.                                     (5)

On the finite torus with field tB let Dvol be relative entropy per site against the product uniform law and D₁ the single-site cost. Reveal sites in lexicographic order on coordinates 0 to L−1. For each site with all coordinates positive, all d negative neighbours are in its past. The entropy chain rule and data processing give

    Dvol − D₁ ≥ (1−1/L)^d I(Q₀ ; H₋),

where I is mutual information. Indeed each conditional cost is its marginal cost plus mutual information with the past. The information cannot increase when the past and present are mapped to H₋ and Q₀, by conditional Jensen applied to the likelihood ratio. Writing m_L, e_L for the torus mean and energy slope, the product of its one-site marginals is a trial law. The elementary log partition inequality (nonnegativity of relative entropy against the Gibbs law) gives

    0 ≤ Dvol − D₁ ≤ J(e_L − |m_L|²/2).

The field contributions cancel. For the pressure use D₁ ≥ x B·m_L − G(x) and the exact identity p_L = Je_L + t B·m_L − Dvol.

In both comparisons the limiting information cost is bounded below as follows. For a continuous test V(q,y), mutual information is at least

    E V(Q₀,H₋) − E_q log E_y exp V(q,y),

where the second term uses the separate marginals. This follows by tilting the y marginal for each q. The right side passes to the two local limits by continuity on compact sets (the inner integrals converge uniformly in q). Use V(q,y) = (hJ/2)(q−m)·(y−m) with the final m. By (1), (3) and E|Q₀−m|² = 2(1−r²)/3, this gives the lower cost

    hJ(e−r²/3) − h²JK(1−r²)/6.

The pressure comparison yields (4). The product comparison gives the lower inequality in (5), and using h = 2 in that comparison gives its upper inequality. Only the local test expressions, not the entropies, need to converge.

### 3.3 The lattice coefficient

Put n = 2d, w = 1/n. For d ≥ 30 we use

    K = w + 2w² + (21/2)w³ + 9w⁴.                                     (6)

To prove K ≥ K₀ let I_d = ∫ P²/(1−P). Cross terms among different sines vanish by parity. By symmetry the denominator for even numerators can be replaced by 1−P². Expand the reciprocal as a positive series. In each moment, only even powers of each cosine survive. For each such power its integral times sin² is at most half its integral, by negative covariance of increasing and decreasing functions of cos². Thus

    2K₀ ≤ I_d + w(1+I_d).

In particular the directed coefficient has a smaller second-order upper term than the full neighbour coefficient I_d. To bound the latter, the power series of the exponential moment of a cosine is dominated coefficientwise by exp(t²/4), since the coefficients of t^{2j} are 1/(4ʲ(j!)²). Independence gives ∫P^{2k} ≤ (2k−1)!! wᵏ and ∫P² = w.

Also ∫(1−P²)⁻² ≤ 64. By convexity of y ↦ (1−y²)⁻² average over subsets of five coordinates, reducing to d = 5. By symmetry the bound there is at most twice the integral of (1−P)⁻². With R₅ the maximum of the five |kⱼ|/π, one has 1−P ≥ 2R₅²/5 and Pr(R₅ ≤ t) = t⁵ on [0,1]. This gives 2·25·5/4 < 64. After the first eleven terms of I_d = ∑_{k≥1} ∫P^{2k}, Cauchy–Schwarz bounds the remainder by 8√(47!!) w¹². At w ≤ 1/60 the terms starting at k = 3, including this remainder, total less than 18w³ (integer check in lattice()). Consequently I_d ≤ w+3w²+18w³, proving (6).

## 4. Lower bounds with a finite moment calculation

For x = 0 or 1.95 let νₓ be the single-site tilt by xB, rₓ = G′(x), mₓ = rₓ U and Dₓ = xrₓ−G(x). Use independent even sites of law νₓ and the exact conditional distribution on odd sites of an even torus. Odd sites are conditionally independent. Integrating them out and applying the log partition inequality on the even sites gives the convex lower function

    p(J) ≥ Tₓ(J) = [E F(JH) − Dₓ]/2,

where H is the average of n independent tensors with law induced by νₓ. Each odd site's conditional log integral appears once. This is the trial of [PCR-9099, Section 3](https://github.com/fykuang02/open-problem/blob/386087aaff67bfdc9f9c00e258f3c895348abee5/problems/PC-90750/README.md). We need a more accurate lower bound on its gain than a uniform Hessian comparison provides.

Let X = Q−mₓ under νₓ, independent of H. For a deterministic tensor b set

    P₅(b) = ∑_{k=2}^5 E_X (b·X)ᵏ/k!,       W(b) = P₅(b)−P₅(b)²/2.

The exponential dominates its Taylor polynomial through degree five for all real arguments. Also E_X exp(b·X) ≥ 1. If P₅ ≥ 0 use log(1+P₅) ≥ W, and if P₅ < 0 use W ≤ 0. With b = JH−xB, factoring out the trial tilt in F gives

    Tₓ(J) ≥ Lₓ(J) = J rₓ²/3 − Dₓ + E W(JH−xB)/2.                     (7)

In particular, at Jmₓ = xB, the first correction is w J² tr(Σ²)/4 with Σ the covariance of X. This follows by the quadratic term and independence. Higher terms are O(w²) there by centering. In fact for bounded J and drift Jmₓ−xB of size O(w), the difference Tₓ−Lₓ is O(w³). The logarithm of the centered exponential moment agrees with W through degree five at zero, since the series inside the logarithm starts with 1 plus terms of degree two. The difference on the bounded range of b is at most C|b|⁶ by Taylor's theorem. The sixth moment of the centered sample mean is O(n⁻³) because in every nonzero term at most three distinct indices occur. The drift preserves this order. This accuracy statement explains the gain from the moment calculation. The finite certificate uses (7) directly with the actual drift, without any asymptotic error estimate.

### 4.1 How to compute (7)

Choose the axis along coordinate 3. Represent X in coordinates

    (s₃²−μ₁, s₃s₁, s₃s₂, s₁²−s₂², s₁s₂),     μⱼ = E_{νₓ} s₃^{2j}.

The Frobenius metric in these coordinates is diagonal with entries (3/2,2,2,1/2,2). The drift Jmₓ−xB has only its first coordinate δ = 2Jrₓ/3−x. For nonnegative indices a,b,c the moment of s₁^{2a}s₂^{2b}s₃^{2c} is

    (2a)! (2b)! / [4^{a+b} a! b! (a+b)!] · ∑_{i=0}^{a+b} (−1)^i C(a+b,i) μ_{c+i}.

This is the circular average at fixed s₃ followed by binomial expansion. Odd coordinate powers integrate to zero. Thus all moments through degree ten in X are available using μ₀ through μ₁₀.

For multi-indices α let α! be the product of the individual factorials. In formal variables y put

    S(y) = ∑_{2≤|α|≤10} E X^α y^α / α!.

To get P₅, truncate S at degree five and multiply each variable by its metric entry. To integrate W, the exponential generating function of the ordinary components of JH−xB through degree ten is

    exp(δ y₁) [1+S(Jw y)]ⁿ.

Thus for each monomial b^α in W multiply the corresponding coefficient by α!. More explicitly, if ℓ powers come from the drift, k = |α|−ℓ and j distinct sites are used, the contribution to E b^α is

    α! δ^ℓ/ℓ! · [y^{α−ℓ e₁}] S(y)^j · Jᵏ w^{k−j} · [∏_{i=0}^{j−1}(1−iw)]/j!.

Here the final division by j! is applied once to the whole product. We have k ≥ 2j and j ≤ 5. This is a polynomial in w and J. The implementation in lower() contracts with W before accumulating the one-variable coefficients.

### 4.2 Secants of the true trial pressures

Integration by parts on [0,1] using t−t³ gives

    G′(y) = (3y/2) E_y [t²(1−t²)] ≤ 9y/35    (y ≥ 0).

Indeed expanding exp(3y t²/2) yields a weighted average of 2(2j+1)/[(2j+3)(2j+5)], at most 6/35 for integers j ≥ 0. Hence G(y) ≤ 9y²/70. By the field comparison of Section 2 and E|H|² = (2/3)[rₓ²+(1−rₓ²)w],

    Tₓ(J) ≤ (J²/35)[rₓ²+(1−rₓ²)w] − Dₓ/2.                               (8)

Define the comparison point J₀ = 6.81219 + 2.045/d. It is a device for comparing bounds and need not be the physical transition. By convexity and (8),

    T₀′(J₀) ≤ [T₀(3J₀/2)−T₀(J₀)]/(J₀/2)
             ≤ 9wJ₀/70 − 2L₀(J₀)/J₀.

For x = 1.95 the secant from 0, Jensen's inequality for F and the tangent to G at x give

    Tₓ′(J₀) ≥ E F(J₀H)/(2J₀)
             ≥ [G(x)+rₓ(2J₀rₓ/3−x)]/(2J₀) > 0.026.

The numerator exceeds 0.40 already at J = 6.8, and 6.8 < J₀ < 7. These estimates apply to the true convex functions. We use (7) only for values at J₀.

## 5. Simultaneous exclusion of order and energy

Define a = 0.013+K/3 and b = 0.016+K/3 with (6). For the state (1) we will show the dichotomy

    r < 0.192 and e < a,      or      r > 0.225 and e > b.               (9)

If r ≤ 0.192 but e ≥ a then (5) implies r² ≥ 0.039−K > 0.147². If r ≥ 0.225 but e ≤ b then r² ≤ 0.048+K < 0.260². All violations are therefore covered by the following rows. In a given row define

    s(r) = h r²/3 + (1−h)c + h² K(1−r²)/6.

| r interval | Extra condition | h | c | Cell width at most |
|---|---|---|---|---|
| [0.147, 0.192] | e ≥ a | 1.04 | a | 0.008 |
| [0.192, 0.225] | any e | 1 | K/3 | 0.004 |
| [0.225, 0.260] | e ≤ b | 0.9 | b | 0.005 |

The sign of 1−h in (4) makes p(J) ≤ J s(r)−yr+G(y) valid in each row for every y ≥ 0. Subdivide from the left at the indicated width and shorten the last cell as needed. Set y equal to 4.54 times the cell midpoint. The finite check proves throughout each cell

    9wJ₀/70 − 2L₀(J₀)/J₀ < s(r) < 0.026,
    Lₓ(J₀) − [J₀ s(r) − yr + G(y)] > 0.000030   for x = 0 and 1.95.    (10)

Indeed s increases with r since h > 0 and hK < 2. The second difference is concave in r, so both tests need only the two endpoints. For J ≤ J₀ the tangent to T₀ at J₀ lies strictly above the proposed pressure upper line by (10) and Section 4.2. For J ≥ J₀ the tangent to the trial with x = 1.95 does the same. This contradiction proves (9) for every J > 0.

### Details of the numerical proof

[check.py](check.py) uses integer endpoints scaled by 10³², rounding every operation outwards. All decimal inputs are rational. For 0 ≤ y ≤ 2, unnormalized moments before the common exp(−y/2) factor use

    ∑_{j=0}^{60} (3y/2)^j / [j! (2j+2i+1)]     (0 ≤ i ≤ 10).

The remainder is between zero and 2·3⁶¹/61! by the ratio bound. Normalize by the zeroth moment Z. For log Z, use v = (Z−1)/(Z+1), sum 2vᵏ/k for odd k through 179 and bound the tail by 2v¹⁸¹/[181(1−v²)]. Subtract y/2 for G(y).

Use z = 30/d in [0,1], w = z/60. All expressions in (10) are polynomials in z after multiplying the lower slope comparison by J₀ > 0. For a power polynomial with coefficients Aₖ through degree N, its Bernstein coefficients are

    Bⱼ = ∑_{k=0}^j Aₖ C(j,k)/C(N,k).

This identity follows by expanding each zᵏ against (z+1−z)^{N−k}. The basis C(N,j)zʲ(1−z)^{N−j} is nonnegative and sums to one. Hence a strictly positive lower endpoint for every Bⱼ suffices. There is no sampling in d. The respective counts of endpoint and trial comparisons are 24, 36 and 28. The smallest certified lower coefficients rounded down in millionths are 232, 31 and 232. See [check_output.txt](check_output.txt).

## 6. Passage to a jump

The energy e selected in (1) is a subgradient for each J. Thus these chosen energies are nondecreasing even when p has other subgradients. They start below a since e tends to zero at J ↓ 0 by the one-site conditional law, which tends uniformly to the uniform law. They eventually exceed b < 1/3. Indeed the maximal bond bounds p(J)/J by 1/3 and independent trials supported in a fixed narrow spherical cap give a limiting lower slope arbitrarily close to 1/3. Convexity then gives e → 1/3.

Let Jₜ be the supremum of J for which the selected energy is below a. It is positive and finite. By (9) all selected states before Jₜ are in the first class and all after it are in the second. Taking limits from the two sides gives p′(Jₜ−) ≤ a and p′(Jₜ+) ≥ b. For example the limits of selected subgradients on either side equal the corresponding one-sided derivatives by the convex secant inequalities. Their separation is at least b−a = 0.003. Since λ⋆ = 2r/3 at each coupling, (9) gives the stated bounds on the same sides. Finally βₜ = Jₜ/(3d) and differentiation in β multiplies the gap by 3d. This completes the proof.

## 7. Checks on the method and its limitations

**Three-dimensional obstruction.** At d = 3 choose J = 6.8 and r = G′(0.95), inside the middle interval of the table. The best field in (4) for h = 1 is then x = 0.95 by convexity. Even using the exact directed coefficient K₀, its right-hand side exceeds 0.237. In fact the first three even returns give

    K₀ ≥ [1/6 + 1/6 + 90/6⁴ + 1860/6⁶]/2.

The first 1/6 comes from the sine terms by retaining the constant denominator term, and the rest from the cosine terms of I₃. Each length 2q return probability is the sum of (2q)!/[6^{2q} ∏ⱼ(aⱼ!)²] over nonnegative triples summing to q, by balancing opposite steps. Both true trials are below 0.221 by (8). Thus the middle-row comparison cannot exclude this order value in three dimensions. This tests a proof method, without asserting existence of a Gibbs state at that order. Even the two trial polynomials at d = 29 fail a central comparison at r = 0.208 if (6) and J₀ are extrapolated. Neither failure says that the physical transition is continuous.

**Independent identities.** For a single uniform neighbour and J = 1 the scalar variable in (7) is t²−1/3 with t uniform on [0,1] after taking the absolute cosine. For two independent uniform neighbours with mutual cosine u, their mean tensor has eigenvalues 1/6+u/2, 1/6−u/2 and −1/3. The check integrates W in this diagonal basis, using the Gaussian pairing formula for the new independent spin and then uniform u on [−1,1]. All eleven coefficients in J agree with the general calculation within the stated arithmetic intervals. A separate check at x = 1.95, J = 6.88 and n = 1 conditions on squared axial components u,v of the test spin and the neighbour. The squared dot product is the square of √(uv) + √((1−u)(1−v)) cos φ in distribution, with uniform relative azimuth φ. In b·X the other terms subtract J[1/3+rₓ(v−1/3)] and (3x/2)(u−μ₁). Odd cosine powers vanish, and the mean of cos^{2k} φ is C(2k,k)/4ᵏ. Averaging through degree five over u and φ yields a polynomial in v of degree at most five. Interpolate it at v = i/5 for i = 0,…,5, form W and integrate over v. This tests the biased trial without the tensor convolution.

At zero drift the covariance eigenvalues in an orthonormal basis are

    (3/2)(μ₂−μ₁²),    μ₁−μ₂ (twice),    (1−2μ₁+μ₂)/4 (twice),

by circular averaging. The check compares their squared sum with the linear coefficient in w for each tilt. These controls test the contraction, normalization and off-diagonal metric factors. The analytic arguments require review independently of the code.
