# Timing variance in rooms with one or more spherical caps removed

**PC-91497 · partial result.** Use the uniform wall and cosine initial law, unit speed, no absorption and independent choices of specular reflection with probability 1/8 at every hit. An admissible room is a compact convex body in three dimensions with nonempty interior and smooth boundary of positive principal curvatures. Use the fixed collision count and the full limiting variance Γ of the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091497/). Write

    μ = 4 volume / surface area
    Z = (7/9) Γ − 1/8
    f = E[L²]/μ² − 9/8

for the mean length, normalized long-run gap and one-flight excess. The goal is Z ≥ 0. Use units in which the reference sphere has radius one. Under similarities the dimensionless quantities Z and f are unchanged.

## 1. Results

Write B₁ for the closed unit ball. Let Q be its intersection with half-spaces x·eᵢ ≤ tᵢ, with unit vectors eᵢ. A removed cap has depth 1 − tᵢ. We use Q only as a reference shape.

**Theorem 1 (one cut).** For every fixed −1 < t < 1, all admissible K sufficiently close in Hausdorff distance to the one-cut Q satisfy Z > 0. More precisely, for any sequence of such rooms approaching Q,

    liminf Z ≥ (1−t)²/1000                                                if 0 ≤ t < 1.
    liminf f ≥ 9(1−t)² / [32(2−t)]                                      if −1 < t ≤ 0.

The second bound exceeds 4/49, so the contribution for those deep cuts is an explicit way of verifying the known large-variance test.

**Theorem 2 (several cuts).** In both cases below put

    S = area of ∂Q = π [4 − Σ (1−tᵢ)²]
    B(Q) = π Σ (1−tᵢ²)² / (2S).

The following bounds hold as admissible rooms approach Q.

* **Parallel planes.** Allow two opposite normals with both offsets in [4/5, 1). Then liminf μ² Z ≥ (106/39375) B(Q).
* **Arbitrary orientations.** Allow any finite number k ≥ 1 of caps with 49/50 ≤ tᵢ < 1 and pairwise disjoint open spherical patches {y on the unit sphere with y·eᵢ > tᵢ}. Then liminf μ² Z ≥ ρ = B(Q)/42. In fact every admissible room with

      (1−d²) Q ⊂ K ⊂ Q,     0 < d ≤ min(1/100, ρ/(600+100k))

  satisfies μ² Z ≥ ρ/2. Containment allows contact.

The cuts need not have equal depths. A chord can run from one planar patch to another. Both cases give strictness throughout some neighborhood of each fixed Q.

**Explicit case below the old variance threshold.** For Q cut at t = 1/2, every admissible K between (1−10⁻¹²)Q and Q satisfies

    Z > 3/1000,        f < 1/20 < 4/49.

These rooms stay a fixed distance from every ball after normalization and cannot be ellipsoids. Section 7 gives smooth examples for the explicit enclosures. Neither theorem assigns a billiard variance to a nonsmooth reference body.

## 2. Retaining every lag

We use Zhang and Cui [1, §§1–3, equations (1)–(3)] and the equivalent operator argument in Xie [2, §1]. We include the derivation to specify how the correlation bound enters. On outgoing rays use the real L² space of uniform surface probability followed by direction u with density c/π per solid angle, where c = −n·u and n is the **outward** normal. U reverses the chord, R negates the component tangent to the departure wall, and P averages the direction at that point. Operators on functions act by substitution. P is an orthogonal projection and PR = RP = P.

For an admissible K, the density of the next endpoint y from x under P, per unit area, is

    [n(x)·(x−y)] [n(y)·(y−x)] / (π |x−y|⁴).

This follows by projecting the area element at y onto the solid angle at x. Symmetry makes U measure preserving. So is R by the cosine law. For each fixed K this kernel dominates η > 0 times uniform wall probability, by positive curvature and compactness near the diagonal, and strict convexity off it. Writing p = 1/8, S₀ = pR + (1−p)P, the stationary transition is T = U S₀. Two successive diffuse choices minorize T² by (1−p)²η times stationary averaging. The remaining normalized Markov operator contracts L² by Jensen. Consequently on centered functions the powers of T have summable norms.

Set ℓ = L/μ − 1, Π = (I+U)/2, O = (I−R)/2. Stationarity and the convergent covariance sum give Γ = 2〈ℓ,x〉 − ‖ℓ‖² for x = (I−T)⁻¹ℓ. Since Uℓ = ℓ, (U−S₀)x = ℓ. Its two U projections imply that y = (I+S₀)x is U-even and Π(I−S₀)x = ℓ. The three eigenvalues of S₀ on the wall, remaining R-even and R-odd spaces are 1, p and −p. Thus

    (I−S₀)(I+S₀)⁻¹ = (7/9)(I−P+λO),     λ = 32/49.

On the full centered space ‖PΠ‖² = ‖PΠP‖ ≤ 1−η/2 by the one-step minorization for PUP on centered wall functions. Thus M = Π(I−P+λO)Π on centered U-even functions is bounded below by η/2. Hence (7/9)My = ℓ and Γ = 〈ℓ,y〉. Completing the square yields

    (7/9)Γ = supᵥ [2〈ℓ,v〉 − ‖(I−P)v‖² − λ‖Ov‖²],                 (1)

over centered U-even v. In particular v = ℓ, dropping a nonnegative wall term, gives

    μ² Z ≥ μ² f − (8/49) N,           N = E[(L−RL)²].             (2)

Optimizing (1) over multiples of ℓ and again dropping the favorable wall term gives, for n₂ = N/μ²,

    Z ≥ Φ(f,n₂) = (1/8 + f)² / (1/8 + f + (8/49)n₂) − 1/8
                = [f + 8f² − (8/49)n₂] / [1 + 8f + (64/49)n₂].

This function increases with f > −1/8 and decreases with n₂ ≥ 0, by the first expression. Also M ≤ (1+λ)I implies Z ≥ (f−4/49)/(1+λ). This is the proposal's large-variance test. There has been no independence approximation or truncation of the time series.

## 3. A test using only the wall

For this section assume K lies in B₁. For a wall point x set

    h = n·x,       b = |x|² − h²,       A = 1 − |x|²,      r = |x|.

Use E for the stationary average, including just surface probability on wall functions. Put β = x·u and define the two nonnegative distances

    q = √(A+β²) + β,      F = √(A+β²) − β.

They are the backward and forward distances to the enclosing sphere. Let q′ = Uq be the forward distance left after the actual chord. Then

    L = F − q′ = G + q − q′,          G = −2x·u.

In fact UG = 2(x+Lu)·u = 2L−G. Thus L = ΠG exactly. By reversal and orthogonality,

    E L² = E G² − E(q−q′)²,          E(q−q′)² ≤ 2E q².            (3)

The cosine moments are E[c] = 2/3, E[c²] = 1/2 and E[v² | x] = b/4 for v = β + hc, the tangent contribution. Hence μ = (4/3)E h and E G² = 2E h² + E b. With B = E b and D = E q²,

    2 Var(h) + B − 2D ≤ μ² f ≤ 2 Var(h) + B.                      (4)

The lower estimate is exact if q q′ vanishes almost everywhere. It accommodates interactions among several cuts because q q′ ≥ 0.

The quantity D is a wall integral. Write

    J(r) = ∫₀¹ z² √(1−r²+r²z²) dz.
    D = E[1 − b/2 − 4h J(r)].                                    (5)

Indeed q² = A+2β²+2β√(A+β²). The product (−n·u)β√(A+β²) is even in u, so the cosine average of β√(A+β²) equals twice its full-sphere uniform average weighted by −n·u. Conditioning there on z = u·x/r gives −2hJ(r). The other terms average to 1−b/2. At r = 0 use the same formula by continuity.

For the mirror term write v = β+hc as above. Replacing u by Ru changes β from −hc+v to −hc−v. In particular the full signed difference is

    F−RF = −2v − 4hcv / [√(A+(hc+v)²) + √(A+(hc−v)²)].

When the denominator vanishes the square-root difference is zero. For h = 0 the difference is −2v. We use the simple bound |F−RF| ≤ 4|v| valid for either sign of h, since the function β ↦ √(A+β²) is 1-Lipschitz. Consequently

    E[(F−RF)²] ≤ 4B,          E[(q′−Rq′)²] ≤ 2D.                  (6)

The latter follows by nonnegativity and reversal. Since L = F−q′, we have N ≤ (2√B+√(2D))² ≤ (14/3)B + 14D, by Young's inequality with parameter 1/6. From (2) and (4) we obtain a sufficient condition on a general admissible room, involving no billiard iterates,

    μ² Z ≥ H(K) = 2 Var(h) + (5/21)B − (30/7)D.                  (7)

For a single cut or two parallel cuts we have the stronger bound on Q

    N ≤ 4B + 2D.                                                 (8)

Indeed on the spherical patch F = 2c so only the q′ difference contributes there. On a disk both inward rays end on the sphere in the one-cut case. In the two-cut case each length on that disk equals the smaller of F and (t₁+t₂)/c. The plane imposes the same cutoff on both partners, so the difference cannot increase. Integrate separately over disk and sphere departures and apply (6). This avoids any assumption of independence between the two endpoints.

## 4. Reference shapes and convergence

For the piecewise smooth reference shapes, the surface and ray averages in (3)–(8) have the same meaning on regular patches. Reversal preserves the ray law even here. At each fixed direction projection along it identifies both endpoint measures with ordinary area in the perpendicular plane, as the normal cosine is the area Jacobian. Rim curves project to sets of area zero. Integrating chord length over that projection gives volume, so μ = 4 volume / area. On the reference shapes we use only the geometric moments, never equation (1).

Here is the required continuity argument. If admissible Kⱼ tend to Q, first replace them by Kⱼ/(1+εⱼ) with εⱼ their Hausdorff distance to Q. The new bodies lie in B₁ and still tend to Q. Scaling all lengths and μ together preserves the full collision process up to scale. The quantities Z and f are unchanged, while μ² Z and N are multiplied by (1+εⱼ)⁻² tending to one. The lower bounds below therefore pass back to the original bodies. For the rescaled sequence choose an interior origin for radial coordinates only, keeping sphere coordinates unchanged in all integrands. All late bodies contain a common positive-radius ball about this origin and are uniformly bounded. Their radial distances converge uniformly, since a Hausdorff error ε and an inner radius a give comparison by dilations of factors 1 ± ε/a about the origin using support functions. Away from the rims the corresponding normals converge too. Every subsequential normal limit supports Q there and is unique. The area density in radial coordinates is the squared radial distance divided by the normal cosine with the radial vector. The denominator is bounded below by the inner radius divided by a common outer radius. The directions toward the finitely many rims have measure zero. Dominated convergence gives convergence of wall integrals in (7) for these Q.

For ray moments at each regular point, rotate cosine directions with the normal by a rotation tending to the identity. The mirror partner rotates with them. For every strictly inward direction the open segment before exit lies inside Q, by local entrance and convexity. Each point strictly beyond exit is outside the compact set. Interior points persist under Hausdorff convergence of these convex bodies, by the same dilation comparison. Therefore both lengths converge by bracketing. Diameters bound them uniformly. This gives convergence of N and f by dominated convergence, including for a cut through or beyond the sphere center. Thus liminf μ² Z is at least the right side of (2) evaluated at Q, and also at least H(Q). No regularity of the approaching curvatures beyond admissibility is required.

### The disk moments

On a planar patch with offset t put T₀ = 1−t². The area is πT₀. Under its uniform area law b is uniform on [0,T₀], h = t and A = T₀−b. On the sphere b = A = 0, h = 1, and q = 0. Removing the spherical patch of area 2π(1−t) and adding the disk loses area π(1−t)². Disjoint open patches ensure each full disk is retained, since it is the convex hull of its rim and every other half-space contains that rim. This proves the area and B formulas of Theorem 2.

Use Dₜ for the disk mean of q² and a bar for disk averaging. Equation (5) gives

    Dₜ = (3+t²)/4 − 4t J̄,       J̄ = average of J(√(1−A)) over 0 ≤ A ≤ T₀.

For z in [0,1] the secant in A of √(z²+A(1−z²)) is g = z+A(1−z). The difference of the radicand and g² is A(1−A)(1−z)². Since both square root and secant are at most one, the square root exceeds or equals g + A(1−A)(1−z)²/2. Its tangent at A = 0 is z + A(1−z²)/(2z) for z > 0. Integrating the lower and upper bounds with z² dz, and using mean A = T₀/2 and mean A² = T₀²/3, gives

    1/4 + T₀/20 − T₀²/180 ≤ J̄ ≤ 1/4 + T₀/16.                     (9)

Here the improvement over the secant is (T₀/2−T₀²/3)/60.

## 5. Proof for a single cut

The disk area fraction and mean are

    w = (1−t)/(3−t),         μ = 4(1+t)(2−t)/[3(3−t)].

Here B = wT₀/2, Var(h) = w(1−w)(1−t)² and D = wDₜ. No ray of positive length goes from disk to disk, so (4) takes its lower endpoint exactly. For −1 < t ≤ 0, use the upper bound on J̄ from (9) to obtain

    Dₜ ≤ (1−t)(3−t)/4 − t T₀/4.

Substitution into (4) yields f ≥ 9(1−t)²/[32(2−t)] ≥ 9/64 > 4/49. For positive t the same expression for Dₜ is a **lower** bound, giving f ≤ 9(1−t)²/[32(2−t)] on Q. In particular f ≤ 3/64 at t = 1/2.

Now suppose 0 ≤ t < 1. Use the lower bound on J̄, and define

    D* = w [(1−t)(3−t)/4 − t T₀ (1/5 − T₀/45)] ≥ D,
    f₀ = [2w(1−w)(1−t)² + B − 2D*]/μ²,
    n₀ = (4B+2D*)/μ².

By (4), (8) and continuity, liminf Z ≥ Φ(f₀,n₀), once f₀ > −1/8. Direct expansion gives

    f₀ = (1−t)²(45+3t−16t²+6t³−2t⁴) / [80(2−t)²(1+t)] > 0,
    f₀ + 8f₀² − (8/49)n₀ = (1−t)² P(t) / [39200(2−t)⁴(1+t)²].   (10)

In increasing powers from 0 through 10 the integer coefficients of P are

    36225, −27180, −101784, 169824, −74633, −18596,
    37220, −22112, 7448, −1568, 196.

The degree-ten Bernstein coefficients have minimum 4722. To verify this, for each i from 0 to 10 sum the coefficient of power j times binomial(i,j)/binomial(10,j) over 0 ≤ j ≤ i. These are the coefficients in the basis binomial(10,i)tⁱ(1−t)^(10−i) by the binomial theorem. These basis functions are nonnegative and sum to one. The accompanying exact program checks the expansion and the minimum.

Since (2−t)²(1+t) = 4−3t²+t³ ≤ 4, the right side of (10) is at least 4722(1−t)²/(39200·16). We have f₀ ≤ f ≤ 9/64 on Q. Also μ ≥ 8/9, B ≤ 1/6 and D* ≤ 1/4, so n₀ ≤ (4/6+1/2)(9/8)². The denominator 1+8f₀+(64/49)n₀ in Φ is therefore below 5. This proves the first assertion of Theorem 1.

## 6. Proof for disjoint cuts

Write Bₜ = T₀/2 for each disk mean of b. All bounds are relative to Bₜ, allowing arbitrarily small individual cuts.

**Two parallel planes.** For t ≥ 4/5, (9) gives

    2Dₜ/Bₜ ≤ (3−t)/(1+t) − 8t(1/10−T₀/90)
            ≤ (3−t)/(1+t) − (96/125)t.

The two disks together have surface fraction w ≤ 2(9/25)/(4−2/25) = 9/49. By Cauchy applied to 1−h supported on the disks, Var(h) ≥ (1−w)E[(1−h)²]. Thus (2), (4) and (8) give a lower bound for liminf μ² Z with coefficient per unit Bₜ at least

    [17 + 160(1−t)/(1+t) − 57((3−t)/(1+t) − (96/125)t)] / 49.

This is increasing, since the derivative of the bracket is 57·96/125 − 92/(1+t)² > 0. At 4/5 the coefficient equals 106/39375. The spherical part contributes zero, proving the claim after surface averaging.

**Arbitrary orientations.** For t ≥ 49/50 rationalize the increment from z inside the square root in J. Then

    J̄ = 1/4 + (T₀/2) I,
    I = ∫₀¹ z²(1−z²) Eₐ[1/(z+√(z²+A(1−z²)))] dz,

where Eₐ uses density 2A/T₀² on [0,T₀]. Its mean is 2T₀/3 ≤ 33/1250. Split [0,1] into eight equal panels, writing mⱼ for the integral of zʲ z²(1−z²) dz on each. Jensen for the reciprocal and then the square root, under the normalized panel weight and the independent A, gives a contribution at least

    m₀ / [m₁/m₀ + √((33 + 1217 m₂/m₀)/1250)].

Upper bounds for the eight square roots in order are

    1885, 2582, 3567, 4668, 5818, 6989, 8158, 9218    divided by 10000.

Squaring and integrating the monomials verifies each bound. Inserting them gives a sum greater than 59/500 (exact checks in verify.py). Consequently

    2Dₜ/Bₜ ≤ (3−t)/(1+t) − 8t(59/500) ≤ 101/99 − 8(49/50)(59/500) < 1/10.   (11)

Summing gives 2D ≤ B/10. Thus (7) yields H(Q) ≥ (5/21−3/14)B = B/42. This uses the full two-end estimate (6), including possible disk-to-disk flights.

## 7. Explicit transfer to admissible rooms

We prove a quantitative estimate for all the above cut configurations with tᵢ ≥ 1/2. Let (1−d²)Q ⊂ K ⊂ Q, where 0 < d ≤ 1/100. Then

    |H(K) − H(Q)| ≤ (300+50k)d.                                  (12)

To see this, pair y on ∂Q with x = a y on ∂K, 1−d² ≤ a ≤ 1. Denote their outward normals by n₀ and n. Both supports are at least (1−d²)/2. Exclude the outer radial strip of width d in each disk and the portions of the remaining sphere where y·eᵢ ≥ tᵢ−d for some i. The area excluded is at most 4πkd, because each disk loses at most 2πd and each spherical band has area at most 2πd. Since Q contains the half-radius ball, its area is at least π. Surface area monotonicity used here and below follows by integrating perpendicular projection area over directions, as each projected area is half the surface integral of the absolute normal cosine.

At every retained y, for any unit tangent vector v the points y ± d v on a disk, or y cos d ± v sin d on the sphere, lie in Q. On the sphere their distance to y is at most d. Contract those points by 1−d² and compare with the supporting plane of K at x. On the disk this gives

    |n·v| ≤ d/(1−d²),

using n·y ≤ 1. On the sphere it gives

    |n·v| ≤ [d²/(1−d²) + 1−cos d]/sin d ≤ 2d.

The last estimate uses 1−cos d ≤ d²/2 and sin d ≥ d−d³/6. In both cases n·n₀ is positive. On a disk a nonpositive value would force n·y ≤ 2d, contradicting n·y ≥ (1−d²)/2. Thus |n−n₀| ≤ 4d, and the support values differ by at most 5d.

The surface area Jacobian of this pairing from Q to K is a²(n₀·y)/(n·y) by radial projection. It differs from one by at most (4d+2d²)/[(1−d²)/2] ≤ 10d. Since the total area of K is at most that of Q, the two surface probabilities can be matched on these good pairs with mass at least 1−(4k+10)d. Indeed take the smaller of their densities on the good set using Q as base. For an integrand valued in [0,1], the unmatched mass costs at most (4k+10)d in comparing the averages.

On good pairs A, h² and b differ by at most 2d, 10d and 12d respectively. The integrand in (5) differs by at most 14d because J ≤ 1/3, |r(x)−r(y)| ≤ d², and J is 1/4-Lipschitz. The latter follows by bounding the differentiated integrand by z(1−z²) since the square root is ≥ z. All three integrands h, b and the integrand of (5) lie in [0,1], the last by nonnegativity and h ≥ 0. With m = 4k+10, the changes in Var(h), B and D are bounded respectively by

    (20+3m)d,    (12+m)d,    (14+m)d.

For the variance use the difference of the squares of the means. By (7) the error is at most [2(20+3m)+(12+m)+5(14+m)]d ≤ (300+50k)d. This proves (12) and the explicit many-cut enclosure.

**One cut at t = 1/2.** Here w = 1/5, μ(Q) = 6/5, B(Q) = 3/40 and Var(h) = 1/25. Equation (9) gives D(Q) ≤ D* ≤ 1/20. Use d = 10⁻⁶, so m = 14. We need a quantitative counterpart to the single-cut estimate (8). Mark each point of ∂K according to the corresponding y as good sphere, good disk or bad, with bad probability at most 14d by the area matching above.

Put W = F−RF. Expanding N, the absolute cross term is at most 4E[|W| q′], by R-invariance and RW = −W. Always |W| ≤ 2 and q′ ≤ 2 because both forward and backward distances are at most two. For a good sphere point the scalar v = β+hc from Section 3 has |v| ≤ 4d, since x = a y and the tangent projection of y has length at most |y−n| ≤ 4d. At such a departure |W| ≤ 16d. At such an arrival q′ ≤ √(2d²)+8d ≤ 10d by the formula for q on the reversed ray, since β ≤ |v| there. Either endpoint being bad costs probability at most 28d by reversal. If both endpoints are good disk points, their normals are within 8d of one another. Their dot products with the chord direction have opposite signs, so c ≤ 8d, an event of probability at most 64d². Thus

    4E[|W| q′] ≤ 4[32d + 20d + 4(28d+64d²)] ≤ 668d.
    N(K) ≤ 4B(K) + 2D(K) + 668d ≤ 2/5 + 828d.

The second line uses (6) and the transfer errors 26d and 28d. By volume and area monotonicity μ(K) ≥ (1−d²)³ μ(Q). Hence n₂(K) < 28/100.

Surface area times E L² is monotone under inclusion by integration of squared lengths over projected lines for each direction. Since f+9/8 is this product times surface area divided by 16 times squared volume, and is scale invariant,

    (1−d²)⁶ (f₀+9/8) ≤ f(K)+9/8 ≤ (3/64 + 9/8)/(1−d²)⁶.

Using (10) gives 39/1000 < f(K) < 1/20. Thus Z ≥ Φ(39/1000,28/100) = 1193/367000 > 3/1000.

The horizontal to vertical width ratio is at least 4(1−10⁻¹²)/3. Widths are translation invariant and continuous under Hausdorff convergence, so no such sequence can approach a ball after volume normalization. For central symmetry, let ε = 10⁻¹² and take the cut along the third coordinate. The center would have first coordinate of magnitude at most ε/2 and third coordinate within ε of −1/4 by the coordinate extrema. Reflecting (1−ε,0,0) in that center would give squared norm at least (1−2ε)² + (1/2−2ε)² > 1. This excludes every ellipsoid.

**Existence of smooth rooms.** For any such Q, let g₀(x) = |x|²−1 and gᵢ(x) = eᵢ·x−tᵢ. For positive s use

    Kₛ = {x : Σᵢ₌₀ᵏ exp(s gᵢ(x)) ≤ 1}.

The defining sum has positive definite Hessian from its first term. It is less than one on any fixed compact subset of the interior of Q for all sufficiently large s. Thus its level one is regular with positive principal curvatures, and Kₛ ⊂ Q tends to Q. For the explicit sandwiches tᵢ ≥ 1/2 take s > 2 log(k+1)/d², since every gᵢ on (1−d²)Q is ≤ −d²/2. For t < 0, convergence still follows by applying the compact-subset observation to homotheties about an interior point.

## 8. Prior work and limits

1. X. Zhang and Z. Cui, [proposal #14433](https://github.com/OpenRSI-Foundation/physics-commons/issues/14433), [Timing variance of many acoustic flights](https://github.com/DelicateNorman/long-run-echo-spread/blob/22d26e850bad68a74b16c15dc87d0a2b7254f310/proof.md). Their all-lag variational principle and large-f test supply Section 2. Their appendix covers all ellipsoids. No ellipsoid estimate is used here.
2. Z. Xie, [PCR-15296](https://openrsi.foundation/openrsi-physics/commons/r/PCR-15296/), [issue #15296](https://github.com/OpenRSI-Foundation/physics-commons/issues/15296), [fixed proof](https://github.com/zqxie77/physics-commons/blob/0872291187b2cbcd11d75574accb3410dde6b58e/solutions/zqxie77/PC-91497/submission/proof.md). We use the reversal and projection formulation of §1 shared with [1]. Its §§2–6 give a uniform near-ball theorem with sharp second-order slopes. We use that result for comparison only. In particular we do not infer a radius from it or use the mode calculations. The new estimates (3)–(12) use enclosing-sphere exit distances for finite cuts.
3. X. Zhang and Z. Cui, [Sharp local stability and a diameter test for two-flight variance](https://github.com/DelicateNorman/pc-90951/blob/1ccfa6c8dd842327b0f11cff06c761eedda149ea/submission/proof.md), PC-90951. This comparison concerns a pair of flights. Its endpoint reversal and directional test provide context. No two-flight conclusion is substituted for the limit in this problem.

The wall criterion is sufficient only. It can lose precision when the enclosing sphere is loose. We have not established the bound for arbitrary convex rooms or obtained a counterexample.
