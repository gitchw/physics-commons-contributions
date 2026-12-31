# Positive upper density for coupled systems on small state rectangles

## 1. Result

Consider [Physics Commons PC-7750](https://openrsi.foundation/openrsi-physics/commons/p/PC-007750/). Write Ω for the open positive-time spacetime domain. We use Euclidean balls in (t,x). Use the compact state rectangle convention of [AMT, §1.2] and [T, (1.3)]. The inverse Riemann map U and the flux are smooth on a neighborhood, U is a diffeomorphism there, the two speeds are distinct, and the derivative of each speed in its own coordinate has magnitude bounded below by a positive constant. Reverse individual coordinates to make these derivatives positive. All entropies below are for this system, with ∇q = ∇η Df.

**Small-rectangle theorem.** Fix a compact rectangular chart as above. There exists ε > 0, depending only on the chart and system, with the following property. Suppose the essential range of a bounded weak solution is contained in a closed subrectangle K of diameter at most ε in Riemann coordinates. Assume that each C² entropy production is a locally finite signed measure. For the conclusion about the official J assume that the least dominating measure ν of [AMT, (1.10)] is locally finite. In particular this holds for entropy solutions with a uniformly convex entropy. Define

```
μ_η = ∂t η(u) + ∂x q(u),
ν = ⋁ { μ_η : ‖η‖C² < 1 },
J = { p ∈ Ω : limsup as r ↓ 0 of ν(B_r(p))/r > 0 }.
```

Then countably many graphs x = γ(t) with γ Lipschitz cover J up to an H¹-null set. At H¹-almost every point of J there are distinct one-sided approximate states separated by a line. The approximate jump set agrees with J modulo H¹-null sets. There is no assertion that every point of J is a jump, or that ν is concentrated on J.

Section 9 extends the result to individual points where the states approach a fixed small rectangle in mean distance, even for solutions with large overall range.

There is also a conclusion using **only individual local finiteness** on the same small rectangle. The set of points of nonvanishing mean oscillation is covered up to H¹-null sets by countably many Lipschitz time graphs. For every Borel set of σ-finite H¹ measure, all entropy productions restricted to that set are carried by one common countable union of those graphs. This assertion about individual measures does not require local finiteness of their lattice supremum.

The size restriction concerns states, with no small total variation or BV hypothesis and no decoupling of the speeds. Both speeds may depend on both invariants. For example, the p-system with flux (−v,1/τ) in (τ,v), τ > 0, has coordinates v ± log τ and eigenvalues ±1/τ. It has the uniformly convex entropy v²/2 − log τ on compact positive-volume ranges. Its speeds depend on both invariants. The result applies locally in spacetime wherever the range condition holds.

**Scope of the measure convention.** The unit ball is symmetric, so domination also holds for the variations. Uniform bounds on the masses of individual variations alone would not justify a finite lattice supremum by abstract functional analysis. We keep the Radon property in (1.10) explicit. For an entropy solution with uniformly convex entropy E and Hessian at least cI, the entropies C E ± η are convex for a common C and all unit-norm η. Thus |μ_η| ≤ C(−μ_E). This proves the claimed sufficient condition. We do not infer a joint measure bound by applying uniform boundedness to product tests.

The proof uses the threshold kernels in [AMT], the scalar idea of factorizing productions after dilation [DOW], and the prescribed-graph trace theorem [T]. The steps specific to this argument are the choice of oppositely signed thresholds in a coupled system, an ordering argument for the product of two nonnegative fields, and a lower bound in every ball centered on the support of a nonzero limiting measure. That last estimate is needed because the original definition uses an upper density.

## 2. Threshold fields

Use w,z for the two coordinates, writing w for the coordinate under consideration, with speeds λ and λ_other. Interchange the two names as needed. Take a nondegenerate rectangle K, enlarging a degenerate range slightly within the chart if necessary. Choose ε with slack in the smallness bounds to allow this enlargement. Denote its lower corner by (w₀,z₀). With level s let Θ_s, Ξ_s be the smooth Goursat entropy and flux of [AMT, Definition 3.1 and (3.5)] with boundary value 1 on z = z₀. Specifically

```
η_wz = A η_w + B η_z,
A = λ_z/(λ_other − λ),    B = (λ_other)_w/(λ − λ_other),
Θ_s(w,z₀) = 1,    Θ_s(s,z) = exp(∫ from z₀ to z of A(s,y) dy),
Ξ_s(s,z) = λ(s,z) Θ_s(s,z).
```

The first equation follows by equating the two mixed derivatives of the flux. The diagonal data ensure the flux normalization is compatible along the entire line w = s. With F_s = (Θ_s, Ξ_s) put

```
A_s = 1{w>s} F_s,    B_s = 1{w<s} F_s,    V_s = Ξ_s/Θ_s.
```

The unindexed A,B in the Goursat equation are scalar coefficients. The indexed letters denote spacetime vector fields evaluated on a state. The value on a level is immaterial whenever we use the identity A_s + B_s = F_s, which will be for almost every s.

Uniformly on a sufficiently small K of diameter d,

```
Θ_s = 1 + O(d),     ∂s V_s ≥ k > 0,     |V_s| ≤ M,
V_s(w,z) = λ(w,z) − (∫ from s to w of λ_w(y,z) Θ_s(y,z) dy)/Θ_s(w,z).       (1)
```

The last identity follows by integrating the flux along w. At s = w it gives ∂s V_s = λ_w(w,z). It works on both sides of s. The Goursat solutions and their first derivatives in the state and level are bounded uniformly as the base corner varies on the fixed chart. Indeed the two first derivatives solve integral equations obtained by integrating the displayed mixed derivative in z and w respectively, with the prescribed first derivatives on the axes. On a small box the integral part has sup-norm operator bound at most d times a fixed coefficient bound. After translating the base axes to the origin the same equations give smooth parameter dependence by differentiation, including in the base point. Alternatively one may use the smooth dependence in [AMT, §3.1] on a slightly larger chart. Compactness gives (1) and permits uniform shrinking below.

We use the following representation for a smooth entropy, with an analogous second family denoted by a superscript z. After constants are subtracted at the lower corner, we have

```
(η,q) = ∫ A_s η_w(s,z₀) ds + ∫ A^z_s η_z(w₀,s) ds.                       (2)
```

Indeed integrating a cut field against a smooth level weight produces a smooth pair. The moving-endpoint term for the flux is λ times the one for the entropy. The two boundary values and uniqueness of the Goursat problem give (2), also for C² data by the integral equations. These facts also apply to B_s averages by subtraction. If the original entropies were specified on the larger rectangle, all the smooth pairs we use on K extend there. Extend both axis data smoothly along their coordinate lines through the lower corner of K and solve the same linear Goursat problem in each quadrant. The integral equations give matching derivatives across the axes and continuation by subdivision. C² data admit the same construction. Smooth axis data are dense in C² axis data, with C² convergence of the solutions by the differentiated integral equations. In particular restriction to K loses no local entropy tests.

## 3. The measure used for dilation

Normalize the additive constant in the flux, leaving the entropy norm unchanged. Take a countable dense sequence of pairs in the unit entropy ball in the C² topology, including both signs. Such a sequence exists by separability on a compact chart. The flux normalized at a base point depends continuously on the entropy. Write μ_j for their productions.

For the official set take ρ = ν. For the version with only individual finiteness take

```
ρ = Σ_j c_j |μ_j|,    c_j = 2^(−j) / (1 + |μ_j|(K_j)),
```

where K_j is an increasing compact exhaustion of Ω. In either case ρ is Radon, |μ_j| ≤ C_j ρ, and at ρ-almost every p at least one derivative dμ_j/dρ is nonzero. In the supremum case the countable subfamily gives the same supremum by convergence against nonnegative test functions and minimality. More explicitly, the restriction of ν to the complement of the common zero set of the derivatives still dominates the dense family and hence the whole ball. In the weighted case, each other |μ_η| is absolutely continuous with respect to ρ as well. To see this, on any relatively compact open subdomain the linear map from C² entropy data to finite measures there has closed graph by distributional convergence. The entropy subspace is Banach, since the compatibility equation is closed. The closed graph theorem therefore gives continuity in variation norm. This is a bound on the operator, only used for individual approximations.

Write J_ρ for the set defined with the **limsup** of ρ(B_r)/r. The 5-ball covering lemma on bounded subdomains gives

* J_ρ is σ-finite for H¹ and its subset of infinite upper density is H¹-null.
* H¹ restricted to J_ρ is absolutely continuous with respect to ρ.

Indeed on an upper-density stratum > a, cover by arbitrarily small balls inside a prescribed open neighborhood with mass > a times radius. The fivefold dilations of a disjoint selection give an H¹ bound by 10/a times the neighborhood mass. Then use outer regularity and let a increase for the infinite-density subset.

Fix a point p in J_ρ of finite upper density where all countably many derivatives have differentiation limits and at least one is nonzero. These conditions hold H¹-almost everywhere there. For any sequence r ↓ 0 extract a subsequence so that, locally,

```
ρ_r(D) = ρ(p+rD)/r ⇀ m,     u_r(y) = u(p+ry) → v(y) in L¹,
div (η_j(v), q_j(v)) = l_j m,     l_j = (dμ_j/dρ)(p).                     (3)
```

Here and below weak convergence of measures is against continuous compactly supported functions. The upper bound at p gives local boundedness of ρ_r. Differentiation gives an error o(1) in variation on every fixed ball after subtracting l_j ρ_r from the rescaled μ_j. The limit v is defined on the whole plane since p is interior.

### Compactness detail

For clarity we give the small-box compactness argument used in (3). Pass to a Young measure for the bounded states, equivalently take simultaneous weak-star limits on a countable dense subset of continuous state functions and represent the resulting positive unital functionals by probability laws. For any two of the countably many fields in (3), the determinant of their means equals the mean determinant at almost every point.

Here is a direct justification of the determinant step. Localize each field by a smooth compact cutoff. Its divergence is bounded in measure norm on a fixed compact set. Let h solve Δh = div F for a localized field F, by convolution with the planar fundamental solution. Equivalently h is the convolution of F with the gradient kernel y/(2π|y|²) of the fundamental solution, contracted over components. This locally integrable kernel gives uniform boundedness and equicontinuity on bounded sets by L¹ translation continuity. The gradients ∇h are bounded in L² by the Fourier multiplier bound for the orthogonal gradient projection. Passing to a subsequence, h converges locally uniformly and ∇h converges strongly in local L². Indeed, for a difference g of two such potentials and smooth compactly supported χ, integration by parts bounds ∫χ²|∇g|² by the local sup norm of g times (∫χ² d|Δg| + 2∫|χ∇χ||∇g|). This integration by parts follows by mollification using continuity, the L² gradient and the measure Laplacian. The remainders are divergence free, hence rotated gradients of potentials locally bounded in W¹,² after subtracting averages. On disks their potentials converge strongly in L² along a subsequence by Rellich compactness. The determinant of two gradients is weakly continuous in distributions by one integration by parts, with one undifferentiated potential and one weak L² gradient. This proves the assertion on the part where the cutoff is one.

By density the identity holds for all smooth pairs simultaneously off one null set. At each such point average the cut pairs against smooth approximate identities in the level. Taking the limit by bounded convergence gives the same identity for threshold fields at non-atomic levels of the coordinate marginal. If the w marginal is nonconstant, choose b < s < r strictly between its essential endpoints, avoiding atoms. B_b is disjoint from each of A_s,A_r. Their two means must therefore both be parallel to the nonzero mean of B_b. Yet det(A_s,A_r) is strictly positive on w > r by (1) and zero elsewhere. This violates the determinant identity. Apply the same argument for z. Both marginals are point masses, giving the strong convergence in (3), for instance by convergence of the first two moments.

### Coefficients common to every nonzero limit

At least one limit m is nonzero by the positive upper density, using the closed unit ball. For any such limit fix a smooth compact test φ with ∫ φ dm = 1. Define

```
L(η,q) = −∫ (η(v),q(v)) · ∇φ.
```

It is continuous in the uniform norm of pairs and agrees with l_j on the dense family. Thus by approximation and scaling it is independent of the choice of nonzero limit and test. For every limit, including zero, the production of each smooth pair is L(η,q)m. L annihilates the two conserved coordinates and constants. It is nonzero. On K it is well defined by restriction since its defining integral uses only values on K.

For almost every s the threshold productions on v are

```
div A_s = a(s)m,    div B_s = b(s)m,    a(s)+b(s) = L(F_s).              (4)
```

To verify this, define a(s),b(s) by the same test integral for the first nonzero limit. Integrate in s against arbitrary smooth weights, use (2) and the smooth averaged pairs, then use a countable dense family of spacetime tests. These bounded measurable coefficients are common up to level-null sets. For each new limit the excluded levels can differ. All selections below can be made on positive-measure sets with uniform strict margins.

## 4. Finding ordered sources

Let I be the sum over both families of ∫|a(s)| ds. It is positive by (2) and L ≠ 0. For each family

```
|∫ a(s) ds| ≤ C d I,      |L(F_s)| ≤ C I.                               (5)
```

For the first bound use the affine entropy given by the row of DU(w₀,z₀)⁻¹ selecting this coordinate, applied to the physical conserved state. Its two boundary derivatives in (2) are 1 + O(d) and O(d). Its production vanishes. The second bound uses (2) on the **uncut** F_s and its uniform derivative bounds. All constants are uniform on the fixed chart.

Choose a family carrying at least I/2. For d sufficiently small, its positive and negative parts both have integrals ≥ I/5. Since its interval has length ≤ d, each sign occurs on a positive-measure set with |a| > (C+1)I for the second constant in (5). By (4), b has the opposite sign there. Pick two ordered levels h < r from opposite sets, with a positive level separation. If necessary reflect **both** spacetime coordinates, (t,x) ↦ (−t,−x). This keeps the equations and velocities, pushes forward m and reverses all production coefficients. We now have

```
a(h) < 0,    b(h) > 0,    a(r) > 0.                                     (6)
```

One can use separated subintervals around distinct density points of the sign sets. All later statements about support and ball masses are invariant under this reflection.

## 5. Ordering on the whole plane

We show for any two levels satisfying (6) that the high phase cannot occur to the left of the low phase at the same time, in the product measure sense

```
1{w(t,x)>r} 1{w(t,y)<h} 1{x<y} = 0     for almost every (t,x,y).         (7)
```

Here w is evaluated on the global limit v. Define the divergence-free field

```
C = A_h − [a(h)/a(r)] A_r,    ∂x H = C⁰,    ∂t H = −C¹.
```

Superscripts 0,1 indicate density and flux. There is a globally Lipschitz potential H by the distributional Poincaré lemma on the plane (one can integrate mollifications and pass to locally uniform limits). H is nondecreasing in x. On w > r the derivative of H in direction (1,V_r) is Θ_h(V_r − V_h) ≥ δ > 0. On w < h both derivatives vanish.

Put X = A_r, Y = B_h. They have nonnegative densities, fluxes bounded by M times their densities, disjoint active phases, and nonnegative divergence. In (t,x,y) consider the vector

```
W = (X⁰(t,x)Y⁰(t,y), X¹(t,x)Y⁰(t,y), X⁰(t,x)Y¹(t,y)).
```

Its divergence is nonnegative. Convolve X,Y separately in spacetime with nonnegative mollifiers, apply the ordinary product rule and pass by local L¹ convergence and uniform bounds. The same inequality holds for W restricted to x < y. Indeed multiply W by a cutoff increasing from 0 to 1 on 0 < y−x < e. The boundary error on a bounded box is bounded by a constant times

```
(1/e) ∫ from 0 to e ∫ X⁰(t,x) Y⁰(t,x+s) dt dx ds,
```

with the inner integral localized to a fixed larger box. This tends to zero by translation continuity and X⁰Y⁰ = 0. Denote the restricted vector by W′.

On x < y set G = H(t,y) − H(t,x) ≥ 0, extending the same formula globally. Then W′·∇G ≤ −δ (W′)⁰. For each real N let f_N be smooth nonnegative nonincreasing, positive below N and zero from N onwards, bounded with bounded derivative. The vector

```
f_N(G + δt) W′
```

still has nonnegative divergence. The product rule follows by mollifying the Lipschitz factor, which converges locally uniformly with gradients converging almost everywhere and bounded. Its time component is nonnegative and the spatial flux has magnitude at most √2 M times that component. The vector vanishes for t ≥ N/δ.

We use the elementary forward propagation observation that a bounded field with these sign and speed bounds cannot vanish in the whole future unless it vanishes everywhere. For smooth fields integrate over a ball expanding at the speed bound. Its mass is nondecreasing by the divergence inequality and the moving boundary term. For bounded fields convolve with a nonnegative compact mollifier and apply the smooth argument with a slightly later cutoff time. This proves the observation, also in one space dimension. Letting N increase proves (7).

**Support consequence.** For all p₁,p₂ in supp m,

```
|x₁−x₂| ≤ M |t₁−t₂|.                                                     (8)
```

Indeed both X and Y have a strictly positive multiple of m as divergence, so their densities have positive integral in every neighborhood of either point. If p₁ is to the left with strict reverse inequality in (8), choose tiny cylinders around the points. At a common time just after the later cylinder, the forward intervals expanding at speed M from those cylinders are still disjoint and ordered. X has positive spatial integral in the left interval and Y in the right for almost every time in a short common interval. This follows from the same expanding-ball argument starting on positive-mass time slices, passing from mollifications at Lebesgue times. It contradicts (7). Thus the support lies on a Lipschitz graph, extended from its time projection by the Lipschitz extension formula.

## 6. What a single graph reveals about all limits

We next obtain two **conserved** nonnegative fields supported on separated tails. This step uses an actual jump of just one nonzero limit. Its support graph has been obtained without any trace assumption on the candidate set.

Choose a nonzero m. The limit v is a bounded weak solution on the whole plane. Every C² production is L(η,q)m by (3) and approximation. In particular it satisfies Definition 1.7 of [T], even with a locally finite common bound by the test defining L. The two families are strictly hyperbolic and genuinely nonlinear on the smooth rectangle, as required by [T, Theorem 1.8]. Apply that theorem on bounded graph intervals after time translation. It gives pointwise one-sided approximate traces v₋,v₊ for almost every graph time. No entropy inequality is used.

We detail the measure identification. For any bounded field with measure divergence, its divergence restricted to a Lipschitz graph is absolutely continuous with respect to graph time. To see this, test with ψ(t) times a smooth tent equal to one on x = γ(t) and zero outside |x−γ(t)| < e. The term with ψ′ tends to zero, and the derivative of the tent contributes at most a constant times ‖ψ‖₁. Continuous Lipschitz tests are justified by mollification. The left side converges by bounded convergence against the measure. Applying this to one nonzero l_j shows that m on its support graph equals D(t) dt in graph parametrization, D locally bounded and nonnegative. At a Lebesgue point of D where the graph is differentiable and traces exist, dilation gives D(t) times dt on the tangent line and the two constant states on the half-planes. Integration by parts there yields, at a time with D > 0 and σ = γ′(t),

```
[f] = σ [u],      D L(η,q) = [q] − σ [η].                               (9)
```

Brackets mean right minus left. The same time works for all pairs by countable density or directly by convergence of the two states. They are distinct since L ≠ 0. Averaging in levels gives (9) also for the threshold coefficients away from the two trace levels, almost everywhere in the level variable.

We may now choose the family anew. Take the larger absolute coordinate jump, call it the w jump, and reflect (t,x) together if necessary so that w₊ − w₋ = e > 0. This orientation is fixed for all limits at p. It may differ from Section 4. We will reapply Section 5 using the new levels. With κ = λ_w(w₋,z₋) > 0, the Rankine–Hugoniot relation gives

```
z₊ − z₋ = O(e²),      σ = λ(w₋,z₋) + κ e/2 + O(e²).                    (10)
```

Indeed σ is bounded by local smoothness and uniform invertibility of U. Expand f(U) − σU at the left state and apply the two rows of DU₋⁻¹. The w row first gives λ₋ − σ = O(e). The z row and the uniform spectral gap give the first estimate in (10). In the w row the pure second derivative is κ after projection up to O(e), since (f∘U)_ww = λ_w U_w + λ U_ww. Mixed and pure z terms now contribute O(e³) or less. Dividing by e proves (10). This argument is uniform also when the dominant family is the other one.

For a level s = w₋ + θe inside the jump, (1) gives V_s(v±) = λ₋ + κθe + O(e²) on **both** states. For example on the right integrate backwards from w₊ in (1), using Θ_s(y,z₊)/Θ_s(w₊,z₊) = 1 + O(e). Consequently

```
D a(s) = Θ_s(v₊)(V_s(v₊) − σ),
D b(s) = Θ_s(v₋)(σ − V_s(v₋)).                                        (11)
```

Choose four levels j < h < r < k with θ in small open intervals of radius 1/100 around 1/10, 3/10, 7/10, 9/10 respectively. By (10)–(11), shrinking the chart bound uniformly if needed, (6) holds and

```
0 < a(r)/a(k) < 3/4,      0 < b(h)/b(j) < 3/4.                         (12)
```

In detail the worst leading ratio before the Θ factors is 0.21/0.39, the error after dividing by κe tends uniformly to zero, and Θ = 1 + O(d). We may impose 0.95 ≤ Θ ≤ 1.05 throughout. The positive ratios are also bounded away from zero. For each other nonzero limit the same intervals work since (4) has the same coefficients. Choose good levels afresh there to avoid exceptional level sets. In particular (7) holds for these h,r on **each** limit.

Define

```
P = A_r − [a(r)/a(k)] A_k,      Q = B_h − [b(h)/b(j)] B_j.               (13)
```

Both fields are divergence free. Their densities are comparable, respectively, to 1{w>r} and 1{w<h} by (12), and their speeds are bounded by a common M₁. On w > r the speed V_P = P¹/P⁰ satisfies V_P ≤ V_r. It equals V_r below k and above k it equals

```
V_r − [a(r)/a(k)] Θ_k (V_k − V_r)/P⁰.
```

Since div A_r = a(r)m and div B_h = b(h)m, every support point of m lies in the support of each of the spacetime densities P⁰,Q⁰. The constants used here can be chosen uniformly over the limits at the fixed original p, using the single reference jump. They need not be uniform in p.

## 7. A lower mass bound on every nonzero limit

We prove, with c_p > 0 independent of the chosen nonzero limit,

```
m(B_R(q)) ≥ c_p R    for every q in supp m and R > 0.                   (14)
```

### Curves for the two conserved fields

Here are details to avoid any assumption about characteristic uniqueness. For P write ∂x Z = P⁰ and ∂t Z = −P¹, with Z globally Lipschitz. It is nondecreasing in x. The inequalities |∂t Z| ≤ M₁∂x Z imply

```
Z(t,x−M₁|t−s|) ≤ Z(s,x) ≤ Z(t,x+M₁|t−s|).
```

Mollification proves these inequalities everywhere. Thus the open interval between the limits at spatial infinities is independent of time. For each label in this interval take the leftmost inverse of Z(t,·). The inequalities imply that the resulting curve β is M₁-Lipschitz. For almost every t the pushforward of Lebesgue measure on labels is P⁰(t,x) dx, by one-dimensional monotone substitution (flat intervals affect only countably many labels per slice). Hence for almost every label and almost every time the point on β has w > r, Z is differentiable there with the stated derivatives, and the point is a spacetime Lebesgue point for any prescribed finite list of bounded fields. Differentiating the constant label along β gives β′ = V_P almost everywhere. Fubini on bounded boxes suffices also for infinite ranges of labels. The same construction for Q gives curves α with w < h almost everywhere along them.

By (7) and the product of these two pushforwards, for almost every pair of labels α(t) ≤ β(t) for almost every time, hence for all time by continuity. Equality can occur only on a time-null set for good pairs since their active phases are disjoint. Given q = (t₀,x₀) in supp m and any small neighborhood, each family has a positive measure of labels visiting that neighborhood by the support statement after (13). Choose a good pair in the product of these label sets. By the speed bound the two positions at t₀ can thus be made arbitrarily close to x₀, without having to select a particular curve through a singular point.

### A moving interval with mandatory inward flux

Choose a fixed C₀ ≥ sup Θ_h/Θ_r, for example 2. For a sufficiently large fixed C₁ put

```
F = A_h − C₀ A_r + C₁ P,       div F = −K₀ m,
K₀ = C₀ a(r) − a(h) > 0.
```

We have F⁰ ≥ 0 by comparability of P⁰ and the high indicator, and F vanishes on the low phase. At the right boundary β, all expressions being evaluated at spacetime Lebesgue points for almost every time, the inward flux satisfies

```
β′ F⁰ − F¹
  = Θ_h(V_P − V_h) + C₀ Θ_r(V_r − V_P)
  = Θ_h(V_r − V_h) + (C₀ Θ_r − Θ_h)(V_r − V_P) ≥ δ_p > 0.             (15)
```

Here δ_p is uniform by (1) and the separation of the chosen intervals. At α the boundary flux is zero. Equation (15) is the reason for using a further threshold k to construct a conserved right boundary. An arbitrary curve of speed V_r might have a finite past when its field has a source.

Choose T = R/[4(1+M₁)]. Use good pairs converging to q at t₀. For all sufficiently close pairs the closed moving strip from t₀−T to t₀ between α and β lies inside B_R(q) with positive clearance. Convolve F in spacetime with a nonnegative smooth compact approximate identity of radius ε′. Integrate its divergence over the strip by the moving-endpoint formula. The initial integral of the density is nonnegative and the final one is bounded by ‖F⁰‖∞ (β(t₀)−α(t₀)). The integral of the convolved measure on the strip is at most m(B_R(q)) for small ε′. The boundary fluxes converge in time integral by the Lebesgue point choices and dominated convergence. Thus

```
‖F⁰‖∞ (β(t₀)−α(t₀)) ≥ δ_p T − K₀ m(B_R(q)).
```

Let the terminal width tend to zero. Since K₀ is bounded above uniformly by (4), this proves (14). No assertion about the measure of the strip boundary is required.

## 8. Returning from tangents to the upper-density set

Fix the same original point p. Set d(r) = ρ(B_r(p))/r. Choose a > 0 below its limsup with 4a < c_p. For all sufficiently small r,

```
d(r) ≥ a   implies   d(4r) ≥ a.                                         (16)
```

Otherwise take a violating sequence and (3). The closed unit ball has limiting mass at least a by the closed-set inequality. There is a support point q in that ball. The open ball B₄(0) has mass at most 4a by the open-set inequality, whereas B₁(q) has mass at least c_p by (14). This proves (16). Starting at an arbitrarily small good radius and multiplying by four until the last radius no greater than a given small R shows d(R) ≥ a/4. In particular **all** limits are nonzero and contain the origin in their support. This use of (14) rules out displaced limiting graphs.

By (8), each such support is contained in |x| ≤ M|t| in centered coordinates. For any L > M,

```
ρ({p+(t,x) : |x| ≥ L|t|} ∩ B_R(p)) / R  →  0.                           (17)
```

Indeed use the closed cone intersected with the closed unit ball on a converging subsequence. The only possible intersection with the limit support is the origin, and m has no atom there by the upper growth bound ρ(B_r(p)) ≤ C_p r for small r and the open-ball inequality.

For completeness, partition the good points by a common positive lower bound b for d(r) at all sufficiently small scales, taken from a countable sequence. Fix L′ > L and choose 0 < ξ < 1 so small that whenever |x| ≥ L′|t| and |(t,x)| = 1, the ball of radius ξ about (t,x) lies in |x| ≥ L|t|. Partition further by a common radius below which the lower bound and the upper bound bξ/4 in (17) both hold. Restrict each piece to countably many boxes of diameter less than half that radius. Two distinct points in such a box at distance D with displacement in the narrower cone would give mass ≥ bξD in the ξD-ball around the second, inside the first point's cone and 2D-ball. This contradicts (17) with the chosen bound. Each piece therefore lies on an L′-Lipschitz time graph by extension. The discarded points form an H¹-null set by Section 3.

## 9. The covered set and the actual jumps

At points outside J_ρ the same compactness proof applies, with all limiting productions zero by the bounds on the countable family. Every limit is constant by [AMT, Theorem 1.4], since it is an entire bounded solution, both fields are genuinely nonlinear, and all C² entropy identities follow by density. Thus the mean oscillation over shrinking centered balls tends to zero. Every approximate jump with distinct states has nonvanishing mean oscillation and hence belongs to J_ρ.

For the converse modulo null sets apply [T, Theorem 1.8] to the original solution along the countably many graphs. The hypotheses are strict hyperbolicity, genuine nonlinearity of both families, smooth rectangular coordinates and Definition 1.7, all assumed here. At almost every graph point the graph has a tangent, so the two curved sides in Definition 1.4 can be replaced by tangent half-balls with area error o(r²). At H¹-almost every covered point of J_ρ, (3) also holds with a nonzero coefficient and at least one nonzero m. Equal traces would give a constant blow-up at every scale, contradicting (3). This proves the asserted agreement modulo H¹-null sets. In particular the non-VMO conclusion for weighted ρ requires no identification of a joint envelope.

Finally, any measure ρ as in Section 3 gives zero mass to the part of a σ-finite H¹ set where the upper density is zero. On a finite-length piece restrict first to points with ρ(B_r) ≤ ε′ r for all r below a common radius. Cover this restriction by sets of sufficiently small diameter with bounded total diameter, recenter as balls on the restriction and double the diameters. Then increase the radius classes to cover all points of zero upper density and let ε′ decrease to zero. Moreover each μ_j vanishes on H¹-null sets. One direct proof for the divergence of a bounded field is to cover a compact null set by finitely many small balls with arbitrarily small sum of radii, take Lipschitz cutoffs equal to one there with integral of the gradient bounded by a constant times this sum, and shrink the neighborhoods. Testing the divergence and using dominated convergence proves vanishing on the compact set, hence on every such Borel set by regularity, including for the variation. Weighted ρ therefore also vanishes on these null sets. The individual absolute continuity proved in Section 3 finishes the simultaneous assertion.

These implications leave open the general large-rectangle problem. In particular (5) need not enforce the sign selection on a large box, and positivity and level monotonicity in (1) are used throughout the active tails.

### A candidate point without a two-state jump

For a separate check take the diagonal flux (u²/2, 2v+v²/2) on a small rectangle around zero. Both fields have own-speed derivative one. Use v = 0 and three successive states a, 0, −a in u, for small a > 0, separated for 0 < t < 1 by x = a(t−1)/2 and x = −a(t−1)/2. Continue after t = 1 by the stationary jump a to −a. All three front speeds satisfy the conservation law. The entropy u²/2 with flux u³/3 gives a nonzero production −2a³/3 per unit time on the outgoing ray. A fixed positive rescaling puts the entropy in the unit ball. The vertex (1,0) belongs to J, yet all three states occupy sectors of positive area proportion in every small ball there. No two half-plane constants describe its blow-up. The vertex lies on the front graphs and illustrates the null-set qualification in jump identification.

### Localization in measure

There is a pointwise version on the original, possibly large, fixed chart. Write R(u) for the Riemann coordinates. Let S be the set of points p for which there is a **single** closed nondegenerate subrectangle K = K(p) of diameter ≤ ε such that

```
lim as r ↓ 0 of the average over B_r(p) of dist(R(u),K) = 0.              (18)
```

For Radon ν, the covering conclusion holds on J ∩ S. This intersection and the approximate jump set intersected with S agree modulo H¹-null sets. The non-VMO covering with individual finiteness likewise holds on S. No size bound is required for the values outside the shrinking balls beyond the original compact-chart condition.

Indeed use the dense family and ρ on the full chart. The exceptional differentiation set in Section 3 is fixed before choosing K. For p in S the scaled averages in (18) vanish on every bounded rescaled ball by inclusion in a larger centered ball. Every limiting Young measure is therefore supported in K almost everywhere, by testing the continuous distance function. In the determinant argument one needs only restrictions of smooth pairs to K, available by the extension in Section 2. This gives compactness even at points of S outside J_ρ, where the rescaled control measures converge to zero. All subsequent threshold constructions use the same K for all sequences at that p. The speed bound in (8) is uniform on the fixed chart, and the partition in Section 8 uses only countably many bounds and scales. Apply [T] to the original solution in the original chart on the resulting countably many graphs. This proves the localized conclusions without taking an uncountable union of exceptional sets. Points failing (18) remain outside this argument.

## 10. Why assuming BV would exclude solutions

Here is an explicit check using a coupled flux, with scalar dynamics on one invariant line. This example illustrates the hypotheses. The covering argument above treats both coordinates as variable.

In physical coordinates (u,v) set

```
f(u,v) = (u²/2 + uv, (2+u)v + v²/2).
```

At the origin the Jacobian is diagonal with eigenvalues 0 and 2. The two diagonal derivatives of the Jacobian in either coordinate equal 1, so the derivative of each simple eigenvalue along either coordinate at the origin is 1. The eigenvectors there are the coordinate vectors. By continuity both fields are genuinely nonlinear on a small smooth Riemann rectangle, and both cross derivatives are nonzero there. Such coordinates exist locally by taking a first integral of each of the two transverse smooth eigenvector fields. On v = 0 the system reduces to Burgers for u. Every system entropy restricted to this line has q′(u) = u η′(u).

Fix a sufficiently small A > 0. For n ≥ 1 use a = A 2^(−n), N = 2^n and ℓ = a/N. Allocate a spatial interval of length 4a to this packet, disjoint from the others, with centers accumulating at zero (for example use (4a,8a)). Place N stationary compression centers a distance 2ℓ apart, symmetrically around the packet midpoint. Use +a immediately left of each center, −a immediately right, and zero outside the specified pieces.

* For 0 < t ≤ 1 each half has length ℓ, except the outermost left and right halves, which have length ℓ + a(1−t)/2. The internal −a to +a transitions are stationary.
* For 1 < t < 1+2ℓ/a each half has length ℓ − a(t−1)/2, leaving zero in between pairs. Then set the packet to zero forever.

The spatial width is at most 3a. The moving outer edges have speeds +a/2 on the left and −a/2 on the right. After time one the same holds at each shrinking pair. These are exactly the Rankine–Hugoniot speeds, and each stationary transition has speed zero. There is no jump in the spatial L¹ trace at switching or extinction. Finite truncations are weak solutions and converge locally in L¹ to the stated one. On any front from l to r the production per unit graph time is

```
∫ from l to r of (s−(l+r)/2) η′(s) ds.
```

Subtracting the constant η′((l+r)/2) in this integral bounds its absolute value by ‖η″‖∞ |r−l|³/12. There are O(N) fronts per packet of bounded duration. Thus the sum of their unit-ball majorants is finite by Σ N a³ < ∞, and dominates the limit productions by distributional convergence. In contrast for 0 < t < 1 the variation of the n-th packet is 2Na + 2(N−1)a + 2a = 4Na. The sum diverges, also after integration over any fixed subinterval of (0,1). The mutually disjoint packet interiors show directly that the spacetime variation is locally infinite near the accumulation line. A BV chain-rule proof alone would miss even this small-range example.

## Sources and relation to previous work

* [AMT] F. Ancona, E. Marconi and L. Talamini, [Liouville type theorem and kinetic formulation for 2x2 systems of conservation laws](https://arxiv.org/abs/2502.12840), v2. See (1.10), Theorem 1.4, §3 and Theorem 5.2. Their Goursat fields, Liouville theorem and noncrossing idea motivate the argument. The proof above constructs the coefficients of the threshold equations only after taking limits.
* [DOW] C. De Lellis, F. Otto and M. Westdickenberg, [Structure of Entropy Solutions for Multi-Dimensional Scalar Conservation Laws](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/FeMiArch.pdf), Arch. Rational Mech. Anal. 170 (2003), 137–184, §§4.1–4.2. The scalar argument separates factorization, geometry and centering. We use no scalar classification for the system.
* [T] L. Talamini, [Strong traces for solutions of 2×2 nonlinear hyperbolic systems](https://arxiv.org/abs/2606.23497), v2, Definitions 1.4 and 1.7, Theorem 1.8. The theorem supplies pointwise traces along graphs already obtained. The stronger L¹ trace theorem is unnecessary.
* L. Talamini, [Strong time regularity and decay of L∞ solutions to 2×2 systems of conservation laws](https://arxiv.org/abs/2507.18427), introduction, records the open covering question.
* F. Ancona, E. Marconi and L. Talamini, [On the structure of entropy dissipation and regularity for quasi-entropy solutions to 1d scalar conservation laws and to isentropic Euler system with γ=3](https://arxiv.org/abs/2601.03739), Theorem 6.5. Its concentration result under the Euler hypotheses is stronger in that setting than the covering conclusion here. Our small-box theorem also allows fully coupled characteristic speeds and signed productions.
