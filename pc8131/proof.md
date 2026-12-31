# A Floer bound for the pointed elementary SFT gaps of projective suspensions

A partial answer to [Physics Commons PC-8131](https://openrsi.foundation/openrsi-physics/commons/p/PC-008131/), the pointed version of Chaidez and Tanny's Question 9. References with section numbers are collected at the end.

## 1. Statement and scope

Let M = CPⁿ, n ≥ 2, with Fubini–Study form ω and rational line area λ > 0. Let φ be any smooth Hamiltonian time-one map. Use the suspension Y = Y(φ) with (1,x) identified with (0,φ(x)), stabilizer dt of circle integral one and two-form ω on the fibers, zero on the suspension direction. For each integer k ≥ 1 set

    σₖ = (genus bound 0, one point, relative degree k),
    Gₖ(φ) = g_{σₖ,k}(Y).

Here the relative group of a slab is H₂(I × Y, ∂I × Y) ≅ H₁(Y) ≅ Z, identified by pairing the positive boundary with dt. The last isomorphism follows from simple connectedness of M. The two-form class is rational since restriction to a fiber identifies H²(Y) with H²(M), by a Hamiltonian trivialization and H¹(M) = 0. Use the same identification for intergraphs.

We use the nonconstant-curve convention of [CT, Definition 4.3] componentwise, as in their use of the component bound in Lemmas 3.14 and 4.6. In particular a point must lie on a nonconstant image. Every upper bound below supplies such an image. The lower test in Theorem B needs this convention. Admitting a free disconnected constant sphere to carry a mark would erase the point condition on every nonempty curve and invalidate that test.

Use Hamiltonian Floer homology over the field of two elements, with the grading and action in Ginzburg–Gürel [GG]. For any smooth one-periodic F generating φᵏ, write cⱼ(F) for the spectral number of the unique nonzero class αⱼ in degree 2j − n. Put N = n + 1 and set

    D(F) = min over 0 ≤ j < N of (cⱼ(F) − c_{j−n}(F)).

**Theorem A.** For every k and every such F,

    0 ≤ Gₖ(φ) ≤ D(F) ≤ nλ/(n+1),                 (1)
    Gₖ(φ) ≤ γ(φᵏ).                               (2)

Here γ is the spectral norm defined by the infimum over generating paths, with the above coefficients. More precisely, the gap at width ε > 0 is at most kε + D(F). No bound on derivatives of iterates, isolation of periodic orbits, regularity of the prescribed almost complex structure, or periodic approximation of φ is assumed in (1)–(2).

**Theorem B.** Set k = 1. If φ has exactly n + 1 fixed points, all nondegenerate at time one, then

    G₁(φ) = D(F) = γ(φ)
          = length of the shortest closed arc containing
            all fixed-point actions in R / λZ.               (3)

The arc formula for G₁ also holds for every diagonal projective unitary map, allowing repeated eigenvalues. In particular the constant nλ/(n+1) in (1) is optimal at k = 1. For k > 1, when the formula applies to φᵏ it computes G₁(φᵏ). The corresponding bound for Gₖ(φ) from (1) can be strict, as Section 6 illustrates.

**Consequences for vanishing.**

1. Gₖ is nonincreasing and tends to zero whenever γ(φᵏ) tends to zero along a subsequence. The unpointed auxiliary curve used to compare successive degrees is proved in Section 6. For a projective pseudo-rotation in the sense of [GG] (exactly n + 1 periodic points), [GG, Theorem 5.1] and (2) at degree one give positive lower density of k with G₁(φᵏ) < δ, at least Cδᵈ for 0 < δ ≤ λ with the constants of that theorem. This use of [GG] allows degenerate pseudo-rotations. Section 6 also gives Gₖ ≤ 2λ / floor(k^(1/n)) for every k ≥ 2ⁿ in this case.
2. A separate test uses only the action residues of a return map. If for some q ≥ 1 all periodic points of φ are fixed by φᑫ and their actions for that return have at most r distinct residues, the infimum is zero. For r ≥ 2 and every integer L ≥ 2 Gₖ(φ) ≤ 2λ/L for every k ≥ q L^(r−1). This includes every φ with finitely many periodic points. See Section 6 for a version needing only finitely many powers per estimate.

The new step is the comparison with the **supremum over structures and point locations** in [CT]. The Floer cap operation and the pseudo-rotation recurrence input are from [GG]. Spectral length is from [AS] and the sharp projective spectral norm bound is from [KS]. The claims of sharpness here concern the pointed ESFT gap. Chaidez–Tanny prove vanishing for Hofer near-periodic systems under their hypotheses, including projective torus rotations [CT, Theorems 5.10, 5.15 and Section 5.6, Example 5.31]. Çıneli–Seyfaddini [CS] prove a strong closing theorem for γ-rigid maps. No converse to a closing theorem is used here. This leaves open vanishing for arbitrary φ. In particular a uniform upper bound independent of k gives no decay by itself.

## 2. The Floer inputs

Use ι(X_F)ω = −d_M F and the action

    A_F(x̄) = ∫ F(t,x(t)) dt − ∫_{cap of x̄} ω.

Write Y(F) in Hamiltonian coordinates (t,x) with two-form

    β = ω − dF ∧ dt,       R = ∂t + X_F.

Indeed (t,x) maps to (t,(φ_F^t)⁻¹x) in the suspension of φ_F¹. This is smooth across the seam for periodic F. The completion of a product slab has form Ω = dr ∧ dt + β on R × Y(F). For a split structure J₀ send ∂r to R and use a regular time-dependent compatible J_t on the vertical tangent space. For an unparametrized cylinder with one orbit of degree one at each end, projection to (r,t) is holomorphic, proper and of degree one. It is a biholomorphism. In these coordinates the cylinder is the graph of

    ∂r x + J_t(x)(∂t x − X_F(t,x)) = 0.                    (4)

Regularity of (4) for nondegenerate F uses [FHS, Theorem 5.1(i)] with identity twist, compact M, compatible time-dependent structures and their Hamiltonian −F to match the sign of X_F.

Fix a capped orbit x̄ at the negative end. Cap the positive orbit y with the induced cap to get ȳ, using the projection to M of the cylinder. At arbitrary J the same convention uses the oriented compactified cylinder, with its ends identified by target time. The cap is taken modulo zero area and zero Chern number. For the slab [a,b], Stokes' theorem and [CT, Definitions 3.7–3.8, Lemma 3.12] give

    E_Ω(u; [a,b]) = b − a + ∫ u*β
                  = b − a + A_F(x̄) − A_F(ȳ).             (5)

In fact the integral of dr ∧ dt inside the slab is b − a by degree, even with folds. On the two infinite ends only β counts toward this area. The negative puncture in the target is the Floer **input** for (4). This convention also explains why a sphere of positive degree consumes positive index.

Here are the standard inputs from [GG, Sections 2.1–2.4, Example 2.3, equations (2.8)–(2.11) and (5.1)–(5.2)].

- The manifold is closed and strictly monotone, with minimal Chern number N. Each graded chain group for nondegenerate F is finite dimensional since recapping changes degree by 2N in absolute value. The differential counts (4) with index difference one modulo translation. The nonzero homology groups are precisely the one-dimensional groups of degrees 2j − n.
- Counting index-difference 2n trajectories of (4) with x(0,0) a generic prescribed point induces quantum multiplication by [pt]. The hyperplane acts by αⱼ ↦ α_{j−1}, and its nth power is [pt]. Thus the operation sends αⱼ to α_{j−n}. Generic regular data and a regular evaluation value may be chosen simultaneously in the countably many relevant classes. The prescribed point here is initially a **fiber** constraint at a fixed domain location.
- Recapping, filtration preservation by the hyperplane operation and the min-max characterization give

      c_{j+N} = cⱼ + λ,     c_{j−1} ≤ cⱼ,
      cⱼ = min over representing cycles of the largest action present.

  For the last equality first take nondegenerate F. For general F use continuity of the selectors. Floer duality on CPⁿ gives γ(φ_F¹) = inf (cₙ(H) − c₀(H)) over H with the same time-one map. In this grading the unit and point groups are each one-dimensional. Time reparametrization to a periodic generator, if needed, preserves the difference by normalized path invariance.
- In particular D(F) is λ minus the largest of the N consecutive differences c_{j+1} − cⱼ, since c_{j−n} = c_{j+1} − λ. The differences sum to λ. Equivalently D is the minimum covering arc length of the N selector residues, with a repeated residue allowed and with length zero for a singleton. This is the spectral-length construction of [AS, Definition 28] in this grading. Indeed a sum of classes in distinct degrees has selector the largest of their selectors by projection to the graded summands in the recapping convention used here. Thus the essential spectrum here consists of the cⱼ and their translates by multiples of λ. The last bound in (1) follows from averaging the spacings, compare [KS, Proposition 15 and Theorem G(2)] on the Floer side. The choice j = n gives (2) once the ESFT comparison is proved.

## 3. A point in the completed slab with fixed split ends

First assume F strongly nondegenerate (all iterates nondegenerate). Fix a finite slab [a,b], a split regular J₀ as above and an Ω-compatible J equal to J₀ outside a compact set. The interior need not preserve the fibers. For **every** P in the completion we claim existence of a possibly disconnected curve of total genus zero containing P with one positive and one negative end, both of period one, and

    E_Ω ≤ b − a + D(F).                                      (6)

The finite-energy condition here and below is the two-part condition of [CT, Definitions 3.7–3.8]. During the count enlarge the slab once so all variations are in its interior. This makes the area for this larger slab nonnegative. Equation (5) converts back by subtracting exactly the added width.

### 3.1. Regular counts

For capped endpoints let I = μ(x̄) − μ(ȳ) in [GG]'s convention. Use a free interior mark and quotient by domain automorphisms preserving the two ends. Equivalently fix the mark at z = 0 on the domain cylinder C = R × (R/Z), by the unique translation and rotation. See [CT, Remark 6.10]. The unmarked index is I. One mark adds two dimensions and meeting P removes 2n + 2, leaving I − 2n. To verify the sign and shift, deform the symbol and zero-order terms to those for a graph in the same capped class with the same asymptotics. One can straighten the degree-one base projection by interpolating a lift of its difference from the identity. Allow end rotations in this homotopy and follow the asymptotic orbits with their phases. The vertical Chern term stays fixed by the cap relation. In the split operator the horizontal block is the ordinary cylinder Cauchy–Riemann operator with independent limiting constants. It is surjective with two real kernel dimensions, as seen by Fourier expansion.

The vertical block is the Floer operator of index I. Removing the domain translations gives the stated index. Equivalently one can use the punctured index formula [CT, Section 6.1]. The horizontal tangent summand is trivial and the vertical relative Chern term is determined by the caps. A smooth reference graph in the capped class suffices for the index calculation.

Every cylinder in this count is simple. In fact on either sufficiently far split end projection is holomorphic, proper over the open target half-cylinder and of total degree one. All local degrees there are positive, so over that half-cylinder it is a single graph. This also gives injective points. Each cylinder crosses the interior slab, with injective points there by density on a simple curve. Regularity for generic interior changes of J and for paths fixed at the ends follows by the simple-curve transversality argument [CT, Propositions 6.11–6.12]. In the universal equation a cokernel element pairs to zero against variations supported around each such injective point, so it vanishes there and then everywhere by unique continuation. This uses only variations in the open slab and works with fixed split ends.

Apply Sard transversality also to the mark evaluation, varying the target point, or a path of target points, independently. At the initial pair take J₀ and P₀ = (0,0,p) for a generic p in M. Regularity there follows from the split blocks and the regular evaluation in Section 2. We may enlarge the slab to include both target points. Homotopies can be chosen generic relative to regular endpoints.

### 3.2. Compactness and possible boundaries

Consider fixed regular data at I = 2n and a regular one-parameter deformation at I = 2n or 2n − 1. For fixed endpoints and cap relation, (5) bounds the area on the enlarged slab. The sum of the two end periods is two, bounding the second energy by [CT, Lemma 3.12(c)]. Apply [CT, Theorem 3.21]. A mark in a fixed compact subset stays on the central level, possibly on a bubble. Since dt is closed, each punctured component has matching total periods at its two sides. All periods are positive integers and the total is one. Consequently a building consists of one cylinder through each level and possibly spheres. No split into several punctured components or planes can occur.

Each nonconstant sphere has area a positive multiple of λ and Chern number at least N. This follows by projection to M and exactness of the remaining terms, also on the split ends where the sphere projects constantly to the base. Index additivity, or just recapping in (5), shows that if any spheres occur the sum of unmarked cylinder indices is at most

    2n − 2N = −2.

The central unmarked cylinder has index at least −1 along a regular path, and at least zero for fixed regular data. Every nontrivial end cylinder has index at least one by regularity of (4) and free translation. This excludes spheres even when the marked point might have been on one. Constant ghosts without nonconstant bubbles do not produce another boundary here, by genus zero, one mark and stability.

After dropping trivial end levels the central **marked** cylinder must now have I at least 2n for fixed data and at least 2n − 1 on a path. Hence the fixed counts at 2n and path counts at 2n − 1 are compact and zero dimensional. The path moduli at 2n are one dimensional. Their only extra boundary consists of one index-one Floer trajectory at one end and a path solution of index 2n − 1. All possible intermediate cappings are fixed by gluing to the original cap. Only finitely many generators occur in each required degree.

### 3.3. Why a break counts once

Here we give the regular gluing detail used in the count. It is local at a single break with simple orbits. Compare the regular cylinder argument in [W, Lecture 10, Sections 2.5–2.6] and the local gluing model in [P, Sections 2.14 and 5]. Those references discuss contact settings. The following reduction explains the use of ordinary Floer gluing in this stable setting, including the parameter and point. **If the time-one complex has just n + 1 generators before recapping, this entire step is unnecessary**. All generators then have the same parity by Section 2, so an index-one end trajectory is impossible.

**Coordinates at a break.** Take a broken pair, say with a trajectory at the positive end. Keep the central mark at zero. On the domain write the base of the central map as B(z) = z + w(z), using a complex-valued lift w for the difference. The lift exists since the two maps have the same winding. Use the cylinder domain coordinates z = s + it. On sufficiently far tails w is holomorphic and tends to complex constants. Choose S large so both tails |s| > S lie strictly in the split region. There the horizontal equation is just the ordinary Cauchy–Riemann equation, independently of the vertical map. The following choice of variables leaves an **exact** Floer equation on the long end.

- Use W^{1,p} variables for p > 2. For w allow independent constants at infinity with a small positive exponential weight on the remainders, as in [CT, Section 6.1.1]. Restrict to w holomorphic on |s| > S and take the horizontal equation only on |s| ≤ S. This eliminates a surjective linear row. Indeed any weighted right side on the tails extends by zero, and the full horizontal Cauchy–Riemann operator with free constants is onto for a weight below 2π (integrate the zero mode and use the decaying inverses for the nonzero modes). A bounded right inverse follows by fixing the common additive constant. Thus this restriction preserves the kernel and cokernel of the full linearized problem.
- Choose a cylinder diffeomorphism h equal to the identity on |s| ≤ S + 1 and to B near both infinities. For example use z + χ(s)w(z), with χ rising to one on collars sufficiently far out and sufficiently slowly. The derivative of w is small there and w is bounded, so the derivative of χw has norm less than one. The same construction works in a neighborhood, smoothly in w on the collars by interior holomorphic estimates. Write the fiber variable as v(h(z)), in the global Hamiltonian trivialization. Express its equation in the h coordinate. On the core this changes nothing, on the transition it uses the pushed-forward domain complex structure and B composed with the inverse of h, and on the remaining tails it is literally (4) in target coordinates. This gives smooth equations on the indicated Sobolev spaces. In particular there is no composition of a varying rough map with a varying diffeomorphism in the equation on the transition. All changing coefficients there come from w restricted away from |s| = S, where holomorphic estimates control all derivatives. The point equation is unchanged.
- At a smooth solution the linear variable change is invertible because the variation of the old fiber map is the pullback of the variation of v plus dv applied to the variation of h. The limiting term in this last summand is the derivative of the asymptotic orbit times the change in time phase. It is precisely the allowed phase variation in the original free-end chart. After subtracting that reference variation the remainder decays exponentially at a smooth solution. One may take **unweighted** W^{1,p} fiber differences from the limiting orbits in these coordinates. To see this, on either tail the linearized vertical equation is ∂s + A(s) with A(s) tending exponentially to the invertible self-adjoint Floer asymptotic operator A. Use a weight smaller than both spectral gaps and the decay rates. The index and kernel are unchanged on removing the weight. Indeed on a full cylinder ∂s + A has a bounded inverse from Lᵖ to W^{1,p}, obtained by integrating the positive and negative spectral parts in their decaying directions. For clarity, L² invertibility follows by Fourier transform in s. For data on a unit strip, the L² output on strips at distance d ≥ 2 decays exponentially by the spectral gap. Interior elliptic estimates and the two-dimensional local W^{1,2} embedding into every finite Lᵖ upgrade this to W^{1,p} on unit strips, using also the local Lᵖ norm of the data on nearby strips. Summation by convolution gives the Lᵖ estimate, also for small exponential weights. Cutting off on a far tail, the difference A(s) − A is small as an operator W^{1,p} to Lᵖ and is absorbed by the inverse series. This proves weighted decay for unweighted kernel elements and for solutions with compactly supported data. The same cutoff inverses and the elliptic estimate on the compact part give closed range (or conjugate the small weight, a small bounded perturbation of the Fredholm operator). Thus regularity transfers. No asymptotic translation mode remains in the fiber.

In particular the central equations including the path variable and incidence condition have **invertible** linearization at this isolated regular path solution. The end trajectory in graph coordinates also has invertible linearization upon imposing one slice transverse to translation. One can take a smooth compactly supported integral pairing with a cutoff times its nonzero s derivative. The base coordinate identifies the two sides of a simple orbit uniquely, leaving no free phase to match.

**Local collar.** Translate the end trajectory out by R and cut the two graphs together on a unit strip about R/2 using a smooth cutoff in an exponential chart along the common orbit. Keep the central base variable and parameter. The equation and translated slice have defect tending exponentially to zero by exponential convergence. At each large R the linearization with slice has a uniformly bounded inverse. Here are details of the uniform assertion and of exhaustion of the end of the moduli space.

1. Take two cutoffs whose squares sum to one, supported respectively toward the core and the translated trajectory, changing between R/3 and 2R/3 with derivatives O(1/R). Cut the data, extend by zero, apply the two fixed inverses, translate back and patch with the same cutoffs. Only the vertical rows are cut. Horizontal, mark and parameter belong entirely to the first block, the slice to the second. The commutators are bounded by a constant times 1/R. On the overlap both graph operators differ from the common asymptotic operator by a quantity tending to zero uniformly from W^{1,p} to Lᵖ. On their own supports away from the overlap they agree with the corresponding component operator up to the same vanishing error, using parallel identifications near the orbit. Thus the patched inverse works on both sides up to operator norm o(1), and the inverse series applies.
2. In a fixed small ball the derivative of the nonlinear equation is uniformly Lipschitz in these charts. On the tails this is the W^{1,p} product and continuous embedding estimate on unit strips with uniformly smooth coefficients, and the core is fixed. The inverse function argument therefore gives one and only one nearby exact solution for each large R with that slice. It depends continuously on R, smoothly for finite R in the usual local charts.
3. Conversely, for any sequence converging to the broken pair, translate the end graph to satisfy the slice. The required small adjustment is unique by transversality. The translation distances tend to infinity. For convergence of the base variables on the tails, choose far circles on the central limit inside the split part. Over a still farther target half-cylinder the projection for each nearby curve is a biholomorphism by degree one. A circle there lifts close to the corresponding central circle, and separates the relevant puncture from the mark. Hence after increasing S the domain tails stay split. The maximum principle applied at the removable puncture to differences of w, followed by Fourier decay after subtracting the constants, gives convergence in the horizontal norm. Fixing the mark and the two punctures removes the domain reparametrizations on the central component.
4. In the vertical graph variables there is smooth convergence on compact parts of both components. On the intervening long strip the graphs are uniformly close to the intermediate orbit away from the two ends of the strip by building convergence (otherwise translation would extract another nontrivial level or a bubble). To see norm control independent of strip length, write the difference ξ from the orbit in exponential coordinates. For small sup norm η Taylor expansion gives |(∂s + A)ξ| ≤ Cη(|ξ| + |∇ξ|). Apply the full-cylinder inverse above to ξ cut off to zero on the two outermost unit strips. Absorb the small multiple of the cut-off norm. The remaining bound is a constant times the norms on those two strips, as small as desired by taking long fixed tails on the limiting components before passing to the sequence. The same one-sided argument controls the unbroken outer tails. This gives closeness to the pregluing in the inverse function neighborhood. It also shows that the slice parametrizes the entire end. Indeed two translates both close to the same nonconstant trajectory must differ by a small amount, since a nonconstant finite-energy trajectory has no translation symmetry and tends to its orbits at infinity.

The negative-end case uses the translated graph at −R with the cutoffs reversed. This proves a single half-open collar per broken pair. The argument uses neither a multiple-cover count nor an identification of the arbitrary central cylinder with a Floer graph.

### 3.4. Extraction from the count

Let U₀ and U₁ count the two fixed regular pairs at I = 2n and K the path solutions at I = 2n − 1, always with the point. Counts are modulo two, with the capped generators as basis. The compactified one-dimensional spaces above give

    U₁ − U₀ = ∂K + K∂.                                         (7)

The end differential is the same at both ends and along the path because J₀ is fixed there. Equation (7) uses **no** assertion that K preserves action. The split operator U₀ is precisely the point operation of Section 2 because the graph meets (0,0,p) exactly when its Floer solution passes through p at (0,0).

Choose a cycle Z of class αⱼ realizing cⱼ. By (7), U₁Z represents α_{j−n}. At least one surviving output ȳ has action ≥ c_{j−n}. Some input x̄ of Z contributes to it and has action ≤ cⱼ. This is an actual cylinder of area at most b − a + cⱼ − c_{j−n}, by (5). Minimize over j. The direction of the output inequality is important.

Approximate any desired compact perturbation and point by regular pairs supported in a common enlarged slab. There are finitely many endpoint generators in the two specified degrees. Take a subsequence and use the same compactness bounds. Retain all nonconstant central components, including any spheres, separated at nodes. A point on a constant tree also lies on a neighboring nonconstant image. The mark is in a compact set. The one central cylinder carries degree one and the sum of genera is zero. The discarded end levels have nonnegative β-area, so the central area is no larger than the bound on the enlarged slab. Subtract the extra width using (5). This proves (6) for every pair with fixed split ends. This last limiting argument needs no regularity of the limiting components.

## 4. From the split ends to the supremum in PC-8131

This step treats the entire extension in [CT, Definition 4.18], including in the presence of degeneracies. It is useful to keep the area bookkeeping explicit because a compatible structure in [CT, Definition 3.3] need only be cylindrical **outside a compact subset of the completion**.

Fix k, ε > 0 and X = [−ε,0] × Y(φ). Test an arbitrary inner Morse–Bott intergraph W in X. Write its two boundary heights as l < u, both between −ε and 0. In the Morse–Bott case one can also take W = X. Fix any J on its completion allowed by [CT] and any point P of W. The construction even works for P in the completion.

### 4.1. Normalize the time cover

Take the k-fold time cover. With lifted time t of period k, use

    τ = t/k,         ρ = kr.

The return is φᵏ, dr ∧ dt = dρ ∧ dτ, and the pulled-back stabilizer is k dτ. In the new coordinates use the stabilizer dτ. This changes the unit of period upstairs. It does not change the two-form on the completion. For a lifted graph replace its defining height by k times the lifted height. The translated normal coordinate is multiplied by k as well. The cylindrical condition persists because the rescaled normal and the new Reeb generator differ by constant positive factors from the old ones, and [CT, Definition 3.1] permits the positive factor in the complex structure. Morse–Bott cleanness persists because a return at normalized time h upstairs lies over the return at kh downstairs, with the same local fixed-set equation. Every orbit downstairs of period kh lifts closed since its winding is kh. The lifted orbits in normalized time have integral periods. In fact closure upstairs requires downstairs winding divisible by k.

Identify this product completion using any periodic generator F of φᵏ as in Section 2. Choose strongly nondegenerate F′ arbitrarily close in the smooth topology [CT, Lemma 2.40 and Example 2.44 applied to the product with graph height −F], and set d = sup |F′ − F|. The symplectic identification into the F′ coordinates takes

    (ρ,τ,x) ↦ (ρ + F′(τ,x) − F(τ,x), τ, x).

Pulling back dρ ∧ dτ + ω − dF′ ∧ dτ verifies the sign. In these coordinates the lifted W is an intergraph with boundary heights in [−kε − d, d]. Its form, its stabilizers and the given lifted J are transported by this identification.

### 4.2. Insert collars and stretch

Thicken that intergraph by A on **each** side in the ρ direction, calling the result V. Choose A large enough that the lifted J is cylindrical in neighborhoods of both new boundaries and beyond, and that a chosen lift of P is in the interior away from these neighborhoods. Graph completion and translation identify the two completions [CT, (2.9)–(2.13)]. Given η > 0 put V strictly inside the outer product slab

    [−kε − d − A − η, d + A + η] × Y(F′).

Use the given structure on V. On each complementary cobordism use a compatible structure matching it cylindrically along the common boundary, and matching a regular split structure for F′ on the outer end. This extension exists by contractibility of the compatible fibers, leaving matching collars fixed. Stretch both inner interfaces as in [CT, Section 3.4]. In a cylindrical collar one may simply increase the normal coordinate length by a smooth increasing reparametrization equal to a translation near each edge. Pullback preserves compatibility since it scales the normal–Reeb block by a positive factor and leaves the vertical block unchanged. Outside the slab the resulting structures have fixed split ends.

Apply (6) for each finite stretching length with the same lifted point. The area bound for the outer slab is

    kε + 2d + 2A + 2η + D(F′).                                  (8)

This bound holds independently of the stretching length. The positive period total is one, genus zero. The curves have a single punctured cylinder and at most the bound (8) divided by λ additional nonconstant closed components, since each such component costs at least λ and the structure is cylindrical outside the outer slab. The second energy is bounded by two there. All interfaces are Morse–Bott. Thus neck compactness [CT, Theorem 3.24, compare Lemma 4.13] applies. Equivalently use the marked version and pass to a subsequence on the finitely many components. The genus bound applies after separating nodes. At a graph the pullback of the stabilizer is dτ and the graph two-form differs from the original vertical form by an exact term, so all graph classes remain rational.

Keep all nonconstant components in the completion of V. They contain the lifted point for the same reason as in Section 3.4. The globally defined closed form dτ gives equality of the total periods on the two sides of **each** layer by Stokes, including in each of the complementary cobordisms. Matching starts with total one outside. All positive punctures have positive integral period, so there is exactly one positive and one negative puncture of period one in the retained level. Closed components contribute zero relative class.

Area is additive across the matched levels by [CT, Definition 3.18] and the surface-class pairing. Indeed the boundary terms on a common graph cancel, and the intermediate symplectization levels contribute their boundary two-form areas. Equivalently cut at the asymptotic orbits and glue the compactified surfaces. The common two-forms are closed and restrict to the matching graph forms. The limiting total cannot exceed (8). Every discarded level has nonnegative area since the structures on those cobordisms are cylindrical outside their compact pieces, and symplectization levels are cylindrical throughout. This proves (8) for the retained level measured on V.

For the **original lifted intergraph**, subtract exactly 2A by [CT, Lemma 2.38], since the conformal constant is zero and both period totals equal one. No lower bound on the energy of that individual J on the unthickened piece was used. Its admissible area is therefore at most

    kε + 2d + 2η + D(F′).                                      (9)

Project the maps to the original completion of W. The projection is locally symplectic and the prescribed complex structure upstairs was pulled back. In the end integrals the boundary two-forms are pulled back as well. Integrating over the same domains retains any image multiplicities and gives the same area. The auxiliary energy remains finite under the constant change of normal coordinate and stabilizer. The positive period total is now **k**. The projected family has relative degree k, total genus zero and the prescribed mark. A disconnected domain is allowed in [CT, Definition 4.3]. All retained components are nonconstant.

### 4.3. Order of operations

For this W, J, P, estimate (9) bounds the infimum over the specified curves at cutoff k and at any larger cutoff S. Let η decrease to zero and F′ tend to F, using continuity of the finitely many selectors. The resulting bound kε + D(F) is uniform in W, J, P and S. In particular A was allowed to depend on the data and has canceled. Take first the supremum over J and P [CT, Definition 4.8], then the one over inner Morse–Bott graphs and S > k [CT, (4.4), Definition 4.18]. There is no need to approximate a boundary value of the length spectrum from below. Finally take ε down to zero for this **fixed** k and σₖ [CT, Definition 4.20]. Nonnegativity follows from [CT, Proposition 4.19(a)] or from testing structures cylindrical off the compact slab. This proves (1)–(2). Only now may the degree vary in the outer infimum.

## 5. Sharpness at degree one

First let F be strongly nondegenerate and have exactly N fixed points. There are N generators before recapping and N nonzero homology classes per grading period of 2N. Therefore the differential vanishes, all generators have the same parity and there is exactly one capped generator in each degree 2j − n. Its action is cⱼ. This uses only graded dimension and the Floer computation in Section 2. It requires no assumption on how many orbits occur at larger periods.

Choose a split regular structure on the slab and a point over a fixed interior base location, generic in its fiber. Every allowed degree-one curve must have a puncture by its relative class. It has just one punctured component because all periods are positive integers and each punctured component has equal period totals. Genus zero forces that component to be a cylinder. Any closed nonconstant component is a sphere of area at least λ, and a split graph cylinder has area at least ε. If no such sphere occurs, the cylinder itself must meet the point. Its base projection is biholomorphic, and regular evaluation for (4) rules out index difference less than 2n, including a trivial cylinder at a generic point. One can shift r to put the base location at r = 0 and choose its time to be zero. For input αⱼ and output αᵢ this gives i ≤ j − n. Therefore

    E_Ω ≥ ε + cⱼ − cᵢ ≥ ε + cⱼ − c_{j−n} ≥ ε + D(F).

The sphere case costs at least ε + λ. This lower test works also at any slightly larger cutoff since the degree fixes the sum of periods. With the upper bound already proved it gives equality at width ε, and in the limit G₁ = D(F). The selector residues now exhaust the fixed-point action residues. Since G₁ ≤ γ ≤ cₙ(H) − c₀(H) for every lift H, to conclude equality with γ one also needs a lift realizing the best cut, or an equivalent argument.

**Realizing the cut.** This is the projective loop shift underlying the averaging method of [KS, Proposition 15]. We include the elementary calculation for these generators. A loop of projective rotations multiplying the first homogeneous coordinate by exp(2πit) has a fixed point on the opposite coordinate hyperplane. There its derivative rotates just the one complex normal line once. Changing the Hamiltonian path by this loop on the left carries the capped generators bijectively to those of the new path after choosing a lift to cappings. Here are details to make clear which invariance is required.

For a Hamiltonian loop g_t and its generator K, the changed Hamiltonian is K(t,x) + F(t,g_t⁻¹x). Map a loop x(t) to g_t x(t). For its cap choose a cylinder from the constant loop at the indicated fixed point to x, with the initial constant cap, representing the prescribed capping. This is possible by simple connectedness. Apply g_t along the cylinder and use the same initial constant cap. The change of area is the boundary difference of the integrals of K along the transformed loops, by ι(X_K)ω = −d_M K. Hence the action changes by the same constant ∫ K(t,fixed point) dt for all capped generators. The construction is invertible and respects cap equivalence, since on CPⁿ the area detects the sphere class.

In trivializations extending over the two caps, Dg_t has the same loop winding along the cylinder as at its constant end. The linearized flow is multiplied by this loop, so its Conley–Zehnder index shifts by two in absolute value, with common sign. This is the defining loop property of that index (also seen by the single rotating complex line). Use either direction and powers of the loop. For minimal generators this cyclically shifts the list cⱼ by any integer number of positions, up to an additive constant. Thus some lift H has cₙ(H) − c₀(H) = D(F). This gives γ ≤ D(F) and proves (3) in this case.

If only the fixed points are nondegenerate, smooth strongly nondegenerate approximations preserve their number by local continuation and compactness. The selectors converge. The gaps converge as well by [CT, Proposition 4.21(g)] in both directions. Here the graph cost is at most the uniform difference of generators as in Section 4.1, the conformal constant is zero and the period stays one. The norm equality follows from (2) and the same path-loop argument at time one, which uses no higher-period nondegeneracy.

For a diagonal unitary map write its phases as exp(2πiθᵢ), 0 ≤ i ≤ n. In the projective normalization the coordinate actions, up to a common shift, are λθᵢ modulo λ. This follows from the diagonal moment Hamiltonian λ Σ θᵢ |zᵢ|² / Σ |zᵢ|², cf. [GG, Example 3.2]. First choose pairwise irrational differences. Then the map is strongly nondegenerate with exactly N fixed points. Approximate any phase list by such lists and use the same gap continuity and continuity of the shortest arc. The latter length changes by at most twice the maximum circular displacement, by enlarging each end of a covering arc. For equally spaced residues the length is nλ/(n+1), whereas coincident residues give zero. This explains how a finite-order example can attain the largest single-turn gap and still have vanishing infimum.

## 6. All later degrees and a finite return test

There is an additional advantage to using the stipulated disconnected domains. The gaps form a decreasing sequence in the weak sense

    G_{k+1}(φ) ≤ Gₖ(φ),      Gₖ(φ) ≤ min_{1 ≤ j ≤ k} γ(φʲ).   (10)

Here the class changes, so ordinary monotonicity in the cutoff alone would not suffice.

**An unmarked curve.** In Sections 3–4 take degree one and replace the point by a mark required merely to lie over a given base location (r,t). This is a compact fiber of real codimension two. The expected dimension is now I for a fixed pair. Regularity follows by varying the base value in its two dimensions. At the split starting pair the operator counts index-zero trajectories with (r,t) fixing the parametrization. These are precisely the stationary trajectories, each counted once, since nonstationary regular trajectories have index ≥ 1. Hence the split operator is the identity.

For clarity, the path counts now have I = −1 and the paths between the fixed counts have I = 0. Bubbling would leave cylinder index at most −2N, below the path lower bound −1. A break again requires a single index-one end and a central path curve of index −1. Section 3.3 applies with just the two base evaluation rows in the central operator. The counterpart of (7) thus takes a cycle to a homologous cycle. Use the **same** class on input and output in Section 3.4, so the action bound is cⱼ − cⱼ = 0. Forget the mark. In Section 4 one needs no specific location in the inner level for this unmarked curve because period conservation guarantees the cylinder is retained. The resulting bound for the unpointed degree-one gap on width ε is ε, with period cutoff one. Its limit is zero. This is a nonzero relative class, so an empty curve would not work.

Take disjoint union with this unpointed type [CT, Proposition 4.21(c)], retaining the original marked point. Period totals, degrees and genus bounds add. This proves the first inequality of (10), and (2) gives the second. Equivalently one can take the union before the two suprema using the degree-one construction for the same inner graph and J. A consequence is that **Gₖ tends to zero** for every γ-rigid map. In particular the infimum of PC-8131 vanishes there. For an involution with diagonal entries 1 and −1 both present, G₂ = 0 by (2) and hence G₃ = 0, while G₁(φ³) = λ/2 by Section 5. Thus equality after passage down a time cover really can fail.

**A quantitative test.** Take q ≥ 1 and let ψ = φᑫ. Fix a periodic generator H for ψ. Suppose the actions modulo λ of its fixed points take at most r values. Suppose first r ≥ 2. For an integer L ≥ 2 assume just

    Fix(ψᵐ) = Fix(ψ) for 1 ≤ m ≤ L^(r−1).

Subtract one residue from the list and divide by λ to obtain at most r − 1 circle coordinates. Among multiples 0 through L^(r−1) two lie in the same box of the partition with L equal half-open intervals per coordinate. Their positive difference m has all coordinates within 1/L of zero on the circle. By homogeneity of capped action under iteration [GG, Section 2.1], every action of the m-fold iterated generator is now in a common closed arc of length ≤ 2λ/L modulo λ. The fixed-set assumption ensures there is no additional orbit to check for that iterate. Spectrality on the rational manifold puts every selector residue in this same arc even for degenerate orbits. Equations (1) and (10) imply

    Gₖ(φ) ≤ 2λ/L for every k ≥ q L^(r−1).                    (11)

For r = 1, spectrality directly gives D(H) = 0 and Gₖ = 0 for k ≥ q. If φ has finitely many periodic points one may take q to be the least common multiple of their least periods. No classification of such maps is needed. For a pseudo-rotation in [GG]'s sense one has q = 1 and can take r = n + 1. Thus for every k ≥ 2ⁿ,

    Gₖ(φ) ≤ 2λ / floor(k^(1/n)).

This all-degrees estimate uses simultaneous approximation of **differences** of actions and the extra unmarked curve. The spectral recurrence of pseudo-rotations itself is already in [GG]. Under the original hypotheses on an arbitrary Hamiltonian map, extra periodic orbits can enter and the arc argument gives no general decay. Also, (1)–(2) are upper bounds. Non-recurrence in γ would not disprove the conjecture.

## Sources and comparison

- [CT] Julian Chaidez and Shira Tanny, [Elementary SFT Spectral Gaps And The Strong Closing Property](https://arxiv.org/abs/2312.17211v1). Question 9, Sections 2–4 for conventions, transversality in Section 6.1 and periodic examples in Section 5.6. All numbering refers to this version.
- [GG] Viktor L. Ginzburg and Başak Z. Gürel, [Hamiltonian Pseudo-rotations of Projective Spaces](https://arxiv.org/abs/1712.09766v2). Sections 2.1–2.4, 3 and 5.1. The ordinary Floer point operation and the recurrence theorem are inputs.
- [KS] Asaf Kislev and Egor Shelukhin, [Bounds on spectral norms and barcodes](https://arxiv.org/abs/1810.09865v1). Proposition 15 and Theorem G(2) for averaging and the sharp spectral norm bound over the field of two elements.
- [AS] Marcelo S. Atallah and Egor Shelukhin, [Hamiltonian no-torsion](https://arxiv.org/abs/2008.11758v2). Section 4, Definition 28 and Lemma 31 for spectral length and its comparison with the norm.
- [CS] Erman Çıneli and Sobhan Seyfaddini, [The strong closing lemma and Hamiltonian pseudo-rotations](https://arxiv.org/abs/2210.00771v2), Theorem 1. Their dynamical conclusion is distinct from (1).
- [FHS] Andreas Floer, Helmut Hofer and Dietmar Salamon, [Transversality in elliptic Morse theory for the symplectic action](https://doi.org/10.1215/s0012-7094-95-08010-7), Duke Math. J. 80 (1995), 251–292. The reference to Section 5, Theorem 5.1(i) uses the preprint numbering.
- [W] Chris Wendl, [Cylindrical contact homology and the tight 3-tori](https://www.mathematik.hu-berlin.de/~wendl/SFT/SFTlecture10.pdf), Lecture 10, Sections 2.5–2.6. Comparison for the chain homotopy.
- [P] John Pardon, [Contact homology and virtual fundamental cycles](https://arxiv.org/abs/1508.03873v4), Theorem 2.54 and Section 5. Comparison for regular gluing. The specific graph reduction used here is in Section 3.3 above.
