# Strong closing on periodic symplectic submanifolds

A partial answer to [Physics Commons PC-9707](https://openrsi.foundation/openrsi-physics/commons/p/PC-009707/).

## 1. Statements

Let (M, ω) be closed symplectic of dimension at least four and let ψ be a smooth symplectomorphism. Use ι(X_H)ω = −dH, as in Irie [I]. Write

    Φ_s^t = φ^t_{sH},    F_s = ψ ∘ Φ_s^1,    K = pr_M(supp H).

Here H is smooth, nonnegative, nonzero and zero near both time endpoints. K is closed. For a closed interval J of positive length in [0,1], let P(J) be the least positive integer k for which F_s^k x = x for some s in J and x in K, with value +∞ if none exists. The maps in this definition use the original H, including its full time dependence. A hit anywhere along a discrete orbit suffices since one can start there.

Use a compact connected positive-dimensional symplectic submanifold S without boundary and a positive integer q with ψ^q S = S. No disjointness of intermediate images is required. Put r = ψ^q|S and define

    B = max over y in S of  Σ_{i=0}^{q−1} ∫₀¹ H(t, ψ^i y) dt.             (1)

Assume S is embedded, C³ and 3-normally hyperbolic for ψ^q. Explicitly, for an invariant splitting into stable, tangent and unstable bundles along S, require strict uniform bounds below 1 on

    ‖Df|stable‖ max(1, ‖(Df|tangent)⁻¹‖)³,
    ‖(Df|unstable)⁻¹‖ max(1, ‖Df|tangent‖)³,     f = ψ^q.

The linear inverses here are taken at the image of the same point. These are sufficient one-step inequalities in some Riemannian metric. One may choose a longer q from the outset. In particular this hypothesis is stronger than ordinary normal hyperbolicity.

**Theorem A (surfaces).** Suppose the vertical class [ω_ψ] on the mapping torus of ψ is λ times an integral class, with λ > 0. Suppose S is a surface of genus g and symplectic area A, and suppose B > 0. Put D = A/λ, a positive integer. For every 0 < b < B there exists δ in (0,1] such that for every J = [u,v] in [0,δ] of length L > 0,

    P(J) ≤ q ( A/(b L) + g − 1 + D ).                                 (2)

In particular limsup as ε decreases to zero of ε P([0,ε]) is at most qA/B. Even if all initial periodic points miss K, closing parameters are dense in [0,δ]. This is a bound on a period, with no assertion about least period being a multiple of q.

**Theorem B (rigid returns).** Alternatively, let S be smooth of any positive even dimension, with r Hamiltonian and γ-rigid for the rational-coefficient spectral norm of [CS], i.e. γ(r^d) tends to zero along some d → ∞. Assume B > 0. Then either ψ already has a periodic point in K or **every** sufficiently small s > 0 gives a periodic point of F_s in K. This branch does not need rationality. Its application to PC-9707 keeps the problem's rationality hypothesis.

If the union of such S is dense, every H in the question has B > 0 in (1) for some S, since H is positive somewhere on an open set. The smallness threshold may depend on H and S. Section 7 gives C¹-open examples for Theorem A, including ones with no periodic points in an open band before perturbation. The proof does not require H to preserve a product, a foliation or a single leaf.

## 2. Restriction of the torus class and persistence

Use the quotient relation [t+1,x] = [t,ψx]. The map

    T_r → T_ψ,     [t,y] ↦ [qt,y]

is well-defined by ψ^q y = r y. Its pullback of the vertical form is the vertical form of r, since there is no time component and ψ is symplectic. The base degree q does not multiply the fiber form. This proves rationality with the same λ, and integration on the fiber proves the assertion about D. It also proves rationality for every power by taking the entire fiber as domain. Fiberwise rationality alone would not justify this argument in reverse.

Write Q_s = F_s^q. We need embeddings e_s of S onto Q_s-invariant manifolds S_s, jointly C³ in (s,y), with e_0 the inclusion, and with a common isolating neighborhood. Here are details of the parameter argument. On the product with a circle consider

    (θ,z) ↦ (θ, Q_{a sin θ}(z)).

At a = 0 the compact submanifold circle × S is 3-normally hyperbolic. The two tangent norms acquire a maximum with 1, already included in the inequalities above. The circle factor is tangent. The maps are diffeomorphisms and converge in C³ as a → 0. Apply [BB, Corollary 2.2] with r there equal to 3. For a fixed sufficiently small a > 0 the persisting manifold is a C³ graph over circle × S. Indeed a tubular projection preserving θ restricts to a diffeomorphism by C¹ closeness. For a C³ submanifold one can approximate the C² field of orthogonal complements along S by a smooth distribution on a neighborhood (smooth a continuous extension of the projections and take the nearby spectral subspaces). It remains transverse. Exponentiating its restriction to S gives a C³ tubular chart. Slice the graph near θ = 0 using s = a sin θ. The zero slice is S by local maximality. Shrinking a first, all S_s lie in one neighborhood W of S such that each full Q_s-orbit in W belongs to S_s. This follows by taking a product tube inside the uniform isolating neighborhood from [BB] and putting the entire graph inside the tube.

The nearby slices are symplectic by openness. Use horizontal transport in the parameter direction. For the preliminary embeddings e_s put σ_s = e_s∗ω (∗ denotes pullback) and α_s(V) = ω(∂_s e_s, De_s V). Solve

    ι(Y_s)σ_s = −α_s,    ∂_s h_s = Y_s ∘ h_s,    h_0 = id,
    j_s = e_s ∘ h_s.

The vector fields are C² and the flow exists on the compact S. Thus j_s is jointly C², and ∂_s j_s is symplectically orthogonal to its image tangent space. Since ∂_s σ_s = dα_s, differentiation gives j_s∗ω = σ = ω|S. This choice of coordinates is essential for keeping the sign of the generator.

For the surface branch we will work on a smooth model of S with smooth area form. A C³ parametrization by a smooth surface pulls σ back to a C² area form. A C² change of variables brings this to a smooth area form of the same total area by the volume-form argument in Section 4. One may use any compatible smoothing of the C³ surface, or a smooth nearby embedded surface and the tubular graph identification. Composing j_s with this fixed parametrization preserves horizontality and C² regularity. Denote the resulting area form again by σ, the initial embedding by j_0, and the represented return again by r. In these coordinates (1) uses j_0 y.

## 3. The actual parameter path

Define A_s(x) = ∫₀¹ H(t, Φ_s^t x) dt. The Eulerian generator of F_s as s varies is E_s = A_s ∘ F_s⁻¹. Indeed variation of constants in the time equation gives

    ∂_s Φ_s^1(x) = ∫₀¹ D(Φ_s^1 ∘ (Φ_s^t)⁻¹)_{Φ_s^t x} X_{H_t}(Φ_s^t x) dt.

Pushing forward by ψ and using symplectic covariance yields X_{E_s} at F_s x. In particular there is no factor s in E_s. The chain rule, with the same parameter in every factor, gives the Eulerian generator of Q_s,

    C_s = Σ_{i=0}^{q−1} E_s ∘ F_s^(−i),
    C_s(Q_s x) = Σ_{i=0}^{q−1} A_s(F_s^i x).                            (3)

Put f_s = j_s⁻¹ Q_s j_s, so f_0 = r. Differentiate Q_s j_s = j_s f_s and pair at the image with Dj_s V. Both embedding velocities drop out. The one pushed forward by DQ_s is still symplectically normal because Q_s is symplectic and preserves S_s. Consequently

    ∂_s f_s = X_{G_s} ∘ f_s,     G_s = C_s ∘ j_s ≥ 0,
    G_s(f_s y) = Σ_{i=0}^{q−1} A_s(F_s^i j_s y),    max G_0 = B.          (4)

We retain the indicated additive constants. The generator G is C². Although it need not be constant in s, its flow from 0 to s composed on the right with r gives exactly f_s. By induction, Q_s^m j_s = j_s f_s^m for every positive integer m.

**Avoidance at finite periods.** Fix a small parameter interval and a positive integer d. At any parameter w for which a point y fixed by f_w^m, m ≤ d, lifts to an F_w-orbit missing K, the entire ambient orbit is unchanged at every small s. Indeed Φ_s^t fixes every point outside K for every t and s, and A_s vanishes on that open complement. The q-spaced subsequence lies in W, so belongs to S_s for all these s by local maximality. Each of these ambient points z has a constant coordinate in the horizontal parametrization. Differentiating j_s(y_s) = z splits zero into a normal and a tangent vector, forcing y_s to be constant. Thus the reduced cycle agrees with its r-cycle. By (3)–(4), G_s vanishes in a neighborhood of each cycle point, uniformly in s on a compact small interval. Here all intermediate ambient points, including the steps between successive returns, are outside K.

In particular, if no hit of any period ≤ qd occurs anywhere on J, the sets of reduced m-periodic points for 1 ≤ m ≤ d are exactly the same throughout J. The union E of these fixed sets is compact and G vanishes on J times a neighborhood of E. The same conclusion about equality of fixed sets and vanishing along the whole interval holds if avoidance is known just at its two endpoints 0 and v and one compares **only those endpoint sets**. It does not exclude additional cycles at intermediate parameters in the latter case.

We will smooth generators only after fixing d. Nonnegative smooth approximations in C² on the interval can be made zero on a fixed smaller neighborhood of E. Use the original nonnegative extension in s, local convolution with positive kernels and a nonnegative partition of unity, then a fixed spatial cutoff equal to one outside the zero neighborhood. The original family exists also for small negative s. The flows converge uniformly, as do all iterates of bounded length, by continuous dependence for C¹ vector fields on a compact manifold. No approximation is claimed uniform over all periods.

## 4. Smoothing a surface return while retaining its period lattice

We need a sequence of smooth area-preserving maps r_n → r in C¹ whose mapping torus forms all have class λ times an integral class, with **the same** λ. Merely using density of rational maps could lose the period estimate.

Here are details. On a fixed smooth closed oriented surface, a zero-integral C^k two-form has a primitive of class C^k depending linearly and continuously on it for k = 1,2 and preserving smoothness. To see this, localize to a finite connected cover by coordinate disks and transfer the integrals along a spanning tree using unit-integral bumps in the overlaps. This gives zero-integral pieces supported in fixed compact subsets of individual disks. In a disk identified with the plane, for a piece h(x,y) dx ∧ dy let m(y) = ∫ h(x,y) dx, take a compactly supported smooth ρ of integral one, and use the compactly supported primitive

    (∫_{−∞}^x [h(t,y) − ρ(t)m(y)] dt) dy − ρ(x)(∫_{−∞}^y m(t) dt) dx.

For two positive forms σ₀, σ₁ of equal area, interpolate linearly in t and solve ι(V_t)σ_t = −α with dα = σ₁ − σ₀. Pulling σ_t back by the flow of V_t gives σ₀ by differentiation. This proves the regularity assertion in Section 2 and gives corrections tending to the identity in C¹ when smooth forms approach each other in C¹.

Approximate the C² diffeomorphism r on the smooth model by smooth diffeomorphisms in C² (local smoothing and projection back to the surface, using openness of the diffeomorphism condition). Their pulled-back areas approach σ in C¹. Correct on the right by the preceding flows to get smooth area-preserving maps h approaching r in C¹.

For each h choose a short interpolation R_t from r to h by pointwise short geodesics, constant near the ends. It consists of C² diffeomorphisms by C¹ closeness and need not preserve area in between. The form

    β = ∫₀¹ σ(∂_t R_t, DR_t ·) dt

is closed since its differential is h∗σ − r∗σ = 0. It tends to zero uniformly. Choose a smooth closed form ζ in class −[β], tending to zero in all smooth norms by using a fixed cohomology basis and periods on fixed curves. Continue R_t from h by h ∘ w_t, where w_t is the flow of ι(V)σ = ζ. Its contribution to β is ζ since w_t∗ζ = ζ. Use endpoint-flat time changes when concatenating. The resulting terminal map r_n = h ∘ w_1 is smooth, area-preserving, and tends to r in C¹. The integrated form of the full path is exact.

To check the torus class, rename the full path R_t and set a_t = r_n⁻¹ R_{1−t}. The map [t,x] ↦ [t,a_t x] from T_r to T_{r_n} respects the seam since a_0 = id and r_n a_1 = r. On the cylinder the pullback of the new vertical form minus the old one is dΛ, where

    Λ_t = ∫₀ᵗ σ(∂_v a_v, Da_v ·) dv

is viewed as a spatial one-form. This follows by checking both the spatial and mixed components. Now Λ_0 = 0 and Λ_1 is exact by the reversed path calculation. If Λ_1 = dp, subtract d(χ(t)p) from Λ with χ zero near 0 and one near 1. The new primitive vanishes on both collars and descends. The bundle identification therefore preserves the vertical class, proving the assertion. The same calculation applies to any Hamiltonian postcomposition, since each time slice of the integrated contraction is exact. Reversing the area form changes only the sign of the class.

## 5. Proof of Theorem A

### 5.1 Surface input and its hypotheses

We detail the argument for a smooth closed connected surface with area form Ω of area A and a smooth Ω-preserving return R whose vertical class is λ times an integral class. Use the orientation from Ω. Write g for the genus. We use periodic Floer homology (PFH) only on this surface.

There are admissible degrees spaced by D = A/λ. More precisely, take

    d = jD + g − 1,     j a positive integer,    d > max(g, 2g−2, 0).      (5)

Write [Ω_R] = λ c with c integral. In the mapping torus the vertical oriented plane bundle V has c₁(V) even modulo torsion. Indeed every integral two-class in homology is represented by an oriented embedded surface (take a regular level of a circle map representing its Poincaré dual). On such a surface the tangent bundle of the three-manifold splits both as V plus a line and as the tangent of the surface plus a line, with trivial lines. Thus c₁(V) evaluates modulo two as the Euler characteristic, which is even. The integral universal coefficient sequence gives the stated divisibility modulo torsion. Choose Γ with PD(Γ) equal to jc − c₁(V)/2 modulo torsion. Its degree on the fiber is (5). The class c₁(V) + 2 PD(Γ) is a positive multiple of the vertical class over the reals. In particular it is non-torsion.

Use [E, Definition 1.14 and Theorem 1.16] for the high-degree monotone class, with coefficients mod 2 and subgroup the kernel of the area class, as in [E, Section 1.5]. This is the U-cyclic existence input from [CPPZ, Theorem 1 and Corollary 2] in the anchored convention. Only existence is used. For the sphere one may also use [EH, Example 2.22]. By [EH, Definition 6.1 and Lemma 7.1] this gives

    gap_d(R) ≤ A/(d−g+1).                                                (6)

Here the gap is the infimum of c_ξ(R,γ) − c_{Uξ}(R,γ) over degree d reference cycles γ, allowed coefficient subgroups and classes with Uξ nonzero. Equivalently for our upper bound one can use just the cyclic class and its U-iterates. Indeed the sum of the gaps over m(d−g+1) steps of a U-cycle of order m is mA. These inputs allow degenerate maps by PFH continuation.

### 5.2 A path of pulses

Use the convention ι(X_P)Ω = dP of [EH, Section 3]. Suppose P_z, 0 ≤ z ≤ L, is a continuous family in the smooth topology of smooth Hamiltonians on the cylinder, zero on time collars, with P_0 = 0. Suppose all R ∘ φ¹_{P_z} have precisely the original cycles up to period d and P_z vanishes near those cycles for all times. If P_L ≥ 0 and P_L ≥ h > 0 on a time interval of length ℓ times a Darboux disk of area a, then

    min(hℓ, a) ≤ gap_d(R).                                              (7)

To verify this version for a possibly nonlinear path, use [EH, proof of Proposition 6.2, Steps 1–2]. For each allowed γ and nonzero ξ the corrected number

    c_ξ(R,γ,P_z) + ∫_γ P_z dt

is continuous by [EH, Corollary 4.5]. It takes values in the fixed measure-zero set of anchored actions at zero by [EH, Proposition 4.6 and Step 2]. In detail, a degree d orbit set uses only periods ≤ d. Its circles are unchanged under the bundle identification in [EH, Section 3], since the pulse vanishes near them. The pullback of the deformed vertical form is Ω_R + d(P_z dt) for the map [t,x] ↦ [t,(φ^t_{P_z})⁻¹x]. On a chain with boundary orbit set minus γ the extra term integrates to −∫_γ P_z dt. This accounts for the anchor even if γ passes through the perturbation. Rationality for each deformed map follows from this same identity. The measure-zero assertion also follows by taking differences with one fixed anchored action and using [E, Definition 1.1 and Lemma A.1] for the pair (0,0). Hence the corrected number is constant.

By [EH, Lemma 5.2 and Remark 5.3] for one point constraint, c_{Uξ}(R,γ) is at most this corrected endpoint value minus any capacity strictly below min(hℓ,a), if Uξ is nonzero. Indeed the region under the endpoint graph contains the product of a rectangle of area arbitrarily close to hℓ with a disk of area arbitrarily close to a, hence such a ball as in [EH, (6.2)]. This uses the non-strict ordering 0 ≤ P_L. Passing to the limit gives (7). There is no demand that P_z equal z times a fixed function.

### 5.3 Applying the estimate without assuming smooth perturbed leaves

In the surface coordinates of (4) set Ω = −σ and use its orientation for PFH. This converts the minus sign of Irie to the plus sign of [EH] with **the same nonnegative functions**, preserves the unsigned area A, and retains the integral multiple condition. Thus (4) generates the same motions in this convention.

Fix b < b' < B with b > 0. Near a maximum of G_0 choose a small closed disk on which G_s > b' for 0 ≤ s ≤ δ after shrinking δ. Choose a Darboux disk D₀ of area a > 0 whose image by r lies strictly inside this disk. By continuity f_u(D₀) stays inside for 0 ≤ u ≤ δ, with a margin. Choose a smooth nondecreasing clock ρ from [0,1] onto [0,1], constant near the ends, with ρ' ≥ 1 on an interval of length ℓ > b/b'. Such a clock is obtained by integrating a smooth cutoff of integral normalized to one. Shrink δ so bδ < a and A/(bδ) is large enough for (5).

Fix J = [u,v] and L = v−u. Take j = floor(A/(b L D)) + 1 in (5). Then

    A/(d−g+1) < b L,       d ≤ A/(b L) + g − 1 + D.                      (8)

Suppose no hit of period ≤ qd occurs on J. Take smooth r_n from Section 4. Approximate G on [0,δ] by smooth nonnegative Gⁿ vanishing near the compact fixed sets E from Section 3 for all s in J. This is possible since their lifted cycles miss K and are unchanged throughout [0,δ]. Let fⁿ_s be the flow of Gⁿ from 0 to s composed on the right with r_n. It converges uniformly to f_s. Each R = fⁿ_u is smooth and has the same λ by Section 4.

For large n all points of period ≤ d of all fⁿ_s on J lie inside a common open neighborhood of E where Gⁿ is identically zero on J. Otherwise take a convergent subsequence of parameters and points with fixed period m ≤ d to obtain a point of E outside that neighborhood. This applies to **each** point of each such cycle. Consequently these cycles are the same as for R in both directions of comparison. A cycle at any s is fixed as a list of points under variation of the parameter because its output points stay put under the parameter flow. The conclusion includes the case E empty.

For this n use

    P_z(t,y) = z ρ'(t) Gⁿ_{u+zρ(t)}(R y),      0 ≤ z ≤ L.                 (9)

Conjugating the parameter flow by R and changing time gives R ∘ φ¹_{P_z} = fⁿ_{u+z}. Each P_z vanishes near the common cycles, because R permutes their points. At z = L it is at least L b' on the indicated interval times D₀ for n sufficiently large. This uses strict margins and uniform convergence. Applying (7) gives gap_d(R) ≥ min(L b'ℓ,a) > b L, contradicting (6) and (8). Thus a hit exists for the original maps, proving (2). Letting b increase to B after taking the limsup proves the asymptotic assertion. The contradiction fixed the degree before smoothing, so no uniform high-period approximation was used.

## 6. Proof of Theorem B

Here use σ and the minus sign throughout, as in [CS, Section 2]. Suppose ψ has no periodic point in K. Fix any sufficiently small v > 0 and suppose F_v also has no periodic point there. Let ρ be an endpoint-flat clock as above. Then

    f_v = φ¹_P ∘ r,      P(t,y) = v ρ'(t) G_{vρ(t)}(y).

This pulse is nonnegative and nonzero for small v by (4) and B > 0. Fix once for this v a smooth pulse W with 0 ≤ W ≤ P/2 supported in a region of strict positivity of P and φ¹_W different from the identity. For example scale a short time cutoff times a nonconstant nonnegative bump in a Darboux chart so that a point with nonzero velocity moves. The fundamental-class invariant c of [CS, Section 4] satisfies c(W) > 0 since the inverse Hamiltonian is nonpositive, c(0) = 0 and γ(φ¹_W) ≤ c(W) + c(inverse W) with γ nondegenerate.

Choose d with γ(r^d) < c(W). By endpoint avoidance in Section 3 the fixed sets of f_v^d and r^d agree, and P vanishes on a neighborhood of that compact set throughout time. Approximate P in C² by smooth nonnegative time-collared pulses P_n vanishing on a fixed smaller neighborhood there, with P_n ≥ W for large n by the strict margin on supp W. The maps (φ¹_{P_n} ∘ r)^d have exactly Fix(r^d) as fixed set for large n. In fact they agree with r^d on a common open neighborhood of that set, by intersecting the finitely many preimages of the zero neighborhood under the powers of r, and uniform convergence excludes other fixed points off this open neighborhood.

Write T = φ¹_{P_n}. With composition read right to left,

    (T r)^d = [ T (r T r⁻¹) ⋯ (r^(d−1) T r^(1−d)) ] r^d = φ¹_Z r^d.      (10)

Run the pulses P_n ∘ r^(−i) sequentially for i = d−1 down to 0 in equal time slots, multiplying the speeds by d, to obtain Z. All vanish near Fix(r^d) since r permutes it. For any Hamiltonian F generating r^d, the orbits of its fixed points acquire only constant segments when followed by Z. Hence the contractible fixed sets agree as well. All hypotheses of [CS, Lemma 6] hold for r^d and Z, including nonnegativity and avoidance of the entire contractible fixed set. That lemma gives c(F then Z) = c(F).

The triangle inequality applied after prepending the inverse path of F gives c(Z) ≤ c(F) + c(inverse F). Cancellation uses homotopy relative to endpoints with equal integrated means, as in [CS, (9)–(13), proof of Theorem 9]. Keeping only the last slot of Z gives a time change of P_n bounded above by Z. By monotonicity, reparametrization and the infimum over F,

    c(W) ≤ c(P_n) ≤ c(Z) ≤ γ(r^d),

a contradiction. This proof uses a single finite d after choosing v and W. It does not apply an infinite-period closing theorem to a nonsmooth limit. In particular it establishes the endpoint claim.

## 7. Scope, open families and comparisons

### A C¹-open family

Take the product of a hyperbolic symplectic toral automorphism A₀ and a smooth area-preserving diffeomorphism R₀ of a closed connected surface, with product form. Suppose in a product metric

    max(‖A₀|stable‖, ‖A₀⁻¹|unstable‖)
        × max(1, sup ‖DR₀‖, sup ‖DR₀⁻¹‖)³ < 1.                           (11)

A sufficiently high power of the base automorphism achieves this for any fixed R₀. **Every smooth rational symplectomorphism in a sufficiently small C¹ neighborhood satisfies Theorem A for every H**, with a suitable choice of S and q.

Indeed the product foliation by fibers is smooth, normally hyperbolic and plaque expansive. For the last assertion, plaque-respecting pseudo-orbits project to true orbits of the expansive base, and close points of the same fiber belong to a common small plaque. Base expansivity follows by lifting small differences to Euclidean vectors. If they stay sufficiently small at all integer times their lifts satisfy the linear recurrence without lattice jumps, so hyperbolicity makes them zero.

Apply the foliation stability theorem as stated in [PSW, Theorem 1 and Section 5]. Its leaf conjugacy carries periodic fibers onto periodic leaves of a nearby invariant foliation. Their union is dense since rational grid points are periodic for A₀. The leaves are C¹ and their tangents close to the fiber tangents, so they are symplectic. The strict bounds with the third power persist on the nearby splitting. For clarity, on the quotient by the nearby tangent bundle the cocycle, identified by projection with the base directions, is uniformly close to A₀. Forward images of graphs over the unstable subspace and backward images of graphs over the stable subspace contract graph slopes in small cones. At A₀ the graph transforms have Lipschitz factor at most ‖A₀|stable‖ ‖A₀⁻¹|unstable‖ < 1, and this persists on a small closed ball of slopes by continuity. Iterating from the remote past and future gives continuous invariant bundles close to the original ones. The symplectic orthogonal complement of the center identifies invariantly with this quotient. This yields the strict bounds in the original product metric after a small perturbation. Multiplication gives the required inequalities for each return. Every periodic leaf is compact and embedded by leaf conjugacy and 3-normally hyperbolic for its return. The automatic regularity assertion immediately after [BB, Corollary 2.2] gives C³ on each such leaf. No smooth transverse conjugacy is assumed.

**Concrete open sets in every even dimension ≥ 4.** On a torus of dimension 2m, m ≥ 1, take m diagonal blocks of the matrix with rows (2,1) and (1,1), with the standard integral product area forms. Use a unit-area two-sphere and an irrational axial rotation for R₀. The Euclidean and round metrics satisfy (11), with stable factor (3−√5)/2. In this case all sufficiently C¹-close symplectomorphisms are rational. Indeed their action on first cohomology is unchanged by closeness and has no eigenvalue 1. The mapping torus restriction in degree two is therefore injective over the reals because its kernel is the cokernel of ψ∗−1 on first cohomology, by the mapping torus exact sequence (equivalently, cut the base circle into two overlapping arcs and apply Mayer–Vietoris). The restriction is defined over the rationals and the fiber class is integral. Solving this injective rational linear system gives a rational vertical class. Clearing denominators gives the required multiple. This argument applies to every positive power as well.

At the product map all periodic points lie over the two poles in the sphere factor. One may choose H supported in an open band separated from the poles and varying in **both** factors. The theorem then forces genuinely new periodic points for parameters arbitrarily close to zero. The periods of such hits must escape any fixed finite bound as s decreases to zero, by compactness of K and continuity of each iterate. Every map in this neighborhood acts on first homology with an eigenvalue of modulus greater than one. No positive power is Hamiltonian, and no Hamiltonian postcomposition can be periodic. This excludes both the ambient Hamiltonian hypothesis of [CS] and the periodic approximants of [CT, Definition 5.27 and Corollary 5.28].

For an explicit check on the product take an angular coordinate θ modulo 1 and a height z with area form dθ ∧ dz, −1/2 < z < 1/2. Let the rotation angle be α = √2 − 1. Multiply a nonnegative smooth unit-integral time bump by (1 + sin²(πx)) (1 + z) χ(z), where x is one base circle coordinate and χ is a nonnegative cutoff equal to one near zero and supported inside the band. At the base origin and z = 0 the base gradient vanishes and the angular kick is −s. For s = α − m/n > 0 the resulting angle is m/n. Taking m = floor(nα) proves a hit directly. The checker verifies selected instances using exact quadratic arithmetic. This example checks the sign only. The general theorem imposes no stationarity condition on a base coordinate.

### Higher-dimensional returns and powers

One can replace the sphere in the **exact product** by any closed connected symplectic manifold carrying a Hamiltonian torus action and take an element of that action. Use an invariant metric on the second factor. The return on a periodic fiber is a rotation, γ-rigid by [CS, Section 1.2]. With integral product form and vanishing first real cohomology of the second factor, the same mapping torus argument applies. Theorem B handles fully coupled H here too. No stability of γ-rigidity under arbitrary perturbations is required or asserted.

More generally the dense-union criteria persist for ψ^p for every positive integer p. Keep q on each S. The return is r^p and the normal bounds multiply. In Theorem B use γ(r^(pd)) ≤ p γ(r^d). The torus class pulls back as in Section 2, and positivity is tested afresh for ψ^p using (1). No identity between (ψ ∘ Φ_s^1)^p and ψ^p ∘ Φ_s^1 is used.

### What the result adds

[I, Definition 3.9, Theorem 3.10 and Section 7] distinguishes the rational surface theorem from higher-dimensional strong closing. [EH] supplies the surface gap mechanism. [XZ, Theorem 1.1] treats generic density near dominated products. Its conclusion does not prescribe the perturbation or the one-dimensional path. Here (11) imposes stronger domination and the map must be rational. Within that class the assertion is for each individual map and every prescribed nonnegative pulse, including at the nongeneric irrational product. [CS] works on the return in Theorem B. [CT] and the conditional Hamiltonian Weyl law approach [O, Lemma 2.1] are not needed as ambient hypotheses.

[PC-2987](https://openrsi.foundation/openrsi-physics/commons/p/PC-002987/) asks for a residual subset in the smooth Hamiltonian group with infinitely many simple periodic orbits. The generic Conley results of [Q, Section 1.2.2] concern multiplicity under additional hypotheses. Infinitely many orbits can all miss a prescribed region, as the product at the poles illustrates for symplectic maps. Our open examples lie outside the Hamiltonian group and our parameter conclusion does not settle PC-2987. No conclusion is drawn for arbitrary rational maps lacking the specified periodic submanifolds.

## References and locations

- [I] K. Irie, [Strong closing lemmas in Hamiltonian dynamics](https://doi.org/10.1137/25M1805400), [preprint](https://arxiv.org/abs/2512.05523), Sections 2, 3, 7.
- [BB] P. Berger and A. Bounemoura, [A geometrical proof of the persistence of normally hyperbolic submanifolds](https://arxiv.org/abs/1109.3280), Section 2, especially (1), (3), Corollary 2.2 and the following paragraph.
- [PSW] C. Pugh, M. Shub and A. Wilkinson, [Hölder foliations, revisited](https://arxiv.org/abs/1112.2646), Theorem 1.
- [EH] O. Edtmair and M. Hutchings, [PFH spectral invariants and C∞ closing lemmas](https://arxiv.org/abs/2110.02463v5), Sections 3–7.
- [E] O. Edtmair, [An elementary alternative to PFH spectral invariants](https://arxiv.org/abs/2207.12553), Sections 1.2 and 1.5, Appendix A.
- [CPPZ] D. Cristofaro-Gardiner, D. Pomerleano, R. Prasad and B. Zhang, [A note on the existence of U-cyclic elements in periodic Floer homology](https://arxiv.org/abs/2110.13844v2). The PDF heading reads “A note on U-cyclic elements in monopole Floer homology”.
- [CS] E. Çıneli and S. Seyfaddini, [The strong closing lemma and Hamiltonian pseudo-rotations](https://arxiv.org/abs/2210.00771v2), Sections 1, 2, 4, 5.
- [XZ] Z. Xia and H. Zhang, [A Cʳ closing lemma for a class of symplectic diffeomorphisms](https://arxiv.org/abs/math/0503225).
- [CT] J. Chaidez and S. Tanny, [Elementary SFT spectral gaps and the strong closing property](https://arxiv.org/abs/2312.17211), Section 5.6.
- [O] C. Y. Mak, S. Seyfaddini and I. Smith, [Orbifold Floer spectral invariants, symmetric product links and Weyl laws](https://arxiv.org/abs/2512.00454), Section 2.
- [Q] S. Bai, E. Shelukhin, N. Wilkins and G. Xu, [Quantum Steenrod powers and Hamiltonian maps](https://arxiv.org/abs/2607.25960), Section 1.2.2.
