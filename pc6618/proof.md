# One-sided unbranching for the continued saddle closure

## 1. Question and results

We work in the setting of [PC-6618](https://openrsi.foundation/openrsi-physics/commons/p/PC-006618/). On a complex disk let fₜ be a holomorphic family of polynomial automorphisms of ℂ² of fixed dynamical degree d ≥ 2. Assume weak stability (periodic types persist) and substantiality. Thus either all members are dissipative or there is no persistent relation αˢβʳ = c on periodic return eigenvalues with real s,r not both zero, local choices of powers and fixed |c| = 1. Write Γ for the compact-open closure of the continued saddle graphs. We use the stated properties that evaluation at t maps Γ onto J∗(fₜ) and that the dynamics acts on the graphs. Write Kₜ for the points with bounded two-sided orbit. In particular J∗(fₜ) ⊂ Kₜ.

Call x at a base parameter **good** if a graph P in Γ through x has the following property. Whenever Q is a holomorphic section of K over the disk and Q(b) = P(b) at *any* parameter b, one has Q = P throughout the disk. The proof allows Q even on a connected open subdisk containing b, with equality there. The same graph therefore gives a good point at every parameter. This is stronger than uniqueness at the base alone.

Choose either Fₜ = fₜ or Fₜ = fₜ⁻¹. The graph space, J∗ and K do not change. Use the unit disk coordinate with base 0 and abbreviate F = F₀. Let G be the forward escape rate of F, up to a fixed positive scale and Wᵘ(p) the unstable manifold of a saddle point p for F. Normalize its injective entire uniformization ψₚ by

    ψₚ(0) = p,       mₚ(r) = max{G(ψₚ(z)) : |z| ≤ r},       mₚ(1) = 1.

Here G ≥ 0. We can use Hénon coordinates at the base. In the original coordinates we can take G(x) = lim d⁻ⁿ log⁺‖Fⁿ(x)‖, as justified in Section 3. We use log⁺0 = 0. The normalization is possible and unique up to rotation by [BS, §1, (1.3) and Example 2]. Indeed G vanishes at p, has positive values arbitrarily close on the leaf, and its restriction is unbounded by properness on K⁻ and Liouville's theorem. For positivity near p one can also argue directly. A disk in K⁺ on this leaf would lie in the compact set K, so the derivatives of its forward iterates at p would be bounded by Cauchy's estimate, contrary to unstable expansion. The positive radial maximum is strictly increasing by the maximum principle. Here K⁻ denotes the backward bounded-orbit set for F.

**Theorem 1 (pointwise).** Suppose some sequence of saddles pⱼ → x in the chosen fiber satisfies

    for each 0 < r < 1,      liminfⱼ mₚⱼ(r) > 0.                    (1)

Then x is good. A single direction and a single sequence suffice. No lower bound on the derivatives ψₚⱼ′(0), injectivity of a limiting chart, or transversality between stable and unstable manifolds is assumed.

**Corollary 2 (whole saddle closure).** If at a single parameter f is quasi-expanding or quasi-contracting in the sense of Bedford and Smillie, all evaluations Γ → J∗(fₜ) are homeomorphisms. Hence there is a holomorphic motion over the whole disk conjugating the dynamics on J∗. This includes a family passing through a real Hénon map of maximal real entropy log d as in [BS, Theorem 4.6]. Only the indicated member needs to be real. The conclusion makes no assertion of uniform hyperbolicity or of equality J = J∗.

**Theorem 3 (periodic measures).** At every parameter, let μ be a weak limit of convex combinations of the uniform probabilities on saddle cycles of that member. There is a Borel invariant set of good points of positive μ-measure, and of full μ-measure if μ is ergodic. In particular, an ergodic limit needs no assumed hyperbolicity, bound on the size of the Jacobian or prior regularity. Section 6 gives a lower bound also in the nonergodic case. The exceptional null set in the ergodic assertion can be chosen independently of the destination parameter. The case of interest beyond the hyperbolic-measure result is a possible zero exponent in a disk lying strictly on one side of unit Jacobian modulus. In particular we claim no new measure case at a conservative base.

**Scope.** This is a partial answer. For a collision, every subsequential limit of the intrinsic expansion data from *either* direction at the meeting point must have finite forward sum in that direction (Section 5). The argument does not exclude simultaneous degeneration of this kind. Density of saddles does not give approximation of every invariant measure by saddle measures, nor does a full-measure statement rule out individual collisions.

## 2. A test for collisions with multiple roots

Here is the local analytic step. On a product of disks about (b,0), let Ψⱼ(t,z) be holomorphic maps to ℂ² converging locally uniformly to Ψ. Write P(t) = Ψ(t,0). Suppose Q is holomorphic, Q(b) = P(b), and

    Ψⱼ(t,z) ≠ Q(t) for all (t,z) and all large j.                     (2)

Assume there are holomorphic functions eₗ(t) tending locally uniformly to 0 on a common neighborhood of b such that

    Ψ(t,eₗ(t)) ≠ Q(t) there.                                         (3)

Then P = Q near b.

Indeed, if they differ, choose a first linear coordinate in which P − Q has a zero of finite order k ≥ 1 at b. Complete it to coordinates on ℂ². Choose a small closed t-disk D around b with this the only zero of that coordinate, and none on the boundary. Choose η > 0 so that for |z| ≤ 2η the first coordinate of Ψ(t,z) − Q(t) on ∂D differs from its value at z = 0 by less than a third of the minimum modulus at z = 0 there. Fix one e = eₗ with sup on D less than η/2.

Write (Aⱼ,Bⱼ)(t,w) = Ψⱼ(t,w + e(t)) − Q(t) in these coordinates, with (A,B) for the limit. For |w| < η and all sufficiently large j, Rouché's theorem gives exactly k zeros in D of Aⱼ(·,w), counted with multiplicity, and likewise for A. Consider

    Rⱼ(w) = product of Bⱼ(t,w) over those k roots of Aⱼ(·,w).

These functions are holomorphic and converge locally uniformly to the corresponding product R. To see this even at multiple roots, for 1 ≤ h ≤ k the power sum of the Bⱼ values is

    (1/(2πi)) ∮∂D Bⱼ(t,w)ʰ (∂ₜAⱼ(t,w))/Aⱼ(t,w) dt.

Use the residue theorem, convergence on the contour including derivatives, and Newton's identities. By (2) the products Rⱼ never vanish. But R(−e(b)) = 0 from the meeting at b, whereas R(0) ≠ 0 by (3). This contradicts Hurwitz's theorem. In particular no choice of a single holomorphic inverse of a folded chart is needed.

## 3. Estimates on the parameter disk

We give details to avoid two issues about hypotheses. A family of fixed *dynamical* degree need only have simultaneous holomorphic Hénon coordinates off a discrete set [DL, Proposition 1.1]. Also [DL, §3.1] formulates a multiplier exclusion using complex exponents. We use the saddle continuation and evaluation assumptions in the question directly. We will not invoke that stronger exclusion for either time direction.

### 3.1. Escape in fixed coordinates

For each t, write Kₜ⁺ and Kₜ⁻ for bounded forward and backward orbits of Fₜ. Put

    Lₜ(x) = limₙ d⁻ⁿ log⁺‖Fₜⁿ(x)‖.

In Hénon coordinates H(x,y) = (P(x) − ay,x) or a composition of these factors, denote the analogous function by Gᴴ. We use the standard facts recalled in [DL, §1.1] and [BD, §2.1 and Lemma 2.3]. In fixed multidegree Hénon families Gᴴ is jointly continuous and plurisubharmonic, pluriharmonic where positive, and has zero set K⁺. It satisfies Gᴴ ∘ H = d Gᴴ. On K⁻ its bounded sublevels are bounded locally uniformly in the parameters. For the latter assertion, outside a uniform bidisk a point of K⁻ must lie in the forward escape sector |x| > |y| since the other sector escapes under the inverse. There Gᴴ = log|x| + O(1) uniformly, by iterating the upper and lower leading-term bounds for the factors. These bounds also give the limit by a telescoping series, with direction tending to [1:0] at forward escape. The same facts apply in the reverse direction after swapping axes and putting the factors in Hénon coordinates.

We spell out why changes of polynomial coordinates cause no difficulty. Write Fₜ = A H A⁻¹ at one parameter with A a polynomial automorphism [DL, §1.1]. For Bₙ = A ∘ Hⁿ of degree qₙ, let Tₙ be its vector of homogeneous terms of degree qₙ. For some N, the vector T_N(1,0) is nonzero. In fact a maximal-degree coordinate of a plane polynomial automorphism has top form vanishing at just one projective direction. Its zero curve is parametrized by applying the polynomial inverse to a coordinate line, with a single limiting direction at infinity. Every zero direction of the top form occurs in the closure of that affine curve. For instance, in an infinity chart, perturb the homogenizing variable away from zero and use persistence of roots in the remaining variable. Thus if Tₙ(1,0) = 0 then Tₙ(0,1) ≠ 0. For n ≥ 1 this gives qₙ₋₁ = d qₙ by composing with H⁻¹ whose top part points along (0,1). If this happened for n = 1,…,N then q₀ = dᴺ q_N ≥ dᴺ, which is impossible for N with dᴺ > deg A. Once T_N(1,0) ≠ 0 the property persists and q increases by a factor d each step.

For an escaping y we have Fₜⁿ(Ay) = B_N(Hⁿ⁻ᴺ(y)) for n ≥ N. Since the normalized direction approaches [1:0], the logarithm of the norm on the right is q_N log‖Hⁿ⁻ᴺ(y)‖ + O(1). Dividing by dⁿ and using boundedness on bounded orbits proves

    Lₜ(Ay) = (q_N / dᴺ) Gᴴ(y).                                        (4)

In particular Lₜ is continuous in x at each fixed t, vanishes exactly on Kₜ⁺ and satisfies Lₜ ∘ Fₜ = d Lₜ. At the base we allow G to be L₀ or any fixed positive multiple, including the pullback of the chosen Hénon Green function. All constants below may depend on this choice. In fact (1) is unchanged by multiplying G by any fixed positive constant and renormalizing. The new unit radius in the old variable is bounded away from zero uniformly in p. Otherwise the old charts, uniformly bounded on the unit disk by properness on K⁻, would have vanishing oscillation at those shrinking radii by Cauchy's estimate, contradicting the fixed positive maximum there. Now use monotonicity in (1) in both directions.

On a connected simultaneous coordinate chart, A, A⁻¹ and H are holomorphic families of locally bounded degree. Indeed for a holomorphic family of polynomials the Taylor coefficients above some degree vanish identically by Baire's theorem and the identity theorem. For inverses use the holomorphic inverse function theorem first. After restricting to such a chart we may take N uniformly by the degree decrease just proved. The integer q_N takes its generic value except at isolated parameters by holomorphicity of coefficients. Thus the factor in (4) is constant off a discrete set on the chart and is bounded above and away from zero on compact subcharts. One must keep track of this factor even for polynomially conjugate maps. Compare [EQ, §1.1] on Green function normalizations.

For each compact parameter subdisk there is a constant C ≥ 1 such that, for every n ≥ 0 and x,

    d⁻ⁿ log⁺‖Fₜⁿ(x)‖ ≤ C (1 + log⁺‖x‖).                              (5)

On compact subcharts this follows by iterating log⁺‖H(y)‖ ≤ d log⁺‖y‖ + O(1) and bounding the two changes of coordinates by polynomials of fixed degree with bounded coefficients. Cover a slightly larger parameter circle avoiding the discrete exceptional set by finitely many subcharts. The subharmonic maximum principle in t at fixed x and n gives (5) throughout. The same circle argument gives locally uniform bounds for all holomorphic K-sections, since K is uniformly bounded on those subcharts. It also applies on smaller open parameter disks. In particular Γ is compact by normality and closedness.

### 3.2. Moving the intrinsic boundary

With a moving saddle p(t) of period k, take holomorphically varying entire unstable parametrizations χₜ centered there, with any specified initial uniformization. This is the usual unstable manifold parametrization [DL, before Proposition 4.2] applied to the return. One may work on any relatively compact concentric parameter disk needed below. For clarity, the unstable eigenline has a nonvanishing holomorphic frame there. Apply the holomorphic spectral projection to a fixed vector with nonzero image at the base and divide out its finitely many common zeros on the closed subdisk, choosing the frame on a neighborhood. The normalization by the resulting derivative glues the local parametrizations by uniqueness. The local linearization extends by the return dynamics. The inverse family Fₜ = fₜ⁻¹ uses exactly the stable leaves of fₜ.

We detail the boundary-motion input of [DL, Proposition 3.14, Lemma 4.1 and Proposition 4.2] under the data of the question.

* A holomorphic K-section meeting a saddle section agrees with it. Indeed all forward and backward iterates are holomorphic K-sections, hence locally uniformly equicontinuous. Close to the meeting parameter the two full orbits stay uniformly close. A saddle is locally isolated among orbits staying close for all time, uniformly under small variations, by the local stable and unstable manifold theorem for the return. The identity theorem finishes the argument, as in [DL, Lemma 3.10].
* For a holomorphic K-section Q, membership Q(t) ∈ Wᵘ(p(t)) at one parameter persists throughout its connected domain. The sequence Fₜ^(−nk)(Q(t)) has normal subsequences and at that parameter tends to p. Every cluster section lies in K, since all of its fixed positive and negative iterates inherit a common local bound. Thus every cluster section is p by the preceding point. Convergence is locally uniform, so late backward returns lie on the local unstable manifold uniformly near each parameter, since all later returns stay in a small neighborhood. Local inversion there and the linearization equation make the intrinsic coordinate of Q holomorphic. The same holds for Wˢ. This is the argument of [BD, Lemma 4.11 in the preprint].
* In Wᵘ(p), the intrinsic boundary of K⁺ is the intrinsic closure of transverse homoclinic points [DL, Lemma 4.1]. Every homoclinic point belongs to J∗, hence has a section by the question. It stays homoclinic by the preceding point. For uniqueness at such a point y, choose a saddle a on a different orbit. Approximate y intrinsically by points of Wᵘ(p) ∩ Wˢ(a), as in [DL, proof of Proposition 3.14(d)]. Indeed approximate first by transverse homoclinics and apply the inclination lemma to the stable manifold of a at a transverse intersection with Wᵘ(p). The required transverse connections between saddles are the single-map homoclinic-class fact used there. These heteroclinic points lie in J∗ [BD, §2.1] and so also have sections. In the intrinsic plane the latter sections omit the coordinates of any candidate through y, since their stable targets differ. Locally they also omit two distinct holomorphic coordinates of transverse homoclinics continued by the implicit function theorem. These local intersections lie in K. The two omitted values can be chosen distinct on one common parameter neighborhood by shrinking it. Hence the approximants are normal near the base by Montel after sending the two omitted values to 0 and 1. A subsequential limit is finite near the base, since it takes the finite value of y there. Hurwitz forces it to agree with each candidate. This proves uniqueness, including at a tangency.

This gives a holomorphic motion in the intrinsic plane of the homoclinic set onto the homoclinic set at each parameter, by starting also at the destination. It fixes 0. Indeed p is itself on the intrinsic boundary and its section is unique. Adjoin ∞ as fixed. By the ordinary λ-lemma and Słodkowski's extension [S, introduction and Theorem 1], extend over the same parameter disk to the whole sphere by homeomorphisms. The motion takes the closed intrinsic boundary onto the corresponding boundary by density. Rescale χₜ by the nonzero holomorphic coordinate of the moving point initially at 1. Denote the resulting parametrization by Ψ(t,z) and the corresponding intrinsic motion by hₜ, so that hₜ fixes 0,1,∞ and h₀ is the identity. Thus Ψ(t,hₜ(a)) is holomorphic in t for each a. We never assert holomorphic dependence of hₜ on a.

### 3.3. A uniform comparison for a transported point

For X(t) = Ψ(t,hₜ(a)), on each compact concentric subdisk we claim

    C₁⁻¹ G(X(0)) ≤ Lₜ(X(t)) ≤ C₁ G(X(0)),                            (6)

with C₁ independent of the saddle, chosen extension and point. This is the distortion principle of [BD, Lemma 2.3]. Here is a proof addressing coordinate exceptions and arbitrary extensions of the boundary motion.

On a simultaneous Hénon chart put

    u(t,z) = G[Hₜ](Aₜ⁻¹ Ψ(t,z)),

where G[Hₜ] denotes the forward Green function of Hₜ. It is continuous, plurisubharmonic and pluriharmonic where positive. If the marker a is on the initial intrinsic boundary then its moving value has zero escape throughout. Otherwise its moving intrinsic coordinate avoids that boundary. The complement of the moving boundary is open in the joint variables by joint continuity of the sphere motion and its inverse (use compactness of the sphere). On a small polydisk inside this complement, every vertical slice of u is harmonic. Indeed it either vanishes throughout the z-disk or is positive throughout.

The function ∂u/∂z is holomorphic on this polydisk. To see it, smooth u by convolution on smaller polydisks. The smoothed Levi matrices are positive semidefinite with zero z-diagonal entry, hence zero mixed entries there. This makes the z-derivatives holomorphic, and the harmonic interior derivative estimate in the z-variable gives local uniform convergence of those derivatives. If a vertical slice is positive, it is nonconstant, since a positive constant on an open set would extend by harmonic uniqueness to the whole corresponding component of positive escape in the intrinsic plane. That component has a finite boundary point with value zero, since the saddle is at 0. Thus if there is any positive slice, the derivative at some fixed z is a holomorphic function of t which is not identically zero. Zero slices can then occur only at isolated t. Even one such slice is impossible. At that fixed z the positive harmonic function of t on a punctured neighborhood extends continuously with value zero, contradicting the minimum principle. Consequently, locally on the chart, the escape of the moving marker in Hénon coordinates is either identically zero or positive harmonic. This argument needs no classification of the unbounded components.

Write U(t) = Lₜ(X(t)). By (4), on each simultaneous chart U agrees off a discrete set with a nonnegative harmonic function. These representatives agree on overlaps by continuity. Their common representative V extends harmonically over the remaining discrete coordinate exceptions, since (5) and local boundedness of the individual holomorphic X bound it there. In the full parameter disk U = V off at most a countable set, by taking a countable subcover.

At **every** t, including an exception, we have on compact subdisks

    U(t) ≤ V(t) ≤ C U(t).                                             (7)

For the first inequality apply the submean inequality to d⁻ⁿ log⁺‖Fₜⁿ(X(t))‖ on a small circle about the point and pass to the limit using (5). The circular average of U equals that of V. For the second, at ordinary points s apply (5) to the tail after m iterations and let the tail length tend to infinity. This gives

    V(s) ≤ C d⁻ᵐ (1 + log⁺‖Fₛᵐ(X(s))‖).

Let s tend to t for fixed m and then let m tend to infinity. The constant in (5) on a slightly larger subdisk depends only on the family and that subdisk. Applying Harnack's inequality to V, or using V identically zero, proves (6).

Two useful consequences hold uniformly on compact parameter subdisks.

1. For G(X(0)) ≤ 1, X(t) is bounded by a common constant. On a slightly larger regular parameter circle use (4), (6), X(t) ∈ Kₜ⁻ and properness in Hénon coordinates, then use the maximum principle inside. For G(X(0)) ≥ δ > 0, any pointwise finite limit at fixed t has positive escape by (6) and continuity in the space variable.
2. For the normalized motions, hₜ(a) tends to 0 uniformly as a tends to 0, independently of the motion. Also hₜ of the open unit disk contains a fixed disk about 0. Both facts follow from Montel and Hurwitz applied to t ↦ hₜ(a) for a ≠ 0,1,∞, which omits these three values. In the first assertion any spherical limit along a → 0 has a zero at the base and hence is identically 0. For the second the images of |a| = 1 stay uniformly away from 0 by the same argument, since their base values have modulus one. Use that hₜ is a homeomorphism fixing 0. The fixed values cause no exceptions.

## 4. Proof of Theorem 1

If the sequence contains a constant subsequence, x is a saddle and Section 3.2 gives the conclusion. Otherwise take distinct saddles. After extraction their graphs Pⱼ tend to P ∈ Γ. Fix a proposed meeting Q(b) = P(b) as in Section 1. Choose a concentric parameter subdisk containing 0 and b compactly in its interior, with room to enlarge it inside the original disk. Use the parametrizations and motions of Section 3 on the enlarged disk, starting with Ψⱼ(0,·) = ψₚⱼ. They satisfy Ψⱼ(t,0) = Pⱼ(t).

By the two consequences of (6), Ψⱼ(t,z) are uniformly bounded on a common product of the smaller parameter disk with |z| < c for some c > 0. Indeed write z = hⱼ,ₜ(a) with |a| < 1 and use the normalization of mₚⱼ. Pass to a locally uniform limit Ψ on this product. If Q met one of the moving leaves, it would belong to that leaf throughout its domain by Section 3.2. Distinct saddle points have disjoint unstable manifolds, including distinct phases of one periodic orbit. Thus discard at most one j to obtain (2).

Take radii rₗ decreasing to zero. For each fixed l and all sufficiently large j, (1) provides |aⱼ,ₗ| ≤ rₗ with G(ψₚⱼ(aⱼ,ₗ)) ≥ δₗ > 0. Discard finitely many initial l so that throughout a common closed neighborhood of b the functions

    eⱼ,ₗ(t) = hⱼ,ₜ(aⱼ,ₗ)

have modulus less than c/2 and tend uniformly to 0 as l grows, uniformly in their allowed j. Diagonal extraction gives limits eₗ holomorphic on the interior. For each fixed l the images converge there to Ψ(t,eₗ(t)), which has positive escape by (6). In particular (3) holds, since Q takes values in K. Section 2 now proves equality near b, hence on the entire domain of Q. As b was arbitrary, this proves the full-disk assertion.

## 5. Intrinsic expansion and Corollary 2

Work at the base in fixed Hénon coordinates for the chosen F and use Gᴴ for the normalization. To apply Theorem 1, carry each chart back by A and take G on the original fiber to be Gᴴ ∘ A⁻¹, as allowed by (4). Let S be the saddle points. For p ∈ S write

    F ∘ ψₚ(z) = ψ_{Fp}(λₚ z),       a(p) = log|λₚ|.

The change of entire uniformization is linear since it fixes zero. As in [BS, (1.4)–(1.8)], m_{Fp}(|λₚ|) = d, so a(p) > 0. It is also bounded above by a finite B, even without quasi-expansion. In fact for |z| ≤ |λₚ| the map ψ_{Fp} has values in the common bounded set K⁻ ∩ {G ≤ d}. If the radii were unbounded, Cauchy estimates would force oscillation on the unit disk to tend to zero, contrary to the values of G at the center and the unit-disk maximum. On a cycle of period k the sum of a equals the logarithm of the modulus of its unstable return multiplier, by differentiation of the k-step identity at zero.

For a sequence pⱼ → x, pass to a subsequence with a(Fⁱpⱼ) → bᵢ for each integer i. Put Sₙ = b₀ + ⋯ + bₙ₋₁. The key identity in the *forward* direction is

    mₚ(exp(−∑_{i=0}^{n−1} a(Fⁱp))) = d⁻ⁿ.                           (8)

It follows by mapping this disk to the entire normalized unit disk at Fⁿp. If Sₙ → ∞, for any fixed r > 0 choose n with exp(−Sₙ) < r and then take j large in (8). This gives (1). Conversely if Sₙ tends to a finite S∞, then for 0 < r < exp(−S∞) the limsup of mₚⱼ(r) is bounded above by d⁻ⁿ for *every* fixed n, so it is zero. Thus on a subsequence with convergent weights the divergence test is exact for (1). We claim no converse from failure of (1) to branching.

If the chosen F is quasi-expanding, [BS, Theorem 1.2(4) with Example 2] gives a common strictly positive lower bound for a. This immediately proves goodness at every point of the base fiber. Apply the same argument to the inverse for quasi-contraction. Every P ∈ Γ is now disjoint from every different graph throughout the disk, by its value at the base. The evaluation maps are continuous bijections from the compact space Γ onto the compact fibers, hence homeomorphisms. Composing one evaluation with the inverse of another yields the conjugacies, by equivariance. This proves Corollary 2.

## 6. Proof of Theorem 3

The substantiality assumption ensures that there is a parameter τ at which |det Dfτ| ≠ 1. Otherwise the nonzero Jacobian, constant in space and holomorphic in the parameter, is a fixed unit complex number. Taking s = r = 1 on a saddle cycle would give the forbidden relation. Choose the time direction Fₜ so that |det DFτ| > 1. At τ the modulus of every unstable return multiplier for Fτ of period k exceeds |det DFτ|ᵏ since the other multiplier contracts. For every continued saddle, its unstable multiplier is holomorphic and nonvanishing, singled out by modulus. Its log modulus divided by k is positive harmonic. In the unit parameter disk based at 0, Harnack therefore gives the uniform lower bound at the base

    c₀ = ((1 − |τ|)/(1 + |τ|)) log|det DFτ| > 0                       (9)

for these period averages. At a dissipative base one can simply take τ = 0 and F = f⁻¹. No assumption about substantiality of the inverse family has been introduced.

Form the compact space

    Y = closure of {(p, (a(Fⁱp))_{i∈ℤ}) : p ∈ S} in J∗ × [0,B]^ℤ.

The map T(x,b) = (Fx, shift b), where (shift b)ᵢ = bᵢ₊₁, acts by homeomorphisms on Y. Lift each approximating saddle mixture to the displayed graph in Y. These probabilities are T-invariant, and the integral of b₀ is at least c₀ by the cycle identity and (9). A subsequential weak limit ν projects to μ, remains invariant, and still satisfies ∫ b₀ dν ≥ c₀ by continuity on Y. No continuity of a on the saddle closure is needed.

Let E ⊂ Y consist of the points where ∑_{i≥0} bᵢ diverges. It is Borel and invariant since the entries are nonnegative and bounded. On its complement bₙ → 0. Invariance and bounded convergence there give

    ∫_{Y ∖ E} b₀ dν = limₙ ∫_{Y ∖ E} bₙ dν = 0.

Consequently ν(E) ≥ c₀/B. Each point of E projects to a good point by (8) and Theorem 1, since the product topology defining Y is metrizable. To obtain a Borel set in J∗, choose compact subsets of E with measures tending to ν(E). Take the countable union of their compact projections and all integer F-iterates. This invariant Borel set still consists of good points, either by equivariance or by invariance of E. Its μ-measure is at least c₀/B and hence one if μ is ergodic. This proves Theorem 3.

## 7. Relation to prior results

[DL, after Corollary 3.6 in v2] and [ICM, §2.2.1, p. 3472] describe the question. Berger and Dujardin [BD, Theorem 4.8 and Corollary 4.9 in the preprint] prove strong unbranching with one-sided regularity and exposure, in particular at regular points. The published numbering is Theorem 4.10 and Corollary 4.11. [BD, Proposition 5.4] propagates quasi-expansion. Propagation by itself does not compare two limiting graphs. Local folding of normalized charts is specifically discussed in [BS, §5] and [BGS, §1]. The step here is the product over parameter roots in the intrinsic plane, which allows multiplicity even when a uniform graph radius has not been established. We do not claim that any given point must lack a different regular approximating sequence.

**Overlap for measures.** By [BD, published Proposition 4.4], hyperbolic ergodic measures give full measure to transverse regular points. Thus we count no new measure case there, in view of the regular-point conclusion of [BD, published Corollary 4.11]. The latter paper writes the stronger substantiality convention noted in Section 3. Our proof under the problem's convention is independent of that corollary.

In particular, suppose the disk contains a parameter with Jacobian modulus one. The Jacobian is a nonvanishing holomorphic function of the parameter and cannot be a constant of modulus one by substantiality. By openness it takes values on **both** sides of the unit circle. Thus at any base we can apply (9) separately to F = f and F = f⁻¹, using a different τ for each direction. For each F this bounds the top exponent of every saddle cycle away from zero by a constant c(F) > 0.

Here is the upper semicontinuity argument explicitly. For an invariant probability ρ on the compact saddle closure define

    Λ(F,ρ) = inf_{n≥1} (1/n) ∫ log ‖D(Fⁿ)(x)‖ dρ(x).

Each expression in the infimum is continuous in ρ. The infimum equals the limit by subadditivity and invariance. For ergodic ρ this limit equals the top Lyapunov exponent by the multiplicative ergodic theorem and bounded convergence, since the derivative and its inverse are bounded on this compact invariant set. For a finite saddle mixture it is the weighted average of the cycle exponents, by taking the same limit termwise. Upper semicontinuity therefore gives Λ(F,μ) ≥ c(F) for both choices of F. Since the largest exponent of the inverse is the negative of the smallest forward exponent, an ergodic limit is hyperbolic. In particular a conservative base is covered by the preceding overlap.

If the whole disk is dissipative, only the inverse gets a strictly positive lower bound from (9). The largest forward exponent of an ergodic saddle limit is at least zero by the same upper semicontinuity argument. Theorem 3 still applies if it is zero. The volume-expanding case reverses time. [BD, Example 4.7, published Example 4.9] sketches one-sided regularity and exposure under a **sufficiently small** Jacobian for limits of non-attracting periodic measures. Here the conclusion for saddle mixtures needs only strict dissipation in that direction, including where this smallness is unavailable. We prove unbranching directly, without proving regularity, treating arbitrary semi-neutral approximants or constructing a zero-exponent example outside the earlier criteria. [CL, Theorem 1.1] concerns support of invariant measures on J for dissipative maps. It does not supply the approximation hypothesis here.

[H, Main Theorem] concerns hyperbolicity and equality J = J∗. [CD, Theorem D] concerns stable irreducible algebraic families in normal form, with fixed multi-Jacobian for compositions. No such extension of the parameter disk, fixed multi-Jacobian, global algebraic stability or equality of the two Julia sets is used. References with direct links are in [README.md](README.md#references).
