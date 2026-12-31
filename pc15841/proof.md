# Global rigidity under a condition on the shape of small balls

## 1. Statement and scope

Let d ≥ 2, let f be a smooth diffeomorphism of the standard torus ℝᵈ/ℤᵈ, and suppose that a homeomorphism h satisfies h f h⁻¹ = T, where T(x) = x + α. Use Euclidean norms and assume

    dist(k · α, ℤ) ≥ γ |k|^(−t)     for 0 ≠ k ∈ ℤᵈ,    γ,t > 0.       (1)

Here smooth means C∞. In particular T and f are minimal. Haar probability is the unique T-invariant probability, by the Fourier character test. Translation averages of continuous functions converge uniformly to the Haar integral, first for characters by a geometric sum, then by uniform approximation.

**Theorem.** Under these assumptions the following are equivalent.

1. The given h is a smooth diffeomorphism.
2. The given h is quasiconformal, with any finite distortion bound.
3. There exists **one** point y for which

       sup over n ≥ 1 of κ(Dfⁿ(y)) < ∞,       κ(B) = ‖B‖ ‖B⁻¹‖.      (2)

4. The upper linear dilatation of h is finite at each point of some nonmeagre set, with no common bound required. Here d_T denotes the flat distance.

       L_h(x) = limsup_{r↓0}  max_{d_T(x,z)=r} d_T(h x,h z)
                             / min_{d_T(x,z)=r} d_T(h x,h z).

   The limsup is of the ratio at the same radius. Equivalently one may use h⁻¹ throughout condition 4.

No control on the scale of Dfⁿ(y) is required in (2). No smallness of f, invariant smooth volume, skew form or restriction to a full-measure subset of translation vectors is assumed. In particular a bi-Lipschitz or C¹ diffeomorphic conjugacy suffices. Even if just one of h and h⁻¹ is a C¹ map, its singular set is closed and invariant under the appropriate minimal map by the chain rule. It cannot be the entire torus by its nonzero degree, so that map is a C¹ diffeomorphism.

Here is a separate sufficient condition which will do the main work. Let Q be a lift of h⁻¹. For η > 0 consider the property

    For some r* > 0, for every x ∈ ℝᵈ and 0 < r ≤ r* there is
    A = A(x,r) ∈ GL(d,ℝ) such that

    sup_{|z|≤r} | A⁻¹ (Q(x+z) − Q(x)) − z | ≤ η r.                 (3)

**Affine approximation criterion.** There is an η₀ = η₀(d,t) > 0 for which (3) with η = η₀ implies conclusion 1. The matrices may vary with both parameters. There is no bound on their condition numbers in this criterion.

Sections 2–5 prove the criterion. A C¹ diffeomorphism satisfies (3) for every η by uniform continuity of its derivative and boundedness of the inverse derivative. This gives an independent route through the proof for that case. Sections 6–7 establish 4 ⇒ 2, 2 ⇒ 3 ⇒ 2 and derive (3) from 2. The implication 1 ⇒ 4 follows because smooth diffeomorphisms of a compact flat torus are bi-Lipschitz and the torus is a nonempty Baire space. Section 8 discusses sharp distinctions and previous work.

The question with only a homeomorphism remains open in this argument. In particular, (2) quantifies over **all** forward times at the same point. The proof gives no such bound from topological equicontinuity.

## 2. Coordinates and smoothing

If Q(x+m) = Q(x)+B m for m ∈ ℤᵈ, then B ∈ GL(d,ℤ). Change physical coordinates by B⁻¹, replacing f by B⁻¹ f B and Q by B⁻¹ Q. This preserves (3) by replacing A by B⁻¹ A, preserves finiteness in (2) up to a fixed factor, and preserves quasiconformality. The translation vector in the parameter space is unchanged. Now Q = id + periodic. Use the exact smooth lift F = Q T Q⁻¹ of f on ℝᵈ. It is smooth because locally it is a lift through smooth covering charts. All subsequent lift identities hold in ℝᵈ.

Fix an integer R ≥ 2. Take a real smooth kernel ρ supported inside the unit ball, of mass 1, with zero moments of orders 1 through R−1. One construction multiplies a nonnegative bump positive on a smaller ball by a polynomial of degree ≤ R−1. Solve for integration against this product to equal evaluation at 0 on that polynomial space. The weighted Gram matrix is positive definite. The kernel may change sign. Set

    S_s g(x) = ∫ ρ(z) g(x−s z) dz,
    |v|_{s,R} = max_{0≤j≤R} s^j ‖D^j v‖∞.

Smoothing reproduces affine maps and commutes with translation of the argument. All estimates below use absolute kernel norms. In the smoothing estimates of Sections 2–5, constants denoted by C may change and depend only on d, R and the chosen kernel. They are independent of the scale ratio L, the small parameters b, η, the number of steps and the matrices in (3).

For a smooth lift K of a diffeomorphism write

    Γ_K(x)[u,v] = DK(x)⁻¹ D²K(x)[u,v].

The following elementary estimate explains the normalization. If ‖Γ_K‖∞ ≤ b/r, then, for b|w|/r ≤ 1,

    |DK(y)⁻¹ (K(y+w)−K(y)) − w| ≤ C (b/r) |w|².                 (4)

Indeed M(a) = DK(y)⁻¹ DK(y+a w) has M(0) = I and derivative M(a) Γ_K(y+a w)[w,·]. Integration gives ‖M(a)−I‖ ≤ exp(a b|w|/r)−1 for 0 ≤ a ≤ 1. Integrate once more. This avoids a condition number factor.

## 3. Successive changes of coordinates

Take L ≥ 2 large, then b > 0 so small that bL is sufficiently small, then η > 0 sufficiently small compared with b. The precise order of choices is collected in Section 5. We construct smooth diffeomorphisms K, indexed by r = r₀ L^(−n), satisfying

    q = K⁻¹ Q = id + u,       ‖u‖∞ ≤ b r,       r ‖Γ_K‖∞ ≤ b.       (5)

K and q have identity lattice action. We never differentiate q.

**Initialization.** Take 0 < r₀ ≤ min(1,r*) and K = S_r Q at r = r₀. At any x use (3) with this center and radius, subtract the approximating affine map, and differentiate the kernel. This gives

    |A⁻¹(K(x)−Q(x))| ≤ Cη r,
    ‖A⁻¹ DK(x)−I‖ + r ‖A⁻¹ D²K(x)‖ ≤ Cη.

Thus K is a local diffeomorphism of the torus and hence a covering. Its degree is one, so it and its lift are diffeomorphisms. Also r ‖Γ_K‖∞ ≤ Cη. To see the inverse displacement estimate without a global Lipschitz assumption, apply (4) at x with b replaced by Cη. On |w| = r the normalized displacement has length ≥ r/2, whereas the target DK(x)⁻¹(Q(x)−K(x)) has length ≤ Cη r. The segment to that target does not cross the mapped boundary. The inverse point is therefore inside the ball, where (4) bounds |w| by twice the target length. This proves (5) if Cη ≤ b.

**Step.** Put s = r/L and

    P = S_s q = id + S_s u,        K₊ = K P,        q₊ = P⁻¹ q.

Here and below adjacent maps denote composition. For 0 ≤ j ≤ R+1,

    s^(j−1) ‖D^j(P−id)‖∞ ≤ C bL.                                (6)

This follows by kernel differentiation from (5). In particular ‖DP−I‖∞ ≤ 1/2 for the chosen bL, so P is a diffeomorphism with inverse Lipschitz constant ≤ 2.

To propagate (5), fix x, put y = q(x), and let w = q(x+z)−q(x) for |z| ≤ s. Then |w| ≤ s+2br ≤ 2s. By (4) and Q = K q,

    DK(y)⁻¹ (Q(x+z)−Q(x)) = w + e₁(z),       |e₁| ≤ C (b/L) s.

By (3) at scale s the same left side equals D(z+e₂(z)), where D = DK(y)⁻¹ A(x,s) and |e₂| ≤ η s. Taking z of length s in a maximizing direction for D gives (1−η)‖D‖ ≤ 2 + C b/L. Consequently

    sup_{|z|≤s} |q(x+z)−q(x)−D z| ≤ C (η+b/L) s.                 (7)

Subtract this local affine approximation inside the kernel at each x. Since S_s reproduces affine functions,

    ‖P−q‖∞/s + s ‖D²P‖∞ ≤ C (η+b/L).

Thus ‖q₊−id‖∞ ≤ 2 ‖q−P‖∞. The chain rule gives

    Γ_{K P} = (DP)⁻¹ ((Γ_K ∘ P)[DP,DP] + D²P).

It follows that ‖q₊−id‖∞/s + s ‖Γ_{K₊}‖∞ ≤ C (η+b/L). This is at most b for L large and η small compared with b, as required. The factor b/L in (7) is important. Using just the size of u in (6) would give a bound proportional to bL for the next curvature.

## 4. Decay of the smooth error

In the coordinates at r let

    K⁻¹ F K = T + v,           K₊⁻¹ F K₊ = T + v₊.

These are smooth lifts and v, v₊ are periodic. The exact equation (T+v) q = q T gives

    v ∘ q = u ∘ T − u,        ‖v‖∞ ≤ 2 b r.                       (8)

Smoothing this equation with P = id + S_s u gives a defect E satisfying

    E = (T+v) P − P T = v ∘ P − S_s(v ∘ q)
      = (v ∘ P − v) + (v − S_s v) + S_s(v − v ∘ q).              (9)

We claim that with X = |v|_{r,R},

    |E|_{s,R} ≤ C (b + L^(−R)) X.                              (10)

For the last term in (9), move all derivatives to the kernel and use ‖Dv‖∞ ‖u‖∞ ≤ b X. The middle term is bounded by C L^(−R) X by Taylor expansion of D^j v through order R−j−1, using the moments, for j < R. At j = R use the triangle inequality.

For the first term, order zero is bounded by C b X. At order 1 ≤ j ≤ R the leading chain-rule term is (D^j v ∘ P)[DP,…,DP]. Replacing these DP factors by identities gives an error of at most C bL L^(−j) X in the scaled norm by (6). Moving the evaluation point back from P(x) to x costs at most C b L^(−j) X for j < R. At j = R use 2 L^(−R) X directly. Every other term has i ≥ 1 derivatives on v with i < j and at least one factor D^a P with a ≥ 2. After multiplying by s^j it is bounded by C L^(−i) X times a product of factors s^(a−1) ‖D^a P‖∞. At least one such factor is O(bL) and the rest are bounded. This proves (10) using only R derivatives of v.

We next show that applying the inverse coordinate change preserves this estimate up to a constant.

    |v₊|_{s,R} ≤ C |E|_{s,R}.                                  (11)

Here the constant must work even if X/r is large. To verify it, dilate the argument and value by writing

    p(z) = P(sz)/s,    a(z) = p(z+α/s),    e(z) = E(sz)/s,
    v₊(sz)/s = p⁻¹(a(z)+e(z)) − p⁻¹(a(z)).

By (6) the positive-order derivatives of a through R and of p⁻¹ through R+1 are uniformly bounded. For the inverse this follows by differentiating p p⁻¹ = id successively, using ‖(Dp)⁻¹‖ ≤ 2. By (8)–(9), ‖e‖∞ ≤ C bL ≤ 1. Let M = ‖e‖_{C^R} using the maximum of the derivative norms including order zero. For 0 ≤ j ≤ R the interpolation bound is

    ‖D^j e‖∞ ≤ C ‖e‖∞^(1−j/R) M^(j/R).

For nonzero e this follows by Taylor interpolation along unit directions at R equally spaced nodes of spacing (‖e‖∞/M)^(1/R), with remainder controlled by the R-th derivative, and polarization. The endpoints are direct. In the chain-rule difference defining v₊(sz)/s, terms with no derivatives hitting e cost at most C ‖e‖∞ by the mean value theorem for the outer derivatives. The other terms have m ≥ 1 differentiated factors of e of total order j ≤ R. Their product costs at most

    C ‖e‖∞^(m−j/R) M^(j/R) ≤ C M.

This proves (11) after undoing the dilation. Combining (10) and (11) yields

    |v₊|_{s,R} ≤ C (b + L^(−R)) |v|_{r,R}.                     (12)

## 5. From error decay to the regularity of the given map

Fix an integer k ≥ 1 and set m = k+1. Choose an integer R with R−1 > d+t+m and choose the kernel accordingly. First choose L large enough for the b/L term in Section 3 to cost at most b/2 and for C L^(−R) in (12) to be at most L^(1−R)/2. Next choose b > 0 so that all the bounds on bL hold and C b in (12) is at most L^(1−R)/2. Finally choose η = η(d,t,k) > 0 small enough for initialization and the remaining Cη term of Section 3. All choices precede r₀ and impose no restriction on the initial smooth norm X₀.

Write r_n = r₀ L^(−n) and use the subscript n for quantities at r_n. Iteration gives

    ‖v_n‖∞ ≤ |v_n|_{r_n,R} ≤ X₀ L^(−n(R−1)) = O(r_n^(R−1)).                    (13)

The quantitative lower bound in (1) first enters here. Since |exp(2πi a)−1| ≥ 4 dist(a,ℤ) by concavity of sine on [0,π/2], (8) gives at any nonzero frequency l ∈ ℤᵈ

    |û_n(l)| ≤ ‖v_n‖∞ / |exp(2πi l·α)−1|
             ≤ (4γ)⁻¹ |l|^t ‖v_n‖∞.                           (14)

Although u_n is only continuous, P_n−id = S_s u_n with s = r_n/L is smooth. Its zero coefficient has size ≤ b r_n by (5). The smoothing multiplier is ρ̂(s l) with the 2π Fourier convention. For any N > d+t+m its absolute value is at most C_N (1+s|l|)^(−N), by integration by parts. Summing (14) over |l| ≤ 1/s and then over successive doubled annuli gives

    ‖P_n−id‖_{C^m} ≤ b r_n + C' ‖v_n‖∞ s^(−d−t−m).             (15)

Here C' may depend on γ, t and m. By (13) and the strict inequality for R the right side is summable.

The positive derivatives of K_n through m are uniformly bounded. Indeed, with a_n = ‖P_n−id‖_{C^m}, the first derivative is bounded by an initial constant times the finite product of 1+a_n. Inducting on j ≤ m, the leading term for D^j(K_n P_n) costs at most (1+a_n)^j ‖D^j K_n‖∞. Each lower term costs O(a_n) by the previous derivative bounds and at least one derivative of P_n of order ≥ 2. Iterating this scalar inequality gives the assertion.

Finally ‖q_n⁻¹−id‖∞ = ‖q_n−id‖∞ → 0, so K_n = Q q_n⁻¹ converges uniformly to Q by uniform continuity. Apply Arzelà–Ascoli to the periodic parts K_n−id through order m−1 to obtain Q ∈ C^k. This identifies the given lift directly.

Take η₀ = η(d,t,1) first. We get Q ∈ C¹. The singular set of DQ is T-invariant from F Q = Q T. It cannot be all of the torus since a degree-one C¹ map has integral of its signed Jacobian equal to one. Thus Q is a C¹ diffeomorphism. It now satisfies (3) with **every** η > 0, taking A = DQ(x) and shrinking r* as needed. Repeat the finite-order conclusion for each k. This proves the criterion, including smoothness of h by inversion. No fixed positive η was assumed to meet infinitely many smallness requirements at once.

One can also read off a conclusion before using (1). If (3) holds for every η, the construction through (13) works for any R, irrespective of arithmetic. For each fixed j it gives ‖D^j v_n‖∞ = O(r_n^(R−1−j)) when R > j+1. Taking one sufficiently late change of coordinates for each increasing j gives smooth conjugates approaching T in C∞. The coordinate changes can depend on j. Formula (14) is what converts these estimates into regularity of Q in the Diophantine case.

## 6. One orbit and quasiconformality

**From a nonmeagre set to an open set.** First work in the original charts. For integers m ≥ 1 and j ≥ 5 let E_{m,j} consist of the centers where the ratio in condition 4 is ≤ m for all 0 < r ≤ 1/j. For any fixed such r the numerator and positive denominator are continuous by compactness of the unit sphere and continuity of h. Thus each E_{m,j} is closed. Their countable union is exactly the set of finite upper linear dilatation. If this union is nonmeagre (not a countable union of nowhere dense sets), some E_{m,j} contains an open ball. Shrink it so that it and its image lie in flat coordinate neighborhoods. The metric characterization [V, Definition 22.2 and Theorem 34.1] in dimension d ≥ 2 now gives quasiconformality on that ball.

Every orbit enters the ball, and finitely many preimages cover the compact torus. On each preimage h = T^(−n) h fⁿ, so the local quasiconformal bounds propagate by smooth diffeomorphisms. The finite cover gives a global bound. The identical argument with the roles exchanged works for h⁻¹. This proves 4 ⇒ 2. This is a category condition. Positive measure alone does not supply the open ball by this argument. One consequence is that any counterexample to the original question must have infinite upper linear dilatation on a residual set for h and also on a residual set for h⁻¹.

**Derivative distortion.** We work after the linear normalization in Section 2. Write H = Q⁻¹, and let dx denote Haar probability on the torus. We use standard Euclidean quasiconformality in flat charts. We cite Väisälä [V] by numbered statements. A continuous orientation-preserving homeomorphism in the local Sobolev space W^{1,d} with

    ‖DH‖^d ≤ C det DH      almost everywhere                           (16)

is quasiconformal. Indeed it is absolutely continuous on almost every coordinate line segment (ACL), with locally d-integrable first derivatives, hence differentiable almost everywhere ([V], Remark 34.8(2)). At points with positive determinant, the product of the singular values is at most the smallest one times ‖DH‖^(d−1). Thus the ratio of extreme singular values is at most C and det DH ≤ C^(d−1) times the d-th power of the smallest singular value. At zero determinant the whole derivative vanishes by (16). This also gives the other dilatation bound of [V], Theorem 34.6, with a possibly larger constant. Conversely a quasiconformal homeomorphism is differentiable with nonzero Jacobian almost everywhere and bounded ratio there ([V], 33.3, 34.6). Inversion and composition preserve quasiconformality with the usual product bound ([V], 13.2). In particular the lifts of quasiconformal torus homeomorphisms are globally quasiconformal with a uniform bound, by periodicity and [V], 34.7.

If h is quasiconformal, the entire family fⁿ = h⁻¹ Tⁿ h has uniformly bounded quasiconformal dilatation. For each n the corresponding derivative ratio bound extends from almost everywhere to everywhere by smoothness. This proves (2).

Conversely suppose (2) holds with bound M ≥ 1. For i,n ≥ 0,

    Dfⁿ(fⁱ y) = Df^(i+n)(y) (Dfⁱ(y))⁻¹.

By density of the forward orbit and continuity for each fixed n, κ(Dfⁿ) ≤ M² everywhere. This also holds for negative n by inversion. Since f has degree one, J_n = det Dfⁿ > 0. The largest singular value is at most M² times each other singular value. Multiplication gives

    ‖Dfⁿ‖^d ≤ C J_n,     C = (M²)^(d−1).                          (17)

To recover h itself, consider the smooth identity-lattice lifts

    H_N(x) = (1/N) Σ_{n=0}^{N−1} (Fⁿ(x) − n α).

Writing Q(x) = x + U(x) with periodic U gives Fⁿ(x) − nα = H(x)+U(H(x)+nα). Hence H_N converges uniformly to H plus a constant. Convexity and (17) imply

    ‖DH_N‖^d ≤ (C/N) Σ_{n=0}^{N−1} J_n.                           (18)

Each J_n has integral one. The measures on the right without C converge weakly to μ = (h⁻¹)∗dx, where the star denotes pushforward from the translation torus to the physical torus. Indeed ∫ φ J_n dx = ∫ φ(f^(−n) x) dx, and the backward averages converge uniformly to ∫ φ dμ. Since d > 1, weak compactness in L^d and the uniform limit show H ∈ W^{1,d} locally, with DH_N converging weakly along a subsequence to DH. Testing (18) against nonnegative continuous functions and using weak lower semicontinuity of the weighted convex integral gives

    ‖DH‖^d dx ≤ C μ.                                                (19)

To identify μ, mollify H to smooth identity-lattice lifts G_j converging uniformly and strongly in W^{1,d} on a period cell. This is a separate approximation from H_N. Their Jacobians converge in L¹ to det DH by multilinearity and Hölder's inequality. For every continuous periodic ψ the degree formula gives

    ∫ ψ(G_j(x)) det DG_j(x) dx = ∫ ψ(x) dx.

This follows by integrating the pullback of a top form under a degree-one map, with uniform approximation for continuous ψ. Taking the limit and using the homeomorphism H on the torus gives det DH dx = μ, including as a signed-measure identity. Explicitly, take ψ = φ ∘ h⁻¹ for arbitrary continuous φ on the physical torus. Thus (19) is exactly (16). This proves 3 ⇒ 2. No change-of-variables formula for a possibly singular topological conjugacy was assumed.

## 7. From a quasiconformal conjugacy to (3)

**Invariant conformal structure.** We now have a quasiconformal Q and the uniform derivative ratio bound from Section 6. Normalize

    C(y) = (det Df(y))^(−1/d) Df(y).

The associated products are the same determinant normalization of Dfⁿ(y). Their norms and inverse norms are uniformly bounded because their singular values have product one and bounded ratio. A continuous field G of positive definite symmetric matrices of determinant one exists with

    C(y)ᵀ G(f y) C(y) = G(y).                                      (20)

This is the bounded matrix cocycle theorem of Coronel, Navas and Ponce [CNP, Theorem A], for the minimal action generated by f on the compact torus and this continuous cocycle. For completeness here is the compact-group argument in this case. The skew map (y,B) ↦ (f y,C(y) B) on the torus times SL(d,ℝ) has a compact two-sided orbit closure starting at an identity matrix. Choose a nonempty compact minimal invariant subset E there. Its projection is the full torus by minimality. The right stabilizer J = {R : E R = E} is a compact subgroup, being closed and contained in B⁻¹ E_y for any B in a fiber E_y. Each fiber is B J. Indeed if B and B' belong to the same fiber, E and its right translate by B⁻¹ B' intersect, so they coincide by minimality. Average the Euclidean inner product over J with Haar probability to obtain a J-invariant positive matrix W, and normalize its determinant to one. Then G(y) = B^(−ᵀ) W B⁻¹ is independent of the fiber representative and continuous by compactness of E. This proves (20).

**Pullback.** At almost every x set

    D(x) = |det DQ(x)|^(−2/d) DQ(x)ᵀ G(Q(x)) DQ(x).

This is positive definite of determinant one. At simultaneous differentiability points of Q at x and x+α, with nonsingular derivatives, differentiate F Q = Q T. Equation (20) implies D(x+α) = D(x), since determinant normalization cancels the scalar. These points have full Haar measure by [V], 33.3 and 34.6. Ergodicity makes D a single constant matrix D₀ almost everywhere. In particular

    G(Q(x))^(1/2) DQ(x) D₀^(−1/2)

is a scalar times an orthogonal matrix almost everywhere. We have used no continuity of DQ.

**Magnifications.** Suppose (3) fails for some η > 0 at centers x_j and radii r_j → 0, in the sense that no A works there. Set B = D₀^(−1/2), C_j = G(Q(x_j))^(1/2), and

    g_j(z) = C_j [Q(x_j+r_j B z)−Q(x_j)] / λ_j,

where λ_j > 0 makes |g_j(e₁)| = 1. These are global quasiconformal homeomorphisms of ℝᵈ with a common bound, since B is fixed and C_j and its inverse are uniformly bounded. They fix 0 and extend fixing infinity by [V], 17.3. On each fixed bounded ball in z the matrix

    C_j G(Q(x_j+r_j B z))^(−1/2)

tends uniformly to I by uniform continuity on the torus. By the pullback identity, Dg_j is almost everywhere this matrix times a similarity. Thus on each such ball **both** dilatations tend to one, by the singular value bounds in [V], 34.6. Null sets remain null under the invertible affine source changes.

On the one-point compactification the three images of 0, e₁, infinity stay mutually separated in the chordal metric. By [V], 19.4(2) and 20.5, extract a uniformly convergent subsequence. For clarity, also pass to a subsequence with g_j(e₁) → v on the unit sphere. The limit is nonconstant and takes at least three values. By [V], 21.1 it is a homeomorphism onto its image. This image is the entire sphere by surjectivity and uniform convergence on the compact sphere. The convergence is Euclidean uniform on compact subsets of ℝᵈ since infinity is fixed. By lower semicontinuity of both dilatations on every fixed ball ([V], 37.2), the limit is 1-quasiconformal there. By [V], 34.7 and 17.3 it is 1-quasiconformal on the sphere.

The whole-sphere Liouville theorem ([V], Remark 13.7(2), including d = 2) makes this limit Möbius, allowing a reflection if needed. Fixing 0 and infinity and mapping e₁ to a unit vector makes it a linear orthogonal map O. On |z| ≤ ‖B⁻¹‖ the convergence to O now gives (3) with error o(r_j) by taking

    A_j = (λ_j/r_j) C_j⁻¹ O B⁻¹.

Indeed write z = B⁻¹ w/r_j for |w| ≤ r_j. The normalized error is r_j B O⁻¹ (g_j(z)−O z). This contradiction proves (3) for every η. Sections 2–5 finish the proof.

## 8. Checks on the scope

*Large, nonconstant distortion.* In two dimensions take α = (√2, √3). For a nonzero integral pair (p,q) and the nearest integer l to p√2+q√3, the four sign conjugates of p√2+q√3−l have nonzero integer product by the independence of 1, √2, √3 over the rationals. The other three factors have size O(|(p,q)|). Thus (1) holds with t = 3. One may conjugate by smooth periodic shears of arbitrary amplitude and a circle reparametrization with positive nonconstant derivative. Condition (2) follows by factoring Dfⁿ through the conjugacy at the two endpoints. For example, Q(x,y) = (x,y+a sin(2πx)) alone already allows unbounded C¹ distance of the resulting family from T as |a| increases. The checks in check.py also use a composition with variable Jacobian.

*Resonance.* For α = (√2,0) the bi-Lipschitz map Q(x,y) = (x+dist(y,ℤ),y) commutes with T but is not C¹. The iterate derivatives of f = T are identities. The mode (0,1) has zero divisor. This tests the given-conjugacy conclusion.

*Nonresonance alone.* Let β = Σ_{j≥1} 10^(−j!) and m_j = 10^(j!). The decimal has unbounded gaps and is irrational. For j ≥ 2,

    dist(m_j β, ℤ) ≤ 2 m_j^(−j).

Choose a real θ outside the countable set giving a resonance of (β,θ). Put

    u(x) = Σ_{j≥2} m_j^(−2) cos(2π m_j x),
    Q(x,y) = (x,y+u(x)),                       T = T_{(β,θ)}.

The derivative series converges uniformly. The Fourier coefficients of the distributional second derivative at m_j have constant nonzero magnitude, so u is not C² by the Riemann–Lebesgue lemma. Yet Q T Q⁻¹ has vertical displacement θ + u(x+β)−u(x), smooth since in derivative order a the j-th difference term is bounded by C_a m_j^(a−2−j). The derivatives of all iterates are uniformly bounded with bounded inverses by C¹ conjugacy. This shows exactly why (1) enters (14), even for a minimal system. Neither example contradicts the theorem.

### Relation to previous work

The unrestricted question is [FK, Question 1] and [ABD, Problem 30]. The C¹ diffeomorphism case was posed separately by Gogolev [G]. Karaliolios [K, Theorem 3.1] requires closeness to the translation in addition to a rotation condition. Argentieri and Corsi [AC, Theorem 1.8] require smallness on an analytic domain. In our normalized coordinates the rotation condition follows from bounded deviation of the lifts, but neither initial smallness requirement is used. Mere knowledge of the rotation vector would not supply Q. Forni and Kanigowski [FoK, Conjectures 1.1 and 1.2 and discussion] distinguish their counterexamples to a different conjecture from the present question. The additional argument here is the propagation of (5) and the linear contraction (12) in successive coordinates, followed by (14)–(15). The standard conformal-structure and quasiconformal results by themselves do not give smoothness. There is no priority claim beyond the literature and public submissions checked.

### References

- [PC] [Physics Commons PC-15841](https://openrsi.foundation/openrsi-physics/commons/p/PC-015841/).
- [G] A. Gogolev, [Rigidity of Diophantine torus translations](https://mathoverflow.net/questions/58546/rigidity-of-diophantine-torus-translations), question, 2011.
- [FK] B. Fayad and R. Krikorian, [Some questions around quasi-periodic dynamics](https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf), Questions 1–3.
- [ABD] A. Abrams, J. Bochi and D. Damjanović, [Open Problems from 2020 Vision for Dynamics Conference in Będlewo](https://api.pageplace.de/preview/DT0400.9781009278874_A49238489/preview-9781009278874_A49238489.pdf), §1.2.12, Problem 30, printed page 10.
- [K] N. Karaliolios, [Local Rigidity of Diophantine translations in higher dimensional tori](https://arxiv.org/pdf/1612.05564v2), Theorem 3.1.
- [AC] F. Argentieri and L. Corsi, [On the linearization of analytic diffeomorphisms of the torus](https://arxiv.org/pdf/2404.04410), Theorem 1.8.
- [FoK] G. Forni and A. Kanigowski, [Counterexamples to a rigidity conjecture](https://arxiv.org/pdf/2108.09584), §1.
- [CNP] D. Coronel, A. Navas and M. Ponce, [On bounded cocycles of isometries over a minimal dynamics](https://arxiv.org/pdf/1101.3523), Theorem A.
- [V] J. Väisälä, [Lectures on n-Dimensional Quasiconformal Mappings](https://sites.gtiit.edu.cn/rasilagroup/wp-content/uploads/sites/11/2019/12/VaisalaLNM.pdf), Lecture Notes in Mathematics 229 (1971), [DOI 10.1007/BFb0061216](https://doi.org/10.1007/BFb0061216). The specific numbered results used are listed in Sections 6–7. The whole-sphere theorem in Remark 13.7(2) is invoked as a classical result, not re-proved here.
