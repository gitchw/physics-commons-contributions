# A Ricci continuity criterion for marked length rigidity

## 1. Statements and scope

Fix a smooth metric g of strictly negative sectional curvature on a connected closed manifold M of dimension n ≥ 3. All competing metrics are smooth and strictly negatively curved. For each nonidentity conjugacy class c in π₁(M) let L_g(c) be its translation length, equivalently the length of its closed geodesic with the specified multiplicity. Every comparison below uses the same c. We write μ for Liouville probability on the g-unit tangent bundle SM and ν for normalized g-volume. The source keys refer to [the bibliography](README.md#sources).

Fix 0 < a < b and require

    −b² ≤ sec_h ≤ −a².                                             (1)

The constants can be chosen with the range of g in the interior. There is no pinching ratio requirement. Fix 0 < r₀ < inj(g)/4. For a covariant tensor q let

    [q]_log = sup  log(e r₀/d) |q(x) − P(y→x) q(y)|_g,
    ‖q‖_log = ‖q‖∞ + [q]_log,                                      (2)

where the supremum uses 0 < d = d_g(x,y) ≤ r₀ and g-parallel transport on the short segment. This norm is equivalent to taking the same modulus in finitely many smooth charts on smaller patches, with a sup norm term. Indeed distances are locally comparable and the change from transport to component comparison is O(d) times the sup norm. Define

    H = ‖h − g‖_{C^{1,3/4}} + ‖Ric(h) − Ric(g)‖_log.

Ricci tensors have two covariant indices. Sobolev and Hölder norms without a metric label use g.

**Theorem 1.** There exist ε > 0 and C depending only on the fixed data such that if H < ε and L_h ≥ L_g class by class, a smooth diffeomorphism Φ isotopic to the identity gives f = Φ∗ h − g with D∗ f = 0 and

    ‖f‖_{H^{1/2}}² ≤ C H liminf_j (L_h(c_j)/L_g(c_j) − 1)          (3)

for every sequence for which the g-periodic orbit probabilities of c_j converge weakly to μ. Here D is the symmetrized covariant derivative on one-forms and D∗ is its formal adjoint. Such sequences exist by periodic approximation [DK, Remark 3.2(2)]. One can replace the liminf by the supremum of the excess over all classes.

In particular, equality of marked lengths implies Φ∗ h = g. For each fixed 0 < α < 1, sufficiently small C^(2,α) distance suffices, since curvature then differs by a small C^α tensor. This is a fixed-reference theorem. No constancy of lengths along a path is assumed.

There is a two-sided formulation. Put s = inf_c L_h(c)/L_g(c) and S = sup_c L_h(c)/L_g(c). Uniform comparison gives |s−1| ≤ C H. Replacing h by s^(-2)h leaves covariant Ricci unchanged and only enlarges the fixed curvature interval by a bounded factor. Applying (3) after reducing ε gives

    ‖s^(-2) Φ∗ h − g‖_{H^{1/2}}² ≤ C H (S/s − 1).                  (4)

Thus the conclusion for equality uses no volume assumption.

**Theorem 2.** Keep (1), fix a modulus ω on (0,r₀] with ω(t) log(e r₀/t) → 0 as t ↓ 0, and assume that along every h-geodesic segment of length t ≤ r₀ the endpoint Ricci tensors, compared by h-parallel transport in h-norm, differ by at most ω(t). Suppose L_h = L_g. There exists δ > 0 depending on g, a, b, r₀ and ω such that either of the following implies isometry.

1. The unmarked Gromov–Hausdorff distance from h to g is less than δ.
2. For some smooth diffeomorphism F from (M,g) to (M,h) homotopic to the identity,

       ∫_M (J_F / σ_min(dF)^n − 1) dν < δ.                           (5)

   Here J_F is the absolute volume Jacobian and σ_min is the least singular value. The integrand is the inner distortion minus one. Equivalently the integral is the excess over one of the n-energy of the inverse measured with the operator norm and divided by Vol_g(M), by change of variables.

Condition (5) is invariant under changing the target metric by a conformal factor. It permits unrestricted pointwise scale and does not require a small supremum of distortion. The intrinsic bounds still apply to h. Theorem 2 concludes existence of an isometry as in the question, without asserting that it realizes a prescribed outer automorphism.

Neither theorem settles the unrestricted conjecture. The logarithmic condition in Theorem 1 is stronger than a small sup norm of the curvature difference alone.

## 2. Coordinates and the measured error

First put h in solenoidal coordinates. There is a smooth Φ isotopic to the identity with

    k = Φ∗ h = g + f,      D∗ f = 0,
    ‖f‖_{C^{1,3/4}} + ‖Ric(k) − Ric(g)‖_log ≤ C H.                 (6)

Here are details to ensure that the change of coordinates does not cost a curvature derivative. In a C^(2,3/4) exponential chart near the identity solve for ψ from

    D∗_{ψ∗ g} h = 0.

This takes values in C^(0,3/4) one-forms. It is a smooth Banach space map in ψ and the C^(1,3/4) argument h since only the fixed g is composed with ψ. Differentiating the identity D∗_{ψ∗ g}(ψ∗ g) = 0 gives the derivative in ψ at (id,g) as −2D∗D on the metric dual of the vector field. This is elliptic and self-adjoint. Its kernel consists of Killing fields, zero by the Bochner identity and negative Ricci curvature. Schauder and Fredholm theory give the inverse. The implicit function theorem and elliptic bootstrapping for the resulting quasilinear system give a smooth ψ within C‖h−g‖_{C^{1,3/4}} of the identity in C^(2,3/4). Take Φ = ψ inverse. Naturality and the same inverse map bound prove the assertion on f. For Ricci use

    Ric(k) − Ric(g) = Φ∗ (Ric(h) − Ric(g)) + Φ∗ Ric(g) − Ric(g).

In charts a uniformly bi-Lipschitz change preserves the modulus in (2) up to constants. The factors from the differential are uniformly Lipschitz. The second difference on the right is O(H) in C¹ since Ric(g) is fixed smooth. This proves (6). This inverse-coordinate argument is also used in [PC, §3].

Write E f(x,v) = f_x(v,v), u = E f, m = ∫ u dμ and X = ‖f‖_{H^{1/2}}. Along a g-unit periodic orbit γ in class c of period ℓ,

    ℓ ≤ L_k(c) ≤ length_k(γ) = ∫₀^ℓ √(1+u) dt ≤ ℓ + ½ ∫₀^ℓ u dt.   (7)

The first inequality uses the marking and Φ isotopic to the identity. Every period of u is nonnegative. We will prove the two bounds

    X² ≤ C H m,               m ≤ 2 liminf_j (L_k(c_j)/L_g(c_j) − 1) + C X².    (8)

For the first, use a curvature test in the normal operator. For the second, estimate how much length the competitor can save by moving each closed curve. The constants are independent of periods, of derivatives of the curvature of k and of the particular Φ satisfying (6) with the stated bounds.

## 3. A coercive curvature test

Let φ_t be the g-geodesic flow. For observables v and w define

    Cov_t(v,w) = ∫ (v ∘ φ_t − mean(v)) w dμ.

Use the mean-augmented normal operator N on symmetric two-tensors, in the normalization

    ⟨Nf,q⟩ = m mean(Eq) + ∫_ℝ Cov_t(u,Eq) dt.                        (9)

The base pairing uses ν. A constant rescaling of the base density simply rescales the adjoint of E. We use the following fixed-metric inputs.

- The flow is contact Anosov. For 0 < β < 1, the covariance is bounded by C exp(−λ|t|) times the product of the C^β norms [Liv, Theorem 2.4]. For example smooth both observables at a scale exponentially decreasing with |t|, with exponent small enough for the C¹ estimate. Negative times follow by invariance.
- By [GL, Proposition 4.5], (7) gives u + Yw = B ≥ 0 where Y generates the flow, w is Hölder and differentiable along the flow with Hölder derivative, and ‖B‖_{C^η} ≤ C H for some fixed η > 0. Use input exponent 1/2. In particular mean(B) = m ≥ 0. One may replace u by B in (9). The integrated difference on [−T,T] pairs w ∘ φ_T − w ∘ φ_{−T} with Eq and tends to zero by mixing.
- By [GL, Proposition 2.2], [GoL, §4] and [GKL, §2 and Lemma 2.1], N is a positive self-adjoint pseudodifferential operator of order −1. It annihilates potentials Dp and has range in ker D∗. Its principal symbol is positive definite on the kernel of contraction with a nonzero frequency, and for solenoidal f,

      ⟨Nf,f⟩ ≥ c ‖f‖_{H^{−1/2}}².                                  (10)

  The injectivity hypothesis here holds by negative curvature. The mean term in (9) is essential for the constant metric direction. Indeed f = g gives u = 1 and zero centered covariance against every test, although g is solenoidal and nonzero.

We claim there is a fixed A > 0 such that

    Z = 2(Ric(k) − Ric(g)) + A f,
    ⟨Nf,Z⟩ ≥ c X²,     ‖Z‖_{H^{−3/2}} ≤ C X,     ‖Z‖_log ≤ C H.     (11)

To prove this, let Δ = ∇∗∇ with nonnegative symbol. The formula for twice the linearized Ricci tensor on D∗ f = 0 is

    2 Ric'_g(f) = Δ f − Hess_g(tr_g f) + R₀ f,

where R₀ is a fixed smooth endomorphism. Indeed in a g-normal frame the two mixed second derivatives in the Ricci variation are derivatives of the divergence after commuting derivatives, whose commutators contribute curvature times f. The pure trace derivative has sign minus. The Hessian is a potential and pairs to zero against Nf.

We detail the first-order elliptic estimate. On solenoidal tensors,

    ⟨Nf,Δ f⟩ ≥ c₁ X² − C₁ ‖f‖₂².                                  (12)

The symmetric part (ΔN + NΔ)/2 has principal symbol |ξ|² σ(N), positive on the solenoidal subspace. Add D R D∗ where R has scalar principal symbol |ξ|^(-1) on one-forms and is self-adjoint of order −1. This adds zero to the pairing and makes the principal symbol positive definite on all tensors, since the orthogonal complement is the image of the symbol of D. Quantize the positive square root of that combined principal symbol to an elliptic operator of order 1/2. Its adjoint times itself differs from the combined operator by an order zero operator. An elliptic parametrix bounds X by a constant times the L² norm of this square root operator applied to f plus ‖f‖₂. This proves (12). The R₀ pairing costs at most C‖f‖₂². Interpolation bounds ‖f‖₂² by an arbitrarily small multiple of X² plus a fixed multiple of ‖f‖_{H^{−1/2}}². Now choose A large using (10).

For the nonlinear error, the difference of the two connections is k inverse contracted with a fixed combination of ∇f components. Ricci difference is a linear combination of its covariant derivatives and quadratic products of the connection difference. Subtract the linearization. What remains consists of derivatives of terms of type

    (k inverse − g inverse) ∇f

and products of two first derivatives with smooth coefficients in g and k. Its H^(−3/2) norm is ≤ C H X. Indeed ‖∇f‖_{H^{−1/2}} ≤ C X. Multiplication by a C^(0,3/4) function is bounded on H^(−1/2) by duality, since on H^(1/2) the difference quotient formula has an integrable error with radial power 2(3/4)−2. The inverse difference and one of the two gradient factors each cost at most C H in this multiplier norm by (6). The outer derivative loses one order. Since ‖Nf‖_{H^{3/2}} ≤ C X, the pairing error is absorbed for small H. The same expansion gives the negative Sobolev bound in (11), and (6) gives the logarithmic one.

## 4. Balancing smoothing and mixing

Assume X > 0 and take x = X/(C₀ H) with C₀ large enough that 0 < x ≤ 1/2. There exist self-adjoint smoothing operators S_r, 0 < r < 1/2, such that

    ‖S_r Z‖∞ ≤ C r^{−(n+3)/2} ‖Z‖_{H^{−3/2}},
    ‖S_r Z − Z‖∞ ≤ C ‖Z‖_log / log(e/r),
    ‖S_r Z‖_{C¹} ≤ C r^(-1) ‖Z‖∞,
    ‖(I−S_r) W‖₂ ≤ C r^(3/2) ‖W‖_{H^{3/2}}.                        (13)

For example use real cutoffs χ_i supported away from chart edges with sum of squares one. In local orthonormal bundle frames conjugate by the square root of the volume density to Euclidean L². Sandwich convolution by a smooth nonnegative even unit-mass bump of radius r between copies of χ_i and sum, shrinking the maximal radius to fit the charts. The first bound is the H^(3/2) size of a translated rescaled kernel. The second follows by the modulus, including smooth cutoff and density errors O(r). The third follows by differentiating the bump. For the last, evenness gives a Fourier error bounded by C min(1,r²|ξ|²) ≤ C(r|ξ|)^(3/2).

First apply the first two estimates with r a fixed small multiple of x^(1/(n+3)). Then

    ‖Z‖∞ ≤ C H (√x + 1/log(e/x)) ≤ C H / log(e/x).                   (14)

Next take a different radius ρ = c₂ x and put z = E S_ρ Z. By self-adjointness and (13),

    |⟨Nf,Z − S_ρ Z⟩| ≤ C ρ^(3/2) X H ≤ (c/2) X²

for c₂ sufficiently small, with c from (11). Here we used ‖Z‖₂ ≤ C H. The averaging kernels are bounded on the sup norm, so ‖z‖∞ ≤ C H/log(e/x) and ‖z‖_{C¹} ≤ C H/x.

Use (9) with q = S_ρ Z and the positive representative B. For |t| ≤ T each covariance has absolute value at most 2m‖z‖∞. For the remaining times use mixing with an exponent below min(η,1). It follows that

    (c/2) X² ≤ C (1+T) m H / log(e/x) + C exp(−λT) H²/x.

Taking T = C₃ + C₄ log(1/x) with λC₄ ≥ 3 and C₃ sufficiently large absorbs the last term and proves the first inequality of (8). If X vanishes the assertion is immediate. The first smoothing scale recovers a factor inverse to the mixing time. The second makes the mixing estimate uniform even when derivatives of Ricci are large.

## 5. Moving a periodic curve at bounded curvature

Here is the geometric estimate that will be used for every period. All objects in this section use a metric k satisfying (1), with no curvature derivative bound. Work on its simply connected complete cover. Let β be the unit-speed axis of a nonidentity deck transformation τ, oriented so τ advances its parameter by L > 0. Suppose α is any unit-speed smooth curve with α(s+P) = τ α(s). Write T = α′, U = ∇_s T, and η = sup |U|. For η sufficiently small depending only on a,b, there is a τ-equivariant vector field W along α orthogonal to T such that

    L ≥ P − ∫₀^P ⟨U,W⟩ ds + c ∫₀^P (|W|² + |∇_s W|²) ds.           (15)

In particular the gain from replacing α by the axis is bounded by a constant times the squared dual H¹ norm of its first variation, uniformly in P. We give the construction since a pointwise bound by squared acceleration would be too costly.

**Distance to the axis.** Let p(s) be the parameter of the nearest point on β. Existence and uniqueness follow from properness along a line and strict convexity of squared distance in a Hadamard manifold. The nearest point equation has positive second derivative in the line parameter for the squared distance, so p is smooth. Distance to the line is smooth off it. At a positive maximum R of this periodic distance the unit vector T is perpendicular to the radial segment. Its distance Hessian is at least a tanh(aR). Indeed the second variation is the index form of the perpendicular Jacobi field with terminal value T and initial endpoint free along the totally geodesic line. There is no initial boundary curvature term. In a parallel frame the form is at least

    ∫₀^R (|J′|² + a² |J|²) dt ≥ a tanh(aR).

For the last inequality even the initial value can be left entirely free. The minimizer with terminal T is cosh(at) T / cosh(aR) in this frame. Consequently 0 ≥ a tanh(aR) − η and R ≤ C η for η small. If R = 0 the curve travels on the line with unit speed and (15) holds with W zero.

**A normal graph over α.** We show that the direction of the line at the footpoint transported back to α(s) makes angle o(1) with T up to reversal, uniformly as η → 0. For clarity the following estimates explain why only bounded curvature is needed.

Take normal coordinates based at x = α(s) with frames obtained by radial parallel transport. On a ball of small radius r the differential of log_x differs from transport back to x by O_b(r²), and the covariant derivatives of the radial frame are O_b(r). For the first assertion the Jacobi equation on a radial segment parametrized on [0,1] has coefficient norm ≤ C_b r². The solution starting at zero with initial derivative V is tV + O_b(r² t)|V| in a parallel frame, by integrating twice and absorbing the error. Invert the endpoint differential. For the second, vary the endpoint with unit speed and commute its derivative with parallel translation along the radius. The derivative of the transported frame is an integral of curvature applied to the radial velocity and the variation field of size ≤ C t by the same Jacobi estimate. This costs O_b(r). These estimates also give the following endpoint formula for a varying short segment of length d from x to y with velocities T and V:

    ∇_s log_x y = transport(y→x) V − T + O_b(d²)(|T|+|V|).          (16)

Indeed the endpoint Jacobi field has initial value T and initial derivative ∇_s log_x y. Solving its integrated equation for this derivative gives (16).

Take t = √η for η > 0. Both α from s to s+t and the axis arc from p(s) to p(s+t) are in the ball of radius 4t about x for η small. Write l = p(s+t) − p(s), so |l| ≤ t+2R. Let V₀ be the transported unit tangent at p(s). Integrating in these coordinates gives

    log_x α(s+t) = t T + O_b(t³ + η t²),
    log_x β(p(s+t)) = log_x β(p(s)) + l V₀ + O_b(t³).

Indeed velocity components in the radial frame change at rate O_b(t)+η or O_b(t), and the log differential adds O_b(t²) to the velocity. The two left sides differ by O(R) by the differential estimate along the connecting segment. Thus |tT − lV₀| ≤ C(t³ + η t² + R) = o(t), proving the angle assertion. For η = 0 the distance bound already gives R = 0.

Now solve for u(s) near p(s) from

    ⟨log_{α(s)} β(u(s)), T(s)⟩ = 0.

At the footpoint the absolute value of the left side is ≤ R. On |u−p(s)| ≤ 3R its derivative in u has constant sign and absolute value 1+o(1), by the angle and radial estimates. Hence there is a unique nearby root, smooth and satisfying u(s+P) = u(s)+L. Put W = log_{α(s)} β(u(s)). Then |W| ≤ 4R. Differentiating the orthogonality and using (16) gives

    u′ ⟨transport β′, T⟩ = 1 − ⟨W,U⟩ + O_b(R²)(1+|u′|).

Thus |u′| = 1+o(1). Its continuous nonzero sign is positive by periodic advancement. Formula (16) now gives |∇_s W| = o(1) uniformly. The graph has length L on one period. This argument takes place on the cover and requires no embedded tube in the quotient.

**Length estimate.** Parametrize radial segments by r in [0,1] and use parallel frames along them. The variational field J from changing s starts at T with derivative B₀ = ∇_s W. Write the Jacobi equation as J″ = K(r)J, where K is the negative curvature endomorphism for radial velocity W. We have ‖K‖ ≤ C_b |W|² and ⟨T,K(r)T⟩ ≥ a² |W|² since T is perpendicular to W in these frames. Integration gives

    J(1) = T + B₀ + ∫₀¹ (1−r) K(r) J(r) dr,
    sup |J(r) − T| ≤ C_b (|B₀| + |W|²).

Therefore the T component of J(1) is at least 1 − ⟨W,U⟩ + (a²/4)|W|² for small η, using ⟨T,B₀⟩ = −⟨W,U⟩. The perpendicular component is the perpendicular part of B₀ plus O_b(|W|²). As |J(1)| is near one, its excess over its T component is at least a fixed positive multiple of the squared perpendicular component, by rationalizing the difference. The discarded terms are bounded by C_b |W|⁴ and C η² |W|², which are absorbed by decreasing the smallness threshold. Integrating proves (15).

## 6. A short segment average and the half derivative

Apply (15) to a lifted g-unit geodesic γ from (7), reparametrized by k-arclength s. Here P = length_k(γ), L = L_k(c), ds = w dt with w = √(1+u), v = γ′(t). By (6) the k-acceleration is uniformly O(H) by the connection difference and differentiation of w. The H¹ norm along γ in the g parameter with g connection and the corresponding k norm in s are uniformly equivalent, by bounded speeds and the connection difference. Use unnormalized integrals on a period for these norms.

Define a covector A_f on SM by A_f(x,v)(V) = (∇_V f)_x(v,v), using g. The first variation of k-length along γ in a periodic field V equals

    −∫₀^P ⟨U,V⟩_k ds
      = ∫₀^ℓ [ A_f(V)/(2w) + k(v,∇_t V)/w ] dt.                   (17)

This follows by differentiating the length with the torsion-free g connection. The term ∫ g(v,∇_t V) dt vanishes by periodicity and ∇_t v = 0. The remainder after subtracting ½∫ A_f(V) dt is bounded by

    C (∫₀^ℓ |f(γ(t))|² dt)^(1/2) ‖V‖_{H¹},

since |1/w−1| ≤ C|f| and ‖∇f‖∞ is bounded. In particular a tangential component of V for g causes no difficulty.

Choose d₀ < inj(g)/4. Take a smooth nonincreasing cutoff χ on [0,∞) equal to one near zero and zero near and beyond d₀. Put w₀(r) = exp(−r)χ(r). For a covector observable A define

    T A(x,v) = ∫₀^{d₀} w₀(r) P_r A(φ_r(x,v)) dr,

where P_r transports back along the g-geodesic. On each periodic orbit we have

    ‖A‖_{(H¹)∗} ≤ C ‖T A‖₂.                                       (18)

To see this, shifts with parallel transport act isometrically on periodic H¹ sections and on their duals, since covariant differentiation along the same curve commutes with these shifts. Denote the shift by S(r). Integration by parts yields

    (1−∇_t) T A = A − ∫₀^{d₀} exp(−r)(−χ′(r)) S(r)A dr.

The positive weight in the last term has mass strictly less than one, independent of the period. Move its norm to the left after solving for A and use the L² to dual H¹ bound on 1−∇_t. This proves (18), including for nontrivial normal holonomy. In contrast, the unweighted average over a fixed interval annihilates a scalar mode with one full oscillation on that interval. It cannot replace T in (18).

Using (17) and (18) at V = W in (15), then completing a square in ‖W‖_{H¹}, gives

    0 ≤ P − L ≤ C ∫₀^ℓ (|f|² + |T A_f|²)(φ_t(γ(0),v(0))) dt.       (19)

Here |f| denotes its norm at the basepoint. No factor proportional to the period occurs in C.

**Averaging.** We claim

    ∫_{SM} |T A_f|² dμ ≤ C ‖∇f‖_{H^{−1/2}}² ≤ C X².                (20)

For details let B be a three-covariant tensor and let E₂ B(v) denote the covector B(·,v,v). Expand the squared norm of T E₂ B and use invariance of μ and parallel transport. With w₀ extended by zero to negative arguments the resulting pairing is

    ∫_ℝ K(t) ∫_{SM} ⟨E₂ B(x,v), P_t E₂ B(φ_t(x,v))⟩ dμ dt,
    K(t) = ∫_ℝ w₀(r) w₀(r+t) dr.

The even weight K is supported in |t| < d₀ and is smooth up to zero from the right, since for t ≥ 0 the integral runs from r = 0 to d₀ with smooth one-sided factors. No smoothness across zero is needed. Negative t can be folded onto positive t by v ↦ −v. Changing to polar coordinates at x yields an integral operator on B with kernel in coordinates y = x+z of the form

    |z|^(1−n) a(x,z/|z|,|z|),

with smooth matrix amplitude up to radial zero and compact radial support, plus smooth terms. Indeed the directions, short transports, the exponential Jacobian after extracting the radial power, and the ratio of geodesic to coordinate radius are smooth in those polar variables.

This kernel maps H^(−1/2) to H^(1/2). To verify the order directly, split near zero into smooth annuli |z| comparable to 2^(−j). In the Fourier transform in z the bound after any x derivatives and l frequency derivatives on each piece is

    C_N 2^(−j(1+l)) (1+2^(−j)|ξ|)^(−N).

Rescale the annulus and integrate by parts to obtain the bound. Summation with N > 1+l gives the symbol bounds of order −1. The ordinary Sobolev mapping rule and duality give (20) with B = ∇f. In particular (20) uses only short g-segments, without any estimates for long-time parallel transport as a function of the initial data.

Finally, |√(1+u) − 1 − u/2| ≤ C |f|². Apply (19), divide by ℓ, and pass to the sequence in (3). All observables in (19) are continuous on SM. The left side of the resulting upper bound for the average of u converges to m, and (20) gives

    m ≤ 2 liminf_j (L_k(c_j)/L_g(c_j) − 1) + C X².

This proves (8). Combining its two inequalities and taking H small absorbs C H X². This proves Theorem 1.

## 7. Passing to an intrinsic class of competitors

This section proves Theorem 2. The compactness and distance arguments adapt [PC, §§4–5]. The two directions of marked equality will give both volume bounds directly from the single integral (5).

**Compactness and the marking.** For any sequence h_j satisfying the hypotheses including marked equality, the systole equals that of g. Every nonidentity deck displacement is at least its translation length, so Cartan–Hadamard gives inj(h_j) ≥ sys(g)/2. A volume upper bound implies a diameter upper bound by packing disjoint balls of fixed radius below the injectivity radius along a minimizing segment. Such balls have at least their Euclidean volume by nonpositive curvature. A diameter bound also holds when the unmarked Gromov–Hausdorff distance tends to zero.

Under this diameter bound we may pass to a subsequence and pull back by smooth diffeomorphisms to get C^(1,β) convergence for some 3/4 < β < 1 by [And, Theorem 2.2]. Suppose first the limiting distance space is isometric to (M,g). The limit isometry is C^(2,β) by [MT, Theorem A]. Composing the pullbacks with this isometry yields convergence to g, and we can take smooth diffeomorphisms P_j with

    k_j = P_j∗ h_j → g in C^(1,3/4).

Indeed approximate the isometry by smooth diffeomorphisms in C^(2,β′) for 3/4 < β′ < β by smoothing in charts. Uniform C^(1,β) bounds on the metrics give convergence of first derivatives of the pullbacks in sup norm and uniform Hölder bounds with exponent β′, hence the claimed convergence by interpolation.

We also have ‖Ric(k_j) − Ric(g)‖_log → 0. In smooth coordinate patches the intrinsic modulus yields an equicontinuity bound C ω₁(C d) + C d for Ric(k_j) at small g-distance d, where ω₁ is the nondecreasing envelope of ω. This envelope still has ω₁(t) log(e r₀/t) → 0, by bounding ω(s) for s ≤ t. Indeed minimizing k_j segments have length ≤ C d and transport changes coordinate components by O(d) by the uniform connection bounds. Ricci is uniformly bounded by (1). The tensors converge distributionally to Ric(g) by the coordinate expression for Ricci as derivatives of Christoffel symbols plus products. Equicontinuity thus gives uniform convergence. For the seminorm split distances at a fixed small radius. The modulus controls the smaller ones after multiplication by the logarithm, and uniform convergence controls the rest.

One cannot simply discard the action of P_j on loop classes. For n ≥ 3 the outer automorphism group here is finite as used in [GL, proof of Theorem 4, p. 340]. Passing to a further subsequence gives a single permutation τ of the conjugacy classes induced by all P_j on that subsequence. For every c,

    L_g(τ c) = L_{h_j}(τ c) = L_{k_j}(c) → L_g(c).

The convergence follows by uniform metric comparison. Thus τ preserves the reference lengths exactly, and L_{k_j}(c) = L_g(c) on that subsequence for every c. Theorem 1 now gives isometry for all sufficiently large indices. A sequence of failures with unmarked Gromov–Hausdorff distance tending to zero would contradict this, proving the first alternative.

**Distortion and volume.** Suppose next that the integrals in (5) tend to zero for maps F_j and metrics h_j. In the following computation suppress indices. Set

    r = J_F^(1/n),   q = r/σ_min ≥ 1,   v = Vol_h(M)/Vol_g(M) = ∫ r^n dν.

The largest singular value σ_max is at most r q^(n−1), by bounding the other n−1 singular values from below. Since F is homotopic to the identity, the stretch |dF v₀|_h of a unit vector v₀ has average at least one on every closed g-geodesic. Therefore its Liouville average is ≥ 1 by periodic approximation. The same reasoning on h applies to the inverse. Taking operator norms, changing variables in the inverse integral and applying Hölder give

    1 ≤ ∫ σ_max dν ≤ ∫ r q^(n−1) dν ≤ v^(1/n) (∫ q^n dν)^((n−1)/n),
    v ≤ ∫ J_F / σ_min dν = ∫ r^(n−1) q dν ≤ v^((n−1)/n) (∫ q^n dν)^(1/n).

Thus (∫ q^n dν)^(1−n) ≤ v ≤ ∫ q^n dν, so v → 1. Also q → 1 in L^n since (q−1)^n ≤ q^n−1. Hölder now gives ∫ r dν → 1 by the first line and the convergence of q^(n−1) to one in L^(n/(n−1)). Hence r → 1 in L^n. For example, t^n − 1 − n(t−1) ≥ c_n |t−1|^n for t ≥ 0, by strict convexity and the limits at one and infinity. In particular J_F → 1 in L¹ and

    ∫ (σ_max−1)_+ dν → 0,     ∫ (1/σ_min − 1)_+ J_F dν → 0.          (21)

The first follows from r q^(n−1) → 1 in L¹. The second follows from r^(n−1) q → 1 and J_F → 1 in L¹.

**Distances.** Use the compactness above, now available by v → 1. Write k_j = Ψ_j∗ h_j → k and G_j = Ψ_j inverse composed with F_j. Denote normalized k_j-volume by ν_j. Take a weak limit γ of the probabilities γ_j = (id,G_j)∗ν on M × M. Its marginals are ν and normalized k-volume. In fact the pushforward of J_{F_j} ν/v_j under G_j is ν_j, so the target marginals differ from ν_j by a quantity tending to zero in total variation.

For a smooth map G from a source metric p to a target metric q, the positive distance excess between two endpoints is bounded by the integral of e = (‖dG‖−1)_+ on a minimizing p-segment. Its average for independent normalized p-volume endpoints is at most C ∫ e dν_p, uniformly for sources g and k_j. To see this, integrate in polar coordinates to the cut time at each initial point, ignoring the null cut locus. The polar density has a uniform upper bound up to the common diameter bound by the sectional curvature bound and Jacobi comparison. The normalizing volumes are bounded below. Extend the two radial integrations to the diameter bound and use invariance of Liouville probability to integrate e along the flow. This proves the estimate.

Apply the estimate to G_j and its inverse using (21). The two estimates use normalized source volumes on their respective domains. The inverse estimate can use the target marginals of γ_j instead of ν_j, by the total variation observation and bounded diameters. Consequently the mean absolute difference of the two distances for independent pairs under γ_j tends to zero. The distances of k_j converge uniformly, so

    d_g(x,x′) = d_k(y,y′)   for every (x,y),(x′,y′) in supp γ.

Indeed the limiting nonnegative continuous error integrates to zero against γ ⊗ γ. Both marginals have full support, so this compact support is the graph of a surjective distance isometry. The compactness and marking argument at the start of this section now applies. A sequence of nonisometric failures with integrals tending to zero is impossible. This proves Theorem 2.

## 8. Separating the local hypotheses

Here is a test of neighborhood size independent of changes of coordinates. On any such g take a coordinate ball and a cutoff χ supported there and equal to one on a smaller ball. Let B be a smooth symmetric tensor supported in a second disjoint ball, with a nonzero trace-free part. For integers j ≥ 3 put

    u_j = j^(−2) (log j)^(−2) χ sin(j x¹),    h_j = exp(2u_j) g + j^(−2) B.

They are negatively curved for j large by C² convergence. The Ricci differences have sup norm O((log j)^(−2)) and C¹ norm O(j (log j)^(−2)). Splitting (2) at distance 1/j gives logarithmic norm O(1/log j). Thus H tends to zero.

On the inner ball the scalar curvature of h_j is

    exp(−2u_j) [Scal_g − 2(n−1) div_g grad_g u_j − (n−1)(n−2)|du_j|²].

At successive opposite extrema of the sine in the inner ball a coordinate distance π/j apart, its values differ in absolute value by at least c (log j)^(−2) for large j. The leading coefficient is 2(n−1)g^{11}, bounded below, and background variation is O(1/j). The intrinsic scalar C^α seminorm thus diverges for every fixed 0 < α < 1. No pullbacks can stay in a uniformly elliptic bounded C^(2,α) set about g, since that would bound this intrinsic seminorm. In particular the local criterion reaches beyond fixed positive Hölder exponents on second derivatives. These pairs test the hypotheses only. They are not alleged to have identical spectra.

The proof of Theorem 1 would lose its absorption step if (14) provided only a uniform bound C H with no inverse logarithm. Theorem 2 also needs a uniform modulus in its limiting argument. The general case with no proximity or distortion assumption remains open here.
