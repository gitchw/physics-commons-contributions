# Identification of the two infrared constructions at the free-fermion point

## 1. Statement and scope

Use the heat convention of Bauerschmidt and Webb [BW, (1.1)–(1.3)]. The references and versions are in [README.md](README.md). Write b > 0 for the frequency (β in PC-10089), so BW's parameter called β is b². Put d = b²/(4π). For the disk Λ_L of radius L define

    C_{ε,m} = ∫_{ε²}^∞ exp[s(Δ − m²)] ds,
    V(X) = λ ε^(−d) ∫_{Λ_L} cos(b X(x)) dx,
    P_{ε,m,L}(dX) = exp(V(X)) G_{ε,m}(dX) / Z_{ε,m,L}.

Here G is centered Gaussian with covariance C and λ = 2z > 0 unless otherwise stated. The bare power fixes the finite normalization of the Wick vertex. Any scalar vacuum term cancels. In particular one cannot keep a mass-dependent Wick amplitude in place of this power while holding the same numerical coupling fixed throughout the argument.

Write χ_P(f) = E_P exp(i X(f)), using real tests. Let P_{m,L} denote the UV limit. For b² = 4π define

    A₀(f) = lim_{L→∞} lim_{m↓0} χ_{P_{m,L}}(f)       (∫f = 0),
    A      = the vanishing-spatial-average lift of A₀,
    P_m    = lim_{L→∞} P_{m,L},
    B      = lim_{m↓0} P_m.

BW Theorems 1.3, 1.6, 1.7, 3.2 and Corollary 1.8 give these objects. The question immediately after BW (1.46) is whether B = A. In the definition of A the mean-zero restriction precedes the lift in BW (3.48)–(3.51). The space of tests with integral zero is denoted by S₀. Its dual identifies fields differing by arbitrary real constants. The joint gradient law determines exactly this quotient, since every compact smooth mean-zero test is a divergence of a compact smooth vector field, as detailed below.

**Theorem.** At b² = 4π and every λ > 0, B = A as probability laws on the full space of tempered distributions on the plane. After UV removal the characteristic functionals on S₀ converge to A₀ along every joint path m ↓ 0, L → ∞. All joint moments of these neutral tests converge. In the order UV, volume, mass, joint moments converge also for arbitrary real Schwartz tests. For joint infrared paths after UV removal, the full laws are tight if and only if liminf mL > 0. They converge to A if and only if mL → ∞, with all joint moments in this case. Section 6 specifies the correlation functions and translated vacuum convention for λ < 0. Section 8 proves the joint-path criteria.

**Separate obstruction.** For the heat regularization with centered Gaussian, either sign of the interaction and any 0 < b² < 8π, every fixed bounded interval receives vanishing probability for any compact smooth smear of nonzero integral when ε ↓ 0 and mL → 0, provided L ≥ 1 and the smear is supported in Λ_L. This holds also with the UV limit taken first. Section 7 gives a bound uniform in the placement of the interval. Thus a raw finite-volume mass-first limit cannot serve as the second full law.

The new step for the identification is to recover the reverse of the known one-sided comparison on S₀. We compare a product of many positive probes at two masses, then use the free Dirac cycles to bound its growth in A. Neither a choice of representative of the quotient nor two-point bounds alone would imply the comparison.

## 2. Finite-cutoff facts and probes

We use the volume and mass monotonicity of χ for positive activity [BW (3.24)–(3.27)]. Tests for characteristic functionals are real. Complex gradient tests later enter by linearity. For a jointly centered Gaussian vector, a nonnegative weight W with a finite nonnegative Fourier measure satisfies

    E[exp(uY) W] / E W ≤ exp(u² Var_G(Y)/2)                         (1)

for every real linear coordinate Y and real u, when E W > 0. Indeed each Fourier term exp(iH) contributes the free exponential moment times exp(−Var_G(H)/2) times a phase of modulus one. This proof applies to integrals of point cosines by expanding the exponential in its absolutely convergent series at fixed cutoffs. It includes independent Gaussian components used to make X and additional factors 1 + s cos(H) with 0 < s < 1. For the even weights below, the second moment is bounded by the Gaussian variance. In particular, neutral terminal smears have a uniform sub-Gaussian bound with variance proxy

    D(f) = ∫ |f̂(p)|² |p|^(−2) dp/(2π)²,     f̂(p) = ∫ exp(−ip·x) f(x) dx.

This is continuous on S₀ by first-order vanishing at zero. Positive Fourier expansion also shows that adding independent Gaussian noise can only decrease the **unnormalized** expectation of such a weight.

Under the tilt exp(V), cos(H) and cos(K) have nonnegative covariance for arbitrary linear tests H,K. For clarity, take independent Gaussian copies X,X′ and write U = (X+X′)/2, W′ = (X−X′)/2. They are iid. In the duplicate formula for the covariance each cosine difference is −2 sin(H(U)) sin(H(W′)), or the analogous expression for K. Expand the duplicate weight

    exp[2λ ε^(−d) ∫_{Λ_L} cos(b U(x)) cos(b W′(x)) dx].

The integrals are nonnegative multiples of squares. This gives the assertion and applies also when H is a signed sum. Products of cosines are nonnegative linear combinations of cosines of signed sums. It follows by induction for

    F(X) = ∏_{j=1}^N [1 + s cos(r X(f_j))],       0 < s < 1,        (2)

that

    E_P F ≥ ∏_j [1 + s χ_P(r f_j)].                                 (3)

Indeed the covariance of the last factor with the product of its predecessors is nonnegative. Fix s, for example 1/2. The f_j will be translates of a fixed real smooth compactly supported neutral f with their supports inside Λ_L. The real scalar r will be small but fixed. Expanding (2) gives a nonnegative linear combination of neutral characters. Hence its normalized expectation at fixed smaller mass after UV removal and then mass removal is at most E_A F by volume monotonicity. For singles, mass and volume monotonicity give

    χ_B(r f) ≥ χ_A(r f).                                               (4)

## 3. Comparing many probes without a UV loss

We prove a bound with constants independent of N, L, ε and both masses. Throughout this section b² = 4π. For 0 < a < m sufficiently small and ε² < t, with t sufficiently small depending on λ, it reads

    log E_{P_{ε,m,L}} F ≤ log E_{P_{ε,a,L}} F
              + 2 c_f N √t + C_t (L² + N) m^(1/4)
              + C (1 + L² m) + C + C |log m|.                        (5)

Here c_f = s |r| ‖f‖₂/(1−s), and constants may depend on the fixed tests, s, r and coupling. We always use the same V at both masses. In particular no derivative of a divergent partition function is needed.

### 3.1. The finite-scale potential

Realize the field at mass m as Y + ξ with independent covariances from heat times [t,∞) and [ε²,t] respectively. Put

    exp(−v(y)) = E_ξ exp V(y + ξ).

For a smooth real shift h, the following deterministic estimate holds uniformly in the real background y, with ρ = |x−x′|,

    |v(y+h) − v(y)| ≤ C_t ∫_{Λ_L} |h(x)| dx
          + C_t ∫_{Λ_L²} k_t(ρ) |h(x) − h(x′)| dx dx′,              (6)
    k_t(ρ) = ρ^(−2) 1_{0<ρ≤1} + exp(−ρ²/(8t)) 1_{ρ>1}.

The diagonal can be ignored. To verify (6), use BW (4.1)–(4.6), Proposition 4.1 and Corollary 4.3 with ζ(x,±) = −λ 1_{Λ_L}(x)/2. Choose t < 1 so that e C_{4π} (λ/2) √t < 1/2 in their (4.14), and take m < 1. For n ≠ 2 the expansion has coefficient 1/n! and anchored absolute kernel norm, including sums over the remaining signs, bounded by

    n^(n−2) t^(−1) (C_{4π} √t)^n.

The phase change is bounded by b times the sum of |h| at its n arguments. Symmetry of the kernels (also immediate from the recursion) allows each argument to be the anchor. The series with extra factor 2bn(λ/2)^n/n! converges by n! ≥ (n/e)^n. This gives the first term of (6).

For n = 2, BW (4.60) gives, up to a prefactor bounded by C_t, the kernel

    1 − exp(−b² σσ′ J(ρ)),
    J(ρ) = ∫_{ε²}^t exp(−m²u − ρ²/(4u)) du/(4πu).

The prefactor is exp[−b²(J(0) + log(ε²)/(4π))], bounded since 1−exp(−m²u) ≤ m²u. For equal signs use 1−exp(−b²J) ≤ b²J, whose plane integral is at most b²t. For opposite signs the phase change costs b |h(x)−h(x′)|. Here 4πJ(ρ) ≤ 2 log(1/ρ) + C_t for 0 < ρ ≤ 1 by splitting at ρ². For ρ > 1, substitution w = ρ²/(4u) gives J(ρ) ≤ C_t exp(−ρ²/(8t)). Consequently exp(4πJ)−1 ≤ C_t k_t. This proves (6), including the marginal opposite-pair singularity. The bound uses the shift difference before taking absolute integrals.

### 3.2. Moving the probes off the fine field

Let η be an independent Gaussian of covariance C_{ε,a} − C_{ε,m}. For mass a use the decomposition Y + ξ + η. For m simply omit η. In the numerator E[exp(V(X)) F(X)] replace F(X) by F(X−ξ), leaving V unchanged. The absolute error in the **logarithm** is at most c_f N √t at each mass. Indeed log(1+s cos u) has derivative bounded by s/(1−s). Use Jensen in both directions, once in the law tilted with the original product and once with the replacement. In both laws (1) applied in the enlarged Gaussian space gives

    E |ξ(f_j)| ≤ [Var_G ξ(f_j)]^(1/2) ≤ √t ‖f‖₂.

The last bound is heat-semigroup contraction. This argument avoids estimating an absolute error on an exponentially large product. The two modified numerators are

    M_m = E_Y exp(−v(Y)) F(Y),
    M_a = E_{Y,η} exp(−v(Y+η)) F(Y+η).

The potential here is the very same v computed at m in both expressions.

### 3.3. A common angle and a sparse grid

Put P = 2π/b. Average the integrand defining M_a over one extra independent uniform constant on a period. This can only reduce M_a. Indeed expand the original exp(V) and the modified probe factors in positive Fourier coefficients before integrating the Gaussian fields. The f_j are neutral, so the period average keeps only terms of total vertex charge zero, and every Gaussian-averaged term is nonnegative. By periodicity the new shift can be written

    h(x) = η(x) − η(0) + U,            U uniform on [−P/2,P/2],

with U independent of η. This averaging is only a lower bound on a numerator.

The increment variance satisfies, for every 0 < α < 1,

    E |η(x) − η(y)|² ≤ C_α (m |x−y|)^(2α).                           (7)

Indeed the spectral density of the covariance difference is bounded by the integral of the positive heat difference starting at zero, hence by

    1/|p|² − 1/(|p|² + m²) = m² / [|p|² (|p|² + m²)].

Use |exp(ip·x)−exp(ip·y)| ≤ C_α |p|^α |x−y|^α and scale p by m. The remaining radial integral is proportional to ∫₀^∞ u^(2α−1)/(1+u²) du. Take α = 1/2 from now on.

Use a square grid of spacing R = m^(−1/2), including the origin, extending to indices of absolute value at most ceil(L/R) in each coordinate. Every point of the disk is within 2R of a grid point. There are K ≤ C(1+L²m) points other than zero. Let D_i = η(x_i)−η(0) for these points and let Σ be their covariance. Set δ = m^(1/4) < P/2. Multiply the angle-averaged integrand by

    1_{|U|≤δ} exp(−∑_i D_i²/(2δ²)) ≤ 1.

The normalizing factor is (2δ/P) det(I + δ^(−2) Σ)^(−1/2). We claim

    log det(I + δ^(−2) Σ) ≤ C K.                                      (8)

In fact this matrix is the covariance of δ^(−1)D_i + Z_i with independent standard Gaussian noises also independent of η. Order vertices on a nearest-neighbor spanning tree rooted at the origin, parents first. Subtract each original parent coordinate from its child, using zero for the root. The transformation has determinant one. Each new variance is at most 2 + C mR/δ² by (7), bounded uniformly. Hadamard's inequality proves (8). Using the variance relative to the origin separately at every point would lose uniformity in L.

Under the resulting normalized tilt, η is centered Gaussian with covariance decreased in positive semidefinite order, and Var(D_i) ≤ δ². This follows by Gaussian regression on the noisy observations D_i + δ Z_i = 0, or by diagonalizing Σ, whose tilted eigenvalues are uδ²/(u+δ²). Regression applies to each finite collection of additional coordinates. Thus, using a nearest grid point and (7),

    sup_{x in Λ_L} E_tilt |h(x)| ≤ 2δ + C √(mR) ≤ C δ,
    E_tilt |h(x) − h(y)| ≤ C √(m |x−y|).

The change in v is bounded in tilted mean by C_t L² δ from (6), since the integral of k_t(|x|) |x|^(1/2) over the plane is finite and √m ≤ δ. The change in log F is bounded in tilted mean by C N δ by the log derivative bound and ‖f‖₁. Both estimates are uniform in Y. Applying Jensen under this tilt for each Y gives

    M_a ≥ (2δ/P) exp[−C K − C_t (L² + N) δ] M_m.

For the original denominators Z_a ≤ Z_m by positive Fourier expansion and the added Gaussian η. Combining the last two comparisons and §3.2 proves (5). Each estimate was obtained at finite cutoffs. In particular none assumes that the field with a removed mass exists on nonneutral tests at fixed L.

## 4. An extensive bound for separated probes in A

Choose a compactly supported smooth real vector function g with div g = f. For example put h₂(y) = ∫ f(x,y) dx, choose a compact smooth density ρ₁ on the line, and take

    g₁(x,y) = ∫_{−∞}^x [ f(u,y) − ρ₁(u) h₂(y) ] du,
    g₂(x,y) = ρ₁(x) ∫_{−∞}^y h₂(v) dv.

Neutrality gives compact support. Thus X(f) is a sum of two smeared gradient components with fixed complex coefficients in the ∂, ∂̄ basis used in BW. Enclose the supports of f and g in a disk H. Arrange the translates H_j with pairwise set distance at least D ≥ 1. In §§4–5 the scalar D denotes separation, while D(f) still denotes the quadratic form. For a nonempty subset J of indices and any signs σ_j let f_sum = Σ_{j in J} σ_j f_j. We claim that some r₀ > 0, c > 0 and C, independent of the configuration, J and its signs, satisfy

    χ_A(r f_sum) ≤ χ_A(r f)^{|J|} exp(C |J| exp(−cD)),    |r| ≤ r₀.       (9)

Only ordinary two-point clustering would be insufficient here. The number of probes will grow with area.

For each order n ≥ 3, BW Theorem 1.1 (including its overlapping-support clause) and (1.8), (1.10), (1.11) give the cumulant of X(f_sum) as a sum of integrated Dirac cycles. These are cumulants in A since (1) gives convergence of all neutral moments in its construction. For the fixed fermion mass μ = 4π exp(−γ/2) z > 0, each kernel entry is bounded in modulus by

    k(x) = C exp(−2c |x|)/|x|.

This follows directly from the modified Bessel kernels in (1.8). For instance the integral representations of K₀ and K₁ have integrands exp(−u cosh v) times 1 or cosh v on v ≥ 0. With w = sinh v the latter integral is bounded by √2 exp(−u/√2)/u since √(1+w²) ≥ (1+w)/√2. The former is smaller and K₀′ = −K₁.

The translated gradient coefficients have a uniform supremum bound because the disks are disjoint. Absorb the two component choices and all fixed coefficients in C^n. Subtract from the cumulant all single-disk contributions, i.e. the cumulants of the individual σ_j X(f_j). The remaining integration tuples visit more than one disk. Every cycle on them has a crossing edge of length ≥ D. Extract exp(−cD) from the **product** and use

    k₁(x) = C exp(−c |x|)/|x|

on all edges. Integrate the first point over the union of disks, and enlarge the other integrations to the entire plane. The bound per cycle, apart from the fixed coefficients, is

    |J| |H| exp(−cD) (k₁^{*n})(0)
       ≤ |J| |H| exp(−cD) ‖k₁‖_{3/2}³ ‖k₁‖₁^{n−3}.

This is Young's convolution inequality applied first to three factors. Both norms are finite in two dimensions. There are at most n! cycles, so the mixed cumulant in absolute value is bounded by

    |J| exp(−cD) n! C₁^n.                                             (10)

For n = 2 the subtracted terms include the complete same-disk covariance. On the remaining pairs BW Theorem 1.1 applies with disjoint supports. The integral per anchored point is controlled by ∫_{|x|≥D} k(x)² dx ≤ C exp(−cD), proving (10) there as well. No absolute integration through the two-point contact singularity is used. The first cumulant is zero.

For each finite configuration (1) makes the characteristic functions entire in r. Near zero their logarithms have the cumulant Taylor series. By (10) the *difference* of these logarithms has a series converging in a disk of fixed radius. Exponentiate this difference series and multiply by the individual characteristic functions. The identity theorem extends the equality with χ_A(r f_sum) to that disk, irrespective of any zeros of the individual functions. Symmetry removes the signs in individual factors. For real r in a smaller fixed interval the series is bounded in modulus by C |J| exp(−cD), proving (9). In particular, expanding (2) into subsets and signs gives

    E_A F ≤ [1 + s χ_A(r f) exp(C exp(−cD))]^N.                        (11)

## 5. Removing the infrared cutoffs

Fix D and the lattice spacing S > D + diam(H). Choose the centers in S times the integer lattice within Λ_{L/2}, for L large enough that each H_j lies in Λ_L. Then N grows at least as c_D L². At fixed L take ε ↓ 0 in (5), then a ↓ 0. Only terminal expectations remain, so BW Theorem 3.2 suffices for both limits. By the expansion into neutral tests and volume order, the right-hand expectation is bounded above by (11). On the left use (3). For every site the translated disk contains the centered disk of radius L/2, so its individual characteristic function is at least χ_{P_{m,L/2}}(r f) by translation and volume order. Divide by N and send L → ∞ at fixed m. This gives

    log[1 + s χ_{P_m}(r f)]
       ≤ log[1 + s χ_A(r f) exp(C exp(−cD))]
         + 2 c_f √t + C_{t,D} m^(1/4) + C_D m.

Take m ↓ 0, then t ↓ 0, then D → ∞. No uniformity of C_{t,D} in the last two limits is required. This proves the reverse of (4) for |r| ≤ r₀. For each neutral f, (1) holds for A and B with the common proxy D(f), so equality extends to all r by analyticity. Density in S₀ (restore zero integral with a fixed smooth bump after truncation) extends equality to all neutral Schwartz tests.

In fact for compact neutral f the two comparisons

    lim_{a↓0} χ_{P_{a,L}}(f) ≤ χ_{P_{m,L}}(f) ≤ χ_{P_m}(f)

now squeeze any joint path after UV removal. The same density and Gaussian estimates give the Schwartz version and convergence of every joint moment by uniform integrability and polarization. The estimate for replacing one test by another here is the square root of the second moment of the difference, by |exp(iu)−exp(iv)| ≤ |u−v|.

## 6. Recovery of the field and its correlation functions

Both A and B have the bound

    E X(g)² ≤ M ‖g‖₂²,                                                (12)

by BW (1.28), (1.29), (1.46) and boundedness of the covariance multiplier at μ ≠ 0. The same bound holds for every P_m by monotonicity of its second moment as m decreases and (1.46). For B one can also pass by lower semicontinuity. Extension of bounds from compact to Schwartz tests follows by smooth truncation and Fatou's lemma.

Take a compact smooth density ψ of integral one, ψ_R(x) = R^(−2) ψ(x/R), and g_R = g − (∫g) ψ_R. In each of these laws

    ‖X(g) − X(g_R)‖_{L²(probability)} ≤ √M |∫g| ‖ψ‖₂ / R.

Consequently the equality on S₀ implies equality on the full Schwartz space and hence B = A. This last step uses (12) for both laws. An arbitrary random additive constant leaves all gradient tests unchanged and need not satisfy (12). The UV and volume limits at fixed positive mass and the last mass limit give weak convergence of the field laws on tempered distributions by the characteristic-functional continuity theorem on nuclear spaces, using (1) at fixed mass and (12) at the last step. Equivalently, these bounds imply tightness directly. In a Hermite basis the expected squared coefficients are bounded by a common constant at each step. The sum of squared coefficients weighted by (1+|k|)^(−4), k in the two-dimensional nonnegative integer lattice, is then bounded in expectation. Balls in this norm are compact in the weaker norm with power −5, by the uniform tail bound and finite-dimensional compactness. Both spaces embed continuously into tempered distributions by rapid decay of Schwartz coefficients. Finite-dimensional distributions determine the unique limit.

Here is a moment version useful for correlations. The differences X(ψ_{2R}−ψ_R) have bounded moments of every fixed order uniformly in R ≥ 1 and m in P_m and in A. Indeed their Gaussian proxy D is scale invariant in dimension two. Their second norms are O(1/R) by (12). Interpolating between second and 2p-th norms for p > 2 gives p-th norms O_p(R^(−1/(p−1))). The dyadic series converges, and its limit for the averages is zero by (12). Thus X(g_R) tends to X(g) in every finite probability norm along R = 2^k, uniformly for these laws. At fixed mass (1) already ensures moment convergence through the UV and volume limits. Approximation by g_R, Hölder's inequality and §5 now give all joint moments in the last mass limit as well.

Explicitly, one may compute the smeared Schwinger functions as follows.

- The mean is zero. For the covariance use BW (1.28)–(1.29), with μ = 4π exp(−γ/2) z, γ Euler's constant. Its Fourier multiplier is μ^(−2) times
  `1/x² − 4 arsinh(x/2)/(x³ sqrt(4+x²))` at x = |p|/μ, with continuous value 1/6 at zero for the bracketed function.
- For compact tests replace each by g_R. Write each as a divergence as in §4 and integrate by parts. In BW's coordinates ∂ = (−i∂₀ + ∂₁)/2 and ∂̄ = (i∂₀ + ∂₁)/2. Thus for g_R = ∂₀u + ∂₁v the smeared field is the sum of (−i∂X)(u−iv) and (i∂̄X)(u+iv). For order n ≥ 3 use BW (1.12) on these entries. Replace each by √π times the fermion bilinear with index pair (2,1) and (1,2), respectively. Integrate the resulting test product against the signed cycle sum (−1)^(n+1) times the sum of products of S_{α_i,β_j}(x_i,x_j) along each directed n-cycle i → j, with the kernel of BW (1.8) at μ. Send R through dyadic scales to infinity. These limits give the cumulants, by the moment convergence just proved.
- Sum products of cumulants over set partitions for the ordinary moments. Schwartz tests follow by compact approximation with the integral restored. Indeed the approximation error is then neutral and tends to zero in the proxy D. These formulas specify real-field correlations. We make no assertion on extra coincident-point vertex prescriptions.

For λ < 0 select the vacuum by taking the reference Gaussian centered at π/b plus an integer multiple of P, and use the same covariance and the negative interaction. Translation of the positive law gives precisely this regularization since the cosine changes sign. For positive λ the analogous centers are integer multiples of P. Translation changes just the first cumulant. This does not identify a centered negative-activity massive path with a chosen translated vacuum.

## 7. Why mass removal in a fixed vessel fails for the raw field

Here allow any 0 < d < 2. We use a period version of the capacity shift underlying Qian [Q, Theorem 3]. We detail the uniformity as L grows and the resulting interval estimate. Constants may depend on b, |λ| and the fixed test. Suppose L ≥ 1, ε ≤ 1 and u = mL is sufficiently small. For a fixed compact real f supported in Λ_L with ∫f ≠ 0, and any bounded interval I, we obtain

    P_{ε,m,L}( X(f) in I ) ≤ C_f (1 + length(I)) [
        (log(1/u))^(−1/2) + ε^(2−d) u²
        + L² ε^(−d) exp(−L²/(4ε²)) ].                                (13)

For the proof let q be either P or P/2. Choose a smooth radial h equal to q up to radius 2L and zero beyond 2L u^(−1/2), by applying a fixed smooth cutoff (one on the negative half-line and zero past one, valued in [0,1]) to log(|x|/(2L)) divided by log(u^(−1/2)), then multiplying by q. Radial integration gives

    ∫ (|∇h|² + m² h²) ≤ C_q [1/log(1/u) + u].

Put ℓ = (−Δ+m²)h and h_ε = C_{ε,m} ℓ = exp[ε²(Δ−m²)] h. Then Var_G X(ℓ) ≤ the displayed energy. Heat convolution on Λ_L differs from q by at most

    |q| [m² ε² + exp(−L²/(4ε²))],

using the two-dimensional Gaussian radial tail and the distance to the edge of the plateau. Let τ_h denote translation by h_ε on field laws. Denote the laws with the two signs by P₊ and P₋. Set σ = + for q = P and σ = − for q = P/2. The total variation distance satisfies

    dist_TV(τ_h P₊, P_σ) ≤ C [
       (log(1/u))^(−1/2) + ε^(2−d)u² + L² ε^(−d) exp(−L²/(4ε²)) ].     (14)

Indeed first translate the Gaussian reference to mean h_ε while keeping the target interaction of sign σ. The resulting law differs from τ_h P₊ only through an interaction exponent error bounded pointwise by C times the last two terms, by the heat estimate. For bounded exponent error e the total variation distance is ≤ min(1,exp(2e)−1) ≤ C e. Returning the Gaussian mean to zero is an exponential linear reweighting by exp(−X(ℓ)) up to normalization. Pulling this reweighting back by the translation cancels a scalar and leaves a law whose exponent differs by at most e from that of P₊. Apply the same error estimate before and after the linear tilt. For P₊ itself, symmetry gives E exp(−X(ℓ)) ≥ 1 and (1) bounds the second exponential moment by exp(2 Var_G X(ℓ)). Cauchy–Schwarz bounds the total variation cost by a constant times the square root of exp(2 Var_G X(ℓ))−1. This proves (14) and requires no Gaussian domination for the negative activity law.

For q = P set a_f = |∫ f h_ε|. If a_f < P |∫f|/2, the reverse triangle inequality and the heat estimate give

    m² ε² + exp(−L²/(4ε²)) ≥ |∫f| / (2 ‖f‖₁).

Multiplying by L² ε^(−d) ≥ 1 shows that the last two error terms in (13) already sum to at least this positive test-dependent constant. Increase C_f and use the trivial probability bound 1. This covers both signs even for ε close to 1.

Otherwise a_f ≥ P |∫f|/2. Comparing half-line probabilities under a translation bounds the mass of every half-open interval of length a_f by the right side of (14). Cover I by at most 2 + 2 length(I)/(P |∫f|) such intervals. For the negative sign use the half-period comparison to a translate of P₊ and the uniformity in interval location. This proves (13). If taking the UV limit first, enlarge I slightly to an open interval and use the open-set inequality for weak limits. The last term vanishes uniformly for L ≥ 1 as ε ↓ 0.

In particular at b² = 6π (d = 3/2), (13) still holds, with ε^(1/2) in its second term. Qian's accepted construction [Q, Theorem 6] includes this endpoint for the quotient. The effective-potential estimate from BW used in §3 requires b² < 6π. Even just replacing the opposite-pair kernel in (6) by ρ^(−3) would require an increment exponent strictly greater than one in that absolute integral. The fermionic input of §4 is specific to 4π. We infer neither identification at 6π nor failure of a volume-first selected vacuum there. The obstruction concerns only the indicated routes with mL tending to zero.

## 8. A sharp criterion for joint infrared paths at b² = 4π

The preceding results give a stronger statement in the disk geometry. For every sequence m ↓ 0, L → ∞ **after UV removal**, at λ > 0,

1. The full laws P_{m,L} are tight exactly when liminf mL > 0.
2. They converge to A exactly when mL → ∞. In this case all smeared joint moments converge as well.

The same assertions hold after the deterministic vacuum translations of §6 with the corresponding translated target. We do not specify the distribution of the residual constant when mL approaches a finite strictly positive value.

### 8.1. A variance bound for dilates inside the disk

Use a radial smooth probability density ψ supported in the disk of radius 1/8, and set h_R = ψ_R − ψ_{2R} for R ≥ 1. We claim

    E_{P_{m,L}} X(h_R)² ≤ C/R²,              2R ≤ L.                 (15)

By BW (3.24), it suffices to prove this for the mass-first finite-disk neutral law Q_L obtained after UV removal by sending the mass to zero. The second moments converge there by (1). The additional input needed here is the interior estimate implicit in BW (6.89), (6.114) and (6.119). We spell out both the use of a growing support and the contact term.

Write S_L for the Dirac kernel with mass μ on Λ_L and zero outside and S for the constant-mass kernel, μ = 4π exp(−γ/2) z > 0. For x ≠ y with |x|, |y| ≤ L/2, BW Lemma 6.18 gives

    S_L(x,y) − S(x,y) = μ ∫_{|w|>L} S(x,w) S_L(w,y) dw.

The exterior bound BW Proposition 6.14, (6.89), bounds the second factor by a polynomial in L divided by L−|y|. The first is bounded by k(x−w) from §4 and |x−w| ≥ L/2. Integration and absorption of the polynomial give

    |S_L(x,y) − S(x,y)| ≤ C exp(−cL).                                  (16)

This uses the resolvent estimate itself, since convergence just on fixed compact sets would not suffice.

For complex smooth interior tests u,v, let T_L(u,v) denote E_{Q_L} [(∂X)(u) (∂̄X)(v)], bilinearly. In the BW convention,

    T_L(u,v) = (1/4) ∫ u v
          − π ∫ u(x) v(y) S_{L;22}(x,y) S_{L;11}(y,x) dx dy.          (17)

Here is a justification of the finite-disk version, including overlapping supports. At z = 0 the first term is the free covariance by Fourier transform and the diagonal entries of S₀ vanish. Subtract that free covariance. The two sides are analytic near the real coupling axis for each fixed disk by BW Theorems 3.1(ii) and 3.3(i) with the n = 2 prescription (3.13). For each derivative of order l ≥ 1 at zero, (3.6) and (3.17) insert l integrated mass bilinears or their bosonic counterparts. Equality is BW Corollary 2.11 at total order l+2 ≥ 3, with the factor (4π exp(−γ/2))^l from μ and π from the two currents. The factors −i and +i multiply to one. This proves (17) by analytic continuation, precisely the mixed component of the argument for BW (3.22). For A use (17) with S by BW (1.21). In particular the same contact term occurs in both.

There is a smooth radial compactly supported w solving Δw = h₁, supported in the disk of radius 1/4. Its radial derivative at radius v > 0 is v^(−1) ∫₀^v t h₁(t) dt, with radial notation for h₁. This vanishes outside by neutrality, and the integration constant makes w vanish there. Smoothness at the origin follows by writing the derivative as v ∫₀¹ t h₁(tv) dt. Put w_R(x) = w(x/R), so Δw_R = h_R. Since 4∂∂̄ = Δ,

    E_{Q_L} X(h_R)² = 16 T_L(∂̄w_R, ∂w_R).

Both tests have sup norm O(1/R), first absolute integral O(R), and support in the disk of radius R/4. By (16) the difference of the two kernel products in (17) is at most C exp(−cL) [k(x−y)+1]. The singularity here is integrable. Thus the difference between the variances for Q_L and A is at most C exp(−cL) (1+R²), bounded by C/R² for 2R ≤ L. Equation (12) bounds the A variance by C/R². This proves (15).

### 8.2. Tightness and sufficiency

Take the largest dyadic T ≤ L for L ≥ 2. Gaussian domination bounds the p-th probability norm of X(ψ_T) by C_p/(mT) for p ≥ 2, using C_{0,m} ≤ m^(−2) I. The intermediate dyadic differences h_R have uniform 2p-th norms by (1) and scale invariance. Equation (15) and the interpolation in §6 give, for every dyadic 1 ≤ R ≤ T,

    ‖X(ψ_R)‖_{L^p(P_{m,L})} ≤ C_p [R^(−1/(p−1)) + 1/(mL)].           (18)

If mL → ∞, replace an arbitrary g by its neutralization g_R, use §5, then let R → ∞ through dyadic values. Equation (18) and §6 remove the approximation in all finite moments and in characteristic functionals.

If liminf mL > 0, take R = 1 in (18). The p-th norm of X(g) is then bounded by a constant times

    D(g − (∫g)ψ)^(1/2) + |∫g|.

For p = 2 this yields tightness by the Hermite argument of §6 with a larger weight exponent. In detail, estimating the Fourier transform at low frequency by the absolute first spatial moment of the neutral test, and using Plancherel at high frequency, bounds this seminorm by C ‖(1+|x|)³ g‖₂. On normalized Hermite functions of index k that norm is O((1+|k|)^(3/2)) by the raising and lowering formula for multiplication by each coordinate. Powers −7 and −8 in the squared sequence norms suffice. Thus the characteristic convergence gives full weak convergence in the first case. If liminf mL = 0, a subsequence escapes every bounded interval for a fixed smear by (13), ruling out tightness.

### 8.3. Necessity of mL → ∞ for convergence to A

Suppose a subsequence with mL ≤ H < ∞ converges to A. Choose a smooth cutoff equal to the period P on Λ_2 and zero outside Λ_3. Dilate this function by L to obtain h. The energy in §7 is bounded by C(1+H²). For each fixed m,L shift as in §7 with h_ε = C_{ε,m} ℓ. For any continuous 0 ≤ F ≤ 1 of finitely many smears supported in Λ_L we have after UV removal

    E_{P_{m,L}} F(X+P) ≤ C_H [ E_{P_{m,L}} F(X)² ]^(1/2).           (19)

Indeed the translated Gaussian has density exp[X(ℓ) − Var_G X(ℓ)/2] relative to the original. The change in cosine exponent under that translation is uniformly o(1) as ε ↓ 0 at fixed m,L by the plateau estimate of §7. Apply Cauchy–Schwarz and (1) with exponent 2 to the density under the interacting law, and pass to the UV limit. The shifted smears converge to the constant shift on their supports. The constant C_H in (19) is independent of L and the chosen smears.

Use F(X) = q(X(ψ_R)) with continuous q taking values in [0,1], q(0) = 0, q(P) = 1, for example q(v) = min(1,|v|/P). At fixed R pass along the subsequence to A in (19). Now send R to infinity. By (12) the left side tends to 1 while the right side tends to zero. This contradiction proves necessity. In particular a finite nonzero limiting mL gives tight laws but cannot give the selected A. No assertion here interchanges UV removal with the joint infrared path.
