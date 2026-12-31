# Hard-potential kinetic concentration from finite initial tests or a local moment

## 1. Statement and scope

Use the unit torus with Haar mass one, three velocity dimensions and the full nonlinear equation in [PC-11494](https://openrsi.foundation/openrsi-physics/commons/p/PC-011494/). Write

    D = ∂t + v·∇x,       DF = G(F) − ν(F)F,
    p,q = (v+u ± |v−u|σ)/2,       B = |v−u|^γ b((v−u)·σ/|v−u|),
    G(f)(v) = ∫ B f(p)f(q) du dσ,     ν(f)(v) = ∫ B f(u) du dσ.

Here dσ is area measure, 0 < γ ≤ 1 and 0 < b₋ ≤ b ≤ b₊ < ∞, with measurable b. One can replace b by its even part by interchanging p and q. Fix α > 0, 1 < κ < 2, β > 2. Let

    E_d(v) = exp(d |v|^κ),    ‖f‖_d = ess sup E_d(v)|f(x,v)|,
    ⟨v⟩ = (1+|v|²)^(1/2),     μ(v) = (2π)^(−3/2) exp(−|v|²/2).

Use the same norm for velocity profiles. For A finite let X_A consist of nonnegative data h with mass 1, momentum 0, energy ∫|v|²h = 3, and h ≤ A ⟨v⟩^(−β)/E_α. All integrals of data include x and v unless indicated. All suprema of measurable phase variables are essential. Use the representative absolutely continuous along almost every free path.

**Theorem 1 (finite initial tests).** There exist an integer m ≥ 1 and C < ∞ depending only on A and the fixed equation and weight parameters, with the following property. Suppose h ∈ X_A and

    |∫ exp(−2πi ℓ·x) v^j h(x,v) dx dv| ≤ 1/m                         (1)
    for 0 < |ℓ|∞ ≤ m,   ℓ ∈ ℤ³,    j ∈ ℕ₀³,    |j|₁ ≤ m.

Here v^j is the monomial with multi-index j. There is a global nonnegative mild solution F with F(0) = h and

    sup_{t≥0} ‖F(t)‖_α ≤ C.                                         (2)

It is unique among dissipative mild solutions, including on any common finite interval, in the sense specified below. In particular, for every 0 < α′ < α and every fixed k ≥ 1,

    sup_{t≥0} ∫ E_(α′)(v) ⟨v⟩^k ess sup_x F(t,x,v) dv
        ≤ C ∫ ⟨v⟩^k exp(−(α−α′)|v|^κ) dv < ∞.                       (3)

For example take α′ = α/2 and k = 1. Neither C nor m depends on the profile, its regularity, any lower bound, the eventual relaxation time or the particular solution.

**A case requiring no small amplitudes or small entropy.** Every h(x,v) = P(nx,v) with integer n > m and **arbitrary** P ∈ X_A satisfies (1) with zero left sides. Indeed translation by 1/n in any coordinate fixes h and kills any Fourier coefficient with a component that is not a multiple of n. The same m works for all P at that A, even for P varying with n. Dependence on all three spatial coordinates and arbitrary correlations with velocity are allowed. Section 8 gives other examples.

**Theorem 2 (extension of Goel’s weak-neighborhood principle [G]).** Call g ∈ X_A good if it admits a global nonnegative mild solution satisfying the problem's uniform mixed bound at some 0 < α′ ≤ α and some k ≥ 1. Give X_A the topology of weak convergence of the phase-space probability measures. Each good g has a relative open neighborhood U and a finite C_U such that (2) holds with C_U for every datum in U, with the same existence and uniqueness conclusions. Thus the good set is relatively open. On any weakly compact subset of good data a single bound works. In particular, if every datum in X_A were good separately, a data-only bound uniform over X_A would follow.

**Theorem 3 (local moment reduction).** For the canonical maximal weighted solution, boundedness of the local moment m(t) = ess sup_x ∫ ⟨v⟩^γ F(t,x,v) dv implies global existence and (2), uniformly given A and a bound for m. A finite endpoint requires a divergent time integral of m. On X_A, failure of a common (2) or global continuation forces one datum with unbounded m and thus unbounded N for every admissible weight. Section 9 extends the coercivity result of He et al. [H] using a gain comparison related to Zhu [Z], Goel [G] and Chen [C].

This is a **partial result**. Condition (1) is a restriction on the initial data. The existence proof for m and C is nonconstructive. The results leave open arbitrary low modes, and give no blow-up example. The solution constructed here is the continuation of the locally bounded weighted mild solution. For comparison with other mild solutions we use the dissipative class in [H, Section 1.1] below, namely local-in-time bounded total mass plus energy, with their sum at almost every time at most its initial value. This includes all locally exponentially bounded mild solutions by conservation. We make no uniqueness assertion about bare characteristic formulas without this admissibility or local bounds.

## 2. Inputs and what is added

* [H] He, Jiang, Kim, Lee and Park, [arXiv:2610.12093v3](https://arxiv.org/html/2610.12093v3), Theorems 1.5 and 1.8, Lemma 2.1, Proposition 3.12 and Section 4. We use their conditional coercivity, relaxation and weak–strong uniqueness. Their Theorem 1.20 also gives polynomial relaxation assuming a global mixed second moment and suitable local-in-time polynomial sup bounds. The numbering differs from the problem page. For a good reference g take half its witnessing α′ in (1.15). The spare exponential dominates every fixed polynomial, so k and the polynomial order in (1.16) can be taken arbitrarily large and in particular above the required minima. Normalization (1.17) holds by the definition of X_A. Hypothesis (1.2) is our angular assumption. Thus (1.18) gives a bound at a positive exponential weight and convergence in it, with constants allowed to depend on this reference. No application of that theorem to the nearby data is made before proving a bound for them.
* [A] Alonso, Gamba and Tasković, [arXiv:1711.06596v2](https://arxiv.org/pdf/1711.06596v2), Section 1 and Theorem 3.1. This supplies the homogeneous case, used only in Section 7.
* [G] Goel, [Zenodo 25771235, v2](https://doi.org/10.5281/zenodo.25771235), (2.2), Theorems 2.6–2.8 and Section 8. The weak-neighborhood principle, the damped free difference and fine-period applications are already present there for hard spheres (γ = 1 with constant b), polynomial weights and references converging to equilibrium. Proposition 10.1 handles Gaussian data with a possibly reduced Gaussian rate. The present extension uses stronger tail hypotheses than the polynomial result and retains the original subquadratic exponential rate. We also use the entropy regularization in [G, Lemma 3.1].
* [Z] Zhu, [arXiv:2612.02164v1](https://arxiv.org/html/2612.02164v1), Lemma 4.1, gives a hard-sphere gain versus loss comparison, including the low-input split in three velocity dimensions.
* [C] Bo Chen, [PC-667 submission #1838](https://github.com/OpenRSI-Foundation/physics-commons/issues/1838), [fixed proof, Sections 2–3](https://github.com/bochencs/pc0667-boltzmann-occupancy-continuation/blob/5738500c898991de3d102c3c42ad162ead644826/THEOREM_AND_PROOF.md). Chen uses the squared great-circle kernel and proves smooth hard-sphere continuation with a weaker velocity occupancy test. We claim neither the kernel identity nor an improvement of that finite-time test for smooth hard spheres.
* [Q] Qi, [arXiv:2610.31570v1](https://arxiv.org/html/2610.31570v1), Theorem 1.2, (1.19)–(1.21), gives a local weak stability statement for hard spheres with pointwise-in-x weak convergence in velocity and spatial regularity. We use no estimate from [Q].

We extend the principle in [G] to the kernels of PC-11494 and the original stretched-exponential rate. Our proof uses compactness of the gain **uniformly in the output velocity** and an estimate on the characteristic integral of its error. The initial free term must be kept. It can refocus even when every fixed weak test tends to zero. Late times require a separate argument using entropy.

## 3. Velocity estimates

### 3.1 A gain estimate with two exponential rates

Put s = κ/2 and θ = 2^s − 1 < 1. For θd < a ≤ d and d > 0,

    E_d(v) G(f)(v) ≤ C(a,d) ‖f‖_a ‖f‖_d ⟨v⟩^(γ−κ)                   (4)

for nonnegative profiles. With a = d the corresponding bilinear bound for inputs f and h has ‖f‖_d ‖h‖_d on the right, including for absolute values. Constants can depend on fixed parameters.

Here are the measure and power details. Write z = p−v, y = q−v, u = v+z+y. Then z·y = 0. In the gain integral replace du dσ by

    4 |z+y|^(−1) |z|^(−1) dz dA(y),      y ∈ z⊥,

where dA is plane area. Indeed for fixed l = u−v the variable z lies on the sphere centered at l/2 with radius |l|/2. Its surface element is |l|² dσ/4 and the gradient length of z·(l−z) there is |l|. Inserting the scalar delta for this constraint and changing l to y = l−z gives the formula by slicing the plane. The angular argument becomes (|y|²−|z|²)/(|y|²+|z|²). Equivalently the measure including the speed power is 4 |z+y|^(γ−1) δ(z·y) dz dy, symmetric in z,y.

Order the two inputs so |p| ≤ |q|, paying at most a factor two. Concavity gives

    (|p|²+|q|²)^s − |q|^κ ≤ θ |p|^κ.

For p ≠ 0 divide by |p|^κ and use that (1+t)^s−t^s decreases for t ≥ 1. Equality at equal lengths shows why θ occurs. With r = |v|, the residual exponential after placing a on p and d on q is at most

    exp(−(a−θd)|p|^κ) exp(−d[(r²+|u|²)^s−r^κ]).

This follows by energy conservation. Since γ ≤ 1, the measure density above is at most 4 |z|^(γ−2). Extend the positive majorant to the full domain. The plane integral of the second exponential is largest for a plane through the origin in u. There it equals

    (π/s) ∫₀^∞ exp(−dt) (r^κ+t)^(1/s−1) dt ≤ C_d ⟨v⟩^(2−κ),

by t = (r²+|u|²)^s−r^κ. The remaining integral of |v−p|^(γ−2) exp(−(a−θd)|p|^κ) is at most C ⟨v⟩^(γ−2). For r ≥ 2 split at |v−p| = r/2, using exponential decay on the inner ball and the power bound outside. For bounded r the singularity is locally integrable. Multiplying proves (4). In particular the weighted gain tends to zero at large v uniformly on each ‖·‖_d ball, including γ = 1.

### 3.2 Compactness at fixed collision output

Suppose |f_i|, |f| ≤ M/E_d and f_i converges weakly to f in L² on every velocity ball. Then

    ‖G(f_i)−G(f)‖_d + sup_v |ν(f_i)−ν(f)|/⟨v⟩^γ  → 0.                  (5)

For the frequency, on bounded v truncate u, then use weak convergence and uniform continuity of the kernels on compact sets. At infinity |v−u|^γ differs from |v|^γ by at most |u|^γ, so convergence of total mass and a common moment bound suffice.

For the gain, (4) removes large outputs. Let v_i → v with all outputs bounded. Write z = rω, y = tη in the plane representation. Apart from a constant the integral is

    ∫ K(r,t) f_i(v_i+rω) f_i(v_i+tη) dr dt dω dℓ_ω(η),
    K(r,t) = rt (r²+t²)^((γ−1)/2) b((t²−r²)/(t²+r²)),

with r,t positive, ω on the sphere and dℓ_ω length on its unit great circle perpendicular to ω. Restrict both radii to [ε,R]. The discarded error tends uniformly to zero as ε decreases to zero and R increases to infinity. Indeed each input is bounded by a constant times exp(−c r^κ) or exp(−c t^κ) for bounded translations, and the radial factor is integrable near either axis and the origin.

On this rectangle approximate K in L¹ by finite sums of bounded products P(r)S(t). The error is uniformly bounded by a constant times the L¹ error. For such a product

    U_i(ω) = ∫ P(r) f_i(v_i+rω) dr,       V_i(η) = ∫ S(t) f_i(v_i+tη) dt

converge weakly in L² of the sphere to their analogues for f,v. Indeed translations by v_i preserve local weak convergence to the translate by v, by strong continuity of translations on L² tests. Radial integration on the annulus is bounded to L² of angles, since r ≥ ε.

The squared kernel used here also appears with normalized circles in [C, Section 3.2]. The great-circle operator T mapping V to ∫ V(η) dℓ_ω(η) is compact on L² of the sphere. For completeness, it is bounded by Cauchy–Schwarz and rotational invariance, and self-adjoint by symmetry of the orthogonal-pair measure. Its square has kernel 2/|ω×ξ| relative to area dξ. For fixed ω, integrate first over η perpendicular to ω and then ξ perpendicular to η. The second circle can be parametrized by ξ = cos φ ω + sin φ (ω×η) with 0 ≤ φ < 2π. Relative to spherical area this gives the two coverings and the reciprocal sine. Removing caps of angular radius δ about ±ω gives a square-integrable kernel and the discarded operator has norm O(δ) by the row and column integral bounds. Thus T² is compact, and ‖Th‖₂² = ⟨h,T²h⟩ proves compactness of T.

It follows that ∫ U_i T V_i converges to the limiting pairing. Undo both approximations. This proves G(f_i)(v_i) → G(f)(v), and also continuity in the output for a fixed profile. The marginals in both input velocities are absolutely continuous by the radial and angular representation, so modifying inputs on null sets is harmless. Compactness of bounded output balls now gives (5).

We will also use the uniform version on a fixed envelope. If two profiles there have L¹ distance tending to zero, both differences in (5) tend to zero, uniformly over such pairs. Otherwise extract a locally weak L² subsequence of the first. The envelope and L¹ difference give the same weak limit for the second. In particular, if f_i ≥ 0 and ∫(f_i−H)₊ → 0 for a **fixed** nonnegative H with this envelope, then

    limsup ‖G(f_i)‖_d ≤ ‖G(H)‖_d.                                     (6)

Apply the uniform assertion to f_i and min(f_i,H) and use positivity.

## 4. Local solutions, conservation and recovery of the initial exponent

For clarity we give the local facts needed for a stopping argument. On an interval starting at zero, take an input f ≥ 0, replace the right side of the equation by G(f)−ν(f)F and solve along characteristics from h. The resulting map preserves the closed set 0 ≤ f ≤ 2K/E_d when ‖h‖_d ≤ K, K > 0 and 4C(d,d)K² times the length is at most K, by (4). Use the sup-in-time ‖·‖_(d/2) metric on this set, which is complete. Subtract the two linear equations and keep one nonnegative loss on the left. The gain difference is bounded in this weaker weight by C K times the input distance by bilinearity and (4). The remaining term is a frequency difference times a map output and has the same bound, since

    |ν(f)−ν(h₁)| ≤ C ⟨v⟩^γ ‖f−h₁‖_(d/2),      sup_v ⟨v⟩^γ E_(d/2)/E_d < ∞.

Thus shortening the interval gives a contraction. The same difference estimate on bounded pieces gives uniqueness in this class. The formula gives the characteristic representative at every time. The existence length depends only on K and fixed parameters. A finite maximal time in this class forces unbounded norm.

If E_d h vanishes uniformly at velocity infinity, then t ↦ ‖F(t)‖_d is continuous. Indeed the high-velocity tail in this weight stays uniformly small on each bounded piece by (4) integrated in time, discarding loss. On bounded velocities the characteristic derivative is uniformly bounded there, and free translation preserves the norm. These facts apply to X_A up to d = α since β > 2.

Mass, momentum and energy are conserved on each bounded piece by integrating on characteristics and exchanging incoming and outgoing velocities. This exchange interchanges the two directions in center-of-mass, relative-speed and angle coordinates, preserving the measure including b. All polynomial moments of the gain and loss are integrable by the envelope. We need monotonicity of

    H(F|μ) = ∫ [F log(F/μ) − F + μ] dx dv,      0 log 0 = 0.

Following [G, Lemma 3.1], set F_ε = F+εμ. Along paths differentiate its entropy density to get log(F_ε/μ) Q(F,F), with Q(F,F) = G(F)−ν(F)F. Replacing Q(F,F) by Q(F_ε,F_ε) costs at most C ε (1+|log ε|) in the integral on a fixed bounded piece by (4), the loss estimate and |log(F_ε/μ)| ≤ C(1+|v|²+|log ε|) for 0 < ε < 1. The new integral is nonpositive by the exchange, since (a−b) log(a/b) ≥ 0 for positive products a,b. More precisely the nonnegative dissipation subtracted is one fourth the integral of B(a−b) log(a/b) over x and the collision variables for the two products of F_ε. Fatou with the lower semicontinuous extension at zero and dominated convergence at the entropy endpoints give the full entropy inequality [H, (1.14)] and hence monotonicity. On any such common envelope, L¹ convergence to μ implies convergence of relative entropy to zero, by truncating v and using uniform continuity on bounded sets, with the tail controlled using |y log y| ≤ C√y for small y. Conversely L¹ distance is at most twice the square root of relative entropy, by (√y−1)² ≤ y log y−y+1 and Cauchy–Schwarz.

For uniqueness against a dissipative solution, apply [H, Lemma 2.1] on any common interval, using the constructed solution as f. It conserves the mass-energy sum, which dominates the other solution's sum. Condition (2.1) holds since the weighted integral on its left is bounded by C ⟨v_*⟩^γ sup_x ∫ ⟨v⟩^(2+γ) f dv, locally bounded in time apart from the displayed velocity factor, and γ ≤ 2. The datum has finite second moment. Equality along paths then gives equality at each time in the characteristic representative.

**Exponent recovery for a good reference.** Let F start from good g ∈ X_A. As explained in Section 2, [H, Theorem 1.8] gives sup_t ‖F(t)‖_a < ∞ and ‖F(t)−μ‖_a → 0 for some 0 < a ≤ α (decrease the exponent if needed). Bounds stated for almost every time extend along characteristics to every time, using the local integrability of the collision terms and the continuity of the majorants in time. In particular there are t₀ and λ > 0 with ν(F) ≥ λ ⟨v⟩^γ for t ≥ t₀. Indeed ν(μ)/⟨v⟩^γ is positive continuous with positive limit at infinity, and the normalized frequency difference is bounded by C ‖F−μ‖_a.

Choose a < d ≤ α with θd < a. The d-weight local solution agrees with F on its lifespan by uniqueness in the smaller weight. By (4), dropping loss and using Gronwall bounds the d-norm on every finite interval in terms of the initial d-norm and B_a = sup_t ‖F(t)‖_a. This proves continuation at d. For t₀ ≤ t ≤ T and |v| ≥ R, the damped formula gives

    E_d F(t,x,v) ≤ ‖F(t₀)‖_d
               + C(a,d) B_a ⟨R⟩^(γ−κ) λ^(−1) sup_{t₀≤s≤T} ‖F(s)‖_d.

Here ⟨R⟩ denotes (1+R²)^(1/2). Choose R so the coefficient is below 1/2. Inside the ball the a-bound suffices. This gives a bound independent of T. Iterating finitely many times reaches α, for example multiplying by a fixed number strictly between 1 and 1/θ and clipping at α. Consequently

    B₀ = sup_{t≥0} ‖F(t)‖_α < ∞.                                    (7)

The constants here may depend on g. They will be used only for choosing its neighborhood. This step uses κ < 2, while decay in (4) uses κ > γ.

## 5. Finite intervals and the transported error

Let h_i ∈ X_A converge weakly as measures to g with a locally weighted solution on [0,T]. Goodness of g will only be needed in Section 6. Suppose their local solutions F_i exist on this [0,T] and are bounded there by M/E_α with fixed M. Write F for the reference from g. We claim

    F_i(t,x,v) = F(t,x,v) + L_F(t,0;x,v)(h_i−g)(x−tv,v) + r_i(t,x,v),
    sup_{0≤t≤T} ess sup_x ∫ |r_i(t,x,v)| dv → 0,                     (8)

where L_F(t,s;x,v) = exp(−∫_s^t ν(F)(τ,x−(t−τ)v,v) dτ). The damped free term is the one in [G, (8.3)]. Here the whole remainder tends to zero in the indicated order of norms. This is only an intermediate estimate.

### 5.1 Compact collision coefficients

Extract a weak L² subsequence in space-time and velocity, with limit f inheriting the envelope. For each smooth compact velocity test ψ the averages ∫ ψ F_i dv are relatively compact in L² of time and space. Here are details. Multiply by a smooth time cutoff supported inside (0,T), and localize in velocity around the support of ψ. The resulting functions U_i and their transport derivatives V_i are uniformly L² by (4) and the loss bound. Periodize time on a larger interval. At a temporal and spatial frequency (τ,k) in angular units,

    i (τ+k·v) Û_i = V̂_i.

For large |k| the strip |τ+k·v| ≤ 1 has volume O(1/|k|) in the fixed velocity ball. Outside it the integral of |τ+k·v|^(−2) in that ball is O(1/|k|), by slicing. Cauchy–Schwarz bounds the squared Fourier coefficient of the average by C/|k| times the sum of the squared L²_v norms of the two transforms. For bounded k and large |τ| one has the bound C/|τ|² times the squared norm for V_i. Parseval and finite frequency truncation give compactness. Removing the time cutoff costs arbitrarily little in L² by the envelope.

After a diagonal extraction, for almost every (t,x), F_i(t,x,·) converges weakly in L² on each velocity ball to f(t,x,·). Use a countable dense family of tests and the pointwise envelope. Thus (5) and dominated convergence imply convergence to zero in L¹ of time and space of

    e_i(t,x) = ‖G(F_i)−G(f)‖_α + sup_v |ν(F_i)−ν(f)|/⟨v⟩^γ.           (9)

These e_i are uniformly bounded. Consequently the equation passes to the limit in distributions, with the weak initial trace g. In the loss use strong local L² convergence of the frequencies and weak L² convergence of F_i. Pulling back by free translation turns the distributional equation with trace into the characteristic integral formula, by integration of the locally integrable right side. Thus f = F by Section 4. The argument applies to every subsequence, so (9) holds with f = F for the full sequence. This is related to velocity averaging and gain compactness in [H, Section 4]. The sup in the output velocity in (9) follows from Section 3.2.

### 5.2 Dispersion of the error

Subtract the equations keeping ν(F) on the left. The error source in (8) is G(F_i)−G(F)−(ν(F_i)−ν(F))F_i. Its absolute value is bounded by e_i(t,x) J(v), where J(v) = (1+M⟨v⟩^γ)/E_α(v). Therefore

    ∫ |r_i(t,x,v)| dv ≤ ∫₀^t ∫ J(v) e_i(s,x−(t−s)v) dv ds.             (10)

The contribution from t−s < δ is at most δ ‖J‖₁ sup_i ‖e_i‖∞. For δ ≤ ρ = t−s ≤ T, the periodization of ρ^(−3) J(·/ρ) has a uniformly bounded sup norm, by summing its decaying translates on a unit cube. This bounds the remaining contribution by C(δ,T,M) ‖e_i‖₁. Take i to infinity, then δ to zero. The inequality holds at each time for almost every x by the path formula and Fubini. This proves (8) without taking a trace of an L¹ error on an individual characteristic.

**Variant.** For a sequence on a fixed time window with a common exponential envelope and space-time L¹ distance to μ tending to zero, (8) holds with F = μ, g = μ and the actual initial states of that window, without any assumption on their weak convergence. Indeed the uniform version of (5) gives (9) in L¹ by splitting according to the velocity L¹ distance, and (10) is unchanged.

## 6. Proof of Theorem 2

There are two distinct ways a first crossing of a fixed norm level could occur. We give constants so the level does not depend on the candidate crossing time.

Let λ₀ = inf_v ν(μ)(v)/⟨v⟩^γ > 0 and c = λ₀/2. By (7) and (8), for any fixed T on which the sequence is bounded as in Section 5,

    F_i ≤ H₀ + |r_i|,    H₀(v) = (B₀+A)/E_α(v).

This uses h_i−g ≤ h_i. By (6), uniformly for almost every (t,x) in this window and all sufficiently large i,

    ‖G(F_i)(t,x,·)‖_α ≤ K,    K = 1 + ‖G(H₀)‖_α.                      (11)

The convergence threshold for i may depend on M,T, but K does not. This is where the intermediate order of norms in (8) is converted into an estimate uniform in both x and v.

There is also a fixed S ≥ t₀, independent of M,T, such that for large i

    ν(F_i)(t,x,v) ≥ c ⟨v⟩^γ     for almost every point with S ≤ t ≤ T. (12)

In fact the normalized frequency of F converges uniformly to that of μ. The damped initial difference in (8) is bounded for t ≥ t₀ by 2A exp(−λ(t−t₀))/E_α, using Section 4. Choose S so the two normalized errors together are below λ₀/4. The r_i contribution is o(1) uniformly, since its velocity L¹ norm tends to zero uniformly and it is bounded by (M+B₀+2A)/E_α. Truncate velocities to obtain smallness with the additional factor ⟨v⟩^γ. This proves (12). Along almost every path (11)–(12) now give

    sup_{[0,T]} ‖F_i(t)‖_α ≤ A + KS + K/c =: D₀.                       (13)

Integrate the gain without damping up to S and with damping at least c thereafter. This bound is independent of the prior M and the finite horizon T.

Choose M > max(D₀, ‖μ‖_α, A) + 1. If a weak neighborhood with the asserted bound did not exist, take h_i → g weakly with first hitting times t_i of M. This is possible by metrizability, continuity and local continuation from Section 4. Any solution with finite maximal time must cross M. The local construction gives a common extension length beyond t_i with bound 2M.

* If a subsequence has t_i tending to a finite t, use the extension to cover a fixed interval [0,T] with T slightly greater than t. Apply (8)–(13) with preliminary bound 2M. This contradicts the hitting equality.
* It remains to consider t_i → ∞. On every fixed interval the preliminary bound M holds for all large i, so (8) applies. For every fixed s ≥ t₀,

      limsup_i ‖F_i(s)−μ‖_{L¹(dx dv)}
          ≤ ‖F(s)−μ‖_{L¹(dx dv)} + 2A exp(−λ(s−t₀)) ∫ E_α^(−1) dv.

  The right side tends to zero as s increases. Entropy continuity on the common envelope and monotonicity from Section 4 imply, for each fixed L > 0,

      sup_{t_i−L ≤ t ≤ t_i} ‖F_i(t)−μ‖_{L¹(dx dv)} → 0.               (14)

  Indeed first choose s so the limsup entropy at s is arbitrarily small, then take i large enough that t_i−L ≥ s. This argument needs no uniform decay rate.

We detail why (14) rules out a late spike in the weighted sup norm. Fix L > 0 and any buffer P > 0. Apply the variant of (8) to [t_i−L−P,t_i], using (14) for L+P. On the last L units of time the damped free term is bounded by (M+‖μ‖_α) exp(−λ₀ P)/E_α. Hence

    limsup_i sup_{t_i−L ≤ t ≤ t_i} ess sup_x ∫ |F_i(t,x,v)−μ(v)| dv
        ≤ (M+‖μ‖_α) exp(−λ₀ P) ∫ E_α^(−1) dv.

The left side is independent of P. Send P to infinity **after** taking the limsup. By the uniform version of (5), now both coefficient errors in (9) relative to μ tend uniformly to zero on the last L units. In particular ν(F_i) ≥ c there. Use

    (D+ν(F_i))(F_i−μ) = G(F_i)−G(μ) − (ν(F_i)−ν(μ))μ.

The weighted sup of the right side is o(1) since E_α ⟨v⟩^γ μ is bounded. At the end of this window,

    limsup_i ‖F_i(t_i)−μ‖_α ≤ (M+‖μ‖_α) exp(−c L).

Taking L to infinity contradicts ‖F_i(t_i)‖_α = M. This excludes both kinds of crossings and proves the neighborhood assertion. Every datum there is good by (3). A finite subcover gives the compact-family assertion.

## 7. From homogeneous propagation to finitely many tests

The common envelope makes X_A a compact metrizable space for weak convergence of measures. Indeed write h as a [0,1]-valued multiple of the envelope, extract a weak-star subsequence in L∞ for that finite envelope measure, and test the normalizations by integrability. The weak topology is metrizable on probability measures on this phase space. All coefficients in (1) are continuous on X_A by truncating velocity tails uniformly. For A giving an empty class there is nothing to prove.

Every spatially homogeneous member is good. For [A, Theorem 3.1] take dimension 3, their exponential power equal to κ, p = ∞ and initial rate α/2. Both L¹ and L∞ of h exp((α/2)⟨v⟩^κ) are finite, since ⟨v⟩^κ ≤ 1+|v|^κ. The speed power belongs to (0,2], and b has positive finite angular integral. Divide b by this integral and rescale time by the integral in the homogeneous equation. The homogeneous conservative solution recalled in [A, Section 1] has the resulting uniform L∞ bound at some positive rate. The bound gives integrable gain and loss on finite intervals by (4) at a reduced rate, hence a characteristic solution after integration. It has the required mixed bound with any smaller positive exponent up to α/2 and k = 1. No homogeneous estimate is applied to an inhomogeneous trajectory.

As in the weak-limit applications of [G, Sections 8–9], we can now pass from local stability to a class of oscillatory data. The homogeneous subset is closed. By Theorem 2 and a finite subcover it has an open neighborhood in X_A with a common (2). If no m worked for this neighborhood, take h_m outside it satisfying (1) for that m. Pass to a weakly convergent subsequence. For each fixed ℓ ≠ 0 and every monomial the corresponding coefficient of the limit vanishes. The complex measure in v obtained by taking the ℓ-th spatial Fourier coefficient has an exponential moment of every linear order, since κ > 1. Its Fourier transform is zero by integrating the absolutely dominated power series of exp(−i ξ·v). Fourier uniqueness gives the zero measure. All nonconstant spatial modes thus vanish, making the limit homogeneous, a contradiction. This proves Theorem 1 with constants depending only on the specified parameters. In (3) use F(t) ≤ C/E_α for almost every (x,v) at each time, then Fubini, taking the spatial essential supremum **before** the velocity integral.

## 8. Examples and failure tests

1. **Three-dimensional vacuum.** For integer d ≥ 2 let P(x,v) = d³ 1_{[0,1/d)³}(x) μ(v). Its relative entropy is 3 log d and its L¹ distance from μ is 2(1−d^(−3)). For this value of the envelope bound take any integer n > m and repeat P at frequency n. The entropy and distance are unchanged and can be arbitrarily large (entropy) or approach the maximal distance 2 as d grows. For each such d the repetition threshold may change. At time zero the requested mixed norm is d³ times the Maxwellian moment, whereas the same moment of the spatial average is independent of d.
2. **Large velocity correlations with no required short spatial period.** Let φ be the azimuth about the third velocity axis, defined off the null axis. Choose an integer D ≥ 2, a measurable phase a(x) in turns and an integer J > m. Set

       h(x,v) = D μ(v) 1_{ {Jφ/(2π)−a(x)} < 1/D },

   where braces inside the indicator denote fractional part. Take m for the upper envelope A = D sup_v ⟨v⟩^β E_α μ, independent of J. Increase J to exceed 2 as well. At each x the angular multiplier has mean one and period 2π/J. Its nonzero modes cannot pair with any monomial of degree ≤ max(m,2), by expanding the first two velocity components in angular harmonics. Thus the local moments through that degree are exactly those of μ. The data are normalized, satisfy (1) with zeros and have relative entropy log D. The phase can vary on the scale of the box. The construction also works with any radial normalized profile in X_A after adjusting the envelope for D.
3. **Refocusing test.** A bounded rapidly repeated density P(n(x+t₁v),v) with P from example 1 has weak limit μ as n increases, by spatial modes and density of finite Fourier tests with compact velocity support. At t₁ > 0 its free evolution is P(nx,v). Its velocity L¹ distance from μ at a fixed x need not be small. This disproves a version of (8) that simply discards the transported initial difference for free transport. The actual proof keeps that term. This example makes no claim of nonlinear blow-up.
4. **Endpoints.** For κ = 2 the strict gap θ < 1 fails. For κ = γ the decay used in (5) and exponent recovery is lost. No such endpoint is inferred. Nor is (3) asserted at α′ = α. For instance the initial polynomial factor alone at β = 3 cannot make the radial integral of ⟨v⟩^(1−β) finite in dimension three.

The companion script checks finite identities and failure tests only. In particular no finite computation gives the threshold m or verifies the compactness and continuation theorems.

## 9. Reduction to a local moment, including the maximal endpoint

**Theorem 3.** For h ∈ X_A use the canonical maximal solution of Section 4, with lifetime T⋆ in the locally ‖·‖_α bounded class. Define the local moment

    m(t) = ess sup_x ∫ ⟨v⟩^γ F(t,x,v) dv.                              (15)

The following assertions hold without the Fourier conditions (1).

1. If T⋆ < ∞ then ∫₀^{T⋆} m(t) dt = ∞.
2. If sup_{t<T⋆} m(t) ≤ B < ∞ then T⋆ = ∞ and (2) holds with a constant depending only on A, B and the fixed parameters. Conversely any of the requested uniform mixed bounds implies bounded m, since γ ≤ 1 ≤ k.
3. For each A either every such solution is global with one common (2), or **one datum** in X_A has unbounded m and hence unbounded N for every admissible weight on its canonical lifespan.

This is a reduction. A bound B derived from the data for arbitrary low modes remains missing. The norm in (15) is weaker than the one in the question. The implication from (15) to (3) uses the nonlinear equation throughout.

### 9.1 Polynomial estimates from the local moment

For a nonnegative velocity profile f let

    Y = ess sup_v ⟨v⟩^P f(v),         b_f = ∫ ⟨v⟩^γ f(v) dv.

Fix P > 6 sufficiently large depending on the collision kernel. We claim

    ⟨v⟩^P G(f)(v) ≤ Y [ν(f)(v)/4 + C_P b_f].                            (16)

This extends the type of hard-sphere comparison in [Z, Lemma 4.1] and [G, (6.1)–(6.2)] to the speed power and bounded angular kernels here. We only need sufficiently large P. Use the plane formula of Section 3.1 and set r = |v|. For r ≥ 1, first consider either input of size at most ηr, with η = 1/P. Exchange them as needed so it is p. Then |z| = |p−v| ≥ (1−η)r and

    ⟨q⟩² = ⟨v⟩² + |u|² − |p|² ≥ (1−η²)(⟨v⟩² + |u|²).

Place the polynomial weight on q. The plane integral of (1+|u|²/⟨v⟩²)^(−P/2) is at most 2π⟨v⟩²/(P−2). Consequently this part of the weighted gain is bounded by

    C Y (1−η²)^(−P/2) (1−η)^(−2) /(P−2) ∫ |p−v|^γ f(p) dp.

Here the constant, including the factor for exchanging inputs, is independent of P. We used ⟨v⟩² ≤ 2r² and |z+y|^(γ−1)/|z| ≤ |z|^(γ−2). Since the angular mass is positive, this is at most Y ν(f)/4 for large P.

For the other part both |p|, |q| ≥ ηr. Order the **displacements** so |y| ≤ |z|. Now ⟨v⟩^P f(q) ≤ η^(−P) Y. The area available for y is at most π|z|², cancelling the singularity up to |z|^γ. Use |z| ≤ (1+1/η)|p| to finish. For r < 1 use this displacement ordering on the entire integral, with ⟨v⟩^P f(q) ≤ 2^(P/2)Y and |z| ≤ 2⟨p⟩. This proves (16).

Write Y(t) for the polynomial sup over x,v of the solution and Z(t) = sup_{0≤s≤t} Y(s). These quantities are finite on compact subintervals of the canonical lifespan. The damped formula, using ∫₀^t L_F(t,s) ν(F)(s) ds = 1−L_F(t,0) ≤ 1 along a path for the first term of (16), gives

    Z(t) ≤ Y(0) + Z(t)/4 + C_P ∫₀^t m(s) Z(s) ds.                       (17)

This is the same absorption step as [G, Lemma 6.1]. Gronwall bounds Z up to any finite endpoint with finite ∫ m, even in the presence of vacuum.

### 9.2 A sublinear estimate on bounded output balls

For every R, B finite and every ε > 0 there is a finite C such that, whenever b_f ≤ B and Y is finite,

    sup_{|v|≤R} ⟨v⟩^P G(f)(v) ≤ ε Y + C.                                (18)

To see this, order |y| ≤ |z|, paying the symmetry factor. The region |z| < δ costs at most C_R B δ^γ Y by the same area estimate as above. For |z| > L, integrate f(q) ≤ Y ⟨q⟩^(−P) over the entire plane, giving at most C_P Y. Since |z|^(γ−2) ≤ L^(γ−2), this part costs at most C_R B L^(γ−2) Y. For δ ≤ |z| ≤ L and |y| < δ′ use the area π(δ′)², giving at most C_R B δ^(γ−2) (δ′)² Y. Take δ small, L large and then δ′ small.

On the remaining two annuli all radial factors of Section 3.2 are bounded. By positivity, after enlarging both intervals to [a,L], a = min(δ,δ′) > 0, the contribution is bounded by a constant times

    ∫ U(ω) T U(ω) dω,         U(ω) = ∫_a^L f(v+rω) dr.

Here T is the compact great-circle operator of Section 3.2, using the same squared kernel as [C, Section 3.2] up to normalization. We have ‖U‖₁ ≤ B/a² and ‖U‖∞ ≤ LY. Along any sequence with Y → ∞, including varying outputs, U/√Y is bounded in L² and tends to zero in L¹, hence weakly in L² by density of bounded tests. Compactness gives ∫ U T U = o(Y). The assertion is uniform by this sequential argument. Bounded Y costs a bounded constant by (16) on this output ball. This proves (18). Neither a pointwise-in-x entropy bound nor uniform integrability of the local velocity densities was assumed.

### 9.3 Uniform polynomial bound on a global trajectory

Assume for the moment that T⋆ = ∞ and sup m ≤ B. We use **only** the coercivity conclusion of [H, Theorem 1.5] here. We detail the restart because vacuum is allowed.

Section 4 gives conservation and the entropy inequality with dissipation on every finite interval. On a short local interval the solution is unique in the weighted class, bounded in sup and satisfies ν(F) ≤ C ⟨v⟩^γ by the common local exponential envelope. Thus [H, (3.1)–(3.5)] hold. For the local weighted bound in their Proposition 3.12 one may take the initial exponent α/2 and polynomial order β. Indeed the local fixed point in the α norm bounds the gain in that smaller weight. Dropping loss and shortening the interval ensures at most twice the initial norm there. These estimates apply to measurable representatives as in [H, Section 3], with bounds imposed off null sets by the characteristic formula. By [H, Proposition 3.12] there is a positive time inside that interval at which a Gaussian lower profile holds. The restarted datum has finite mass, energy and entropy, and the profile has positive integral. The global restarted solution is physically admissible and satisfies (15) with bound B. Hence [H, Theorem 1.5] gives, with possibly solution-dependent constants,

    ν(F)(t,x,v) ≥ λ ⟨v⟩^γ,     t ≥ t₀,    λ > 0.                        (19)

Choose R large enough that C_P B ≤ λ⟨R⟩^γ/4. For |v| ≥ R, (16) then bounds the weighted gain by Y(t) ν(F)/2. For |v| ≤ R, use (18) with ε = λ/2. There the bound is Y(t) ν(F)/2 + C. Integrating on [t₀,T] gives

    sup_{t₀≤t≤T} Y(t) ≤ Y(t₀) + (1/2) sup_{t₀≤t≤T} Y(t) + C/λ.

Combining this with (17) on the initial interval proves a uniform polynomial bound. At this stage it may depend on the trajectory.

### 9.4 Starting a positive stretched-exponential rate

Suppose on [0,T⋆) that Y(t) ≤ B_P and

    sup_{t<T⋆, a.e. paths} ∫₀^t L_F(t,s;x,v) ds ≤ D < ∞.                (20)

This holds with D = T⋆ at a finite endpoint, and with D = t₀+1/λ under (19). We give a large-velocity comparison related to the Gaussian barriers in [G, Section 4 and Proposition 10.1]. Here the exponent is strictly below two, γ can be any of the specified speed powers and the original rate must be recovered.

Fix a large number L, then take R large and d = L/R^κ < α/2. Let

    K = 4 · 2^(P/2) exp(L) B_P R^(−P).

Take B_P positive. We claim E_d F ≤ K on |v| ≥ R. Initially it is below K/4 there for sufficiently large R by the initial exponential envelope. On R/√2 ≤ |v| ≤ R it is always at most K/4 by the polynomial bound. Assume the claimed upper bound up to a time in the lifespan. For r = |v| ≥ R order |p| ≤ |q|, so |q| ≥ R/√2. Use E_d(q) F(q) ≤ K. In the next integral the profile F is evaluated at the current time and position. The plane argument of Section 3.1 gives

    E_d(v) G(F)(v)
      ≤ C K d^(−1) r^(2−κ)
         ∫ |v−p|^(γ−2) exp(θ d |p|^κ) F(p) dp.                          (21)

Indeed the plane integral there is ≤ C d^(−1) r^(2−κ) for d r^κ ≥ 1 by scaling the variable of integration by d. The constant here is independent of L and R. In the integral, for |p| ≤ d^(−1/κ) ≤ r/2 (take L ≥ 2^κ) the positive exponential is ≤ exp(θ) and |v−p| ≥ r/2. Thus this part is at most C K ν(F)(v)/(d r^κ) ≤ K ν(F)(v)/4 for a fixed sufficiently large L.

For |p| > d^(−1/κ) use

    E_d(p) F(p) ≤ C_L B_P R^(−P).

This follows from the comparison assumption above R and the polynomial bound below R, since d^(−1/κ) = R L^(−1/κ). The residual exponential is exp(−(1−θ)d|p|^κ). The integral of this exponential against |v−p|^(γ−2) is at most C_L R³ r^(γ−2), by the convolution estimate of Section 3.1 after scaling p and v by R. Therefore the second contribution to (21) is bounded by

    C_L K B_P R^(3−P) d^(−1) r^(γ−κ) ≤ C_L K B_P R^(3+γ−P).

Choose R large enough that C_L B_P R^(3+γ−P) D ≤ 1/4. Duhamel now bounds E_d F at |v| ≥ R by at most 3K/4, combining the initial value, the absorbed gain and the remaining source. The weighted sup on this region is continuous on compact time intervals by Section 4, so a first crossing is impossible. On |v| ≤ R use the polynomial bound. This gives a uniform positive-rate bound up to T⋆.

### 9.5 Closing the reduction and removing solution-dependent constants

If T⋆ is finite but ∫ m is finite, (17) and Section 9.4 give a positive rate. Iterate (4) up to α using just finite-time Gronwall as in Section 4. This contradicts the local continuation criterion. In particular a uniform B in (15) ensures global existence. By Sections 9.3–9.4 this global solution is good, so (7) applies.

For uniformity over all h ∈ X_A with the same B, it remains to show that this subset is weakly closed. We include the argument because (19) gives no common λ. Suppose h_i in the subset converge weakly to h ∈ X_A. Fix any T strictly within the canonical lifespan of h. On [0,T] its solution F has a finite bound B_T in the α norm. The finite-time portion of Sections 5–6 works without goodness of h. Specifically choose

    H_T = (B_T+A)/E_α,      M > A + T(1+‖G(H_T)‖_α) + 1.

If infinitely many approximants first hit M by T, pass to a convergent sequence of hitting times. Extend by the common local time as in Section 6 and use (8) with preliminary bound 2M up to a fixed time no larger than T covering these hits. If the limiting time is T use T itself. Estimate (6) yields (11) with H_T. Dropping loss gives the contradiction M ≤ A + T(1+‖G(H_T)‖_α). Thus the approximants are uniformly bounded on [0,T] after finitely many omissions.

The weak space-time convergence in Section 5.1 now transfers the local moment inequality. Test with any nonnegative bounded time-space function times a truncated ⟨v⟩^γ, then remove truncation. This gives the bound B for almost every time and position. It holds in the spatial essential supremum at each time because F is continuous in velocity-weighted phase L¹ on compact intervals. Indeed along characteristics this follows by integrating the bounded collision terms in that norm, and free translations are strongly continuous there. Thus h has m ≤ B on its lifespan. The preceding argument makes it global and good. The subset is closed, hence compact, and Theorem 2 supplies a common (2) depending only on A, B and the fixed parameters.

Finally, if every individual h ∈ X_A had bounded m with a possibly different bound, each would be good. Compactness of the **whole** X_A and Theorem 2 would give (2) uniformly. Otherwise a single h has unbounded m. Since m(t) ≤ N(t) for every allowed weight, this proves the last assertion. No bound on (15) for unrestricted initial data was used or obtained.
