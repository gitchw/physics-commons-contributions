# From a Dirichlet dynamical pole to a lower bound at every large cutoff

## 1. Result and scope

Consider [Physics Commons PC-14351](https://openrsi.foundation/openrsi-physics/commons/p/PC-014351/). There are finitely many (at least three) pairwise disjoint compact planar convex bodies with smooth boundaries of strictly positive curvature. The convex hull of any two misses every other body. We use the exterior Dirichlet Laplacian. Let N(C,K) count outgoing wavenumber poles, with algebraic multiplicities, on the continuation across the positive real axis in

    1 ≤ Re k ≤ K,    −C ≤ Im k < 0.

Write 1 + 2d for the Hausdorff dimension of the set of unit-speed billiard states bounded in both time directions. Thus d is the card's d_H. Positive curvature is explicit throughout. We make no extension to merely set-theoretic strict convexity allowing flat points.

**Theorem.** In either of the following cases, for every 0 < ε < 1 there is a finite fixed depth C and a c > 0 such that

    N(C,K) ≥ c K^(1−ε)     for every sufficiently large real K.              (1)

1. The signed Dirichlet series η_D of §2 has at least one pole. This holds in particular for every such configuration with real analytic boundaries, including all admissible disk configurations.
2. Fix any two bodies. Dilate each remaining body about a fixed interior point of its own by the same positive factor r. On any interval of admissible r, the assertion holds outside a set of Hausdorff dimension zero. The starting boundaries may be smooth and nonanalytic. The exceptional set works for all ε. Each retained configuration is held fixed as K increases.

No averaging over configurations occurs in (1). The constants may depend on the configuration and on ε. Monotonicity permits any larger fixed depth. The requested exponent 1 + d and arbitrary smooth configurations remain open here.

### Quantitative version

Let A > 0 be the exponential loss in (3) below. Depth means −Im k. The following choices of b > 0 and ν ≥ 0 are available.

- In case 1, write h for the upper exponential growth rate of the number of oriented periodic rays, including repeats, of period at most T. For any one pole s∗ of η_D take b = h − Re s∗ and ν = 0.
- In case 2, L is the primitive period of the normal round trip between the fixed pair and Λ > 1 is the modulus of its expanding multiplier. Take b = log(Λ)/(2L). A finite separation rate ν is supplied in §4.

Choose 0 ≤ g < b such that all sufficiently high positive-frequency resonances have depth at least g. One can always use zero. The planar spectral gap also permits a sufficiently small positive g. If

    C > b + d max{A + b, ν},

then (1) holds with 1−ε replaced by **any** p satisfying

    0 < p < 1 − d(b−g)/(C−b).                                            (2)

In particular one can use a depth of order O(1/ε) as ε decreases. No value of the constants in the trace estimate needs to be inferred from numerical data.

### Increment

[Chaubet and Petkov](https://aif.centre-mersenne.org/articles/10.5802/aif.3743/) (CP), Theorem 1.3, (1.12) on p. 1543, rule out an O(K^δ) estimate for each δ below one in sufficiently deep strips for analytic obstacles. Their Proposition B.2 gives a sequence of scales. Such statements alone permit arbitrarily long gaps between good cutoffs. Section 3 obtains a lower bound at *every prescribed large smoothing scale* from just one pole, even with cancellations and without length separation. Section 4 isolates repeats of the fixed round trip from all words visiting a moving body. This excludes all negative contributions. Section 5 uses two different upper bounds for the discarded poles, retaining d in the depth dependence. We do not identify dynamical poles with scattering poles.

## 2. Inputs and conventions

For a periodic ray γ, let τ be its period, τ₀ its primitive period, j its reflection count over τ and P its transverse linearized return map over τ. Include repetitions and the orientations with the convention of CP §1. Define

    wγ = (−1)^j τ₀ / sqrt(|det(I − P)|),
    F = Σγ wγ δ_τ,       η_D(s) = ∫ exp(−st) dF(t).

Here δ_τ is unit mass at τ. Only bounded intervals or absolutely convergent Laplace transforms are needed for F. The ray count and determinant bounds just after (1.2) of [CP, journal PDF, p. 1538](https://aif.centre-mersenne.org/item/10.5802/aif.3743.pdf) give finite h = limsup (log #{γ : τ ≤ T})/T and |det(I − P)| ≥ c₁ exp(c₂τ) for some c₁,c₂ > 0. Thus the series converges absolutely for Re s > h − c₂/2 by grouping in unit intervals and using τ₀ ≤ τ. In particular b in case 1 is positive. CP Theorems 1.1 and 1.3 supply meromorphic continuation with simple poles for the smooth class and existence of a pole for the analytic class, respectively.

We use the following wave trace results as published inputs. In the [preprint](https://arxiv.org/pdf/2201.00683), CP Theorems 1.1, 1.3 and B.3 are numbered 1, 3 and 5. The equation numbers (1.3) and (B.4) agree.

* Take the fixed even nonnegative smooth bump ρ of CP Appendix B, supported in [−1,1], positive at zero with positive integral and nonnegative Fourier transform. Write ρₘ,ℓ(t) = ρ(m(t−ℓ)). There is **no** factor m in this definition. For the relative wave trace u (twice the relative cosine trace), CP Theorem B.3, (B.4) on p. 1587, gives along arbitrary ℓ,m tending to infinity

      |⟨u,ρₘ,ℓ⟩| ≥ |⟨F,ρₘ,ℓ⟩| − const exp(Aℓ)/m.                           (3)

  We use only this absolute-value inequality for the fixed bump. The large scales below satisfy the minimum separation cutoffs on ℓ,m in Appendix B. We need neither modulated tests in (3) nor an estimate for the difference of the absolute values in the other direction.
* For t > 0, CP (1.3) writes u as the sum of exp(iμt) with multiplicities in the two wedges 0 < Im μ ≤ ω |Re μ|, plus a zero term, a compact-frequency integral and a smooth remainder. Fix e.g. ω = 1/2. The last three terms together pair to O(1/m) for ℓ tending to infinity, as in the end of the proof of Lemma B.1. In particular one must retain the even-dimensional correction before estimating it. The full wedge count through |μ| ≤ R is O((1+R)²), by the Vodev estimate used in that lemma. No hypothesis about a sublinear strip count from Lemma B.1 is used.
* CP start in Im μ < 0. At the positive edge conjugation gives k = conjugate(μ) by reality of the Dirichlet operator. At the negative edge use k = −μ, initially in Im k > 0. Both continuations cross their respective real half-axis from the physical domain and land at the outgoing positive edge in k. These identities follow first for the physical resolvents from their squared spectral parameter and then by continuation. Reflection, conjugation and a nonsingular linear change preserve the ranks of the contour integrals. This uses only the adjacent wedges of the slit plane. In particular there are at most two copies of a given pole and no summation over further logarithmic sheets.
* For every **fixed** D > 0, the wedge count at depth ≤ D through modulus R is O_D((1+R)^(1+d)). Indeed [Nonnenmacher, Sjöstrand and Zworski](https://arxiv.org/pdf/1105.3128), (1.2) and Theorem 1, give the multiplicity convention and the unit-annulus bound with pure dimension in the plane. Use depth D+1 to include endpoints and sum the annuli, or use [Vacossin, Theorem 1](https://arxiv.org/pdf/2301.11077) for real-part boxes. Within bounded real part the wedge count is finite. [Vacossin, Theorem 2 on the gap](https://arxiv.org/pdf/2201.08259) gives some fixed resonance-free depth at large positive real part. These inputs concern smooth strictly convex planar obstacles with the no-eclipse condition and Dirichlet data as imposed above. No claim of a gap as large as b is necessary.

## 3. Obtaining a signal at a prescribed scale from one pole

In case 1 fix s∗, put σ = Re s∗, and let a be any number in (0,1/2). For every B satisfying

    B > (1+a)h − σ + a|σ|,

we show that for all large integers n and all sufficiently large m there exists ℓ in [(1−a)n,(1+a)n] with

    |⟨F,ρₘ,ℓ⟩| ≥ exp(−Bn).                                                (4)

The integer and the scale can be chosen independently. The key point is to suppress high imaginary frequencies on a line of absolute convergence before using meromorphic continuation in a bounded region.

Take a nonnegative smooth probability density φ compactly supported inside (1−a,1+a). Define Q(z) = ∫ exp(zt) φ(t) dt, so Q(0) = 1. Choose x > 0 so that σ+x is strictly in the half-plane of absolute convergence above. Choose y > 0 so that the line Re z = −y avoids poles of η_D(s∗+z). On this line |Q| ≤ exp(−y(1−a)) < 1. On −y ≤ Re z ≤ x the function Q decays faster than any power of |Im z| by integration by parts. Choose H so large that |Q| ≤ 1/2 there when |Im z| ≥ H. Increase H if necessary to avoid poles on both horizontal sides of the rectangle [−y,x] + i[−H,H].

There are only finitely many poles inside. For each shifted pole zⱼ other than zero include the factor 1−z/zⱼ in a polynomial P₀(z), taking the empty product as 1. All poles are simple, so inside the rectangle only the pole at zero survives in P₀(z) η_D(s∗+z). In particular this procedure needs no rightmost pole and no control of the continued function at large heights.

Let qₙ be the n-fold convolution of φ and put

    fₙ(t) = exp(−s∗t) P₀(−∂ₜ) qₙ(t),     Rₘ(s) = ∫ ρ(v) exp(−sv/m) dv.

The support of fₙ lies in [(1−a)n,(1+a)n]. Every derivative of fixed order in the polynomial can be placed on just one factor of qₙ, the rest having L¹ norm one. Hence

    sup |fₙ| ≤ const exp((−σ+a|σ|)n).                                      (5)

Let Sₘ(ℓ) = ⟨F,ρₘ,ℓ⟩. The two-sided Laplace transform of m Sₘ on the initial line is η_D(s) Rₘ(s), by substituting v = m(ℓ−τ) and using evenness. The opposite-sign transform of fₙ at s = s∗ + z is P₀(z) Q(z)^n by integration by parts. Fourier inversion on the line therefore gives

    ∫ m Sₘ(ℓ) fₙ(ℓ) dℓ
       = (1/(2πi)) ∫_{Re z=x, upward} η_D(s∗+z) Rₘ(s∗+z) P₀(z) Q(z)^n dz
       = (Res at s∗ of η_D) Rₘ(s∗) + O(θ^n),       0 < θ < 1.               (6)

For the first equality, m Sₘ with the initial exponential weight is in L¹ by absolute convergence, and the test transform is rapidly decreasing. For the second, keep the tails on the initial line. There η_D is bounded by the absolute series. Reserve one copy of Q for integrability against P₀ and bound the others by 2^(1−n) in product. Move only the segment between heights ±H to the left side. The three new finite sides contribute exponentially little by the strict bounds on |Q| and compactness. The factor Rₘ stays bounded on the entire vertical band for m ≥ 1. The residue tends as m grows to a nonzero constant since Rₘ(s∗) tends to ∫ρ. Thus the modulus on the left of (6) is bounded below independently of both large parameters.

Only centers ℓ within 1/m of some ray length can contribute. For every κ > 0 the measure of their union inside the test interval is at most

    (2/m) exp((h+κ)((1+a)n+1))

for large n, by the definition of h. Overlaps only improve this bound. Multiplying by m, (5) and the maximum of |Sₘ| there bounds the left side of (6) in modulus. Choose κ small enough to fit the strict slack in B. This proves (4), including for configurations with arbitrarily close lengths or coincident lengths of opposite sign.

## 4. A direct geometric alternative for smooth families

Label the fixed bodies 1 and 2. A moving body has the form Dᵢ(r) = oᵢ + r(Dᵢ − oᵢ), with oᵢ interior. It suffices to work on a compact interval J of admissible positive r, then take a countable exhaustion. Admissibility is open by compactness and strict separation. The round trip along the shortest segment between bodies 1 and 2 has length L = 2 dist(D₁,D₂). Its primitive orbit and transverse linearization are unchanged, since the no-eclipse condition keeps all other bodies clear. We will show that outside a set of dimension zero some ν > 0 has the following property for all large integers j:

    |τ − jL| ≥ exp(−ν jL)   for every ray visiting a moving body.            (7)

**A uniform monotonicity estimate.** A closed word has consecutive distinct letters, also across the join. Its length is the minimum of the polygonal perimeter over products of the corresponding closed bodies, allowing a separate vertex for each visit. Here are details of this characterization.

At a minimizing vertex x with neighbors y,z the perimeter gradient in x is

    v = (x−y)/|x−y| + (x−z)/|x−z|.

It cannot vanish. Otherwise x lies on [y,z], excluded by no eclipse or, for equal neighboring labels, disjointness and convexity. In fact |v| ≥ c₀ > 0 uniformly over all such triples and r in J by compactness, the positive minimum flight length and the finite label set. First-order optimality on a convex body puts x on the boundary and gives v = −|v| nₓ for outward unit normal nₓ. This is specular reflection, with both adjacent segments pointing outward from x, as is seen by taking the normal components of the two unit vectors from x. The segments avoid third bodies by no eclipse. Conversely a reflecting ray has these same supporting gradients, sufficient for global minimality by convexity of the perimeter. Two distinct minimizing tuples would have a minimizing midpoint with at least one coordinate interior by strict convexity, a contradiction. This also treats repeated words.

For each fixed word change variables to the unscaled product of bodies. The unique minimizer varies continuously with r, since every convergent subsequence of minimizers as r tends to a limit must minimize there. The derivative of the minimum is the partial derivative with the minimizing tuple fixed in these variables. Indeed the increment is bounded between the two changes of the objective at the old and new minimizers, and the corresponding difference quotients have the same limit. Each moving visit contributes

    v · (x−oᵢ)/r = −|v| nₓ · (x−oᵢ)/r ≤ −c₀ ι,

where ι > 0 is a common radius of interior balls centered at oᵢ in the unscaled moving bodies. The inequality follows from the supporting line at x. Fixed visits contribute zero. Thus for any word visiting a moving body the derivative is at most −c₀ ι, independent of the word length.

**Exceptional parameters.** Put T = jL. A word with length within one of T anywhere on J has at most (T+1)/s letters, where s > 0 is the minimum distance between distinct bodies over J. For some fixed H₀ this gives at most const exp(H₀T) words, counting also repeats and allowing overcounting. For any ν > 0 a moving word hits the open interval of radius exp(−νT) about T on an interval of r of length at most 2 exp(−νT)/(c₀ ι), by monotonicity. For every q > H₀/ν the sum of the q-th powers of these lengths over words and j has a convergent geometric majorant with ratio exp((H₀−qν)L). Covering by the tails shows that the set of infinitely many violations has Hausdorff dimension ≤ H₀/ν. Intersect these sets over positive integer ν. The intersection has dimension zero. Outside it at least one finite ν works eventually, proving (7). The countable union over the exhaustion still has dimension zero.

**Weight of the surviving orbit.** In the plane the two-reflection transverse return is hyperbolic with reciprocal multipliers. For completeness, let f = L/2 and let κ₁,κ₂ be the positive curvatures at the normal impacts. In transverse displacement and slope with a common transverse axis and longitudinal direction reset along travel, a free flight has matrix U with rows (1,f), (0,1). Reflection has matrix Vᵢ with rows (1,0), (2κᵢ,1), since the normal rotates by κᵢ times the displacement and reflection doubles that angle. The normal flight length has zero first variation with transverse displacement. The product V₁ U V₂ U has determinant one and trace

    2 + 4f(κ₁+κ₂) + 4f² κ₁κ₂ > 2.

Writing its larger eigenvalue as Λ, the absolute weight of repetition j is

    L / (Λ^(j/2) − Λ^(−j/2)) ≥ L exp(−b jL),    b = log(Λ)/(2L).            (8)

Only alternating words can stay on bodies 1 and 2 and all have positive sign. For T = jL and m > exp(νT), (7) excludes every moving word from the bump. Thus |Sₘ(T)| ≥ ρ(0)L exp(−bT). In particular (4) holds with n replaced by T, ℓ = T and any B > b for all large j. No non-entireness theorem for arbitrary smooth obstacles is required.

## 5. Passing to a fixed strip, with the cutoff prescribed first

Fix C and p as in (2). Choose a finite β satisfying

    β > max{A+b, ν},     C > b + dβ,      p < 1 − (b−g)/β.                 (9)

This is possible by (2), taking β just below (C−b)/d when d > 0 and large if d = 0. Now choose small a > 0 and B > b sufficiently close to b that

    β > A(1+a) + B,    C(1−a) > B + dβ,    p < 1 − (B−g(1−a))/β.

In case 1 also require B > (1+a)h − σ + a|σ|, possible by continuity. Take 0 < λ < 1 sufficiently close to one that

    p < λ [1 − (B−g(1−a))/β].                                             (10)

For any large real K set m = K^λ. Round (log m)/β down to an integer in case 1, or to a multiple of L in case 2, calling the result T. Then log m = βT + O(1). In case 2 the strict β > ν guarantees the required isolation. In either case we have a center ℓ between (1−a)T and (1+a)T at which (4) holds with T in place of n. By (3) and the first strict inequality after (9),

    |⟨u,ρₘ,ℓ⟩| ≥ (1/2) exp(−BT)                                           (11)

for every sufficiently large K. The sequential form of (3) suffices since any unbounded sequence of failures would give sequences of centers and scales tending to infinity.

For μ in the two trace wedges put y = Im μ. Direct integration and M integrations by parts give, for any fixed positive integer M,

    |∫ exp(iμt) ρₘ,ℓ(t) dt|
        ≤ const_M m^(−1) exp(−y(ℓ−1/m)) (1+|μ|/m)^(−M).                    (12)

Indeed the L¹ norm of the M-th derivative of the bump is m^(M−1) times that of the original derivative. Use the direct bound for |μ| ≤ m. For any count O((1+R)^s) and M > s, the sum of the last power in (12) is O(m^s) by splitting at m and then into dyadic annuli. This also justifies absolute summation.

Take an auxiliary fixed D > C so large that D(1−a) > B + β. We discard the following contributions to (11), each o(exp(−BT)).

* The even-dimensional correction and any fixed bounded portion of the wedges contribute O(1/m), since β > B.
* Depth y > D costs O(m exp(−D(1−a)T)) by the quadratic wedge bound and (12). The harmless factor exp(D/m) comes from the lower endpoint of the support after replacing y by D.
* For C < y ≤ D the **fixed-depth** upper bound in §2 costs only O(m^d exp(−C(1−a)T)). This is where the dimension of two-sided trapping enters. The implicit constant can depend on D, which is independent of K.
* For |Re μ| > K at any remaining depth, sum (12) without the exponential over dyadic annuli starting at modulus K. The quadratic bound gives O_M(m^(−1) K² (m/K)^M). Take M > 2 so large that 2−λ−M(1−λ) < −Bλ/β. This step explains the slack in λ. Smoothness alone would give no power saving in this estimate with m = K.

For the remaining terms discard the bounded portion up to the threshold for g, including |Re μ| < 1. Every remaining y is at least g, and each term is bounded by const m^(−1) exp(−g(1−a)T). There are at most 2N(C,K) terms with multiplicities by §2. Therefore (11) implies

    N(C,K) ≥ const m exp(−(B−g(1−a))T)
           ≥ const K^{λ [1−(B−g(1−a))/β]}.

All lower-bound constants here are positive. Equation (10) gives the claimed power for every large K. For (1), choose C greater than b + d max{A+b, ν, (b−g)/ε}. This completes the proof.

## 6. Limits and comparison

The gain is in the quantifier on K and the smooth family covered. Taking ε to zero while changing C gives no linear estimate at a single depth. No unit-window asymptotic or positive fraction of the predicted fractal count follows. [Dettmann, Open problem 15](https://arxiv.org/pdf/1007.4166) and the [AIM disk formulation](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/017-fractal-weyl-resonances.md) give context. The two versions of the depth quantifier for disks agree by monotonicity.

[Schenck, Theorem 1](https://arxiv.org/pdf/1806.06745) treats a smooth Hamiltonian flow under a separation condition on periods. Its hypotheses are not invoked for reflecting rays. [Petkov, Theorem 1.1](https://arxiv.org/pdf/2602.03610) obtains a sequence under a separation hypothesis on a subset of primitive lengths. Section 4 instead varies smooth obstacles and isolates the repeats of one fixed pair from the moving words. [Petkov on the dynamical poles](https://arxiv.org/pdf/2407.17304) and [criteria for non-entireness](https://arxiv.org/pdf/2501.03818) address the signed series. The scattering count here uses (3) and the even-dimensional wave trace separately. [Three-disk numerics](https://arxiv.org/abs/2308.12783) and [counterexamples for other semiclassical operators](https://arxiv.org/pdf/2512.03773) do not decide this obstacle problem.
