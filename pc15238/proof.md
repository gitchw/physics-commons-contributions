# AI† comparisons for the full spectrum and for joint edge statistics

Sections 1–10 prove a whole-spectrum theorem using Wigner rigidity. Sections 11–14 give an edge comparison under wider entry assumptions, using [Abylkairov’s #8860](https://github.com/OpenRSI-Foundation/physics-commons/issues/8860). Neither argument presumes convergence of the full Gaussian point process.

## 1. Statement and scope

Use total variation dTV(P,Q) = sup over Borel sets B of |P(B) − Q(B)|. Spec denotes the unordered complex spectrum with multiplicity, regarded as a finite counting measure. All random inputs in a matrix construction are independent unless explicitly linked.

Let G be GOE in the convention with independent entries on and above the diagonal, real Gaussian of variance 1/N off the diagonal and 2/N on it, all centered. Write G₀ and G₁ for independent copies. In a real symmetric matrix H use the same standard deviations, with independent standardized entries. Consider

    M = (H + i G₁) / √2,        S = (G₀ + i G₁) / √2.

**Theorem (partial answer to the AI† case of the Hamazaki–Kawabata–Kura–Ueda conjecture).** Suppose that the standardized off-diagonals of H have a fixed common even, strictly positive smooth density f of variance one. Require f(x) ≤ C exp(−c x²) and for each j ≥ 1 require |f⁽ʲ⁾(x)| ≤ Cⱼ (1 + |x|)^(dⱼ) f(x), with finite constants and powers depending on j. Use either standardized normal diagonals or the same standardized law f. Then

    dTV(law(Spec M), law(Spec S)) → 0    if and only if    ∫ x⁴ f(x) dx = 3.     (1)

In the matched case the distance is O(N^(−3/16000)). The sufficient direction also holds for the Gaussian-divisible triangular arrays described in §2. No limiting law is assumed in (1). The necessity is about this strong comparison only.

For the fourth-matched case both empirical probability measures converge weakly in probability to area measure divided by π on the unit disk. Fix z₀ with nonzero real and imaginary parts and either 0 < |z₀| < 1 or |z₀| = 1. Form the point measure

    Σ over λ in Spec M of δ at √N u (λ − z₀),

and likewise for S. Take u = 1 in the bulk and u = conjugate(z₀) at the edge to align the outward normal. The two laws differ by o(1) in total variation. They are tight for vague convergence and have the same limits along every converging subsequence. In particular convergence for one implies convergence for the other to the same process. This comparison does not prove uniqueness or identify the full limiting Gaussian point process.

The class is AI† in the convention of [Kawabata et al.](https://arxiv.org/abs/1812.09133), §II, and [Hamazaki et al.](https://arxiv.org/abs/1904.13082). Here C = I, C times its complex conjugate is I, and M = Mᵀ. The free complex entries have full planar support, zero mean and second nonconjugated moment zero. Their absolute second moments are 1/N and 2/N respectively, the common scale and diagonal convention of the Gaussian symmetric representative. This is exactly the normalization of [Crumpton and Mezzadri](https://arxiv.org/abs/2606.03447), (2.7), divided by √N. No extra fixed conjugation or sign symmetry can hold on this support, as one sees already on complex scalar matrices. Any additional transpose implementer would commute with every symmetric matrix, hence be scalar by testing diagonals and symmetric matrix units. The discriminant is a nonzero polynomial on this space, so there is no degeneracy to divide out.

For a fixed non-Gaussian example take the standardized variable

    X = (B + Z) / √2,   Z standard normal,
    P(B = 0) = 2/3,     P(B = √3) = P(B = −√3) = 1/6.

The second, fourth and sixth moments of X are 1, 3 and 57/4 respectively. The finite mixture of translates of a Gaussian satisfies the derivative bounds by differentiating each summand. Every free off-diagonal entry of M then has a continuous non-Gaussian law with a nondegenerate covariance in both directions. In the Gaussian reference the sixth real standardized moment is 15.

**Reduction.** Conditional on H, diagonalize it by a real orthogonal matrix. In that basis G₁ still has its independent GOE law by invariance, since its density is proportional to exp(−N Tr G₁² / 4). The conditional distribution of Spec M is therefore the same probability kernel of the ordered eigenvalues of H as for the Gaussian input. Total variation contracts under this kernel, and again under every measurable function of the resulting finite spectrum. This step needs no eigenvalue perturbation bound for a nonnormal matrix.

We prove the real-spectrum comparison in §§2–6, its sharp global obstruction in §7 and the location and tightness statements in §§8–9.

## 2. The real comparison and the input on rigidity

Let W be real symmetric with independent entries on and above the diagonal, standardized using the GOE standard deviations. These variables may depend on the entry and N. Assume uniform sub-Gaussian tails and agreement of each variable's first four moments with a standard normal. For a fresh independent GOE G write

    W(t) = exp(−t/2) W + √(1 − exp(−t)) G,      t = N^(−1/8000).
    K = floor(N^(1/1000)),                      ε = 1/10000.

We show that the law of the entire ordered spectrum of W(t) has distance O(N^(−3/16000)) from that of GOE. Longer times follow by the same invariant Gaussian transition. This assertion includes discrete starting laws, with the indicated smoothing. The exponents provide slack and are not optimized.

We use the rigidity theorem of [Erdős, Yau and Yin](https://arxiv.org/abs/1007.4652v7), Theorem 2.2, (2.25). For clarity, the normalization in that result is exact after multiplying each input matrix by √(N/(N+1)). The variance matrix becomes (eeᵀ + I)/(N+1), where e is the vector of ones. Its column sums equal one, its nonprincipal eigenvalues are 1/(N+1), and its entries are at most 2/N. This verifies (A)–(C). Independence, centering and the uniform subexponential bound (2.17) follow from the hypotheses. The same checks apply to every hybrid in an entry replacement and to the marginal at every Gaussian flow time. Undoing this scalar multiplication costs O(1/N) at classical locations.

Let σ be the semicircle probability measure with density √(4 − x²)/(2π) on [−2,2], and let γⱼ be its j/N quantile with γ_N = 2. With probability at least 1 − O_D(N^(−D)) for every fixed D, the ordered eigenvalues aⱼ satisfy

    |aⱼ − γⱼ| ≤ C N^(−2/3 + ε) min(j,N+1−j)^(−1/3).                (2)

In particular the sum of absolute deviations is O(N^ε) and the sum of squares is O(N^(−1+2ε)). The empirical measure differs from σ in Wasserstein distance of order one (W₁) by O(N^(−1+ε)), since the equal-mass quantile discretization costs at most 4/N by summing the lengths of the quantile intervals.

We use (2) simultaneously on a continuous flow interval of length at most one. Each marginal path has the law of the eigenvalues of an Ornstein–Uhlenbeck matrix process, with entry noises of size at most √(2/N). Apply (2) on a mesh of size N^(−10) and take a union bound. With the same overwhelming probability every matrix entry varies by at most N^(−4) within its mesh interval. Indeed the deterministic decay of the mesh value contributes O(N^(−10)) on the event of bounded matrix norm there, and the stochastic convolution is a scaled Brownian motion under the integrating factor with variance clock O(N^(−11)). The reflection bound and a union bound suffice. The matrix norm increment is at most N^(−3), so Weyl's inequality gives (2) throughout. This argument is marginal and allows any coupling of two such paths.

## 3. Coupling the initial smooth statistics

First spend time t/3 on W so its entries have densities, retaining all moment and tail assumptions. Call the resulting matrix A. We couple A to a GOE matrix D. Define the Chebyshev polynomials by Tₖ(cos θ) = cos(kθ) and Uₘ(cos θ) = sin((m+1)θ)/sin θ with continuous endpoint values. Put

    fₖ(x) = (2/k) Tₖ(x/2),       gₖ(x) = fₖ′(x) = Uₖ₋₁(x/2),
    F(A) = (Tr fₖ(A)) for 1 ≤ k ≤ K.

We claim a coupling with probability tending to one of

    max over k ≤ K of |Tr fₖ(A) − Tr fₖ(D)| ≤ 2 K^(−2).             (3)

Here is a growing-dimensional version of the entry replacement argument (for the four-moment method see [Tao and Vu](https://arxiv.org/abs/0906.0510)). Compare the laws of F plus independent centered Gaussian vector noise of covariance K^(−6) I. For any indicator on this vector space its Gaussian convolution b has rth derivative in directions v₁,…,vᵣ bounded by Cᵣ K^(3r) times the product of their Euclidean norms, for r ≤ 5. Differentiate the Gaussian density in their span, which has dimension at most r, and use its integrable derivatives.

In a single replacement write the matrix as L + sV with the entry removed in L, the independent standardized variable s and a symmetric direction V of rank at most two and norm at most √(2/N). With overwhelming probability in L we have ‖L‖ ≤ 2 + K^(−2). This follows by restoring the original entry, applying (2) and using the tail bound on that entry. For |s| ≤ N^(1/10) all these spectra lie in [−2 − 2/K², 2 + 2/K²]. Integrate the resolvent around the rectangle with real endpoints ±(2 + 4/K²) and imaginary endpoints ±4/K². On it the resolvent norm is at most K², and |fₖ| ≤ C uniformly. Indeed for z = w + 1/w with |w| ≥ 1 the distance sum to ±2 equals 2(|w| + 1/|w|) ≤ 4 + O(K^(−2)), hence |w| ≤ 1 + C/K. Now use 2Tₖ(z/2) = wᵏ + w^(−k).

For 1 ≤ r ≤ 5 the rth derivative of the trace has r insertions of V and r+1 resolvents under the contour integral. Its trace costs rank at most two times the operator norm. Thus

    ‖(d/ds)ʳ F(L + sV)‖₂ ≤ Cᵣ N^(−r/2) K^(2r+3).

By the chain rule the fifth derivative of b composed with F is bounded by C N^(−5/2) K^40. A term with m vector derivatives costs at most K^(10+3m+3m), m ≤ 5. Conditional Taylor expansion through order four at zero cancels between the entry laws. On the excluded tail of s the bounded function and all Taylor terms have negligible integrals, since the coefficients at zero are polynomially bounded on good L. Bad L costs only its probability. Summing over at most N² entries bounds the smoothed variation distance by O(N^(−1/2) K^40) + o(1).

Couple the smoothed vectors to equality with probability 1 − o(1) by their common density part, and sample each original matrix and its vector noise conditionally on its own smoothed vector. These conditional laws exist on finite-dimensional Euclidean spaces. Each noise has expected squared norm K^(−5), so with probability 1 − o(1) both norms are at most K^(−2). This proves (3) with exact marginal matrix laws.

## 4. Propagation under synchronous Dyson motion

Use the middle interval 0 ≤ s ≤ t/3. Start x and y at the ordered spectra of the coupled A and D and use the same independent standard Brownian motions Bᵢ for both, independent of their starting pair. Each satisfies

    dxᵢ = √(2/N) dBᵢ + [(1/N) Σ_{j≠i} 1/(xᵢ−xⱼ) − xᵢ/2] ds.      (4)

This is the standard synchronous Dyson coupling used, for example, by [Bourgade](https://arxiv.org/abs/1812.10376) and [Landon and Xian](https://arxiv.org/abs/2509.14192). We give the estimate needed here directly.

For the normalization and existence in (4), apply second-order perturbation of a simple eigenvalue to the matrix Ornstein–Uhlenbeck (OU) process. In the instantaneous eigenbasis its infinitesimal noise is still GOE noise. The linear term is the diagonal noise, and the second-order term is the sum of squared off-diagonal noises divided by the corresponding gaps, giving (4). The diagonal martingales after rescaling have identity bracket, hence are Brownian. Initial simplicity follows from the densities. The coefficients are locally Lipschitz in the ordered chamber. There is no explosion since the drift of Σ xᵢ² is N+1 − Σ xᵢ², giving the stopped norm bound. For noncollision apply Itô to Σ_{i<j} log(xⱼ−xᵢ). The singular drift cancels since the sum of cross terms 1/[(xᵢ−xⱼ)(xᵢ−xₗ)] vanishes on each distinct triple after cyclic summation. What remains is a continuous local martingale and drift −N(N−1)/4. On a bounded path with a finite maximal time, this martingale is bounded above up to that time. Its bracket cannot diverge by Brownian time change, so it has a finite limit. Thus the log product stays bounded below and all gaps stay positive, contradicting any finite exit. Equivalently one may first localize to bounded norm and positive gaps. These arguments give global strong solutions and identify the marginal path laws used in §2.

For any polynomial f write g = f′, Q(x,y) = (g(x)−g(y))/(x−y) with diagonal value g′(x). Let μ be the empirical probability measure of x and ν = μ − σ. The drift of Σ f(xᵢ) is

    (N/2) ∬ Q dμ dμ − (N/2) ∫ xg dμ + (1/2) ∫ g′ dμ.             (5)

This follows by symmetrizing the double sum in (4) and subtracting its diagonal. For f = fₖ, the coefficient of Nν from the first two terms is

    ∫ Q(x,y) dσ(y) − xgₖ(x)/2 = −Tₖ(x/2) = −(k/2) fₖ(x).         (6)

In fact ∫ Q dσ = Uₖ₋₂(x/2) with U₋₁ = 0. The identity follows inductively from Uₘ₊₁(x/2) = xUₘ(x/2) − Uₘ₋₁(x/2) and the zero semicircle integral of Uₘ(x/2) for m ≥ 1. Orthogonality follows by x = 2 cos θ.

On the interval containing both rigid spectra and [−2,2], the derivatives of fₖ through order four are bounded by C K^(2r) at order r by the same rectangle and Cauchy's estimate. In particular ‖∂₁∂₂Q‖∞ ≤ C K⁸ by integrating g′ on a line segment. Applying the difference of measures twice, or integrating a rectangular increment under two copies of a transport coupling, gives

    |∬ Q dν dν| ≤ C K⁸ W₁(μ,σ)².

The error from replacing μ by σ in the last term of (5) is at most C K⁶ W₁(μ,σ). Subtract (5) for the two spectra, so all constant terms cancel. With Dₖ = Σ [fₖ(xᵢ) − fₖ(yᵢ)] we obtain

    dDₖ = −(k/2) Dₖ ds + Rₖ ds + dLₖ,
    |Rₖ| ≤ C K⁸ N^(−1+2ε),
    d⟨Lₖ⟩/ds = (2/N) Σ [gₖ(xᵢ) − gₖ(yᵢ)]² ≤ C K⁸ N^(−2+2ε).     (7)

For the bracket use the common noises and (2). Stop the martingales at the first failure of the rigidity bounds, which has negligible probability by §2. The probability that at least one absolute maximum exceeds K^(−2) is at most C K^13 N^(−2+2ε) by the maximal inequality and a union bound. The exponentially damped stochastic convolution in (7) costs at most twice the running maximum by integration by parts. The drift error is o(K^(−2)). Together with (3) this gives, uniformly in time and k with probability 1 − o(1),

    |Dₖ| ≤ 5 K^(−2).

Write vᵢ = N(xᵢ − yᵢ). Taylor expansion about γᵢ with sum of squared deviations as in (2) now yields

    |(1/N) Σ vᵢ Uₘ(γᵢ/2)| ≤ 6 K^(−2)   for 0 ≤ m < K.           (8)

The error in replacing the difference of traces by this linear expression is O(K⁴ N^(−1+2ε)).

## 5. Dissipation up to both ends and conversion to total variation

Set h = K^(−1/2). Fix a smooth function ψ supported in [−1,1], between zero and one and equal to one on [−1/2,1/2]. Define wᵢⱼ = ψ((γⱼ − γᵢ)/h) and mᵢ = (1/N) Σⱼ wᵢⱼ. Uniformly in i,

    mᵢ ≥ c h^(3/2),              |(1/N) Σⱼ wᵢⱼ vⱼ| ≤ C/K.        (9)

For the lower bound, even a one-sided interval going inward from an endpoint has semicircle mass of order h^(3/2). More explicitly one may move from γᵢ toward the center by between h/4 and h/2 to obtain density at least c√h for small h, allowing the interval to cross zero. The quantile count loses at most two points.

For the second bound expand b(x) = ψ((x−γᵢ)/h) in the orthonormal basis Uₘ(x/2) under σ. Each coefficient has magnitude at most one. The coefficient is the sine coefficient of b(2 cos θ) sin θ at frequency m+1. This is a smooth odd periodic function with tenth derivative O(h^(−10)). Integrating by parts ten times gives coefficient bound C h^(−10)(m+1)^(−10). Since |Uₘ| ≤ m+1 on [−1,1], truncation just before m = K costs O(h^(−10) K^(−8)) = O(K^(−3)) uniformly, including endpoints by continuity. The series represents b by completeness of the sine series. Use (8) for the retained terms and (1/N) Σ |vⱼ| ≤ C N^ε for the error, proving (9).

The common noises cancel pathwise. Let E = (1/N) Σ vᵢ². Direct subtraction of (4) gives

    E′ = −E − (1/N²) Σ_{i≠j} (vᵢ−vⱼ)² / [(xᵢ−xⱼ)(yᵢ−yⱼ)].       (10)

The denominators are positive and bounded above by C h² whenever wᵢⱼ is nonzero and i ≠ j, by (2). For each i apply Jensen with weights wᵢⱼ/(N mᵢ). Their average of vⱼ has absolute value at most C K^(−1/4) by (9). Thus the weighted average of (vᵢ − vⱼ)² is at least vᵢ²/2 − C K^(−1/2). To use the lower bound on mᵢ, first factor out c h^(3/2) from each nonnegative average's prefactor. It follows that

    E′ ≤ −c h^(−1/2) E + C h^(−1/2) K^(−1/2).

By (2), E(0) ≤ C N^(2ε). Since t h^(−1/2) is of order K^(1/8), integration gives E(t/3) ≤ C K^(−1/2) with probability 1 − o(1).

For the remaining time r = t/3 condition on the two spectra at the end of this coupling. The transition from x is the ordered spectrum of

    exp(−r/2) diag(x) + √(1 − exp(−r)) G,

and similarly for y. Only the diagonal means differ in these two Gaussian matrix laws. Their squared standardized distance is

    exp(−r) N Σ (xᵢ − yᵢ)² / [2(1 − exp(−r))] = E / [2(exp(r) − 1)].

On the good event this is O(K^(−3/8)). Total variation of the Gaussian pair is at most a constant times its square root, by projecting onto the whitened mean difference. Taking spectra can only decrease it. Average over the coupling, bounding the cost on its exceptional event by one. Concatenation of the three intervals gives the asserted comparison of W(t) to the stationary GOE. In this step the last smoothing turns the energy estimate into a comparison of distributions.

For the rate, the bad rigidity and entry-tail events can be taken O(N^(−10)) after all unions. In §3 the replacement costs O(N^(−1/2)K^40) plus such errors, and the two noise norm exceptions cost O(K^(−1)) by Markov. Section 4 adds O(K^13 N^(−2+2ε)). These terms are smaller than the final O(K^(−3/16)) Gaussian shift bound, giving O(N^(−3/16000)).

## 6. From Gaussian smoothing to a fixed density

We adapt the reverse heat flow method reviewed by [Erdős](https://arxiv.org/abs/1004.0861), §1.6.3, making the first four moments exact. Work in Lebesgue densities, with OU forward operator A p = (p″ + (xp)′)/2 and transition Pₛ sending X to exp(−s/2)X + √(1−exp(−s)) Z. Here Z is standard normal. Set b = 32000 and

    q = Σ_{j=0}^{b−1} (−t)ʲ Aʲ f / j!.

Every Aʲ f used here is bounded in absolute value by a polynomial in 1+|x| times f, so all integrations by parts are justified. For polynomials of degree at most four the adjoint (p″ − xp′)/2 preserves that space, and the standard normal is stationary. Consequently q has the same first four moments and mass as f when f is fourth-matched and even. Differentiating Pₛ applied to the truncated sum with s in place of t leaves only Pₛ Aᵇ f times (−s)^(b−1)/(b−1)!. This differentiation follows from the Gaussian transition by integration by parts for the smooth rapidly decaying terms. By L¹ contraction,

    ‖Pₜ q − f‖₁ ≤ tᵇ ‖Aᵇ f‖₁ / b! = O(N^(−4)).

To enforce positivity, use q on |x| ≤ log N and f outside. On that interval q/f differs from one by o(1), because the finite polynomial bounds there cost only fixed powers of log N against t. All five moment errors, including the mass error, are smaller than every inverse power of N by the Gaussian tail. Correct them by adding a linear combination of xʲ χ(x), 0 ≤ j ≤ 4, for a fixed nonnegative smooth χ supported inside [−1,1] and positive on an open subinterval. Its moment Gram matrix is positive definite by integrating squares of nonzero polynomials. The five coefficients are superpolynomially small, and f has a positive minimum there. The corrected density p_N is nonnegative, uniformly sub-Gaussian, exactly matched and satisfies ‖Pₜ p_N − f‖₁ = O(N^(−4)).

Use p_N independently wherever the standardized law f is required and keep standard normal inputs for any Gaussian diagonals. The product law after time t differs from that of H by O(N^(−2)) in total variation, by the sum of the entry costs. Sections 2–5 and the reduction in §1 prove sufficiency in (1).

## 7. A sharp boundary for the stronger comparison

Set m₄ = ∫ x⁴ f(x) dx. The spectral statistic

    Re Σ λ² = (Tr H² − Tr G₁²)/2

is measurable from the full spectrum of M. Both real traces have expectation N+1. In the centered Tr H², the off-diagonal terms are (2/N)(Xᵢⱼ² − 1) over i < j, with independent standardized variables Xᵢⱼ of density f. Their variance sum tends to 2(m₄−1), and the centered diagonal contribution has variance O(1/N). For G₁ the limiting trace variance is 4. By the ordinary independent-sum central limit theorem and independence of the two parts, Re Σ λ² converges to a centered normal of variance (m₄+1)/2. For S that variance is 2. If m₄ differs from 3, even the probabilities of |Re Σ λ²| ≤ 1 have different limits. This proves necessity.

For example B equally likely ±1 in the mixture of §1 gives m₄ = 5/2. This failure of whole-spectrum total variation says nothing adverse about fixed-window universality. With *no* real smoothing and a discrete real input, the real part of Tr M has discrete law and already forces distance one from the Gaussian spectrum. Neither observation is a counterexample to PC-15238.

## 8. Gaussian reference scales and local tightness

We detail these checks to separate a mean density from convergence of random measures. The Gaussian one-point density is prior work of [Akemann, Fyodorov and Savin](https://arxiv.org/abs/2511.21643), (9), with a change of scale, also [Crumpton and Mezzadri](https://arxiv.org/abs/2606.03447), (2.7)–(2.11). We derive a positive sum useful for uniform bounds. Let X = √N S. Its independent upper-triangular complex Gaussian entries have absolute second moments one off the diagonal and two on it. The law is invariant under unitary congruence since its density is proportional to exp(−Tr XXᴴ/2) on the symmetric space, with the superscript H denoting conjugate transpose.

Let ρ_N(z) denote the unnormalized mean number per unit area for X. Put a = |z|², let L be Poisson of mean a, and independently let q have the beta law with parameters 1 and (N−1)/2. For N ≥ 2,

    ρ_N(z) = (1/(2π)) E [ q exp(aq/2) (N−L)₊ (1 − (1−q)L/(N−1)) ].   (11)

Here the positive part cuts off before the last factor could become negative.

**Derivation.** Count normalized eigenlines v in complex projective space, with probability measure induced by the uniform complex unit sphere. Let V be an orthonormal frame for the Hermitian perpendicular space of v. The incidence equation Xv = zv gives the mean density by averaging

    [π^(N−1)/(N−1)!] p_{Xv}(zv)
        × E[ |det(Vᴴ (X−zI) V)|² given Xv = zv ]

over v. To see the area factor and Jacobian, in tangent complex coordinates the derivative of Xv − zv in the line and eigenvalue variables at a zero has columns (X−zI)V and −v, up to a phase derivative killed by X−zI. The real Jacobian is the squared modulus of the displayed minor. The projective tangent volume totals the unit sphere area divided by 2π, namely π^(N−1)/(N−1)!. More explicitly, in each chart choose N complex linear matrix coordinates mapping invertibly to Xv at the center, possible since symmetric matrices map v onto the whole space. On a smaller chart solve for these coordinates at a zero, keeping the remaining coordinates free. The ordinary change of variables with multiplicity has Jacobian given by the above squared minor divided by the squared determinant of that linear map at v. Integrating the free coordinates then gives the density times conditional expectation. Sum with a partition of unity. Simple spectra have full measure, and the minor is invertible at their eigenlines.

Up to phase and a real orthogonal change take v = (c,id,0,…) with c,d real nonnegative, c²+d² = 1, c ≥ d. This follows by making vᵀv real nonnegative. Write δ = c²−d² and τ = 2cd. Use the unitary basis U with first columns v and (id,c,0,…) and the remaining coordinate vectors. In Uᵀ X U the imposed column is z(δ,iτ,0,…) and the complementary symmetric Gaussian matrix Z is independent. Thus p_{Xv}(zv) = exp(−a+aδ²/2)/(2πᴺ). The lower block of Uᴴ X U is obtained by multiplying Uᵀ X U on the left by (UᵀU)ᴴ, whose first two rows contain the block with diagonal δ and off-diagonal −iτ. After subtracting zI the minor determinant is

    δ det(Z − diag(δz,z,…,z)).

Set q = δ². For a uniform line q = |vᵀv|² has the stated beta law. One direct verification uses a vector g of independent standard circular complex Gaussians. Expand E exp(s Σ gⱼ² + s Σ conjugate(gⱼ)²) = (1−4s²)^(−N/2) for real |s| < 1/2 by the real Gaussian integral. Circular invariance leaves only equal powers. Comparing coefficients and dividing by E‖g‖^(4k) = N(N+1)…(N+2k−1) gives E qᵏ = k! / [((N+1)/2)…((N+1)/2 + k−1)]. These determine the law on [0,1].

For an m by m matrix of the type Z, E|det Z|² = (m+1)!. Indeed an undirected edge monomial of a permutation in the determinant survives against exactly the permutations reversing any subset of its cycles of length at least three. They have the same sign. Each such cycle contributes a factor two, as does each loop by diagonal variance and each two-cycle by the complex fourth moment. Summing 2 to the number of cycles over permutations gives (m+1)! by inserting successive labels. Distinct principal minors are orthogonal in this second moment since the vertices of a monomial determine their index set. Consequently

    Aₘ = E |det(Z − zI)|² = m! Σ_{l=0}^m (m+1−l) aˡ/l!.

Changing just the first shift to δz subtracts (1−q) a Aₘ₋₁ from Aₘ by separating the monomials using that shift. Substitution with m = N−1 gives (11).

**Bounds.** In any compact bulk range a/N ≤ 1−c with c > 0, the beta density times exp(aq/2) is at most C N exp(−cNq/4) for large N. The Poisson factor after the exponential in (11) is at most N, so ρ_N is uniformly bounded. For a/N → r² < 1, substituting p = Nq gives the limit 1/π. Indeed the rescaled beta density tends to exp(−p/2)/2, L/N tends in probability to r² and the Poisson factor divided by N tends to (1−r²)². The integrable majorant is C p exp(−cp/4), and the limiting integral before 1/(2π) is 2.

If |a−N| ≤ C√N, the Poisson expectation at fixed q is bounded by

    E[(N−L)²]/(N−1) + q E|N−L| ≤ C′(1+q√N).

Use log(1−q) ≤ −q−q²/2 to bound the tilted beta density by C′N exp(C′√N q − c′N q²) for all sufficiently large N. Integrating with p = √N q gives a uniform bound on ρ_N in this edge strip too. Hence every fixed compact set in the local coordinates of §1 has bounded mean count for S. The area change from X to local coordinates is one. Markov's inequality on an exhaustion by disks yields tightness of the random counting measures for the vague topology, since uniform count bounds on all those disks give relative compactness by diagonal extraction. Total variation transfers tightness to M without assuming uniform integrability for M. Contraction under deterministic observation maps proves the subsequence assertions in §1.

## 9. The macroscopic disk in probability

The mean empirical probability measure of S has density ρ_N(√N z). Its bulk limit in §8 gives convergence in L¹ to the unit disk density by integrating the minimum of the two densities on the disk and using mass one. We give a concentration argument for completeness.

Fix z in a bounded set and let sⱼ be the singular values of Y = S − zI. For 2 ≤ k < N delete the last k rows. The resulting rectangular matrix has full row rank almost surely. The sum of its inverse squared singular values equals the sum of inverse squared distances of each row to the span of the other rows, by taking the trace of the inverse row Gram matrix and using Schur complements. For row i, dropping column i can only decrease the distance. The shortened row is independent of the other retained rows with that column dropped. Its entries are independent circular Gaussians of variance 1/N. This deletion removes precisely the transpose copies. The perpendicular dimension is at least k. The conditional expected inverse squared projected norm is at most N/(k−1), by integrating the Laplace transform bounded by (1+u/N)^(−k) for u ≥ 0 (a shift only decreases this transform). Row interlacing therefore gives

    E #{j with sⱼ ≤ η} ≤ k + η² N²/(k−1).

Also, for each real unit vector e, orthogonal invariance and the Schur complement on the first diagonal entry give

    P(|eᵀ Y⁻¹ e| > R) ≤ C N/R².

Indeed conditional on the minor and the off-diagonal row the reciprocal is a shifted complex Gaussian of variance 2/N. Apply the bound to all coordinate vectors and their normalized pair sums. Since Y⁻¹ is symmetric, polarization bounds each entry by twice the maximum of these quadratic forms. The operator norm is at most N times the maximum entry modulus. Thus P(min sⱼ < u) ≤ C N⁵ u².

Let η = N^(−1/4) and k = ceil(Nη). Clip log s to [log η, log N]. The expected absolute change in (1/N) Σ log sⱼ is o(1) uniformly for bounded z. Below η integrate the expected fractional count with measure du/u. From N^(−4) to η it is bounded by O(η log N) after integration, and below N^(−4) the minimum estimate gives O(N^(−3)). Above N use log(s/N) ≤ s²/N² and E Tr YYᴴ/N = O(1).

Group the independent upper triangle by row. Replacing one group changes Y by rank at most two, moving the singular-value count function by at most two by the min-max principle. The clipped average then changes by O((log N)/N). The bounded differences variance estimate gives variance O((log N)²/N). Thus the unclipped average differs from its mean by o(1) in L¹ uniformly on compact z sets. It equals (1/N) log|det(S−zI)|. Against the Laplacian of a smooth compactly supported test function divided by 2π this potential integrates to the empirical integral of the test, by the distributional Laplacian of log distance. The estimates justify expectation and integration. This proves vague convergence in probability to the disk law, hence weak convergence in probability since the latter has mass one. Equation (1) transfers it in the matched case.

## 10. What the comparison covers

For example, z₀ = (1+i)/3 is in the bulk and z₀ = (1+i)/√2 is a smooth boundary point, both away from the excluded axes. The natural bulk spacing scale is N^(−1/2) up to a common constant from the area density. At the unit circle the same length is used, with normal and tangent kept distinct. Whole-spectrum variation controls every finite-N spectral event under the same unfolding or selection rule. For example choose the eigenvalue nearest a fixed allowed z₀, break ties lexicographically, and report its nearest distance times √N and the complex ratio of the displacements to its first two neighbors. For N ≥ 3 these laws agree up to o(1) in total variation, as do their joint laws with local counts and holes. This choice of a reference eigenvalue is different from Palm conditioning on a point of zero probability. No conditioning on vanishing-probability events, convergence of unbounded correlation moments, or convergence of the Gaussian process along the full sequence is asserted. Other symmetry classes and general entry laws in AI† remain open here.

## 11. A second result at the edge using Abylkairov's estimates

This part has wider entry hypotheses and a different conclusion. It uses Y. Sultan Abylkairov's accepted [PC-15239 submission #8860](https://github.com/OpenRSI-Foundation/physics-commons/issues/8860), specifically [the fixed proof at a2681a0](https://github.com/sultan11th/physics-commons-research/blob/a2681a084971a3df83549c9386a432f54320f337/pc-15239/proof.md). Theorem 1 there compares **expectations** of single linear statistics. We use two intermediate estimates and extend the comparison in its §8 to nonlinear functions of several statistics. The proof of (1) above is independent of these inputs.

**Edge theorem.** Let X = Xᵀ have independent centered complex entries on and above the diagonal. The entries strictly above it have a common law with E|Xₐᵦ|² = 1/N and E Xₐᵦ² = 0. Use a common diagonal law with E|Xₐₐ|² = O(1/N). Every absolute moment of each √N-scaled law is bounded uniformly in N. The laws can vary with N. Fix finitely many unit complex numbers uⱼ off the axes, real functions fⱼ of class C² with compact support on the plane, and write

    fⱼ,N(z) = fⱼ(√N (conjugate(uⱼ) z − 1)),
    Tⱼ(X) = Σ over λ in Spec X of fⱼ,N(λ).

With S as in §1, for every bounded real Φ with bounded continuous derivatives through order five and every ξ > 0,

    |E Φ(T(X)) − E Φ(T(S))| ≤ C N^(−1/16+ξ).                        (12)

The constant depends on the moment bounds, tests, their number, Φ and ξ. The comparison is uniform in the centers. There is no separation requirement. In particular the joint edge point processes in the displayed coordinates are tight and have identical subsequential limits along the same indices. This allows discrete variables, for instance independent equiprobable signs in the real and imaginary parts divided by √(2N). No whole-spectrum total variation is inferred under these wider hypotheses.

The comparison uses the transpose constraint X = Xᵀ with C = I and the same unit-circle coordinates for both laws. For the sign example even with the same distribution on the diagonal, the free-entry support differences span the complex symmetric space over the reals, excluding another fixed sign or conjugation constraint as in §1. All eigenvalues are counted with algebraic multiplicity. There is no symmetry-enforced doubling. For applications requiring a common nonzero variance scale one can take diagonal variance between two fixed positive multiples of 1/N throughout. For the macroscopic interpretation §14 proves the disk law under an additional diagonal density condition, allowing discrete off-diagonals. For discrete diagonals (12) still holds at these coordinates. We do not need or claim a general macroscopic theorem for those inputs.

**Inputs and their scope.** Use the notation

    Y = X − zI,    H = [[0,Y],[Yᴴ,0]],    R = (H − iηI)⁻¹,
    hη = log det(YᴴY + η²I),              η = N^(−13/16),
    P(z) = −[[0,zI],[conjugate(z) I,0]] / |z|²,    ψ = N^(−3/16).

Write A ≺ b if for every α,D > 0 the probability of |A| > N^α b is O(N^(−D)). In what follows we use the following two estimates as quoted results from the pinned proof. The edge theorem depends on their validity.

1. Corollary 4.2(b) gives |vᴴ(R−P)w| ≺ ψ for deterministic unit vectors v,w on each test support. Indeed the support has ||z|−1| ≤ C/√N and N^(−2) ≤ η ≤ N^(−3/4). Its bound is N^(−1/4) + 1/(Nη) ≤ 2ψ. The larger fixed strip parameter there may be chosen to contain every test window. We need only coordinate vectors and normalized constant vectors on each block. Polynomial-size unions and a fine mesh in z are valid by ‖R‖ ≤ 1/η and the resolvent identity.
2. Proposition 7.1 gives ∫ |Δ fⱼ,N| E(hη−h₀) d²z ≤ C N^(−1/16+ξ). Here h₀ = 2 log|det Y| and the difference is nonnegative almost everywhere, even for discrete matrices. The regularizer is precisely N^(−3/4−1/16) as there.

For the first input also use X(s) = √(1−s) X + √s S for independent X,S and each fixed s in [0,1]. Independence of the free entries, their two common laws, transpose symmetry and centering are preserved. The off-diagonal absolute variance stays 1/N and the nonconjugated moment stays zero. The diagonal parameters N E|X(s)ₐₐ|² and N E X(s)ₐₐ² are bounded with the absolute value of the latter at most the former. The moment bounds follow by the triangle inequality uniformly in s. These are the hypotheses in §0 of the pinned proof, including for S with diagonal parameters 2 and 0. We use uniform estimates at each fixed s, never a common event over a continuum of s. The second input is needed only at s = 0 and 1.

## 12. Comparing nonlinear observables

Define Bⱼ(X) = (1/(4π)) ∫ Δ fⱼ,N(z) hη(z) d²z. The formula with h₀ gives Tⱼ by the distributional Laplacian. The second input and bounded first derivatives of Φ justify replacing T by B at both ends at the cost in (12). The measures Δ fⱼ,N d²z have uniformly bounded variation and total mass zero. Write F(X) = Φ(B(X)).

For each independent entry differentiate in its two real components. A derivative of order k ≥ 1 of hη is a signed sum of traces of k resolvents alternating with k fixed derivative matrices of H, by hη = log|det(H−iηI)|. The sign of the real determinant is constant. Each derivative matrix has at most four nonzero entries of modulus one. For an off-diagonal variable (a,b), each such entry connects a label in {a,a+N} to one in {b,b+N}. Hence each term from k derivatives of F in this variable is a bounded derivative of Φ evaluated at B, times a product of integrals of cyclic products with **k resolvent entries in total**. Each cycle corresponds to one differentiated Bⱼ and has its own spectral argument. At the undeleted matrix the derivative of Φ is the same for every (a,b) for a fixed term.

Here are the entry expansion details, following the interpolation in #8860 §8. For a multi-index α on the two real components write μ_α(s) = E x(s)^α for the pair of real coordinates x(s) of the current entry. For 2 ≤ |α| ≤ 4 its derivative is O(N^(−|α|/2)). In the polynomial expansion in √s and √(1−s), terms of degree one in either input vanish by centering. Off the diagonal all degree-two derivatives vanish by the isotropic covariance. Use the chain rule in s and Taylor-expand the coordinate gradients in this entry through degree three about the deleted value zero. Independence of the entry from the rest gives the coefficient μ′_α(s)/α! for the expected deleted derivative of order |α|. The first moments vanish. Restore the full entry for degree three through first order, whose linear part has zero expectation. For degree four or diagonal degree two use the zeroth-order approximation.

To bound the errors, all entry derivatives of F through order five are ≺ 1 on each deletion segment. At the true matrix this follows from input 1 and the trace expansions. On the segment use R′ = R − R(H′−H)R′ entrywise. The correction costs at most four times the modulus of the single changed variable times the maximum entry moduli of R and R′. This coefficient of the latter maximum is o(1) with overwhelming probability by all moment bounds. Exceptional events cost arbitrarily little in expectations by the deterministic polynomial bound from 1/η, bounded derivatives and Hölder. With d(s) = s^(−1/2) + (1−s)^(−1/2), the Taylor remainder per entry costs O(N^(−5/2+ξ) d(s)) from E|ẋ(s)| |x(s)|⁴ times the derivative bound (using Hölder). Restoring degrees three and four costs O(N^(−5/2+ξ)) each and restoring diagonal degree two costs O(N^(−3/2+ξ)). Differentiation inside the expectation on 0 < s < 1 is justified by the same deterministic polynomial bounds and finite input moments. Thus

    d E F(X(s))/ds
      = Σ_{a≤b} Σ_{2≤|α|≤4} [μ′_α(s)/α!] E ∂ₐᵦ^α F(X(s))
        + O(N^(−1/2+ξ) d(s)).                                          (13)

Moments in (13) refer to the corresponding diagonal or off-diagonal law. The common off-diagonal law is important because we sum derivatives before taking absolute values.

**Fourth order and diagonal terms.** All diagonal orders above two together cost O(N^(−1/2+ξ)). At off-diagonal order four and diagonal order two the summed absolute coefficient weights are bounded. Replace every R entry by its P entry, with error ≺ ψ in each derivative term by input 1. In the resulting product each differentiated Bⱼ contains an integral of a smooth product of P entries against Δ fⱼ,N. These products have uniformly bounded derivatives near the circle. By zero total mass and window diameter O(N^(−1/2)) each such integral is O(N^(−1/2)). This bound holds with the random derivative of Φ left untouched.

**Third order off the diagonal, including split derivatives.** Expand a fixed ordered derivative pattern, summing over a ≠ b and dividing by two by symmetry of the entry direction. Among the six ends of the three R factors, three carry label a and three label b, ignoring block offsets. Each derivative matrix supplies one of each regardless of how the cycles split. Thus the number of R factors with different labels at their ends is either three or one. This includes all partitions 3, 2+1 and 1+1+1 of the derivatives, the last two arising from the nonlinear test.

A different-label entry is ≺ ψ since the corresponding P entry vanishes. Three such entries cost ≺ N² ψ³ before the moment coefficient. In the one-factor case, up to exchanging a,b, the product is

    R_{a′ b′}(z₁) [c₂ + Aₐ(z₂)] [c₃ + Dᵦ(z₃)].

Primes indicate fixed block offsets. The other two entries are same-label, one at each label. Here c₂,c₃ are bounded P entries independent of the labels and Aₐ,Dᵦ ≺ ψ. Spectral arguments may coincide. For the mixed matrix entries, sums over b ≠ a in a fixed row and over a ≠ b in a fixed column are ≺ 1 + √N ψ, by input 1 against a block constant unit vector and subtracting the omitted entry. The complete off-diagonal sum is ≺ N by testing two such vectors and subtracting the diagonal. Consequently the term with two constants costs ≺ N, one residual costs ≺ Nψ(1+√N ψ), and two residuals cost ≺ N²ψ³. These bounds work before integrating the spectral arguments and multiplying by the common bounded derivative of Φ. They require no independence across the different windows.

Multiplying by O(N^(−3/2)) bounds this contribution in expectation by

    C N^ξ [N^(−1/2) + ψ² + √N ψ³] ≤ C′ N^(−1/16+ξ).

Here and above the arbitrarily small losses in ≺ can be divided among the finitely many factors. Expectations follow using the deterministic polynomial bounds. Integrate (13) over s, using integrability of d and continuity at the endpoints. This proves (12).

## 13. Joint point processes at the edge

For nonnegative smooth compactly supported tests use Φ equal to exp(−Σ xⱼ) on the nonnegative orthant, smoothly extended with bounded derivatives of all orders, for example by multiplying each scalar exponential by a smooth cutoff vanishing below −2 and equal to one above −1. This gives comparison of joint Laplace functionals. For tightness take a nonnegative smooth function equal to one on a chosen disk in each window. The corresponding integral for S has bounded mean by §8. A smooth bounded cutoff of the integral, zero below R and one above 2R, gives via (12) a limsup probability of a count greater than 2R bounded by C/R. First take N to infinity for fixed R. Finite initial segments cause no problem for tightness. Use increasing disks as in §8 and the finite product topology.

Every pair of subsequential process limits along the same indices has identical joint Laplace functionals on nonnegative smooth compactly supported tests. These determine the law by taking nonnegative linear combinations, using uniqueness of the multivariate Laplace transform and a countable separating family of such tests for locally finite measures. Tightness then gives convergence along every subsequence on which the reference converges. This argument compares the joint distributions of local measures, without assuming bounds on higher factorial moments or proving independence between windows.

## 14. Disk law for the edge family with a regular diagonal

Here we give a sufficient macroscopic check independent of #8860. Assume additionally that √N Xₐₐ has a planar density bounded by a constant uniformly in N. This includes Gaussian diagonals and arbitrary admissible discrete off-diagonals. We prove the unit disk law in probability, using the notation Y and sⱼ of §9 with X in place of S.

First the bound P(min sⱼ < u) ≤ C N⁵ u² persists. Principal minors are invertible almost surely for fixed z, since the determinant as a polynomial of the independent diagonals has a nonzero top monomial. A single inverse diagonal entry has tail at most C N/R² at level R by the same Schur argument. For an inverse off-diagonal condition on everything except the two corresponding diagonals and use the two-coordinate Schur complement. Its diagonal entries p,q are independent shifts of the diagonal variables with densities at most C N and its off-diagonal b is fixed. The inverse entry is −b/(pq−b²). When |p| ≥ |b|/2 and b ≠ 0, exceeding R requires q in a disk of radius 2/R given p. The case with p,q switched is identical. If both are smaller, the modulus is at most 4/(3|b|), so exceeding R implies |p| < 2/(3R). For b = 0 the entry vanishes. A union bound and the matrix norm estimate of §9 prove the claim.

For 2 ≤ k < N again delete k rows and shorten each candidate row i by deleting column i for the distance estimate. Given the other shortened rows, let P be the orthogonal projection onto their perpendicular space, of rank d ≥ k. For the shortened row r, E‖Pr‖² = d/N and Var(‖Pr‖²) ≤ C d/N² conditionally. Indeed expand the quadratic form in the independent centered entries. The diagonal variance sum is bounded by C Σ |Pⱼⱼ|²/N². In the off-diagonal second moment only identical or reversed index pairs can remain, giving at most C Σ |Pᵢⱼ|²/N², and the diagonal and off-diagonal sums have zero covariance. The shift −z is removed with column i. Chebyshev gives expected number of rows with projected norm squared below k/(2N) at most C N/k. Delete these bad rows too. The remaining distances in the unshortened matrix can only increase relative to the lower bounds. The inverse Gram argument and row interlacing from §9 thus yield

    E #{j with sⱼ ≤ a} ≤ k + C N/k + 2a² N²/k.

Take a = N^(−1/20), k = ceil(Na). The expected fraction below a is O(a). For η = a², the potential hη/(2N) differs from the unregularized potential by o(1) in L¹ uniformly on compact z sets. Above a the difference per singular value is at most η²/(2a²). Below a use log(√(s²+η²)/s) ≤ log(2a/s) and integrate the fractional count as in §9, splitting at N^(−4). The same estimates hold for S.

Finally compare the expected regularized potentials for X and S by replacing one independent complex entry at a time. A directional derivative of order j = 1,2,3 of hη/(2N) in a unit real direction of an unscaled matrix entry is bounded by Cⱼ/(Nηʲ) by the trace formula of §12 and the resolvent norm bound alone. Off-diagonal terms match through order two by the covariance hypotheses, leaving total error O(N² N^(−3/2)/(Nη³)). Diagonal terms match through order one, leaving O(N N^(−1)/(Nη²)). Both vanish. Thus the expected empirical test integrals agree up to o(1) by the potential identity. For concentration, clip the unregularized logarithm to [log a, log N] and use the same fractional count and second moment bounds, then use the independent row groups as in §9. This proves the disk law. The regular diagonal condition enters only this macroscopic argument for the wider edge family.
