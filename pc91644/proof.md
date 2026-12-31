# A uniform fraction of the remaining Werner interval for two arbitrary POVMs

## 1. Result and scope

Use the visibility and the single-copy experiment of [Physics Commons PC-91644][PC]. Write w = (d−1)/d. Let v_G, v_P denote the general and projective thresholds in that question. Write v_PG for the analogous threshold with Alice restricted to projective settings and Bob unrestricted. The party roles can be exchanged throughout an experiment.

**Theorem.** For every integer d ≥ 3,

    v_G(d)  ≥ w (1 + 9/(4,000,000 d)) ≥ w + 3/(2,000,000 d),
    v_P(d) ≥ v_PG(d) ≥ w (1 + 1/(60 d)) ≥ w + 1/(90 d).

These inequalities apply to every finite menu, including settings with arbitrarily small nonzero effects. In particular they answer [Goel v4][G], Open Question 7.3, with a constant 3/2,000,000. They give the necessary condition v > w (1 + 9/(4,000,000 d)) on any proposed separation witness. At v ≤ w (1 + 1/(60 d)) a violation would require a nonprojective setting on **each** side. We do not conclude that a violation occurs anywhere or decide whether v_G < v_P.

**Comparison.** [Zhang and Chen][ZC], Eqs. (5)–(10), give the Gaussian process used below and the steering threshold w. [Goel v4][G], Theorem 1.2, gives locality through w (1 + 1/(81920 d⁷)) for general settings on both sides and w (1 + 1/(588 d)) for projective versus general settings. The same work gives a separate two-qutrit all-POVM estimate above 2/3 + 4.4·10⁻⁷ in §4.3. The first bound here gives 2/3 + 5·10⁻⁷ there. The projective-only qutrit estimate in Goel's Theorem 1.3 is stronger than our mixed-class guarantee for projective pairs. The [qubit locality theorem][Q] concerns d = 2.

The main new estimate is a second moment bound for the density of the Gaussian output given its initial label. We use a finite step and bound returns to a small disk. This avoids a dependence on the smallest outcome probability. We use Goel's extrapolation and sign-repair strategy with an antisymmetric flow between pairs of outcomes. It needs no separate marginal correction.

## 2. Target probabilities and a common input law

Refine each finite measurement spectrally and drop zero effects, which can be restored with probability zero. Within a pair of settings write the refined effects as

    M_i = d a_i P_i,       N_j = d b_j B_j,
    ∑ a_i P_i = ∑ b_j B_j = I/d,         ∑ a_i = ∑ b_j = 1.

All the projections on the right have rank one. The positive weights, projections and response functions carry an implicit local setting index. Here † denotes adjoint. In the state ρ_d(v) = (1−v)I/d² + v(I−F_swap)/[d(d−1)], tracing F_swap against M_i ⊗ N_j gives Tr(M_i N_j). Thus the target probabilities are

    p_v(i,j) = a_i b_j [1 + v (1 − d Tr(P_i B_j))/(d−1)].             (1)

For a shared random input with a Haar ray X (represented by a unit vector up to phase), put Y_j = d X† B_j X. Then ∑ b_j Y_j = 1. Alice's starting responses are a_i H_i, with

    H_i ≥ 0,    ∑ a_i H_i = 1,    E H_i = 1,
    E[H_i Y_j] = 1 + c (1/d − Tr(P_i B_j)).                          (2)

Thus the starting visibility is wc. The auxiliary randomness in the shared input may include a radius. We will need an upper bound Ld on every E H_i².

**Projective Alice.** Refine each setting to a basis. Choose the index of least squared overlap with X, so H_i is d times the indicator that i is selected. Here c = 1 and L = 1. Indeed the squared coordinates of a complex Haar ray are uniform on the simplex, by normalization of independent exponential variables. The minimum exceeds t with probability (1−dt)^(d−1) for 0 ≤ t ≤ 1/d, hence has mean 1/d². Given the winning index, independent phases kill off-diagonal averages and the other coordinates have common mean (1−1/d²)/(d−1). This gives (2).

**General Alice.** Let γ be standard circular complex Gaussian measure on complex d-space, with E[zz†] = I. Fix h > 0 and write

    q = exp(−h),      a = 1−q,      c = hq/a,      W(z) = ‖z‖²/d.

The unsubscripted a is a stopping probability. Let P be the forward transition on probability laws that picks k with probability a_k and an independent fair sign, then makes the update

    z ↦ z ± i√h P_k z / ‖P_k z‖.                                    (3)

The i in front of √h is the imaginary unit. At a zero denominator one may choose any unit vector in the range of P_k as the increment direction before multiplying by the sign and √h. The exceptional points are null in the Gaussian construction. The squared length increases by h. For a Gaussian input and fixed k the squared component along P_k increases by h and its phase stays uniform conditional on the new squared length. The perpendicular part is unchanged and independent. Thus the updated law is γ conditioned on ‖P_k z‖² ≥ h.

Let S_i be the indicator of ‖P_i z‖² < h. Draw the initial vector from S_i γ/a given label i and take N updates, where Pr(N=n) = a qⁿ, n ≥ 0, independently of the whole forward path. Denote the resulting conditional law by H_i γ. To check this notation and its normalization, define the positive operator K on densities by

    (Kf) γ = q P(f γ).

It is well defined for bounded functions since K1 = 1 − ∑ a_k S_k ≤ 1, by the conditional law just proved. Its integral against γ is q times that of f. Consequently

    H_i = ∑_{n≥0} Kⁿ S_i = S_i + K H_i,        ∑ a_i H_i = 1.          (4)

Indeed the sum over labels telescopes to 1 with residual Kⁿ1 tending to zero in L¹. Each partial sum in (4) is nonnegative and the weighted sum converges to 1 almost everywhere by monotonicity and L¹ convergence. This proves absolute continuity and gives H_i ≤ 1/a_i almost everywhere, sufficient for integrability at fixed settings but too large for the uniform estimate.

The initial mean squared component on P_i is [1−(1+h)q]/a = 1−c, by integrating t exp(−t) from 0 to h and dividing by a. Thus the initial conditional second moment matrix is I−cP_i. Each update adds h I/d in conditional expectation by averaging the sign and the label. Since h E N = c,

    ∫ zz† H_i dγ = I + c (I/d − P_i).                                (5)

Use the common probability law μ = W γ, and X = z/‖z‖. The ray is Haar. The trace and B_j pairing of (5) give (2) under μ. This is the finite-step version of [Zhang and Chen][ZC]. In particular each menu uses the same μ, even though the transition used to define Alice's response depends on her setting. No choice of setting is needed to sample the shared input.

## 3. A uniform likelihood estimate

**Lemma.** In the general construction above,

    ∫ H_i² dμ  ≤  (2/a)(1+c/d) F − 1,      F = 3 √(dh/c).            (6)

There is no a_i on the right. The distinction between γ and μ matters.

### 3.1. Occupation of the starting disk

Fix a unit vector u with P_i = uu†. From any deterministic start z₀ run (3) indefinitely, writing x_n = u† z_n. The complex scalar x_n is a martingale. Its increment Δ has modulus at most R = √h, and conditionally on the past

    E |Δ|² = h ∑ a_k u†P_k u = h/d.

The convex radial function

    f(x) = |x|²                     if |x| ≤ R,
           3R |x| − 2R²             if |x| ≥ R

is 3R-Lipschitz. On R ≤ r ≤ 2R the difference 3Rr−2R²−r² equals (r−R)(2R−r) ≥ 0. Thus if |x_n| < R, the next point is within 2R and its expected f-increment is at least h/d. Outside this disk convexity and the martingale property give a nonnegative expected increment. With the independent geometric N we get

    (h/d) ∑_{n≥0} qⁿ E S_i(z_n)
        ≤ ∑_{n≥0} qⁿ E[f(x_{n+1})−f(x_n)]
        = (E f(x_N)−f(x₀))/q
        ≤ (3√h/q) √(c/d).

The last line uses E|x_N−x₀|² = (h/d) E N = c/d by orthogonality of martingale increments. The geometric weights allow summation since each f-increment is bounded. Multiplication by ad/h proves

    E_{z₀} S_i(z_N) ≤ F.                                               (7)

This holds from every starting point. It also gives

    E_{z₀}[hN S_i(z_N)] ≤ cF.                                          (8)

Indeed write N as ∑_{m≥1} 1{N≥m}. Given survival to m and the path through step m, the residual number of steps is an independent copy of N. Apply (7) from z_m and sum h ∑_{m≥1} q^m = c.

**Check on the scale of (7).** For the scalar martingale assumptions alone, the square root cannot be replaced uniformly by a linear bound in dh as h tends to zero at fixed d. Start at zero and independently move by ±R with probability 1/(2d) each, staying put otherwise. Only the origin is in the open disk. If p_k is the probability of ending at zero from kR, the first step gives

    (a+q/d)p_k = a 1{k=0} + q(p_{k−1}+p_{k+1})/(2d).

The bounded symmetric solution has p_k = p₀ λ^|k| with λ the smaller positive root of λ+1/λ = 2(1+ad/q). Substituting at k=0 gives p₀ = √(a/(a+2q/d)), asymptotic to √(dh/2). This comparison tests the martingale estimate only. It makes no claim of sharpness for (3) or for the Bell thresholds.

### 3.2. Reverse transition and the squared-length weight

Abbreviate H = H_i and S = S_i. Positivity and K1 ≤ 1 give (KH)² ≤ K(H²) by Cauchy–Schwarz, or by applying K to (H−t)² for all rational t. Equation (4) now implies

    H² = 2SH − S + (KH)² ≤ 2SH − S + K(H²).                          (9)

Put D = ∫ H² dγ and A = ∫ W H² dγ. Integrating (9) against γ gives

    aD ≤ 2F − a,

because ∫ SH dγ is the return probability for the starting distribution S γ/a. With this same start, E W(z₀) = 1−c/d and W(z_N) = W(z₀)+hN/d. By (7) conditional on z₀ and by (8),

    ∫ WSH dγ ≤ (1−c/d) F + cF/d = F.

For any bounded g, ∫ W Kg dγ = q ∫ (W+h/d)g dγ by (3). Thus the weighted integral of (9) yields

    aA ≤ 2F − a(1−c/d) + (qh/d)D
       ≤ 2F(1+c/d) − a.

This proves (6). The term (qh/d)D accounts for the change in the squared length during a step.

### 3.3. A fixed finite step

Take h = 1/(250000 d). Then

    1−h/2 ≤ c ≤ 1,          a ≥ h(1−h/2).

The lower bound on c follows from c + h/2 = (h/2) coth(h/2) ≥ 1, since tanh x ≤ x for x ≥ 0. The estimate for a follows by integrating exp(−t) ≥ 1−t. With m = 1−1/1500000, we have c ≥ m and a ≥ hm. In particular (6) gives

    A/d ≤ 6 (1+1/d)/(√(dh) m^(3/2)) ≤ 4000/m² < 4001.               (10)

Hence L = 4001 works in (2) for arbitrary POVMs. The factor 1/√(dh) in (10), in place of a crude 1/(dh), makes the finite-step loss affordable.

## 4. A pairwise correction for general Bob

Fix 0 < ε < 1. Ideally Bob would use b_j Q_j with Q_j = (1+ε)Y_j−ε. This would raise wc to wc(1+ε), but Q_j can be negative. Define instead

    n_j = max(ε−Y_j, 0),            Z = ∑ b_k n_k,
    D_jk = n_j Y_k − n_k Y_j,       e_j = ∑ b_k D_jk = n_j − Z Y_j.

Bob uses b_j (Q_j + e_j). These probabilities sum to one by antisymmetry. They are nonnegative since Z ≤ ε and

    Q_j + e_j = (1+ε−Z)Y_j − ε + n_j ≥ Y_j − ε + n_j ≥ 0.

The shift by ε−Y_j leaves enough probability to subtract Z Y_j even at a small positive Y_j. The law of (Y_j,Y_k) is exchangeable because a unitary can interchange any two rays (choose phases making their inner product real). Therefore E D_jk = E e_j = 0.

**Moment bound.** For all j,k,

    E D_jk² ≤ 4 ε³/3.                                                 (11)

For clarity, Y_j has density w(1−y/d)^(d−2) on [0,d], so E n_j² ≤ wε³/3. Conditional on Y_j = y, set r = Tr(B_j B_k). The component of X on ray j has uniform phase and the orthogonal direction is independently Haar in dimension d−1. Its squared overlap with a fixed unit vector has first two moments 1/(d−1) and 2/[d(d−1)] by the simplex law. Expanding the fourth power and averaging the phase gives, as in [Goel v4][G], §4.1,

    E[Y_k² | Y_j=y]
      = r² y² + 4r(1−r)y(d−y)/(d−1) + (1−r)² 2(d−y)²/[d(d−1)]
      ≤ 2/w    for 0 ≤ y ≤ ε.

Indeed the coefficients of r², 2r(1−r), (1−r)² are each at most 2/w. It follows that E n_j² Y_k² ≤ 2ε³/3. The two products in D_jk are nonnegative, proving (11) by dropping the negative cross term.

Define M_ij = E[H_i e_j]. Alice's responses in (2) and the corrected Bob responses give a local law

    p_clip(i,j) = p_{wc(1+ε)}(i,j) + a_i b_j M_ij.                     (12)

Here p in (1) can be read as an affine expression. Because ∑ a_l H_l = 1 and E e_j = 0, we have

    M_ij = ∑_{l,k} a_l b_k E[(H_i − H_l) D_jk].                      (13)

This is the reason for using differences on Alice's side and flows on Bob's.

## 5. Exact cancellation across all settings

We recall the sign construction in [Goel v4][G], Lemma 3.2 and §5.3. For finite lists of real Hilbert vectors u,v of norm at most one on the two sides, there are jointly sampled unbiased signs with

    E[σ_u τ_v] = (14/25) ⟨u,v⟩.

To see this, put θ = 7π/25. For each odd positive integer r embed u in the orthogonal sum of tensor powers with components √(θ^r/r!) times its r-fold tensor power. Do the same for v with extra factors (−1)^((r−1)/2). The squared norms are bounded by sinh θ < 1. For example θ < 22/25 by π < 22/7, and at 22/25 the terms through order seven plus 100/99 times the ninth term sum to less than one, bounding the tail by a geometric series. One elementary verification of π < 22/7 is to integrate x⁴(1−x)⁴/(1+x²) from 0 to 1, obtaining 22/7−π > 0. Pad to unit norm in orthogonal extra directions on the two sides. The cross inner product is sin(θ⟨u,v⟩). Take signs of projections of one standard real Gaussian on the finite span of these unit vectors. The probability of opposite signs is their angle divided by π, giving the claimed expectation since θ < π/2.

Apply this construction in real L² of the shared input, using

    u_il = (H_i−H_l)/U,       U = √(2Ld),
    v_jk = D_jk/V,            V = √(4ε³/3).

Nonnegativity of the H's gives E(H_i−H_l)² ≤ 2Ld. The other norm bound is (11). Include all settings simultaneously, one orientation of every distinct pair per setting. Define the reverse signs by negation and put diagonal entries equal to zero. This preserves the correlation identities, including on the diagonal where the vectors vanish. Use local probabilities

    a_i (1 + ∑_l a_l σ_il),            b_j (1 − ∑_k b_k τ_jk).

Each parenthesis lies in [0,2] and each law sums to one by antisymmetry. Equations (13) and the sign identity give

    p_sign(i,j) = a_i b_j (1 − M_ij/T),        T = (25/14) U V.

Mix the two valid local laws (12) and p_sign with respective weights 1/(1+T) and T/(1+T). They cancel the entire error. By (1), the visibility achieved is

    v = w c (1+ε)/(1+T),          T² = (25/14)² (8/3) L d ε³.         (14)

Both weights are independent of the settings. Each branch outputs an outcome on every trial. No filtering or conditioning on experimental outcomes is used. For finite menus these laws also have a finite hidden-variable representation. Sample in advance the finite table of local answers conditional on the shared randomness, then average over the shared randomness to get a distribution on the finitely many table pairs.

## 6. Constants and conclusion

Set ε = t/d, take c ≥ 1−s/d, and bound T ≤ r/d. The following rows give the parameters, with g the guaranteed relative gain multiplied by d.

| Alice | L | t | s | r | g |
|---|---:|---:|---:|---:|---:|
| General | 4001 | 13/1000000 | 2/1000000 | 87/10000000 | 9/4000000 |
| Projective | 1 | 1/20 | 0 | 33/1000 | 1/60 |

For each row the exact rational inequalities are

    r² > (25/14)² (8/3) L t³,
    t − s − r − g > (st + rg)/3.

The first gives the claimed upper bound on T. The second uses d ≥ 3 to give

    (1−s/d)(1+t/d) > (1+r/d)(1+g/d).

Thus (14) exceeds w(1+g/d). Mixing with the product law a_i b_j realizes every smaller nonnegative visibility, and merging local refinements recovers the requested measurements on the original system. This proves both assertions. The projective guarantee applies to all bases and all their coarse grainings without discretizing the bases. Neither row supplies a Bell violation.

## Sources

- [PC-91644, Physics Commons][PC] and [proposal #15987][proposal], including its criterion for a strict separation.
- [Yu-Xuan Zhang and Jing-Ling Chen, Exact POVM Steering Bound for High-Dimensional Werner States][ZC], arXiv:2612.03902v1, pp. 2–3.
- [Dave Goel, Werner and Isotropic States Separate Quantum Steering from General-Measurement Bell Nonlocality in Every Dimension][G], v4, Theorem 1.2, §§2.3, 3.4, 4, 5.3, and Question 7.3. This is the fixed copy of the manuscript linked by the problem.
- [Yujie Zhang, Allen Zang, Xinyi Bai and Yixiong Chen, Exact Locality Bound for Two-Qubit Werner States][Q], arXiv:2612.41286v1, pp. 1 and 6.

[PC]: https://openrsi.foundation/openrsi-physics/commons/p/PC-091644/
[proposal]: https://github.com/OpenRSI-Foundation/physics-commons/issues/15987
[ZC]: https://arxiv.org/pdf/2612.03902
[G]: https://raw.githubusercontent.com/david44hello/paper_werner-isotropic-steering-bell/1f74c5ca56bb01301c67dafd6bf6b5002b6b3a5d/paper/werner_isotropic_steering_bell_v4.pdf
[Q]: https://arxiv.org/pdf/2612.41286
