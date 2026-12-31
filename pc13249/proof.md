# Which spatial frequencies can obstruct near-wavelength equidistribution?

## 1. Results

Let M be any smooth closed connected Riemannian surface of strictly negative curvature. Set V = vol(M), m = dV_g/V, P = √(−Δ_g) with nonnegative spectrum. Take **any** orthonormal eigenbasis in L²(dV_g), real or complex, ordered with multiplicity. Use

    P u_j = k_j u_j,    λ_j = k_j²,    h_j = 1/k_j,
    f_j = V |u_j|² − 1,     ∫ f_j dm = 0,
    A_d f(x) = ∫_{B(x,d)} f dm / m(B(x,d)),    D_j(d) = ‖A_d f_j‖∞.

Discard finitely many indices so all iterated natural logs below are positive. Put

    T_j = log k_j,    L_j = log T_j,    R_j = L_j log(L_j) / T_j.

**Theorem 1.** There is a set S₀ of indices of natural density one such that, along S₀,

    sup_{x in M, c in [a,b]} |A_{c R_j} f_j(x)| → 0                    (1)

for every fixed 0 < a < b < ∞. Indeed for any fixed sufficiently small d₀ the same holds for all radii in [R_j,d₀]. For any fixed smooth compactly supported χ on the real line,

    ‖χ(R_j² P²) f_j‖∞ → 0.                                             (2)

The same S₀ works for all these tests. In particular (1) gives all fixed powers (log k_j)^(−K), 0 < K < 1. The parameter R_j is an auxiliary scale. It exceeds the radius asked about by an unbounded factor.

**Theorem 2.** Fix 0 < ε < 1/2 and use exactly

    r_j = λ_j^(−1/2+ε) = k_j^(−1+2ε).

Take a fixed real smooth χ, equal to one on [0,1], supported on [−4,4], with 0 ≤ χ ≤ 1. Write b(t) for the Fourier transform of uniform probability on the Euclidean unit disk at (t,0), with phase exp(−ity₁). Thus b(0)=1 and b(t)=2J₁(t)/t for t ≠ 0, by integration of the exponential series. In any real orthonormal basis e_n for L²(m) with P e_n = κ_n e_n form the finite sum

    c_jn = ∫ e_n |u_j|² dV_g,         q_j = 2⌈log(1/r_j)⌉,
    W_j(x) = Σ_n b(r_j κ_n) χ((r_j κ_n/L_j)²)
                     [1 − χ((R_j κ_n)²)] c_jn e_n(x).                  (3)

Only frequencies 1/R_j < κ_n < 2L_j/r_j occur. In particular their upper end is o(k_j). The constant mode vanishes. Orthogonal projection within each eigenspace makes the sum independent of the auxiliary basis. In the sum one can use c_jn because the e_n coefficient of f_j with respect to m equals c_jn for every nonconstant mode. On S₀,

    ‖A_{r_j} f_j − W_j‖∞ = o(1) [1 + D_j(r_j)].                         (4)

The right side is a bound relative to the possible size of the largest discrepancy. No prior upper bound on that discrepancy is assumed. In particular, with a sequence α_j → 0 on S₀ and a constant C,

    ‖W_j‖_{q_j} ≤ D_j(r_j) + α_j [1 + D_j(r_j)],
    (1 − α_j) D_j(r_j) ≤ C ‖W_j‖_{q_j} + α_j.                           (5)

All spatial norms here are for probability m. Consequently the exact assertion of [PC-13249](https://openrsi.foundation/openrsi-physics/commons/p/PC-013249/) for this basis and ε is equivalent to the following one scalar condition, with no choice of exceptional centers or index set in its formulation.

    lim_{N→∞} N⁻¹ Σ_{j≤N} min(1, (∫ W_j(x)^{q_j} dm(x))^{1/q_j}) = 0.  (6)

The scalar uses products of ordinary triple integrals and integrals of products of finitely many e_n. It retains cancellations, including the zeros and signs of b. We do **not** prove (6). The unconditional advances are the concentration result (1) and the elimination of both ends of the spatial spectrum in (4). Neither weak quantum ergodicity nor the local Weyl law implies the required bound on the remaining sum by this argument.

## 2. A short block of a geodesic

Use unit speed geodesic flow Gᵗ on SM, footpoint π and Liouville probability ν, whose conditional law over y is uniform angle and whose projection is m. In this section ρ denotes a small ball radius. All geometric constants are uniform in the center x. For a block of length B ≥ 1 put

    U_B = ρ⁻¹ ∫₀ᴮ 1_{B(x,ρ)}(πGᵗ) dt.

We first prove, with C independent of the positive integer n,

    Eν U_B^n ≤ n! C^n Bρ (1+Bρ)^{n−1}.                                 (7)

This estimate counts returns to a ball even when its center lies on a very short periodic orbit.

### 2.1. Angular distortion

Use the complete simply connected cover. The curvature satisfies −b₀² ≤ K ≤ −a₀² < 0. By Cartan–Hadamard and the normal Jacobi equation in polar coordinates about any lift of y, the metric is dt² + J(t,θ)² dθ², where

    J'' = −K J,    J(0)=0,    J'(0)=1,    H=J'/J,
    a₀ coth(a₀t) ≤ H ≤ b₀ coth(b₀t).                                  (8)

Here K is evaluated along the ray. The last inequalities follow by differentiating J'S−JS' for S(t)=sinh(ct)/c, using J>0 and successively c=a₀,b₀. These geometric inputs apply also when M is nonorientable since we work in the cover. See [Calegari, §5, especially Theorem 5.18](https://math.uchicago.edu/~dannyc/courses/riem_geo_2013/riem_geo_notes.pdf).

For two rays with intervening angular interval of arclength d at time t, the intervening arclength at s ≤ t is at most d exp(−a₀(t−s)). The curvature difference along the two rays is bounded by C times that expression, by bounded gradient on the compact quotient. The Riccati difference satisfies

    (H₁−H₂)' + (H₁+H₂)(H₁−H₂) = −(K₁−K₂).

It has zero limiting initial difference since H=1/s+O(s). Integrating with H₁+H₂ ≥ 2a₀ gives |H₁(s)−H₂(s)| ≤ C d exp(−a₀(t−s)). Another integration, using J₁/J₂ → 1 at zero, gives

    |log J(t,θ₁) − log J(t,θ₂)| ≤ C d.                                (9)

Thus on every arc of bounded arclength at time t the density of original angular measure relative to arclength has bounded ratio. No transverse regularity of an invariant foliation is needed for (9).

### 2.2. Successive visits

Choose a fixed length ℓ > 0 smaller than one tenth of the injectivity radius. Split future times, starting at zero, into bins [iℓ,(i+1)ℓ]. A single ray spends at most 2ρ time inside the ball in each bin. Indeed any two such times are separated by their base distance since the segment minimizes. Assume ρ is sufficiently small relative to ℓ.

Fix the initial point y. At t=iℓ ≥ ℓ consider an arc of the lifted distance circle of length at most a fixed d_* < ℓ. All rays in this arc hitting the ball during this bin meet the same lift of it, if any. Two candidate lifted centers have distance at most 2ρ + 2ℓ + d_*, less than their separation 2 inj(M) if distinct. Moreover the successful directions are contained in an arc at time t of length at most C₀ρ. To see this, project the lifted ball radially to the time-t circle. Its distances from y are between t−2ρ and t+ℓ+2ρ if a hit occurs. The angular length ratio is J(t,θ)/J(s,θ), bounded there by (8), since s ≥ ℓ/2. Project paths from the ball center of length at most ρ. Their images lie in a circle interval of radius Cρ. Enlarge to a full arc of length C₀ρ, allowing it to extend outside the original arc.

Keep a cover by such full arcs after each required positive bin. Given a parent at time t₀ of length C₀ρ, at t=t₀+Δ its length d is at least C₀ρ exp(a₀Δ). If d ≥ d_*, split it into intervals of lengths between d_*/2 and d_*. For each successful interval the original angular measure of the enlarged child is ≤ Cρ times that of the interval by (9), applied also to the small extension. If d < d_*, use just one interval. The child then costs at most Cρ/d ≤ C exp(−a₀Δ) times the parent measure. These bounds are on sums of covering lengths in original angle, so overlaps can only overcount. For the first positive bin the initial full circle at time t has length at least 2πt and can use the long-arc case directly. Bin zero may be ignored at cost one. Repeated bins also cost at most one.

Hence for 0=i₁ ≤ i₂ ≤ … ≤ i_n the probability over angle of visits in the prescribed bins after the first time, for any fixed y in the ball, is bounded by

    Π_{l=2}^n C [ρ + exp(−a₀ℓ(i_l−i_{l−1}))].                          (10)

Order the n time variables in the moment integral, at a cost n!. By invariance place the first at time zero, integrate its original position in time at cost B and its base point at cost m(B(x,ρ)) ≤ Cρ². For each list of later bins the volume of admissible times for a ray is bounded by (2ρ)^{n−1} times the visit indicator. Dropping the bound on the sum of gaps while bounding each gap by ⌊B/ℓ⌋ gives at most [C(1+Bρ)]^{n−1} by (10). Division by ρ^n proves (7), including n=1.

## 3. Occupation over a logarithmic time

Let T → ∞, and assume

    Tρ / log T → ∞,        ρ (log T)² → 0.                              (11)

For a real smooth a=a_{x,ρ} supported in B(x,ρ), with |a| ≤ 1 and ‖a‖_{C^l} ≤ C_l ρ^(−l), write ā = ∫ a dm. For any fixed η > 0 and A > 0 we claim

    ν{ |T⁻¹ ∫₀ᵀ a ∘ π ∘ Gᵗ dt − ā| > ηρ² } = O_{η,A}(T^(−A)).         (12)

The constants are uniform over the indicated family. Fixed rescalings of ρ are harmless.

### 3.1. A correlation bound with its order dependence

We detail this point because a theorem for every fixed moment with unspecified constants would not justify the argument. The input is [Liverani, Lemma 2.3, (2.3) and p. 1284](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n3-p06.pdf), also given in [Hezari–Rivière, Appendix A, (22)–(23)](https://arxiv.org/pdf/1411.4078). The manifold SM is compact and connected with dimension three. The smooth geodesic flow is Anosov by strict negative curvature, as in their Appendix A.1. The canonical one-form restricted to the unit cosphere is contact with geodesic Reeb flow, hence invariant. Its normalized contact volume is ν. The metric identifies unit tangent and cotangent bundles. These are Liverani's two flow conditions, with more than C⁴ smoothness. Fix the directional Hölder exponent β sufficiently small, in particular below the square of the exponent in Liverani's §2, and use his contracting dynamical distances for strong stable and strong unstable directions.

Let X generate the flow. For smooth F,J with Eν F=0 the cited estimate gives

    |Eν F (J ∘ G^g)| ≤ C exp(−σg) |J|_{s,β}
                            Σ_{l=0}² (‖X^l F‖∞ + H_{u,β}(X^l F)),       (13)

where g ≥ 0 here denotes a time gap. The first norm is supremum plus stable Hölder seminorm. The unstable seminorm is H_{u,β}. The stable dual part for F is bounded by its supremum. The use of smooth functions ensures membership in the generator domains.

For ordered times split a product of n smooth factors at a gap g. Move the last time on the left to zero, and separately reference the first time on the right to zero. The left product consists of nonpositive translates, the right one of nonnegative translates. Subtract the mean on the left. Backward translates contract the unstable distance and forward translates contract the stable one. The directional seminorm of a single factor is bounded by C times its C¹ norm, since the dynamical distance controls the ordinary distance locally. The rule X(f ∘ Gᵗ) = (Xf) ∘ Gᵗ, the product rule twice, then a telescoping difference of products bound the error in replacing the joint integral by the product of the two integrals by

    C^n n³ exp(−σg) Π_i max(1,‖f_i‖_{C³}).                              (14)

The n³ accounts for two differentiations and one difference. Centering costs at most a further constant. In particular σ is independent of n and of the time spans on either side. This derivation uses the two-block estimate in the proof of Hezari–Rivière Lemma A.1, before its isolated-time specialization.

### 3.2. Comparing alternating blocks with independent copies

Let p=⌈log T⌉, choose a large fixed H and let B=H(log T)². Partition [0,T] into intervals of length B with a possible shorter last one. For each interval I set

    Y_I = ρ⁻¹ ∫_I (a ∘ π ∘ Gᵗ − ā) dt.

These variables have zero mean. By (7), stationarity, |ā| ≤ Cρ² and Bρ ≤ 1 eventually,

    Eν |Y_I|^n ≤ n! C^n Bρ        (n ≥ 2).                               (15)

For the shorter interval dominate the positive occupation by a full B block. Consider either parity of the block indices and sum its Y_I to give Z. Distinct chosen blocks have gaps of at least B. Write Z* for the sum of independent copies with the same individual laws.

Expand the 2p-th moment as a sum of time integrals with each time in the union of these blocks. Sort the times and group those in the same block. In each integral successively split off groups by (14), keeping all factors within any one block together. With each factor (a−ā)/ρ lifted to SM, its C³ norm is ≤ Cρ^(−4). Already detached integrals are bounded by the corresponding products of supremum norms. There are at most 2p cuts and the total integration volume in the original cube is at most T^{2p}. It follows that

    |E Z^{2p} − E (Z*)^{2p}| ≤ (2p)^4 (C T ρ^(−4))^{2p} exp(−σB)
                              ≤ exp(−(log T)²)                          (16)

for H sufficiently large, since ρ ≥ 1/T eventually. In fact the logarithm of the prefactor is at most (10+o(1))(log T)², so σH > 12 suffices. Sorting is pointwise here, without another multiplicity. The comparison is for one moment, with no assertion of independence inside a block or between adjacent blocks.

By (15) and centering, for |z| ≤ c small and real, E exp(zY_I) ≤ exp(C z² Bρ). Multiplication over the independent copies gives E exp(±zZ*) ≤ exp(C' z² Tρ). With z=√(p/(Tρ)) this is applicable by (11). The inequality |w|^{2p} ≤ (2p)! z^(−2p) [exp(zw)+exp(−zw)] gives

    E (Z*)^{2p} ≤ (C p Tρ)^p.                                          (17)

If the event in (12) occurs one parity has |Z| > ηTρ/2. Apply Markov's inequality to (16)–(17). The probability is at most

    2 [C p / (η² Tρ)]^p + 2 exp(−(log T)²) (2/(ηTρ))^{2p}.

This beats every fixed inverse power of T, proving (12). Notice the actual transition parameter Tρ. At the requested radius and T comparable to log k it tends to zero. In fact a unit speed segment of length T hits B(x,ρ) with probability at most C(T+1)ρ, by sampling at spacing ρ and using balls of radius 2ρ. Thus replacing ρ by r_j in this time-average concentration argument would fail even classically.

## 4. From classical occupation to one set of spectral indices

Write N ≤ k_j < 2N for a dyadic block, h=1/N and T=c log N with a sufficiently small fixed c>0. Use ρ a fixed positive multiple of

    R(N) = (log log N) (log log log N) / log N.

Thus (11) holds. The first ratio grows like a positive constant times log log log N and the second expression tends to zero. We will show, for every fixed η,A > 0 and the bumps of §3, that the fraction of indices in this block with

    |∫ a |u_j|² dV_g − ā| > ηρ²                                         (18)

is O(T^(−A)). All constants can depend on the fixed rescaling of R(N). It is useful to pass a smooth truncation of the classical tail to the quantum side so the quantum calculus needs only fixed-order estimates.

### 4.1. Operator estimates

We give the details of uniformity in h. We use ordinary semiclassical calculus as in [Zworski, Chapters 4, 9, 14](https://math.jhu.edu/~lindblad/633/Zworski_final.pdf), in particular the composition formula, L² boundedness, Theorem 14.9 (smooth functional calculus) and Theorem 14.11 (Weyl asymptotics). Work in fixed local half-density charts, with a smooth partition whose squares sum to one, and patch Weyl quantizations with the same cutoffs on both sides. Denote this map by Q. Real symbols give self-adjoint operators. For symbols w supported in a fixed compact fiber region write M_l(w) for the maximum of absolute derivatives up through order l in fixed charts. We use the following bounds, enlarging the finite l when needed.

* Composition and adjoint remainders at order zero are bounded in operator norm by Ch times a product of finite seminorms. In particular for a fixed smooth real compactly supported function F and H_h=F(h²P²) with principal symbol p=F(|ξ|²), one has

      ‖(i/h)[H_h,Q(w)] − Q({p,w})‖ ≤ C h M_l(w).                        (19)

  Here {p,w} is the derivative along the Hamiltonian flow of p. Indeed use the composition expansion through the first bracket with remainder of order h², and apply it also to the order-h remainder in the symbol of H_h. That remainder is scalar and its commutator gains another h. The local remainders after truncation and the L² bound use finitely many derivatives by the oscillatory integral estimates. Equivalently the standard bounded-family estimates give such seminorm bounds by continuity in the symbol topology. These rules also apply to multiplication by a smooth function with its finite base derivatives.
* If w is real, then

      ‖Q(w)‖ ≤ ‖w‖∞ + Ch M_l(w),       h² ‖Q(w)‖_{HS}² ≤ C ∫ |w|² dx dξ. (20)

  For the first bound use the positive Gaussian quantization in each chart. Its Weyl symbol is Gaussian convolution at width √h, differing by O(h) in each fixed seminorm by Taylor expansion, as in Zworski §13.5. Extend with ancillary cutoffs of size at most one. Sum the quadratic forms with the square partition. The second bound follows directly from Plancherel in the difference variable of the Weyl kernel, bounded chart cutoffs and a finite sum. It does not require bounds on derivatives of w.

Take 0 ≤ ζ ≤ 1 smooth, equal to one on [1,4] and supported inside (1/4,9). Choose F as above equal to √s on a neighborhood of supp ζ. Define

    w₀(x,ξ) = ζ(|ξ|²)(a(x)−ā),
    w_t = w₀ ∘ exp(t H_p),       w = T⁻¹ ∫₀ᵀ w_t dt,

where H_p denotes the Hamiltonian vector field. On this annulus the base flow has unit speed, independent of the fiber radius. The eigenvectors in the block satisfy ζ(h²P²)u_j=u_j. Composing multiplication by a−ā with that cutoff gives the expectation in (18), before absolute values, as ⟨Q(w₀)u_j,u_j⟩ up to O(h ρ^(−l)) for a fixed l.

Each fixed derivative of the flow on the compact annulus grows at most exponentially in time, by successive variational equations and Gronwall's inequality. Hence each fixed M_l(w_t) is bounded by C_l exp(C_l T) ρ^(−C_l). The commutator in (19) has zero expectation on u_j, an eigenvector of H_h. Integrate the expectation of Q(∂_t w_t) using (19), then average. For a sufficiently small c the resulting error is O(h^{1/2}), including the initial composition error. Indeed the integrated error is at most C h (1+T) exp(C T) ρ^(−C), and both T and 1/ρ grow at most logarithmically in 1/h. In particular,

    ∫ a |u_j|² dV_g − ā = ⟨Q(w)u_j,u_j⟩ + O(h^{1/2}).                   (21)

### 4.2. Removing the large classical values

Choose a fixed smooth ψ in [0,1], zero for |s| ≤ 1/4 and one for |s| ≥ 1/2. Put v=w ψ(w/(ηρ²)). Then ‖w−v‖∞ ≤ ηρ²/2. The finite seminorms needed in (20) for w−v still have bounds C exp(C T) ρ^(−C) by the chain rule. Choose c once small enough for these too. These exponent constants are independent of η, A and x, since η affects only fixed prefactors. By (20)–(21), a bad index in (18) has ‖Q(v)u_j‖₂ ≥ ηρ²/3 for large N.

On supp v the absolute classical average of a−ā is at least ηρ²/4. Apply (12) with a smaller threshold, integrate over the bounded annulus in polar coordinates, and use |w| ≤ 2 to obtain ∫ |v|² dx dξ = O(T^(−A')) for every fixed A'. Summing squared norms on the orthonormal block costs at most the squared Hilbert–Schmidt norm. The block contains asymptotically 3VN²/(4π) indices by Weyl's law (endpoint choices do not affect it). Thus its bad fraction is O(ρ^(−4) T^(−A')). Taking A' > A+4 proves the claim. No high power of a quantum operator or uniformity in a changing moment order in Egorov's theorem is needed.

### 4.3. Uniform centers and radii

For each integer m₀ ≥ 2 consider radii c'R(N), 1/m₀ ≤ c' ≤ m₀. Fix a small mesh parameter δ < 1/(10m₀). Use a δR(N) net in M of size O_δ(R(N)^(−2)) and a δ mesh of the multiplier interval. By the triangle inequality every ball under consideration is sandwiched by smooth radial minorants and majorants about a net point. For example use inner and outer transitions at distances between 2δR(N) and 3δR(N) on either side of the mesh radius. Choose smooth cutoffs in [0,1] constant near their centers. Their derivatives have the required scale bounds with constants depending on m₀ and δ. The two integrals against m differ by O_{m₀}(δ R(N)²), by the polar area element t(1+O(t²)) dt dθ. The test balls have area bounded below by c_{m₀}R(N)².

Use (18) for each cutoff with tolerance δR(N)² and take the union. The exceptional fraction tends to zero for fixed m₀ and δ, since the number of tests is O_{m₀,δ}(T²). Outside it the relative error is at most C_{m₀}δ, simultaneously. Also R_j/R(N) → 1 uniformly in the block. Enlarging the multiplier interval by fixed factors handles this substitution. For each integer m₀ choose a mesh fine enough to make the relative error ≤ 1/m₀, then a block threshold beyond which the exceptional fraction is ≤ 1/m₀. Take strictly increasing thresholds and in each dyadic block impose the largest stage reached. The union of good indices S₀ has natural density one. Indeed even an unfinished block contributes at most o(N²) exceptions and earlier block sizes form a geometric sum, while there are asymptotically VN²/(4π) indices before the block. This includes arbitrary ordering inside a multiple eigenvalue.

To see the extension to [R_j,d₀], fix 0<δ<1/4 and s=δR_j. The positive measure μ_j=|u_j|²dV_g has μ_j(B(y,s))=(1+o(1))m(B(y,s)) uniformly in y by (1). Integrate this relation over y in B(x,d±s). By Fubini each point in B(x,d) contributes the full volume of its s-ball to the plus integral. Only points in B(x,d) can contribute to the minus integral. These s-ball volumes are πs²/V times 1+O(s²) uniformly. Dividing and using m(B(x,d±s))/m(B(x,d))=1+O(δ) for R_j ≤ d ≤ d₀ gives the assertion after δ ↓ 0. Here d₀ is fixed below half the injectivity radius.

## 5. Smooth spectral windows in position space

Here is the kernel consequence of smooth functional calculus that we use twice. For a Schwartz function F on the line, let K_F(z) be the inverse Fourier transform in two dimensions of F(|ξ|²), with inverse factor (2π)^(−2). In normal coordinates y=exp_x(dz), for d small and d|z| below a fixed fraction of the injectivity radius, the kernel of F(d²P²) **relative to dV_g(y)** is

    d⁻² [ K_F(z) + O_N(d C_N(F) (1+|z|)^(−N)) ].                         (22)

Away from this neighborhood it is O_N(d^N C_N(F)). Each C_N uses only a finite sum of Schwartz seminorms. Here and below N in a decay estimate is an arbitrary fixed positive integer.

For detail, [Zworski, Theorem 14.9 and its proof](https://math.jhu.edu/~lindblad/633/Zworski_final.pdf) gives a smoothing semiclassical symbol with principal part F(|ξ|_g²) and remainder d times a smoothing symbol. Evaluate the left symbol at the center of a normal chart, where the metric matrix is the identity. Integrating by parts in ξ gives (22), with the sign of z immaterial for the radial principal part. The smooth volume conversion factor is one at the origin and costs O(d|z|), absorbed by one more decay order. Charts and cutoffs can be chosen with uniform bounds by compactness of the orthonormal frame bundle. The disjoint-support remainder is rapidly decreasing in d by the same calculus.

To justify the seminorm statement even for a changing multiplier, for each fixed d,x,y multiply the difference of the actual and leading kernels in the chart by d(1+|z|)^N. This gives continuous linear functionals on Schwartz space. Continuity for fixed d follows also from the eigenfunction expansion, ordinary elliptic Sobolev bounds and Weyl's law. The fixed-F bound just proved is pointwise boundedness of the family. Uniform boundedness on the Fréchet space gives control by finitely many seminorms. The same argument applies away from the chart with weight d^(−N).

For d=R_j, (1) gives uniform O(R_j²) mass of unit rescaled balls for |f_j|dV_g. More generally, if d is small and D=D_j(d), the measure

    d⁻² |f_j| dV_g

has mass at most C(1+D)(1+l)² on B(x,ld), l ≥ 0, by a covering with d-balls and uniform volume bounds. Indeed |f_j| ≤ V |u_j|²+1. This also controls the tails of (22) summed in dyadic annuli. For each fixed l>0 the signed rescaled mass at d=R_j on B(x,lR_j) tends uniformly to zero by (1). Approximate K_χ on bounded radii uniformly by radial step functions and then discard the rapidly decaying tail. This proves (2) for every fixed χ, using only the same deterministic ball estimates on S₀.

## 6. A thin shell cannot carry the local maximum

This step applies to every sequence of exact eigenfunctions on the surface. Suppose d=d_j→0 with h_j/d_j→0. For 0<δ<1/4,

    limsup_j sup_x  ∫_{|dist(x,y)/d−1|≤δ} V|u_j(y)|² dV_g(y)
                        / [d²(1+D_j(d))]  ≤ C √δ.                       (23)

Take any sequence of centers and orthonormal frames. On |z|<5 pull back by z ↦ exp_x(dz) and set

    v(z)=√V u_j(exp_x(dz)) / √(1+D_j(d)),    τ=h_j/d.

The pullback metric divided by d² is g_d, converging smoothly on this chart to the Euclidean metric. The equation is (−τ²Δ_{g_d}−1)v=0. The d-ball covering estimate gives a uniform local L² bound, including on |z|<4. By testing the equation with a cutoff squared times the conjugate of v, τ∇v is bounded in L² on smaller compact sets.

We spell out the local defect-measure argument, cf. [Zworski, Chapter 5, Theorems 5.2–5.4](https://math.jhu.edu/~lindblad/633/Zworski_final.pdf). Conjugate by the square root of the volume density and work on |z|<3. Compactly supported phase tests admit a positive limiting Radon measure γ after passage to a subsequence, by L² boundedness and positivity in the limit. One can cut off v outside a larger compact set for each test, since disjoint supports give rapidly decreasing operator errors. The derivative bound above gives an O(L^(−2)) mass tail at semiclassical frequencies above L for the cutoffs by Plancherel. Thus the projected measure accounts for the entire weak position limit. Composing the equation with a test and using the commutator divided by τ gives, respectively,

    supp γ ⊂ {|ξ|=1},                ∫ ξ·∂_z a dγ = 0

for compactly supported smooth tests a in this chart. In these two computations the principal symbols are |ξ|²_{g_d}−1 and its Poisson bracket with a, up to the usual bracket convention. All symbol seminorms on the tests are uniform. The exact varying operator is used **before** taking the limit, so no estimate d²=o(τ) is required.

The latter identity gives translation along z ↦ z+tξ for tests whose translates stay in the chart, by differentiating their integrals. For |t|≤1 the shell and its translates lie strictly inside |z|<3. The identity extends to the shell indicator by equality of Radon measures there. For any unit direction the length of the intersection of the full line with the shell is at most

    2 √((1+δ)²−(1−δ)²) = 4 √δ,                                         (24)

the maximum at tangency to the inner circle. Indeed for impact parameter below the inner radius subtract the two chord lengths, an increasing difference, and above it use the decreasing outer chord. Averaging the translated indicator over −1≤t≤1 now bounds its integral by C√δ since γ has uniformly bounded mass there. The original shell is closed in a fixed compact subchart, so weak convergence gives the required upper limit. A sequence approaching the supremum proves (23). The contribution of the constant 1 in |f_j| is O(δ) after the same normalization. A general positive measure could charge a sphere, so this step uses the equation in an essential way.

## 7. Proof of the band reduction

Suppress the index j. Set r=r_j, L=L_j, R=R_j, D=D_j(r), and

    B_L = b(rP) χ((rP/L)²),       k(z) = K_χ(z),      U(z)=1_{|z|<1}/π.

The disk transform is smooth and even by its integral formula. For example integrating powers of the first coordinate on the disk gives

    b(t) = Σ_{l≥0} (−t²/4)^l / (l! (l+1)!).                              (25)

Use (22) at d=r with F_L(s)=b(√s)χ(s/L²) on s ≥ 0. Extend to s<0 by the entire power series in s times a fixed smooth cutoff, one near zero and zero below −1. For L≥1 the two definitions match smoothly. Each Schwartz seminorm grows at most polynomially in L by the integral formula away from zero, the series near zero and the support bound. Thus every fixed cost r L^C tends to zero at the stated r. The principal kernel is exactly

    K_{F_L} = U * k_L,           k_L(z) = L² k(Lz),      ∫ k_L dz=1.       (26)

In particular ‖K_{F_L}‖₁ ≤ ‖k‖₁, and the full operators B_L have bounded L∞ to L∞ norm by (22). No positivity of the smoothing kernel is assumed.

To compare B_L f_j with A_r f_j, the integral error from the remainder in (22) is o(1)(1+D) by the covering estimate of §5. The volume normalization of the ball differs from πr² by a relative O(r²), also harmless after dividing by 1+D. For the principal term use

    |(U*k_L)(z) − U(z)| ≤ C_N (1 + L | |z|−1 |)^(−N)                      (27)

by integrating the absolute kernel tail at distances at least the distance to the circle. Away from a fixed δ shell the integral against r⁻² |f_j| dV_g, divided by 1+D, tends uniformly to zero by the same covering estimate and rapid decay. Inside the shell use the boundedness in (27) and (23), which applies because h_j/r_j=λ_j^(−ε)→0. First take limsup, then δ ↓ 0. This proves

    ‖B_L f_j − A_r f_j‖∞ / (1+D) → 0

even without a density restriction. By (2), B_L χ(R²P²)f_j is o(1) uniformly on S₀. Removing it leaves exactly (3), proving (4). No assertion that geodesic ball averaging commutes with P on a variable-curvature manifold has been used.

Finally W_j is reproduced by a smooth spectral cutoff at frequency Λ=2L/r equal to one up to Λ, for example χ(P²/Λ²). By (22) the absolute kernel relative to m has integrals bounded uniformly in the output point and supremum O(Λ²). Hölder interpolation against that kernel gives

    ‖W_j‖∞ ≤ C Λ^{2/q_j} ‖W_j‖_{q_j} ≤ C' ‖W_j‖_{q_j}.                  (28)

The last factor is bounded since log L=o(log(1/r)). This proves (5) by the triangle inequality and absorption for large j. If (6) holds then the fraction of indices with ‖W_j‖_{q_j} above any fixed positive tolerance tends to zero. Intersect with S₀. To extract one density-one set, choose strictly increasing thresholds N_l so that for every N ≥ N_l at most N/l indices up to N are outside S₀ or have norm greater than 1/l. On [N_l,N_{l+1}) discard precisely those exceptions. Up to each N in this block earlier discarded indices also fail the current, tighter test, up to a finite initial segment. This gives one set of density one with D_j(r_j) → 0 by (5). Conversely intersect any witnessing set with S₀ and apply (5) and bounded Cesàro averaging to obtain (6). This completes the proof for each fixed ε.

## 8. A simultaneous version and limits

The use of a single set of indices can be strengthened if the scalar condition is established. Suppose (6) holds for a countable sequence ε_l ↓ 0 in (0,1/2). Then there exists **one** density-one set S such that for every fixed 0 < ε < 1/2,

    sup_{r_j(ε) ≤ d ≤ d₀} D_j(d) → 0    along S.                         (29)

Indeed, use the extraction in §7 with the maximum of the first l norms at stage l, each computed at its own radius. Each finite union of exceptions has zero density for fixed tolerance. This gives D_j(r_j(ε_l)) → 0 on S for every l. Given ε, choose ε_l < ε and use the Fubini argument of §4.3 with s=r_j(ε_l). Now s/d ≤ λ_j^(ε_l−ε) → 0 throughout the interval in (29). The converse follows by evaluation at each requested radius. This uses no uncountable intersection of density-one sets.

The uniform assertion (1) needs no hypothesis beyond the card's geometry and eigenbasis assumptions. The exact band estimate (4) is also unconditional. The missing assertion (6) concerns a growing family of triple coefficients on each fixed surface. It is stronger than tests at fixed spectral frequency, and the proof of (12) stops well before the near-wavelength radius. No conclusion about all exceptional sequences, ergodicity of all phase-space limits, or failure of the original conjecture is claimed.
