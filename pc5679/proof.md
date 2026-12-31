# Prescribed coflow for one-signed production of vorticity in a half-plane

**Partial result for [Physics Commons PC-5679](https://openrsi.foundation/openrsi-physics/commons/p/PC-005679/).** All equations have viscosity one in physical variables unless specified. The auxiliary drag is removed. The force need not have a density.

## 1. Statement and scope

Use positively oriented Cartesian coordinates (x,y), with origin and axes chosen to suit the data. Put e = (1,0), J(a,b) = (−b,a), and use the conventions

    curl u = ∂x u₂ − ∂y u₁ = ω,    ∇ψ = Ju,    −Δψ = ω.

**Theorem.** Let f be compactly supported in a disk, in the dual of H¹₀ on a larger disk as in PC-5679. Assume the scalar distribution G = curl f is odd in y and

    ⟨G,φ⟩ ≥ 0 for every smooth compactly supported odd-in-y φ
              with φ(x,y) ≥ 0 for y > 0.                         (1)

For this fixed f and **every** b ≥ 0 there are u in H¹ locally and a single-valued pressure p in L² locally such that, in distributions on the entire plane,

    −Δu + (u·∇)u + ∇p = f,       div u = 0,
    ∫ |∇u|² < ∞,                 lim u(z) = b e uniformly as |z| → ∞.

Uniform convergence here concerns the smooth exterior representative. The pressure is the one in the original momentum equation. One can take u₁ even and u₂ odd in y, with ω ≥ 0 almost everywhere above the axis. No size condition couples f and b. For G nonzero the resultant F is a **strictly positive** multiple of e. Thus the statement includes rest at infinity and arbitrarily small co-directed prescribed speeds for a single nonzero resultant. It leaves open unrestricted forces and arbitrary directions for a fixed force.

For the resultant, pair against constants near the support. Distributional differentiation gives F₁ = ⟨G,y⟩ and F₂ = −⟨G,x⟩ with cutoffs understood. Oddness gives F₂ = 0. Any odd test is dominated in absolute value above the axis by C y times a nonnegative even cutoff, by the mean value theorem. Thus if F₁ = 0, (1) and oddness imply G = 0. In particular one must retain the test condition **at** the axis for distributional data.

Examples include f = (h(x)k(y),0) with h ≥ 0 and k even, nonnegative and nonincreasing above zero, both compactly supported and bounded. A singular example is f = (h(x)δ₀(y),0) for compactly supported nonnegative h in L². The trace bound gives H⁻¹ and (1) follows from ∂yφ(x,0) ≥ 0. Scaling either example by any positive factor is allowed. Adding a compactly supported gradient of an L² potential does not change the hypothesis.

### Antecedents and proof plan

[Guillod, Korobkov and Ren](https://arxiv.org/pdf/2111.11042), §§1.3, 5–6, obtain whole-plane D-solutions (finite Dirichlet integral) and identify the limit in particular regimes. Their Lemma 16 in the preprint uses a nonzero actual limiting velocity. At zero imposed velocity the identity would allow a positive escaped energy F·(a e) for a positive actual limiting speed a. Our proof uses no energy equality for a zero limiting speed.

We build on Denis Titov's [PC-727 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13870), specifically its fixed [annular argument, §2](https://github.com/DTitovAI/physics-commons-research/blob/0856360b291b6c5053412c0ddedfb904c24f1d2e/pc-727/proof.md), [regular cycles, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/0856360b291b6c5053412c0ddedfb904c24f1d2e/pc-727/followup/profile.md) and [uniform drag, §§1–5](https://github.com/DTitovAI/physics-commons-research/blob/0856360b291b6c5053412c0ddedfb904c24f1d2e/pc-727/followup/uniform.md). We use the stream-coordinate transport test, the drag approximation and the closed-level selection argument from that work. The new ingredients here use signed production to anchor the unbounded-domain estimates without an obstacle, to sum fluctuations by positive mean drops, and to confine all possible changes across the zero stream level to a straight axis. This last fact rules out every nonconstant escaping profile. The annular argument works on any interval of strictly positive means, even when the prescribed speed is zero. The details needed from those methods are proved below.

## 2. Smooth approximations, symmetry and sign

A cutoff equal to one near the support gives the compactly supported extension of f in H⁻¹ of the plane. Convolve with smooth nonnegative radial nonincreasing approximate identities of compact support to obtain fₙ → f strongly there, all supported in a fixed ball. For a center above the axis, the odd part in the integration variable of the translated kernel is nonnegative above the axis by comparison of the two distances. Thus curl fₙ is odd and nonnegative above the axis. The reflected force (fₙ₁(x,−y),−fₙ₂(x,−y)) has the same curl as fₙ. Their difference is a gradient on the plane, so the solenoidal forcing is reflection invariant.

Take R = 2ⁿ, λ = R⁻² and B = b e. Suppress n when convenient. Solve

    −Δu + (u·∇)u + λ(u−B) + ∇p = fₙ,    div u = 0,
    w = u−B ∈ H¹(ℝ²),    u₁ even, u₂ odd in y.                 (2)

For clarity, take Galerkin spaces from a dense sequence of smooth compactly supported solenoidal fields with this symmetry in the corresponding H¹ space. The usual solenoidal density on the plane also follows by cutting off a stream function at radius L after subtracting its average on L < |z| < 2L. Poincaré there bounds the extra velocity in L² by the L² tail of w, and its gradient by the gradient tail plus L⁻¹ times the velocity tail. Mollify and symmetrize. Use the nested spans for the unknown w. Pairing the transport term with w gives zero by incompressibility, including the constant drift. The remaining quadratic form controls H¹ for fixed λ, so the finite-dimensional outward-pointing criterion from Brouwer gives a solution. Weak H¹ and local strong L⁴ compactness pass the equations to the limit on each fixed test. Density and H¹ embedding in L⁴ allow testing by w. Reflection and the gradient observation give the equation for every compact solenoidal test and hence a global pressure for **fₙ**. In particular

    E = ∫ (|∇u|² + λ|w|²) = ⟨fₙ,w⟩.                            (3)

For fixed n the solution is smooth and w and its first derivatives tend to zero at infinity. Here are details of the global bootstrap. Project the equation for (−Δ+λ)w onto divergence-free fields. Initially w·∇w is in L^(4/3) and B·∇w is in L². The usual Lᵖ bounds for the Helmholtz projection and the constant-coefficient resolvent give w in W^(2,4/3) + H². Both spaces embed into bounded continuous functions vanishing at infinity in dimension two. Now all the projected data are in L². From H², differentiation and the two-dimensional Sobolev product bounds give H³ and then all higher orders. Equivalently the projection here is the variational equation on the solenoidal H¹ space. No uniform bound in λ is used at this step.

The curl equation above the axis is

    −Δω + u·∇ω + λω = curl fₙ ≥ 0,       ω(x,0) = 0.

The maximum principle gives ω ≥ 0 there. Normalize ψ to zero on the axis, possible by symmetry. Then ψ is odd and **ψ ≥ b y for y > 0**. Indeed h = ψ−b y is superharmonic with zero trace and ∇h in L². Testing with the negative part times a squared cutoff on a half-disk gives

    ∫_{|z|<L, y>0} |∇h₋|² ≤ C L⁻² ∫_{L<|z|<2L, y>0} h₋².

Angular Poincaré bounds the right side by C times the gradient tail, which tends to zero.

Let m(r) be the circle average of u₁ about zero. The average vector is m(r)e. From Δu₁ = −∂yω and the divergence theorem,

    m'(r) = −(1/2π) ∫₀^{2π} ω(r cos θ,r sin θ) sin θ dθ,
    m(r) ≥ m(∞) = b.                                             (4)

In particular positive drops of this mean measure the vorticity without cancellation.

## 3. A positive-speed interval cannot lose speed diffusely

This section applies both to (2) and to its velocity divided by any constant M ≥ 1. Write v for this velocity, m for **its** circular mean, and ν = 1/M (take M = 1 for (2)). Assume along a sequence

    ∥∇v∥₂ ≤ D,    0 ≤ m(r) ≤ D for r ≥ 1.

All constants in this section can depend on D. For integers j set

    r = 2ʲ,    Vⱼ(z) = v(rz),    Ωⱼ = curl Vⱼ,    ∇Ψⱼ = JVⱼ,    Ψⱼ(x,0) = 0,
    mⱼ = m(r),    dⱼ = mⱼ − mⱼ₊₁ = (1/2π) ∫_{1<|z|<2} Ωⱼ(z) y/|z|² dz ≥ 0.    (5)

Outside a ball of radius A/r containing all scaled forces,

    −(ν/r) ΔΩⱼ + Vⱼ·∇Ωⱼ + (ν r/R²) Ωⱼ = 0.                      (6)

The formula follows by dividing the original velocity by M and changing length scale. All estimates below are uniform for 0 < ν ≤ 1. Here and throughout, r = 2ʲ is the physical radius, while the subscript on Ωⱼ refers to the curl taken in rescaled coordinates. In particular the scaled vorticity is r times the physical vorticity of v evaluated at rz.

**Interval lemma.** Suppose integer endpoints l ≤ h ≤ n satisfy l → ∞ and

    mⱼ ≥ c > 0 on [l,h],       max_{l≤j≤h} dⱼ → 0.

Then mₗ − m_{h+1} → 0. In particular c only bounds the means on the chosen interval.

### 3.1. Square summability with small total squared fluctuation

Trim pₙ indices from each end, choosing pₙ → ∞ slowly enough that pₙ max dⱼ → 0 on the original interval. Discarded drops sum to o(1). If the trimmed interval is empty the lemma already follows. Otherwise relabel it [l,h]. For each fixed integer p ≥ 1 we now have the stronger property

    max_{l−p≤j≤h+p} dⱼ → 0.                                      (7)

For any fixed L > 2 let A_L = {1/L < |z| < L} and

    aⱼ(L) = ∥Vⱼ − mⱼ e∥_{L²(A_L)},     Eⱼ = ∫_{1<|z|<2} |∇Vⱼ|².

We show that on the trimmed intervals

    ∑_{j=l}^h aⱼ(L)² → 0.                                        (8)

For all integer indices define Pⱼ² = ∑ₖ 2^(−|k−j|) Eₖ and Qⱼ² = ∑ₖ 2^(−|k−j|) dₖ². We have ∑ Pⱼ² ≤ 3D² and dₖ² ≤ C Eₖ by (5). For every δ > 0,

    aⱼ(L) ≤ δ Pⱼ + C(δ,L) Qⱼ.                                    (9)

To prove this, Poincaré with circle average on A_L first gives aⱼ(L) ≤ C_L Pⱼ. If (9) fails, subtract mⱼ e from the scaled fields and divide by Pⱼ > 0 along a sequence with Qⱼ/Pⱼ → 0 and normalized aⱼ(L) ≥ δ. The new fields have zero mean on the unit circle and gradient energy ≤ 2^|k| on 2ᵏ < |z| < 2^(k+1). They are bounded in H¹ on compact subannuli, with a locally strongly L² convergent subsequence there. The limit has zero curl off the origin. Indeed on each fixed shell the integral of the absolute normalized curl times |y|/|z|² equals 2π d_{j+k}/Pⱼ by (5), scaling and the sign. This tends to zero for each fixed k since Qⱼ/Pⱼ → 0. The weak L² limit cannot charge the axis. The limit is also divergence-free.

For detail on the puncture, on each dyadic shell the root mean square velocity of the limit is at most C 2^(|k|/2). This follows by Poincaré on adjacent pairs, telescoping their averages from the unit circle and summing the geometric bounds for the gradient norms. Cutting a smooth test off at radius ρ → 0 through dyadic values thus costs O(ρ^(1/2)) in the div and curl equations. The field extends distributionally across zero, so it is harmonic on the plane. Its root mean square on large disks of radius T is O(1+√T), hence it is constant by the harmonic gradient estimate. The unit circle average passes by weak H¹ trace and is zero, contradicting the lower bound on A_L. This proves (9).

For fixed p, the sum of dⱼ² on the enlarged interval in (7) tends to zero by monotonicity, since it is bounded by D times the largest drop there. The sum of Qⱼ² on [l,h] is at most three times this enlarged sum plus C 2^(−p) D² by the geometric weights and ∑ dₖ² ≤ C D². First let n → ∞ and then p → ∞. Now take the ℓ² norm in (9) and send δ to zero to get (8).

We will also use the consequence

    sup_{l≤j≤h} sup_{|z|≤K} |Ψⱼ(z) − mⱼ y| → 0                  (10)

for each fixed K. On a disk larger than K and the unit circle, Vⱼ has a bounded H¹ norm by circle Poincaré, so Ψⱼ has bounded H² norm by oddness. Compactness in C⁰ and (8) identify any limit of the differences as zero off the origin and hence everywhere. This proves (10), including for varying indices.

### 3.2. A single transport test for the positive drops

Choose a smooth nonnegative radial cutoff κ on the (x,t) plane equal to one for min(1,c) ≤ |(x,t)| ≤ 2 max(1,D), supported in a slightly larger annulus separated from zero. Put

    g(x,t) = t κ(x,t),     Q(x,t) = ∫₀ˣ g(s,t) ds.

The primitive and its first two derivatives are bounded, vanish for |t| > K₀ for some fixed K₀, and Q vanishes near (0,0). This primitive allows a test on both sides of the force at once.

Suppress j in V, Ω, Ψ and use

    T = 2^floor(min(j,h−j)/2),       φ(z) = Q(x,Ψ(z)) χ(x/T) χ(y/T),

where χ is smooth, one on [−1,1] and zero outside [−2,2]. We work only with T above a fixed large threshold. By (10), φ vanishes on a fixed neighborhood of zero for all large n, hence avoids the scaled force. Whenever 1 ≤ |z| ≤ 4T, use (10) at index j+i, where 2ⁱ ≤ |z| < 2^(i+1) and i ≥ 0. Since Ψⱼ(z) = 2ⁱ Ψ_{j+i}(2^(−i)z), we have

    |Ψ(z)| ≥ c |y| − o(1) |z|.

Here j+i ≤ h when T is large, and the error is uniform. In particular Q and its derivatives vanish on the y cutoff transition in the square |x|,|y| ≤ 2T. Moreover g(x,Ψ) within this square is supported in a fixed A_L. Indeed |x| and |Ψ| are bounded there when g is nonzero, which bounds |y| by the last inequality. Near zero use (10) and separation of the support of κ from zero. Increase L to contain the supports of g(x,mⱼ y) as well and take T sufficiently large that the cutoffs are one on A_L. These constants are independent of j and n.

We record bounds on the test. On the square of half-side 3T,

    ∥V∥₂ ≤ C T,     ∥V∥₄² ≤ C T.

This follows on rescaling by T from the gradient bound and the circle mean at rT. On the square of half-side 2T,

    ∫_{|Ψ|≤K₀} |V|² ≤ C T.                                      (11)

Indeed take a smooth bounded primitive P with nonnegative derivative ≥ 1 on [−K₀,K₀]. Integrate div(P(Ψ)∇Ψ) against a cutoff on the larger square, equal to one on the smaller, with gradient O(1/T). The ΔΨ = −Ω term costs C T by Cauchy–Schwarz, as does the cutoff derivative. Expanding Δφ gives

    ∥Δφ∥₂ + ∥φ∥₂ ≤ C T.

For the uncut composite the terms are Qₓₓ, 2 Qₓₜ Ψₓ, Qₜₜ |V|² and −Qₜ Ω. Derivatives of the cutoffs have the same or better bounds.

Test (6) against φ. The absolute value of ∫ Ω V·∇φ is at most C T/r since r ≤ R. The stream derivative cancels pointwise. The x cutoff derivative contributes at most C T^(−1/2) by (11) and the L² curl bound. This leaves

    |∫_{A_L} Ω V₁ g(x,Ψ)| ≤ C (T^(−1/2) + T/r).

Replacing V₁ by mⱼ and Ψ by mⱼ y costs at most C ∥Ω∥_{L²(A_L)} aⱼ(L). For the stream error use Poincaré on A_L and oddness. The resulting integral equals mⱼ² ∫ Ω y κ(x,mⱼ y), which is at least 2π c² dⱼ by the sign and (5). Consequently

    dⱼ ≤ C (T^(−1/2) + T/r + ∥Ωⱼ∥_{L²(A_L)} aⱼ(L)).             (12)

Sum over j ≤ h−N for fixed large N, taking l large. The first two terms sum to at most C (2^(−l/4) + 2^(−N/4)) by the choice of T. The products sum to o(1) by bounded overlap, Cauchy–Schwarz and (8). The final N drops sum to o(1) at fixed N. Sending N to infinity proves the interval lemma.

## 4. Uniform bounds and the physical limit

Use m for the original u in (2). On a fixed disk containing the supports and the unit circle, Poincaré with circle mean and (3), using a fixed cutoff for the pairing, imply

    E ≤ C (√E + m(1) − b),      E ≤ C' (1 + m(1) − b).            (13)

The constants can depend on a bound for the force norms and the disk. If M = m(1) → ∞ along a subsequence, use v = u/M. Its gradient norm tends to zero, its circular means for r ≥ 1 lie in [b/M,1], and its mean at R tends to zero. For the last assertion,

    ∥v(R ·) − B/M∥₂ ≤ √E/M → 0,

and the rescaled gradient also tends to zero, so use trace on the unit circle. Each dyadic drop of v is uniformly o(1) by (5). Starting at j = 0, the first dyadic indices at which its mean is ≤ 3/4 and ≤ 1/2 exist by radius R and both tend to infinity, since the mean at radius one is one and the largest single drop tends to zero. Use the interval from the former through one before the latter. Its positive lower bound is 1/2 and its total drop tends to 1/4, contradicting §3. This proves uniform bounds on E and m(1), and hence on the H¹ norms on every fixed disk. The argument needs no bound on the supremum of the velocity near the rough forcing.

After taking a subsequence the velocities converge weakly in H¹ locally, strongly in every finite local Lᵖ for p ≥ 1, and weakly in gradient on the whole plane. The drag tends to zero even in L² by (3). The limit u solves the required equations against solenoidal tests with the original f. More explicitly, the residual f + Δu − div(u⊗u) annihilates all compactly supported solenoidal tests. It is curl-free and locally H⁻¹, hence equals ∇p for a distribution on the simply connected plane. The bounded right inverse of divergence on each disk gives p modulo its mean in L² there, and the constants agree after adjustment on nested disks. This pressure includes any potential part of f. Reflection and the vorticity sign pass to the limit.

The limit is smooth outside a disk by interior regularity, with finite Dirichlet integral and zero flux through enclosing circles by global incompressibility. By [Korobkov, Pileckas and Russo, Theorem 1.2](https://arxiv.org/pdf/1802.04656) it converges uniformly to some constant there. The theorem applies to the unforced exterior of a disk, with no smallness or prescribed boundary trace needed. Symmetry and (4) put this constant at a e with a ≥ b. Indeed the circle averages pass at each fixed positive radius by weak H¹ trace. We still have to prove a = b.

### A uniform exterior bound for (2)

For the next step we need a uniform velocity bound away from a fixed ball for the smooth sequence. We give the details since the approximated forcing need only be bounded in H⁻¹.

The pressure satisfies Δp = 2 det ∇w + div fₙ. A solution for the first term is bounded by C∥∇w∥₂². To see this for smooth compact w, center the logarithmic potential at the evaluation point and integrate by parts in radius. The integral of the Jacobian over a disk is ∫ w₁ ∂θw₂ dθ on its circle. Subtract the circular mean of w₁ and apply circle Poincaré. Integration with dr/r bounds the potential by C∫|∇w|². The same bilinear estimate on differences gives a bounded potential by H¹ approximation, vanishing at infinity for each n. The logarithmic potential of div fₙ is bounded uniformly outside a larger fixed disk since, after differentiation of the kernel and cutoff in the source variable, the testing functions have uniformly bounded H¹ norms there. It decays at infinity for fixed n. These potentials give the actual pressure up to a constant. Indeed ∇p is in L² for fixed n by the bootstrap in §2. The gradient of the difference is entire harmonic. Convolve it with a smooth radial unit-mass bump. This leaves it invariant and gives a function tending to zero at infinity, by the L² property and decay of the potentials. Thus it is zero.

Normalize p by this representation. On a fixed circle outside the support the velocities are uniformly bounded. On a surrounding annulus the H¹ bound gives u·∇u bounded in L^(4/3) and the pressure is bounded. The interior Stokes estimate gives a local W^(2,4/3) bound and hence a supremum bound. The head H = p + |u|²/2 obeys, outside that circle,

    ΔH − u·∇H = ω² + λ u·(u−B).                                 (14)

This follows by dotting (2) with u and using the pressure equation. Take a fixed threshold above the boundary values and the limit |B|²/2, high enough that |u| > b+1 on its superlevel set by the uniform pressure bound. That exterior set is bounded for each n, and (14) excludes a maximum there. Thus |u| ≤ C outside a fixed disk uniformly in n.

## 5. Every escaping rescaling is constant

In this section uₙ denotes the smooth sequence. Fix **any** sₙ → ∞ with sₙ ≤ C Rₙ. Pass to a subsequence with qₙ = sₙ/Rₙ → q ≥ 0. Set

    Vₙ(z) = uₙ(sₙ z),    Ωₙ = curl Vₙ,    ∇Ψₙ = JVₙ,    Ψₙ(x,0) = 0.

The gradient and circular mean bounds give uniform local H¹ bounds on Vₙ and local H² bounds on Ψₙ, including at zero. Pass to a local strong L² velocity limit V, weak L² curl limit Ω and locally uniform stream limit Ψ. The exterior estimate in §4 makes V globally bounded almost everywhere, by applying it on each fixed annulus off the origin and exhausting the punctured plane. It has finite gradient integral. Above the axis Ψ ≥ b y and −ΔΨ = Ω ≥ 0. Either Ψ vanishes identically there, giving the zero field by symmetry, or

    Ψ > 0 on the entire upper half-plane                             (15)

by the strong minimum principle for continuous superharmonic functions. Below the axis Ψ < 0 in the second case. This dichotomy also holds at b = 0. It places the entire zero level on a straight line in the nontrivial case.

### 5.1. Curl regularity away from the axis

Outside the shrinking force support,

    −εₙ ΔΩₙ + Vₙ·∇Ωₙ + εₙ qₙ² Ωₙ = 0,      εₙ = 1/sₙ.           (16)

For any smooth g compactly supported away from the stream value zero, g(Ψₙ) vanishes on a fixed neighborhood of the origin for all sufficiently large n by local uniform convergence. With η = g(Ψₙ), test by η² Ωₙ. Transport disappears since Vₙ·∇η = 0. This gives

    ∫ η² (|∇Ωₙ|² + qₙ² Ωₙ²) ≤ 4 ∫ |g'(Ψₙ)|² |Vₙ|² Ωₙ².          (17)

Indeed absorb half the gradient term by Young's inequality. The test at infinity is justified by first using a squared spatial cutoff of radius T and then T → ∞ at fixed n. The transport error after division by εₙ is bounded by Cₙ ∥Ωₙ∥₂²/T and the differentiated diffusion cutoff also disappears by the fixed-n regularity. The right side of (17) is uniformly bounded by §4 since g' also vanishes near zero. By (15) the bound gives H¹ control of Ωₙ locally throughout each open half-plane. Consequently Ω is locally H¹ there, Ψ is locally H³ by Poisson regularity and V is locally H², hence continuous. Passing to the weak equation in (16) yields V·∇Ω = 0 almost everywhere off the axis.

### 5.2. What a closed level permits

We detail a selection argument for the limiting vorticity. It gives

    ∇Ω = −q² 1_{Ω≠0} ∇Ψ      almost everywhere off the axis.      (18)

Work separately in either open half-plane. Almost every stream value is regular there. Here is a direct justification in the present regularity. On a compact interior region Ψ is C¹ with second derivatives in Lᵖ for some p > 2 by H³ regularity. In a square of side d meeting the critical set, the oscillation is at most C d^(2−2/p) times the Lᵖ norm of its Hessian on that square, by Morrey applied to ∇Ψ. Sum over a mesh of such squares using Hölder and O(d⁻²) squares. The resulting bound is C times the Lᵖ norm of the Hessian on a shrinking neighborhood of the compact critical set. This tends to zero by Sobolev locality applied to ∇Ψ. An interior exhaustion suffices. Also Ω vanishes almost everywhere on the critical set.

On regular level charts, the C¹ change of variables using Ψ as one coordinate and the equation V·∇Ω = 0 imply Ω is constant along almost every level segment, with its value an H¹ function of the level locally. Indeed in relatively compact rectangular charts the tangential weak derivative vanishes, and the assertion follows by slicing. Choose countably many such charts. The continuous one-dimensional representatives agree on overlaps by continuity and almost everywhere equality. By coarea, for almost every regular t ≠ 0,

    ∫_{Ψ=t} |Ω|² / |V| dℓ < ∞.

Since V is bounded, a connected component carrying a nonzero value has finite length. It is a closed subset of the plane by continuity and the nonzero level, and is bounded by its length. It is a compact regular simple closed curve, since it is a connected embedded one-manifold without boundary. To form an annular tube, choose a smooth vector field with positive dot product with ∇Ψ on the curve and in a neighborhood. Flow for short times from the curve, stopping on two nearby values of Ψ. Compactness and strict monotonicity along the flow give an annulus bounded by regular levels. The levels there are connected circles. In this tube Ω = F(Ψ) with F locally H¹ in the level parameter by the charts just described.

Choose a smooth primitive H whose derivative is supported strictly between the tube's bounding values. Use H(Ψₙ) on the tube, continued by the respective constants on both sides, subtracting the outside constant. For large n this is a compact smooth test by uniform convergence and the strict gaps at the boundaries. Its entire support avoids the force. Indeed the closed curve and its filled interior lie strictly in the same half-plane, since the opposite half-plane and the axis connect to infinity. The tube can be taken with the same property. Test (16), cancel transport and divide by εₙ. Using Ωₙ = −ΔΨₙ in the drag term gives

    0 = ∫_{tube} H'(Ψₙ) (∇Ωₙ + qₙ² ∇Ψₙ)·∇Ψₙ.

This version of the cycle test uses no extra condition on pressure. Pass by (17), weak gradient convergence for the curl and strong convergence for ∇Ψₙ. Coarea gives

    0 = ∫ H'(t) (F'(t)+q²) (∫_{Ψ=t in tube} |∇Ψ| dℓ) dt.

The weight is positive and H' arbitrary, so F' = −q² almost everywhere. The open tubes have a countable subcover of their union. Coarea away from the critical set, followed by locality on {Ω = 0}, now gives (18).

### 5.3. Horizontal derivatives exclude every nonconstant profile

The horizontal direction is tangent to the entire possible jump set. Let W = V₂. By (18), ∂xΩ = q² 1_{Ω≠0} W off the axis. Therefore

    ∫ Ω ∂xW ≤ 0.                                                  (19)

For a justification, integrate by parts in x with a nonnegative radial cutoff of radius T equal to one on the inner disk, and an additional cutoff in y excluding |y| ≤ δ. The bulk term is nonpositive. There is no derivative of the y cutoff. Its removal is justified at fixed T by local integrability. The radial error is at most C∥V∥∞ times the L² norm of Ω on T < |z| < 2T, hence goes to zero. The left side converges by Cauchy–Schwarz.

On the other hand incompressibility gives

    ∫ Ω ∂xW = ∫ |∂x V|².

Indeed Ω ∂xW − |∂x V|² = det ∇V, whose integral is zero. For the latter use div(V₁ ∂yV₂, −V₁ ∂xV₂) by local approximation and the same radial cutoff bound with ∇V in place of Ω. Thus V is independent of x. Finite gradient integral on the entire plane makes V constant. This argument permits a discontinuity of Ω across the axis and requires no jump trace.

## 6. Identification, including b = 0

Return to the sequence of §4, writing mₙ(r) for its mean. At sₙ = Rₙ the scaled perturbations have bounded global L² norm by (3). By §5 every limit is constant and its difference from B belongs to L² of the plane, hence the constant equals B. Local weak H¹ trace then gives mₙ(Rₙ) → b. More generally, for any integers lₙ → ∞ with lₙ ≤ n,

    max_{lₙ≤j≤n} (mₙ(2ʲ) − mₙ(2^(j+1))) → 0.                      (20)

Otherwise an offending dyadic rescaling would have a subsequential constant limit by §5 and hence equal limiting means at radii one and two, a contradiction.

If a > b, use convergence at fixed circles and then a diagonal choice lₙ → ∞, lₙ < n, with mₙ(2^lₙ) → a. Put c = (a+b)/2 > 0. The first index after lₙ with mean ≤ c is at most n for large n. Through the index immediately preceding it the means are ≥ c and the sum of drops is at least a−c−o(1). This contradicts (20) and the interval lemma. Thus a = b, proving the theorem. In particular the argument for b = 0 would only divide by a positive intermediate speed if a mismatch actually existed.

## 7. Scope checks and literature

- The drag is constant in space at each finite n and tends to zero. Its energy controls the perturbation in L² after rescaling by R. The physical L² bound can grow with R. We make no assertion of uniqueness, a decay rate, an exterior wall condition or an energy equality at the zero limit.
- Oddness alone permits reverse-signed production. The axial distribution −h(x)δ₀(y)e for nonnegative nonzero h tests negatively in (1), even though its curl vanishes on each open half-plane. A smooth force of positive resultant with changing curl sign is also outside the theorem. For counterflow the estimate Ψ ≥ b y no longer forces a one-signed stream in a half-plane. The proof does not extend to that case.
- The [published force paper](https://link.springer.com/article/10.1007/s00220-022-04504-9) and the [2023 survey](https://link.springer.com/article/10.1007/s00021-023-00792-w) are the two sources listed by the problem. We use the section numbering of the force preprint above. [Zhang, Theorem 1.1](https://arxiv.org/pdf/2612.42065) gives an energy criterion for nonzero imposed flow past obstacles. [Watanabe, Theorem 1.1 and introduction](https://arxiv.org/pdf/2612.41203) concern perturbations of a nonzero flow with a smallness regime. Neither result is used to infer this signed-force theorem. For broader context on selection around closed streamlines see [Gui, Xie and Xu](https://arxiv.org/abs/2601.08647).
- Standard results used in their usual forms include Sobolev embedding, compactness, traces, Sobolev locality and coarea, Poincaré inequalities, the divergence right inverse on disks, local Stokes and Poisson regularity, the Helmholtz projection and scalar elliptic estimates, maximum principles and Brouwer's theorem. These background tools were not separately audited against their original publications. The specialized external convergence input is identified in §4. The proof supplies its own annular and profile arguments with explicit credit in §1.
