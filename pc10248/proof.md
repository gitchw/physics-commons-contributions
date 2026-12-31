# Final motions with bounded blocks and separating centers

Use the units G = 1 and the acceleration kernel

    K(x) = −x / |x|³,                 q_i'' = Σ_{j≠i} m_j K(q_i − q_j).

All masses are positive, the total center of mass is at rest at zero, and
time is directed towards +∞. A speed of separation below means the norm of
the relative velocity. In the escaping cases proved here the derivative of
the distance also has the corresponding limit.

## 1. Results and scope

**Theorem 1 (conditional classification).** In any dimension d ≥ 2, suppose a
classical collision-free solution on [t₀,∞) has the following property.

> For each pair the distance is uniformly bounded or tends to infinity.

Bounded distance defines equivalence classes, called blocks. The velocity of
the center of each block has a finite vector limit. Group the blocks by equal
limits. Then

- within a nonsingleton block the motion is ℬ,
- between distinct block centers in the same group it is 𝒫,
- between centers in different groups it is ℋ, also for the group centers.

No lower bound on distances inside a block is assumed. In particular the
hypothesis specifies neither a rate of divergence nor a decay rate for
external forces. Section 2 gives a quantitative velocity estimate.

**Theorem 2 (realization).** Fix N ≥ 4 and *any* positive masses. Partition
the labelled particles into nonempty blocks a, then partition the blocks
into nonempty groups g. Every such pair of partitions is realized as in
Theorem 1 by a planar Newtonian solution on a future half-line, with all
pair distances bounded away from zero. This gives examples in each d ≥ 2
by isometric inclusion. A level with one child imposes no separation.

Here are the data that may be specified simultaneously in a common plane.
Write M_a for the mass of block a and W_g for that of group g.

1. Give the groups pairwise distinct velocities V_g and arbitrary vectors
   D_g with Σ W_g V_g = Σ W_g D_g = 0. For just one group both are zero.
2. Inside each group choose **any** collision-free planar configuration
   (A_a) of its block centers satisfying

       F_a(A) := Σ_{b≠a in g} M_b K(A_a − A_b) = −(2/9) A_a.       (1)

   This includes A_a = 0 for a lone block. Each such configuration is
   centered by cancellation. Existence for all block masses follows below.
3. In each nonsingleton block choose an ordering, a signed angular frequency
   ω ≠ 0 and a phase φ independently. Let s_i be the ordered collinear
   configuration in that block with center zero and acceleration −ω² s_i.
   For a singleton take internal position and velocity zero.

Let C_a be the actual block center, x_i = q_i − C_a, J the positive quarter
turn, n(θ) = (cos θ, sin θ) and

    B_g = −Σ_{h≠g} W_h K(V_g − V_h).

For some δ in (0,1/3) the solution satisfies, for a in g and i in a,

    C_a = V_g t + B_g log t + D_g + A_a t^(2/3) + y_a,
    |y_a| + t |y_a'| = O(t^(−δ)),                                  (2)
    x_i  = s_i n(ωt + φ) + O(t^(−1/2)),
    x_i' = ω s_i J n(ωt + φ) + O(t^(−1/2)).                         (3)

There is no condition on ratios of frequencies, on stability of the
rotations or on nondegeneracy of (1). We prescribe asymptotic data, leaving
the starting configuration free.

In particular for four arbitrary masses we can split into two binaries
and take a single group. If e is a unit vector, let
L = (9(M_1 + M_2)/2)^(1/3), A_1 = M_2 L e/(M_1 + M_2) and
A_2 = −M_1 L e/(M_1 + M_2). Their centers separate parabolically while
both internal circular motions have independently specified limiting
phases and signed frequencies. Another four-body choice uses blocks of
sizes 2, 1, 1 and groups consisting of the first two blocks and the last
block. This realizes ℋ, 𝒫 and ℬ together. Internal rotations need not
allow the *individual* interblock relative speeds to converge. The ℋ and
𝒫 labels here refer to centers, as permitted in the question. For example,
take four unit masses, two binaries in one group, frequencies 1 and 2,
and zero phases. Their orbital radii are r₁ = 2^(1/3)/2 and
r₂ = (2/4)^(1/3)/2 by balancing the two-body forces. Choose the
positive-offset particle in each binary. By (2)–(3) their relative
speed tends to |r₁ − 2r₂| along t = 2πk and to r₁ + 2r₂ along
t = 2πk + π. These differ, even though the relative speed of the centers
tends to zero.

For clarity, write D(t) for the maximum pair distance of the subsystem
under consideration. The problem's 𝒪𝒮 requires limsup D = ∞ and finite
liminf D. Its 𝒮ℋ requires D(t)/t → +∞. In the sector of Theorem 1,
every fixed subsystem either has bounded diameter or has D(t) → ∞,
and every position is O(t) by the center velocity limits and bounded
offsets. Thus neither 𝒪𝒮 nor 𝒮ℋ occurs here. The classifications respect
the fewer-body restrictions. The case outside our hypothesis includes
trajectories with a pair that repeatedly returns to finite distance and
also gets arbitrarily far apart. Such a pair need not be a dynamically
decoupled subsystem. We make no reduction of all such trajectories to
the 𝒪𝒮 label and no claim of full classification or realization.

## 2. Uniform control of velocity change

Here is a useful estimate for n centers X_i on any compact interval I.
Suppose their masses are positive, their separations are at least R > 0
and

    X_i'' = Σ_{j≠i} g_ij + e_i,       m_i g_ij = −m_j g_ji,
    |g_ij| ≤ A / |X_i − X_j|²,       E = ∫_I max_i |e_i| dt.

Take A > 0. For a constant C_n depending only on n,

    max_i sup_{s,t in I} |X_i'(s) − X_i'(t)| ≤ C_n H,
    H = E + √(A/R).                                                    (4)

For n = 1 take C_1 = 1. Induct with nondecreasing constants. Put
L = 16n(2 + 8n²) C_{n−1}. At any time the velocity diameter is the largest
norm of a pairwise velocity difference. If it stays below L H,
each velocity differs from the mass average by at most L H. The average
changes by at most E by cancellation. Thus C_n = 2L + 1 works.

Otherwise choose an anchor time with diameter D ≥ L H. Connect two labels
if their velocities there differ by less than D/n. The graph is disconnected
since a simple path has at most n−1 edges. Follow the interval from the
anchor, in either direction, until a velocity first changes from its anchor
value by D/(4n), or up to the endpoint. For a pair in different components,
project X_i − X_j onto the unit direction of its relative velocity at the
anchor. The projected coordinate u has derivative at least D/(2n)
throughout this interval. Hence

    ∫ |g_ij| dt ≤ (2n A/D) ∫_ℝ du / max(R²,u²) = 8n A/(D R).

For each component, include all forces from other components in its
external term. Even summing over all ordered pairs gives an additional
impulse at most 8n³ A/(D R) ≤ 8n² H, since D ≥ n H and A/R ≤ H². By induction each
velocity in the component changes by at most

    C_{n−1} (1 + 8n²) H < D/(4n).

There is no first exit in either direction. Comparing through the anchor
now proves (4) with the indicated C_n on all of I.

For Theorem 1 the triangle inequality gives the equivalence relation.
The distance between any two distinct block centers tends to infinity,
as all offsets from their centers are bounded. On a sufficiently late tail
every interblock particle distance is at least half its center distance.
The actual acceleration of center a due to block b therefore has norm
at most 4 M_b / |C_a − C_b|², and the two total forces cancel. Apply (4)
to these centers with E = 0 and R the infimum of the center separations
on the tail. This R tends to infinity. The bound on every finite subinterval
makes each velocity Cauchy at infinity. With one block the conclusion is
immediate from the frame condition.

If limiting velocities differ, integration gives displacement equal to
the velocity difference times t plus o(t). If they agree, relative speed
tends to zero and divergence is already known. Mass averaging gives the
same limiting velocity for each group as for its blocks. This proves
Theorem 1, including the assertions about radial speeds.

## 3. Ordered rotating configurations and their spectrum

For positive masses in a prescribed order minimize

    Σ_{i<j} m_i m_j /(s_j − s_i) + (κ/2) Σ_i m_i s_i²

on s_1 < ... < s_k, with κ > 0. The function diverges at collisions
and at infinity. Its positive definite Hessian gives uniqueness and the
critical equations give acceleration −κ s_i and zero mass mean. Taking
κ = 2/9 supplies (1) on a line. Taking κ = ω² gives the internal data
of Theorem 2. The following detail will ensure bounded linear evolution
on the purely imaginary modes after phase reduction.

For an internal block with at least two particles, define the operator on
scalar label vectors by

    (P v)_i = Σ_{j≠i} m_j (v_i − v_j)/|s_i − s_j|³.

It is self-adjoint for the mass inner product, annihilates constants and
has P s = ω² s. On the mass-centered space its smallest eigenvalue is
ω² and is simple. Indeed consecutive differences Δv_i = v_{i+1} − v_i
identify that space with the space of gaps. The matrix Q = Δ P Δ⁻¹
has negative off-diagonal entries. To compute column j apply P to a
step equal to 0 up to j and 1 thereafter. Subtracting its mass mean
has no effect. On the left side the negative sum over the right side
strictly decreases as i increases. On the right side the positive sum
over the left side also strictly decreases. This proves the sign away
from gap j. With D = diag(Δs_i) positive, D⁻¹ Q D
has row sums ω² and the same signs. For any real
eigenvector, change its sign if needed so its maximum is positive.
At a maximizing coordinate the eigenvalue is at least ω², with equality
only for a constant vector. Self-adjointness of P gives the asserted
simplicity, also immediate for two particles.

## 4. The equations for centers and internal forces

We now prove Theorem 2. For each center set C_a^0 to the expression in
(2) without y_a. Work with centered y, so Σ M_a y_a = 0. The leading
centers are also centered by (1) and cancellation for B_g. Constants in
estimates below may depend on all prescribed data. We take t sufficiently
large and |y| ≤ 1. Take block-centered internal offsets x in a fixed
ball containing the intended rotations. All configurations used to
estimate interblock forces stay separated on this domain.

Write F for the product of the within-group center fields in (1) and
H = DF(A) on centered vectors. The exact center equations have the form

    y'' = t^(−2) H y + f(t,y,x),          |f| ≤ C t^(−7/3).          (5)

The external acceleration on particle i minus the external acceleration
on its own block a is denoted by E_i. With a in g set

    S_a = Σ_{b≠a in g} M_b DK(A_a − A_b),
    DK(v) = 3 v vᵀ/|v|⁵ − Id/|v|³.

Then S_a is symmetric and

    E_i = t^(−2) S_a x_i + e_i(t,y,x),   |e_i| ≤ C t^(−8/3).        (6)

Both remainder bounds hold also for first derivatives in y,x along
the indicated centered spaces.

To see this, let R = C_a − C_b. Sum m_j K(R + x_i − x_j) over j in b
and take the mass average over i in a for the center equation.
The constant term is M_b K(R). The linear term vanishes in this average,
while before averaging it is M_b DK(R) x_i. The quadratic remainder
and its derivatives in the bounded offsets are O(|R|^(−4)), since
D^k K is O(|R|^(−2−k)). A center derivative gains another inverse
distance on the Taylor remainder. This proves the same estimates for
the difference from the average. Within g the center difference is
t^(2/3)(A_a − A_b) + y_a − y_b. Thus the point-mass force sums to

    t^(−4/3) F(A) + t^(−2) H y + O(t^(−8/3)),

and the differential of each kernel is its leading t^(−2) term plus
O(t^(−8/3)). Across groups R = t(V_g − V_h) + O(t^(2/3)), so these
forces sum to −B_g t^(−2) + O(t^(−7/3)) and their differentials are
O(t^(−3)). The first terms exactly match the second derivatives in
C_a^0. These Taylor estimates give (5) and (6) including the derivatives.
All sums preserve the required mass constraints.

## 5. Internal coordinates

We suppress the block index. In the block-centered label space let π
be the mass projection coefficient along s, namely

    π z = (Σ m_i s_i z_i)/(Σ m_i s_i²),     Π z = z − s π z.

These apply componentwise to planar vectors. With e = (1,0), R_θ the
rotation through θ and ν = h/r², write position and inertial velocity as

    x  = R_θ (s r e + w),
    x' = R_θ (s (p e + (h/r) J e) + u),       π w = π u = 0.        (7)

Here r > 0 and θ are polar coordinates of π x. The variables w,u have
zero mass mean. Write G for the internal Newtonian acceleration as a
function of offsets, and set

    Z = G(s r e + w) + R_(−θ) E,        Z_0 = π Z.

Differentiate (7), using equivariance of G and the two projections.
The exact first-order equations are

    θ' = ν,                 r' = p,
    p' = h²/r³ + e · Z_0,   h' = r (J e) · Z_0,
    w' = u − ν J w,         u' = Π Z − ν J u.                      (8)

Indeed the parallel and perpendicular projections of the acceleration
of r n(θ) are p' − h²/r³ and h'/r. This also verifies reconstruction
of the Newton equations from (8).

Let Y = (ρ,p,k,w,u) with ρ = r − 1 and k = h − ω. At w = 0 the internal
acceleration is −ω² s e/r². Its differential at s e on a variation w
is (2P w_x, −P w_y), where subscripts denote spatial components.
It preserves the label complement of s by self-adjointness. With no
external force the linearization for Y at zero is consequently

    L Y = (p, −ω²ρ + 2ω k, 0, u − ω J w, (2P w_x, −P w_y) − ω J u).  (9)

The three scalar variables give distinct eigenvalues 0, ±iω. On a
P-eigenvector in the complement with eigenvalue λ > ω², eliminating
u in a mode of exponent σ gives the matrix

    ( σ² − ω² − 2λ       −2ωσ        )
    (     2ωσ          σ² − ω² + λ   ).

Its determinant is

    σ⁴ + (2ω² − λ) σ² + (ω² + 2λ)(ω² − λ).                          (10)

As a quadratic in σ² it has two distinct real roots of opposite signs.
Thus each such four-dimensional mode space has one growing, one decaying
and two simple imaginary modes. Repeated λ cause only direct sums in a mass-orthogonal eigenbasis.
In particular the exponential of L is bounded on its imaginary and zero
modes in both time directions. For a binary the complement is absent.

## 6. Removing the leading tide

Keep (8) for θ. Use Y and θ for the lists over all nonsingleton blocks,
and L for the direct sum of (9). Within a sufficiently small fixed
neighborhood of Y = 0, formulas (6)–(9) give

    Y' = L Y + t^(−2) b(θ) + N(Y) + t^(−2) U(Y,θ) + R(t,y,Y,θ).    (11)

The internal nonlinear term N is smooth, independent of θ and vanishes
to second order. U is smooth, periodic in the angles and U(0,θ) = 0.
The remainder R is O(t^(−8/3)) including its first state derivatives.
Indeed these are respectively the nonlinear part of the unforced
rotating equations, the change in the S_a term from Y = 0, and the
projected errors e_i in (6). At Y = 0 the leading tide has label factor
s and hence no complementary projection. In one block it gives

    b = (0, α + l, v, 0, 0),
    α = tr(S_a)/2,      l = n(θ) · S_a n(θ) − α,
    v = J n(θ) · S_a n(θ).

Symmetry gives
dl/dθ = 2v and d²l/dθ² = −4l. In particular the mean tangential term
vanishes. The periodic vector

    P₀(θ) = ((α − 2l/3)/ω², −4v/(3ω), l/(2ω), 0, 0)

satisfies the exact identity

    ω dP₀/dθ = L P₀ + b.                                             (12)

The first component gives −4v/(3ω), the second 8l/3 and the third v.
This computation uses only the three scalar modes even if some other
mode has frequency 2|ω|.

Make the substitution

    Y = z + t^(−2) P₀(θ),       θ = ω t + φ + ψ

blockwise. The equations become

    ψ' = d(Y) := h/r² − ω,
    z' = L z + Q,
    Q = N(Y) + t^(−2) U(Y,θ) + R + 2 t^(−3) P₀(θ)
        − t^(−2) (dP₀/dθ) d(Y).                                     (13)

The product in the last line uses the derivative with respect to all
angles, block by block. Equation (12) is evaluated at the actual angle.
Thus a slowly decaying error in the angle does not reintroduce the
leading tide as a source for z.

## 7. A simultaneous solution on a half-line

Use integral right inverses for the linear parts of (5) and (13). Details
are given since ordinary double integration to infinity need not invert
the center equation with the required weights.

For (5) put τ = log t and X = (y,t y'). Then

    dX/dτ = M X + (0,t² f),        M = [ 0   Id ]
                                       [ H    Id ].                  (14)

Work on the centered subspace. Choose 0 < δ < 1/3 with no eigenvalue of
M of real part −δ. There are only finitely many excluded choices.
For a given forcing F = (0,t² f), let P₋ and P₊ be the spectral projections
for real parts less and greater than −δ. With τ₀ = log T put

    X(τ) =  ∫_{τ₀}^τ exp(M(τ−s)) P₋ F(s) ds
           −∫_τ^∞ exp(M(τ−s)) P₊ F(s) ds.                            (15)

The real invariant spaces can be used by pairing conjugate modes.
After multiplying by exp(δτ), the kernels are those of M + δ Id on
their decaying half-lines. They are integrable, including any polynomial
factors from Jordan blocks. Consequently

    sup t^δ |X| ≤ C sup t^(2+δ) |f|.

For z use the same forward integral from T on the negative-real-part
space of L and backward integral from infinity on the other modes, now
in physical time. The latter exponential is bounded by Section 5. For
the stable part, convolution of exp(−c(t−s)) with s^(−8/3) over [T,t]
is O(t^(−8/3)) uniformly for T ≥ 1, by splitting at t/2. Thus

    |z_out(t)| ≤ C t^(−5/3) sup_{s≥T} s^(8/3) |Q(s)|.                (16)

For ψ take −∫_t^∞ d(Y(s)) ds. Empty variables or spaces require no
inverse.

For clarity, define the fixed-point map on the closed unit ball of
continuous triples on [T,∞) in the norm

    sup_{t≥T} max( t^δ |X|, t^(3/2) |z|, t^(1/3) |ψ| ).

Use y equal to the first component of input X. Compute the offsets from
(7) and (13), the exact remainders of (5) and (13) at the input, and
apply the three integral operators to produce the output. All inputs
lie in the neighborhoods used above for large T. In particular the
derivation of the remainders uses the vector field, without requiring
differentiability of input functions.

Here are explicit uniform bounds. For two inputs let Δ denote a
difference, with norm distance b₀. Throughout the ball,

    |Y| ≤ C t^(−3/2),      |ΔY| ≤ C t^(−3/2) b₀,
    |Δθ| ≤ t^(−1/3) b₀,    |Δx| ≤ C t^(−1/3) b₀.

The difference of the periodic correction in Y carries a factor t^(−2).
For each row the following bound holds both for the value and for the
difference divided by b₀ when b₀ > 0.

    f                       C t^(−7/3)
    N(Y)                    C t^(−3)
    t^(−2) U(Y,θ)           C t^(−7/2)
    R                       C t^(−8/3)
    2 t^(−3) P₀             C t^(−3)
    t^(−2) P₀' d(Y)         C t^(−7/2)
    d(Y)                    C t^(−3/2)

Indeed Section 4 bounds the derivatives for the first and fourth rows,
DN = O(|Y|), and the angular derivative of U vanishes at Y = 0. The
other bounds follow from smoothness and periodicity. In particular
Q has the bound C t^(−8/3) in both estimates. Equations (15), (16)
and the angle integral now bound the output norm and Lipschitz
constant by

    C ( T^(δ−1/3) + T^(−1/6) ).                                      (17)

The weighted continuous function space is complete by rescaling to the
supremum norm. Choose T so (17) is less than one. The contraction theorem gives a
fixed point. Differentiating the absolutely convergent integral formulas
locally gives (14) and (13), with X's second component equal to t y'.
Thus (7)–(8) and (5) reconstruct the exact Newtonian motion. The
centering constraints were retained throughout, so total momentum is
zero. Finally the angle integral improves ψ to O(t^(−1/2)). In (7) the
changes in r,p,h,w,u are O(t^(−3/2)) from their rotation values. The
phase shift therefore gives the error bound for both rows in (3).

## 8. Future existence and labels

The functions are defined on all of [T,∞). Inside a block every distance
converges to |s_i − s_j| > 0. Between blocks, bounded offsets and (2)
give divergent distances. Increasing T if necessary gives one positive
lower bound for all pairs. The initial state at that finite T is admissible.
A time translation gives a half-line starting at any requested epoch
(the profile parameters in (2)–(3) use the original clock).

In one group distinct centers have leading difference
(A_a − A_b) t^(2/3) and velocity difference
(2/3)(A_a − A_b) t^(−1/3) + O(t^(−1−δ)). Across groups the leading
velocity difference is V_g − V_h ≠ 0. This proves the claimed
partitions and labels directly. The group-center conclusions also follow
by averaging (2). The all-bounded case has a single rotating block.
No oscillatory behavior is assigned to an asymptotically isolated pair.
There is no claim about typicality, past motion, or Hausdorff dimension.
