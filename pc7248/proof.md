# Periodic directions in every sufficiently late short interval

## 1. Statement and scope

Let M be a closed smooth surface. Write S_g M for its unit tangent bundle and φᵗ
for the unit-speed geodesic flow of a fixed smooth Riemannian metric g. Use any
smooth auxiliary Riemannian distance d on S_g M. Count closed geodesics by
their images, with the period measured on the primitive orbit.

**Theorem.** On a residual set of metrics in the C∞ topology, every nonempty
open U in S_g M contains a hyperbolic periodic vector z with the following
property. For each 0 < ε < 1 there are c > 0 and T₀ such that for **every
real T ≥ T₀**, at least exp(cT) geometrically distinct hyperbolic closed
geodesics have an oriented lift with some initial state w in U satisfying

    T < least period of w < T + exp(−c√T),
    d(φᵗ w, φᵗ z) < exp(−cT)   for |t| ≤ (1−ε)T/2.             (1)

The constants can depend on g, U, z, d and ε. One z works for all ε.
The assertion concerns a dense set of centers z. It gives no uniform rate
in the size of U and asserts no estimate at an arbitrary preassigned center.

Taking any neighborhood of a prescribed position and **oriented** direction
for U gives the density in PC-7248. Liu and Ures [LU, Theorem B] already
give that qualitative conclusion with arbitrarily large least periods.
We use it as an input. The additional claim is the simultaneous period,
multiplicity and phase control in (1). No new proof of [LU] is claimed.
Reference keys appear in [README.md](README.md).

## 2. Obtaining a transverse homoclinic in each open set

We first justify the following condition on a residual set of smooth metrics.
Every nonempty open subset of the phase space contains a point off a hyperbolic closed orbit
where that orbit's stable and unstable manifolds meet transversely (modulo
the flow). Call such a point a transverse homoclinic point.

Identify all S_g M with the fixed bundle of positive rays in TM by taking
the g-unit representative. In particular, opposite velocities remain distinct.
For each member U of a countable open basis on this bundle, existence of a
transverse homoclinic point in U is C²-open among metrics. Indeed the vector
fields vary in C¹, a hyperbolic periodic orbit and its local invariant manifolds
persist, and the intersection can be seen on a transverse disk by following
these local manifolds for fixed finite times. Transversality persists on that disk.

For density, take any nonempty C∞-open set of metrics. By [LU, Theorem B,
r = ∞], take a smooth bumpy metric in it with a periodic ray in U. This orbit
is nondegenerate. A C² neighborhood retains a periodic ray in U by the
implicit function theorem on a local section. Take a sufficiently large
**finite** integer r ≥ 5 and a Cʳ ball about the metric contained in this
neighborhood whose smooth members are in the original open set. This uses
compactness of M and the definition of the smooth topology.

Use the finite-regularity generic result of Contreras and Oliveira [CO,
Theorem A and the paragraph on elliptic orbits on p. 4, based on CP,
Theorem 2.5]. For Cʳ-generic metrics the closure of the homoclinic orbits
equals the closure of the periodic orbits, with transverse intersections
by the Kupka–Smale condition. In detail, a hyperbolic orbit has a homoclinic
by Theorem A, and is approached along that homoclinic. At an elliptic orbit
the generic twist condition gives accumulating hyperbolic periodic orbits
as described on p. 4. The nonresonance condition excludes parabolic returns.
Choose such a Cʳ metric in the ball. It has a transverse homoclinic point
in U. Smooth approximation in Cʳ preserves this open property and stays
in the ball. This proves smooth density without restricting a residual set
in a coarser topology to the smooth subspace.

Intersect these open dense sets over the basis. Both surface results allow
nonorientable M. For a disconnected compact surface take the product over
its finitely many components, pulling back the open dense sets under the
coordinate projections.

Fix one of the resulting smooth metrics and an arbitrary U. From now on
the metric stays fixed. Its contact form α at (x,v) evaluates a tangent
vector ξ as g(v,dπ ξ), with π the base projection. The geodesic field is its
Reeb field, so the flow preserves α and α takes the value 1 on its generator.
The contact form and its invariant area on transverse disks come directly
from g. No perturbation of an abstract contact form is involved.

## 3. A first return with two branches

We give details because coding an iterate of a return could obscure the
least flow period. Fix a transverse homoclinic q in U from Section 2,
asymptotic to a hyperbolic periodic orbit Γ. Take a small transverse disk D
through q inside U, away from Γ. We construct a compact set in D coded
bijectively by the two-sided full binary shift, with the shift corresponding
to the **first** return F to D. Write τ for the return time.

### Local passage

On a small section S through Γ the once-around map P has a saddle fixed
point. Use smooth coordinates (x,y) with unstable axis y = 0 and stable
axis x = 0, obtained by straightening the local invariant curves. At the
origin the derivative is diagonal, with the x multiplier of modulus > 1
and the y multiplier of modulus < 1. The cross equations for one step are

    xᵢ = f(xᵢ₊₁,yᵢ),     yᵢ₊₁ = h(xᵢ₊₁,yᵢ).

These follow by solving the first coordinate of P for xᵢ, then substituting
in the second. On a small closed square the pair (f,h) maps into its
interior and has derivative of sup-operator norm ≤ ρ < 1. Invariance gives
f(0,y) = h(x,0) = 0. Shrink the square so the flow tubes of all these
single steps miss D.

For a passage of m steps, prescribe y₀ = a and xₘ = b in the square's
coordinate intervals. Simultaneously updating all remaining entries by
the cross equations is a contraction of their product in the sup norm.
There is a unique passage, and its other endpoints

    x₀ = Xₘ(a,b),     yₘ = Yₘ(a,b)

converge to zero in C¹ as m increases. Here are estimates for that assertion.
The equations give |xᵢ| ≤ ρ^(m−i)|b| and |yᵢ| ≤ ρ^i |a|. First derivatives
of all entries in (a,b) are uniformly bounded by the contraction estimate
(or the geometric series for the inverse linear system). Smoothness and
the axis identities give |∂₂ f(x,y)| ≤ C|x| and |∂₁ h(x,y)| ≤ C|y|.
Iterating the differentiated first equation backwards gives a bound
C′(ρ^m + mρ^(m−1)) on DXₘ. Iterating the second forwards gives the same
bound on DYₘ.

### The excursions and their order

Choose a late incoming hit of the homoclinic on the local stable axis of S,
and an early outgoing hit on its local unstable axis, both interior to the
square and different from the saddle. Flow along these fixed finite parts
of the homoclinic to obtain section diffeomorphisms A from near q to near
the incoming hit and B from near the outgoing hit to near q. The passage
starts at A(p) and ends at B⁻¹(p′) for successive points p,p′ in D.
The functions

    u(p) = x(A(p)),     v(p) = y(B⁻¹(p))

are coordinates centered at q. Their zero curves are the two transverse
homoclinic branches. Use a small closed coordinate square about q within D.

The two finite flight segments meet D only at their respective q endpoints
after D is shrunk. Indeed outside a short flow box at q the compact segments
avoid q by nonperiodicity, and the box gives uniqueness at the endpoints.
This remains true for nearby endpoints. In the intermediate part the flow
stays in the single-step tubes near Γ. Thus each passage described below
gives the first return to D. To distinguish passage lengths, choose the
incoming neighborhood in S so small that its image by P misses itself.
This is possible since the incoming point is on the stable axis off Γ.
If a given p followed both an m and an m+1 passage with the same first
return p′, the common start A(p) and end B⁻¹(p′) would give
Pᵐ(A(p)) = Pᵐ⁺¹(A(p)), impossible for an injective local map with a
nonfixed start. Here one can take P injective on the small neighborhood
of the saddle, including all the intermediate points.

For either m = m₀ or m₀+1, the equations for consecutive points are

    u(p)  = Xₘ(y(A(p)), x(B⁻¹(p′))),
    v(p′) = Yₘ(y(A(p)), x(B⁻¹(p′))).                         (2)

The right sides map the product of the coordinate squares into an arbitrarily
small inner square and have arbitrarily small C¹ norm for m₀ large. Fix m₀
so their Lipschitz constant is at most κ < 1/10 in the sup norm. Label the
two choices by 0,1 respectively.

### Coding and curves

For a bi-infinite word s, update u(pᵢ) and v(pᵢ₊₁) for every i with (2)
and the symbol sᵢ. This contraction on bounded sequences has a unique fixed
sequence. Denote p₀ by p(s), and the shift by σ, with (σs)ᵢ = sᵢ₊₁.
Then Fp(s) = p(σs). First return to the same disk is injective on returning
points by uniqueness of the previous hit. Together with the distinction
between the two passages this proves injectivity of the coding.
If words agree on indices −k through k, the first k updates from the
same constant initial sequence agree at 0, whence the distance of the two
points is O(κ^k). The coding image is compact. The two branches are smooth
near their coded points, since the flights are finite and transverse and
have no intermediate hits of the closed disk. Consequently the roof
r(s) = τ(p(s)) is bounded above and below by positive constants, and

    |r(s) − r(s′)| ≤ C κ^k   for agreement on [−k,k].          (3)

For a fixed future (indices ≥ 0), solve (2) on i ≥ 0 with v(p₀) free.
This gives a stable graph u = u(v). For a fixed past (indices < 0), solve
on i < 0 with u(p₀) free, giving an unstable graph v = v(u). The graphs
are C¹ by the contraction implicit function theorem on bounded sequences.
Indeed there are only two smooth update rules on compact squares, so the
coordinatewise updates are continuously differentiable with uniformly
bounded second derivatives, and the derivative in the unknowns has norm
≤ κ. Changes of size δ in the free parameter change the entire solution
by at most δ including that parameter, by (2). Thus slopes are at most κ.
The stable arcs contract under forward iteration and the unstable arcs
under backward iteration. Their free coordinate differences are at most
κ times the preceding differences
at each step. For instance, the stable tail starting at i has sup difference
at most |Δv(pᵢ)|, so |Δv(pᵢ₊₁)| ≤ κ|Δv(pᵢ)|. The same argument with
u works in reverse. These arcs follow the given branches even between
coded endpoints by the one-sided passage construction.

At a periodic word the two transverse tangent lines are invariant for
the period map and respectively contract forwards and backwards. Thus
the corresponding closed orbit is hyperbolic. The constant zero word
gives the promised reference vector z = p(0), with first return time R.
Here and below 0 as a word denotes the all-zero sequence.

## 4. A nonzero change of period at every small scale

For a binary word s of finite support on the integers set

    E(s) = Σⱼ∈ℤ (r(σʲs) − R).

By (3) the tails converge absolutely. E is invariant under index shifts.
Let eᵢ have a single 1 at i. Define, for n > 0,

    Dₙ = E(e₀ + eₙ) − 2E(e₀).

We prove that for some A₁,A₂ > 0 and 0 < λ < 1,

    A₁ λⁿ ≤ |Dₙ| ≤ A₂ λⁿ   for all large n.                  (4)

This is where the contact structure matters. The argument uses the
contact area identity, cf. [FL, Proposition 2.16]. We include the details
for our two-sided return times.

Let β be the restriction of α to the disk. On each branch,

    F*β − β = dτ,

by differentiating F(p) = φ^(τ(p))(p) and using flow invariance and
α(generator) = 1. The two-form dβ is nonvanishing by transversality.
For a stable arc from a to b with a common future, telescope the identity
along its iterates. The final arc integral tends to zero by Section 3, so

    Σⱼ≥₀ (τ(Fʲb) − τ(Fʲa)) = −∫[a,b] β.

For an unstable arc with common past, summing over j < 0 instead gives
+∫[a,b] β. These formulas concern the chosen stable or unstable arcs.

View the four words 0, e₀, eₙ, e₀ + eₙ after shifting by k = floor(n/2),
and call their points a, b, d, f respectively. For n ≥ 2 the first
nonzero index of the pair is now −k and the second is n−k. Thus a→b and d→f
are stable sides, a→d and b→f unstable sides. In the mixed difference
Dₙ the terms with j ≥ 0 after shifting integrate along a→b and f→d,
and the terms with j < 0 along b→f and d→a. Hence

    Dₙ = ∮[a,b,f,d,a] β.

The four arcs form a simple quadrilateral for large n. Opposite sides
belong to different future or past graphs, disjoint by uniqueness of
the itinerary in that time direction. Adjacent graphs meet once by
their slope bounds. Stokes' theorem gives its signed dβ-area.

Here a = z. Write λ for the modulus of the stable multiplier at z.
The unstable multiplier has modulus 1/λ by preservation of dβ.
The distance from a to b is comparable to λ^k, since b is the kth
forward iterate of the fixed nontrivial homoclinic point p(e₀) of z
in the coded map. Likewise d is its (n−k)th backward iterate,
at distance comparable to λ^(n−k). To see the two-sided estimates,
on the local smooth stable manifold of the saddle the map in a signed
coordinate t is t ↦ μt + O(t²) with |μ| = λ. After finitely many
iterations the remaining orbit decays geometrically, and the product
of successive ratios |t_next|/(λ|t|) converges to a positive finite
limit since the deviations from 1 are summable. No iterate equals the
saddle. Apply the same argument to the inverse on the unstable manifold.
The use of local smooth invariant curves here is justified by the ordinary
stable manifold theorem on the smooth zero branch. The all-zero future
and past arcs through z are parts of these curves close to z by contraction.

For clarity, the area is comparable to the product of these distances.
All four sides have lengths O(λ^k). Indeed b→f is horizontal up to slope κ and d→f is vertical up to
slope κ. The inequalities |v(f)−v(b)| ≤ κ|u(f)−u(b)| and
|u(f)−u(d)| ≤ κ|v(f)−v(d)| bound both coordinate differences by
O(λ^k), since κ² < 1. The graph length bounds follow.
Moreover their tangent lines converge uniformly to the appropriate
saddle lines. In fact the stable sides follow the zero branch for n−k
steps, and the unstable sides follow it backwards for k−1 steps
(the symbol at −k can be 1). For
any fixed number J of such steps, all their iterates up to J converge
uniformly to z by continuity. Stable tangents therefore lie in the
inverse image of the fixed vertical cone |du| ≤ κ|dv| under DFᴶ,
and the limiting cone at z shrinks to the stable line as J increases.
It excludes the unstable line before pullback. The reverse argument
uses the horizontal cone for the unstable sides. In linear coordinates
on the saddle lines, rescale about z by λ^(−k). Along any subsequence
one can extract a further subsequence on which the first two adjacent
side vectors from z converge to nonzero vectors on the two axes, by the
distance bounds and n−2k ∈ {0,1}. The rescaled sides tend to straight
segments by the tangent estimate, with f tending to the opposite corner
of the resulting rectangle. The absolute rescaled area thus has a positive
lower bound and finite upper bound. The density of dβ is smooth and
nonzero, so this proves (4), including for negative multipliers.

Choose a fixed integer h ≥ 1 with A₂ λ^h ≤ A₁/2. For each n ≥ n₀ large
enough there are now two choices of equal-length word, with ones at
offsets (0,n) or (0,n+h) and zeros elsewhere. Put the cheaper choice
first in order of E, and call the increment to the other choice dₙ.
For constants a₁,a₂ > 0 we have

    dₙ = |Dₙ − Dₙ₊ₕ|,       a₁ λⁿ ≤ dₙ ≤ a₂ λⁿ.              (5)

Using pairs with different spacings cancels the common cost of the two
isolated excursions. No monotonicity and no sign of Dₙ is assumed.

## 5. Fitting a period to an arbitrary late interval

Choose a fixed integer M₀ with M₀ dₙ₀ ≥ R and
M₀ ≥ a₂/(a₁ λ). Then M₀ dₙ ≥ dₙ₋₁ for n > n₀. At each n from n₀
through N allow M₀ independent copies of the pair in (5). Any target
s in [0,R) can be approximated from below with error < d_N by their
increments. At step n take floor(current remainder / dₙ) costlier
copies. This fits the available copies by the preceding bounds, and
leaves a remainder in [0,dₙ).

We record how well these increments survive in a periodic word. For
each pair use a slot of length n+h+1, starting with the first 1. Take
also one free word W of length K starting and ending in 1. Arrange W
and all slots in a fixed cyclic order with W first and **2N zeros in
each gap**, including the last. Allow p additional zeros in the last
gap. If L₀ is the total length in symbols before the additional zeros,
then

    L₀ = K + Σ[n₀≤n≤N] M₀(n+h+1) + 2N(1 + M₀(N−n₀+1)).

Use E of a finite block to mean E with zeros outside the block. The
actual sum of return times over this cycle differs from

    (L₀+p)R + E(W) + Σ E(chosen slot)                           (6)

by at most C₁(1+N)κ^N, uniformly in the choices of W and slots,
K ≥ 2 and p ≥ 0. Indeed, partition the periodic extension into cells by
cutting each zero gap at its midpoint. On a cell compare with its
own block extended by zeros. At distance j from the nearer cell end
the first possible discrepancy is at least N+j symbols away, up to
a harmless endpoint convention. Estimate (3) and two geometric
series give O(κ^N) per cell. The two omitted infinite tails of the
isolated block also total O(κ^N), since both cuts are at least N zeros
away. This argument puts no bound on the length of the free word or
on the last gap.

Let B be an upper bound for r, including R. For a block of length l,
its lR plus E is ≤ Bl + C₂, by the same geometric tail estimate with
zero buffer. Hence the value H of (6) with cheap slots and p = 0
satisfies

    H ≤ B L₀ + C₂(1 + M₀(N−n₀+1)).

Fix ε from (1). Choose small constants b, a > 0 and take
K = floor(bT), N = floor(a√T). Since L₀ = K + O(N²), for all large T
we can and do ensure H ≤ εT/8 and K ≤ T/(8R). Both choices are
uniform over W. Set θ = max(λ,κ) < 1 and choose δ > 0 with
δ < a log(1/θ). Define

    Δ = exp(−δ√T),      Y = T + Δ/2,
    p = floor((Y − H)/R),       s = Y − H − pR.

Then p ≥ 0, pR ≥ (1−ε/8)T − R and 0 ≤ s < R. Use the greedy
choices for s. The resulting sum P of the actual return times satisfies

    |P − Y| ≤ a₂ λ^N + C₁(1+N)κ^N = o(Δ).

In particular T < P < T+Δ for all sufficiently large real T.
The interval is hit even when s is zero. The estimates hold uniformly
over every one of the 2^(K−2) free words.

## 6. Prime periods, counting and synchronized phase control

The last gap is the unique longest cyclic run of zeros. Its length is
at least p, while all others are bounded by max(K, 3N+2h+2) for large N.
Indeed every slot starts with a 1 and has at most h zeros after its
second 1. The bound on pR gives p > max(K, 3N+2h+2) for large T.
A word with this unique run cannot be a proper power. Its cyclic class
also recovers W, the K symbols starting immediately after the run.

Since F is the first return, every shorter flow period starting at a
coded hit would give a shorter cyclic period of its itinerary. Thus P
is the least period. Likewise a single oriented orbit gives just one
cyclic class, as the successive hits exhaust its intersections with D.
There are at least 2^(K−2) different oriented orbits. An unoriented image
accounts for at most two. Indeed if two closed geodesics with the same
image had no tangent lines in common at any meeting, all meeting
parameter pairs would form a closed discrete subset of the compact product
of parameter circles by transversality. There would be only finitely many
meeting points, which cannot cover the image. At a common tangent line,
unit speed and uniqueness give coincidence up to shift and reversal.
This proves a lower bound 2^(K−3) on geometrically distinct images.

Choose w at a hit in the middle of the p consecutive added zeros. Set
J = floor((1−ε/2)T/(2R)). For every |j| ≤ J, the shifted word agrees
with the all-zero word on at least ⌊p/2⌋−J−2 symbols on either side.
This margin is at least 3εT/(16R) − 4 by the bound on pR.
By Section 3 both d(Fʲw,z) and |τ(Fʲw)−R| are O(exp(−b₁T)) with
some b₁ > 0. The time from w to its jth hit (signed for negative j)
therefore differs from jR by O(T exp(−b₁T)). For |t| ≤ (1−ε)T/2
choose the nearest integer j to t/R. It lies in the stated range.
Compare the flows from Fʲw and z for the remaining times, bounded by
R+1 and differing by O(T exp(−b₁T)). The flow is uniformly Lipschitz
in points and time on this compact time range, and φ^(jR)z = z.
This gives the required exponential estimate at identical physical
times, without a time change.

Finally decrease c to be positive and smaller than δ, b log 2 and b₁.
Enlarging T₀ absorbs the fixed factors, integer parts and the linear
factor in the time estimate. The reference z and the whole disk D
are in U, and none of the metric, the disk or the coding depends on
T or ε. This completes the proof of (1).
