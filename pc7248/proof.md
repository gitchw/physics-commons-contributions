# Synchronized periodic directions with prescribed return statistics

## 1. Statement and scope

Let M be a closed smooth surface. Write S_g M for its unit tangent bundle and φᵗ
for the unit-speed geodesic flow of a fixed smooth Riemannian metric g. Use any
smooth auxiliary Riemannian distance d on S_g M. Count closed geodesics by
their images, with the period measured on the primitive orbit.

**Prior results and correction.** Liu and Ures [LU, Theorem B] already
answer PC-7248 affirmatively. Sections 2–3 use LU and CO to put a basic
set of a smooth three-dimensional contact flow through any specified
phase open set U. On this very set Stoyanov [S, Corollaries 1.2, 6.2]
supplies the type of contraction used by Petkov and Stoyanov
[PS, Theorem 5]. Their §6 assumes an ambient Axiom A flow, which we
do not assume. We use [S, Corollary 1.4] directly on Λ. It gives exponentially many primitive orbits in the **narrower** window
(T, T + exp(−aT)) for some a > 0. Section 7 explains both routes and shows
that even the synchronized conclusion below with this narrower window
follows by a gluing argument using [S, Corollary 1.5]. We claim no priority
for the count, window size or synchronization alone.

**Setting.** On a residual set of metrics in the C∞ topology, every nonempty
open U in S_g M contains a hyperbolic periodic vector z with the following
property. For each 0 < ε < 1 there are c > 0 and T₀ such that for **every
real T ≥ T₀**, at least exp(cT) geometrically distinct hyperbolic closed
geodesics have an oriented lift with some initial state w in U satisfying

    T < least period of w < T + exp(−c√T),
    d(φᵗ w, φᵗ z) < exp(−cT)   for |t| ≤ (1−ε)T/2.             (1)

**Additional theorem (constrained choice of periods).** Use one fixed
two-branch first return on a disk in U, with z coded by zeros and R its
least period. For each T as above, let K = floor(bT) for a fixed b > 0.
Every binary word W of length K starting and ending in 1 has its own
family of cyclic itineraries starting with W. The following choices are
possible with constants uniform over W and T, after increasing T₀.

* Within each family the number of returns is fixed and O(T). All symbols
  are fixed except for at most C√T predetermined binary choices. Each
  choice moves one isolated 1 between two specified sites a fixed number
  h of places apart. All choices give primitive words. The cyclic counts
  of **every** binary block of length up to floor(γ log T) are identical
  throughout the family, for some γ > 0.
* For **every** offset u in [0,R], some choice in that same family gives
  a least period in (T+u, T+u+exp(−c√T)). The second line of (1) holds
  at the original T, with the same z. Distinct W give distinct oriented
  orbits for any choices. Thus even the offsets can be specified separately
  for all W before selecting the orbits.

The quantifier over u comes **after** fixing the sites, return count and
block counts for W. Section 6 gives order bounds for both the number of
choices and the block length. These constraints concern a particular
coding. No rate at arbitrary centers, distinctness of all numerical
lengths, or equidistribution is asserted. The metric and coding are
independent of T and ε. In (7) the reference can even be any point
of the coded section, varying with T. Reference keys appear in [README.md](README.md).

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

### The basic set used for comparison

Write Kₛ for the compact coded section and Λ for its flow saturation.
The map on Kₛ is conjugate to the full shift. Its suspension with roof r
maps bijectively onto Λ by first return, hence homeomorphically by
compactness. In particular Λ is compact and transitive, with dense
periodic orbits and positive entropy (the roof is bounded).

Here are details of hyperbolicity and isolation. At each coded point
the two graph tangents give uniformly transverse invariant lines for
the section map, with the uniform forward and backward contractions
proved above. They depend continuously on the point, for example by the
uniform convergence of the contraction iterations for the one-sided
solutions and their first derivatives. For the latter, differentiate the
updates and sum the linear contraction series with tail O(κ^j) after j
terms. Each fixed finite part at index zero depends continuously on the
itinerary, since it uses finitely many coordinates of the continuous
solution. Projection along the flow to ker α identifies the section
derivative with the flow derivative there, because the extra return-time
term is parallel to the generator. The projection and inverse are uniformly
bounded. Transporting the lines between hits gives the hyperbolic splitting
on Λ, using the positive lower and finite upper return bounds.

Near each coded hit the same finite flights A, Pᵐ and B continue as
section maps, with all intermediate coordinates interior to the passage
square. Choose a relatively open neighborhood V of Kₛ inside the coordinate
square on D so that the next hit from V is given by one of these flights.
Any bi-infinite string of hits staying in V satisfies (2) and hence is
coded. Since Λ meets D only in Kₛ, a sufficiently small open neighborhood
of Λ misses the compact set D outside V (take D closed). Every point
of this neighborhood has forward and backward hits in the interior of D
in uniformly bounded positive times, by transversality and a finite cover
of Λ. Any full orbit staying there consequently has all its hits in V,
so belongs to Λ. This proves local maximality. No global hyperbolicity
assumption on the geodesic flow is needed.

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

## 5. Adjusting the period while preserving short block counts

For large N start the spacings at

    l = floor(log N / log(1/λ)) ≥ n₀.

In particular λ^l ≥ 1/N. At spacing l take M_l = ceil(2RN/a₁)
copies of the pair of options in (5). At each subsequent spacing n
through N take M_n = ceil(a₂/(a₁ λ)) copies. Thus M_l d_l ≥ 2R
and M_n dₙ ≥ dₙ₋₁ for n > l. The total number S of copies is O(N).
Any target s in [0,2R) can be approximated from below with error
< d_N by the increments. At step n take floor(current remainder / dₙ)
costlier copies. This fits the available copies and leaves a remainder
in [0,dₙ). The larger initial allocation compensates for starting at a
growing spacing, while preserving the linear bound on S.

We record how well these increments survive in a periodic word. For
each pair use a slot of length n+h+1, starting with the first 1. Take
also one free word W of length K starting and ending in 1. Arrange W
and all slots in a fixed cyclic order with W first and **2N zeros in
each gap**, including the last. Allow p additional zeros in the last
gap. If L₀ is the total length in symbols before the additional zeros,
then

    L₀ = K + Σ[l≤n≤N] M_n(n+h+1) + 2N(1 + S).

Each of the two ones in every slot is at distance at least l from
every other 1, including those in W. Thus a cyclic block of length
k ≤ l containing a slot 1 contains just that 1. Each such 1 contributes
one occurrence for each possible position of the 1 in a k-block.
All blocks containing a 1 from W are unchanged, and the all-zero count
follows by subtraction from the common cycle length. This proves the
count invariant for all choices at fixed p.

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

Let B be an upper bound for r, including R. For a block of length k,
its kR plus E is ≤ Bk + C₂, by the same geometric tail estimate with
zero buffer. Hence the value H of (6) with cheap slots and p = 0
satisfies

    H ≤ B L₀ + C₂(1 + S).

Fix ε from (1). Choose small constants b, a > 0 and take
K = floor(bT), N = floor(a√T). Since L₀ = K + O(N²), for all large T
we can and do ensure H ≤ εT/8 and K ≤ T/(8R). Both choices are
uniform over W. Set θ = max(λ,κ) < 1 and choose δ > 0 with
δ < a log(1/θ). For example γ = 1/(4 log(1/λ)) gives
floor(γ log T) ≤ l for large T. Define

    Δ = exp(−δ√T),      Y = T + Δ/2,
    p = floor((Y − H)/R),       s₀ = Y − H − pR.

Now p ≥ 0, pR ≥ (1−ε/8)T − R and 0 ≤ s₀ < R. The return count
L₀+p is O(T), since |H| = O(T) by the same absolute tail bounds.
This fixes the family before u is given. For u in [0,R] use the
greedy choices for s = s₀+u in [0,2R). The resulting sum P satisfies

    |P − (Y+u)| ≤ a₂ λ^N + C₁(1+N)κ^N = o(Δ).

In particular T+u < P < T+u+Δ for all sufficiently large real T.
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
T or ε. This completes the construction, including (1) at u = 0.

**Orders of the two constraints.** For each W the family must cover
[0,R] in the offset variable. Each period covers at most exp(−c√T)
of this interval. Thus any description using m binary choices has
2^m exp(−c√T) ≥ R, requiring order at least √T choices. Also, if all
cyclic counts at length 2j+1 are the same, replace r on each cylinder
[−j,j] by its value on an arbitrary representative. The sums of that
locally constant roof are identical. By (3) the actual periods then
differ by at most O(Tκ^j). The choices at u = 0 and u = R differ in
period by at least R − exp(−c√T), so j = O(log T). Equality of longer
block counts implies equality of shorter ones by summing over extensions.
Thus the achieved orders are sharp within this fixed coding for coverage
of a fixed interval at the stated precision.

## 7. What the existing spectral and mixing results give

This comparison is independent of the constrained construction in Sections
4–6. Use the basic set Λ in Section 3, with one-dimensional stable and
unstable bundles, in a smooth contact three-manifold. Every orbit of Λ
meets the specified disk in U.

### Counting without synchronization

Stoyanov [S, Corollary 6.2] gives local nonintegrability on this basic
set. The one-dimensional hypotheses give regular distortion and Lipschitz
stable holonomy as explained before [S, Corollary 1.2]. The latter
corollary applies directly to a contact flow with these dimensions.
In its eventual contraction estimate set the potential and real shift
equal to zero and the test function equal to one. This yields the high
frequency bound of [PS, Definition 3, (6.2)] with the pressure root for
the return time (changing the sign of the frequency is immaterial).
For comparison take the hypotheses and non-lattice Markov setup of [PS, §6]. A lattice roof up to
cohomology would give peripheral eigenvalues at unbounded resonant
frequencies, incompatible with the spectral estimate.
Here one uses the Markov sections of those results, without identifying
their stable quotient with our two-sided section map.

In [PS, Theorem 5(b)] write T = nα + z′ with n = floor(T/α) and
0 ≤ z′ < α, where α is their mean return time. For fixed positive
endpoints 1 and 2 the lower bound is uniform in z′, with exponential
factor exp(H T − δn) up to polynomial factors, H being the positive
entropy on Λ. Take δ sufficiently small for (6.4) and δ/α < H/2.
The interval with offsets exp(−δn) and 2 exp(−δn) is strictly inside
(T, T + exp(−aT)) for large T whenever 0 < a < δ/α.

Here (6.4) concerns return points. Cyclic multiplicity costs O(T) on
the fixed Markov family. Iterates of order at least two come from
primitive periods ≤ (T+1)/2, so cost at most a polynomial times
exp(H(T+1)/2) by the prime orbit estimate below. This is why one
can take δ/α < H/2. We rely directly on the following intrinsic
count, avoiding any ambiguity about section boundaries.

[PS, §6] assumes an ambient Axiom A flow. We do not assume this
and the PS calculation above is a comparison under its stated
hypotheses. Here we use Stoyanov's Corollary 1.4 directly. [S, Corollaries 1.2 and 1.4]
explicitly apply on this basic set and give the primitive counting function

    π(x) = li(exp(Hx)) + O(exp(H′x)),     H′ < H.

Subtract at T + exp(−aT)/4 and T + 3 exp(−aT)/4. The main difference
is asymptotic to exp((H−a)T)/(2T) by integration, and dominates the
error when 0 < a < H−H′. This gives the stronger earlier counting bound
on the very same set, including after the factor of two for reversal.

### Synchronized approximation via exponential mixing

We spell out a deduction from [S, Corollary 1.5]. It works uniformly
for **any** reference x = p(s) on the coded section, even one chosen
anew for each T. Fix 0 < ε < 1. There is c′ > 0 such that, for all
large real T, at least exp(c′T) distinct geometric hyperbolic closed
geodesics have a lift w on that section with

    T < least period of w < T + exp(−c′T),
    d(φᵗw, φᵗx) < exp(−c′T)   for |t| ≤ (1−ε)T/2.             (7)

We give the details to distinguish this consequence from the extra
fixed-itinerary constraints. Write 0 < r_min ≤ r ≤ B for the roof bounds.
Choose η in (0,ε) so small that η/r_min < (1−η)/B. In the reference
word retain indices [−i,j), going backward and forward from index 0
until the actual elapsed time in each direction first reaches
(1−η)T/2. Each excess is at most B. Write L = i+j, and A for the sum
of the actual reference roof on this block. Thus L ≥ (1−η)T/B and
A = (1−η)T + O(1).

Use N = floor(b′T), Δ = exp(−aT), for small positive b′ and a to
be chosen in that order. We seek a connecting segment of time
t₀ = T + Δ/2 − A = ηT + O(1). Its initial section word must match
σʲs on [−N,N) and an arbitrary binary W′ on [N,2N). Its terminal
word must match σ^(−i)s on [−N,N). Both cylinders are nonempty by
the full shift.

**Uniform box bounds.** Use the Gibbs measure of the zero potential
on Λ. In a fixed small flow box about the coded section take for
each cylinder its indicator on the section times a triangular time
function supported in [0,Δ/10] of height one, extended by zero. For
constants C,D independent of the prescribed symbols each observable
has Lipschitz norm ≤ C exp(DN)/Δ and integral ≥ exp(−DN)Δ/C.

Indeed F and its inverse are Lipschitz on the compact coded set, by
smooth local branches and separation of the two compact pieces for
different next (respectively previous) symbols. A disagreement within
2N steps therefore costs initial distance at least C⁻¹ exp(−DN).
The smooth flow box is uniformly bi-Lipschitz on a smaller compact
box, and all nearby points of Λ in it come from the coded section.
This gives the norm bound, also a bound for a fixed smaller Hölder
exponent. For the mass bound use the zero-potential Bowen ball estimate
[CG, (1.5)] and invariance. A two-sided Bowen ball of fixed sufficiently
small radius about a point of the cylinder for times ±(2N+2)B has
mass at least C⁻¹ exp(−DN) and lies in the cylinder thickened by a
fixed small time interval. To see the inclusion, at each reference
hit closeness in the flow box gives a matching hit within a fixed time
tolerance less than r_min/4, on the same symbol piece. There are no
extra intervening hits, since any such hit would by the same argument
give a nearby reference hit, and two distinct hits cannot correspond
to one. The box charts and separations are uniform by compactness.
Flow invariance gives Lebesgue measure in the time coordinate times
a transverse measure, so using the triangular function costs only a
constant times Δ. Enlarge C,D as necessary.

The flow and manifold are smooth, in particular C⁵. By [S, Corollary
1.5] the correlation error for these two functions at t₀ is at most

    C₃ exp(−ξt₀ + 2DN) Δ^(−2)

for a fixed ξ > 0. The product of their integrals is at least
C⁻² exp(−2DN) Δ². Choose b′ with 4Db′ < ξη/2 and 3b′ < η/B,
then a so small that 4Db′+4a < ξη and a < b′ log(1/κ).
Thus for every W′ the correlation is positive. Removing the two
time offsets gives a section-to-section segment whose roof sum differs
from t₀ by at most Δ/10. Its number m of returns satisfies
3N < m < L for large T by the roof bounds and the choices above.

**Closing and removing powers.** Append the first m symbols of this
segment to the retained reference block and repeat cyclically, placing
index zero at the original reference hit. The matching cylinders give
N symbols of agreement across each end for each piece, since both
pieces have length > 2N. By (3) the sum of absolute roof errors in each
piece is O(κ^N), summing geometric tails from the two ends. This is
o(Δ), so the period is strictly in (T,T+Δ). At each retained hit the
phase error is O(κ^N), and the same sum estimate bounds the accumulated
error of its hit time from the reference time at zero. The retained
interval has a linear margin over |t| ≤ (1−ε)T/2 in both directions.
Comparing for the remaining bounded times as in Section 6 proves the
synchronized bound with any sufficiently small c′.

For each W′ select one such connector. A proper power would have a
symbolic period d ≤ (L+m)/2 < L. For fixed m and d the first d symbols
starting at −i already determine the entire cycle, hence W′. There are
only O(T²) such pairs, so at most O(T²) of the 2^N prescribed words
are lost. Each primitive oriented orbit allows O(T) choices of the
starting hit, each determining W′ because L is fixed. Divide again
by two for reversal. Decreasing c′ gives (7) uniformly. Taking s all
zeros gives the synchronized estimate in (1) with an exponentially
narrower window. This mixing argument chooses the connecting word
afresh. It supplies no common set of O(√T) switch sites and no common
logarithmic block counts as the target offset varies.
