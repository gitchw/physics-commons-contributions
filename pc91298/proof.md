# Quadratic sparsity for all attracting cycles of the Raman map

## 1. Statement and scope

We use the map of [Physics Commons PC-91298](https://openrsi.foundation/openrsi-physics/commons/p/PC-091298/).
Write s = 1/K and include s = 0 by continuity of the scaled formulas. Put
q = 19/20, ζ = 7/9, c = 3, a = −q and

    r(y) = sign(y) q [(√(1+|y|) − 2)² − 1],
    v∗ = r(a),    R = (2 + √(1+v∗/q))² − 1.
    ζ Z∗ √(1−sZ∗) = R − v∗,    11 ≤ Z∗ ≤ 13,
    g∗ = Z∗ − R − v∗,           g = g∗ − t.

For v = r(y) and g + 2v ≤ 0 put f_t(y) = v. Otherwise put f_t(y) = Z − g − v,
where Z(1 − ζ√(1−sZ)) = g + 2v and 0 ≤ Z ≤ 18. Dependence on s is implicit.
The interval is I = [a,R]. The two points where g + 2v = 0 are called contacts.

**Theorem.** There exist C and 0 < h₀ ≤ 0.001, independent of 0 ≤ s ≤ 10⁻⁶,
such that the outer length in 0 < t < h of the parameters with a periodic
orbit in I avoiding contacts and having absolute multiplier below one is
at most C h² for 0 < h < h₀. In particular the answer to PC-91298 is yes.
No restriction on the number or relative depths of returns is needed.

The proof counts a cover of parameters, so coexistence causes no problem.
The set in the question is measurable also by continuation of each strictly
attracting orbit. For a cycle through the left endpoint, extend the map locally and use
f_t(c) = a as the minimum to keep the continued cycle in I. The finitely
many distinct points stay separated, so least period persists.

### Dependence on previous work

* [Zhang and Cui, proposal #11786](https://github.com/OpenRSI-Foundation/physics-commons/issues/11786),
  [note](https://github.com/DelicateNorman/clarinet-large-loss/blob/9213d268fcde289ead477f6102be4c88b1e400e5/proof.md),
  §§2, 4–7, give the marked geometry, angular expansion, variation argument,
  necessary visit at distance O(√t) and high inverse. We give the details needed here. Their §8 concerns the primary itinerary.
* [Yue Ma, PCR-13102](https://openrsi.foundation/openrsi-physics/commons/r/PCR-13102/),
  [pinned proof](https://github.com/yuema137/physics-commons-tasks/blob/8dc5f626f5145a0c532d2346f44fa2147403a8ce/results/pc-091298-reed-returns/reed-returns.md),
  §§1–4, supplies the inverse-tree argument with independent contact choices,
  the split at the first exit below 7, and two-realization estimates (4)–(6).
  Ma obtains a core of order t and a quadratic bound with a depth comparison
  on a contracting passage. We use the inverse argument and adapt the passage
  estimates. We do not assume that comparison.

The new steps are a bound on the **forward** spread on each inverse word
despite the slope jumps, and a way of using it repeatedly inside a shortest
segment with large cumulative depth. For a fixed parameter, the
turn makes the output spread of a small central interval quadratic in
its radius. We localize the parameter as well. Subsequent choices are
then restricted over a total cost larger than the logarithmic derivative
loss at the turn, even for highly unequal returns. Sections 2–4 give the counting argument. Sections 5–8 establish
all its hypotheses for this map.

## 2. Symbols and estimates needed on one shell

Fix s. Take H/2 ≤ t ≤ H with H small. Use coordinates

    u(y) = (2/π) arcsin √((y−a)/(R−a)),
    U = (u(y) − u(c))/(A H),       T = t/(A H)².

A is a large constant independent of H. We work near any fixed s₀ and
will obtain common constants there. Throughout, log is natural. Set

    ε = 0.01,    b₀ = 0.70,    α = 1.03,    β = 1.92,
    δ = 0.00001,    p = 1 + δ.                              (1)

In particular αβ < 2 and b₀α < 1. Choose a sufficiently large integer N.
Here are the properties of our decomposition of one period into symbols.
A symbol is a block of actual iterates together with a label. In brief,
a visit within B√H of c starts a Z symbol that includes the stay near R.
The rest of the motion is grouped into fixed-length free blocks. We use
Z as a label type only when discussing symbols. The cost E of a label is
an integer measuring the guaranteed logarithmic expansion before the
loss from proximity to c. Its starting depth d measures that loss and
is recorded separately. The alphabet is for one fixed s and H.

* There are free symbols F and symbols Z starting near c. Each costs E ≥ N.
  The Z symbols cost at least M, chosen sufficiently large after the other
  local constants. The entire alphabet satisfies

      ∑ exp(−p E) ≤ 1.                                      (2)

* A free symbol has depth zero. On Z put d = max(0, floor(−log |U|)).
  At U = 0 assign an integer larger than the total cost of the cycle.
  Positive depth implies |U| ≤ exp(−d). If the cycle omits c, each absolute
  derivative in the U coordinate is at least exp(E−d). Since the product
  around a cycle avoiding c telescopes to the absolute multiplier, in
  every case under consideration the cyclic sums satisfy ∑ d ≥ ∑ E.
* Write Δ for the difference between any two realizations of the same
  label at fixed s on the shell. Primes designate outputs here. If the depths agree and neither
  starting point is c, then

      |ΔU| ≤ exp(d) [ C |ΔT| + exp(−E) |ΔU′| ].             (3)

  At a Z symbol, if both starts have |U| ≤ exp(−D), D ≥ 0, then

      |ΔT| ≤ C exp(−2D) + exp(−E) |ΔU′|.                    (4)

  The starting depths in (4) need not agree. We also have

      |ΔU′| ≤ exp(β E) ( |ΔT| + |ΔU| ),                     (5)
      |ΔU′| ≤ exp(β E) ( |ΔT| + exp(−2D) )                  (6)

  where (6) applies under the hypotheses of (4). We may take C ≥ 1
  independent of M and H.
* Among starts with U and T diameters at most 1 and a given cost E there
  are at most exp(δ E) possible labels. This is a bound for a whole
  collection of starts, including disconnected sets.

Only the symbol endpoints need U coordinates for differentiation. A
passage through a inside a Z symbol creates no singular derivative in
the proof. Costs, scales and the alphabet may depend on the chosen
neighborhood of s₀. The bounds above need no comparison across two
different values of s.

## 3. A shortest segment and its parameter diameter

Extend a cyclic list periodically. Write E[i,j) for the sum of costs
from i through j−1. There is a segment of length at least one and at
most one period with

    d_i ≥ b₀ E[i,j),      d_(i+1) + ... + d_j ≥ ε E[i,j).  (7)

Indeed, if some d_i covers b₀ times a period's cost, take a full period.
Otherwise suppose no such segment exists. Starting at i take the largest
j ≥ i with b₀ E[i,j) ≤ d_i. Then d_i < b₀ E[i,j+1), and the sum from
i+1 through j is at most ε E[i,j), also when j = i. Skip to j+1 and repeat.
Each disjoint group has total depth at most b₀+ε times its cost. Taking
arbitrarily long initial strings of complete groups contradicts the
periodic sum inequality.

Choose a shortest such segment, renumber it from 0 to n and put
E = E[0,n), D_j = d₁ + ... + d_j, D₀ = 0. Minimality implies

    D_j < ε E[0,j)                          (0 < j < n),  (8)
    ∑_{i=j+1}^k d_i < ε E[j,k)    if 0 < j < k ≤ n
                                      and E[j,k) ≤ α d_j. (9)

For (8) the starting depth still suffices on every prefix. For (9)
use b₀α < 1. In particular no internal point can be c.

Fix the sequence of costs and the internal depths. At the terminal point
record only the requirement

    d_n ≥ ℓ = ceil(ε E) − D_(n−1) ≥ 1.

There is no enumeration of d₀ or of an unbounded terminal depth. For
two witnesses sharing labels through symbol j−1, 1 ≤ j ≤ n, apply
(4) at the start with D = b₀ E and then (3) backwards from j. This gives

    |ΔT| ≤ C exp(−2b₀ E)
         + C ∑_{i=1}^{j−1} exp(−E[0,i) + D_i) |ΔT|
         + exp(−E[0,j) + D_(j−1)) |ΔU_j|.

By (8) and E[0,i) ≥ M + (i−1)N the middle coefficient is below 1/2
for sufficiently large M. The initial symbol is Z by (7).
At j = n the terminal spread is at most 2 exp(−ℓ). Thus for a
fixed full word the T diameter is at most

    2C exp(−2b₀ E) + 4 exp(−E + D_(n−1) − ℓ).              (10)

There is also a crucial local consequence. For 0 < j < n with d_j > 0,
on the set sharing only the labels up to j−1,

    diam T ≤ exp(−2d_j).                                   (11)

Indeed |ΔU_j| ≤ 2, so the absorbed estimate is at most
(2C+4) exp(−(1−ε) E[0,j)). Use d_j < ε E[0,j) and enlarge M.
This localization does not assume that any word has a connected set of
parameters.

## 4. How many labels are possible?

Call an interval of indices forced when we use the small local count
in §2 for its labels. This does not mean that there is a unique choice.
Scan internal indices in increasing order. Skip depth zero. At the first
remaining j with d_j > 0 take the least k ≤ n such that

    E[j,k) ≥ α d_j.

Such k exists. Otherwise (9) through n and (8) through j give
D_n < ε E, a contradiction. Mark [j,k) as forced and resume the scan at k.
By (9) up to k−1, the depth strictly inside the block is at most εα d_j.
This also holds for k = j+1. Therefore the total forced cost F satisfies

    F ≥ α D_(n−1)/(1 + εα) ≥ 1.01 D_(n−1).                 (12)

To justify the count, fix any realized prefix before j. At j the U
diameter is at most 2 exp(−d_j) < 1 and (11) holds. After fixing successive
labels inside the block, use (6) once and (5) thereafter. At a subsequent
index i with j < i < k the U diameter for each such prefix is at most

    3 exp(β E[j,i) − 2d_j).

The 3 bounds 2 plus the sum of the extra parameter terms after dividing
out the accumulated forward factors, a geometric series with ratio at
most exp(−βN). This diameter is below 1 since E[j,i) < α d_j,
d_j > N/α when such an index exists, and βα < 2. Thus the local label
count applies at **every** forced index, including the last one.
We never need a bound on the output spread of the symbol that crosses
the cost threshold.

For fixed costs and internal depths, at each other index (2) allows at
most exp(p E_i) labels of the specified cost. Successively counting
extensions bounds the number of full words by

    exp(p(E−F) + δ F) = exp((1+δ)E − F).

For fixed total integer E the number of choices of costs, internal depths
and n is at most C₁ exp(δ E) for sufficiently large N. Indeed n ≤ E/N,
the costs form a composition of E and the n−1 internal depths sum to at
most E. For each n the count is bounded by

    binom(E−1,n−1) binom(E+n−1,n−1).

The bound binom(u,v) ≤ (eu/v)^v for v > 0 gives exponential rate
O(log N / N) after summing over n, with n = 1 immediate. The forced
indices are determined by this information.

Now multiply (10) by these counts. The first term is summable since
2b₀ > 1+2δ. In the second, (12) gives

    2δ E − F + D_(n−1) − ℓ
        ≤ 2δ E − 0.01 (D_(n−1) + ℓ)
        ≤ (2δ − 0.01 ε) E < 0.

The final coefficient is −0.00008. Thus total T outer length is bounded
on the shell. Multiplication by (A H)² gives O(H²). All that remains
is to verify the symbol estimates with a uniform choice locally in s.

## 5. Marked geometry and the contact calculation

Write S_t = u ∘ f_t ∘ u⁻¹. At the marked map f₀ we have c → a → R → R.
Each of its two laps (the intervals separated by c) maps onto I.
For y ≠ 0 the derivative r′ is q(1−2/√(1+|y|)), with the same limit
from either side of zero. Let F_g(v) denote the reed output as a function
of v. On the open branch put

    D = 1 − ζ√(1−sZ) + ζsZ/(2√(1−sZ)).

The inverse defining Z is unique since D ≥ 2/9 and the right hand side
g+2v is at most 4 on the domain in use. Then

    7.999 ≤ F_g′ = 2/D − 1 ≤ 8,      3.4995 ≤ ∂_g F_g = 1/D − 1 ≤ 3.5.

The closed values are 1 and 0. The two formulas meet continuously.
Here 1.405 < g∗ < 1.407, by bracketing Z∗ and using its increase
from s = 0 of at most 13(1−√(1−13·10⁻⁶)). The marked equation has
positive derivative throughout the bracket. In particular f_t(I) =
[a,f_t(a)] and f_t(a) = f_t(R) decreases with t. On [6.9,10] the
map is open, smooth, has slope above 2 and satisfies

    f_t(6.9) < 2.5 < f_t(7) < 3,     f_t(10) > 10.

For these bounds the error from 8v + 7g/2 on the open branch is at most
18ζ(1−√(1−18·10⁻⁶))/(1−ζ) < 0.001. The endpoint slope magnitudes at
a and R exceed 3 and 2.9 respectively.

The following two facts concern **absolute angular derivatives**, with
either one-sided choice at a contact.

1. Every two successive marked steps have product above 1.17
   (Zhang–Cui §4, rechecked here).
2. From either marked contact, the next eight points, at times 1 through
   8, are away from both contacts. Products of lengths 8 and 9 starting
   at the contact are above 12. Consequently these facts, with the same
   strict inequalities, hold in sufficiently small neighborhoods, with
   the next eight points outside those neighborhoods.

Here are reproducible details for both facts. Away from branch ends
the square of the angular slope is

    L(y) = f₀′(y)² (y−a)(R−y) / [(f₀(y)−a)(R−f₀(y))].

At branch ends take the corresponding limits. On the closed side it is
q(y−a)(R−y)/[(1+y)(R−r(y))]. On the open side let z = √(1+|y|),
w = √(1+q), B₀ = √(1+R), and m be the secant of F at g∗ from r(y)
to v∗, taking its derivative if equal. Then Y = R−m(v∗−r(y)) and

    L(y) = [F′(r(y)) q(1−2/z)]² J / [(Y−a)m],
    J = (R−y)(w+z) / [q(4−w−z)]                 for y ≤ 0,
    J = (y−a)(B₀+z) / [q(B₀+z−4)]              for y ≥ 0.

These identities follow by cancelling the quadratic at c or factoring
v∗−r(y) at the endpoints. Both m and F′ lie in [7.999,8].
Thus the marked angular laps are piecewise smooth up to their ends,
with nonvanishing slopes. At c this follows also by cancelling the
simple absolute value after taking the square root. At a and R use the
quadratic vanishing of the inverse angular coordinate at the ends.

[check.py](check.py) uses integers in units of 10⁻¹⁸, rounding outwards
in products, reciprocals and square roots. It covers I by 8192 closed
cells, splits at zero, keeps each possible reed branch, then repeats on
the resulting image intersected with I. With g∗ in the bracket above it
bounds all 8211 resulting two-step cases. For fact 2 it starts directly at

    y = (2 ± √(1−g∗/(2q)))² − 1,      f₀(y) = −g∗/2.

The closed-side slope gives the lower value since the open one is eight
times as large. The script checks strict separation at the subsequent
eight points and uses the same cancelled formulas to accumulate products.
The smaller eight-step lower bound is 20.734308, rounded down.
The strict margins and one-sided continuity give the neighborhood
assertion by compactness. At the contacts themselves the jump factor
is exactly 8 because Z = 0 on the open-side limit.
Only the lower bound 12 will be used. The additional tests in
[check_output.txt](check_output.txt) are diagnostic.

### A necessary visit

For completeness, the argument of Zhang–Cui §6 yields a common B₁ such
that each attracting cycle has |y−c| ≤ B₁√t somewhere for small t.
Otherwise take t tending to zero with the ratio of the minimum distance
to √t tending to infinity. The cycles omit a and R, so the angular
product telescopes and some consecutive pair has product at most one.
Pass to limits of the pair, s and branch choices. The cancelled formula
near c is unchanged. At points approaching a the distance to a divided
by t tends to infinity, by the preceding quadratic turn. Thus the angular
squared slope tends to the marked value |f₀′(a)|. At points approaching
R, write Δ = R−f_t(R). There R−y ≥ Δ on the cycle and

    R−f_t(y) = Δ + (μ + o(1))(R−y),     μ = limiting f₀′(R).

The squared slope has lower limit at least μ²/(1+μ) > 1. A limiting R
is followed by R and can only be preceded by a or R. Thus any pair
involving R expands. All other pairs use fact 1, also at contacts, a
contradiction.

## 6. The two bounds on a free word

For this section fix s = s₀ at t = 0. For any binary lap word v of length m
let a_v and b_v be the infimum and supremum of its absolute angular
derivative product over all starting points realizing it. Use closed
laps, the specified side at the turn, and allow independent one-sided
choices at contacts. Write λ = √1.17. We will use

    a_v ≥ c₁ λ^m,       ∑_{|v|=m} a_v^(−p) → 0,             (13)
    b_v ≤ C₂ a_v^1.90.                                      (14)

The first inequality follows from the two-step estimate and a positive
one-step floor. To obtain the sum in (13) we must allow
each word to take its own worst target. The last inequality gives the
forward control needed in §4.

### Summing over words

For angular target z in [0,1] let h_v(z) be the largest reciprocal
product on its unique inverse path along v. It is upper semicontinuous
by continuity of the lap inverses and the convention at jumps. As in
Ma §1,

    sup_{m,z} ∑_{|v|=m} h_v(z) < ∞.                          (15)

Here are details. For ordinary targets the sum is the transfer operator
of S₀ iterated on 1. It is bounded in essential supremum uniformly in m.
Indeed choose an even iterate with derivative floor L₀ > 3 and split it
into finitely many smooth monotonicity intervals J. On J the variation
of a density divided by the absolute derivative is bounded by 1/L₀
times its variation plus a constant times its integral in absolute value,
by the product rule for variation (or the derivative measure). Extending
by zero after change of variable adds at most twice the supremum on J
divided by L₀. Bound that supremum of the original density by its
variation plus its mean absolute value on J. Summing yields a variation
bound with coefficient 3/L₀ and a finite constant times the L¹ norm.
Iteration on 1 preserves mass, and the finitely many remainder iterates
have finite coefficients. The essential supremum follows by variation
plus mean.

At any fixed target, the words having no contact among source points
retain this sum bound by approaching through ordinary targets, including
lap endpoint limits. For the others classify by the first contact in
forward order and the length j ≥ 1 remaining from it. Prefixes ending at
that contact are contact-free in their source points. The suffix is
determined by the contact with at most two lap choices in total, since
a visit to c is followed by a, R, R, ... . The reciprocal of this part is
at most c₁⁻¹ λ^(−j) for every choice of contact slopes. Summing over j
and the two contacts proves (15).

Choose a block length r so that the sum of the p-th powers for each
target is less than 1/4, by (15) and the individual exponential bound.
For any target interval of sufficiently small diameter the sum of the
p-th powers of the **individual suprema on that interval** is below
1/2. Otherwise shrinking intervals and upper semicontinuity of finitely
many functions contradict the pointwise bound at a limit target.
Each inverse block contracts these intervals, since its Lipschitz
constant there is at most the corresponding supremum, by subdivision at
the finitely many corners. In particular each image interval can again
serve as a target interval for the same bound. Cover [0,1] by finitely many such intervals.
On each interval build the inverse tree in r-step blocks, multiplying
the successive suprema. At each level the sum of p-th powers decreases
by a factor at most 1/2. An incomplete block costs a bounded factor.
Summing over this finite cover dominates the global word suprema and
proves (13).

### Forward variation within a word

Compare any two marked paths on the same m-word, using the first one
as denominator. At index i their angular distance is at most
c₁⁻¹ λ^(-(m−i)) by the inverse Lipschitz bound. Fix a small η > 0.
Except for a fixed number of last steps, the paths are sufficiently
close that the slope ratio is at most exp(η) on a common continuity
piece of the lap. Across a contact, including different choices there,
it is at most 9, since the limiting jump factor is 8. Such a comparison
requires the first path to be in one of the small contact neighborhoods
of §5. The slope is continuous across y = 0. The two paths cannot lie
on opposite laps at the index in question.

Keep at least nine steps in the omitted final part. At each exceptional
comparison before that part the next eight sources of the first path
are outside the contact neighborhoods. From each exceptional index to
just before the next one, or to the end of the word for the last, the
first path's product exceeds 12. Indeed the length is at least nine,
so use eight or nine steps according to parity and then pairs. The
prefix before all these intervals has product bounded below by a
constant. If the number of exceptions is k and the first product is P,
then P ≥ c₂ 12^k. The omitted final comparisons cost a fixed factor.
Consequently the ratio is at most

    C exp(ηm) 9^k ≤ C′ P^(η/log λ + log 9/log 12).

Choose η so that the exponent is below 0.90. This is possible since
log 9/log 12 < 0.89. Taking the infimum for the first product and the
supremum for the second proves (14), adjusting a constant for small
products. The argument allows different contact choices at successive
visits.

### Fixing the free block length

Take m sufficiently large and set E_v = floor(log a_v) − 1. By
(13)–(14), simultaneously for every m-word,

    E_v ≥ N,    ∑ exp(−p E_v) < 1/2,
    a_v > exp(E_v),       b_v < exp(β E_v).                  (16)

The strict margin in the upper exponent matters. All subsequent
perturbation arguments concern this fixed finite m.

## 7. Free motion on the moving shell

Choose B > B₁ large, to be fixed below. Call |y−c| ≤ B√H the zone.
From any visit the first two steps lead near R. Follow the high branch
until the first value z below 7. This exists since the orbit returns
to the zone. Also 2.5 ≤ z < 7 by §5. From z follow the orbit to the
first zone point, allowing zero steps. These last steps are called free.
Every point on this free part, including its endpoints, stays at physical
distance at least k₀ B² H from both endpoints of I, for a uniform k₀ > 0.

Indeed, from outside the zone the image is this far from a by the
quadratic minimum and compactness. Near either endpoint, the image
distance from R is at least twice the source distance from that endpoint,
since f_t(a) = f_t(R) ≤ R and both endpoint slope magnitudes exceed 2.
Away from both, the image stays uniformly below R. Induct from the
compact starting interval. In angular coordinates the endpoint separation
is thus at least k₁ B√H. Free sources also have angular distance at least
k₁ B√H from the turn, reducing k₁ if needed.

### A finite-block comparison

For s close to s₀, B sufficiently large and H sufficiently small, every
free m-block on v has its derivative between exp(E_v) and exp(β E_v).
This holds on any path of that length with the stated source separations,
even if these separations are halved. Both one-sided slope choices are
allowed at a contact. For shorter lengths we just need positive
lower and finite upper bounds depending on m.

To see this, let s tend to s₀, B to infinity and B√H to zero. Along a
subsequence any fixed block tends to a marked path with the indicated
closed laps. At c the cancelled formula is unchanged. At either endpoint
the detuning changes the distance of the image from R by O(H), while
that distance at t = 0 for the same s is at least a constant times B²H.
Thus the relative error vanishes there and the physical slopes converge.
Every other limit is ordinary one-sided continuity, including both
possible sides of a contact. All limiting products are among those in
§6. The strict margins of (16) and finiteness of m prove the assertion
by contradiction. Indeed, failure for all neighborhoods and thresholds would give
counterexamples with |s−s₀| < 1/j, B > j and B√H < 1/j for every j.
This gives a neighborhood, a lower threshold for B and an upper
threshold for B√H.

Here is why we can use those derivative bounds to compare even two
realizations on different parameters of the same shell. Uniformly,
S_t is spatially Lipschitz and its variation at a fixed angular input is
O(√|Δt|). The latter follows from the physical parameter bound and the
square-root modulus of u. For the former, near the turn use cancellation,
near the endpoints use R−f_t(y) ≥ R−f₀(y) with f₀ for the same s, and
elsewhere use compactness. Hence changing the parameter of one of the
two paths to that of the other, at its unchanged starting input, moves
each point by at most C_m √H in angular distance. Take B so large this
is less than half the separations above. The modified path retains the
same laps. At the common parameter, the entire interval of initial
inputs between the two paths now follows those laps with at least the
halved separations, by monotonicity at every step. This uses only the
two laps, with no extra coding at the contacts.

Furthermore the pure parameter error just considered is at most
C_m H^(−1/2) |Δt|. At each step with the separated input the output
stays at distance at least a constant times H from R for all intermediate
parameters. Near the minimum the map is independent of the parameter.
The bound follows by the derivative of u, splitting at a switch and
iterating the spatial Lipschitz estimate. Thus for m free steps the
spatial upper and lower product estimates, integrated on the connecting
interval, yield in scaled coordinates

    |ΔU′| ≤ exp(β E_v) |ΔU| + C_m A√H |ΔT|,
    |ΔU|  ≤ exp(−E_v) (|ΔU′| + C_m A√H |ΔT|).

For any fixed final A we take H small enough. This proves (3) and (5)
for each F label v and gives its derivative lower bound. The same
reasoning for fewer than m steps gives the analogous comparisons with
bounded spatial factors. For both lengths a critical end target is
allowed.

If a collection of free starts has U and T diameters at most one,
every length-m free block in the collection has the same lap word for
small H. Indeed their starting angular spread is at most A H, and the
coarse Hölder and Lipschitz estimates bound the spread through m steps
by C_m A H, smaller than the source separation from the turn. This
establishes the required local count for free symbols.

## 8. Symbols launched at a zone visit

For each trip from the zone back to it, write the free length as
r₀ + ℓm with 0 ≤ r₀ < m. Put the first r₀ free steps together with
the launch and high excursion into one Z symbol, followed by ℓ free
symbols. The label of Z records

* the starting side of c, assigning c to one side,
* the number n of high steps from f_t²(y) to z, and the r₀-step lap word,
  including its length,
* the integer k = floor(log max(1, |U|)).

Its cost will be M+k. This decomposition includes all visits to the
zone and requires no choice of a single preferred orbit.

### Estimates along the high branch

Use x = u(y)−u(c) = AH U locally, and put G_t(x) = f_t²(y).
Let b(t) be the unique high fixed point on [7,10], with b(0) = R.
Let ψ_t be the inverse high branch on [2.5,10] with image in [6.9,10].
It contracts by at least a factor two. Put

    P_t(x) = b(t) − G_t(x),
    V_(n,t)(z) = b(t) − ψ_t^n(z),        P_t(x) = V_(n,t)(z).

Here and below ≍ means bounds above and below by fixed positive factors.
Uniformly near the turn,

    P_t(x) ≍ t + x²,       3 ≤ ∂_t P_t(x) ≤ C,
    |∂_x P_t(x)| ≍ |x|,    sign(∂_x P_t(x)) = sign(x).

Indeed the first step is the closed quadratic minimum, the second is
open with negative spatial slope near a, and b′(t) is positive and
bounded by implicit differentiation. The angular coordinate near c is
a smooth local diffeomorphism. With ν_t = f_t′(b(t)),

    V_(n,t)(z) ≍ ν_t^(−n),    |∂_z V_(n,t)(z)| ≍ ν_t^(−n),
    sup_{2.5 ≤ z ≤ 7} |∂_t V_(n,t)(z)| → 0.

For the first two bounds multiply successive distance or derivative
ratios normalized by ν_t. Their logarithms are O(2^(−j)) after j
inverse steps by smoothness and contraction, and b(t)−z is bounded
above and below. For the last bound subtract the differentiated
fixed-point equation from the inverse recursion. The difference
contracts by at least a factor two with additive error O(2^(−j)).
All these estimates hold on the compact high domain.

On our shell P_t(x) is between a constant times H and C_B H. Thus
n = log(1/H)/log ν₀ + O_B(1), using ν_t = ν₀ + O(H).
For fixed s there are boundedly many possible n and for each, ν_t^(−n)
is comparable to H on the entire shell, with constants depending on B.
In particular the derivatives in z have common sign and magnitude
between c_B H and C_B H, and the parameter derivative is o(1).

### Scaling and choice of constants

Write W = (u(z)−u(c))/(AH). For two starts of the same label put
u_min = min(|U₁|,|U₂|), u_max = max(|U₁|,|U₂|). Comparing P first
in t and then in x, and V in its two arguments, gives

    |ΔT| ≤ C (|U₁|²+|U₂|²) + (C_B/A)|ΔW|,
    u_min |ΔU| ≤ C |ΔT| + (C_B/A)|ΔW|,
    |ΔW| ≤ C_B A (|ΔT| + u_max |ΔU|).                      (17)

For example the first inequality absorbs o(1)|Δt| from V against
3|Δt| from P. The second uses the same-side lower bound on the x
derivative, the third the lower bound on the z derivative. Since z
is in [2.5,7], the conversions to W have bounded spatial factors apart
from the scale AH. At fixed t the derivative from U to W has magnitude
at least c_B A |U|, by differentiating the identity at fixed n.
The identities concern the specified smooth high itinerary and extend
to equality at the exit threshold.

Append the r₀ free steps. By §7, in the first two lines of (17) we may
replace W by U′ with changed constants. The added term in each is
O_{B,m}(√H)|ΔT|, absorbed in the first line and bounded in the second.
The third line and derivative lower bound likewise hold with changed
constants. In particular all constants at this stage can be taken
independent of A for small enough H depending on A.

Choose A = L exp(M) with L fixed sufficiently large depending on these
constants and M an integer at least N. For k ≥ 1 one has d = 0 and
|U| ≥ exp(k). For k = 0 and U ≠ 0 one has |U| ≥ exp(−d−1). Thus after division by u_min the
coefficient of |ΔU′| in the second line is at most exp(d−M−k), and the
derivative floor is exp(M+k−d). In the first line (4) is needed only
for |U| ≤ 1 so k = 0. For (3) the factor multiplying |ΔT| is bounded by C exp(d).
This proves (3)–(4). In the third line
u_max ≤ exp(k+1), and for two starts of size at most exp(−D) the
spatial term is at most 2 exp(−2D). Since β > 1, sufficiently large M
gives (5)–(6) including all constants.

There are at most J labels for any k, where J depends on m and B,
independent of A, M and H, from the bounded number of n, two sides
and finitely many short words. For M large their total contribution
to (2) is at most J exp(−p M)/(1−exp(−p)) < 1/2. The local count at a
specified cost is at most J+1 including the possible free word. For
costs below M only the one free word is possible locally, and above or
at M choose M with J+1 ≤ exp(δ M). The count J is uniform in s although the identities of the allowable
high-step counts may change with s. All requirements of §2 follow.

The choices are in order. First N suffices for the purely numerical
estimates in §§3–4. At s₀ fix m, then B and the neighborhood in §7,
then L, M and A, increasing M for the absorptions in §3. Finally
restrict H. Finitely many such neighborhoods cover [0,10⁻⁶]. Taking
the largest shell constant and the smallest admissible upper cutoff
gives uniformity. Summing the shell estimates for H = h, h/2, h/4, ...
proves the theorem.
