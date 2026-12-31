# A record-time bound for one-dimensional GKL

## Result and scope

Let the initial spins on the integers be independent Bernoulli(p). At each synchronous update a zero at i becomes one exactly when both i−1 and i−3 are ones. A one stays one exactly when i+1 or i+3 is one. Write q_t(p) for the probability of a one at the origin after t updates.

**Theorem.** Put α = log(2)/log(3). There are absolute constants C,c > 0 such that

    q_t(p) ≤ C exp(−c t^α)     for every 0 ≤ p ≤ 3/10 and integer t ≥ 0.

For 7/10 ≤ p ≤ 1 the same bound holds for the probability of a zero. Almost surely every fixed finite window eventually stays in the majority state. The interval 3/10 < p < 7/10 away from 1/2 remains unresolved here.

Qian's [accepted solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/15573) gave exponent 1/2 through minority density 1/4. I use its never-split groups, gap charges and weighted tree argument. The range improvement comes from recording the **time** of a first encounter on both sides, resolving the first nine steps separately and charging later contacts by distinct gaps. For the exponent I measure how much of the original interval can still contribute at the formation time of a group. The following proof includes the erosion facts it needs. The retreat argument is closely related to the good configurations of [Gonzaga de Sá and Maes, §3](https://fys.kuleuven.be/english/staff/christ/files/pdf/jspgac.pdf).

## 1. One-sided erosion

Use a finite set of ones with zeros elsewhere. Its minimum never decreases and its maximum advances by at most one per update, as long as it lives. Mark i for each pair 11 beginning at i, and mark i+1 for each pattern 1001 beginning at i. A survivor at i requires an old mark at or to the right of i. Indeed, a supporting one at i+3 with a one at i+2 gives the adjacent pair there, and the remaining cases give 11 at i or 1001 at i.

Every new mark has an old mark strictly to its right.

* For a new pair at i,i+1, a survivor at i+1 suffices. If i+1 was born, then i was one and i+1 was zero. Survival of i requires i+3. The old mark is at i+2 if i+2 was one, and at i+1 otherwise.
* For a new 1001 beginning at i, survival of i+3 suffices. Birth of i+3 would require old ones at i and i+2 and an old zero at i+3. Survival of i then requires i+1, which would itself survive by i+2, contradicting the new pattern.

Thus if B is the original maximum, at time u every mark is at most B−1−u. When no marks remain, all subsequent ones are births. Each nonempty step then advances the minimum by at least three, since a birth needs a one three sites to its left.

For a support first under consideration at time s with minimum A at that time, set

    V = max(s, B−A+1).

At every live time u ≥ V there can be no mark, since B−1−u < A. At time u ≥ s the minimum is therefore at least A + 3 max(0,u−V). The maximum is at most B+u. Comparing these bounds gives u < 2V whenever alive. In particular a mask of original width w dies by time 2w. With s=0 a strict increase to a new maximum of u minus the current minimum requires the minimum to have stayed put in the preceding step, hence a survivor. Such a record can occur only at u ≤ w−1.

## 2. Groups and a necessary record on each side

Split the ordered original ones at distances at least four. Each resulting seed has successive distances 1, 2 or 3. After each update discard empty groups, then merge adjacent groups at distance at most three, processing chains from left to right. Never split a group. A seed has formation time 0. Each binary join has formation time t ≥ 1. Its left child was formed at or before t and its right child strictly before t.

Groups separated by distances at least four evolve independently for the next step. Each birth test, including center vacancy, and each survival test uses a span of at most three. There is no crossing. In particular each child's complete history through the join time can be replayed from just its original ones, even when an intervening seed died. To see this, keep the child's ancestors and discard all other seeds. At each earlier update the retained groups had distance at least four from all others after merging, so the union of their updates is unchanged by deletion. No outside group could have joined a retained ancestor and later left it. At the join time itself binary merges change only labels. This also proves that before t the two children's isolated supports were at distance at least four from each other.

For any child's original mask translated to minimum zero, write w for its width and S(u) for its isolated support at time u. On live times define

    r(u) = max S(u) − (w−1),       l(u) = u − min S(u).

Both start at zero and increase by at most one per step. An R or L record means a strict all-time maximum of the corresponding function after time zero, with height its value. For left child I and right child J, let g count the original positions strictly between their respective last and first ones. This gap may contain discarded seeds. Initially g ≥ 3. At time u their distance is

    g+1 − f(u),       f(u) = r_I(u) + l_J(u) − u.

At first contact t the distance is exactly three, since it drops by at most one per step. Thus f(t) = g−2 is a positive strict record. Since the right minimum is nondecreasing, r_I(t) is also a strict record. Since the left maximum advances by at most one, l_J(t) is a strict record too. Consequently at this common record time, with heights r,l,

    g = 2+r+l−t,          1 ≤ g−2 ≤ min(r,l,t).                 (1)

For fixed children and a fixed t there is at most one gap. For fixed children and a fixed gap there is at most one first-contact time. We need the second statement when summing over late joins. Merely having two simultaneous records need not certify a first contact.

## 3. Time versus the number of original ones

For each actual tree use V from §1 at its formation time, taking B from its own original support. Suppose two children have values U,V, in left-to-right order, and join at time t. Denote their original maxima by B₁,B₂ and their formation minima by A₁,A₂. Write a,b for their minima at t.

By the L record, the right minimum stayed fixed in the preceding step. Its site survived, so at time t−1 there was a mark at least b and at most B₂−t. Hence t ≤ B₂−A₂ ≤ V−1. At contact b ≤ B₁+t+3. Also a ≥ A₁+3 max(0,t−U) by §1. Therefore

    B₂−a+1 = (B₂−b+1) + (b−a)
            ≤ V + U + 2 + t − 3 max(0,t−U)
            ≤ V + U + 2 + min(U,V).

The right side also bounds t. Thus for the effective size e = V+1 the parent satisfies

    e_parent ≤ e₁ + e₂ + min(e₁,e₂).

For 0 < x ≤ y, concavity makes (y+2x)^α − y^α largest at y=x, where it equals x^α. Hence e_parent^α ≤ e₁^α + e₂^α. A seed of n ones has e = w+1 ≤ 3n, giving e^α ≤ 2n. Induction proves e^α ≤ 2n for a tree with n original ones. A live tree at time t therefore needs

    n ≥ (t/2)^α / 2.                                          (2)

This argument uses actual trees only. It does not require the enumerated upper bounds to describe realizable histories.

## 4. Tilted weights and short trees

Normalize an original tree by translating its first one to zero. Keep the ordered binary joins, gaps and times. One description can occur in many external configurations. We count it once. A seed of width w with n ones fixes w−n internal zeros and three trailing zeros. At a join add d(g) = min(g−3,3) zeros. These are the extra forced zeros immediately before the next seed, after allowing for overlap with the preceding three trailing zeros. Seed boundaries are always at gaps of at least three, so these charges are disjoint. No requirement is imposed in the middle of a longer gap. If z is the resulting total, independence bounds the probability of a specified located description by p^n (1−p)^z. Define its tilted weight by

    P = (λp)^n (1−p)^z,          λ = 10001/10000.

At each join multiply the children's tilted weights and (1−p)^d(g). We will sum P times the **original** width parameter a = w+1. Only §3 uses the effective size.

Fix one closed interval [p₀,p₁] in the certificate and set Q = 1−p₀. Take W = 29, D = W+2 = 31 and H = 10. Short means w ≤ W. Long trees have a ≥ D. For a short description set

    x = clamp(n/(n+z), p₀, p₁),
    M = ceil(10^32 (λx)^n (1−x)^z) / 10^32.

This bounds P since the untilted monomial peaks at n/(n+z). Use M even when a record contribution occurs many times in a sum.

The following finite recursion gives a superset of the short trees.

1. At each width insert all seeds, using compositions of w−1 into steps 1,2,3.
2. For each smaller left and right pair, take all common R and L record times t, respectively. Require t at least the left formation time and strictly greater than the right formation time. Insert the joined mask with formation time t if (1) gives g ≥ 3 and the target width w = i+j+g, where i,j are the child widths. Add the charges above. Do not test whether f itself was a record.
3. Compute the new mask's records in isolation from time zero, retaining R records at or after formation and L records strictly after formation. Earlier records still enter the running maxima. Keep multiplicities.

In particular every actual short tree appears. A singleton has no records and cannot be a child. A stored child has width at most W−5. For an R record at time t of a left child of width i, a short parent requires t ≤ j−1 ≤ W−i−4 by §1. The code safely keeps t ≤ W−i−3. No such pruning applies to the output counts. They index side (0 for R and 1 for L), width, time, record height, n and z. Sides 2,3 instead index the ordinal among retained records on the same side with t ≥ H, putting time field zero. These latter counts identify trees with at least one, two or three such opportunities.

The bit update in [records.cpp](records.cpp) uses the low bit for the left end. Current ones survive by a right neighbor at distance one or three. A vacant bit is born by the analogous pair on the left. At most 2w live steps and advance at most one per step keep all shifts within 128 bits. Child masks fit in 32 bits. The zero charge satisfies z ≤ w+3−n. For w ≤ 29 there are at most 2^29 masks. The gaps determine the seeds and a tree with multiple seeds has at most six, since each has width at least two and gaps have length at least three. There are at most 4^5 binary shapes and at most 29^5 time assignments by the right child's L record bound. Their product with 2^29 is below 2^64. A specified record bin receives at most one contribution per tree. Integer histogram counts thus fit. All weighted arithmetic is done separately with Python integers and fractions.

## 5. Long trees formed before H

Write X_t for an upper bound on the total of aP for long trees formed by time t. The sum concerns normalized descriptions. The location of a parent and its gap determine the placements of both children.

**Seeds.** A long seed has n ≥ 11 and z ≤ 2n+1, so its monomial is increasing on the whole range in question. Evaluate at p₁. Set q = 1−p₁, b_d = λp₁ q^(d−1) for d = 1,2,3, δ = 1−Σ b_d > 0 and m = Σ d b_d. Set h₁ = 1 and h_j = Σ b_d h_(j−d) over d < j. Stopping at the first step crossing W gives

    X₀ = λp₁ q³ Σ h_j b_d [ (j+d+1)/δ + m/δ² ],

where d ranges from 1 to 3 and W−d+1 ≤ j ≤ W. Indeed all suffixes have total weight 1/δ and their weighted length is m/δ², by the geometric series.

**Two short children.** For every pair of retained records at the same time t from §4 use (1). If g ≥ 3 and i+j+g > W, charge

    M₁ M₂ Q^d(g) (i+j+g+1).

Denote the sum by T_t, pooling times t ≥ H into T_H. In this term even repeated candidate times for a gap are harmless.

**One short child.** For 1 ≤ t < H let A_t sum over the retained R records at t and B_t over the retained L records at t. Each record of height k from a width w tree contributes

    M [1 + (w+2+k)/D].

Indeed g ≤ 2+k and the ratio of the parent parameter to the long child's is at most 1+(w+g)/D. We drop the gap probability here. If the short child is on the left, the long right child is formed by t−1. If the short child is on the right, the long left child may be formed at t.

**Two long children.** For parameters a,b the ratio at a join is (a+b+g−1)/(ab). At fixed t there is at most one gap and g ≤ t+2, giving the bound

    k_t = 2/D + (t+1)/D².

Again the right child is formed by t−1. It follows that a sufficient recursion, rounding each new bound upwards to a multiple of 10^(−12), is

    X_t ≥ [(1+A_t) X_(t−1) + T_t] / [1−B_t−k_t X_(t−1)].       (3)

The denominator is checked positive. To avoid assuming finiteness, truncate the tree height first. Given the bound at t−1, the mass through t at the next height is bounded by the numerator plus (B_t+k_t X_(t−1)) times the preceding height's mass through t. Start with no trees, apply (3), and let the height grow.

## 6. Long trees formed at or after H

For joins involving a long child, sum over **actual** descriptions, using the short tables only to bound their contributions. For fixed children the gaps over all possible first-contact times are distinct, and at each time there is at most one candidate.

**One short child.** For each side of each short tree, let k₁,…,k_N be the retained record heights on that side at t ≥ H. Use the linear coefficient L obtained by summing

    M { Q³ Σ_j [1+(w+2+k_j)/D]
        + Σ_(i=1 to min(N,3)) (Q^(i−1)−Q³) [1+(w+2+i)/D] }.

In fact the baseline Q³ is paid at most once for each eligible record. A positive excess arises only for g−2 = 1,2,3, each at most once for a fixed pair of children. The three excess terms decrease with i. For adjacent i the decrease in the probability factor is Q^(i−1)(1−Q), while the next factor is at most twice this decrease and the bracket increases by just 1/D. This proves the bound even when some small gaps are absent. In particular the ordinal fields of §4 count the possible excess terms without presuming that a particular absolute record height gives a particular gap.

**Two long children.** Put m = min(2a,b) for ordered parameters a,b. At a join (1) and §1 imply

    1 ≤ f = g−2 ≤ t ≤ m−2.

In fact t < 2(a−1) for the left child and t ≤ b−2 for the right. At most m−11 different late times are possible. For fixed children, bound the sum of the weighted parent parameters as follows. With baseline Q³, extend the sum over actual f to all f = 1,…,m−2. This inserts at least nine terms, each at least Q³(a+b). Only f = 1,2,3 can contribute above baseline. Using Q ≥ 7/10 and a+b ≥ 62 gives

    excess ≤ (1+Q+Q²−3Q³)(a+b+4)
           ≤ 3(1−Q³)(1+4/62)(a+b) ≤ 9Q³(a+b).

Thus the inserted terms pay for all excesses. The total is bounded by

    Q³ Σ_(f=1 to m−2) (a+b+1+f) ≤ Q³ m (a+b+m/2).

Both orders occur in the upper sum over all pairs of long children. The average of the two bounds divided by Q³ab is at most 23/8. Indeed for x = max(a,b)/min(a,b) it is 1+3(x+1/x)/4 on [1,2], and 3/2+11/(4x) for x ≥ 2. Set K = 23Q³/8.

**Convergence.** With X = X_(H−1) + T_H, a bound on the total mass of long trees at one greater height is given by the map

    Y ↦ X + L Y + K Y².

Here X_(H−1) includes all early trees and T_H includes all late joins of two short children giving a long parent. Terms with long children use the same height cutoff for both factors, as required by the averaging. The tests are

    L < 1,                 Δ = 4 K X / (1−L)² < 1.                (4)

Then (1−L)/(2K) bounds all iterates from zero. Height truncation and monotone convergence give a finite bound on the long sum. There are only finitely many short descriptions. Consequently the total tilted weight, even multiplied by original width plus one, is uniformly bounded on each parameter interval.

## 7. Certificate and infinite volume

Run `python -B verify.py` in this directory. [The output](check_output.txt) includes the coefficients and the early iterates for the top interval. The following are upward roundings of Δ, computed before rounding the displayed inputs. The tests use exact rational comparisons.

| p interval | upper bound on Δ |
| --- | ---: |
| [0, 0.200] | 0.01705632 |
| [0.200, 0.250] | 0.11389760 |
| [0.250, 0.270] | 0.24699353 |
| [0.270, 0.280] | 0.37024372 |
| [0.280, 0.290] | 0.58773005 |
| [0.290, 0.295] | 0.72266575 |
| [0.295, 0.300] | 0.91710661 |

Take a uniform tilted mass bound F over this finite cover. The origin at time t depends only on the initial interval [−3t,3t]. Keep the product law there and set everything outside to zero. If the origin is one, a live group covers it. For each located description all prescribed ones must be in the interval. At most six charged zeros can fall outside, within three places of the ends. The product probability bound therefore loses at most (1−p)^(−6). There are at most 6t+1 choices of the first original one. By (2) we may remove the tilt to get

    q_t(p) ≤ (6t+1) (1−p)^(−6) F λ^(−(t/2)^α / 2).

The polynomial factor is absorbed by decreasing the exponential constant. Summability, translation invariance and the first Borel–Cantelli lemma give eventual agreement on every fixed finite window. Reflection together with spin exchange commutes with the update, giving the asserted symmetric range. No independence of later spins or monotonicity of the dynamics was assumed.
