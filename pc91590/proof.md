# An upper bound for the internal diameter in PC-91590

## Result and scope

Fix 0 < γ < 2. Take the whole-plane map and first-entry **edge** law in
[PC-91590](https://openrsi.foundation/openrsi-physics/commons/p/PC-091590/).
There is a deterministic finite constant C(γ) such that, with probability one
over the map and the growth, for all sufficiently large n,

> Dₙ ≤ C(γ) (n log n)^(2/3).

In particular, with d(γ) the ambient ball-volume exponent of Ding and Gwynne,

> 1/d(γ) ≤ liminf log Dₙ / log n ≤ limsup log Dₙ / log n ≤ 2/3.

The upper bound is the contribution. The lower bound is included to specify
the gap. We do not prove existence of the limit, its determinism or its value.
The probability-one statement is for each fixed γ. There is no simultaneous
claim under a coupling of uncountably many parameters.

### Conventions

Write o = 0. The graph G has vertices ℤ, single edges between consecutive
labels, and, for i + 1 < j, one edge for each of B = L, R satisfying

    max(inf B on [i−1,i], inf B on [j−1,j]) ≤ inf B on [i,j−1].

The two standard two-sided Brownian coordinates start at zero and have
increment correlation −cos(πγ²/4). Parallel edges are distinct unit
conductances. Walk steps are uniform over incident edges. Write B_G(v,n)
for the closed graph ball. Euclidean disks below are denoted by U(r), centered
at the origin.

Let Aₜ be the vertex set of Kₜ. A first entry along the particular edge
e = (y,x), with y outside A and x in A, adds y with parent x. Write p_A(e)
for its probability from infinity. Only the selected edges enter the tree.
Fresh sampling makes p_A(e) the conditional probability given the map and
the whole growth history up to the current target A. The height Hₙ from o
satisfies Hₙ ≤ Dₙ ≤ 2Hₙ. We never infer a parent-child relation from
adjacency alone.

We use the following results, with versions listed
in the [references](#references). The map is planar, locally finite and
recurrent, and the first-entry laws from distant vertices converge for all
finite connected targets almost surely. See [GMS] §1 and Lemma 2.5, [GM]
Theorem 1.4, and [M] Definition 1.11 and Propositions 2.1–2.2. The latter
proposition states convergence on incident edges. See also [GP] Proposition
1.7 and [BE] Theorem 1.1 for the underlying harmonic measure results.

## 1. A bound for every possible sequence of additions

First work on a fixed connected, locally finite, recurrent graph as above.
Use a finite source z and a nonempty finite target A. With T_A the first
hitting time, including time zero, define

    g_A(u,v) = E_u[sum over 0 ≤ j < T_A of 1{X_j = v}] / deg(v).

This kernel vanishes on the target in either argument. It is symmetric
by reversal of each killed walk path. It is finite since on each visit to
v outside A there is a positive chance to follow a simple path to A before
returning to v. We abbreviate a singleton target {o} by o.

For any specified first-entry edge e = (y,x) as above, the finite-source
probability p_A^z(e) equals g_A(z,y). Indeed, each visit to y before T_A
has probability 1/deg(y) of using this particular edge next, and such a
step ends the walk. In particular, g_A(y,y) ≤ 1 since y is adjacent to A.

For z outside A ∪ {y}, the strong Markov property at the first visit to y
and symmetry give

    g_A(z,z) − g_{A ∪ {y}}(z,z)
      = P_z(T_{y} < T_A) g_A(y,z)
      = g_A(z,y)² / g_A(y,y)
      ≥ p_A^z(e)².                                               (1)

The middle equality uses g_A(z,y) = P_z(T_{y} < T_A) g_A(y,y).
The probability in (1) refers to a single edge even if y has several edges into A.

Take any sequence starting at {o} of n additions along boundary edges eₜ,
with z outside Aₙ. Sum (1) and stop the walk from z when it hits Aₙ.
Since o belongs to Aₙ, this gives

    sum_{t=1}^n p_{A_{t−1}}^z(eₜ)²
      ≤ g_o(z,z) − g_{Aₙ}(z,z)
      = E_z[g_o(X_{T_{Aₙ}},z)]
      ≤ max_{v in Aₙ} g_o(z,v).                                 (2)

Only finite-source quantities have been subtracted. A bound on the right
uniform in distant z will allow passage to the limit term by term on the
left. No potential kernel asymptotic is assumed.

## 2. From resistance to a uniform interior estimate

Let S be a finite vertex set missing o and assume the component W of o in
G minus S is finite. Let F ⊂ W contain o. Suppose a walk from o has
probability at least b > 0 that its vertices strictly before T_S intersect
every path from F to S. Then for **every** z outside W ∪ S,

    max_{v in F} g_o(z,v) ≤ R_eff(o ↔ S) / b.                     (3)

Here R_eff is the resistance to the wired set S. We prove (3) because
an upper bound on resistance to a set cannot simply be substituted for a
point-to-point bound.

Put h(v) = g_o(z,v). By symmetry and the walk recursion it is nonnegative,
zero at o and harmonic on W except at o. The sum of h over neighbors of o
with edge multiplicities is 1, by the first-entry identity and recurrence.
Thus the conditional expected increment of h along the walk at o is
1/deg(o). At other vertices of W it is zero.

Write m for the maximum of h on F. If m > 0, there is a path from a maximizer
in F to S on which h ≥ m. Otherwise its component in the superlevel set
inside W ∪ S would lie in W, miss o and be finite. The maximum on that
component propagates to every neighbor by harmonicity, contradicting
connectedness to o. On the disconnection event the walk therefore attains
h ≥ m before T_S.

Stop the walk started at o at the first such attainment or T_S, whichever
comes first, and call this time τ. Summing the conditional increments gives

    b m ≤ E_o[h(X_τ)]
        = E_o[number of visits to o strictly before τ] / deg(o)
        ≤ g_S(o,o) = R_eff(o ↔ S).

The last identity is the unit-conductance Green function formula [GM],
equation (2.1). Stopping is justified by first truncating at a deterministic
time, then using boundedness on W ∪ S and monotone convergence for the visits.
The case m = 0 is immediate. This proves (3).

## 3. A logarithmic sum of squares on the specified maps

Let Qₙ(G) be the maximum, over all sequences of n boundary-edge additions
from o, of

    sum_{t=1}^n p_{A_{t−1}}(eₜ)².

This finite maximum is a function of the rooted graph alone. There are
finitely many choices at each step, and even additions of probability zero
can be allowed. Any sequence extends on the infinite connected map, so Qₙ
is nondecreasing. We claim that, almost surely on maps, for all large n,

    Qₙ(G) ≤ C₀ log n.                                             (4)

All bound constants can be chosen deterministically for fixed γ.
The threshold for "all large n" can depend on the realization.

Use the mesh ε version of the map on εℤ, with intervals of length ε
and exactly the same convention on double edges. Under rescaling of the labels
it has precisely the original rooted law, by Brownian scaling. Use its
whole-plane space-filling SLE of parameter 16/γ² on the circle-average
embedding of a γ-quantum cone, parameterized by quantum area as in [GMS]
§§1.2, 1.4–1.5 and [GM] §3.1. The root cell contains 0. The cells
η([x−ε,x]) are compact and connected, adjacent cells meet, and only
finitely many meet a compact set since the curve tends to infinity at both
ends. Write V(E) for cells meeting E, identified with their vertices.

In particular this is the γ-quantum cone case of [GMS] §3. The walk in
[GMS] Definition 3.5 is conditional on this environment.

Fix r = 1/4 and ρ = 3/4. Write S = V(∂U(2r)) and I = V(∂U(r/2)).
Choose 0 < q < 2/(2+γ)². For sufficiently small ε the following three
properties hold together except with probability at most
C ε^a + C (log(1/ε))^(−a), for some a > 0.

1. Every cell meeting U(ρ) has diameter at most ε^q. This is [GMS]
   Lemma 2.7, reducing its positive power if needed.
2. With the environment fixed, the walk from o has probability at least
   b > 0 of disconnecting I from S before hitting S. This is [GMS]
   Lemma 3.11, equation (3.35), with center 0. The radius satisfies its
   lower cutoff for small ε, U(2r) ⊂ U(ρ), and o belongs to V(U(r)).
   Disconnection means that the visited vertices meet every joining
   path, also the convention in [M] Definition 1.7.
3. R_eff(o ↔ S) ≤ C log(1/ε) by [GM] Proposition 3.4, equation (3.6),
   with the radius in that proposition equal to 2r. Its error is only a
   negative power of log(1/ε).

Take ε = n^(−M) for a fixed M with Mq > 1. For large n the entire union
of cells of F = B_G(o,n) lies in U(r/2). Indeed, along a path of at most
n steps from the root, the first cell contains 0 and each successive cell
meets the preceding one. Induction using property 1 bounds the distance of
every point reached by (n+1) ε^q < r/2. This also verifies membership in
V(U(ρ)) at each use of the diameter estimate.

The component W of o off S is finite, since any connected chain of cells
from the root reaching outside U(2r) meets its circle. Also F ⊂ W.
Every graph path from F to S meets I by connectedness of its union of cells.
Its segment from that visit to I until it reaches S joins I to S.
Thus property 2 supplies the hypothesis of (3). Every n-step history lies
in F. Combining (2) and (3), and sending z to infinity outside the finite
set W ∪ S, proves Qₙ ≤ C log(1/ε)/b on this event. The convergence of the
first-entry probabilities is used for finitely many terms at each n.

The bound concerns only the graph, so the equality in law transfers its
failure probability to the original map. With nⱼ = 2^(2^j), the resulting
errors are summable over j. No independence or coupling of the auxiliary
embeddings is required. Borel–Cantelli gives the bound eventually on this
sequence. Between nⱼ and n_{j+1}, use Qₙ ≤ Q_{n_{j+1}} and
log n_{j+1} = 2 log nⱼ to obtain (4). We interpolate the sum of squares
here, before bounding the height.

## 4. Counting paths in the random environment

Let Nₙ = |B_G(o,n)| and let Δₙ be the largest full degree of a vertex in
this ball. By [DG] Theorem 1.6, log Nₙ / log n → d(γ) almost surely.
By [GMS] Lemma 2.5, the root degree has an exponential tail. We explain why
almost surely, eventually,

    N₂ₙ ≤ n^s,      Δₙ ≤ C₁ log n,                                (5)

for deterministic s > d(γ) and large enough C₁. Here N₂ₙ denotes the size
at radius 2n. The first bound is immediate. For the second, the map on ℤ
is stationary under label shifts by the stationarity of Brownian increments.
Consequently, for any u,

    E[ sum_{x in B_G(o,n)} 1{deg(x)>u} / |B_G(x,n)| ]
      = P(deg(o)>u).

Indeed, shift each summand by −x. The condition that x is in the original
ball becomes that −x is in the new root ball, and summing cancels its size.
Tonelli applies. If Δₙ > u and N₂ₙ ≤ n^s, the sum inside the expectation
is at least n^(−s), since B_G(x,n) ⊂ B_G(o,2n) for every x in B_G(o,n).
Hence the probability of this joint event is bounded
by n^s times the root tail. Set u = C₁ log n and take C₁ large enough for
summability. This proves (5) without assuming independence of the degrees
or an expected volume estimate.

Consider the induced multigraph on the ball for counting possible walks
only. Its simple graph is planar. Every nonempty subgraph has a vertex of
degree at most five by the planar edge bound. Successively remove such
vertices, orienting edges from the removed vertex to those still present.
Orient parallel copies together. There are at most two copies, so the
directed count matrix B has row sums at most 10 and column sums at most
Δₙ. For any real vector f, Cauchy–Schwarz row by row gives

    ‖Bf‖₂² ≤ 10 sum_{i,j} B(i,j) f(j)² ≤ 10 Δₙ ‖f‖₂².

The symmetric adjacency matrix J = B + Bᵀ has Euclidean operator norm at
most 2√(10Δₙ). The number of possible rooted simple paths of k ≤ n edges,
with parallel choices distinguished, is bounded by the number of walks (here 1 is the all-ones vector)

    (J^k 1)(o) ≤ √Nₙ (2√(10Δₙ))^k.                               (6)

These ambient walks merely enumerate candidates. The next step requires
each edge of the candidate to be selected in order.

## 5. Adaptive probabilities along an ancestral path

Fix a map satisfying (4) and (5). Write P_G and E_G for growth conditional
on this map. Fix a simple path starting at o, with each prospective
first-entry edge directed from child to parent. Fix k times
1 ≤ t₁ < ⋯ < tₖ ≤ n. Let Eᵢ be the event that the prescribed i-th edge
is selected at tᵢ and let pᵢ be its conditional probability given the
history just before that time, set to zero for an ineligible edge.

Define Zᵢ = 1{Eᵢ}/pᵢ when pᵢ > 0 and Zᵢ = 0 otherwise. Its conditional mean
is at most 1. Successive conditioning gives E_G[∏ Zᵢ] ≤ 1. On the joint
event, outside a null event, all pᵢ are positive and

    ∏ pᵢ ≤ ((sum pᵢ²)/k)^(k/2) ≤ (Qₙ/k)^(k/2).

The first inequality is arithmetic–geometric mean applied to pᵢ².
The last step uses actual selected edges in the same history, with all
other steps contributing nonnegative terms. Since the joint indicator
equals (∏ Zᵢ)(∏ pᵢ) almost surely, its probability is at most (Qₙ/k)^(k/2).
This calculation permits arbitrary intervening additions and does not
replace random transition probabilities by independent factors.

Height at least k requires a selected path of length k with increasing
birth times. Apply (6) and the union bound over at most (e n/k)^k choices
of times, where e is Euler's number. This gives the conditional tail

    P_G(Hₙ ≥ k) ≤ √Nₙ [ 2e √(10 Δₙ Qₙ) n / k^(3/2) ]^k.          (7)

Take k = ceil(A (n log n)^(2/3)) with A fixed so large that
2e √(10 C₀ C₁) / A^(3/2) ≤ 1/2. For all sufficiently large n this k is
at most n. By (4) and (5) the right side is at most n^(s/2) 2^(−k),
summable over all n. Conditional Borel–Cantelli gives the asserted upper
bound on Dₙ by the tree height inequality. Integrating this conditional
probability-one conclusion over the full-measure set of maps proves the
joint statement.

Finally Aₙ has n+1 vertices and is contained in B_G(o,Hₙ). Thus Hₙ tends
to infinity by local finiteness, and [DG] Theorem 1.6 yields the stated
lower bound for the liminf. This uses the ambient metric in only one
direction. It does not allow unselected edges to shorten Dₙ.

## Relation to earlier results

[M] Theorem 1.12 gives an unspecified positive power saving over linear
growth, via a pointwise bound on harmonic measure. The explicit upper
exponent here comes from a sum over the additions. [LS] Lemma 5 and
Corollary 6 use capacity increments and a product estimate along selected
times for lattice growth. The new steps for this problem are (1)–(4) for
the prescribed edge law and random geometry, combined with (5)–(7) to
bound the selected tree. We make no claim of priority for the lattice
method, the exponent 2/3 in lattice DLA, or the volume lower bound.

[GP] Theorem 1.4 concerns the ambient diameter on a different random map,
the uniform infinite spanning-tree-weighted map. Its value 2/d is not
transferred to this process, even for γ = √2. The question here concerns
external DLA measured internally, with fresh first entries from infinity.

## References

- [M] Deven Mithal, [Internal diameter bounds for DLA on random planar maps under invariance principles](https://arxiv.org/abs/2611.18540v1).
- [GMS] Ewain Gwynne, Jason Miller and Scott Sheffield, [Harmonic functions on mated-CRT maps](https://arxiv.org/abs/1807.07511v3).
- [GM] Ewain Gwynne and Jason Miller, [Random walk on random planar maps: spectral dimension, resistance, and displacement](https://arxiv.org/abs/1711.00836v4).
- [DG] Jian Ding and Ewain Gwynne, [The fractal dimension of Liouville quantum gravity: universality, monotonicity, and bounds](https://arxiv.org/abs/1807.01072v3).
- [LS] Ilya Losev and Stanislav Smirnov, [How long are the arms in DBM?](https://arxiv.org/abs/2307.14931v2).
- [GP] Ewain Gwynne and Joshua Pfeffer, [External diffusion limited aggregation on a spanning-tree-weighted random planar map](https://arxiv.org/abs/1901.06860v4).
- [BE] Nathanaël Berestycki and Diederik van Engelenburg, [Harnack inequality and one-endedness of UST on reversible random graphs](https://arxiv.org/abs/2110.05100v1).
