# A lower bound of 21 rays in complex dimension five

## Statement and scope

Let $S$ be a finite set of distinct rays in $\mathbb C^5$. Form $G$ with one vertex per ray and an edge for **every** orthogonal pair. Write $\Delta$ for its maximum degree. A stable transversal is a set of pairwise nonorthogonal rays meeting every orthogonal five-element subset of $S$. Such a set meets each basis exactly once. Its indicator is precisely an assignment allowed in [PC-91368](https://openrsi.foundation/openrsi-physics/commons/p/PC-091368/).

**Theorem.** Using the ten-event results specified below, every such $S$ of at most 20 rays admits a stable transversal. If $|S|=21$ and there is no stable transversal, then $\Delta=9$. Thus

$$
21\le m_5\le 29.
$$

There is also a restriction on the case left at 21. For every degree-nine ray, **every** uncolorable subfamily of the inherited contexts defined below must use all eleven residual rays.

The 29-ray upper bound is due to Cabello, Estebaranz and García-Alcaine [3]. We neither construct a smaller set nor settle the 21-ray case. No step of the lower bound restricts the coordinate alphabet or assumes a real representation.

## 1. Prior results and the high-degree case

We use two literature inputs.

1. A Greenberger–Horne–Zeilinger (GHZ) proof of the kind below requires at least ten event rays [1, 2]. It follows in particular that deleting a closed neighborhood in a KS set leaves at least ten rays.
2. At ten events, with all orthogonal pairs retained and an inclusion-minimal uncolorable family of contexts, the only faithful possibilities are $H_3,H_4,H_5$ of [2, Table A1 and Appendix A.2]. This is the computational classification we import. The checker independently derives the required spans from those three rows. It does not regenerate the classification.

For clarity, select a unit vector $v$ on any ray of a Kochen–Specker (KS) set, meaning a set with no stable transversal. Delete its ray and its orthogonal neighbors. Every original basis $B$ avoiding $v$ leaves a context $A=B\setminus N(v)$ of mutually orthogonal residual rays. Its span contains $v$ by expansion in $B$. A stable transversal of these contexts would extend by selecting $v$ and setting its neighbors to zero. Thus the residual family is uncolorable even though all its spans contain the same unit vector. This is the GHZ reduction of [1, 2]. Every remaining ray has nonzero overlap with $v$.

Let $n=|S|\le21$. The first input gives $\Delta\le n-11\le10$. We claim that no uncolorable subfamily of inherited contexts can have union of size ten. Work on that union with its full induced graph, retaining an inclusion-minimal uncolorable subfamily. It still uses all ten rays by the first input. For each retained $A$, choose an original basis giving it. Its completion $Q_A$ consists of $5-|A|$ neighbors of $v$ orthogonal to all of $A$.

The following facts suffice. Labels are those of [2], with $A$ in a string denoting ray 10.

- $H_5$ has rank six and cannot occur.
- In $H_3$, `268A` spans all ten rays. The sole completion ray is orthogonal to all ten and also to $v$, exceeding the degree cap.
- In $H_4$, let $T$ consist of `157`, `149`, `379`, `36A` and `48A`. Any two span the whole four-dimensional residual span. Their five completion pairs must therefore be disjoint, since a shared completion ray would have at least eleven neighbors. This already requires ten neighbors of $v$.

These are the arguments of [2, Appendix D], with the same counts applying also at degree nine. To handle degree ten, use the additional context `25`. Adjoining `25` to the members of $T$ in the indicated order gives ranks $3,4,4,4,4$. Its three completion rays can therefore reuse at most the two from `157`. This would require at least eleven neighbors of $v$.

It follows that every uncolorable inherited subfamily uses at least eleven rays. In particular

$$
\Delta\le n-12\qquad (n\le21).
$$

This also proves the stated coverage condition when $n=21$ and $\deg(v)=9$.

### Exact span check

For event $i$, take $y_i=P_i v$, with $P_i$ its rank-one orthogonal projector, and add $y_*=v$. The nonzero $y_i$ represent their rays. With $G_{ij}=\langle y_i,y_j\rangle$ in this paragraph only, the relations are

$$
G_{**}=1,\qquad G_{ii}=G_{i*}=G_{*i},\qquad G_{ij}=G_{ji}=0\quad(i\perp j),
$$

$$
\sum_{i\in C}G_{ki}=G_{k*},\qquad
\sum_{i\in C}G_{ik}=G_{*k}
$$

for each listed context $C$ and every $k$, including $*$. In `event_gram`, rational elimination has 121 pivots on the 121 **ordered** entries for each of the three graphs. These linear systems therefore determine all entries even over $\mathbb C$. Ranks of any selected rows give the corresponding span dimensions because the Gram map preserves linear dependence among its generating vectors. Only necessity of these equations is used.

## 2. A small family of indispensable bases

Suppose a counterexample exists and take one with as few rays as possible. For the 21-ray assertion, apply this argument after excluding all smaller sizes. Within its full graph take an inclusion-minimal uncolorable family $\mathcal F$ of bases. Keep **all edges** as constraints. Every ray occurs in $\mathcal F$. Otherwise deleting an unused ray would leave an uncolorable family on a smaller set. Write $m=|\mathcal F|$.

**Three-context lemma.** Three nonempty sets of mutually orthogonal rays in $\mathbb C^5$ whose spans contain a common unit vector have a stable transversal. The sets may overlap and may be incomplete.

Let $P,Q,R$ project onto their spans. For any unit vector $x$,

$$
2\operatorname{Re}\langle x,QRx\rangle
=\langle x,((Q+R-I/2)^2-I/4)x\rangle\ge-1/4 .
$$

Take the trace on the range of $P$ in an orthonormal basis starting with the common vector. Its contribution is 1, so $\operatorname{Re}\operatorname{tr}(PQR)\ge1-4/8>0$. Expanding the three projectors into the original rank-one summands gives a nonzero product of three cyclic inner products. The corresponding rays are pairwise nonorthogonal. Repeated choices designate the same ray. Fewer than three nonempty contexts are handled by repetition.

If a ray occurs $t$ times in $\mathcal F$, selecting it leaves $m-t$ inherited contexts, all spanning that ray. They must be uncolorable, so $m-t\ge4$. Hence $m\ge5$, and equality would require five disjoint bases and 25 rays. Thus $m\ge6$, and $m\ge7$ if some ray occurs at least three times.

We now assume $\Delta\le8$. This suffices through order 20 by Section 1. At order 21 it is the case still to exclude to force degree nine.

## 3. How the bases can intersect

Distinct bases share at most three rays, since four determine the fifth. We use a consequence of minimality repeatedly. If $C\subseteq A\cup B$ for three distinct bases in $\mathcal F$, then $C$ is redundant. In fact $C$ must contain $A\cap B$ because each missing common ray would be orthogonal to all of $C$. The two parts of $C$ outside the common rays split the remaining space into orthogonal complements. Every ray of $A\setminus C$ lies in the span of the part from $B$, and every ray of $B\setminus C$ lies in the span of the part from $A$. A stable set hitting $A,B$ cannot avoid $C$. This contradicts the choice of $\mathcal F$.

### Bases through one ray

Three bases through one ray have union of size at most nine. Their pairwise intersection sizes, up to order, must be

$$
(3,3,3)\quad\text{or}\quad(3,3,2).
$$

An intersection of size one already gives a union of nine for two bases, forcing redundancy of the third. If two share exactly two rays, their union has size eight, so the third uses four old rays and one new one. In the three-space perpendicular to the common pair, the two disjoint residual triples are orthonormal bases. Their transition matrix has at most one zero. Two zeros on a row or column would identify a ray, and zeros in different rows and columns would leave those rows with just one common nonzero position, contrary to orthogonality. The four old rays must therefore consist of both common rays and the unique orthogonal cross pair. Indeed they must use both residual triples since four shared rays are impossible. The fifth ray is determined. This gives $(3,3,2)$ with two rays common to all three.

If all intersections have size three, the exclusive pairs of two bases are distinct disjoint bases of the same plane. No ray from one pair is orthogonal to a ray from the other. A third basis sharing three with each must contain their whole common triple. It adds a fresh pair in the plane. Both types of three-base family use exactly nine rays.

No ray occurs in four bases. With an intersection of size two the preceding unique completion leaves room for only one other basis. If all intersections have size three, four bases would require the common triple and four disjoint pairs, exceeding nine.

### Components for intersections of size three

Join two bases when they share three rays. At a fixed basis, each such neighbor retains a triple and exchanges the complementary pair. Two retained triples meet. Distinct exchanges introduce disjoint pairs outside the central basis, by the nine-ray count just proved. If there were three neighbors, their three retained triples could have no common ray, and any two meet in at least two rays by the preceding classification. Equivalently the three exchanged pairs on the central basis intersect pairwise. Their union has size at most four, leaving a common ray, a contradiction.

A path of three edges on four distinct bases is impossible too. Each consecutive triple of bases has at least two rays common to its three members. These two sets of common rays lie in the same three-ray intersection of the middle two bases, hence intersect. That would put one ray in four bases.

The connected components consequently have the following forms. The last column gives, in order, the number of rays of each basis belonging to no other basis of its component.

| Component | Number of bases | Union size | Internal multiplicities above one | Available positions |
|---|---:|---:|---|---|
| Single | 1 | 5 | none | 5 |
| Pair | 2 | 7 | three rays used twice | 2, 2 |
| Triangle | 3 | 9 | three rays used three times | 2, 2, 2 |
| Path | 3 | 9 | two rays used three times and one additional ray on each path edge | 2, 1, 2 |

Any ray occurring in three bases lies within one such component. Intersections between different components use only available positions. They have size at most one unless both components are singles. To see this, suppose $B$ shares a triple with $A$ and shares two rays with an external $C$. These two intersections are disjoint, or a three-base family through one ray would cross components. Thus $B\subseteq A\cup C$, which is impossible.

Let $a,b,c,d$ count singles, pairs, triangles and paths, respectively. Only $3c+2d$ rays occur three times, so

$$
m=a+2b+3c+3d,\qquad 5m\le 2n+3c+2d\le 2n+m .
$$

In particular $m\le\lfloor n/2\rfloor$.

## 4. Orders through 19

For $n\le18$ we have $\Delta\le6$. A ray in two bases with intersection size $k$ already has $9-k$ neighbors in their union. Thus every nonempty intersection has size three, and no ray lies in three bases. The family consists of disjoint components of one or two bases, so $n\ge7m/2\ge21$, a contradiction.

For $n=19$, the cap is seven. No ray lies in three bases, and intersections of size one are impossible. The $b$ pair components are isolated. The $a$ singles form a graph of intersections of size two, with maximum degree two since its incident pairs are disjoint. For $e$ edges,

$$
19=5m-3b-2e,\qquad e\le a=m-2b.
$$

This gives $19\ge3m+b$, so $m=6$. Then $3b+2e=11$ forces $b=1$ and $e=4$. The four singles form a four-cycle. Select one ray on each of two opposite edges. Each already has seven neighbors in its two bases and can have no external conflict. Any ray in the shared triple of the isolated pair completes the transversal, a contradiction.

## 5. Finite check for orders 20 and 21 at degree at most eight

The remaining calculation uses `check.py`. It first generates small incidence matrices, then tests whether any extra orthogonalities consistent with the degree cap and necessary geometric conditions could prevent a transversal. The tests below are one-way exclusions. There is no assumption that a surviving partial graph has a complex realization.

### 5.1 Generating the incidence data

For each $6\le m\le\lfloor n/2\rfloor$, `shapes` uses the table and inequalities in Section 3, including the restriction on $m=6$ from Section 2. An external intersection has a symmetric integer entry $w_{ij}$ counting rays shared between bases $i,j$ of different components. All diagonal blocks vanish. The upper bound is two between singles and one otherwise. Denote the available positions by $p_i$ and the row sums by $s_i$. The unused available positions are private to their bases. Hence

$$
0\le s_i\le p_i,\qquad
\sum_i s_i=2(5a+7b+9c+9d-n).
$$

Each external ray reduces the sum of the component union sizes by one. In `patterns`, `required` is this reduction and `internal` lists each multiply used ray of a component once, grouped by its exact set of bases. This explains the formula using the sum of available positions. A matrix entry $w_{ij}$ produces that many rays of incidence $\{i,j\}$, and $p_i-s_i$ rays have incidence $\{i\}$. Together these data specify all selected bases.

The following three geometric filters apply to positive external entries.

1. A basis cannot link to both members of a three-ray intersection. Its two distinct linking rays would be from the disjoint orthonormal pairs of the same plane and could not be orthogonal.
2. In a triangle of external links, all link rays are distinct and pairwise orthogonal. If their total is greater than five this is impossible. At total five, the weights are $2,2,1$. The basis incident to both twos has a uniquely determined fifth ray, namely the ray of the opposite link. That would make an external ray occur in three bases.
3. Four indices cannot have all six external links. Pick one ray from each link. The three pairs of opposite links span three mutually orthogonal spaces of dimension two each. This would need at least six dimensions.

Here are the details of the enumeration, including symmetry handling.

- `profiles` sorts row sums within each component under its symmetries, exchanging just the ends for a path. Components of the same type are then sorted by their tuples. Relabeling bases achieves this order.
- `matrices` fills the strict upper triangle in row order and reflects each entry. The remaining requirement $k$ of the current row must fit the remaining column capacities. If the total unfilled sum on later vertices before this row is $L$ and the row needs $r$, there will be $(L-r)/2$ edges counted with multiplicities strictly among later vertices. No single later vertex may still need more than this number after its entry in the row. This gives the lower bound using `rest`. The other bounds enforce remaining capacities and the entry limits.
- For equal-profile interchangeable positions, take the lexicographically greatest upper triangle among their permutations. These positions are singles of equal row sum, or positions of equal capacity and equal row sum in the same component. For indices $h<i$ of this kind, compare their rows in increasing column order, omitting columns $h,i$. The earlier row must be lexicographically at least the later row. Indeed, swapping $h,i$ would otherwise improve the first changed upper-triangle entry, whether the first difference occurs before $h$, between $h,i$, or after $i$. The column test while filling an earlier row checks the prefix of this same condition. The row-end test compares the remaining entries when the earlier prefixes agree. Thus at least one labeling is retained. Full isomorphism reduction is unnecessary.

The filters and row bounds give necessary conditions. In particular, we do not prescribe which other bases must or must not be present in $S$.

### 5.2 Testing the full pair constraints

Start with the edges within all selected bases. For each ray $x$, let $I(x)$ be its set of selected bases. The starting neighbors of $x$ are the other rays whose incidence sets intersect $I(x)$. Any candidate transversal is an exact cover of the basis indices by disjoint incidence sets, choosing one ray per set. We allow **every** further pair to be an edge unless prevented by necessary conditions.

In `easy_cover` a class consists of $k$ rays having the same incidence set. If the union of their incident bases has size $u$, each ray has at most $9-u$ extra neighbors. Call this number its slack. In an exact cover, zero-slack classes cannot conflict with any other chosen class. Consequently, an exact cover with at most one positive-slack class always works. If there are two, of sizes $k,l$ and slacks $r,s$, all choices could conflict only if $l\le r$ and $k\le s$. The direct check uses only these sufficient conditions for a transversal.

For other patterns `exclude` works with labeled rays. The node considers only full graphs extending its current edges. Different children may concern different extensions.

- Reject degrees above eight. For each selected basis $B$, the support of an outside ray $x$ in $B$ is contained in $B\setminus N(x)$ for the current graph. Fewer than two possible coordinates would give a zero vector or an existing basis ray. Two disjoint possible supports force orthogonality, including for complex coefficients. Add these edges to closure in `close`.
- Enumerate exact covers by choosing a ray hitting the least uncovered basis and deleting all indices it hits, forbidding double coverage. Consider any such cover stable in the current graph. For it to fail, at least one pair of its rays must be an additional edge. Both endpoints must have current degree below eight. If there is no such pair, this transversal is protected in every admissible extension.
- Otherwise branch by adding one candidate edge at a time for that cover. The choice of which stable cover to attack affects only speed. Every uncolorable extension is included in at least one child. The graph gains an edge on each descent. If there is no stable cover left at a node that passed the geometric tests, the verifier stops with an unresolved case. It never treats such a node as excluded.

Thus every branch ends either in a necessary-condition failure or in a certified transversal. This also accounts for edges implied by full bases outside $\mathcal F$, as well as edges in no basis. A transversal at a leaf needs to meet only $\mathcal F$, which already contradicts its defining uncolorability.

### 5.3 Results

Run `python -B -I check.py`. The counts are generated rows including possible isomorphic repetitions. Nodes include roots of the residual searches. The last two columns partition terminal nodes into geometric or degree exclusions and protected transversals.

| Rays | Bases | Patterns | Direct | Nodes | Impossible | Protected |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 6 | 611 | 554 | 1017 | 367 | 44 |
| 20 | 7 | 4463 | 4247 | 430 | 225 | 3 |
| 20 | 8 | 3229 | 3156 | 98 | 76 | 1 |
| 20 | 9 | 207 | 207 | 0 | 0 | 0 |
| 20 | 10 | 0 | 0 | 0 | 0 | 0 |
| 21 | 6 | 519 | 439 | 1682 | 357 | 126 |
| 21 | 7 | 7429 | 7131 | 1171 | 390 | 43 |
| 21 | 8 | 14688 | 14331 | 662 | 391 | 10 |
| 21 | 9 | 1620 | 1581 | 86 | 35 | 12 |
| 21 | 10 | 0 | 0 | 0 | 0 | 0 |

No unresolved node occurs. This finishes the exclusion through order 20. At order 21 the remaining possibility has maximum degree nine, as claimed.

## 6. Upper bound and controls

For [3, Section 4], the checker forms the two zero-padded copies of the specified four-dimensional set, takes their union and removes the two specified axes. It also checks the data in [4, Appendix 2]. In each case the integer representatives give 29 distinct rays, 151 orthogonal pairs and 16 bases. Of the pairs, 25 belong to no complete basis. A separate recursion chooses a ray of an uncovered basis and forbids all its neighbors. Both examples are uncolorable even if one drops the 25 extra edges. Deleting any single ray permits an assignment with all surviving edges enforced. These checks validate benchmarks and make no uniqueness claim.

For an additional control we give the branching procedure the incidence data of the first example at a loose cap of 28. It correctly fails to exclude this KS configuration. Further tests check rejection of a repeated ray and an outsider with only one possible coordinate, and the forced edge between rays with disjoint supports.

## References

1. Z.-P. Xu, J.-L. Chen and O. Gühne, [Proof of the Peres conjecture for contextuality](https://arxiv.org/pdf/2001.07656), particularly the GHZ reduction and ten-event minimum.
2. D.-Z. Bu, F.-L. Wu and Z.-P. Xu, [Complete Proof of the Peres Conjecture for Contextuality](https://arxiv.org/pdf/2612.27917v1), Definition 1, Lemmas 1 and 4, Section 3 and Appendices A and D. [Fixed graph and context data](https://github.com/a3yz4hm/complete-proof-peres-conjecture/blob/d7ab17ef2c987c7631ae6559715dc5351994250a/lbpc21_dimension6_uniqueness/lbpc21_reproducibility/gram_witnesses/templates.json).
3. A. Cabello, J. M. Estebaranz and G. García-Alcaine, [Recursive proof of the Bell-Kochen-Specker theorem in any dimension greater than three](https://arxiv.org/pdf/quant-ph/0504217), Section 4.
4. M. Pavičić and M. Waegell, [Generation of Kochen-Specker contextual sets in higher dimensions by dimensional upscaling whose complexity does not scale with dimension and their applications](https://arxiv.org/pdf/2305.08267), Figure 2 and Appendix 2.
