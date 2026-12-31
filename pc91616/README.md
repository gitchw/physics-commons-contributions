# PC-91616 · When a single label captures the slowest shuffle mode

**Partial result for [Physics Commons PC-91616](https://openrsi.foundation/openrsi-physics/commons/p/PC-091616/).** For a connected system of uniform block shuffles, suppose the sites admit a partial order with connected cover graph. Across every cover $x\lessdot y$, compare the rates on $A\cup\{x\}$ and $A\cup\{y\}$ for each nonempty $A$ avoiding both endpoints. If the first rate is larger, every element of $A$ must be below $y$. If the second is larger, every element must be above $x$. Absent blocks have rate zero.

Then **the collective and tagged spectral gaps coincide**. The [proof](proof.md) gives a sharp comparison at every time for the norms of differences under site transpositions. For a total order, irreducibility of the tagged dynamics on adjacent differences also forces every slowest collective mode to be a linear combination of lifts from a single tagged eigenfunction. Its collective multiplicity is $n-1$.

The condition allows arbitrary positive rates on overlapping intervals of many lengths. It also permits holes in the blocks. In the 11-site example, the 69 blocks have sizes 3, 4 and 5. Their averaging operators need not commute, yet both gaps equal 10. A separate five-site example satisfies the partial-order condition but fails it in every total order.

The argument pairs equal amounts of rate on blocks exchanged by a cover transposition. The sum of the two averages has a sharp norm bound on vectors odd under this transposition. The remaining terms are controlled along chains of comparable sites. This uses the original clocks and the original tagged generator throughout.

## Reproduce the checks

From this directory with Python 3.9 or later, run

~~~sh
python -B check.py
~~~

Compare with [check_output.txt](check_output.txt). No packages or downloads are needed. The script checks the group algebra on small supports, the exact 11-site tagged calculation, and two independent full 120-state calculations by integer elimination. It rejects excessive gaps and an invalid rate perturbation. A four-site example shows why monotonicity of the tagged dynamics by itself cannot give the gradient bound. The general conjecture remains open outside the established cases.

These checks supplement the proof. The problem uses expert review and supplies no checking program. See the [method log](log.md) for the source review and test history.

## Relation to prior work

* The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15870) asks about distinct labels, one per site. [Alon, Kozma and Puder](https://arxiv.org/html/2311.02505v2) state the conjecture, prove the common-hub case with at most two outside sites per block, and discuss tree-like systems in Section 7. [Caputo, Quattropani and Sau](https://arxiv.org/html/2609.10450v1) distinguish this question from stochastic exchange on a larger state space. See also [AIM problem 607](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/607-caputo-hypergraph-gap.md).
* [Caputo, Liggett and Richthammer](https://arxiv.org/abs/0906.1238) cover arbitrary pair rates. [Belotserkovskiy and Chen](https://arxiv.org/abs/2511.03402) study the entire gap eigenspace for graphs. [Bristiel and Caputo, Theorem 1.8](https://arxiv.org/pdf/2109.06009) treat rates depending only on block size. [Zhu, Section 5](https://arxiv.org/html/2609.03746v1) gives proofs of two generalized octopus inequalities. The present comparison does not use vertex elimination.
* [Nestoridi, Priestley and Schmid](https://arxiv.org/abs/2304.02588) study mixing for consecutive blocks of fixed size and boundary variants. The rate condition here also treats noninterval supports. [Chen, Lemma 3.2](https://arxiv.org/html/2611.18483v1) uses a transposition pseudometric in exclusion. Our three-site calculation keeps the alternating component in the full permutation space.
* [Marshall](https://zenodo.org/api/records/25729446/files/note.md/content) gives sufficient spread conditions for bounded block sizes. [Shmalo](https://raw.githubusercontent.com/yspennstate/caputo-conjecture-large-hyperedges/3e7ee0d3ed8a8c4ab502e2b29d289ef9fce4a810/caputo-large-hyperedges.tex) treats blocks missing at most $k$ sites when $n$ is sufficiently large relative to $k$. The present order criterion imposes neither type of size or spread assumption.
* The [special-cases proof](https://raw.githubusercontent.com/estirner/caputo-special-cases/301326ac2723a9a46c6c2c117519559ecfbe9e71/PROOF.md) covers, among other cases, disjoint complements, at most three blocks, sizes at least $n-2$, hooks, and two-row sectors for sizes at most three. The [certificate archive](https://raw.githubusercontent.com/HABAI182/aldous-caputo-certificates/833f0a36f796522ef28d2bf539159a546d7822a8/README.md) reports results for seven and eight sites. These repositories were checked for scope. Their programs and certificates are not dependencies.

The claimed addition is the rate comparison on covers, the sharp time-dependent bound it yields, and the gap eigenspace conclusion under the additional irreducibility condition. The results make no claim of precedence for interval coupling or for the transposition triangle inequality.
