# PC-8762 · Coexistence beyond the independent-site comparison

Partial result for [Physics Commons PC-8762](https://openrsi.foundation/openrsi-physics/commons/p/PC-008762/). The setting is the zero-field nearest-neighbour Ising model on the simple cubic lattice, with the **full-space** plus and minus boundary limits.

Let $B_*$ be the supremum of inverse temperatures at which some fixed slab's spin marginal under the minus state dominates independent sites at that slab's critical density. The slab width can be chosen separately at each temperature in this definition.

We prove that for some $\delta>0$ **one fixed finite slab** supports infinite paths of both signs almost surely for each $\beta\in[0,B_*+\delta]$, under either state. In the whole lattice each infinite cluster is unique for its sign. In particular there is a nonempty interval of coexistence where homogeneous independent-site domination fails to reach criticality in every slab and in full space.

For an explicit comparison, let $f$ be the log partition function per site and $b$ the solution of $1-e^{3b-f(b)}=p_c^{\rm site}(\mathbb Z^3)$. A sufficient interval is

$$
0\le\beta\le b+\frac{\sqrt{1+8(e^{4b}-1)e^{-24b}}-1}{48}.
$$

The endpoints are defined without substituting simulated thresholds. This result leaves the full high-temperature milestone and the neighbourhood of the Ising critical point open.

## How the proof works

1. Interpolate between independent observations and the spins. For a path event, a pivotal site must have an open neighbour. Its effect gives a strictly positive gain in a connection comparison.
2. Optimize the homogeneous comparison on a fixed slab by balancing the observation rates of its layers. A separate argument treats widths tending to infinity.
3. Near criticality a one- and two-layer probability bound rules out an independent lower comparison even with two checkerboard probabilities per layer. This limitation applies to the comparison process.

See [proof.md](proof.md) for all statements, proofs, comparisons with prior work and links to the sources. See [log.md](log.md) for the work record.

## Reproduction

From this directory, with Python 3.9 or later and only the standard library, run

~~~text
python -B verify.py
~~~

Compare the output to [check_output.txt](check_output.txt). The script uses exact arithmetic for the finite sums in Section 5 and the appendix, proves the polynomial bounds by subdivision, tests the pair identities at selected rational arguments and includes negative controls. The interpolation, thermodynamic limits and percolation arguments require mathematical review. Physics Commons lists expert review for this problem and supplies no official checking program.
