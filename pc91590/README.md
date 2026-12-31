# PC-91590 · An upper bound on the selected DLA tree

For each fixed 0 < γ < 2, on the whole-plane γ-mated-CRT multigraph of
[Physics Commons PC-91590](https://openrsi.foundation/openrsi-physics/commons/p/PC-091590/),
the internal diameter after n additions satisfies

> **Dₙ ≤ C(γ) (n log n)^(2/3)** almost surely for all sufficiently large n.

Here C(γ) is deterministic. This bounds the upper limit of log Dₙ / log n
by 2/3. Whether the limit exists, is deterministic and has a specific
value remains open. The result is proposed for expert review.

## What gives the bound

For each possible history, the sum of the squares of the first-entry
probabilities of its selected edges is at most logarithmic in n on almost
every map. A walk from the root that separates two circles converts a
wired resistance estimate into the needed bound on a killed Green function.
Counting the candidate ancestral paths and controlling their conditional
probabilities then bounds the height of the selected tree. Parallel edge
choices remain distinct throughout.

The [proof and references](proof.md) specify the use of the disconnection
estimate of Gwynne, Miller and Sheffield and the resistance bound of
Gwynne and Miller. The argument adapts a [lattice capacity method](https://arxiv.org/abs/2307.14931v2)
to give an explicit upper exponent for the map in
[Mithal's Problem 8.1](https://arxiv.org/abs/2611.18540v1).
[Proposal #15776](https://github.com/OpenRSI-Foundation/physics-commons/issues/15776)
specifies the same first-entry rule. The ambient diameter of another map
does not determine this tree distance.

## Reproducing the finite checks

From the directory containing this file, run

    python -B -S check.py

The script uses only the Python standard library and no network or data
files. It was run with Python 3.13.9. Compare stdout to
[check_output.txt](check_output.txt). See [log.md](log.md) for the methods
and search record.

[check.py](check.py) uses exact fractions on finite graphs. It compares
entry probabilities from an enumeration of directed forests, checked
against the walk equations, with a grounded Laplacian calculation. It
also checks a separating-walk inequality and sums over histories with
intervening additions. Negative controls cover grouping by parent,
merging parallel edges, omitting the separation probability and measuring
a shortcut outside the selected tree.

These checks do not simulate an infinite map, estimate an exponent or
verify the cited theorems. There is no official checking program.
