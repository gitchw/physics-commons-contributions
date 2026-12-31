# PC-91608 · One calibrated off-axis spectrum is nonunique

**Two distinct admissible circular lenses can have exactly the same complex diffraction spectrum at every positive frequency.** The [proof](proof.md) establishes existence at the stated offset $1/32$, mass $99/64$ and edge delay zero. The profiles can be arbitrarily close to a specified base lens in $C^2$ and coincide with it near all three images. For any fixed finite list of continuous real observables, a pair exists that also matches that list.

The proof works with the entire cumulative area in delay. Two disjoint radial intervals cover a common time window using opposite angular endpoints. On both branches the map to the other endpoint stretches time. A high-derivative estimate uses this stretching to keep finite-dimensional antipodal matches from collapsing to a single lens in the weak limit. No explicit pair of perturbed profiles or reconstruction algorithm is claimed.

## Checking the result

Read [Sections 1–6](proof.md) for the proof, especially (1) for the signed area, (3)–(5) for the moving endpoint and (9) for the nonzero limit. [PC-91608](https://openrsi.foundation/openrsi-physics/commons/p/PC-091608/) uses expert review. There is no official checking program.

From this directory, run the independent finite checks with Python 3.10 or newer and the standard library.

~~~sh
python -B -I check.py
~~~

Compare with [check_output.txt](check_output.txt). [The script](check.py) uses exact rational arithmetic for the geometry, a log-series enclosure, the expansion bound, two crossing test strips, formal series reversion and nine negative controls. These tests do not certify the infinite-dimensional argument. The [methods log](log.md) gives details and sources.

## Starting points

- [Proposal #15811](https://github.com/OpenRSI-Foundation/physics-commons/issues/15811) and [Zhang and Cui's pinned materials](https://github.com/DelicateNorman/single-spectrum-circular-lens/tree/0c6e4e4802f1450873770e05a3aab1570a069f4e) identify the relevant overlapping case. Their aligned-data example has different off-axis third moments.
- [Mark Powell, The Borsuk–Ulam Theorem, Theorem 1.1](https://www.maths.gla.ac.uk/~mpowell/BorskUlam.pdf#page=1) gives the finite-dimensional topological input.
