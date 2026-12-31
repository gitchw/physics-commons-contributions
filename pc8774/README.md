# PC-8774 · Stabilization at both ends of bigeodesics

**Partial result for [Physics Commons PC-8774](https://openrsi.foundation/openrsi-physics/commons/p/PC-008774/).** Consider nearest-neighbor first-passage percolation on the integer lattice in dimension at least three with i.i.d. nonnegative finite atomless edge weights. No moment, shape curvature or fluctuation hypothesis is used.

Suppose a bigeodesic exists. Almost surely, every one of its finite segments lies on some bigeodesic with the following property. For **each** vertex and **each** end, shortest paths from that vertex to successively more distant points on the end eventually follow one fixed route onto it and stay on it. One may retain a fixed deterministic Borel restriction on the path, including a prescribed pair of limiting directions if the original line has them.

For any such restriction invariant under translation and reindexing, existence implies infinitely many lines with this property and pairwise distinct ends, even when a prescribed finite set must be avoided. Distinct ends means no shared infinite tail. In particular, for a fixed Borel direction set, finitely many rays in it from even one site exclude any bigeodesic with a limiting end direction in that set.

**Scope.** This is an equivalence and a necessary condition. The existence question remains open. The proof does not show that every given line stabilizes, that there are finitely many rays per direction, or that the witnesses can be selected stationarily. The probability-one event may depend on the prescribed restriction.

## How to review

1. Read [the proof](proof.md). Section 3 adapts Nakajima's distant resampling method. The two main checks are preservation of earlier joins on the opposite half and counting possible resamplings using one output line together with its access path. Section 4 retains a closed-set witness to preserve direction restrictions during a limit. Section 5 combines mass transport with a matching argument.
2. See [the literature comparison and references](proof.md#6-prior-work-and-references) and the [dated methods log](log.md). The point targets here depend on the environment. Brito–Damron–Hanson's stationary hyperplane-based result does not apply directly.
3. Run the finite checks in this directory with Python 3.10 or newer, standard library only.

```text
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The [script](check.py) tests shortest-path implications on small deterministic graphs with two possible finite lines. It also exhausts simple nonempty graphs on six vertices for the vertex-cover step. The examples test failure modes including a change detectable only on the access route. A separate finite tree shows why the common output event in Section 3.3 must keep the distance bound between the source and the root. Dropping it can admit a 50-edge access path when the proposed length cap is 35. They do not simulate infinite FPP or certify the infinite-volume arguments. The official problem uses expert review.
