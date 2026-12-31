# PC-91579 | Unit-height Newton drag

**Partial result.** Every minimizer under the threefold dihedral restriction of [PC-91579](https://openrsi.foundation/openrsi-physics/commons/p/PC-091579/) has exactly that symmetry group. Whether any of these profiles minimizes over **all** concave profiles remains open.

| Class of profiles on the unit disk | Certified comparison |
|---|---:|
| Unrestricted | $J>0.93663$ |
| Invariant under rotation by $120^\circ$ | $J>1.05989$ |
| Invariant under a rotation of order 4 | $J>1.10602$ |
| Invariant under a rotation of order 5 | $J>1.12858$ |
| Invariant under a rotation of order at least 6 | $J>1.14172$ |
| One explicit threefold dihedral competitor | $J<1.1381828268$ |

Consequently all rotations of order at least six are excluded for every unrestricted minimizer as well. These bounds leave orders four and five undecided in the unrestricted class.

A further necessary condition measures the directions of the outer normals of the horizontal sections. Write $Z_3$ for the arclength average of $e^{3i\theta}$ on a section boundary, extended by zero above the profile. For any threefold rotationally invariant profile with $J\le1.138183$,

$$
\int_{0.3839}^1 |Z_3(t)|^2\,dt>0.0128.
$$

The [proof](proof.md) gives a separate threshold on $|Z_3|$ and a condition involving modes two through five without any symmetry hypothesis. It combines a continuous height-dependent inequality with section geometry. The upper certificate uses an outer polygon, exact supporting planes and a coverage check.

## Verification

From this directory, using Python 3.10 or newer with the standard library only, run

```sh
python -B check.py
```

Compare with [check_output.txt](check_output.txt). The [arithmetic verifier](check.py) imports [the rational hull check](hull.py). The calculation includes four negative tests. The problem is designated for expert review. The script checks the numerical certificates, while the analytic steps require reading the proof. See [the method log](log.md) for provenance and separate exploratory checks.

## Sources and scope

- [PC-91579](https://openrsi.foundation/openrsi-physics/commons/p/PC-091579/) and [proposal #15748](https://github.com/OpenRSI-Foundation/physics-commons/issues/15748) specify the two classes and unit height.
- MV2, [finite-height article](https://www.munimtech.com/research/newton-finite-height-lower-bound) and [Theorem F1 at a fixed revision](https://github.com/munimtechnologies/newton-tall-bodies/blob/ada7558d00b5113d027ab6031b2036e6c0100546/FINITE-BOUND.md). The article reports 0.9310 at height one using Bogosel's theorem, and 0.9078 by an elementary route. The present bound of 0.93663 exceeds both figures. The proof starts from the same level-set inequalities, then uses continuous test functions and a direct geometric estimate.
- B. Bogosel, [arXiv:2402.05648](https://arxiv.org/abs/2402.05648), Theorems 6 and 7, for context on extremal perimeters in a disk. Section 3 of the proof includes the specific inequality needed here.
- G. Wachsmuth, [arXiv:2511.09177](https://arxiv.org/abs/2511.09177), Tables 4.1 and 4.2, for the numerical comparison and hull geometry. The reported 1.137729313 at unit height is lower than our explicit upper bound. It plays no role in the strict comparison.
- Related background on the shape problem and its numerical history includes [Lokutsievskiy, Wachsmuth and Zelikin](https://arxiv.org/abs/2009.12128), [Buttazzo](https://arxiv.org/abs/2511.01041) and [Lachand-Robert and Oudet](https://epubs.siam.org/doi/10.1137/040608039) (abstract).
