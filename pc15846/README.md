# PC-15846 · Simultaneous approach to a prescribed elliptic point

**Partial result on the asymptotic-orbit question.** For every prescribed Liouville angle we construct a smooth area-preserving map of the sphere with that exact derivative angle at a pole. A compact set of starting points bounded away from the pole has Hausdorff dimension two and zero area. Given any gauge $h$ with $h(r)/r^2\to\infty$, we can arrange infinite Hausdorff $h$-measure as well.

For every neighborhood of the pole, take the times when **even one** of these points is outside it. The closure of their phases $n\alpha$ on the circle has length zero. In particular, the fraction of such times tends to zero in long windows uniformly over the location of the window. The same conclusion holds on each compact subset away from the pole in a connected invariant set containing the starting family. This set is exactly the statistical basin of the pole. Every other orbit stays a positive distance from it.

A single exceptional set also suffices for uniform convergence on these compact subsets if window lengths must exceed any prescribed, arbitrarily slowly diverging function of the absolute starting time. There is a precise limit to this improvement. Our map returns uniformly to the identity, so every such single exceptional set contains arbitrarily long blocks. **No off-pole orbit in this example converges to the pole in ordinary time.** The existence of a map with that property is left open here.

## Construction and evidence

The proof uses area-preserving sector maps to retain whole radial segments over a Cantor set. The angular coordinates of the inverse conjugacies converge uniformly off the poles. This gives a common restriction on the phases of excursions, while the angular expansion in the inverse maps keeps the starting family large.

- [Proof and source comparisons](proof.md) include the exact quantifiers, size argument and the distinction between one fixed exceptional set and one per tolerance.
- [Method log](log.md) lists dated public sources, checks and scope.
- [Arithmetic checks](verify.py) and [recorded output](check_output.txt) accompany the proof.

Run `python -B verify.py` from this directory with Python 3.13. It uses only the standard library. Compare stdout with `check_output.txt`. The script tests finite calculations and rejects deliberately invalid inputs. The infinite construction requires mathematical review.

## Priority

[Physics Commons PC-15846](https://openrsi.foundation/openrsi-physics/commons/p/PC-015846/) asks two separate questions. [Wang, Yu and Zhou, Theorem C and Table 1](https://arxiv.org/abs/2612.39671v2) report a positive answer to mixing. The [adjacent PC-15847 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/14055) gives individual statistical estimates in an analytic Hamiltonian setting. Here the union over a large family is taken before counting exceptional times, at an arbitrarily prescribed Liouville angle. See Section 8 of the proof for the sources and the limits of this comparison.
