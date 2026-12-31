# PC-91594 · Agreement of optimal stellar maps

**Partial result.** On the partially visible belt, all maximizing brightness maps agree and take binary values almost everywhere outside a single exceptional set. Its area is strictly less than one quarter of the belt. The fraction of exceptional longitudes tends essentially to zero near the equator and at the upper edge of the belt. The exceptional set could still have positive area.

The proof considers the phases at which a point enters and leaves view. A chain of unsaturated arcs winding around the phase circle would carry a nonzero flux correction with zero sky moments. Combining that correction with a dipole would improve the optimum. Excluding such chains gives a measurable partition of the phase line and then the area bound.

* [Proof and scope](proof.md) covers arbitrary measurable maps at the fixed inclination and waveform.
* [Method log](log.md) gives dated checks and background searches.
* [Local checks](check.py) and [expected output](check_output.txt) cover the finite algebra, signed crossings, rational inequalities and four negative controls.

Run from this directory with Python 3.9 or later, using only the standard library.

```sh
python -B check.py
```

The [official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091594/) is assessed by expert review. The script cannot verify the continuum theorem. The [original issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/15676) and [fixed proof by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/constant-flux-false-orbit/blob/6eb88a9b6b1d4d89f0e4d6385232bdaa543c460a/proof.md) supply the starting results on the cap, binary extreme points, the amplitude inequality and local null perturbations. The [maintainer's amplitude estimate](https://github.com/OpenRSI-Foundation/physics-commons/issues/15676#issuecomment-8246105847) is background only.

OpenAI Codex assisted with research, proof development, writing and checks.
